"""RM367 on real data: HG002's variants `liftover` infers from a plain whole-genome VCF's silence, checked against GIAB.

Opt-in, public data only, counts only (no record is printed). Inputs as `tests/test_liftover_gap_base_hg002.py`
reads them (GIAB HG002 v4.2.1's benchmarks and confident regions in `JUST_VCF_GIAB_DIR`, a store holding GRCh37
and GRCh38 in `JUST_VCF_TEST_REFERENCE_DIR`, UCSC's hg19ToHg38 chain in `JUST_VCF_TEST_CHAIN_DIR`), and in
`JUST_VCF_GIAB_DIR` too the plain VCF of Illumina's 2014 HiSeq run of HG002 (`HG002run1_S1.vcf`, whole or
bgzipped: GATK 1.6 UnifiedGenotyper against UCSC hg19, variants only, docs/PROVENANCE.md), and, where present,
the same run's gVCF (`HG002*.genome.vcf.gz`, any cut holding chr21 and chr22), which says what each silence was.

The whole file is loaded, so the loader itself reads it as a whole genome whose silence is weak reference (a cut
to chr21 and chr22 reads as a callset of unknown type, which `from_silence` refuses). Only the inferred rows on the
contigs both benchmarks hold (chr21 and chr22 in the cuts used) are judged, whatever else the store lets lift.

1. **Off**, the lift counts the bases where the run's silence reads as reference and GRCh38 writes another base,
   and writes none. **On** (`from_silence=True`), it writes one row at each but those on a target base the chain
   reaches from two source regions (refused, counted apart), and each is judged against GIAB's
   benchmarks at the sites the chain says the references differ by one base: inside both builds' confident
   regions, `real` where GRCh38's benchmark has the inferred genotype, `invented` where it does not, each split by
   what GRCh37's benchmark says HG002 carries there (the source's base twice, or a variant the caller missed) and
   by what the run's gVCF has there (a PASS reference block, a filtered one, a no-call, a variant); outside them,
   `unjudged`, counted apart. The figures are in `liftover`'s docstring and docs/SCHEMA.md ("Lifting", step 3b).
2. **The control**: the same facet less its rows on 10 Mb of chr21, lifted the same way. Where HG002 carries a
   variant there the stretch's silence now reads as reference, so it must show invented rows, far more than the
   whole file's rate gives.
"""

import gzip
from bisect import bisect_right
from collections import Counter, defaultdict
from pathlib import Path

import polars as pl
import pytest

from just_vcf import Lifted, liftover, load, resolve_ref
from test_liftover_gap_base_hg002 import Inputs, genotype, inputs, read_bed  # noqa: F401 - `inputs` is the fixture
from test_liftover_gap_base_hg002 import sites as sites_of

PLAIN = ("HG002run1_S1.vcf", "HG002run1_S1.vcf.gz")
GVCFS = ("HG002*.genome.vcf.gz", "HG002*.g.vcf.gz")
STRETCH = ("21", 33_000_000, 43_000_000)
"""The control's stretch: 1-based, inclusive, on GRCh37."""
STOP = 0.05
"""Above this share of invented rows among those judged, the option goes back to the person: the builder's reading of
RM367's "more than a few false in a hundred", not a figure D13 states."""


class Gvcf:
    """What the run's gVCF has over each 0-based GRCh37 base: `ref_pass`, `ref_filtered`, `no_call`, `variant`,
    `zero_record` (a 0/0 record naming an ALT), joined with `+` where several records do, or `absent`."""

    def __init__(self, path: Path, contigs: list[str]) -> None:
        self.starts: dict[str, list[int]] = defaultdict(list)
        self.records: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
        with gzip.open(path, "rt") as handle:
            for line in handle:
                if line.startswith("#"):
                    continue
                fields = line.split("\t", 10)
                chrom = fields[0].removeprefix("chr")
                if chrom not in contigs:
                    continue
                pos = int(fields[1]) - 1
                end = pos + len(fields[3])
                for item in fields[7].split(";"):
                    if item.startswith("END="):
                        end = int(item[4:])
                keys = fields[8].split(":")
                gt = fields[9].split(":")[keys.index("GT")] if "GT" in keys else "."
                if "." in gt:
                    kind = "no_call"
                elif fields[4] in (".", "<NON_REF>", "<*>"):
                    kind = "ref_pass" if fields[6] == "PASS" else "ref_filtered"
                elif set(gt.replace("|", "/").split("/")) == {"0"}:
                    kind = "zero_record"
                else:
                    kind = "variant"
                self.starts[chrom].append(pos)
                self.records[chrom].append((pos, end, kind))

    def at(self, chrom: str, x: int) -> str:
        index = bisect_right(self.starts[chrom], x) - 1
        found = {kind for pos, end, kind in self.records[chrom][max(0, index - 5) : index + 1] if pos <= x < end}
        return "+".join(sorted(found)) if found else "absent"


def _one(directory: Path, patterns: tuple[str, ...]) -> Path | None:
    for pattern in patterns:
        found = sorted(directory.glob(pattern))
        if found:
            return found[0]
    return None


def judge(inputs: Inputs, lifted: Lifted, gvcf: Gvcf | None, stretch: tuple[str, int, int] | None = None) -> tuple[Counter, Counter]:
    """Each inferred row: (verdict, case, what GRCh37's benchmark or the regions say, the gVCF there), and the
    verdicts of those whose source base lies in `stretch`."""
    # The rows on the contigs judged: with a store holding more than chr21 and chr22 the silence infers rows on every
    # chromosome, which no site here covers.
    rows = lifted.loaded.calls.filter(pl.col("chrom").is_in(inputs.contigs) & (pl.col("evidence_basis") == "inferred_from_silence")).collect()
    by_target = {(site.chrom, site.q): site for site in sites_of(inputs) if site.case in ("block", "gap1")}
    b37, b38 = read_bed(inputs.bed37, inputs.contigs), read_bed(inputs.bed38, inputs.contigs)
    verdicts: Counter = Counter()
    inside: Counter = Counter()
    for row in rows.iter_rows(named=True):
        site = by_target.get((row["chrom"], row["pos"] - 1))
        if site is None:
            verdicts[("not_a_site", "", "", "")] += 1
            continue
        source = inputs.sequences[("GRCh37", site.chrom)][site.g]
        before = genotype(inputs.records37[site.chrom], b37[site.chrom], site.g, source)
        after = genotype(inputs.records38[site.chrom], b38[site.chrom], site.q, row["ref"])
        mine = sorted(row["alts"][0] for _ in row["gt"])
        there = gvcf.at(site.chrom, site.g) if gvcf is not None else "no_gvcf"
        if before is not None and after is not None:
            verdict = ("real" if after == mine else "invented", site.case, "giab37_reference" if before == [source, source] else "giab37_variant", there)
        else:
            where = "outside_37" if site.g not in b37[site.chrom] else "outside_38" if site.q not in b38[site.chrom] else "beside_indel"
            verdict = ("unjudged", site.case, where, there)
        verdicts[verdict] += 1
        if stretch is not None and site.chrom == stretch[0] and stretch[1] <= site.g + 1 <= stretch[2]:
            inside[verdict[0]] += 1
    return verdicts, inside


def totals(verdicts: Counter) -> Counter:
    out: Counter = Counter()
    for key, n in verdicts.items():
        out[key[0]] += n
    return out


@pytest.fixture(scope="module")
def plain(inputs: Inputs, giab_dir: Path):  # noqa: F811 - `inputs` is the fixture
    path = _one(giab_dir, PLAIN)
    if path is None:
        pytest.skip(f"{giab_dir} holds no {' or '.join(PLAIN)}")
    loaded = load(path)
    facet = loaded.facets.collect().row(0, named=True)
    assert (facet["callset_type"], facet["absence_means"]) == ("wgs", "weak_reference"), "the whole file reads as a whole genome"
    return resolve_ref(loaded, inputs.store, collection=inputs.source)


@pytest.fixture(scope="module")
def gvcf(inputs: Inputs, giab_dir: Path) -> Gvcf | None:  # noqa: F811
    path = _one(giab_dir, GVCFS)
    return Gvcf(path, inputs.contigs) if path is not None else None


def test_a_plain_hg002_vcfs_silence_infers_grch38s_variants(inputs: Inputs, plain, gvcf: Gvcf | None) -> None:  # noqa: F811
    off = liftover(plain, inputs.chain, inputs.store, target=inputs.target)
    on = liftover(plain, inputs.chain, inputs.store, target=inputs.target, from_silence=True)
    written = on.loaded.calls.filter(pl.col("evidence_basis") == "inferred_from_silence").select(pl.len()).collect().item()
    assert off.loaded.calls.filter(pl.col("evidence_basis") == "inferred_from_silence").select(pl.len()).collect().item() == 0
    assert off.silence.sites == on.silence.sites == written > 0, (off.silence, on.silence, written)
    assert off.silence.no_ploidy == on.silence.no_ploidy and off.silence.two_images == on.silence.two_images
    verdicts, _ = judge(inputs, on, gvcf)
    found = totals(verdicts)
    print(
        f"\nRM367 HG002 plain VCF: {written} inferred rows, {on.silence.no_ploidy} silent bases with no one ploidy, "
        f"{on.silence.two_images} refused on a target base two source regions reach; {dict(found)}"
    )
    for key in sorted(verdicts):
        print("  ", key, verdicts[key])
    judged = found["real"] + found["invented"]
    assert found["real"] > 0 and found["not_a_site"] == 0, found
    assert found["invented"] <= STOP * judged, f"{found['invented']} of {judged} judged rows invented: past D13's line, back to the person"


def test_a_plain_vcf_missing_a_stretch_shows_invented_rows(inputs: Inputs, plain, gvcf: Gvcf | None) -> None:  # noqa: F811
    chrom, lo, hi = STRETCH
    cut = plain.model_copy(update={"calls": plain.calls.filter(~((pl.col("chrom") == chrom) & pl.col("pos").is_between(lo, hi)))})
    whole = totals(judge(inputs, liftover(plain, inputs.chain, inputs.store, target=inputs.target, from_silence=True), gvcf)[0])
    verdicts, inside = judge(inputs, liftover(cut, inputs.chain, inputs.store, target=inputs.target, from_silence=True), gvcf, STRETCH)
    found = totals(verdicts)
    print(f"\nRM367 control, chr{chrom}:{lo:,}-{hi:,} removed: {dict(found)}; inside the stretch: {dict(inside)}; the whole file: {dict(whole)}")
    assert found["invented"] > whole["invented"], (found, whole)
    # Inside the stretch the silence is the cut's, not the caller's: most judged rows there are invented.
    assert inside["invented"] > inside["real"], inside
    assert found["invented"] - whole["invented"] <= inside["invented"], "the new invented rows all lie in the stretch"
