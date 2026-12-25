"""RM355 and RM378 on real data: HG002's reference calls lifted to GRCh38 where the references differ, checked against GIAB.

Opt-in, public data only, counts only (no record is printed). Inputs as `tests/test_liftover_gap_base_hg002.py`
reads them: GIAB HG002 v4.2.1's GRCh37 and GRCh38 benchmark VCFs and confident regions in `JUST_VCF_GIAB_DIR`, a
store holding GRCh37 and GRCh38 (`JUST_VCF_TEST_REFERENCE_DIR`), UCSC's hg19ToHg38 chain (`JUST_VCF_TEST_CHAIN_DIR`).

1. **GIAB's reference sites as blocks.** Every base where the two references differ by one base, inside a chain
   block or in a one-base gap, confident in both benchmarks and with no GRCh37 record (HG002 is reference there by
   GRCh37's benchmark: the pm's 284 + 58 on chr21 and chr22), written as a one-base `ref` block beside the
   benchmark's own SNV calls at the called sites (whose diploid genotypes give the blocks' ploidy), lifted: each
   must become a derived row whose genotype is GRCh38's benchmark genotype there. The control is the reading D9
   replaced, GRCh38's base twice, which must agree nowhere.
2. **A real gVCF.** Where `JUST_VCF_GIAB_DIR` also holds a public HG002 gVCF on GRCh37 (`HG002*.genome.vcf.gz` or
   `HG002*.g.vcf.gz`, any cut: docs/PROVENANCE.md names Illumina's 2014 run, GATK 1.6 with gvcftools blocks, cut to
   chr21 and chr22), it is lifted and every derived row read against both benchmarks: where GRCh37's says the
   caller's reference call was right, GRCh38's must agree with the derived row. Where it says the call was wrong,
   the derived row inherits the caller's error; those are counted, never asserted away. The rows from the file's
   blocks (their GT ploidy kept, schema 0.0.29) must agree with GRCh38 at every GIAB reference site among them.
   Its single-base `0/0` records with no ALT over a base GRCh38 writes otherwise derive nothing (D17, RM378: RM355
   measured them here at 1 of 12 judged rows agreeing with GRCh38's benchmark): each stays behind as
   `ref_call_mismatch_after_lift`, the reason's count in `Lifted.reasons` is the report's, and GRCh37's benchmark
   judges the caller's `0/0` there, counted by FILTER. A `0/0` naming an ALT (RM352's added REF, marked derived, or
   the older swap to `1/1`) is read the same way where the file has one; this one has none.
"""

from collections import Counter
from pathlib import Path

import polars as pl
import pytest

from just_vcf import liftover, load, resolve_ref
from test_liftover_gap_base_hg002 import Inputs, compare, gap_vcf, genotype, inputs, read_bed  # noqa: F401 - `inputs` is the fixture
from test_liftover_gap_base_hg002 import sites as sites_of

GVCFS = ("HG002*.genome.vcf.gz", "HG002*.g.vcf.gz")


def test_giabs_reference_sites_where_the_references_differ_lift_as_grch38s_genotype(inputs: Inputs, tmp_path: Path) -> None:
    compared = [one for one in compare(inputs, sites_of(inputs)) if one.site.case in ("block", "gap1")]
    reference = [one for one in compared if one.kind == "reference"]
    assert reference, "some reference site where the references differ"
    lifted = liftover(
        resolve_ref(load(gap_vcf(tmp_path / "sites.g.vcf", compared, inputs)), inputs.store, collection=inputs.source),
        inputs.chain, inputs.store, target=inputs.target,
    )  # fmt: skip
    derived = {(r["chrom"], r["pos"] - 1): r for r in lifted.loaded.calls.filter(pl.col("evidence_basis") == "ref_block").collect().iter_rows(named=True)}
    b38 = read_bed(inputs.bed38, inputs.contigs)
    outcome: Counter[tuple[str, str]] = Counter()
    control = 0
    for one in reference:
        site = one.site
        truth = genotype(inputs.records38[site.chrom], b38[site.chrom], site.q, inputs.sequences[("GRCh38", site.chrom)][site.q])
        row = derived.get((site.chrom, site.q))
        if row is None:
            outcome[(site.case, "not_derived")] += 1
            continue
        outcome[(site.case, "agree" if sorted(row["alts"][0] for _ in row["gt"]) == truth else "disagree")] += 1
        control += truth == [row["ref"], row["ref"]]
    print(f"\nRM355 HG002 GIAB reference sites as one-base blocks: {dict(sorted(outcome.items()))}; the replaced reading agrees at {control}")
    assert set(derived) == {(one.site.chrom, one.site.q) for one in reference}, "a derived row at each reference site, and nowhere else"
    assert outcome[("block", "agree")] + outcome[("gap1", "agree")] == len(reference), outcome
    assert control == 0


def _gvcf(directory: Path) -> Path:
    for pattern in GVCFS:
        found = sorted(directory.glob(pattern))
        if found:
            return found[0]
    pytest.skip(f"{directory} holds no HG002 gVCF ({', '.join(GVCFS)})")


def test_a_real_hg002_gvcfs_derived_rows_agree_with_grch38_where_its_reference_calls_were_right(inputs: Inputs, giab_dir: Path) -> None:
    gvcf = _gvcf(giab_dir)
    resolved = resolve_ref(load(gvcf), inputs.store, collection=inputs.source)
    lifted = liftover(resolved, inputs.chain, inputs.store, target=inputs.target)
    calls = lifted.loaded.calls.filter(pl.col("chrom").is_in(inputs.contigs) & (pl.col("evidence_basis") == "ref_block")).collect()
    derived = {(r["chrom"], r["pos"]): r for r in calls.iter_rows(named=True)}
    # The parents on the same target contigs as the derived rows: a record on chr21 or chr22 can lift elsewhere.
    parents = lifted.report.filter(pl.col("lift_derived").fill_null(False) & pl.col("lift_chrom").is_in(inputs.contigs)).collect()
    b37, b38 = read_bed(inputs.bed37, inputs.contigs), read_bed(inputs.bed38, inputs.contigs)

    def judged(row: dict, source_chrom: str, source_pos: int) -> tuple[str, str]:
        """(what GRCh37's benchmark says of the reference call, what GRCh38's says of the derived row)."""
        source = inputs.sequences[("GRCh37", source_chrom)][source_pos - 1]
        before = genotype(inputs.records37[source_chrom], b37[source_chrom], source_pos - 1, source)
        after = genotype(inputs.records38[row["chrom"]], b38[row["chrom"]], row["pos"] - 1, row["ref"])
        call = "not_judged" if before is None else ("call_right" if before == [source, source] else "call_wrong")
        lift = "not_judged" if after is None else ("agree" if after == sorted(row["alts"][0] for _ in row["gt"]) else "disagree")
        return call, lift

    # The rows derived from 0/0 records naming an ALT (RM352's added REF), split by the record's own FILTER.
    sites: Counter[tuple[str, str, str]] = Counter()
    for parent in parents.iter_rows(named=True):
        row = derived.pop((parent["lift_chrom"], parent["lift_pos"]))
        assert parent["alts"] and parent["lift_ref_added"] and set(parent["gt"]) == {0}, "a 0/0 record naming an ALT, its target REF added"
        assert row["ref"] == inputs.sequences[("GRCh38", row["chrom"])][row["pos"] - 1] != row["alts"][0], "REF is GRCh38's base, ALT another"
        passed = "pass" if parent["filters"] in (None, ["PASS"]) else "filtered"
        sites[(passed, *judged(row, parent["chrom"], parent["pos"]))] += 1
    # The rows derived from the file's own ref blocks: read on GRCh38 alone (the block's source base is not kept on
    # the row), and, through the GIAB sites where the two references differ by one base, on GRCh37 as well.
    by_target = {(one.site.chrom, one.site.q + 1): one for one in compare(inputs, sites_of(inputs))}
    blocks: Counter[tuple[str, str]] = Counter()
    for row in derived.values():
        assert row["ref"] == inputs.sequences[("GRCh38", row["chrom"])][row["pos"] - 1] != row["alts"][0], "REF is GRCh38's base, ALT another"
        after = genotype(inputs.records38[row["chrom"]], b38[row["chrom"]], row["pos"] - 1, row["ref"])
        lift = "not_judged" if after is None else ("agree" if after == sorted(row["alts"][0] for _ in row["gt"]) else "disagree")
        one = by_target.get((row["chrom"], row["pos"]))
        site = "not_a_giab_site" if one is None else ("giab_reference" if one.kind == "reference" else "giab_called")
        blocks[(site, lift)] += 1
    # The single 0/0 records with no ALT over a base GRCh38 writes otherwise (D17): left behind, the caller's call judged.
    report = lifted.report.filter(pl.col("chrom").is_in(inputs.contigs))
    behind = report.filter(pl.col("lift_reason") == "ref_call_mismatch_after_lift").collect()
    assert lifted.reasons.get("ref_call_mismatch_after_lift", 0) == lifted.report.filter(pl.col("lift_reason") == "ref_call_mismatch_after_lift").collect().height
    calls_behind: Counter[tuple[str, str]] = Counter()
    for parent in behind.iter_rows(named=True):
        assert parent["alts"] == [] and set(parent["gt"]) == {0} and len(parent["ref"]) == 1, "a single-base 0/0 record with no ALT"
        source = inputs.sequences[("GRCh37", parent["chrom"])][parent["pos"] - 1]
        before = genotype(inputs.records37[parent["chrom"]], b37[parent["chrom"]], parent["pos"] - 1, source)
        call = "not_judged" if before is None else ("call_right" if before == [source, source] else "call_wrong")
        calls_behind[("pass" if parent["filters"] in (None, ["PASS"]) else "filtered", call)] += 1
    swapped = report.filter(pl.col("lift_swapped").fill_null(False) & pl.col("gt").list.eval(pl.element() == 0).list.all()).collect().height
    print(f"\nRM355 HG002 gVCF ({gvcf.name}): {calls.height} derived rows, {parents.height} from 0/0 records naming an ALT, {len(derived)} from ref blocks")
    print(f"RM378 HG002 gVCF single 0/0 records left behind by (FILTER, GRCh37 on the call): {dict(sorted(calls_behind.items()))}; 0/0 records swapped: {swapped}")
    print(f"RM355 HG002 gVCF 0/0 rows by (FILTER, GRCh37 on the call, GRCh38 on the row): {dict(sorted(sites.items()))}")
    print(f"RM355 HG002 gVCF block rows by (GIAB site kind on GRCh37, GRCh38 on the row): {dict(sorted(blocks.items()))}")
    print(f"RM355 HG002 gVCF warnings: {[w for w in lifted.loaded.warnings if 'derived' in w or 'ploidy' in w]}")
    assert len(derived) > 0, "the file's ref blocks, their GT ploidy kept (schema 0.0.29), derive rows"
    assert behind.height > 0, "the file's single 0/0 records over a base GRCh38 writes otherwise stay behind (D17)"
    assert report.filter(pl.col("lift_derived").fill_null(False) & (pl.col("alts").list.len() == 0)).collect().is_empty(), "no row derives from a 0/0 with no ALT"
    assert sum(n for (_, call, lift), n in sites.items() if call == "call_right" and lift == "disagree") == 0, sites
    assert blocks[("giab_reference", "disagree")] == 0, blocks
    assert blocks[("giab_reference", "agree")] > 0, blocks
