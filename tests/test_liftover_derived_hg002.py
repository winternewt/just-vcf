"""RM355 on real data: HG002's reference calls lifted to GRCh38 where the references differ, checked against GIAB.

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
   the derived row inherits the caller's error; those are counted, never asserted away. The file's own blocks are
   measured too, though none derives where its calls mix ploidies: of the bases where the references differ under
   one of its `ref` blocks, how many GIAB's benchmarks confirm as the source's base twice (the reference call
   right, so a derived row would agree), and how many they show called otherwise. A measurement, printed; the
   assertions are the first part's and the confirmed reference calls'.
"""

from bisect import bisect_right
from collections import Counter
from itertools import accumulate
from pathlib import Path

import polars as pl
import pytest

from just_vcf import liftover, load, resolve_ref
from test_liftover_gap_base_hg002 import Inputs, compare, gap_vcf, genotype, inputs, read_bed, sites  # noqa: F401 - `inputs` is the fixture

GVCFS = ("HG002*.genome.vcf.gz", "HG002*.g.vcf.gz")


def test_giabs_reference_sites_where_the_references_differ_lift_as_grch38s_genotype(inputs: Inputs, tmp_path: Path) -> None:
    compared = [one for one in compare(inputs, sites(inputs)) if one.site.case in ("block", "gap1")]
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
    # The file's own `ref` blocks over the bases where the references differ, read against both benchmarks.
    blocks = resolved.blocks.filter(pl.col("kind") == "ref").select("chrom", "pos", "end_pos").collect()
    spans = {chrom: sorted(zip(part["pos"].to_list(), part["end_pos"].to_list())) for (chrom,), part in blocks.partition_by("chrom", as_dict=True).items()}

    starts = {chrom: [start for start, _ in pairs] for chrom, pairs in spans.items()}
    reach = {chrom: list(accumulate((end for _, end in pairs), max)) for chrom, pairs in spans.items()}

    def under_block(chrom: str, g: int) -> bool:
        """Whether a block starting at or before the 1-based base reaches it (blocks sorted by start)."""
        index = bisect_right(starts.get(chrom, []), g + 1) - 1
        return index >= 0 and reach[chrom][index] >= g + 1

    in_blocks = Counter(
        (one.kind, one.agree) for one in compare(inputs, sites(inputs)) if one.site.case in ("block", "gap1") and under_block(one.site.chrom, one.site.g)
    )
    calls = lifted.loaded.calls.filter(pl.col("chrom").is_in(inputs.contigs) & (pl.col("evidence_basis") == "ref_block")).collect()
    derived = {(r["chrom"], r["pos"]): r for r in calls.iter_rows(named=True)}
    parents = lifted.report.filter(pl.col("lift_derived").fill_null(False)).collect()
    b37, b38 = read_bed(inputs.bed37, inputs.contigs), read_bed(inputs.bed38, inputs.contigs)
    outcome: Counter[tuple[str, str]] = Counter()
    for parent in parents.iter_rows(named=True):
        row = derived.pop((parent["lift_chrom"], parent["lift_pos"]))
        source = inputs.sequences[("GRCh37", parent["chrom"])][parent["pos"] - 1]
        assert parent["ref"] == source and parent["alts"] == [] and set(parent["gt"]) == {0}, "a 0/0 record with no ALT"
        assert row["ref"] == inputs.sequences[("GRCh38", row["chrom"])][row["pos"] - 1] != row["alts"][0], "REF is GRCh38's base, ALT another"
        before = genotype(inputs.records37[parent["chrom"]], b37[parent["chrom"]], parent["pos"] - 1, source)
        after = genotype(inputs.records38[row["chrom"]], b38[row["chrom"]], row["pos"] - 1, row["ref"])
        call = None if before is None else ("call_right" if before == [source, source] else "call_wrong")
        lift = None if after is None else ("agree" if after == sorted(row["alts"][0] for _ in row["gt"]) else "disagree")
        outcome[(str(call), str(lift))] += 1
    blocks = Counter((str(None), "from_block") for _ in derived)
    print(f"\nRM355 HG002 gVCF ({gvcf.name}): {calls.height} derived rows, {parents.height} from 0/0 records; "
          f"(GRCh37 says the 0/0 call was, GRCh38 says the derived row): {dict(sorted(outcome.items()))}; from blocks: {sum(blocks.values())}")  # fmt: skip
    print(f"RM355 HG002 gVCF warnings: {[w for w in lifted.loaded.warnings if 'derived' in w]}")
    print(f"RM355 HG002 gVCF ref blocks over bases where the references differ, confident in both benchmarks, by GRCh37's "
          f"(kind, carried base agrees on GRCh38): {dict(sorted(in_blocks.items()))}")  # fmt: skip
    assert outcome[("call_right", "disagree")] == 0, outcome
    assert outcome[("call_right", "agree")] > 0, "some reference call GRCh37's benchmark confirms, read on GRCh38"
