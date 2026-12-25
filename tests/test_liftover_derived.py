"""RM355 (D9): where a reference block covers a base the target writes otherwise, `liftover` writes the variant.

A gVCF `ref` block says the person has the source's base. Where the target assembly writes another base there, the
person carries a variant on the target: REF the target's base, ALT the source's, homozygous at the block's ploidy,
marked `evidence_basis = ref_block` (derived from a reference call, not a caller's variant call). A single-base `0/0`
record with no ALT says the same, but D17 (RM378) writes no variant from it: on HG002 such a record's `0/0` was mostly
the caller's error, so it stays behind as `ref_call_mismatch_after_lift`, counted. A `no_call` block, and a base
nothing covers, give nothing; a base the two assemblies write alike gives nothing either (the control).

A tiny synthetic pair of assemblies, the target the source with a few bases changed, and a one-block chain on
either strand. Every expected row is read off the two sequences here, never off the code's own strings.
"""

import random
from collections.abc import Callable
from pathlib import Path

import polars as pl
import pytest

from just_vcf import Loaded, ReferenceStore, liftover, load, resolve_ref, write_vcf

rng = random.Random(355)
N = 300


def random_bases(n: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


def revcomp(text: str) -> str:
    return text[::-1].translate(str.maketrans("ACGT", "TGCA"))


def comp(base: str) -> str:
    return base.translate(str.maketrans("ACGT", "TGCA"))


SOURCE = random_bases(N)
DIFFER = {
    "diploid_block": 120,
    "haploid_block": 160,
    "bare_block": 190,
    "no_call_block": 210,
    "uncovered": 230,
    "site": 250,
    "site_haploid": 260,
    "site_half": 270,
    "site_alt": 280,
}
"""0-based source positions whose base the target writes otherwise, by what covers them."""
SAME = {"site_same": 255}
"""A site record where the two assemblies agree: the control."""
TARGET_PLUS = "".join(rng.choice([b for b in "ACGT" if b != base]) if i in DIFFER.values() else base for i, base in enumerate(SOURCE))

HEADER = [
    "##fileformat=VCFv4.2",
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
    '##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Block minimum depth">',
    '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred likelihoods">',
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
    '##ALT=<ID=NON_REF,Description="Any other allele">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
]


def at(i: int) -> int:
    """1-based position of 0-based source `i`."""
    return i + 1


def records() -> list[str]:
    s = SOURCE
    rows = [
        f"1\t101\tdiploid\t{s[100]}\t<NON_REF>\t.\t.\tEND=140\tGT:GQ:MIN_DP:PL\t0/0:30:12:0,30,300",
        f"1\t151\thaploid\t{s[150]}\t<NON_REF>\t.\t.\tEND=170\tGT:GQ:MIN_DP:PL\t0:25:9:0,25",
        f"1\t181\tbare\t{s[180]}\t<NON_REF>\t.\t.\tEND=200\tGT:GQ:MIN_DP\t0/0:20:7",
        f"1\t201\tno_call\t{s[200]}\t<NON_REF>\t.\t.\tEND=220\tGT:GQ:MIN_DP:PL\t./.:.:.:.",
        f"1\t{at(250)}\tsite\t{s[250]}\t.\t40\tPASS\t.\tGT:GQ:DP\t0/0:41:22",
        f"1\t{at(255)}\tsite_same\t{s[255]}\t.\t40\tPASS\t.\tGT:GQ:DP\t0/0:43:24",
        f"1\t{at(260)}\tsite_haploid\t{s[260]}\t.\t40\tPASS\t.\tGT:GQ:DP\t0:42:23",
        f"1\t{at(270)}\tsite_half\t{s[270]}\t.\t40\tPASS\t.\tGT:GQ:DP\t0/.:30:10",
        f"1\t{at(280)}\tsite_alt\t{s[280]}\t{'A' if s[280] != 'A' else 'C'}\t40\tPASS\t.\tGT:GQ:DP\t0/0:44:25",
    ]
    return rows


def lift(tmp_path: Path, minus: bool, rows: list[str], name: str = "one", blocks: Callable[[pl.LazyFrame], pl.LazyFrame] | None = None):
    """The rows lifted; `blocks` changes the loaded facet's blocks first (a store migrated from before 0.0.29)."""
    store = ReferenceStore.open(tmp_path / "store")
    source = store.add_fasta(_fasta(tmp_path / "s.fa", SOURCE), assembly_label="GRCh37")
    target = store.add_fasta(_fasta(tmp_path / "t.fa", revcomp(TARGET_PLUS) if minus else TARGET_PLUS), assembly_label="GRCh38")
    chain = tmp_path / "one.chain"
    chain.write_text(f"chain 100 1 {N} + 0 {N} 1 {N} {'-' if minus else '+'} 0 {N} 1\n{N}\n\n")
    vcf = tmp_path / f"{name}.vcf"
    vcf.write_text("\n".join([HEADER[0], f"##contig=<ID=1,length={N}>", *HEADER[1:], *rows]) + "\n")
    loaded = resolve_ref(load(vcf), store, collection=source)
    if blocks is not None:
        loaded = Loaded(facets=loaded.facets, calls=loaded.calls, blocks=blocks(loaded.blocks), links=loaded.links)
    return store, liftover(loaded, chain, store, target=target)


def _fasta(path: Path, seq: str) -> Path:
    path.write_text(f">1\n{seq}\n")
    return path


def expected(i: int, minus: bool) -> tuple[int, str, str]:
    """The derived row at 0-based source `i`: 1-based target position, REF the target's base, ALT the source's,
    both on the target's forward strand."""
    if minus:
        return N - i, comp(TARGET_PLUS[i]), comp(SOURCE[i])
    return i + 1, TARGET_PLUS[i], SOURCE[i]


def by_position(lifted) -> dict[int, dict]:
    calls = lifted.loaded.calls.collect()
    found = {}
    for row in calls.iter_rows(named=True):
        assert row["pos"] not in found, "one row per position"
        found[row["pos"]] = row
    return found


@pytest.mark.parametrize("minus", [False, True], ids=["plus", "minus"])
def test_a_reference_block_over_a_base_the_target_writes_otherwise_becomes_a_derived_variant(tmp_path: Path, minus: bool) -> None:
    _, lifted = lift(tmp_path, minus, records())
    rows = by_position(lifted)
    cases = {"diploid_block": (2, 30, 12), "haploid_block": (1, 25, 9), "bare_block": (2, 20, 7)}
    for case, (ploidy, gq, dp) in cases.items():
        pos, ref, alt = expected(DIFFER[case], minus)
        row = rows.get(pos)
        assert row is not None, case
        assert (row["ref"], row["alts"], row["gt"], row["gt_alleles"]) == (ref, [alt], [1] * ploidy, [alt] * ploidy), case
        assert (row["evidence_basis"], row["gq"], row["dp"], row["end_pos"]) == ("ref_block", gq, dp, pos), case
        assert row["source_ref_read"] is True and row["ref_check"] is None, case
    # A block states no likelihood for this ALT: nothing is carried that would read as one.
    assert rows[expected(DIFFER["diploid_block"], minus)[0]]["gl"] is None
    report = {r["ids"][0]: r for r in lifted.report.collect().iter_rows(named=True) if r["ids"]}
    assert report["site_same"]["lift_derived"] is False
    # The block is cut around the base, as RM335 cut it; the base is not left behind any more.
    blocks = lifted.loaded.blocks.collect()
    for case in ("diploid_block", "haploid_block", "bare_block"):
        pos = expected(DIFFER[case], minus)[0]
        assert blocks.filter((pl.col("pos") <= pos) & (pl.col("end_pos") >= pos)).is_empty(), case
    assert lifted.block_reasons == {}
    assert any(w.startswith("3 row(s) derived from ref blocks' bases where the target writes another base") for w in lifted.loaded.warnings), lifted.loaded.warnings


@pytest.mark.parametrize("minus", [False, True], ids=["plus", "minus"])
def test_a_single_hom_ref_record_over_a_base_the_target_writes_otherwise_stays_behind_counted(tmp_path: Path, minus: bool) -> None:
    """D17 (RM378): a single-base `0/0` record with no ALT over a base the target writes otherwise writes no variant,
    diploid or haploid: it stays behind under a reason of its own, counted in `Lifted.reasons` and in the warnings,
    and its report row says not lifted (`lift_derived` null). The blocks beside it still derive (above), and the
    record where the two assemblies agree still lifts as written (the control)."""
    _, lifted = lift(tmp_path, minus, records())
    rows = by_position(lifted)
    report = {r["ids"][0]: r for r in lifted.report.collect().iter_rows(named=True) if r["ids"]}
    for case in ("site", "site_haploid"):
        assert expected(DIFFER[case], minus)[0] not in rows, case
        assert (report[case]["lift_reason"], report[case]["lift_derived"], report[case]["lift_pos"]) == ("ref_call_mismatch_after_lift", None, None), case
    assert lifted.reasons["ref_call_mismatch_after_lift"] == 2
    assert lifted.reasons["ref_mismatch_after_lift"] == 1  # the half-called `0/.`, as before
    assert any(w.startswith("2 row(s) not lifted: ") and w.endswith("[ref_call_mismatch_after_lift]") for w in lifted.loaded.warnings), lifted.loaded.warnings
    assert not any("single-base 0/0 records" in w for w in lifted.loaded.warnings)
    assert (report["site_same"]["lift_reason"], report["site_same"]["lift_derived"]) == (None, False)


@pytest.mark.parametrize("minus", [False, True], ids=["plus", "minus"])
def test_no_call_absence_and_agreement_give_no_derived_row(tmp_path: Path, minus: bool) -> None:
    """A `no_call` block claims no base; a base nothing covers says nothing; a half-called `0/.` record is no
    reference call of every haplotype (D9's scope), and stays behind as before. A `0/0` record that names an ALT the
    target's base is not lifts by RM352's rule, the target's REF added, never by this one: its alleles are the
    target's base, then the source's REF and ALT, not the one derived ALT, though it is marked `ref_block` as a
    reference call re-spelled (test_liftover_recovery). A site where the assemblies agree lifts as written, the
    caller's own `assay` row with no ALT."""
    _, lifted = lift(tmp_path, minus, records())
    rows = by_position(lifted)
    for case in ("no_call_block", "uncovered", "site_half"):
        assert expected(DIFFER[case], minus)[0] not in rows, case
    report = {r["ids"][0]: r for r in lifted.report.collect().iter_rows(named=True) if r["ids"]}
    assert report["site_half"]["lift_reason"] == "ref_mismatch_after_lift"
    assert (report["site_alt"]["lift_reason"], report["site_alt"]["lift_ref_added"], report["site_alt"]["lift_derived"]) == (None, True, True)
    pos, ref, alt = expected(DIFFER["site_alt"], minus)
    site_alt = rows[pos]
    assert (site_alt["ref"], site_alt["alts"][0], len(site_alt["alts"]), site_alt["gt"]) == (ref, alt, 2, [1, 1])
    same = rows[N - SAME["site_same"] if minus else SAME["site_same"] + 1]
    assert (same["alts"], same["gt"], same["evidence_basis"]) == ([], [0, 0], "assay")
    derived = {pos for pos, row in rows.items() if row["evidence_basis"] == "ref_block"}
    assert derived == {expected(DIFFER[c], minus)[0] for c in ("diploid_block", "haploid_block", "bare_block", "site_alt")}


def test_a_blocks_ploidy_is_its_gts_then_its_likelihoods_then_none(tmp_path: Path) -> None:
    """A block's ploidy is the one its GT was written with (`blocks.ploidy`, schema 0.0.29): the bare block, GT
    `0/0` and no likelihoods, derives a diploid row (above). Without it (a store migrated from before 0.0.29) the
    likelihoods' length says (the haploid block's two values), and with neither nothing says: the base stays
    behind, counted, never given the contig's calls' ploidy or a diploid guess. The control keeps both."""
    _, kept = lift(tmp_path / "kept", False, records())
    _, migrated = lift(tmp_path / "migrated", False, records(), blocks=lambda frame: frame.with_columns(pl.lit(None, dtype=pl.UInt8).alias("ploidy")))
    for case, lifted in (("kept", kept), ("migrated", migrated)):
        rows = by_position(lifted)
        assert rows[expected(DIFFER["haploid_block"], False)[0]]["gt"] == [1], case
        assert rows[expected(DIFFER["diploid_block"], False)[0]]["gt"] == [1, 1], case
    assert expected(DIFFER["bare_block"], False)[0] in by_position(kept)
    assert expected(DIFFER["bare_block"], False)[0] not in by_position(migrated)
    assert (kept.block_reasons, migrated.block_reasons) == ({}, {"ref_mismatch_after_lift": 1})
    assert any("states no ploidy" in w for w in migrated.loaded.warnings)


def test_the_mark_survives_a_write_and_a_reload(tmp_path: Path) -> None:
    store, lifted = lift(tmp_path, False, records())
    written = write_vcf(lifted.loaded, tmp_path / "lifted.vcf.gz")
    back = load(written.path).calls.collect()
    derived = sorted(back.filter(pl.col("evidence_basis") == "ref_block")["pos"].to_list())
    assert derived == sorted(expected(DIFFER[c], False)[0] for c in ("diploid_block", "haploid_block", "bare_block", "site_alt"))
