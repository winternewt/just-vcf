"""RM351: a base in a gap of exactly one base on both sides of one chain reads as aligned.

A synthetic pair of assemblies under tmp_path. Contig 1's chain is blocks of 30 bases, each pair separated by a
named gap; every gap but one is a `size 1 1` line (one source base, one target base, the blocks either side at one
offset), and the target writes there what the case needs. Contig 2's chain is on the minus strand, with one such
gap. Expected positions and bases are read off the construction, never off the code's own strings.

Before RM351 every row and block base below sat in a gap and was left behind as `no_chain_block`. Now a single-base
row there is placed at the blocks' offset and compared with the target's base as on any row (kept, swapped, or, since
RM352, the target's base added as REF), and a block is cut so that base is a piece of its own, compared too. An indel meeting
the gap, and a base in a longer equal gap, stay as they were: they are the pins and the control.
"""

import random
from bisect import bisect_right
from collections import Counter
from collections.abc import Callable
from itertools import accumulate
from pathlib import Path

import polars as pl
import pytest

from just_vcf import Lifted, Loaded, ReferenceStore, lift_positions, liftover, load, read_chain, resolve_ref

rng = random.Random(351)


def random_bases(n: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


def other(*bases: str) -> str:
    return next(b for b in "ACGT" if b not in bases)


def revcomp(text: str) -> str:
    return text[::-1].translate(str.maketrans("ACGT", "TGCA"))


def comp(base: str) -> str:
    return base.translate(str.maketrans("ACGT", "TGCA"))


BLOCK = 30
GAPS = [
    ("match", 1, 1),
    ("swap", 1, 1),
    ("mismatch", 1, 1),
    ("multi", 1, 1),
    ("block_same", 1, 1),
    ("block_differs", 1, 1),
    ("insertion", 1, 1),
    ("deletion", 1, 1),
    ("covered", 1, 1),
    ("doubly", 1, 1),
    ("two", 2, 2),
]
"""Contig 1's gaps in source order: (name, source-only bases, target-only bases)."""

GAP0: dict[str, int] = {}
"""Per gap, the 0-based source position of its first base (the block before it ends there)."""
cursor = BLOCK
for name, dt, _ in GAPS:
    GAP0[name] = cursor
    cursor += dt + BLOCK
S1 = random_bases(cursor + 20)
"""Contig 1 of the source: the chain covers `[0, cursor)`, then 20 unaligned bases."""
CHAIN1_END = cursor


def s1(at: int) -> str:
    return S1[at]


# What the target writes in each gap, against the source's base there.
GAP_TARGET = {
    "match": s1(GAP0["match"]),
    "swap": other(s1(GAP0["swap"])),
    "mismatch": other(s1(GAP0["mismatch"])),
    "multi": other(s1(GAP0["multi"])),
    "block_same": s1(GAP0["block_same"]),
    "block_differs": other(s1(GAP0["block_differs"])),
    "insertion": s1(GAP0["insertion"]),
    "deletion": s1(GAP0["deletion"]),
    "covered": other(s1(GAP0["covered"])),
    "doubly": s1(GAP0["doubly"]),
    "two": S1[GAP0["two"] : GAP0["two"] + 2],
}
MISMATCH_ALT = other(s1(GAP0["mismatch"]), GAP_TARGET["mismatch"])
MULTI_ALT = other(s1(GAP0["multi"]), GAP_TARGET["multi"])

T1_parts = [S1[0:BLOCK]]
for name, dt, _ in GAPS:
    T1_parts += [GAP_TARGET[name], S1[GAP0[name] + dt : GAP0[name] + dt + BLOCK]]
COVERED_AT = sum(len(part) for part in T1_parts) + 10
"""0-based target position where a second chain sends the `covered` gap's base (after ten bases of filler)."""
DOUBLY_AT = COVERED_AT + 11
"""0-based target position where a fourth chain's blocks, either side of a one-base gap of its own at the `doubly`
gap's base, begin: three bases, the gap's one, three bases."""
T1 = (
    "".join(T1_parts)
    + random_bases(10)
    + s1(GAP0["covered"])
    + S1[GAP0["doubly"] - 3 : GAP0["doubly"]]
    + other(s1(GAP0["doubly"]))
    + S1[GAP0["doubly"] + 1 : GAP0["doubly"] + 4]
    + random_bases(10)
)


def image1(at: int) -> int:
    """Contig 1's 0-based target position of a source position in a block or in a gap of the chain: every gap's
    target bases line up with its source bases, so the offset is the same throughout."""
    return at


S2 = random_bases(70)
G2 = 30
"""Contig 2: blocks `[0, 30)` and `[31, 61)` on the minus strand, a `size 1 1` gap at 30, then unaligned bases."""
P2 = S2[:G2] + other(S2[G2]) + S2[G2 + 1 : 61]
"""Contig 2's target as the chain's strand reads it; the target stores its reverse complement."""
T2 = revcomp(P2)


def chain_text() -> str:
    lines = [f"chain 1000 1 {len(S1)} + 0 {CHAIN1_END} 1 {len(T1)} + 0 {CHAIN1_END} 1", *(f"{BLOCK} {dt} {dq}" for _, dt, dq in GAPS), f"{BLOCK}"]
    covered, doubly = GAP0["covered"], GAP0["doubly"]
    return "\n".join(
        [
            *lines,
            "",
            f"chain 500 1 {len(S1)} + {covered} {covered + 1} 1 {len(T1)} + {COVERED_AT} {COVERED_AT + 1} 2",
            "1",
            "",
            f"chain 400 1 {len(S1)} + {doubly - 3} {doubly + 4} 1 {len(T1)} + {DOUBLY_AT} {DOUBLY_AT + 7} 4",
            "3 1 1",
            "3",
            "",
            f"chain 900 2 {len(S2)} + 0 61 2 {len(T2)} - 0 61 3",
            "30 1 1",
            "30",
            "",
        ]
    )


HEADER = [
    "##fileformat=VCFv4.2",
    f"##contig=<ID=1,length={len(S1)}>",
    f"##contig=<ID=2,length={len(S2)}>",
    '##ALT=<ID=NON_REF,Description="Any other allele">',
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
]


def row(chrom: str, at: int, ref: str, alt: str, gt: str, name: str) -> str:
    """A call at 0-based `at`."""
    return f"{chrom}\t{at + 1}\t{name}\t{ref}\t{alt}\t50\tPASS\t.\tGT:GQ\t{gt}:40"


def block(at: int, end: int, name: str) -> str:
    """A reference block over 0-based `[at, end)` of contig 1."""
    return f"1\t{at + 1}\t{name}\t{s1(at)}\t<NON_REF>\t.\t.\tEND={end}\tGT:GQ\t0/0:30"


def records() -> list[str]:
    g = GAP0
    two = g["two"]
    found = [
        row("1", g["match"], s1(g["match"]), other(s1(g["match"])), "0/1", "match"),
        row("1", g["block_same"], s1(g["block_same"]), ".", "0/0", "site"),
        row("1", g["swap"], s1(g["swap"]), GAP_TARGET["swap"], "1/1", "swap"),
        row("1", g["mismatch"], s1(g["mismatch"]), MISMATCH_ALT, "0/1", "mismatch"),
        row("1", g["multi"], s1(g["multi"]), f"{MULTI_ALT},{GAP_TARGET['multi']}", "1/2", "multi"),
        row("1", g["insertion"], s1(g["insertion"]), s1(g["insertion"]) + "A", "0/1", "insertion"),
        row("1", g["deletion"] - 1, S1[g["deletion"] - 1 : g["deletion"] + 1], s1(g["deletion"] - 1), "0/1", "deletion"),
        row("1", g["covered"], s1(g["covered"]), other(s1(g["covered"])), "0/1", "covered"),
        row("1", g["doubly"], s1(g["doubly"]), other(s1(g["doubly"])), "0/1", "doubly"),
        block(g["doubly"], g["doubly"] + 1, "block_doubly"),
        row("1", two, s1(two), other(s1(two)), "0/1", "two_first"),
        row("1", two + 1, s1(two + 1), other(s1(two + 1)), "0/1", "two_second"),
        row("2", G2, S2[G2], P2[G2], "1/1", "minus_swap"),
        block(g["block_same"] - 5, g["block_same"] + 6, "block_same"),
        block(g["block_differs"] - 5, g["block_differs"] + 6, "block_differs"),
        block(two - 3, two + 5, "block_two"),
    ]
    return sorted(found, key=lambda line: (line.split("\t")[0], int(line.split("\t")[1])))


def one_base_gap_bases(blocks: pl.DataFrame) -> dict[str, set[int]]:
    """Per source contig, the 0-based bases a chain leaves out as a gap of exactly one base on both sides that no
    block of any chain covers, read from `read_chain`'s blocks here, not by `liftover`'s own reader of them: what a
    lift with pyliftover's positions leaves `no_chain_block` and `liftover` reads as aligned."""
    found: dict[str, set[int]] = {}
    for (chrom,), mine in blocks.partition_by("t_chrom", as_dict=True).items():
        spans = sorted(zip(mine["t_start"], mine["t_end"]))
        starts, reach = [start for start, _ in spans], list(accumulate((end for _, end in spans), max))
        rows = mine.sort("chain", "block").select("chain", "t_start", "t_end", "q_start").rows()
        gaps = {t1 for (c, t0, t1, q0), (d, u0, _, r0) in zip(rows, rows[1:]) if c == d and u0 - t1 == 1 and r0 - (q0 + t1 - t0) == 1}
        # A base no block covers: every block starting at or before it ends at or before it.
        found[chrom] = {g for g in gaps if reach[bisect_right(starts, g) - 1] <= g}
    return found


def assert_gap_bases_are_the_cores_alone(resolved: Loaded, core: Lifted, other: Lifted, chain: Path) -> None:
    """`other` (a lift by pyliftover's positions) differs from `core` (`liftover`) in its blocks only at one-base
    gaps' bases: every piece of `other`'s is `core`'s, `core`'s others are one base each, and the bases `other`
    leaves `no_chain_block` and `core` does not are exactly the one-base gaps' bases under the blocks, each lifted,
    a row derived from the block where the target writes another base (RM355), or left behind as
    `ref_mismatch_after_lift` by `core`."""
    ours, theirs = (Counter(lifted.loaded.blocks.select("chrom", "pos", "end_pos", "kind", "gq").collect().rows()) for lifted in (other, core))
    extra = theirs - ours
    assert not ours - theirs
    assert all(pos == end_pos for _, pos, end_pos, _, _ in extra)
    gaps = one_base_gap_bases(read_chain(chain).blocks)
    under = sum(
        sum(1 for g in gaps.get(chrom, ()) if pos - 1 <= g < end_pos)
        for chrom, pos, end_pos in resolved.blocks.select("chrom", "pos", "end_pos").collect().rows()
    )
    a, b = other.block_reasons, core.block_reasons
    assert a.get("no_chain_block", 0) - b.get("no_chain_block", 0) == under
    derived = [lifted.loaded.calls.filter(pl.col("evidence_basis") == "ref_block").select(pl.len()).collect().item() for lifted in (other, core)]
    assert under == extra.total() + derived[1] - derived[0] + b.get("ref_mismatch_after_lift", 0) - a.get("ref_mismatch_after_lift", 0)
    assert {reason: n for reason, n in a.items() if reason not in ("no_chain_block", "ref_mismatch_after_lift")} == {
        reason: n for reason, n in b.items() if reason not in ("no_chain_block", "ref_mismatch_after_lift")
    }


def write_fasta(path: Path, seqs: dict[str, str]) -> Path:
    path.write_text("".join(f">{name}\n{seq}\n" for name, seq in seqs.items()))
    return path


def lift_with(tmp_path: Path, lifter: Callable[..., Lifted] = liftover) -> Lifted:
    """Every case lifted by `lifter` (`liftover`, or another lift with its signature)."""
    store = ReferenceStore.open(tmp_path / "store")
    source = store.add_fasta(write_fasta(tmp_path / "s.fa", {"1": S1, "2": S2}), assembly_label="GRCh37")
    target = store.add_fasta(write_fasta(tmp_path / "t.fa", {"1": T1, "2": T2}), assembly_label="GRCh38")
    chain = tmp_path / "gap.chain"
    chain.write_text(chain_text())
    vcf = tmp_path / "source.g.vcf"
    vcf.write_text("\n".join([*HEADER, *records()]) + "\n")
    return lifter(resolve_ref(load(vcf), store, collection=source), chain, store, target=target)


GAP_BASE_ROWS = {"match", "site", "swap", "mismatch", "multi", "minus_swap"}
"""The rows on a one-base gap's base that `liftover` reads as aligned."""


@pytest.fixture
def lifted(tmp_path: Path) -> Lifted:
    return lift_with(tmp_path)


def fates(lifted: Lifted) -> dict[str, dict]:
    return {r["ids"][0]: r for r in lifted.report.collect().iter_rows(named=True)}


def calls(lifted: Lifted) -> dict[str, dict]:
    """The lifted rows by their source id; a row derived from a block's base (RM355) has none."""
    return {r["ids"][0]: r for r in lifted.loaded.calls.collect().iter_rows(named=True) if r["ids"]}


def test_a_snv_on_a_one_base_gap_lifts_where_the_target_has_its_ref(lifted: Lifted) -> None:
    at = GAP0["match"]
    fate, call = fates(lifted)["match"], calls(lifted)["match"]
    assert (fate["lift_reason"], fate["lift_chrom"], fate["lift_pos"], fate["lift_strand"], fate["lift_swapped"]) == (None, "1", image1(at) + 1, "+", False)
    assert (call["ref"], call["alts"], call["gt"]) == (T1[image1(at)], [other(s1(at))], [0, 1])
    # A site record with no ALT is a single-base row too.
    site = GAP0["block_same"]
    assert (fates(lifted)["site"]["lift_reason"], fates(lifted)["site"]["lift_pos"]) == (None, image1(site) + 1)
    assert (calls(lifted)["site"]["ref"], calls(lifted)["site"]["alts"]) == (T1[image1(site)], [])


def test_a_snv_whose_alt_is_the_targets_base_there_lifts_swapped(lifted: Lifted) -> None:
    at = GAP0["swap"]
    fate, call = fates(lifted)["swap"], calls(lifted)["swap"]
    assert (fate["lift_reason"], fate["lift_pos"], fate["lift_swapped"]) == (None, image1(at) + 1, True)
    assert call["ref"] == T1[image1(at)] == GAP_TARGET["swap"]
    assert (call["alts"], call["gt"]) == ([s1(at)], [0, 0])
    # The person's copies are the bases they were: both the target's own.
    alleles = [call["ref"], *call["alts"]]
    assert [alleles[i] for i in call["gt"]] == [GAP_TARGET["swap"]] * 2


def test_a_multiallelic_snv_on_a_one_base_gap_swaps_the_targets_base_into_ref(lifted: Lifted) -> None:
    at = GAP0["multi"]
    fate, call = fates(lifted)["multi"], calls(lifted)["multi"]
    assert (fate["lift_reason"], fate["lift_swapped"]) == (None, True)
    alleles = [call["ref"], *call["alts"]]
    assert call["ref"] == T1[image1(at)]
    assert sorted(alleles) == sorted([s1(at), MULTI_ALT, GAP_TARGET["multi"]])
    assert [alleles[i] for i in call["gt"]] == [MULTI_ALT, GAP_TARGET["multi"]]


def test_a_snv_whose_bases_the_target_has_neither_of_takes_the_targets_base_as_ref(lifted: Lifted) -> None:
    """Until RM352 such a row stayed behind as `ref_mismatch_after_lift`; the target's base is now added as REF,
    the row's own REF and ALT kept after it, and `0/1` becomes `1/2`: the same two bases."""
    at = GAP0["mismatch"]
    fate, call = fates(lifted)["mismatch"], calls(lifted)["mismatch"]
    assert (fate["lift_reason"], fate["lift_pos"], fate["lift_swapped"], fate["lift_ref_added"]) == (None, image1(at) + 1, False, True)
    assert call["ref"] == T1[image1(at)] == GAP_TARGET["mismatch"]
    assert (call["alts"], call["gt"]) == ([s1(at), MISMATCH_ALT], [1, 2])


def test_a_snv_on_the_minus_strand_gap_lifts_complemented_and_swapped(lifted: Lifted) -> None:
    fate, call = fates(lifted)["minus_swap"], calls(lifted)["minus_swap"]
    forward = len(P2) - 1 - G2
    assert (fate["lift_reason"], fate["lift_chrom"], fate["lift_pos"], fate["lift_strand"], fate["lift_swapped"]) == (None, "2", forward + 1, "-", True)
    assert call["ref"] == T2[forward] == comp(P2[G2])
    assert (call["alts"], call["gt"]) == ([comp(S2[G2])], [0, 0])


def test_an_indel_meeting_the_gap_is_not_read_through_it(lifted: Lifted) -> None:
    """Pins: where an indel goes in beside the gap, or what it takes out of it, is a question of the gap's
    bases, which steps 2b and 2c answer as before. An insertion anchored on the gap's base keeps its reason, and
    a deletion of that base, whose REF span ends in the gap, runs off a block as before."""
    found = fates(lifted)
    assert found["insertion"]["lift_reason"] == "no_chain_block"
    assert found["deletion"]["lift_reason"] == "split_across_blocks"


def test_a_base_another_chain_covers_lifts_by_that_chain(lifted: Lifted) -> None:
    """A chain whose block covers the gap's base says the base aligns elsewhere; the one-base gap is not
    read, so the base has one target, not two."""
    fate = fates(lifted)["covered"]
    assert (fate["lift_reason"], fate["lift_pos"], fate["lift_swapped"]) == (None, COVERED_AT + 1, False)


def test_a_base_two_chains_gaps_read_two_ways_has_no_one_target(lifted: Lifted) -> None:
    """Two chains each leave the base out as a one-base gap, at two offsets: read as aligned it has two targets,
    so neither reading is taken (charter 8), for the row and the block alike."""
    assert fates(lifted)["doubly"]["lift_reason"] == "multiple_targets"
    assert not any(p0 <= image1(GAP0["doubly"]) < p1 for chrom, p0, p1 in lifted_blocks(lifted) if chrom == "1")
    assert not any(p0 <= DOUBLY_AT + 3 < p1 for chrom, p0, p1 in lifted_blocks(lifted) if chrom == "1")


def test_a_longer_equal_gap_stays_unlifted(lifted: Lifted) -> None:
    """The control: a gap of two bases on both sides is not read, even where the target writes the source's
    own bases there."""
    found = fates(lifted)
    assert GAP_TARGET["two"] == S1[GAP0["two"] : GAP0["two"] + 2]
    assert found["two_first"]["lift_reason"] == found["two_second"]["lift_reason"] == "no_chain_block"


def lifted_blocks(lifted: Lifted) -> set[tuple[str, int, int]]:
    return {(r["chrom"], r["pos"] - 1, r["end_pos"]) for r in lifted.loaded.blocks.collect().iter_rows(named=True)}


def test_a_block_over_a_one_base_gap_is_cut_there_and_the_base_is_compared(lifted: Lifted) -> None:
    pieces = lifted_blocks(lifted)
    same, differs, two = GAP0["block_same"], GAP0["block_differs"], GAP0["two"]
    # The base the target writes as the source does lifts as a piece of its own, never merged with its neighbours.
    assert {("1", image1(same) - 5, image1(same)), ("1", image1(same), image1(same) + 1), ("1", image1(same) + 1, image1(same) + 6)} <= pieces
    # Where the target writes another base, the block's reference is not the target's there: the base leaves the
    # block, and the person's base there is a variant on the target, derived from the block (RM355; its ploidy the
    # contig's calls', all diploid, the block stating no likelihoods).
    assert {("1", image1(differs) - 5, image1(differs)), ("1", image1(differs) + 1, image1(differs) + 6)} <= pieces
    assert not any(p0 <= image1(differs) < p1 for chrom, p0, p1 in pieces if chrom == "1")
    (derived,) = [r for r in lifted.loaded.calls.collect().iter_rows(named=True) if r["evidence_basis"] == "ref_block"]
    assert (derived["chrom"], derived["pos"], derived["ref"], derived["alts"], derived["gt"]) == (
        "1", image1(differs) + 1, GAP_TARGET["block_differs"], [s1(differs)], [1, 1]
    )
    # The two-base gap is not read: its bases are in no piece.
    assert not any(p0 < image1(two) + 2 and image1(two) < p1 for chrom, p0, p1 in pieces if chrom == "1")
    assert lifted.block_reasons == {"multiple_targets": 1, "no_chain_block": 2}
    assert any("block base(s) in a gap of exactly one base" in w for w in lifted.loaded.warnings)


def test_the_warning_counts_the_bases_read_through_a_one_base_gap(lifted: Lifted) -> None:
    # match, site, swap, mismatch, multi, minus_swap: six rows; block_same's and block_differs' bases: two.
    (line,) = [w for w in lifted.loaded.warnings if "read as aligned, at the offset" in w]
    assert "6 single-base row(s) and 2 block base(s)" in line


def test_pyliftover_has_no_place_for_a_one_base_gaps_base(tmp_path: Path) -> None:
    """The agreement with pyliftover's reading of the chain expects these bases as ours alone: pyliftover,
    as UCSC's liftOver, gives a base in a gap no target."""
    pyliftover = pytest.importorskip("pyliftover")
    path = tmp_path / "gap.chain"
    path.write_text(chain_text())
    lifter = pyliftover.LiftOver(str(path))
    assert lifter.convert_coordinate("1", GAP0["match"]) == []
    assert lifter.convert_coordinate("2", G2) == []
    assert lifter.convert_coordinate("1", GAP0["match"] - 1) == [("1", image1(GAP0["match"] - 1), "+", 1000)]
    # `lift_positions` reads no sequence that could check the base, so it keeps `chain_gap` there.
    frame = pl.DataFrame({"chrom": ["1"], "pos": [GAP0["match"] + 1]})
    assert lift_positions(frame, path).positions["lift_reason"].to_list() == ["chain_gap"]
