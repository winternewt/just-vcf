"""RM335: `liftover` where the two assemblies differ inside an indel's repeat, or under a reference block.

A tiny synthetic pair of assemblies: flanks of seeded random bases around a run of `T`s that is one base
longer on one side than on the other, and a chain with a one-base gap in the run, at its start, middle or
end. A person's indel in the run is judged by what it spells: each GT copy is written out from the source
reference and the source row, and again from the target reference and the lifted row, over a window
whose flanks the chain maps base for base; the two must be one sequence. The expected rows are never the
code's own strings: they are read off the person's haplotypes.
"""

import random
from collections import Counter
from pathlib import Path

import pytest

from just_vcf import ReferenceStore, liftover, load, normalize, resolve_ref

rng = random.Random(335)


def random_bases(n: int, avoid: str = "") -> str:
    return "".join(rng.choice([b for b in "ACGT" if b not in avoid]) for _ in range(n))


def revcomp(text: str) -> str:
    return text[::-1].translate(str.maketrans("ACGT", "TGCA"))


# Flanks that cannot extend the run: the base before it is G, the base after it A.
LEFT, RIGHT = random_bases(99) + "G", "A" + random_bases(99)
RUN0 = len(LEFT)
"""0-based source position of the run's first T (the G before it is `RUN0 - 1`)."""
SHORT, LONG = LEFT + "T" * 4 + RIGHT, LEFT + "T" * 5 + RIGHT
FLANK = 10
"""Bases of mapped flank either side of the run in the window the haplotypes are spelled over."""

HEADER = [
    "##fileformat=VCFv4.2",
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
    '##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Block minimum depth">',
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
    '##ALT=<ID=NON_REF,Description="Any other allele">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
]


def lift(tmp_path: Path, source_seq: str, target_seq: str, chain: str, records: list[str]):
    store = ReferenceStore.open(tmp_path / "store")
    source = store.add_fasta(_fasta(tmp_path / "s.fa", source_seq), assembly_label="GRCh37")
    target = store.add_fasta(_fasta(tmp_path / "t.fa", target_seq), assembly_label="GRCh38")
    path = tmp_path / "one.chain"
    path.write_text(chain)
    vcf = tmp_path / "one.vcf"
    vcf.write_text("\n".join([HEADER[0], f"##contig=<ID=1,length={len(source_seq)}>", *HEADER[1:], *records]) + "\n")
    lifted = liftover(resolve_ref(load(vcf), store, collection=source), path, store, target=target)
    return store, lifted


def _fasta(path: Path, seq: str) -> Path:
    path.write_text(f">1\n{seq}\n")
    return path


def record(pos: int, ref: str, alt: str, gt: str, name: str) -> str:
    return f"1\t{pos}\t{name}\t{ref}\t{alt}\t50\tPASS\t.\tGT\t{gt}"


def gap_chain(source_len: int, target_len: int, at: int, dt: int, dq: int, minus: bool) -> str:
    """One chain mapping the whole source to the whole target with one gap: the block before it ends at
    0-based source `at`, then `dt` source-only and `dq` target-only bases."""
    strand = "-" if minus else "+"
    return f"chain 100 1 {source_len} + 0 {source_len} 1 {target_len} {strand} 0 {target_len} 1\n{at} {dt} {dq}\n{source_len - at - dt}\n\n"


def oriented(plus_target: str, minus: bool) -> str:
    """The target contig as stored: the chain's strand of it is `plus_target`."""
    return revcomp(plus_target) if minus else plus_target


def spelled(seq: str, w0: int, w1: int, pos: int, alleles: list[str], gt: list[int]) -> list[str]:
    """Each GT copy over 0-based `[w0, w1)` of `seq`, the row's allele put in at 1-based `pos` over REF's span."""
    ref = alleles[0]
    assert seq[pos - 1 : pos - 1 + len(ref)] == ref, "REF is the reference's"
    assert w0 <= pos - 1 and pos - 1 + len(ref) <= w1, "the window holds the row"
    return sorted(seq[w0 : pos - 1] + alleles[g] + seq[pos - 1 + len(ref) : w1] for g in gt)


def target_window(target_len: int, w0: int, w1: int, minus: bool) -> tuple[int, int]:
    """A window given on the chain's strand of the target, on the target as stored."""
    return (target_len - w1, target_len - w0) if minus else (w0, w1)


def person(source_seq: str, pos: int, ref: str, alt: str, gt: list[int], minus: bool) -> list[str]:
    """The person's copies from the source, as the target's stored strand reads them: the source window's
    flanks are the chain's strand of the target window's, so they are the same bases."""
    w0, w1 = RUN0 - 1 - FLANK, len(source_seq) - len(RIGHT) + 1 + FLANK
    copies = spelled(source_seq, w0, w1, pos, [ref, alt], gt)
    return sorted(revcomp(c) if minus else c for c in copies)


def stated(target_seq: str, lifted_row: dict, minus: bool) -> list[str]:
    """The copies the lifted row states, over the target window matching the source's."""
    plus_len = len(target_seq)
    w0, w1 = target_window(plus_len, RUN0 - 1 - FLANK, plus_len - len(RIGHT) + 1 + FLANK, minus)
    return spelled(target_seq, w0, w1, lifted_row["pos"], [lifted_row["ref"], *lifted_row["alts"]], lifted_row["gt"])


GAP_AT = {"start": 0, "middle": 2, "end": 4}
"""Where in the run the one-base gap sits, as an offset from the run's first base."""


@pytest.mark.parametrize("minus", [False, True], ids=["plus", "minus"])
@pytest.mark.parametrize("where", sorted(GAP_AT))
@pytest.mark.parametrize("gt", ["1/1", "0/1"])
def test_an_insertion_in_a_run_the_target_has_longer_spells_the_persons_run(tmp_path: Path, where: str, gt: str, minus: bool) -> None:
    """The pm's case: source `TTTT`, target `TTTTT`, the person `G>GT` (five Ts on the ALT copy). The
    target's run is the person's, so the lifted row says so: on the target the person's five Ts are the
    reference, whatever the genotype, wherever the chain puts its gap, on either strand."""
    target_plus = LONG
    target = oriented(target_plus, minus)
    chain = gap_chain(len(SHORT), len(LONG), RUN0 + GAP_AT[where], 0, 1, minus)
    g = [int(x) for x in gt.split("/")]
    _, lifted = lift(tmp_path, SHORT, target, chain, [record(RUN0, "G", "GT", gt, "pm")])
    (report,) = lifted.report.collect().iter_rows(named=True)
    assert report["lift_reason"] is None, report["lift_reason"]
    assert report["lift_swapped"] is True
    (row,) = lifted.loaded.calls.collect().iter_rows(named=True)
    assert stated(target, row, minus) == person(SHORT, RUN0, "G", "GT", g, minus)
    # REF is the target's, and the copies index [ref] + alts as before.
    assert row["ref"] == target[row["pos"] - 1 : row["pos"] - 1 + len(row["ref"])]
    alleles = [row["ref"], *row["alts"]]
    assert [alleles[i] for i in row["gt"]] == row["gt_alleles"]
    assert any("repeat" in w for w in lifted.loaded.warnings)


@pytest.mark.parametrize("minus", [False, True], ids=["plus", "minus"])
@pytest.mark.parametrize("where", sorted(GAP_AT))
def test_a_deletion_in_a_run_the_target_has_shorter_spells_the_persons_run(tmp_path: Path, where: str, minus: bool) -> None:
    """The mirror: source `TTTTT`, target `TTTT` (one source-only T at the run's start, middle or end),
    the person `GT>G` 1/1, four Ts on both copies: the target's own run."""
    target = oriented(SHORT, minus)
    chain = gap_chain(len(LONG), len(SHORT), RUN0 + GAP_AT[where], 1, 0, minus)
    _, lifted = lift(tmp_path, LONG, target, chain, [record(RUN0, "GT", "G", "1/1", "mirror")])
    (report,) = lifted.report.collect().iter_rows(named=True)
    assert report["lift_reason"] is None, report["lift_reason"]
    (row,) = lifted.loaded.calls.collect().iter_rows(named=True)
    assert stated(target, row, minus) == person(LONG, RUN0, "GT", "G", [1, 1], minus)
    assert sorted(row["gt"]) == [0, 0]


@pytest.mark.parametrize("minus", [False, True], ids=["plus", "minus"])
@pytest.mark.parametrize("where", sorted(GAP_AT))
def test_an_allele_the_target_matches_by_no_haplotype_takes_the_targets_run_as_ref(tmp_path: Path, where: str, minus: bool) -> None:
    """`G>GTT` (six Ts) against a target of five: neither the person's REF copy (four) nor the ALT is the
    target's run. Carried as written it would lift as `G>GTT` over five Ts (seven); until RM352 it stayed behind.
    The target's run is now added as REF and both of the person's copies kept as ALTs, so the row spells the
    person's four and six Ts, `0/1` becoming `1/2`, and names no allele the caller did not weigh. So does `T>TC` on
    the run's last T, whose C goes before or after the target's extra T by where the chain happens to put its gap
    (SCHEMA.md's "Not changed" bullet until 0.2.0): the person's copies are four Ts, and four with the C after them,
    and that is what the lifted row states, wherever the gap, on either strand."""
    target = oriented(LONG, minus)
    chain = gap_chain(len(SHORT), len(LONG), RUN0 + GAP_AT[where], 0, 1, minus)
    cases = {"six": (RUN0, "G", "GTT"), "beside": (RUN0 + 4, "T", "TC")}
    records = [record(pos, ref, alt, "0/1", name) for name, (pos, ref, alt) in cases.items()]
    _, lifted = lift(tmp_path, SHORT, target, chain, records)
    report = {r["ids"][0]: r for r in lifted.report.collect().iter_rows(named=True)}
    assert {name: (r["lift_reason"], r["lift_swapped"], r["lift_ref_added"]) for name, r in report.items()} == {name: (None, False, True) for name in cases}
    calls = {r["ids"][0]: r for r in lifted.loaded.calls.collect().iter_rows(named=True)}
    for name, (pos, ref, alt) in cases.items():
        row = calls[name]
        assert stated(target, row, minus) == person(SHORT, pos, ref, alt, [0, 1], minus), name
        assert row["gt"] == [1, 2] and row["ref"] == target[row["pos"] - 1 : row["pos"] - 1 + len(row["ref"])], name
        alleles = [row["ref"], *row["alts"]]
        assert [alleles[i] for i in row["gt"]] == row["gt_alleles"], name
    assert any(w.startswith("2 lifted row(s) had a target REF that is none of their alleles") for w in lifted.loaded.warnings)


@pytest.mark.parametrize("where", sorted(GAP_AT))
def test_a_target_run_holding_an_n_is_no_allele_to_add(tmp_path: Path, where: str) -> None:
    """The control: where the target's bases over the window hold an `N`, the target does not say what its run is,
    so there is no sequence to add as REF. The indel stays behind as `gap_in_change`, as it did before RM352."""
    target = LEFT + "TTNTT" + RIGHT
    chain = gap_chain(len(SHORT), len(target), RUN0 + GAP_AT[where], 0, 1, False)
    _, lifted = lift(tmp_path, SHORT, target, chain, [record(RUN0, "G", "GT", "0/1", "five")])
    (report,) = lifted.report.collect().iter_rows(named=True)
    assert report["lift_reason"] == "gap_in_change"
    assert lifted.loaded.calls.collect().height == 0


def test_indels_away_from_the_runs_difference_lift_as_before(tmp_path: Path) -> None:
    """Controls, which pass before the fix too: an insertion and a deletion in the left flank and in
    the right flank, far from the gap, keep their alleles and move by the chain's offset alone; and so
    does a deletion of the A after the run, whose room is that one base, beside the run's last T."""
    chain = gap_chain(len(SHORT), len(LONG), RUN0 + 2, 0, 1, False)

    def plain(at: int) -> bool:
        """An insertion of C after `at` and a deletion of the base after `at + 10` each have one place."""
        return "C" not in SHORT[at : at + 2] and len(set(SHORT[at + 10 : at + 13])) == 3

    x = next(at for at in range(20, 60) if plain(at))
    y = next(at for at in range(len(SHORT) - 60, len(SHORT) - 20) if plain(at))
    records = [
        record(x + 1, SHORT[x], SHORT[x] + "C", "0/1", "left_ins"),
        record(x + 11, SHORT[x + 10 : x + 12], SHORT[x + 10], "1/1", "left_del"),
        record(y + 1, SHORT[y], SHORT[y] + "C", "0/1", "right_ins"),
        record(y + 11, SHORT[y + 10 : y + 12], SHORT[y + 10], "1/1", "right_del"),
        record(RUN0 + 4, "TA", "T", "0/1", "after_run"),
    ]
    assert SHORT[RUN0 + 3 : RUN0 + 5] == "TA" and SHORT[RUN0 + 5] != "A"
    _, lifted = lift(tmp_path, SHORT, LONG, chain, sorted(records, key=lambda line: int(line.split("\t")[1])))
    assert lifted.reasons == {}
    calls = {r["ids"][0]: r for r in lifted.loaded.calls.collect().iter_rows(named=True)}
    source = {line.split("\t")[2]: line.split("\t") for line in records}
    for name, (_, pos, _, ref, alt, *_rest) in source.items():
        shift = 1 if int(pos) - 1 >= RUN0 + 2 else 0
        assert (calls[name]["pos"], calls[name]["ref"], calls[name]["alts"]) == (int(pos) + shift, ref, [alt]), name


def test_a_lifted_repeat_row_normalizes_to_the_targets_spelling(tmp_path: Path) -> None:
    """After `normalize` on the lifted facet the pm's het is the target's left-aligned deletion of one T
    from its five, `GT>G`, the person's four-T copy as the ALT."""
    chain = gap_chain(len(SHORT), len(LONG), RUN0 + 4, 0, 1, False)
    store, lifted = lift(tmp_path, SHORT, LONG, chain, [record(RUN0, "G", "GT", "0/1", "pm")])
    (row,) = normalize(lifted.loaded, store).calls.collect().iter_rows(named=True)
    assert (row["pos"], row["ref"], row["alts"], sorted(row["gt"])) == (RUN0, "GT", ["G"], [0, 1])


NEST_SOURCE = list(random_bases(2000))
NEST_SOURCE[524:530] = "GCACAT"
NEST_SOURCE = "".join(NEST_SOURCE)
NESTED = (500, 560)
"""Source stretch a second chain maps, inside the first chain's gap."""


@pytest.mark.parametrize("outer", ["two_sided", "large"])
def test_indels_in_a_chain_nested_in_another_chains_gap_lift_as_before(tmp_path: Path, outer: str) -> None:
    """Controls, which pass before the fix too: chain 1 maps source 0..400 and 1,400..1,900 around a gap
    (two-sided and under `ROLLED_GAP`, or a source-only one over it), and chain 2 maps source 500..560,
    inside that gap, to a place of its own. An insertion and a deletion in a short repeat there lift
    through chain 2, as written: chain 1's gap is no gap of the chain they lift through."""
    a, b = (400, 1400)
    gap_bases = random_bases(300 if outer == "two_sided" else 0)
    if outer == "two_sided":
        a, b = 400, 700
    target = NEST_SOURCE[:a] + gap_bases + NEST_SOURCE[b:1900] + random_bases(50) + NEST_SOURCE[NESTED[0] : NESTED[1]] + random_bases(50)
    q2 = len(NEST_SOURCE[:a] + gap_bases + NEST_SOURCE[b:1900]) + 50
    n = len(NEST_SOURCE)
    chain = (
        f"chain 1000 1 {n} + 0 1900 1 {len(target)} + 0 {q2 - 50} 1\n{a} {b - a} {len(gap_bases)}\n{1900 - b}\n\n"
        f"chain 500 1 {n} + {NESTED[0]} {NESTED[1]} 1 {len(target)} + {q2} {q2 + 60} 2\n60\n\n"
    )
    x = next(at for at in range(505, 520) if "C" not in NEST_SOURCE[at : at + 2])
    records = [record(x + 1, NEST_SOURCE[x], NEST_SOURCE[x] + "C", "0/1", "ins"), record(525, "GCA", "G", "1/1", "del")]
    _, lifted = lift(tmp_path, NEST_SOURCE, target, chain, records)
    assert lifted.reasons == {}
    calls = {r["ids"][0]: (r["pos"], r["ref"], r["alts"]) for r in lifted.loaded.calls.collect().iter_rows(named=True)}
    shift = q2 - NESTED[0]
    assert calls == {"ins": (x + 1 + shift, NEST_SOURCE[x], [NEST_SOURCE[x] + "C"]), "del": (525 + shift, "GCA", ["G"])}


BLOCK_SOURCE = random_bases(200)
DIFF, BETWEEN_DIFF, NO_CALL_DIFF = 120, 145, 170
"""0-based source positions whose base the target writes otherwise: one under a `ref` block, one between two
`ref` blocks, under none, and one under a `no_call` block."""
BLOCK_TARGET_PLUS = "".join(random_bases(1, avoid=b) if i in (DIFF, BETWEEN_DIFF, NO_CALL_DIFF) else b for i, b in enumerate(BLOCK_SOURCE))


@pytest.mark.parametrize("minus", [False, True], ids=["plus", "minus"])
def test_a_reference_block_leaves_the_base_the_assemblies_differ_at(tmp_path: Path, minus: bool) -> None:
    """A `ref` block over source 101..140 holds the base at 121, which the target writes otherwise: the
    block is cut there; on either side it lifts as before. Since RM355 the base is the variant the block
    implies there, a `calls` row at the block's GT ploidy, never left behind (`tests/test_liftover_derived.py`
    has the cases). A `ref` block over 151..158 lifts whole: the base at 146 between the two differs, but no
    block covers it, and it gives no row. A no-call block over 161..180, whose base 171 differs too, claims no
    base, lifts whole, and gives no row."""
    target = oriented(BLOCK_TARGET_PLUS, minus)
    strand = "-" if minus else "+"
    chain = f"chain 100 1 200 + 0 200 1 200 {strand} 0 200 1\n200\n\n"
    records = [
        f"1\t101\tref_block\t{BLOCK_SOURCE[100]}\t<NON_REF>\t.\t.\tEND=140\tGT:GQ:MIN_DP\t0/0:30:12",
        f"1\t151\tref_after\t{BLOCK_SOURCE[150]}\t<NON_REF>\t.\t.\tEND=158\tGT:GQ:MIN_DP\t0/0:20:9",
        f"1\t161\tno_call\t{BLOCK_SOURCE[160]}\t<NON_REF>\t.\t.\tEND=180\tGT:GQ:MIN_DP\t./.:.:.",
    ]
    _, lifted = lift(tmp_path, BLOCK_SOURCE, target, chain, records)

    def image(lo: int, hi: int) -> tuple[int, int]:
        """1-based source lo..hi as 1-based target start..end."""
        return (200 - hi + 1, 200 - lo + 1) if minus else (lo, hi)

    blocks = lifted.loaded.blocks.collect()
    got = sorted((r["pos"], r["end_pos"], r["kind"]) for r in blocks.iter_rows(named=True))
    expected = sorted([(*image(101, DIFF), "ref"), (*image(DIFF + 2, 140), "ref"), (*image(151, 158), "ref"), (*image(161, 180), "no_call")])
    assert got == expected
    assert lifted.block_reasons == {}
    (derived,) = lifted.loaded.calls.collect().iter_rows(named=True)
    at = image(DIFF + 1, DIFF + 1)[0]
    target_base, source_base = (revcomp(BLOCK_TARGET_PLUS[DIFF]), revcomp(BLOCK_SOURCE[DIFF])) if minus else (BLOCK_TARGET_PLUS[DIFF], BLOCK_SOURCE[DIFF])
    assert (derived["pos"], derived["ref"], derived["alts"], derived["gt"], derived["evidence_basis"]) == (at, target_base, [source_base], [1, 1], "ref_block")
    # Every source base is in a lifted block or the derived row.
    assert sum(e - p + 1 for p, e, _ in got) + 1 == 40 + 8 + 20
    assert Counter(kind for *_, kind in got) == {"ref": 3, "no_call": 1}
