"""A chip's markers against a panel's site table (RM366): requirements A1 to A8, tests T1, T3 and T4's reporting half.

Most cases build the facet's frames by hand: `resolve_ref` gives no strand answer below 200 heterozygous rows, so a small
file read through it cannot reach the cases of a checked strand. The last part goes through the loader itself.
"""

import random
from collections import Counter, defaultdict
from pathlib import Path

import polars as pl
import pytest

from just_vcf import ReferenceStore, load, resolve_ref
from just_vcf.imputation.contract import MARKER_REPORT, PANEL_SITES, TARGET, MarkerReason
from just_vcf.imputation import markers as marker_module
from just_vcf.imputation.markers import ALLELE_KEYS, KIND_UNKNOWN, MARKER_COUNTS, MARKER_PLACES, TESTED, MarkerFit, allele_keys, fit_markers
from just_vcf.liftover import KEEPS_INDEL_CODES_SINCE
from just_vcf.links import derived_links
from just_vcf.loading import Loaded
from just_vcf.normalize import normalize
from just_vcf.schema import BLOCKS, CALLS, FACETS, LINKS, canonical_order, conform, empty
from test_probes import coded_export, deletion, export, insertion, probe_row, write_manifest
from test_reference import SEQ, write_fasta

P = 1_000
R = MarkerReason


def sites(*records: tuple) -> pl.DataFrame:
    """`(pos, ref, alt[, ac[, chrom]])` as a panel's site table, in the order given; `an` is 100 throughout."""
    rows = []
    for pos, ref, alt, *rest in records:
        ac, chrom = (*rest, *(10, "22")[len(rest) :])
        rows.append({"chrom": chrom, "pos": pos, "ref": ref, "alt": alt, "kind": "snv" if len(ref) == len(alt) == 1 else "indel", "ac": ac, "an": 100})
    return conform(pl.LazyFrame(rows, schema={name: PANEL_SITES[name] for name in rows[0]}), PANEL_SITES).collect()


def marker(pos: int, alleles: list[str | None] | None, ref: str | None = "A", *, chrom: str = "22", text: str | None = None, **slots) -> dict:
    """One `calls` row as `resolve_ref` leaves an array's: ALTs and indexes derived from the alleles, and nothing resolved
    where no allele was called or `ref` is None."""
    called = [allele for allele in alleles or [] if allele is not None]
    row = {
        "facet_id": "f", "chrom": chrom, "pos": pos, "end_pos": pos, "ids": [f"rs{pos}"], "gt_alleles": alleles, "source_ref_read": False,
        "source_gt": text if text is not None else "".join(allele or "-" for allele in alleles or []), "ref": None, "alts": None, "gt": None,
    }  # fmt: skip
    if called and ref is not None:
        alts = sorted(set(called) - {ref})
        row |= {"ref": ref, "alts": alts, "gt": [None if a is None else [ref, *alts].index(a) for a in alleles]}
    return row | slots


def chip(*rows: dict, strand: str | None = "forward", **facet) -> Loaded:
    frame = pl.LazyFrame(list(rows), schema={name: CALLS[name] for name in rows[0]}) if rows else empty(CALLS)
    stated = {
        "facet_id": "f", "format_id": "23andme", "family": "genotype_table", "assembly_label": "GRCh38", "ref_seqcol_digest": "SQ.synthetic",
        "callset_type": "array", "strand_check": strand,
    } | facet  # fmt: skip
    facets = conform(pl.LazyFrame([stated], schema={name: FACETS[name] for name in stated}), FACETS)
    return Loaded(facets=facets, calls=canonical_order(conform(frame, CALLS)), blocks=empty(BLOCKS))


def alternates(**by_row: str | None) -> pl.DataFrame:
    return pl.DataFrame({"source_row": [int(key[1:]) for key in by_row], "alt": list(by_row.values())}, schema=TESTED)


def only(fit: MarkerFit) -> dict:
    return fit.report.row(0, named=True)


def outcome(row: dict) -> tuple:
    """What a table row decides: the reason, whether the call answers, and the record and copies sent."""
    return row["reason"], row["valid_call"], (row["ref"], row["alt"], row["copies"]) if row["sent"] else None


def assert_adds_up(fit: MarkerFit, loaded: Loaded) -> None:
    """T3 and the target's own promises, from the frames alone."""
    calls = canonical_order(loaded.calls).collect()
    report, target = fit.report, fit.target
    assert dict(report.schema) == dict(MARKER_REPORT) and dict(target.schema) == dict(TARGET) and dict(fit.counts.schema) == dict(MARKER_COUNTS)
    assert report["source_row"].to_list() == list(range(calls.height))
    assert report["pos"].to_list() == calls["pos"].to_list()
    assert dict(fit.places.schema) == dict(MARKER_PLACES) and fit.places.select("source_row", "chrom", "pos").equals(report.select("source_row", "chrom", "pos"))
    assert report["chrom"].to_list() == calls["chrom"].to_list(), "the report keeps the facet's contigs"
    assert (report["sent"] == report["reason"].is_null()).all(), "exactly one reason where not sent, none where sent"
    named = report.select("sent", pl.all_horizontal(pl.col("ref", "alt", "copies").is_not_null()).alias("all"), pl.any_horizontal(pl.col("ref", "alt", "copies").is_not_null()).alias("any"))
    assert (named["all"] == named["sent"]).all() and (named["any"] == named["sent"]).all(), "a record is named where one was sent, and only there"
    assert set(target["source_row"]) == set(report.filter("sent")["source_row"]) and target["source_row"].n_unique() == target.height
    totals = fit.totals()
    reasons = {reason.value: totals[reason.value] for reason in MarkerReason}
    assert totals["total"] == calls.height == totals["sent"] + sum(reasons.values())
    assert reasons == {reason.value: report.filter(pl.col("reason") == reason.value).height for reason in MarkerReason}


# --- one marker against the panel (DESIGN 3) ------------------------------------------------------


G, C, T = (P, "A", "G", 5), (P, "A", "C", 40), (P, "A", "T", 20)
INSERTED, DELETED = (P, "A", "AT", 30), (P, "AT", "A", 30)
ELSEWHERE = (P + 1, "C", "T")

ONE_MARKER = {
    "row 1, a call": (marker(P, ["A", "G"]), [ELSEWHERE], {}, (R.POSITION_NOT_IN_PANEL, True, None)),
    "row 1, a no-call": (marker(P, [None, None]), [ELSEWHERE], {}, (R.POSITION_NOT_IN_PANEL, False, None)),
    "row 1, an unresolved call": (marker(P, ["A", "G"], None), [ELSEWHERE], {}, (R.POSITION_NOT_IN_PANEL, False, None)),
    "row 1, strand unchecked": (marker(P, ["G", "G"]), [ELSEWHERE], {"strand": None}, (R.POSITION_NOT_IN_PANEL, False, None)),
    "row 1, strand unchecked but safe": (marker(P, ["A", "G"]), [ELSEWHERE], {"strand": None}, (R.POSITION_NOT_IN_PANEL, True, None)),
    "row 1, two on one copy": (marker(P, ["A", "G"]), [ELSEWHERE], {"one_copy": ["22"]}, (R.POSITION_NOT_IN_PANEL, False, None)),
    "row 2, a no-call": (marker(P, [None, None]), [G], {}, (R.NO_CALL, False, None)),
    "row 2, half a call": (marker(P, ["G", None]), [G], {}, (R.NO_CALL, False, None)),
    "row 2, one letter where there are two copies": (marker(P, ["G"]), [G], {}, (R.NO_CALL, False, None)),
    "row 3": (marker(P, ["A", "G"], None), [G], {}, (R.UNRESOLVED_BY_LOADER, False, None)),
    "row 3a": (marker(P, ["A", "G"]), [G], {"one_copy": ["22"]}, (R.TWO_ALLELES_ONE_COPY, False, None)),
    "row 4, only R": (marker(P, ["A", "A"]), [G], {"strand": None}, (R.STRAND_UNCHECKED, False, None)),
    "row 4, two others": (marker(P, ["C", "G"]), [G, C], {"strand": None}, (R.STRAND_UNCHECKED, False, None)),
    "row 4 does not hold for R and another": (marker(P, ["G", "A"]), [G], {"strand": None}, (None, True, ("A", "G", 1))),
    "a mixed strand with the call kept": (marker(P, ["G", "G"]), [G], {"strand": "mixed"}, (None, True, ("A", "G", 2))),
    "row 5": (marker(P, ["C", "G"]), [G, C], {}, (R.TWO_ALTERNATES, True, None)),
    "row 6, one copy of it": (marker(P, ["A", "G"]), [C, T], {}, (R.ALLELE_NOT_IN_PANEL, True, None)),
    "row 6, two copies of it": (marker(P, ["G", "G"]), [C], {}, (R.ALLELE_NOT_IN_PANEL, True, None)),
    "row 6, only an insertion there": (marker(P, ["A", "G"]), [INSERTED], {}, (R.ALLELE_NOT_IN_PANEL, True, None)),
    "row 7": (marker(P, ["A", "G"]), [C, G, T], {}, (None, True, ("A", "G", 1))),
    "row 7, written the other way": (marker(P, ["G", "A"]), [C, G, T], {}, (None, True, ("A", "G", 1))),
    "row 8": (marker(P, ["G", "G"]), [C, G, T], {}, (None, True, ("A", "G", 2))),
    "row 8, one copy": (marker(P, ["G"]), [G], {"one_copy": ["22"]}, (None, True, ("A", "G", 1))),
    "row 8, one copy written twice": (marker(P, ["G", "G"]), [G], {"one_copy": ["22"]}, (None, True, ("A", "G", 1))),
    "row 9": (marker(P, ["A", "A"]), [C, G, T], {"tested": alternates(r0="G")}, (None, True, ("A", "G", 0))),
    "row 10": (marker(P, ["A", "A"]), [C, T], {"tested": alternates(r0="G")}, (R.ALLELE_NOT_IN_PANEL, True, None)),
    "row 11": (marker(P, ["A", "A"]), [G, C, T, INSERTED], {}, (None, True, ("A", "C", 0))),
    "row 11, a null tested allele": (marker(P, ["A", "A"]), [G, C], {"tested": alternates(r0=None)}, (None, True, ("A", "C", 0))),
    "row 11, one copy": (marker(P, ["A"]), [G], {"one_copy": ["22"]}, (None, True, ("A", "G", 0))),
    "row 12": (marker(P, ["A", "A"]), [INSERTED, DELETED], {}, (R.TESTED_ALLELE_UNKNOWN, True, None)),
}


@pytest.mark.parametrize("name", ONE_MARKER)
def test_each_row_of_the_marker_table_gives_its_action_reason_and_validity(name: str) -> None:
    """T1: DESIGN 3, and the one-copy rows of 6."""
    row, records, given, expected = ONE_MARKER[name]
    given = dict(given)
    loaded = chip(row, strand=given.pop("strand", "forward"))
    fit = fit_markers(loaded, sites(*records), **given)
    reason, valid, sent = expected
    assert outcome(only(fit)) == (reason.value if reason else None, valid, sent)
    assert_adds_up(fit, loaded)


def test_every_reason_for_a_single_marker_has_a_case() -> None:
    seen = {expected[0] for *_, expected in ONE_MARKER.values()} - {None}
    assert seen == {reason for reason in MarkerReason if not reason.value.startswith("duplicate_")}


def test_a_wrong_strand_homozygote_is_withheld_when_strand_was_never_checked() -> None:
    """T1, A2: G is a real alternate here, so nothing but the missing strand answer can stop it. The control is the same
    marker with a strand answer, which is sent."""
    row, records = marker(P, ["G", "G"]), sites(C, G, T)
    unchecked = only(fit_markers(chip(row, strand=None), records))
    checked = only(fit_markers(chip(row, strand="forward"), records))
    assert outcome(unchecked) == ("strand_unchecked", False, None)
    assert outcome(checked) == (None, True, ("A", "G", 2))


def test_an_equal_frequency_is_settled_by_the_panels_order() -> None:
    row = marker(P, ["A", "A"])
    for first, second in (("G", "T"), ("T", "G")):
        assert only(fit_markers(chip(row), sites((P, "A", first, 20), (P, "A", second, 20))))["alt"] == first


def test_a_reference_base_the_panel_does_not_share_is_a_disagreement() -> None:
    """A2: the panel's base changes at the position are stated against another base."""
    assert outcome(only(fit_markers(chip(marker(P, ["A", "A"])), sites((P, "C", "G"))))) == ("allele_not_in_panel", True, None)


# --- insertions and deletions (A3) ------------------------------------------------------------------


def test_a_resolved_insertion_is_sent_on_its_own_record() -> None:
    het = marker(P, ["AT", "A"], text="ID")
    assert outcome(only(fit_markers(chip(het), sites(G, INSERTED)))) == (None, True, ("A", "AT", 1))
    deletion_ = marker(P, ["A", "A"], "AT", text="DD")
    assert outcome(only(fit_markers(chip(deletion_), sites(INSERTED, DELETED)))) == (None, True, ("AT", "A", 2))


def test_a_marker_without_the_insertion_says_nothing_about_a_base_change() -> None:
    """A3: resolved, `DD` at an insertion site has a one-base REF and no ALT, as a homozygous base change does. Only its text
    tells them apart, and the base change beside it is the control."""
    codes, letters = marker(P, ["A", "A"], text="DD"), marker(P, ["A", "A"])
    assert outcome(only(fit_markers(chip(codes), sites(G, INSERTED)))) == ("tested_allele_unknown", True, None)
    assert outcome(only(fit_markers(chip(letters), sites(G, INSERTED)))) == (None, True, ("A", "G", 0))
    known = fit_markers(chip(codes), sites(G, INSERTED), tested=alternates(r0="AT"))
    assert outcome(only(known)) == (None, True, ("A", "AT", 0))


def test_a_base_change_and_an_insertion_at_one_position_are_judged_apart() -> None:
    """A3: neither is a repeat of the other, and each goes on its own record."""
    loaded = chip(marker(P, ["A", "A"]), marker(P, ["A", "AT"], text="DI"))
    fit = fit_markers(loaded, sites(INSERTED, G))
    assert fit.target.select("alt", "copies").rows() == [("AT", 1), ("G", 0)]
    assert_adds_up(fit, loaded)


# --- several markers at one position (DESIGN 2) ----------------------------------------------------


NO_CALL, UNRESOLVED = marker(P, [None, None]), marker(P, ["A", "G"], None)
HET, HET_AGAIN, HOM = marker(P, ["A", "G"]), marker(P, ["G", "A"]), marker(P, ["G", "G"])
SENT = (None, True)
UNCALLED, SAME, CONFLICT = (("duplicate_uncalled", False), ("duplicate_same", True), ("duplicate_conflict", False))

SEVERAL = {
    "no-call and unresolved beside a call": ([NO_CALL, UNRESOLVED, HET], [SENT, UNCALLED, UNCALLED]),
    "calls that agree": ([HET, HET_AGAIN, HET], [SENT, SAME, SAME]),
    "calls that differ": ([HET, HOM], [CONFLICT, CONFLICT]),
    "calls that differ, and a no-call": ([HET, HOM, NO_CALL], [CONFLICT, CONFLICT, UNCALLED]),
    "two agree and one differs": ([HET, HET_AGAIN, HOM], [CONFLICT] * 3),
    "none is a call": ([NO_CALL, NO_CALL], [("no_call", False), UNCALLED]),
    "none is resolved": ([UNRESOLVED, UNRESOLVED], [("unresolved_by_loader", False), UNCALLED]),
}


@pytest.mark.parametrize("name", SEVERAL)
def test_each_row_of_the_repeat_table_gives_its_reasons(name: str) -> None:
    """T1: DESIGN 2. Every order of the rows gives the same reasons, as many of each."""
    rows, expected = SEVERAL[name]
    for order in (rows, rows[::-1]):
        loaded = chip(*order)
        fit = fit_markers(loaded, sites(C, G))
        assert Counter(fit.report.select("reason", "valid_call").rows()) == Counter(expected)
        assert_adds_up(fit, loaded)


def test_repeats_are_settled_before_anything_else_is_judged() -> None:
    """A3: a disagreement is one off the panel, with strand unchecked, and on one copy too."""
    pair = (HET, HOM)
    for given in ({"records": [ELSEWHERE]}, {"strand": None}, {"one_copy": ["22"]}):
        fit = fit_markers(chip(*pair, strand=given.get("strand", "forward")), sites(*given.get("records", [G])), one_copy=given.get("one_copy"))
        assert fit.report["reason"].to_list() == ["duplicate_conflict"] * 2, given


def test_one_letter_and_the_same_letter_twice_agree_on_one_copy() -> None:
    loaded = chip(marker(P, ["G"]), marker(P, ["G", "G"]))
    fit = fit_markers(loaded, sites(G), one_copy=["22"])
    assert sorted(fit.report["reason"].to_list(), key=str) == [None, "duplicate_same"]
    assert fit.target["copies"].to_list() == [1]


def test_a_no_call_beside_an_insertion_marker_is_its_repeat() -> None:
    """A3: a no-call shows no kind, so it goes with the marker it shares the position with."""
    fit = fit_markers(chip(marker(P, ["A", "AT"], text="DI"), NO_CALL), sites(INSERTED))
    assert Counter(fit.report["reason"].to_list()) == Counter([None, "duplicate_uncalled"])


# --- what the loader left unresolved ------------------------------------------------------------------


@pytest.mark.parametrize(
    ("row", "strand", "detail"),
    [
        (marker(P, None, text="CACACA"), "forward", "genotype_unreadable"),
        (marker(P, ["D", "I"], None), "forward", "indel_code_unresolved"),
        (marker(P, ["A", "G"], None), "forward", "ref_unresolved"),
        (marker(P, ["T", "C"], ref="A", alts=None, gt=None), "mixed", "strand_minus"),
        (marker(P, ["C", "G"], ref="A", alts=None, gt=None), "mixed", "strand_neither"),
        (marker(P, ["A", "A"], ref="A", alts=None, gt=None), "mixed", "strand_undecidable"),
        (marker(P, ["A", "G"], ref="A", alts=None, gt=None), "forward", "alts_unresolved"),
        (marker(P, ["A", "G"], gt=None), "forward", "genotype_unindexed"),
        (marker(P, ["A", "G"], gt=[0, 2]), "forward", "genotype_index_past_alts"),
        (marker(P, ["A", "G"], ref_check="mismatch"), "forward", "ref_mismatch"),
        (marker(P, ["C", "G"], ref="N"), "forward", "allele_not_bases"),
    ],
)
def test_an_unresolved_marker_carries_the_loaders_reason(row: dict, strand: str, detail: str) -> None:
    """A2, A5: DESIGN 3 row 3. The facet records no reason per row, so it is read off the row's columns."""
    # An `I`/`D` or unreadable marker is judged at its position whatever records the panel has there.
    got = only(fit_markers(chip(row, strand=strand), sites(G, INSERTED)))
    assert (got["reason"], got["detail"], got["valid_call"]) == ("unresolved_by_loader", detail, False)


def test_detail_is_empty_under_every_other_reason() -> None:
    assert only(fit_markers(chip(NO_CALL), sites(G)))["detail"] is None
    assert only(fit_markers(chip(UNRESOLVED), sites(ELSEWHERE)))["detail"] is None


# --- one-copy regions and contigs ---------------------------------------------------------------------


def test_a_one_copy_region_holds_both_its_ends_and_nothing_past_them() -> None:
    rows = [marker(pos, ["A", "G"], chrom="X") for pos in (99, 100, 200, 201)]
    records = sites(*[(pos, "A", "G", 10, "X") for pos in (99, 100, 200, 201)])
    fit = fit_markers(chip(*rows), records, one_copy=[("X", 100, 200)])
    assert fit.report["reason"].to_list() == [None, "two_alleles_one_copy", "two_alleles_one_copy", None]


def test_one_letter_on_y_and_mt_is_a_valid_call_unasked() -> None:
    """C3 rests on it: the panel has neither contig, and the measured call still answers."""
    fit = fit_markers(chip(marker(P, ["G"], chrom="Y"), marker(P, ["G"], chrom="MT"), marker(P, ["G"], chrom="X")), sites(G))
    assert fit.report.select("chrom", "reason", "valid_call").rows() == [
        ("X", "position_not_in_panel", False), ("Y", "position_not_in_panel", True), ("MT", "position_not_in_panel", True),
    ]  # fmt: skip


def test_plinks_xy_is_matched_as_x() -> None:
    loaded = chip(marker(P, ["A", "G"], chrom="XY"), marker(P, ["A", "G"], chrom="X"))
    fit = fit_markers(loaded, sites((P, "A", "G", 10, "X")))
    assert fit.report["chrom"].to_list() == ["X", "XY"] and fit.report["reason"].to_list() == [None, "duplicate_same"]
    assert fit.places["panel_chrom"].to_list() == ["X", "X"] and fit.places["place"].n_unique() == 1
    assert fit.target["chrom"].to_list() == ["X"] and fit.counts["chrom"].to_list() == ["X"]
    alone = fit_markers(chip(marker(P, ["A", "G"], chrom="XY")), sites((P, "A", "G", 10, "X")))
    assert alone.report["chrom"].to_list() == ["XY"] and alone.target.select("chrom", "copies").rows() == [("X", 1)]
    assert_adds_up(alone, chip(marker(P, ["A", "G"], chrom="XY")))


@pytest.mark.parametrize("wrong", ["X", [("X", 200, 100)]])
def test_a_one_copy_statement_that_cannot_be_read_is_refused(wrong: object) -> None:
    with pytest.raises(ValueError, match="one_copy"):
        fit_markers(chip(HET), sites(G), one_copy=wrong)


# --- one change in several spellings (audit B; A2, C3, C4) -----------------------------------------------

REPEAT = "GGATCCTTAC" + "CAG" * 60 + "TTGACCGATA" + "A" * 30 + "CGTACGGTCA"
"""Two repeats, the first longer than one read of the reference to the left."""


@pytest.fixture
def repeats(tmp_path: Path) -> tuple[ReferenceStore, str]:
    opened = ReferenceStore.open(tmp_path / "repeats")
    digest = opened.add_fasta(write_fasta(tmp_path / "repeats.fa", {"22": REPEAT}), assembly_label="GRCh38")
    return opened, digest


def applied(pos: int, ref: str, alt: str) -> str:
    """The contig with the change made: two spellings state one change exactly where this is equal."""
    assert REPEAT[pos - 1 : pos - 1 + len(ref)] == ref
    return REPEAT[: pos - 1] + alt + REPEAT[pos - 1 + len(ref) :]


def spellings() -> list[tuple[int, str, str]]:
    """Insertions and deletions of a unit all along the contig, anchored before or after, some with spare bases."""
    draw, found = random.Random(3), []
    for gap in range(1, len(REPEAT) - 8):
        for unit in ("CAG", "A", REPEAT[gap : gap + 3], REPEAT[gap : gap + 1]):
            before, after = draw.choice(((1, 0), (0, 1), (2, 2), (1, 3)))
            before = min(before, gap)
            after = after or int(before == 0)
            left, right = REPEAT[gap - before : gap], REPEAT[gap : gap + after]
            found.append((gap - before + 1, left + right, left + unit + right))
            if REPEAT[gap : gap + len(unit)] == unit:
                right = REPEAT[gap + len(unit) : gap + len(unit) + after]
                found.append((gap - before + 1, left + unit + right, left + right))
    return found


def frame_of(rows: list[tuple[int, str, str]]) -> pl.DataFrame:
    return pl.DataFrame([("22", *row) for row in rows], schema={"chrom": pl.String, "pos": pl.UInt32, "ref": pl.String, "alt": pl.String}, orient="row")


def test_two_spellings_have_one_key_exactly_where_they_make_the_same_sequence(repeats: tuple[ReferenceStore, str]) -> None:
    rows = spellings()
    keyed = allele_keys(frame_of(rows), repeats[0])
    assert keyed["key_aligned"].all() and keyed.select("pos", "ref", "alt").rows() == rows, "the frame's own rows, in its order"
    by_key, by_sequence = defaultdict(set), defaultdict(set)
    for index, (row, key) in enumerate(zip(rows, keyed.select("key_pos", "key_ref", "key_alt").iter_rows(), strict=True)):
        assert applied(*key) == applied(*row), "the key makes the change the row makes"
        by_key[key].add(index)
        by_sequence[applied(*row)].add(index)
    assert sorted(map(sorted, by_key.values())) == sorted(map(sorted, by_sequence.values()))
    assert max(map(len, by_key.values())) > 50, "the repeat was met"


def test_without_a_reference_a_key_is_trimmed_and_says_whether_that_was_enough(repeats: tuple[ReferenceStore, str]) -> None:
    rows = frame_of(spellings())
    trimmed, full = allele_keys(rows), allele_keys(rows, repeats[0])
    names = ["key_pos", "key_ref", "key_alt"]
    settled = trimmed["key_aligned"]
    assert 0 < settled.sum() < rows.height
    assert trimmed.filter(settled).select(names).equals(full.filter(settled).select(names)), "a key called aligned is the leftmost one"


def test_a_key_is_withheld_where_there_is_no_change_or_no_sequence_to_move_along(repeats: tuple[ReferenceStore, str]) -> None:
    store, digest = repeats
    rows = pl.DataFrame(
        [("22", 5, "C", "C"), ("22", 5, None, "C"), ("22", 5, "C", "<DEL>"), ("22", 5, "c", "g"), ("21", 14, "CAGC", "C"), ("22", 14, "TTTT", "T"), ("22", 9_999, "AA", "A")],
        schema={"chrom": pl.String, "pos": pl.UInt32, "ref": pl.String, "alt": pl.String}, orient="row",
    )  # fmt: skip
    keyed = allele_keys(rows, store, collection=digest)
    assert keyed.select(list(ALLELE_KEYS)).rows() == [
        (None, None, None, None), (None, None, None, None), (None, None, None, None), (5, "C", "G", True),
        (14, "CAGC", "C", False), (14, "TTTT", "T", False), (9_999, "AA", "A", False),
    ]  # fmt: skip
    empty_frame = allele_keys(rows.clear(), store)
    assert empty_frame.is_empty() and {name: empty_frame.schema[name] for name in ALLELE_KEYS} == dict(ALLELE_KEYS)


LEFT = (10, "CCAG", "C")
"""One unit deleted from the first repeat, as a panel writes it."""
SHIFTED = (20, "CAGC", "C")
"""The same change as a chip can place it, anchored on the base after."""


def spelled(row: tuple[int, str, str], copies: int, **slots) -> dict:
    pos, ref, alt = row
    return marker(pos, [ref, alt] if copies == 1 else [alt, alt] if copies == 2 else [ref, ref], ref, text={0: "II", 1: "ID", 2: "DD"}[copies], **slots)


def test_an_indel_the_panel_writes_elsewhere_in_a_repeat_is_sent_on_the_panels_record(repeats: tuple[ReferenceStore, str]) -> None:
    """Audit B: the row keeps its own position in the report and the target has the panel's. Without a reference it is missed,
    and counted as one that may be."""
    assert applied(*LEFT) == applied(*SHIFTED)
    store, digest = repeats
    loaded = chip(spelled(SHIFTED, 1), ref_seqcol_digest=digest)
    fit = fit_markers(loaded, sites(LEFT), reference=store)
    assert outcome(only(fit)) == (None, True, (LEFT[1], LEFT[2], 1)) and only(fit)["pos"] == SHIFTED[0]
    assert fit.target.select("pos", "ref", "alt", "copies", "source_row").rows() == [(*LEFT, 1, 0)]
    assert fit.places["place"].to_list() == [LEFT[0]] and fit.counts.select("indels", "unaligned").row(0) == (1, 0)
    assert_adds_up(fit, loaded)
    missed = fit_markers(loaded, sites(LEFT))
    assert missed.target.is_empty() and missed.counts.select("indels", "unaligned").row(0) == (1, 1)


def test_a_panel_record_that_is_not_leftmost_is_recognised_from_anywhere_in_the_repeat(repeats: tuple[ReferenceStore, str]) -> None:
    """The panel's record starts at the far end of the repeat, more than one read of the reference away."""
    store, digest = repeats
    far = (188, "CAGT", "T")
    assert applied(*far) == applied(*LEFT)
    for record in (far, (8, "TACCAG", "TAC")):
        fit = fit_markers(chip(spelled(SHIFTED, 2), ref_seqcol_digest=digest), sites(record), reference=store)
        assert fit.target.select("pos", "ref", "alt", "copies").rows() == [(*record, 2)], record


def test_two_probes_of_one_indel_at_two_positions_are_repeats_of_each_other(repeats: tuple[ReferenceStore, str]) -> None:
    """A3: sent apart they would be one panel record twice. Both rows are still reported, each where it stands."""
    store, digest = repeats
    for second, reasons in ((1, [None, "duplicate_same"]), (2, ["duplicate_conflict"] * 2)):
        loaded = chip(spelled(LEFT, 1), spelled(SHIFTED, second), ref_seqcol_digest=digest)
        fit = fit_markers(loaded, sites(LEFT), reference=store)
        assert fit.report["reason"].to_list() == reasons and fit.report["pos"].to_list() == [LEFT[0], SHIFTED[0]]
        assert fit.places["place"].to_list() == [LEFT[0]] * 2 and fit.target.height == 2 - second
        assert_adds_up(fit, loaded)


def test_another_change_at_the_indels_place_is_a_disagreement_not_an_absent_position(repeats: tuple[ReferenceStore, str]) -> None:
    store, digest = repeats
    loaded = chip(spelled(SHIFTED, 1), ref_seqcol_digest=digest)
    other = fit_markers(loaded, sites((10, "CCAGCAG", "C")), reference=store)
    assert only(other)["reason"] == "allele_not_in_panel"
    absent = fit_markers(loaded, sites((220, "C", "G")), reference=store)
    assert only(absent)["reason"] == "position_not_in_panel"


def test_a_tested_indel_is_recognised_for_a_person_without_it(repeats: tuple[ReferenceStore, str]) -> None:
    store, digest = repeats
    fit = fit_markers(chip(spelled(SHIFTED, 0), ref_seqcol_digest=digest), sites(LEFT), tested=alternates(r0=SHIFTED[2]), reference=store)
    assert fit.target.select("pos", "copies").rows() == [(LEFT[0], 0)]


def test_a_store_without_the_facets_collection_is_refused(repeats: tuple[ReferenceStore, str]) -> None:
    with pytest.raises(ValueError, match="does not hold collection"):
        fit_markers(chip(HET), sites(G), reference=repeats[0])


@pytest.mark.parametrize("seed", range(8))
def test_random_indels_in_repeats_are_accounted_for_once(seed: int, repeats: tuple[ReferenceStore, str]) -> None:
    """T3 with places that move: every row once, every panel record at most once, and the target makes the change its row makes."""
    store, digest = repeats
    draw = random.Random(seed)
    pool = spellings()
    rows = [spelled(row, draw.choice((0, 1, 1, 2))) for row in draw.sample(pool, 60)]
    records, seen = [], set()
    for row in draw.sample(pool, 200):
        if row not in seen:
            seen.add(row)
            records.append(row)
    loaded = chip(*rows, ref_seqcol_digest=digest)
    fit = fit_markers(loaded, sites(*records), reference=store)
    assert_adds_up(fit, loaded)
    assert not fit.target.select("pos", "ref", "alt").is_duplicated().any() and fit.target.height > 0
    calls = canonical_order(loaded.calls).collect()
    for sent in fit.target.iter_rows(named=True):
        source = calls.row(sent["source_row"], named=True)
        assert applied(sent["pos"], sent["ref"], sent["alt"]) == applied(source["pos"], source["ref"], source["alts"][0])


# --- a lifted chip (audit B; A1, C3) ----------------------------------------------------------------------


def _repeat_text(store: ReferenceStore, digest: str) -> str:
    contig = store.contigs_by_chrom(digest)["22"][0]
    return store.fetch(contig, [(0, contig.length)])[0]


def lifted(loaded: Loaded, version: str | None) -> Loaded:
    """`loaded` as `liftover` of that version labels it; None: its link was not kept."""
    links = empty(LINKS)
    if version is not None:
        links = derived_links(links, "parent", "f", "liftover_to", step="liftover", step_version=version)
    facets = loaded.facets.with_columns(pl.lit("liftover_to").alias("relation"), pl.lit("parent").alias("derived_from"))
    return loaded.model_copy(update={"facets": facets, "links": links})


KEEPS = str(KEEPS_INDEL_CODES_SINCE)
"""The `step_version` of the first lift that keeps the codes."""

NO_INSERT = marker(P, ["A", "A"], text="DD")
"""The audit's row: resolved, an insertion probe without the insertion has a one-base REF."""


@pytest.mark.parametrize("known", [None, "G"])
def test_a_coded_marker_is_never_a_base_change(known: str | None) -> None:
    """Whatever alternate is said to be tested, and whether its code was read or not."""
    unread = marker(P, ["D", "D"], None, source_gt=None)
    for row in (NO_INSERT, unread):
        fit = fit_markers(lifted(chip(row), KEEPS), sites(G, INSERTED), tested=alternates(r0=known))
        assert fit.target.is_empty() and fit.places["kind"].to_list() == ["indel"] and fit.counts["kind_unknown"].to_list() == [0]


def test_a_lift_that_keeps_the_codes_leaves_the_kinds_known() -> None:
    """A lifted base marker has no text, a lifted insertion marker keeps its codes."""
    base_marker = marker(P + 9, ["A", "A"], source_gt=None)
    fit = fit_markers(lifted(chip(NO_INSERT, base_marker), KEEPS), sites(G, (P + 9, "A", "C")))
    assert fit.report["reason"].to_list() == ["tested_allele_unknown", None]
    assert fit.target.select("pos", "alt", "copies").rows() == [(P + 9, "C", 0)]


@pytest.mark.parametrize("version", [str(KEEPS_INDEL_CODES_SINCE - 1), None])
def test_a_reference_only_marker_whose_codes_a_lift_dropped_is_withheld_and_counted(version: str | None) -> None:
    """It may be an insertion probe, so it is neither sent as a base change nor a valid call. A marker that shows a base
    change, or whose tested alternate is one, needs no code."""
    rows = [marker(pos, alleles, source_gt=None) for pos, alleles in ((P, ["A", "A"]), (P + 1, ["A", "G"]), (P + 2, ["A", "A"]))]
    records = sites(*[(pos, "A", "G") for pos in (P, P + 1, P + 2)])
    loaded = lifted(chip(*rows), version)
    fit = fit_markers(loaded, records, tested=alternates(r2="G"))
    assert fit.report.select("reason", "detail", "valid_call").rows() == [("unresolved_by_loader", KIND_UNKNOWN, False), (None, None, True), (None, None, True)]
    assert fit.places["kind"].to_list() == [None, "snv", "snv"] and fit.counts["kind_unknown"].to_list() == [1]
    assert_adds_up(fit, loaded)
    assert fit_markers(chip(*rows), records).counts["kind_unknown"].to_list() == [0], "the control: never lifted"


@pytest.mark.parametrize("version", [str(KEEPS_INDEL_CODES_SINCE - 1), None])
def test_codes_a_lift_dropped_are_missed_after_any_later_step(version: str | None, repeats: tuple[ReferenceStore, str]) -> None:
    """Audit C: `normalize` puts its own relation over the lift's. The lift's link still says what it did, and where that link was
    never kept, a derived facet's missing text is not explained by any step on record."""
    store, digest = repeats
    pos, ref = 30, dict(enumerate(_repeat_text(store, digest), start=1))[30]
    row = marker(pos, [ref, ref], ref, source_gt=None)
    normalized = normalize(lifted(chip(row, ref_seqcol_digest=digest), version), store)
    again = normalize(normalized, store)
    for loaded in (normalized, again):
        assert loaded.facets.collect()["relation"].item() == "normalized"
        fit = fit_markers(loaded, sites((pos, ref, "ACGT"[ref == "A"])))
        assert only(fit)["detail"] == KIND_UNKNOWN and fit.target.is_empty() and fit.counts["kind_unknown"].to_list() == [1]


def test_a_missing_text_is_explained_by_a_lift_that_keeps_codes_or_by_no_step_at_all(repeats: tuple[ReferenceStore, str]) -> None:
    """The controls: normalized after such a lift, and normalized as loaded, its text still there, a base marker stays one."""
    store, digest = repeats
    ref = _repeat_text(store, digest)[29]
    record = sites((30, ref, "ACGT"[ref == "A"]))
    bare = chip(marker(30, [ref, ref], ref, source_gt=None), ref_seqcol_digest=digest)
    texted = chip(marker(30, [ref, ref], ref), ref_seqcol_digest=digest)
    for loaded in (normalize(lifted(bare, KEEPS), store), normalize(texted, store)):
        fit = fit_markers(loaded, record)
        assert fit.target["copies"].to_list() == [0] and fit.counts["kind_unknown"].to_list() == [0]


# --- the whole input -----------------------------------------------------------------------------------


def test_the_target_is_in_the_panels_order_not_the_chips() -> None:
    rows = [marker(pos, ["A", "G"]) for pos in (10, 20, 30)]
    records = sites(*[(pos, "A", "G") for pos in (20, 30, 10)])
    fit = fit_markers(chip(*rows), records)
    assert fit.target["pos"].to_list() == [20, 30, 10] and fit.target["source_row"].to_list() == [1, 2, 0]
    assert fit.target.equals(fit_markers(chip(*rows), records.lazy()).target)


@pytest.mark.parametrize(
    ("facet", "said"),
    [
        ({"assembly_label": "GRCh37"}, "GRCh37"),
        ({"assembly_label": None}, "unknown build"),
        ({"ref_seqcol_digest": None}, "resolve_ref"),
        ({"callset_type": "imputed"}, "not an array"),
        ({"family": "vcf", "vcf_version": "VCFv4.2", "callset_type": "wgs"}, "not an array"),
    ],
)
def test_a_facet_that_cannot_be_fitted_is_refused_with_the_reason(facet: dict, said: str) -> None:
    """DESIGN 1 step 1, and T4's build half."""
    with pytest.raises(ValueError, match=said):
        fit_markers(chip(HET, **facet), sites(G))


def test_two_facets_a_repeated_record_and_a_repeated_tested_row_are_refused() -> None:
    one = chip(HET)
    with pytest.raises(ValueError, match="one facet"):
        fit_markers(one.model_copy(update={"facets": pl.concat([one.facets, one.facets])}), sites(G))
    with pytest.raises(ValueError, match="more than once"):
        fit_markers(one, sites(G, G))
    with pytest.raises(ValueError, match="more than once"):
        fit_markers(one, sites(G), tested=pl.concat([alternates(r0="G"), alternates(r0="C")]))


def test_a_facet_with_no_rows_gives_empty_frames() -> None:
    fit = fit_markers(chip(), sites(G))
    assert fit.report.is_empty() and fit.target.is_empty() and fit.disagreement is None and fit.totals()["total"] == 0


def test_the_source_facet_is_not_changed() -> None:
    """A8."""
    loaded = chip(HET, NO_CALL, marker(P + 1, ["C", "C"], "C"))
    before = pl.collect_all([loaded.facets, loaded.calls])
    fit_markers(loaded, sites(G, ELSEWHERE))
    assert all(old.equals(new) for old, new in zip(before, pl.collect_all([loaded.facets, loaded.calls]), strict=True))


def test_another_strand_shows_in_the_disagreement_share() -> None:
    """T4, the reporting half: the share is counted and nothing is refused for it. The right file is the control."""
    draw, flip = random.Random(5), {"A": "T", "C": "G", "G": "C", "T": "A"}
    records, right, wrong = [], [], []
    for pos in range(1, 401):
        ref, alt = draw.choice([("A", "G"), ("C", "T"), ("G", "T"), ("T", "C")])
        alleles = [ref if draw.random() < 0.5 else alt for _ in range(2)]
        records.append((pos, ref, alt))
        right.append(marker(pos, alleles, ref))
        wrong.append(marker(pos, [flip[a] for a in alleles], ref))
    assert fit_markers(chip(*right), sites(*records)).disagreement == 0
    flipped = fit_markers(chip(*wrong), sites(*records))
    absent = flipped.totals()["allele_not_in_panel"]
    assert flipped.disagreement == pytest.approx(absent / flipped.report["valid_call"].sum()) and flipped.disagreement > 0.3


def test_counts_are_per_contig_and_a_contig_with_no_call_has_no_share() -> None:
    rows = [marker(P, ["A", "G"]), marker(P + 5, ["A", "T"]), marker(P, [None, None], chrom="21")]
    fit = fit_markers(chip(*rows), sites(G, (P + 5, "A", "G"), (P, "A", "G", 10, "21")))
    by = {row["chrom"]: row for row in fit.counts.iter_rows(named=True)}
    assert list(by) == ["21", "22"]
    assert (by["22"]["markers"], by["22"]["sent"], by["22"]["called"], by["22"]["allele_not_in_panel"], by["22"]["disagreement"]) == (2, 1, 2, 1, 0.5)
    assert by["21"]["disagreement"] is None and by["21"]["no_call"] == 1


def test_a_person_homozygous_everywhere_is_still_sent() -> None:
    """A1, the fitting half of T2: the alternate comes from the panel."""
    fit = fit_markers(chip(*[marker(pos, ["A", "A"]) for pos in (1, 2, 3)]), sites(*[(pos, "A", "G") for pos in (1, 2, 3)]))
    assert fit.target.select("alt", "copies").rows() == [("G", 0)] * 3


def random_input(seed: int) -> tuple[Loaded, pl.DataFrame, pl.DataFrame, list[str]]:
    """A random chip over few positions, so repeats, off-panel places and every kind of call meet."""
    draw = random.Random(seed)
    reference = {pos: draw.choice("ACGT") for pos in range(1, 61)}
    records = []
    for pos, ref in reference.items():
        if draw.random() < 0.75:
            alts = [base for base in "ACGT" if base != ref]
            chosen = draw.sample(alts, draw.randint(0, 3)) + ([ref + "T"] if draw.random() < 0.3 else [])
            records += [(pos, ref, alt, draw.randint(0, 100)) for alt in chosen]
            if draw.random() < 0.2:
                records.append((pos, ref + "C", ref, draw.randint(0, 100)))
    rows = []
    for _ in range(150):
        pos = draw.choice(list(reference))
        ref, shape = reference[pos], draw.random()
        if shape < 0.12:
            rows.append(marker(pos, [None] * draw.choice((1, 2))))
        elif shape < 0.2:
            rows.append(marker(pos, [draw.choice("ACGT"), None], ref))
        elif shape < 0.28:
            rows.append(marker(pos, ["D", draw.choice("DI")], None))
        elif shape < 0.33:
            rows.append(marker(pos, None, text="CACA"))
        elif shape < 0.43:
            rows.append(marker(pos, [ref, draw.choice((ref, ref + "T"))], ref, text=draw.choice(("DD", "DI"))))
        else:
            rows.append(marker(pos, [draw.choice((ref, ref, *"ACGT")) for _ in range(draw.choice((1, 2, 2, 2)))], ref))
    known = alternates(**{f"r{row}": draw.choice("ACGT") for row in draw.sample(range(150), 40)})
    return chip(*rows, strand=draw.choice(("forward", "mixed", None))), sites(*records), known, draw.choice(([], ["22"]))


@pytest.mark.parametrize("seed", range(25))
def test_every_row_of_a_random_file_is_accounted_for_once(seed: int) -> None:
    """T3, A3, A4, A6: whatever the file holds, the rows add up, and what is sent is a panel record in the panel's order
    whose copies are the source row's own."""
    loaded, records, known, one_copy = random_input(seed)
    fit = fit_markers(loaded, records, tested=known, one_copy=one_copy)
    assert_adds_up(fit, loaded)
    calls = canonical_order(loaded.calls).collect()
    order = {row: index for index, row in enumerate(records.select("pos", "ref", "alt").iter_rows())}
    kinds = dict(zip(order, records["kind"], strict=True))
    places = [order[row] for row in fit.target.select("pos", "ref", "alt").iter_rows()]
    assert places == sorted(set(places)), "panel records, in its order, each at most once"
    per_kind = Counter((pos, kinds[(pos, ref, alt)]) for pos, ref, alt in fit.target.select("pos", "ref", "alt").iter_rows())
    assert max(per_kind.values(), default=1) == 1
    for sent in fit.target.iter_rows(named=True):
        source = calls.row(sent["source_row"], named=True)
        assert None not in source["gt_alleles"] and set(source["gt_alleles"]) <= {sent["ref"], sent["alt"]} and source["ref"] == sent["ref"]
        copies = source["gt_alleles"].count(sent["alt"])
        assert sent["copies"] == (min(copies, 1) if one_copy else copies)
        assert fit.report.row(sent["source_row"], named=True)["valid_call"]
    called = defaultdict(set)
    for row in fit.report.filter(pl.col("reason") == "duplicate_conflict").iter_rows(named=True):
        called[row["pos"]].add(frozenset(Counter(row["call"].split("/")).items()))
    assert all(len(different) > 1 for different in called.values()), "a conflict holds calls that differ"


def test_the_random_files_reach_every_reason() -> None:
    """The control of the test above: one that met no such row would say nothing about it."""
    seen: Counter[str] = Counter()
    for seed in range(25):
        loaded, records, known, one_copy = random_input(seed)
        seen.update(fit_markers(loaded, records, tested=known, one_copy=one_copy).totals())
    assert all(seen[reason.value] for reason in MarkerReason) and seen["sent"]


# --- through the loader ---------------------------------------------------------------------------------

CONTIG = SEQ["1"]
SWAP = {"A": "G", "G": "A", "C": "T", "T": "C"}


@pytest.fixture
def store(tmp_path: Path) -> ReferenceStore:
    opened = ReferenceStore.open(tmp_path / "grch38")
    opened.add_fasta(write_fasta(tmp_path / "grch38.fa", SEQ), assembly_label="GRCh38")
    return opened


def on_grch38(path: Path) -> Loaded:
    """The export with its build restated: the synthetic contigs are no assembly's, and no loader's example is on GRCh38."""
    loaded = load(path)
    return loaded.model_copy(update={"facets": loaded.facets.with_columns(pl.lit("GRCh38").alias("assembly_label"))})


def test_an_export_read_by_the_loader_is_fitted(tmp_path: Path, store: ReferenceStore) -> None:
    """What the hand-built rows above assume of `resolve_ref`, on its own output, strand answer included."""
    places = range(10, 2_500, 10)
    rows = [(f"rs{pos}", "1", pos, CONTIG[pos - 1] + SWAP[CONTIG[pos - 1]]) for pos in places]
    rows[0] = ("rs10", "1", 10, "--")
    rows[1] = ("rs20", "1", 20, CONTIG[19] * 2)
    rows[2] = ("rs30", "1", 30, SWAP[CONTIG[29]] * 2)
    rows[3] = ("i40", "1", 40, "DI")
    records = sites(*[(pos, CONTIG[pos - 1], SWAP[CONTIG[pos - 1]], 10, "1") for pos in places])
    loaded = resolve_ref(on_grch38(export(tmp_path, rows)), store)
    assert loaded.facets.collect()["strand_check"].item() == "forward"
    fit = fit_markers(loaded, records)
    assert_adds_up(fit, loaded)
    got = {row["pos"]: (row["reason"], row["detail"], row["copies"]) for row in fit.report.iter_rows(named=True)}
    assert [got.pop(pos) for pos in (10, 20, 30, 40)] == [
        ("no_call", None, None), (None, None, 0), (None, None, 2), ("unresolved_by_loader", "indel_code_unresolved", None),
    ]  # fmt: skip
    assert set(got.values()) == {(None, None, 1)}


def test_resolved_codes_keep_their_kind_and_the_tested_alternate_is_read_from_a_manifest(
    tmp_path: Path, store: ReferenceStore, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A1, A3: DESIGN 3 rows 9 to 12 on the loader's own rows. A pair on the minus strand is turned to the plus one, and one
    without the reference base names no alternate."""
    # One reference base on each side of its sorted pair (A or C, G or T).
    one = next(pos for pos in range(100, 200) if CONTIG[pos - 1] in "AC")
    two = next(pos for pos in range(200, 300) if CONTIG[pos - 1] in "GT")
    first, second, third = CONTIG[one - 1], CONTIG[two - 1], CONTIG[299]
    turn = {"A": "T", "C": "G", "G": "C", "T": "A"}
    others = [base for base in "ACGT" if base != third]
    manifest = [
        probe_row("rs100", f"[{first}/{SWAP[first]}]", "1", one, "TOP", "ACGT[A/G]TTGA"),
        probe_row("GSA-rs200", f"[{turn[SWAP[second]]}/{turn[second]}]", "1", two, "TOP", "ACGT[A/G]TTGA", ref_strand="-"),
        probe_row("rs300", f"[{others[0]}/{others[1]}]", "1", 300, "TOP", "ACGT[A/G]TTGA"),
        probe_row("rs500", "[I/D]", "1", 501, "PLUS", deletion(500, 3)[1], build="38"),
        probe_row("rs1000", "[D/I]", "1", 1001, "PLUS", insertion(1000, "TTGCAG"), build="38"),
    ]
    rows = [("rs100", "1", one, first * 2), ("rs200", "1", two, second * 2), ("rs300", "1", 300, third * 2), ("rs400", "1", 400, CONTIG[399] * 2),
            ("rs500", "1", 501, "DI"), ("rs1000", "1", 1001, "DD")]  # fmt: skip
    path = coded_export(tmp_path, rows)
    assert marker_module.tested_alleles(resolve_ref(on_grch38(path), store)) is None, "no manifest configured: not known, not none"
    write_manifest(tmp_path / "manifests", manifest)
    monkeypatch.setenv("JUST_VCF_MANIFESTS_DIR", str(tmp_path / "manifests"))
    loaded = resolve_ref(on_grch38(path), store)
    # Six rows cannot answer for the strand; the answer is given here, since it is not what is tested.
    loaded = loaded.model_copy(update={"facets": loaded.facets.with_columns(pl.lit("forward").cast(FACETS["strand_check"]).alias("strand_check"))})
    known = marker_module.tested_alleles(loaded)
    assert dict(known.schema) == dict(TESTED) and known.rows() == [(0, SWAP[first]), (1, SWAP[second])]

    def rarer(base: str) -> str:
        return next(other for other in "ACGT" if other not in (base, SWAP[base]))

    records = sites(
        *[(pos, CONTIG[pos - 1], alt, ac, "1") for pos in (one, two) for alt, ac in ((SWAP[CONTIG[pos - 1]], 1), (rarer(CONTIG[pos - 1]), 50))],
        (300, third, others[1], 9, "1"), (400, CONTIG[399], SWAP[CONTIG[399]], 9, "1"),
        (501, CONTIG[500:504], CONTIG[503], 9, "1"), (1001, CONTIG[1000], SWAP[CONTIG[1000]], 9, "1"),
    )  # fmt: skip
    fit = fit_markers(loaded, records, tested=known)
    assert_adds_up(fit, loaded)
    assert fit.target.select("pos", "alt", "copies").rows() == [
        (one, SWAP[first], 0), (two, SWAP[second], 0), (300, others[1], 0), (400, SWAP[CONTIG[399]], 0), (501, CONTIG[503], 1),
    ]  # fmt: skip
    assert fit.report.filter(pl.col("pos") == 1001).select("reason", "valid_call").row(0) == ("tested_allele_unknown", True)
    without = fit_markers(loaded, records)
    assert without.target.filter(pl.col("pos") == one)["alt"].item() == rarer(first), "the control: untold, the commonest is sent"
