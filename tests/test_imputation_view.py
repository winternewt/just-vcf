"""RM366: a chip through an engine, who answers for each place, and the engine's rows as a facet (T2, T9, T10, TQ1).

The people, the panel and the engine are synthetic (`imputation_fixtures`). The marker reports are written by hand, so
the view is judged against the specification's table and not against the fitting code. The random test holds a second,
plain-Python reading of that table, `answer`, and a control shows that it notices a wrong one.
"""

import random
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path

import polars as pl
import pytest

from just_vcf import Loaded, load, load_rows, write_vcf
from just_vcf.imputation import view
from just_vcf.imputation.contract import (
    ENGINE_ROWS, HAPLOTYPE_PROBABILITIES, JOINED_VIEW, MARKER_REPORT, PANEL_SITES, SUPER_POPULATIONS, TARGET, ContigRun, ContigState,
    EngineJob, EngineResult, FailureReason, FrequencyBand, MarkerReason, Panel, RunRecord,
)
from just_vcf.imputation.markers import MARKER_COUNTS, MarkerFit
from just_vcf.imputation.view import CHIP_ALLELES, Imputed, impute_chip, imputed_facet, joined_view
from just_vcf.links import IMPUTED_FROM
from imputation_fixtures import CONTIG, StubEngine, make_panel

ALLELE = ["chrom", "pos", "ref", "alt"]
CHIP = "23andme_v4"


@dataclass(frozen=True)
class Marker:
    """One chip marker, as the report and the resolved facet hold it."""

    pos: int
    ref: str | None
    called: tuple[str, ...] | None
    sent: tuple[str, str] | None = None
    """The panel record it was sent on."""
    reason: MarkerReason | None = None
    valid: bool = True
    tested: tuple[str, ...] = ()
    chrom: str = CONTIG
    code: str | None = None
    """The genotype as the file wrote it, where that is an insertion or deletion code."""

    @property
    def copies(self) -> int | None:
        return None if self.sent is None else sum(allele != self.ref for allele in self.called or ())


def in_order(markers: Iterable[Marker]) -> list[Marker]:
    return sorted(markers, key=lambda m: (int(m.chrom) if m.chrom.isdigit() else 99, m.pos))


def chip_facet(markers: Iterable[Marker]) -> Loaded:
    """The markers as an array facet whose REF is read, the letters replaced by the alleles they stand for."""
    markers = in_order(markers)
    rows = pl.DataFrame(
        {"chrom": [m.chrom for m in markers], "pos": [m.pos for m in markers], "gt_alleles": [["A", "A"] if m.called else None for m in markers]},
        schema={"chrom": pl.String, "pos": pl.Int64, "gt_alleles": pl.List(pl.String)},
    )
    loaded = load_rows(rows, assembly="GRCh38", callset_type="array", subject="synthetic person")
    resolved = loaded.calls.collect().with_columns(
        pl.Series("ref", [m.ref for m in markers], dtype=pl.String),
        pl.Series("gt_alleles", [None if m.called is None else list(m.called) for m in markers], dtype=pl.List(pl.String)),
        pl.Series("source_gt", [m.code or ("".join(m.called) if m.called else "--") for m in markers], dtype=pl.String),
    )
    return loaded.model_copy(update={"calls": resolved.lazy(), "facets": loaded.facets.with_columns(pl.lit(CHIP).alias("chip"))})


def fit_of(markers: Iterable[Marker]) -> MarkerFit:
    markers = in_order(markers)
    report = pl.DataFrame(
        [
            {
                "source_row": i, "chrom": m.chrom, "pos": m.pos, "ids": None, "call": m.code or ("".join(m.called) if m.called else "--"), "sent": m.sent is not None,
                "reason": m.reason.value if m.reason else None, "detail": None, "valid_call": m.valid,
                "ref": m.sent[0] if m.sent else None, "alt": m.sent[1] if m.sent else None, "copies": m.copies,
            }
            for i, m in enumerate(markers)
        ],
        schema=MARKER_REPORT,
    )
    target = report.filter("sent").select(TARGET.names())
    counted = report.group_by("chrom", maintain_order=True).agg(
        pl.len().alias("markers"), pl.col("sent").sum(), *[(pl.col("reason") == reason.value).sum().alias(reason.value) for reason in MarkerReason]
    )
    counts = pl.concat([MARKER_COUNTS.to_frame(), counted.cast({name: pl.UInt32 for name in counted.columns[1:]})], how="diagonal")
    return MarkerFit(report=report, target=target, counts=counts)


def alternates_tested_by(markers: Iterable[Marker]) -> pl.DataFrame:
    rows = [(i, alt) for i, m in enumerate(in_order(markers)) for alt in m.tested]
    return pl.DataFrame(rows, schema={"source_row": pl.UInt32, "alt": pl.String}, orient="row")


class FlatMap:
    """A genetic map as `impute_chip` uses one: it writes a file."""

    def write(self, path: Path, chrom: str, map_format: str, contig_name: str) -> Path:
        path.write_text(f"{contig_name} . 0 1\n{contig_name} . 50 50000000\n")
        return path


def run(
    monkeypatch: pytest.MonkeyPatch, markers: list[Marker], panel: Panel, engine: StubEngine, folder: Path, *, contigs: list[str] | None = None
) -> tuple[Imputed, Loaded]:
    """`impute_chip` with the marker fit given, so that only the run and what follows it are under test."""
    chip = chip_facet(markers)
    monkeypatch.setattr(view, "fit_markers", lambda *args, **kwargs: fit_of(markers))
    monkeypatch.setattr(view, "tested_alleles", lambda *args, **kwargs: alternates_tested_by(markers))
    return impute_chip(chip, panel, engine, genetic_map=FlatMap(), seed=7, contigs=contigs, folder=folder), chip


def site_table(sites: Iterable[tuple[str, int, str, str]], ac: int = 20, an: int = 80) -> pl.DataFrame:
    none = {f"{count}_{group}": 0 for group in SUPER_POPULATIONS for count in ("ac", "an")}
    return pl.DataFrame(
        [
            {"chrom": chrom, "pos": pos, "ref": ref, "alt": alt, "kind": "snv" if len(ref) == len(alt) == 1 else "indel", "ac": ac, "an": an, **none}
            for chrom, pos, ref, alt in sites
        ],
        schema=PANEL_SITES,
    )


PRINTED = (0.56, 0.38, 0.06)
"""What the hand-made engine says of every record, sent or not: no measured answer may show it."""


def hand_made(markers: list[Marker], sites: pl.DataFrame, *, done: tuple[str, ...] = (CONTIG,), failed: dict[str, FailureReason] | None = None) -> Imputed:
    """An `Imputed` with no run behind it: an engine row with `PRINTED` for every site of the contigs `done`."""
    failed = failed or {}
    fit, chip = fit_of(markers), chip_facet(markers)
    sent = {(m.chrom, m.pos, *m.sent) for m in markers if m.sent}
    rows = pl.DataFrame(
        [
            {
                **{name: site[name] for name in ALLELE}, "sent": tuple(site[name] for name in ALLELE) in sent, "imputed": tuple(site[name] for name in ALLELE) not in sent,
                "hap1": 0, "hap2": 0, "phased": True, "gp0": PRINTED[0], "gp1": PRINTED[1], "gp2": PRINTED[2], "ap1": 0.2, "ap2": 0.3, "dosage": 0.5, "engine_r2": 0.4,
            }
            for site in sites.iter_rows(named=True)
            if site["chrom"] in done
        ],
        schema=ENGINE_ROWS,
    )
    calls = chip.calls.select("chrom", "pos", "ids", "ref", "gt_alleles", "source_gt").collect()
    record = RunRecord(
        purpose="impute", facet_id=chip.facets.collect()["facet_id"][0], facet_sha256=None, chip=CHIP, engine="stub", engine_version="1", engine_sha256="0" * 64,
        settings={}, seed=1, threads=1, panel="synthetic", panel_release="1", panel_digest="0" * 64, datasets={}, markers={}, decimals=2,
        contigs=(*(ContigRun(chrom=c, state=ContigState.DONE) for c in done), *(ContigRun(chrom=c, state=ContigState.FAILED, reason=r) for c, r in failed.items())),
    )  # fmt: skip
    return Imputed(
        fit=fit, alleles=view._chip_alleles(calls, fit.report, alternates_tested_by(markers)), rows=rows, haplotypes=rows.select(HAPLOTYPE_PROBABILITIES.names()), failed=failed, record=record
    )


def ask(imputed: Imputed, sites: pl.DataFrame, *places: tuple[str, int, str, str], **options: object) -> list[dict]:
    return joined_view(imputed, sites, asked=pl.DataFrame(places, schema=ALLELE, orient="row"), **options).to_dicts()


def answer_of(row: dict) -> tuple[str, str | None, int | None]:
    return row["state"], row["not_visible_reason"], row["copies"]


# --- who answers: one case per row of the table --------------------------------------------------------

AT = 1_000_000
HERE = [(CONTIG, AT, "A", "C"), (CONTIG, AT, "A", "G"), (CONTIG, AT, "A", "AT")]
"""Two base changes and an insertion the panel holds at one position. `A` to `T` is a base change it does not hold."""

MEASURED, IMPUTED, OUTSIDE = "measured", ("imputed", None, None), ("not_visible", "not_in_panel", None)
UNKNOWN = ("not_visible", "tested_allele_unknown", None)


@pytest.mark.parametrize(
    ("marker", "expected"),
    [
        pytest.param(Marker(AT, "A", ("A", "C"), sent=("A", "C")), {"C": 1, "G": 0, "T": 0, "AT": IMPUTED}, id="one copy seen"),
        pytest.param(Marker(AT, "A", ("G", "G"), sent=("A", "G")), {"C": 0, "G": 2, "T": 0, "AT": IMPUTED}, id="two copies seen"),
        pytest.param(Marker(AT, "A", ("C", "G"), reason=MarkerReason.TWO_ALTERNATES), {"C": 1, "G": 1, "T": 0, "AT": IMPUTED}, id="two alternates seen"),
        pytest.param(Marker(AT, "A", ("A", "T"), reason=MarkerReason.ALLELE_NOT_IN_PANEL), {"C": 0, "G": 0, "T": 1, "AT": IMPUTED}, id="an allele the panel lacks"),
        pytest.param(Marker(AT, "A", ("A", "AT"), sent=("A", "AT"), code="DI"), {"C": IMPUTED, "T": OUTSIDE, "AT": 1, "ATT": 0}, id="an insertion seen"),
        pytest.param(Marker(AT, "A", ("A", "A"), sent=("A", "C")), {"C": 0, "G": IMPUTED, "T": OUTSIDE, "AT": IMPUTED}, id="reference, sent on a chosen record"),
        pytest.param(Marker(AT, "A", ("A", "A"), sent=("A", "G"), tested=("G",)), {"C": IMPUTED, "G": 0, "T": OUTSIDE}, id="reference, tested alternate sent"),
        pytest.param(
            Marker(AT, "A", ("A", "A"), reason=MarkerReason.ALLELE_NOT_IN_PANEL, tested=("T",)), {"C": IMPUTED, "T": 0, "AT": IMPUTED}, id="reference, tested alternate not in panel"
        ),
        pytest.param(
            Marker(AT, "A", ("A", "A"), reason=MarkerReason.TESTED_ALLELE_UNKNOWN), {"C": IMPUTED, "T": UNKNOWN, "ATT": OUTSIDE}, id="reference, tested alternate unknown"
        ),
        pytest.param(
            Marker(AT, "A", ("A", "A"), reason=MarkerReason.TESTED_ALLELE_UNKNOWN, code="DD"), {"T": OUTSIDE, "AT": IMPUTED, "ATT": UNKNOWN}, id="reference at an insertion probe"
        ),
        pytest.param(Marker(AT, "A", None, reason=MarkerReason.NO_CALL, valid=False), {"C": IMPUTED, "T": OUTSIDE, "AT": IMPUTED}, id="no call"),
        pytest.param(Marker(AT, "A", ("C", "C"), reason=MarkerReason.STRAND_UNCHECKED, valid=False), {"C": IMPUTED, "T": OUTSIDE}, id="a call that is not valid"),
        pytest.param(Marker(AT + 9, "A", ("A", "A"), sent=None, reason=MarkerReason.POSITION_NOT_IN_PANEL), {"C": IMPUTED, "T": OUTSIDE}, id="no marker at the position"),
    ],
)
def test_each_row_of_the_who_answers_table(marker: Marker, expected: dict[str, int | tuple]) -> None:
    """T1, C3, C4: an alternate the chip answers for is measured with its copies, whatever the engine printed."""
    sites = site_table(HERE)
    imputed = hand_made([marker], sites)
    for row in ask(imputed, sites, *((CONTIG, AT, "A", alt) for alt in expected)):
        wanted = expected[row["alt"]]
        assert answer_of(row) == ((MEASURED, None, wanted) if isinstance(wanted, int) else wanted), row["alt"]
        chances = [row[name] for name in ("p0", "p1", "p2", "chance_alternate", "chance_reference", "q_engine", "q_engine_at_least", "quality", "quality_origin")]
        assert all(value is None for value in chances) == (wanted != IMPUTED)
        assert (row["call"] is not None) == (row["state"] == MEASURED)


def test_measured_markers_outside_the_panel_are_measured_and_a_no_call_there_is_not_visible() -> None:
    """T10, T1: positions the panel holds nothing at."""
    sites = site_table(HERE)
    outside = MarkerReason.POSITION_NOT_IN_PANEL
    markers = [
        Marker(AT + 10, "C", ("C", "T"), reason=outside), Marker(AT + 20, "C", ("C", "C"), reason=outside, tested=("G",)),
        Marker(AT + 30, "C", ("C", "C"), reason=outside), Marker(AT + 40, "C", None, reason=outside, valid=False),
    ]  # fmt: skip
    imputed = hand_made(markers, sites)
    asked = [(CONTIG, AT + 10, "C", "T"), (CONTIG, AT + 10, "C", "G"), (CONTIG, AT + 20, "C", "G"), (CONTIG, AT + 20, "C", "T"), (CONTIG, AT + 30, "C", "T"), (CONTIG, AT + 40, "C", "T")]
    found = [answer_of(row) for row in ask(imputed, sites, *asked)]
    assert found == [(MEASURED, None, 1), (MEASURED, None, 0), (MEASURED, None, 0), OUTSIDE, UNKNOWN, OUTSIDE]


def test_probes_that_disagree_leave_no_valid_call_and_probes_that_agree_answer_once() -> None:
    sites = site_table([*HERE, (CONTIG, AT + 5, "G", "T")])
    conflict = [Marker(AT, "A", called, reason=MarkerReason.DUPLICATE_CONFLICT, valid=False) for called in (("A", "C"), ("C", "C"))]
    agree = [Marker(AT + 5, "G", ("G", "G"), sent=("G", "T"), tested=("T",)), Marker(AT + 5, "G", ("G", "G"), reason=MarkerReason.DUPLICATE_SAME, tested=("A",))]
    rows = ask(hand_made([*conflict, *agree], sites), sites, (CONTIG, AT, "A", "C"), (CONTIG, AT + 5, "G", "T"), (CONTIG, AT + 5, "G", "A"))
    assert [answer_of(row) for row in rows] == [IMPUTED, (MEASURED, None, 0), (MEASURED, None, 0)]
    assert [row["note"] for row in rows] == [MarkerReason.DUPLICATE_CONFLICT.value, None, None]


def test_the_note_names_why_the_marker_at_the_place_was_not_sent() -> None:
    sites = site_table(HERE)
    for marker, notes in [
        (Marker(AT, "A", None, reason=MarkerReason.NO_CALL, valid=False), {"C": "no_call", "AT": "no_call"}),
        (Marker(AT, "A", ("C", "G"), reason=MarkerReason.TWO_ALTERNATES), {"C": "two_alternates", "AT": None}),
        (Marker(AT, "A", ("A", "C"), sent=("A", "C")), {"C": None, "AT": None}),
    ]:
        rows = ask(hand_made([marker], sites), sites, *((CONTIG, AT, "A", alt) for alt in notes))
        assert {row["alt"]: row["note"] for row in rows} == notes


def test_one_insertion_written_two_ways_is_one_allele() -> None:
    """The chip's row may hold more of the reference on the right than the record asked about."""
    marker = Marker(AT, "AC", ("AC", "ATC"), reason=MarkerReason.ALLELE_NOT_IN_PANEL, code="DI")
    sites = site_table([(CONTIG, AT + 50, "A", "C")])
    rows = ask(hand_made([marker], sites), sites, (CONTIG, AT, "A", "AT"), (CONTIG, AT, "AC", "ATC"), (CONTIG, AT, "A", "ATT"), (CONTIG, AT, "ACG", "ATCG"))
    assert [answer_of(row) for row in rows] == [(MEASURED, None, 1), (MEASURED, None, 1), (MEASURED, None, 0), (MEASURED, None, 1)]


def test_a_contig_that_was_not_imputed_says_so_with_its_reason() -> None:
    """C5, B5: measured places on it still answer, and a place the panel never held keeps its own reason."""
    sites = site_table([*HERE, ("21", AT, "A", "C"), ("21", AT + 1, "G", "T"), ("20", AT, "A", "C")])
    failed = {"21": FailureReason.TIMED_OUT, "X": FailureReason.SEX_CHROMOSOME_COPIES}
    imputed = hand_made([Marker(AT, "A", ("A", "C"), sent=("A", "C"), chrom="21")], sites, failed=failed)
    asked = [("21", AT, "A", "C"), ("21", AT + 1, "G", "T"), ("21", AT + 2, "G", "T"), ("20", AT, "A", "C"), ("X", AT, "A", "C"), (CONTIG, AT, "A", "C")]
    rows = ask(imputed, sites, *asked)
    lost = ("not_visible", "chromosome_not_imputed", None)
    assert [answer_of(row) for row in rows] == [(MEASURED, None, 1), lost, OUTSIDE, lost, lost, IMPUTED]
    assert [row["not_visible_detail"] for row in rows] == [None, "timed_out", None, "not_requested", "sex_chromosome_copies", None]


# --- one state each, over random input ------------------------------------------------------------------


def answer(markers: list[Marker], in_panel: set[tuple[int, str]], pos: int, ref: str, alt: str) -> tuple[str, str | None, int | None]:
    """The specification's table read in plain Python for base changes and insertions on one imputed contig."""

    def is_snv(marker: Marker) -> bool:
        return marker.code is None

    here = [m for m in markers if m.pos == pos and m.valid and is_snv(m) == (len(alt) == 1)]
    shown = {allele for m in here for allele in m.called or () if allele != ref}
    if shown:
        return MEASURED, None, list(here[0].called).count(alt)
    named = {alt for m in here for alt in m.tested} | {m.sent[1] for m in here if m.sent}
    if alt in named:
        return MEASURED, None, 0
    if (pos, alt) in in_panel:
        return IMPUTED
    return UNKNOWN if here and not named else OUTSIDE


def random_chip(draw: random.Random, places: int = 400) -> tuple[list[Marker], list[tuple[str, int, str, str]], dict[int, str]]:
    markers, sites, references = [], [], {}
    for i in range(places):
        pos, ref = AT + i, draw.choice("ACGT")
        references[pos] = ref
        bases = [base for base in "ACGT" if base != ref]
        held = draw.sample([*bases, ref + "T", ref + "TT"], draw.choice((0, 1, 1, 2, 3)))
        sites += [(CONTIG, pos, ref, alt) for alt in sorted(held)]
        for alts, code in ((bases, None), ([ref + "T", ref + "TT"], "DD")):
            if draw.random() < 0.5:
                continue
            called = (draw.choice([ref, ref, *alts]), draw.choice([ref, ref, *alts]))
            other = [allele for allele in called if allele != ref]
            tested = (draw.choice(alts),) if draw.random() < 0.5 else ()
            if draw.random() < 0.15:
                markers.append(Marker(pos, ref, called, reason=MarkerReason.UNRESOLVED_BY_LOADER, valid=False, code=code))
            elif not held:
                markers.append(Marker(pos, ref, called, reason=MarkerReason.POSITION_NOT_IN_PANEL, tested=tested, code=code))
            elif len(set(other)) == 2:
                markers.append(Marker(pos, ref, called, reason=MarkerReason.TWO_ALTERNATES, tested=tested, code=code))
            elif other or tested:
                alt = other[0] if other else tested[0]
                sent = (ref, alt) if alt in held else None
                markers.append(Marker(pos, ref, called, sent=sent, reason=None if sent else MarkerReason.ALLELE_NOT_IN_PANEL, tested=tested, code=code))
            elif choice := [alt for alt in held if len(alt) == 1 and code is None]:
                markers.append(Marker(pos, ref, called, sent=(ref, choice[0]), code=code))
            else:
                markers.append(Marker(pos, ref, called, reason=MarkerReason.TESTED_ALLELE_UNKNOWN, code=code))
    return markers, sites, references


@pytest.mark.parametrize("seed", range(4))
def test_every_pair_asked_about_has_exactly_the_state_the_table_gives(seed: int) -> None:
    """T10, C3, C4, TQ1: random chips and panels, every base change and two insertions asked about at every position."""
    markers, held, references = random_chip(random.Random(seed))
    sites = site_table(held)
    imputed = hand_made(markers, sites)
    asked = [(CONTIG, pos, ref, alt) for pos, ref in references.items() for alt in (*(b for b in "ACGT" if b != ref), ref + "T", ref + "TT")]
    random.Random(seed).shuffle(asked)
    # Asked twice, answered once, in the order asked.
    out = joined_view(imputed, sites, asked=pl.DataFrame([*asked, *asked[:50]], schema=ALLELE, orient="row"))
    assert dict(out.schema) == dict(JOINED_VIEW)
    assert out.select(ALLELE).rows() == asked
    in_panel = {(pos, alt) for _, pos, _, alt in held}
    expected = [answer(markers, in_panel, *place[1:]) for place in asked]
    found = [answer_of(row) for row in out.to_dicts()]
    assert found == expected
    assert {state for state, _, _ in found} == {"measured", "imputed", "not_visible"}

    filled = out.filter(pl.col("state") == "imputed")
    p = filled.select(pl.col("p0", "p1", "p2").cast(pl.Float64))
    assert (p.sum_horizontal() - 1).abs().max() < 1e-6
    assert (filled["chance_alternate"].cast(pl.Float64) - (p["p1"] + p["p2"])).abs().max() < 1e-6
    assert (filled["chance_reference"].cast(pl.Float64) - (p["p0"] + p["p1"])).abs().max() < 1e-6
    assert (10 ** (-filled["q_engine"].cast(pl.Float64) / 10) - (1 - max(PRINTED))).abs().max() < 1e-6
    assert out.filter(pl.col("state") != "imputed").select("p0", "p1", "p2", "q_engine").null_count().row(0) == (out.height - filled.height,) * 4


def test_the_random_check_sees_a_call_that_is_lost() -> None:
    """The control: the same comparison with one marker's validity turned over must not agree."""
    markers, held, _ = random_chip(random.Random(0))
    sites = site_table(held)
    at = next(i for i, m in enumerate(markers) if m.valid and m.sent and m.copies)
    lost = markers[at]
    broken = [*markers[:at], Marker(lost.pos, lost.ref, lost.called, reason=MarkerReason.NO_CALL, valid=False, code=lost.code), *markers[at + 1 :]]
    place = (CONTIG, lost.pos, *lost.sent)
    in_panel = {(pos, alt) for _, pos, _, alt in held}
    assert answer_of(ask(hand_made(markers, sites), sites, place)[0]) == answer(markers, in_panel, *place[1:])
    assert answer_of(ask(hand_made(broken, sites), sites, place)[0]) != answer(markers, in_panel, *place[1:])


def test_with_nothing_asked_every_panel_record_and_every_alternate_the_chip_names_has_one_row() -> None:
    markers, held, _ = random_chip(random.Random(9))
    sites = site_table(held)
    out = joined_view(hand_made(markers, sites), sites)
    named = {(CONTIG, m.pos, m.ref, alt) for m in markers if m.valid for alt in (*(m.called or ()), *m.tested) if alt != m.ref}
    assert set(out.select(ALLELE).iter_rows()) == set(held) | named
    assert out.select(ALLELE).is_unique().all()
    assert out["pos"].is_sorted()


# --- what the view refuses --------------------------------------------------------------------------------


def test_a_reference_allele_that_is_not_the_reference_is_refused_with_a_count_only() -> None:
    sites = site_table(HERE)
    imputed = hand_made([Marker(AT, "A", ("C", "C"), sent=("A", "C")), Marker(AT + 7, "G", ("G", "G"), reason=MarkerReason.POSITION_NOT_IN_PANEL)], sites)
    with pytest.raises(ValueError, match=r"^2 place\(s\)") as refused:
        ask(imputed, sites, (CONTIG, AT, "C", "A"), (CONTIG, AT + 7, "T", "G"), (CONTIG, AT, "A", "C"))
    assert str(AT) not in str(refused.value)
    with pytest.raises(ValueError, match="alternate allele"):
        ask(imputed, sites, (CONTIG, AT, "A", "A"))


def test_an_imputed_place_without_probabilities_is_refused() -> None:
    """T9, C1: no best guess stands in for a missing probability, even where a run let it through."""
    sites = site_table(HERE)
    imputed = hand_made([], sites)
    for name in ("gp0", "gp1", "gp2"):
        bare = imputed.model_copy(update={"rows": imputed.rows.with_columns(pl.lit(None, dtype=pl.Float32).alias(name))})
        with pytest.raises(ValueError, match="no genotype probabilities"):
            joined_view(bare, sites)


def test_a_place_that_was_sent_never_shows_the_engines_value() -> None:
    """C3: a report whose sent marker has no valid call is refused, not answered by the engine."""
    sites = site_table(HERE)
    with pytest.raises(ValueError, match="sent to the engine"):
        joined_view(hand_made([Marker(AT, "A", ("A", "C"), sent=("A", "C"), valid=False)], sites), sites)


# --- which chances may be stated ----------------------------------------------------------------------------


def test_no_chip_may_state_a_chance_until_a_test_has_passed_it() -> None:
    """D4: by default none; then by chip, then by band."""
    sites = pl.concat([site_table([(CONTIG, AT + i, "A", "C")], ac=ac, an=1000) for i, ac in enumerate((300, 990, 5))])
    imputed = hand_made([Marker(AT + 9, "A", ("A", "C"), reason=MarkerReason.POSITION_NOT_IN_PANEL)], sites)
    bands = [FrequencyBand.COMMON.value, FrequencyBand.LOW.value, FrequencyBand.RARE.value]

    def told(**options: object) -> list[tuple]:
        out = joined_view(imputed, sites, **options)
        assert out["chance_words"].null_count() == out["q_corrected"].null_count() == out.height
        assert out["frequency_band"].to_list() == [*bands, None]
        measured = out.row(3, named=True)
        assert (measured["may_state_chance"], measured["why_no_chance"]) == (None, None)
        return out.head(3).select("may_state_chance", "why_no_chance").rows()

    assert told() == told(passed={"23andme_v5": set(FrequencyBand)}) == [(False, "chip_not_passed")] * 3
    assert told(passed={CHIP: {FrequencyBand.COMMON}}) == [(True, None), (False, "band_not_passed"), (False, "band_not_passed")]
    assert told(passed={CHIP: set()}) == [(False, "band_not_passed")] * 3
    assert told(passed={CHIP: set(FrequencyBand)}) == [(True, None)] * 3
    unknown = imputed.model_copy(update={"record": imputed.record.model_copy(update={"chip": None})})
    assert set(joined_view(unknown, sites, passed={CHIP: set(FrequencyBand)})["why_no_chance"].drop_nulls()) == {"chip_not_passed"}


# --- the run --------------------------------------------------------------------------------------------------


@pytest.fixture
def small_panel(tmp_path: Path) -> tuple[Panel, pl.DataFrame, list[Marker]]:
    """A panel, its sites, and a person's chip reading every seventh record of it, with one no-call."""
    panel, haplotypes = make_panel(tmp_path / "panel", places=60)
    sites = pl.read_parquet(panel.sites)
    person = haplotypes["P003"]
    markers, taken = [], set()
    for i, site in enumerate(sites.iter_rows(named=True)):
        if i % 7 or site["kind"] != "snv" or site["pos"] in taken:
            continue
        taken.add(site["pos"])
        if i == 14:
            markers.append(Marker(site["pos"], site["ref"], None, reason=MarkerReason.NO_CALL, valid=False))
        else:
            called = tuple(site["alt"] if person[copy][i] else site["ref"] for copy in (0, 1))
            markers.append(Marker(site["pos"], site["ref"], called, sent=(site["ref"], site["alt"])))
    return panel, sites, markers


def test_a_chip_comes_back_whole_with_its_run_recorded(monkeypatch: pytest.MonkeyPatch, tmp_path: Path, small_panel: tuple) -> None:
    """C1, C2, C8, A6: every record of the panel with its probabilities, and a record without a genotype or a person."""
    panel, sites, markers = small_panel
    folder = tmp_path / "jobs"
    folder.mkdir()
    engine = StubEngine(sites)
    imputed, chip = run(monkeypatch, markers, panel, engine, folder)
    assert imputed.rows.select(ALLELE).rows() == sites.select(ALLELE).rows()
    assert imputed.haplotypes.equals(imputed.rows.select(HAPLOTYPE_PROBABILITIES.names()))
    assert imputed.rows.select("gp0", "gp1", "gp2", "ap1", "ap2").null_count().sum_horizontal().item() == 0
    (job,) = engine.jobs
    assert (job.impute, job.seed, job.target["pos"].to_list()) == (True, 7, [m.pos for m in markers if m.sent])
    assert list(folder.iterdir()) == []

    record = imputed.record
    states = {c.chrom: (c.state, c.reason) for c in record.contigs}
    sex = (ContigState.FAILED, FailureReason.SEX_CHROMOSOME_COPIES)
    assert states == {CONTIG: (ContigState.DONE, None), "X": sex, "Y": sex, "MT": sex}
    assert imputed.failed == {name: FailureReason.SEX_CHROMOSOME_COPIES for name in ("X", "Y", "MT")}
    assert record.markers["total"] == len(markers) == record.markers["sent"] + record.markers["no_call"]
    assert record.chip == CHIP and record.decimals == 2 and f"genetic_map:{CONTIG}" in record.datasets
    assert "synthetic person" not in record.model_dump_json()

    out = joined_view(imputed, sites)
    no_call = next(m for m in markers if not m.valid)
    assert set(out.filter(pl.col("pos") == no_call.pos)["state"]) == {"imputed"}
    sent = {(CONTIG, m.pos, *m.sent): m.copies for m in markers if m.sent}
    measured = out.filter(pl.col("state") == "measured")
    assert {tuple(row[name] for name in ALLELE): row["copies"] for row in measured.to_dicts() if tuple(row[name] for name in ALLELE) in sent} == sent


def test_a_person_with_the_reference_everywhere_is_imputed(monkeypatch: pytest.MonkeyPatch, tmp_path: Path, small_panel: tuple) -> None:
    """T2: zero copies are something to send."""
    panel, sites, markers = small_panel
    plain = [Marker(m.pos, m.ref, (m.ref, m.ref), sent=m.sent) for m in markers if m.sent]
    imputed, _ = run(monkeypatch, plain, panel, StubEngine(sites), tmp_path)
    assert CONTIG not in imputed.failed
    assert set(joined_view(imputed, sites)["copies"].drop_nulls()) == {0}


@pytest.mark.parametrize("switch", ["leave_out_probabilities", "unmarked"])
def test_an_engine_that_breaks_its_promise_fails_the_contig(switch: str, monkeypatch: pytest.MonkeyPatch, tmp_path: Path, small_panel: tuple) -> None:
    """T9, B8: no probabilities, or filled places not marked so; nothing on the contig is then imputed."""
    panel, sites, markers = small_panel
    imputed, _ = run(monkeypatch, markers, panel, StubEngine(sites, **{switch: True}), tmp_path)
    assert imputed.failed[CONTIG] is FailureReason.ENGINE_OUTPUT_INVALID
    assert imputed.rows.is_empty()
    out = joined_view(imputed, sites)
    assert "imputed" not in set(out["state"])
    lost = out.filter(pl.col("state") == "not_visible")
    assert set(lost["not_visible_detail"]) == {"engine_output_invalid"}


class FailsOnce(StubEngine):
    """Out of memory on one contig, an answer on the others."""

    def __init__(self, sites: pl.DataFrame, chrom: str) -> None:
        super().__init__(sites)
        self.chrom = chrom

    def run(self, job: EngineJob) -> EngineResult:
        if job.panel.chrom == self.chrom:
            raise view.EngineError(FailureReason.OUT_OF_MEMORY, "synthetic")
        return super().run(job)


def test_one_failed_contig_leaves_the_others_standing(monkeypatch: pytest.MonkeyPatch, tmp_path: Path, small_panel: tuple) -> None:
    """B5: three contigs with the same records; one fails, one has no marker to send."""
    panel, sites, markers = small_panel
    contigs = {name: panel.contigs[CONTIG].model_copy(update={"chrom": name, "contig_name": f"chr{name}"}) for name in ("20", "21", CONTIG)}
    every = pl.concat([sites.with_columns(pl.lit(name).alias("chrom")) for name in contigs])
    every.write_parquet(tmp_path / "every.parquet")
    three = panel.model_copy(update={"contigs": contigs, "sites": tmp_path / "every.parquet"})
    both = [Marker(m.pos, m.ref, m.called, m.sent, m.reason, m.valid, chrom=chrom) for chrom in ("21", CONTIG) for m in markers]
    imputed, _ = run(monkeypatch, both, three, FailsOnce(every, "21"), tmp_path)
    assert {name: imputed.failed.get(name) for name in contigs} == {"20": FailureReason.TOO_FEW_MARKERS, "21": FailureReason.OUT_OF_MEMORY, CONTIG: None}
    assert set(imputed.rows["chrom"]) == {CONTIG}
    states = {name: set(joined_view(imputed, every.filter(pl.col("chrom") == name)).filter(pl.col("chrom") == name)["state"]) for name in contigs}
    assert states == {"20": {"not_visible"}, "21": {"not_visible", "measured"}, CONTIG: {"imputed", "measured"}}

    alone, _ = run(monkeypatch, both, three, StubEngine(every), tmp_path, contigs=["chr22"])
    left_out = joined_view(alone, every).filter((pl.col("chrom") == "20"))
    assert set(left_out["not_visible_reason"]) == {"chromosome_not_imputed"} and set(left_out["not_visible_detail"]) == {"not_requested"}


def test_what_cannot_be_imputed_is_refused_before_a_run(monkeypatch: pytest.MonkeyPatch, tmp_path: Path, small_panel: tuple) -> None:
    panel, sites, markers = small_panel
    engine = StubEngine(sites)
    monkeypatch.setattr(view, "fit_markers", lambda *args, **kwargs: fit_of(markers))
    monkeypatch.setattr(view, "tested_alleles", lambda *args, **kwargs: None)
    chip = chip_facet(markers)

    def attempt(loaded: Loaded = chip, **options: object) -> None:
        impute_chip(loaded, panel, engine, genetic_map=FlatMap(), seed=1, folder=tmp_path, **options)

    with pytest.raises(ValueError, match="lift the facet"):
        attempt(chip.model_copy(update={"facets": chip.facets.with_columns(pl.lit("GRCh37").alias("assembly_label"))}))
    with pytest.raises(ValueError, match="resolve_ref"):
        attempt(chip.model_copy(update={"calls": chip.calls.with_columns(pl.lit(None, dtype=pl.String).alias("ref"))}))
    with pytest.raises(ValueError, match="array facet"):
        attempt(chip.model_copy(update={"facets": chip.facets.with_columns(pl.lit(None, dtype=pl.String).alias("callset_type"))}))
    with pytest.raises(ValueError, match="no contig 5"):
        attempt(contigs=["5"])
    engine.gives_haplotype_probabilities = False
    with pytest.raises(ValueError, match="per-haplotype"):
        attempt()
    assert engine.jobs == []


def test_a_report_of_another_facet_is_refused() -> None:
    """The alleles are read from the facet by `source_row`: rows that do not line up would answer for the wrong place."""
    markers = [Marker(AT, "A", ("A", "C"), sent=("A", "C")), Marker(AT + 1, "G", ("G", "G"), sent=("G", "T"))]
    calls = chip_facet(markers).calls.select("chrom", "pos", "ids", "ref", "gt_alleles", "source_gt").collect()
    assert dict(view._chip_alleles(calls, fit_of(markers).report, None).schema) == dict(CHIP_ALLELES)
    with pytest.raises(ValueError, match="canonical order"):
        view._chip_alleles(calls.reverse(), fit_of(markers).report, None)


# --- the imputed facet -------------------------------------------------------------------------------------------


def test_every_engine_record_survives_a_write_and_a_read_with_its_probabilities(monkeypatch: pytest.MonkeyPatch, tmp_path: Path, small_panel: tuple) -> None:
    """T10, C1, C7: the least certain record included, sent places as the engine wrote them, linked to the chip."""
    panel, sites, markers = small_panel
    imputed, chip = run(monkeypatch, markers, panel, StubEngine(sites), tmp_path)
    facet = imputed_facet(imputed, chip)
    row, chip_id = facet.facets.collect().row(0, named=True), chip.facets.collect()["facet_id"][0]
    assert (row["callset_type"], row["relation"], row["derived_from"], row["subject"]) == ("imputed", IMPUTED_FROM, chip_id, "synthetic person")
    (link,) = facet.links.collect().to_dicts()
    assert (link["from_facet_id"], link["to_facet_id"], link["provenance"]["step"]) == (chip_id, row["facet_id"], "stub")
    assert link["provenance"]["derivation_inputs"][0]["sha256"] == panel.digest

    def held(loaded: Loaded) -> dict[tuple, tuple]:
        calls = loaded.calls.select("chrom", "pos", "source_ref", pl.col("alts").list.first().alias("alt"), "gp", "dosage", "gt", "phased").collect()
        return {r[:4]: (tuple(r[4]), r[5], tuple(r[6]), tuple(r[7])) for r in calls.iter_rows()}

    printed = {tuple(r[n] for n in ALLELE): ((r["gp0"], r["gp1"], r["gp2"]), r["dosage"], (r["hap1"], r["hap2"]), (True, True)) for r in imputed.rows.to_dicts()}
    least = min(printed, key=lambda key: max(printed[key][0]))
    assert max(printed[least][0]) < 0.6
    assert held(facet) == printed
    assert facet.calls.select("imputation_r2").collect()["imputation_r2"].to_list() == pytest.approx([0.5] * len(printed))
    path = tmp_path / "imputed.vcf.gz"
    write_vcf(facet, path)
    assert held(load(path)) == printed


def test_the_facets_identity_follows_the_probabilities(monkeypatch: pytest.MonkeyPatch, tmp_path: Path, small_panel: tuple) -> None:
    """Two runs with one best guess at every place and other chances are two facets; the same run again is the same one."""
    panel, sites, markers = small_panel
    imputed, chip = run(monkeypatch, markers, panel, StubEngine(sites), tmp_path)
    shifted = imputed.model_copy(update={"rows": imputed.rows.with_columns(pl.col("gp1").alias("gp2"), pl.col("gp2").alias("gp1"))})
    first, again, other = (imputed_facet(one, chip).facets.collect()["facet_id"][0] for one in (imputed, imputed, shifted))
    assert first == again != other


def test_a_facet_is_not_made_from_nothing_or_for_another_chip(monkeypatch: pytest.MonkeyPatch, tmp_path: Path, small_panel: tuple) -> None:
    panel, sites, markers = small_panel
    imputed, chip = run(monkeypatch, markers, panel, StubEngine(sites), tmp_path)
    with pytest.raises(ValueError, match="not the facet"):
        imputed_facet(imputed, chip_facet(markers[1:]))
    with pytest.raises(ValueError, match="no contig was imputed"):
        imputed_facet(imputed.model_copy(update={"rows": imputed.rows.clear()}), chip)
    with pytest.raises(ValueError, match="repeat a record"):
        imputed_facet(imputed.model_copy(update={"rows": pl.concat([imputed.rows, imputed.rows.head(1)])}), chip)
    with pytest.raises(ValueError, match="no genotype probabilities"):
        imputed_facet(imputed.model_copy(update={"rows": imputed.rows.with_columns(pl.lit(None, dtype=pl.Float32).alias("gp2"))}), chip)
