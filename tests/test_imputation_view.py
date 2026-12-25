"""RM366: a chip through an engine, who answers for each place, and the engine's rows as a facet (T2, T9, T10, TQ1).

The people, the panel and the engine are synthetic (`imputation_fixtures`). The marker reports are written by hand, so
the view is judged against the specification's table and not against the fitting code. The random test holds a second,
plain-Python reading of that table, `answer`, and a control shows that it notices a wrong one.
"""

import gzip
import random
from collections import Counter
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path

import polars as pl
import pytest

from just_vcf import Loaded, ReferenceStore, load, load_rows, resolve_ref, write_vcf
from just_vcf.imputation import view
from just_vcf.imputation.contract import (
    ENGINE_ROWS, HAPLOTYPE_PROBABILITIES, JOINED_VIEW, MARKER_REPORT, PANEL_SITES, SUPER_POPULATIONS, TARGET, ContigRun, ContigState,
    EngineError, EngineJob, EngineResult, FailureReason, FrequencyBand, MarkerReason, Panel, ProgramRun, RunRecord,
)
from just_vcf.imputation.engine_io import check_engine_rows, check_target, read_engine_rows, write_target
from just_vcf.imputation.genetic_map import GeneticMap
from just_vcf.imputation.markers import MARKER_COUNTS, MARKER_PLACES, MarkerFit
from just_vcf.imputation.view import CHIP_ALLELES, Imputed, impute_chip, imputed_facet, joined_view
from just_vcf.links import IMPUTED_FROM
from imputation_fixtures import CONTIG, StubEngine, make_panel
from test_imputation_markers import chip as resolved_chip, marker as resolved_marker, on_grch38
from test_probes import export
from test_reference import write_fasta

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
    def kind(self) -> str:
        return "indel" if self.code or any(len(allele) > 1 for allele in (self.ref or "", *(self.called or ()))) else "snv"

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
    places = pl.DataFrame(
        [{"source_row": i, "chrom": m.chrom, "panel_chrom": m.chrom, "pos": m.pos, "place": m.pos, "kind": m.kind} for i, m in enumerate(markers)], schema=MARKER_PLACES
    )
    return MarkerFit(report=report, target=target, counts=counts, places=places)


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
    calls = chip.calls.select("chrom", "pos", "ids", "ref", "gt_alleles").collect()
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
        chances = [row[name] for name in ("p0", "p1", "p2", "chance_alternate", "q_engine", "q_engine_at_least", "quality", "quality_origin")]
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
        (Marker(AT, "A", None, reason=MarkerReason.NO_CALL, valid=False), {"C": "no_call", "AT": None}),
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


REPEAT = "GCATTGACC" + "GATTTTTTTTTTC" + "ACGTTGCAAGCTGATCCGTA" * 3
"""A run of ten `T`s: its first is at position 12, and an insertion there is written after the `A` at 11."""


@pytest.fixture
def repeat_store(tmp_path: Path) -> ReferenceStore:
    store = ReferenceStore.open(tmp_path / "repeat")
    store.add_fasta(write_fasta(tmp_path / "repeat.fa", {CONTIG: REPEAT}), assembly_label="GRCh38")
    return store


@pytest.mark.parametrize("copies", [0, 1, 2])
def test_an_insertion_written_elsewhere_in_a_repeat_has_one_answer(copies: int, repeat_store: ReferenceStore) -> None:
    """C3, C4: the panel writes it at the left end, the chip five bases on. The sent record, the shown allele and a third
    spelling are one variant, and what the chip shows of it leaves no further insertion there to the engine."""
    left, right = 11, 16
    assert REPEAT[left - 1 : left + 1] == "AT" and REPEAT[right - 1] == "T"
    sites = site_table([(CONTIG, left, "A", "AT"), (CONTIG, left, "A", "ATT"), (CONTIG, left, "A", "C")])
    called = ("T",) * (2 - copies) + ("TT",) * copies
    marker = Marker(right, "T", called, reason=MarkerReason.POSITION_NOT_IN_PANEL, tested=("TT",), code="DI")
    imputed = hand_made([marker], sites)
    asked = [(CONTIG, left, "A", "AT"), (CONTIG, right, "T", "TT"), (CONTIG, left + 3, "TT", "TTT"), (CONTIG, left, "A", "ATT"), (CONTIG, left, "A", "C")]
    rows = ask(imputed, sites, *asked, reference=repeat_store)
    one = (MEASURED, None, copies)
    assert [answer_of(row) for row in rows] == [one, one, one, (MEASURED, None, 0) if copies else IMPUTED, IMPUTED]
    everything = joined_view(imputed, sites, reference=repeat_store)
    assert everything.select(ALLELE).rows() == sites.select(ALLELE).sort(ALLELE).rows(), "the chip's spelling is not a fourth variant"
    kept = imputed.model_copy(update={"reference": repeat_store})
    assert joined_view(kept, sites).equals(everything)
    # The control: without the sequence nothing says that the two are one.
    assert [answer_of(row) for row in ask(imputed, sites, *asked[:2])] == [IMPUTED, one]


def test_a_marker_written_elsewhere_is_sent_on_the_panels_record_and_answers_for_it(repeat_store: ReferenceStore, small_panel: tuple, tmp_path: Path) -> None:
    """A2, C3: the same through the real fit, given the store its REF was read from."""
    sites = site_table([(CONTIG, 11, "A", "AT"), (CONTIG, 40, REPEAT[39], "ACGT"[REPEAT[39] == "A"])])
    sites.write_parquet(tmp_path / "sites.parquet")
    panel = small_panel[0].model_copy(update={"sites": tmp_path / "sites.parquet"})
    (collection,) = repeat_store.collections()
    chip = resolved_chip(resolved_marker(16, ["T", "TT"], "T", text="DI"), ref_seqcol_digest=collection)
    engine = StubEngine(sites)
    imputed = impute_chip(chip, panel, engine, genetic_map=FlatMap(), seed=1, folder=tmp_path, reference=repeat_store)
    assert engine.jobs[0].target.select("pos", "ref", "alt", "copies").rows() == [(11, "A", "AT", 1)]
    rows = ask(imputed, sites, (CONTIG, 11, "A", "AT"), (CONTIG, 16, "T", "TT"))
    assert [answer_of(row) for row in rows] == [(MEASURED, None, 1)] * 2
    assert joined_view(imputed, sites)["state"].to_list() == [MEASURED, "imputed"]


def test_an_imputed_variant_has_one_answer_under_every_spelling(repeat_store: ReferenceStore) -> None:
    sites = site_table([(CONTIG, 11, "AT", "A")])
    rows = ask(hand_made([], sites), sites, (CONTIG, 11, "AT", "A"), (CONTIG, 15, "TT", "T"), (CONTIG, 11, "ATT", "AT"), (CONTIG, 11, "ATT", "A"), reference=repeat_store)
    assert [answer_of(row) for row in rows] == [IMPUTED, IMPUTED, IMPUTED, OUTSIDE]
    assert len({tuple(row[name] for name in ("p0", "p1", "p2", "chance_alternate", "frequency_band", "quality")) for row in rows[:3]}) == 1


TWICE = [(CONTIG, 11, "A", "AT"), (CONTIG, 16, "T", "TT")]
"""One insertion a panel holds as two records."""


@pytest.mark.parametrize("apart", [0.0, 0.01, 0.02])
def test_a_variant_the_panel_holds_twice_has_one_answer(apart: float, repeat_store: ReferenceStore) -> None:
    """Audit C: the earlier record answers for every spelling, the later one's own included. Farther apart than one printed unit the
    two contradict each other, and there is no chance to give."""
    sites = pl.concat([site_table(TWICE[:1], ac=20), site_table(TWICE[1:], ac=2)])
    imputed = hand_made([], sites)
    second = pl.col("pos") == 16
    moved = imputed.rows.with_columns(
        pl.when(second).then(pl.col("gp0") - apart).otherwise("gp0").alias("gp0"), pl.when(second).then(pl.col("gp1") + apart).otherwise("gp1").alias("gp1"),
    )
    imputed = imputed.model_copy(update={"rows": moved})
    rows = ask(imputed, sites, (CONTIG, 14, "T", "TT"), *TWICE[::-1], reference=repeat_store)
    assert len({tuple(value for name, value in row.items() if name not in ALLELE) for row in rows}) == 1
    row, chances = rows[0], ("p0", "p1", "p2", "chance_alternate", "q_engine", "q_engine_at_least", "quality", "quality_origin", "may_state_chance", "why_no_chance")
    assert row["state"] == "imputed" and row["frequency_band"] == FrequencyBand.COMMON.value
    if apart > 0.01:
        assert all(row[name] is None for name in (*chances, "chance_reference"))
    else:
        assert row["p0"] == pytest.approx(PRINTED[0]) and row["may_state_chance"] is False
    assert joined_view(imputed, sites, reference=repeat_store).select("state", *chances).unique().height == 1


def test_variants_the_panel_answers_two_ways_are_counted(repeat_store: ReferenceStore, small_panel: tuple, tmp_path: Path) -> None:
    """The stub answers by frequency, so records of two frequencies disagree. The controls: one frequency, and no sequence to know them by."""
    base = site_table([(CONTIG, 40, REPEAT[39], "ACGT"[REPEAT[39] == "A"])])
    (collection,) = repeat_store.collections()
    chip = resolved_chip(resolved_marker(40, [REPEAT[39]] * 2, REPEAT[39]), ref_seqcol_digest=collection)

    def counted(second: int, store: ReferenceStore | None) -> tuple[int, int]:
        sites = pl.concat([site_table(TWICE[:1], ac=20), site_table(TWICE[1:], ac=second), base])
        sites.write_parquet(tmp_path / "sites.parquet")
        panel = small_panel[0].model_copy(update={"sites": tmp_path / "sites.parquet"})
        imputed = impute_chip(chip, panel, StubEngine(sites), genetic_map=FlatMap(), seed=1, folder=tmp_path, reference=store)
        return imputed.contradicted, sum("more than one record" in text for text in imputed.record.warnings)

    assert counted(60, repeat_store) == (1, 1)
    assert counted(20, repeat_store) == counted(60, None) == (0, 0)


def test_calls_that_disagree_about_one_variant_leave_it_to_the_engine(repeat_store: ReferenceStore) -> None:
    """A3 across spellings: neither call is picked, unless one of them is what was sent."""
    sites = site_table([(CONTIG, 11, "A", "AT")])
    one = Marker(14, "T", ("T", "TT"), reason=MarkerReason.POSITION_NOT_IN_PANEL, code="DI")
    none = Marker(17, "T", ("T", "T"), reason=MarkerReason.POSITION_NOT_IN_PANEL, tested=("TT",), code="DD")
    given = Marker(11, "A", ("A", "AT"), sent=("A", "AT"), code="DI")
    place = (CONTIG, 11, "A", "AT")
    found = [answer_of(ask(hand_made(chip, sites), sites, place, reference=repeat_store)[0]) for chip in ([one, none], [one], [none], [given, none])]
    assert found == [IMPUTED, (MEASURED, None, 1), (MEASURED, None, 0), (MEASURED, None, 1)]


def test_the_chance_of_the_reference_is_given_only_where_nothing_else_can_stand_there() -> None:
    """D1: no copy of one alternate is not two copies of the reference."""
    records = {
        "alone": (AT, "A", "C"), "beside one that is absent": (AT + 10, "A", "C"), "absent": (AT + 10, "A", "G"),
        "beside one that may be there": (AT + 20, "A", "C"), "may be there": (AT + 20, "A", "G"),
        "inside a deletion": (AT + 32, "A", "C"), "deletion": (AT + 30, "GGA", "G"), "after the deletion": (AT + 33, "A", "C"),
        "beside a call": (AT + 40, "A", "AT"), "beside a reference call": (AT + 50, "A", "AT"),
    }  # fmt: skip
    sites = site_table([(CONTIG, *record) for record in sorted(records.values())])
    shown = Marker(AT + 40, "A", ("G", "G"), reason=MarkerReason.ALLELE_NOT_IN_PANEL)
    plain = Marker(AT + 50, "A", ("A", "A"), reason=MarkerReason.ALLELE_NOT_IN_PANEL, tested=("G",))
    imputed = hand_made([shown, plain], sites)
    none = pl.col("pos") == AT + 10
    rows = imputed.rows.with_columns(
        pl.when(none & (pl.col("alt") == "G")).then(1.0).otherwise("gp0").cast(pl.Float32).alias("gp0"),
        *(pl.when(none & (pl.col("alt") == "G")).then(0.0).otherwise(name).cast(pl.Float32).alias(name) for name in ("gp1", "gp2")),
    )
    out = {tuple(row[name] for name in ALLELE[1:]): row for row in joined_view(imputed.model_copy(update={"rows": rows}), sites).to_dicts()}
    given = {name for name, record in records.items() if out[record]["chance_reference"] is not None}
    assert given == {"alone", "beside one that is absent", "after the deletion", "beside a reference call"}
    assert all(out[record]["chance_alternate"] is not None for record in records.values())
    assert out[records["alone"]]["chance_reference"] == pytest.approx(PRINTED[0] + PRINTED[1], abs=1e-6)


def test_a_marker_whose_kind_a_lift_lost_measures_nothing(small_panel: tuple, tmp_path: Path) -> None:
    """A3, C3, C5: one base for one base is what an insertion probe reads as too. The control is the same call with its text."""
    sites = site_table([(CONTIG, AT, "A", "C"), (CONTIG, AT, "A", "AT"), (CONTIG, AT + 9, "G", "T")])
    sites.write_parquet(tmp_path / "sites.parquet")
    panel = small_panel[0].model_copy(update={"sites": tmp_path / "sites.parquet"})
    other = resolved_marker(AT + 9, ["G", "T"], "G")

    def answers(chip: Loaded) -> dict[str, tuple]:
        imputed = impute_chip(chip, panel, StubEngine(sites), genetic_map=FlatMap(), seed=1, folder=tmp_path)
        rows = ask(imputed, sites, *((CONTIG, AT, "A", alt) for alt in ("C", "AT", "T", "ATT")))
        return {row["alt"]: (answer_of(row), row["note"]) for row in rows}

    lost = answers(resolved_chip(resolved_marker(AT, ["A", "A"], source_gt=None), other, relation="liftover_to"))
    assert lost == {alt: (state, "unresolved_by_loader") for alt, state in {"C": IMPUTED, "AT": IMPUTED, "T": OUTSIDE, "ATT": OUTSIDE}.items()}
    kept = answers(resolved_chip(resolved_marker(AT, ["A", "A"]), other))
    assert kept["C"] == ((MEASURED, None, 0), None) and kept["AT"][0] == IMPUTED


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
    # Given where the record is the only one at its place and the chip shows nothing else there, and only there.
    alone = {pos for pos, n in Counter(pos for _, pos, *_ in held).items() if n == 1}
    alone -= {m.pos for m in markers if m.valid and set(m.called) != {m.ref}}
    assert filled["chance_reference"].is_not_null().to_list() == [pos in alone for pos in filled["pos"]] and alone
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


# --- the run through the real marker fit and real files --------------------------------------------------------


class FileEngine:
    """Knows the person's copies, and goes through files as a program would: the input is written, checked and read back by a
    reader of this test's own, the answer is VCF text in Beagle's layout, and the adapters' reader and checks take it in."""

    name, version, sha256, map_format, gives_haplotype_probabilities = "file", "1", "1" * 64, "plink", True

    def __init__(self, truth: dict[tuple[int, str, str], int]) -> None:
        self.truth = truth
        self.received: dict[str, dict[tuple[int, str, str], str]] = {}

    def run(self, job: EngineJob) -> EngineResult:
        check_target(job.target, job.sites)
        path = write_target(job.target, job.folder / "target.vcf.gz", contig_name=job.panel.contig_name)
        lines = [line.split("\t") for line in gzip.decompress(path.read_bytes()).decode().splitlines() if not line.startswith("#")]
        given = {(int(f[1]), f[3], f[4]): f[9] for f in lines}
        self.received[job.panel.chrom] = given
        header = ["##fileformat=VCFv4.2", "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "sample"])]
        body = []
        for record in job.sites.select("pos", "ref", "alt").iter_rows():
            if record in given:
                copies, sure, info = {"0/0": 0, "0/1": 1, "1/1": 2}[given[record]], 1.0, "DR2=1.00"
            else:
                copies, sure, info = self.truth[record], 0.9, "DR2=0.80;IMP"
            haplotypes = [sure if slot < copies else 1 - sure for slot in (0, 1)]
            gp = [(1 - haplotypes[0]) * (1 - haplotypes[1]), haplotypes[0] * (1 - haplotypes[1]) + haplotypes[1] * (1 - haplotypes[0]), haplotypes[0] * haplotypes[1]]
            sample = ":".join([f"{int(copies > 0)}|{int(copies > 1)}", f"{sum(haplotypes):.2f}", *(f"{h:.2f}" for h in haplotypes), ",".join(f"{p:.2f}" for p in gp)])
            body.append("\t".join([job.panel.contig_name, str(record[0]), ".", record[1], record[2], ".", "PASS", info, "GT:DS:AP1:AP2:GP", sample]))
        out = job.folder / "out.vcf.gz"
        out.write_bytes(gzip.compress(("\n".join([*header, *body]) + "\n").encode()))
        rows, decimals = read_engine_rows(out, job.target, chrom=job.panel.chrom)
        check_engine_rows(rows, job.sites, decimals, need_haplotypes=True)
        run = ProgramRun(argv=("file",), exit_code=0, seconds=0.0, peak_memory_mb=None, offline=True, stderr_tail="")
        return EngineResult(rows=rows, vcf=out, decimals=decimals, run=run, settings={})


@dataclass(frozen=True)
class Export:
    """A chip file as its writer knows it: the text's rows, the reference, the panel and the person."""

    lines: dict[tuple[str, int], str]
    """The one genotype text at each place; a place probed twice alike is once here."""
    reference: dict[str, str]
    panel: Panel
    sites: pl.DataFrame
    truth: dict[tuple[int, str, str], int]
    chip: Loaded

    def measured(self) -> dict[tuple, int]:
        """C3, C4: every variant this file answers for and its copies, worked out from the text, the reference and the panel's
        list alone. A letter other than the reference settles every base change of the place; the reference alone
        settles the commonest one the panel has, which is the one a fit must choose where no manifest is configured."""
        held: dict[tuple, list[tuple[int, str]]] = {}
        for chrom, pos, _, alt, ac in self.sites.filter(pl.col("kind") == "snv").select(*ALLELE, "ac").iter_rows():
            held.setdefault((chrom, pos), []).append((ac, alt))
        out = {}
        for (chrom, pos), text in self.lines.items():
            if text == "--":
                continue
            ref = self.reference[chrom][pos - 1]
            seen = set(text) - {ref}
            settled = seen | {alt for _, alt in held.get((chrom, pos), [])} if seen else {max(held[chrom, pos])[1]} if (chrom, pos) in held else set()
            out |= {(chrom, pos, ref, alt): text.count(alt) for alt in settled}
        return out


def an_export(folder: Path, *, homozygous: bool) -> Export:
    """A 23andMe file on three contigs, read by the real loader and `resolve_ref`. Contig 21 is outside the panel and gives the
    heterozygotes that settle the strand; 22 is the one imputed; X is in the panel and is not run."""
    draw = random.Random(11)
    reference = {chrom: "".join(draw.choice("ACGT") for _ in range(12_000)) for chrom in ("21", CONTIG, "X")}
    records, truth, lines, repeated = [], {}, {}, []

    def others(base: str) -> list[str]:
        return draw.sample([other for other in "ACGT" if other != base], 3)

    for pos in range(100, 11_900, 40):
        lines["21", pos] = "".join(draw.sample([reference["21"][pos - 1], others(reference["21"][pos - 1])[0]], 2))
    for i, pos in enumerate(range(100, 11_900, 20)):
        ref = reference[CONTIG][pos - 1]
        first, second, third = others(ref)
        copies = draw.choice((0, 2)) if homozygous else draw.choice((0, 0, 1, 2))
        here = [(CONTIG, pos, ref, first, 40)]
        if i % 6 == 0:
            here.append((CONTIG, pos, ref, second, 9))
        if i % 9 == 0:
            here.append((CONTIG, pos, ref, ref + first, 12))
        shape = i % 10
        if shape != 7:  # 7: read by the chip, unknown to the panel
            records += here
            truth |= {(p, r, a): copies if a == first else 0 for _, p, r, a, _ in here}
        if shape in (0, 1, 2, 7):
            lines[CONTIG, pos] = "".join(draw.sample(ref * (2 - copies) + first * copies, 2))
        elif shape == 3 and not homozygous:
            lines[CONTIG, pos] = "--"
        elif shape == 4 and not homozygous:
            lines[CONTIG, pos] = third + ref
        if shape == 1:
            repeated.append((CONTIG, pos))
    for pos in range(100, 2_000, 50):
        ref = reference["X"][pos - 1]
        lines["X", pos] = ref * 2
        records.append(("X", pos, ref, others(ref)[0], 30))
    records.sort(key=lambda record: (record[0] == "X", record[1], record[2], record[3]))
    sites = pl.concat([site_table([record[:4]], ac=record[4]) for record in records])
    folder.mkdir(parents=True, exist_ok=True)
    made, _ = make_panel(folder / "panel", places=10)
    contigs = {name: made.contigs[CONTIG].model_copy(update={"chrom": name, "contig_name": f"chr{name}"}) for name in (CONTIG, "X")}
    sites.write_parquet(folder / "sites.parquet")
    store = ReferenceStore.open(folder / "store")
    store.add_fasta(write_fasta(folder / "all.fa", reference), assembly_label="GRCh38")
    rows = [(f"rs{i}", *place, text) for i, (place, text) in enumerate(lines.items())]
    rows += [(f"rs9{i}", *place, lines[place]) for i, place in enumerate(repeated)]
    chip = resolve_ref(on_grch38(export(folder, rows)), store)
    assert chip.facets.collect()["strand_check"].item() == "forward"
    return Export(lines, reference, made.model_copy(update={"contigs": contigs, "sites": folder / "sites.parquet"}), sites, truth, chip)


@pytest.fixture(scope="module")
def real_map(tmp_path_factory: pytest.TempPathFactory) -> GeneticMap:
    path = tmp_path_factory.mktemp("map") / "plink.chrchr22.GRCh38.map"
    path.write_text("".join(f"chr22 . {pos / 1e6} {pos}\n" for pos in range(1_000, 50_001, 1_000)))
    return GeneticMap.from_plink(path)


def test_the_measured_places_are_the_chips_own_and_every_record_survives(tmp_path: Path, real_map: GeneticMap) -> None:
    """T10, C1 to C5, C7: from a chip's text to the written facet, through the loader, the marker fit, the engine's files and the view.
    What must be measured is counted from the text, and the two lists are equal, not one inside the other."""
    given = an_export(tmp_path / "in", homozygous=False)
    engine = FileEngine(given.truth)
    imputed = impute_chip(given.chip, given.panel, engine, genetic_map=real_map, seed=1, folder=tmp_path)
    assert CONTIG not in imputed.failed

    out = joined_view(imputed, given.sites)
    states = {tuple(row[name] for name in ALLELE): (row["state"], row["copies"]) for row in out.to_dicts()}
    assert len(states) == out.height
    expected = given.measured()
    assert {place: copies for place, (state, copies) in states.items() if state == MEASURED} == expected
    here = {place for place in given.sites.select(ALLELE).iter_rows() if place[0] == CONTIG}
    assert {place for place, (state, _) in states.items() if state == "imputed"} == here - set(expected)
    assert {place for place, (state, _) in states.items() if state == "not_visible"} == set(given.sites.select(ALLELE).iter_rows()) - here - set(expected)
    uncalled = {pos for (chrom, pos), text in given.lines.items() if text == "--" and chrom == CONTIG}
    assert uncalled and all(states[place][0] == "imputed" for place in here if place[1] in uncalled)

    # B4, C8: the engine saw this contig's markers and no other's.
    record = imputed.record
    received = engine.received[CONTIG]
    assert list(engine.received) == [CONTIG] and record.markers["sent"] == len(received) == sum(run.sent for run in record.contigs)
    on_x = sum(chrom == "X" for chrom, _ in given.lines)
    assert record.markers["not_run"] == on_x
    reasons = sum(record.markers[reason.value] for reason in MarkerReason)
    assert record.markers["total"] == given.chip.calls.collect().height == record.markers["sent"] + record.markers["not_run"] + reasons

    facet = imputed_facet(imputed, given.chip)
    write_vcf(facet, tmp_path / "imputed.vcf.gz")
    back = load(tmp_path / "imputed.vcf.gz").calls.select("pos", "source_ref", pl.col("alts").list.first(), "gp", "dosage").collect()
    printed = {(row["pos"], row["ref"], row["alt"]): ([row["gp0"], row["gp1"], row["gp2"]], row["dosage"]) for row in imputed.rows.to_dicts()}
    assert {tuple(row[:3]): (row[3], row[4]) for row in back.iter_rows()} == printed
    assert {(CONTIG, *key) for key in printed} == here and min(max(gp) for gp, _ in printed.values()) < 0.85


def test_a_person_homozygous_at_every_marker_is_sent_and_imputed(tmp_path: Path, real_map: GeneticMap) -> None:
    """T2, A1: the real fit finds an alternate to send for a call of the reference alone, and the engine's file says no copies."""
    given = an_export(tmp_path / "in", homozygous=True)
    engine = FileEngine(given.truth)
    imputed = impute_chip(given.chip, given.panel, engine, genetic_map=real_map, seed=1, folder=tmp_path)
    assert CONTIG not in imputed.failed
    snvs = given.sites.filter((pl.col("chrom") == CONTIG) & (pl.col("kind") == "snv"))
    markers = {pos: text for (chrom, pos), text in given.lines.items() if chrom == CONTIG and pos in set(snvs["pos"])}
    received = engine.received[CONTIG]
    assert {pos: genotype for (pos, _, _), genotype in received.items()} == {
        pos: "0/0" if text[0] == given.reference[CONTIG][pos - 1] else "1/1" for pos, text in markers.items()
    }
    assert set(received.values()) == {"0/0", "1/1"}
    out = joined_view(imputed, given.sites).filter(pl.col("chrom") == CONTIG)
    assert {tuple(row[name] for name in ALLELE): row["copies"] for row in out.filter(pl.col("state") == MEASURED).to_dicts()} == {
        place: copies for place, copies in given.measured().items() if place[0] == CONTIG
    }
    assert set(out["state"]) == {MEASURED, "imputed"}


def test_plinks_xy_markers_do_not_stop_the_autosomes(tmp_path: Path, small_panel: tuple) -> None:
    """B4, B5, C8: through the real fit, which reports `XY` as `X`; none of the X markers counts as sent."""
    panel, sites, _ = small_panel
    single = sites.filter((pl.col("kind") == "snv") & pl.col("pos").is_unique()).head(12)
    rows = [resolved_marker(pos, [ref, alt], ref) for pos, ref, alt in single.select("pos", "ref", "alt").iter_rows()]
    rows += [resolved_marker(AT + i, ["A", "C"], "A", chrom=chrom) for i, chrom in enumerate(("XY", "X", "XY", "Y", "MT"))]
    every = pl.concat([sites, site_table([("X", AT + i, "A", "C") for i in range(3)])])
    every.write_parquet(tmp_path / "every.parquet")
    chip = resolved_chip(*rows)
    imputed = impute_chip(chip, panel.model_copy(update={"sites": tmp_path / "every.parquet"}), StubEngine(every), genetic_map=FlatMap(), seed=1, folder=tmp_path, contigs=[CONTIG, "XY"])
    assert CONTIG not in imputed.failed
    markers = imputed.record.markers
    assert (markers["total"], markers["sent"], markers["not_run"]) == (17, 12, 3)
    asked = pl.DataFrame([("XY", AT, "A", "C"), ("X", AT + 1, "A", "C"), ("X", AT + 1, "A", "G")], schema=ALLELE, orient="row")
    assert joined_view(imputed, every, asked=asked).select("chrom", "state", "copies").rows() == [("X", MEASURED, 1), ("X", MEASURED, 1), ("X", MEASURED, 0)]


@pytest.mark.parametrize(
    ("reason", "saw"),
    [(FailureReason.ENGINE_NOT_FOUND, False), (FailureReason.NO_ISOLATION, False), (FailureReason.TIMED_OUT, True), (FailureReason.TOO_FEW_MARKERS, False), (FailureReason.TOO_FEW_MARKERS, True)],
)
def test_markers_count_as_sent_only_where_an_engine_was_started(
    reason: FailureReason, saw: bool, monkeypatch: pytest.MonkeyPatch, tmp_path: Path, small_panel: tuple
) -> None:
    """C8. Too few markers may be the adapter's word before a start, or the program's own, and then its failure is the cause."""
    panel, sites, markers = small_panel
    imputed, _ = run(monkeypatch, markers, panel, FailsOnce(sites, CONTIG, reason, started=saw), tmp_path)
    fitted = sum(m.sent is not None for m in markers)
    assert imputed.failed[CONTIG] is reason
    assert (imputed.record.markers["sent"], imputed.record.markers["not_run"]) == ((fitted, 0) if saw else (0, fitted))


def test_insertions_compared_without_the_reference_are_counted_in_the_record(monkeypatch: pytest.MonkeyPatch, tmp_path: Path, small_panel: tuple) -> None:
    panel, sites, markers = small_panel
    coded = Marker(AT, "A", ("A", "AT"), reason=MarkerReason.POSITION_NOT_IN_PANEL, code="DI")
    without, _ = run(monkeypatch, markers, panel, StubEngine(sites), tmp_path)
    with_one, _ = run(monkeypatch, [*markers, coded], panel, StubEngine(sites), tmp_path)
    said = [[text for text in one.record.warnings if "without the reference sequence" in text] for one in (without, with_one)]
    assert said[0] == [] and len(said[1]) == 1 and said[1][0].startswith("1 ")


class FailsOnce(StubEngine):
    """A failure on one contig, out of memory unless told otherwise, and an answer on the others."""

    def __init__(self, sites: pl.DataFrame, chrom: str, reason: FailureReason = FailureReason.OUT_OF_MEMORY, *, started: bool = True) -> None:
        super().__init__(sites)
        self.chrom, self.reason, self.started = chrom, reason, started

    def run(self, job: EngineJob) -> EngineResult:
        if job.panel.chrom == self.chrom:
            raise EngineError(self.reason, "synthetic") from (EngineError(FailureReason.ENGINE_REJECTED, "synthetic") if self.started else None)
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
    calls = chip_facet(markers).calls.select("chrom", "pos", "ids", "ref", "gt_alleles").collect()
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
