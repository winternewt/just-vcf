"""`phase_from_panel`, `cut_weak_joins` and `fit_join_calibration` on synthetic people (RM365).

The person is drawn from the synthetic panel, so their two haplotypes are known; the facet is written as `normalize`
leaves one. The expected phase is read from those haplotypes, never from what the step returns. Engines are stubs:
one that knows the haplotypes, one that answers at random (the control), and ones that each break one promise.
"""

import math
import multiprocessing
import random
from collections import Counter
from itertools import count
from pathlib import Path

import polars as pl
import pytest

pysam = pytest.importorskip("pysam")

from imputation_fixtures import CONTIG, FIRST_POS, STEP, StubEngine, digest, make_panel  # noqa: E402

from just_vcf import cis_phased_blocks, clear_cache  # noqa: E402
from just_vcf import cache as cache_module  # noqa: E402
from just_vcf.imputation.contract import (  # noqa: E402
    JOIN_CALIBRATION, JOINS, PHASE_SITES, ContigState, EngineError, EngineJob, EngineResult, FailureReason, Panel, PanelContig, UnphasedReason,
)
from just_vcf.imputation.phase import (  # noqa: E402
    DISTANCE_BANDS, MIN_JOINS, READ_PHASERS, SHARE_BANDS, Phased, binomial_at_most, cut_weak_joins, error_bound, fit_join_calibration, join_cells, panel_halves,
    panel_label, phase_from_panel,
)
import just_vcf.imputation.phase as phase_module  # noqa: E402
from just_vcf.imputation.panel import build_panel, open_panel  # noqa: E402
from just_vcf.links import NORMALIZED, PHASED_FROM, link_disagreements  # noqa: E402
from just_vcf.loading import Loaded  # noqa: E402
from just_vcf.schema import BLOCKS, CALLS, FACETS, canonical_order, conform  # noqa: E402

PERSON = "P005"
PHASE_COLUMNS = {"facet_id", "phased", "phase_sets", "phase_set_kinds", "phase_quality", "gt", "gt_alleles", "hq"}
"""What a phased heterozygote may differ in from its input row."""


def call(chrom: str, pos: int, ref: str, alt: str, gt: list[int | None], **more: object) -> dict:
    """One row as `normalize` leaves it: one alternate, REF read and matched, unphased."""
    alleles = [ref, alt]
    row = {
        "facet_id": "input", "chrom": chrom, "pos": pos, "end_pos": pos + len(ref) - 1, "ref": ref, "source_ref": ref, "source_ref_read": True, "ref_check": "match",
        "alts": [alt], "gt": gt, "gt_alleles": [None if g is None else alleles[g] for g in gt], "phased": [False] * len(gt),
        "phase_sets": [None] * len(gt), "phase_set_kinds": [None] * len(gt), "evidence_basis": "assay", "filters": ["PASS"],
        "vrs_allele_ids": [f"ga4gh:VA.{chrom}-{pos}-{ref}-{allele}" for allele in alleles],
    }
    return {**row, **more}


def facet_of(rows: list[dict], blocks: list[dict] | None = None, **stated: object) -> Loaded:
    facet = {
        "facet_id": "input", "source_sha256": "0" * 64, "family": "vcf", "assembly_label": "GRCh38", "ref_seqcol_digest": "SQ.synthetic", "callset_type": "wgs",
        "absence_means": "weak_reference", "variant_classes": [{"variant_class": "snv", "alleles": 1}, {"variant_class": "indel", "alleles": 1}],
        "derived_from": None, "relation": NORMALIZED, "derivation_inputs": [], **stated,
    }
    frame = pl.LazyFrame(rows, schema=CALLS)
    spans = pl.LazyFrame(blocks, schema=BLOCKS) if blocks else pl.LazyFrame(schema=BLOCKS)
    return Loaded(facets=conform(pl.LazyFrame([facet], schema={name: FACETS[name] for name in facet}), FACETS), calls=canonical_order(frame), blocks=spans)


def person_rows(sites: pl.DataFrame, pair: list[list[int]], *, turn: int = 7) -> list[dict]:
    """The person's variant rows, unphased as `0/1`; a genotype of two alternates as the two rows `normalize` makes."""
    rows = []
    records = list(sites.iter_rows(named=True))
    carried = Counter((r["chrom"], r["pos"]) for i, r in enumerate(records) if pair[0][i] + pair[1][i])
    for i, site in enumerate(records):
        a, b = pair[0][i], pair[1][i]
        if not a + b:
            continue
        where = (site["chrom"], site["pos"], site["ref"], site["alt"])
        if carried[where[:2]] == 2:
            rows.append(call(*where, [a or None, b or None], split_signal="marker"))
        else:
            rows.append(call(*where, sorted((a, b)), hq=[turn, turn + 1]))
    return rows


@pytest.fixture
def panel(tmp_path: Path) -> tuple[Panel, dict[str, list[list[int]]]]:
    return make_panel(tmp_path / "panel")


def sites_of(panel: Panel) -> pl.DataFrame:
    return pl.read_parquet(panel.sites)


_programs = count(1)


def run(person: Loaded, panel: Panel, engine: StubEngine, **options: object) -> Phased:
    """One call. Each stub is a program of its own to the cache, which reads a result back by the engine's digest."""
    if not hasattr(engine, "_numbered"):
        engine._numbered = True
        engine.sha256 = f"{next(_programs):064x}"
    if callable(options.get("calibration")):
        options["calibration"] = options["calibration"](engine, panel)
    return phase_from_panel(person, panel, engine, **{"genetic_map": None, "seed": 11, "repeats": 4, **options})


class Scrambled(StubEngine):
    """The control: every run puts each heterozygote's alternate on a copy drawn at random from the run's seed."""

    def run(self, job: EngineJob) -> EngineResult:
        draw = random.Random(job.seed)
        self.truth = [[draw.randrange(2) for _ in range(self.sites.height)]] * 2
        return super().run(job)


class Failing(StubEngine):
    """Fails on `contig`, or only on runs whose seed is in `seeds`."""

    def __init__(self, *args: object, contig: str = CONTIG, seeds: frozenset[int] | None = None, reason: FailureReason = FailureReason.OUT_OF_MEMORY, **kwargs: object) -> None:
        super().__init__(*args, **kwargs)
        self.contig, self.seeds, self.reason = contig, seeds, reason

    def run(self, job: EngineJob) -> EngineResult:
        result = super().run(job)
        if job.panel.chrom == self.contig and (self.seeds is None or job.seed in self.seeds):
            raise EngineError(self.reason, "synthetic failure")
        return result


class Changed(StubEngine):
    """Applies `change` to the rows of every run but the main one."""

    def __init__(self, *args: object, main_seed: int, change: object, **kwargs: object) -> None:
        super().__init__(*args, **kwargs)
        self.main_seed, self.change = main_seed, change

    def run(self, job: EngineJob) -> EngineResult:
        result = super().run(job)
        return result if job.seed == self.main_seed else result.model_copy(update={"rows": self.change(result.rows)})


def truth_first(sites: pl.DataFrame, pair: list[list[int]]) -> dict[tuple, int]:
    return {(s["chrom"], s["pos"], s["ref"], s["alt"]): pair[0][i] for i, s in enumerate(sites.iter_rows(named=True))}


def genotypes(loaded: Loaded) -> list[tuple]:
    """Every row's genotype whatever the order of its copies, the row's place first."""
    columns = ["chrom", "pos", "ref", "alts", "gt", "gt_alleles"]
    return [(c, p, r, tuple(a), sorted(map(str, g)), sorted(map(str, t))) for c, p, r, a, g, t in loaded.calls.select(columns).collect().iter_rows()]


def set_sizes(loaded: Loaded) -> dict[str, int]:
    rows = loaded.calls.filter(pl.col("phased").list.all() & pl.col("phase_sets").list.first().is_not_null()).select(pl.col("phase_sets").list.first()).collect()
    return dict(Counter(rows.to_series().to_list()))


# --- phasing ------------------------------------------------------------------------------------------


def test_the_engines_phase_is_written_on_the_persons_own_genotypes(panel: tuple) -> None:
    """TP1, P2, P3: equal genotypes in and out, the known haplotypes as phase, one set named by its first place."""
    source, haplotypes = panel
    sites, pair = sites_of(source), haplotypes[PERSON]
    person = facet_of(person_rows(sites, pair))
    before = person.calls.collect()
    phased = run(person, source, StubEngine(sites, pair))
    after = phased.loaded.calls.collect()

    assert genotypes(phased.loaded) == genotypes(person)
    assert after.schema == CALLS and phased.sites.schema == PHASE_SITES and phased.joins.schema == JOINS
    first = truth_first(sites, pair)
    got = {row: is_phased for row, is_phased in phased.sites.select("row", "phased").iter_rows()}
    phased_rows = []
    for row, (old, new) in enumerate(zip(before.iter_rows(named=True), after.iter_rows(named=True), strict=True)):
        differing = {name for name in old if old[name] != new[name]}
        if got[row]:
            phased_rows.append(new)
            assert differing <= PHASE_COLUMNS
            assert new["gt"][0] == first[(new["chrom"], new["pos"], new["ref"], new["alts"][0])]
            # The value of each copy turns with the copy.
            assert dict(zip(new["gt"], new["hq"], strict=True)) == dict(zip(old["gt"], old["hq"], strict=True))
        else:
            assert differing <= {"facet_id"}
    # Both orders occur, else nothing above shows that a genotype was turned.
    assert {row["gt"][0] for row in phased_rows} == {0, 1}
    name = str(phased_rows[0]["pos"])
    assert all(row["phase_sets"] == [name, name] and row["phase_set_kinds"] == ["ps", "ps"] and row["phased"] == [True, True] for row in phased_rows)
    assert phased.joins.height == len(phased_rows) - 1
    for join, a, b in zip(phased.joins.iter_rows(named=True), phased_rows[:-1], phased_rows[1:], strict=True):
        assert (join["pos_a"], join["pos_b"], join["distance"]) == (a["pos"], b["pos"], b["pos"] - a["pos"])
        assert join["in_cis"] == (a["gt"] == b["gt"])
        assert join["phase_set"] == name and join["quality"] is None
    assert after["phase_quality"].null_count() == after.height


def test_the_derived_facet_names_its_parent_engine_and_panel(panel: tuple) -> None:
    """Charter 5, 6; the input facet stays as it was."""
    source, haplotypes = panel
    sites = sites_of(source)
    person = facet_of(person_rows(sites, haplotypes[PERSON]))
    engine = StubEngine(sites, haplotypes[PERSON])
    phased = run(person, source, engine)
    facet = phased.loaded.facets.collect().row(0, named=True)
    links = phased.loaded.links.collect()

    assert facet["facet_id"] != "input" and (facet["derived_from"], facet["relation"]) == ("input", PHASED_FROM)
    assert facet["phasing_method"] == "stub 1"
    assert link_disagreements(phased.loaded.facets.collect(), links) == []
    inputs = links.row(0, named=True)["provenance"]["derivation_inputs"]
    assert {entry["role"]: entry["sha256"] for entry in inputs} == {"reference_panel": source.digest, "engine": engine.sha256}
    assert set(phased.loaded.calls.collect()["facet_id"]) == {facet["facet_id"]}
    assert phased.record.purpose == "phase" and phased.record.facet_id == "input"
    counts = phased.record.markers
    assert counts["total"] == person.calls.collect().height
    assert counts["heterozygous"] == counts["phased"] + sum(counts[reason.value] for reason in UnphasedReason)


def test_every_unphased_heterozygote_has_exactly_one_reason(panel: tuple) -> None:
    """TP4, P1, P5: each reason, where it is due and nowhere else."""
    source, haplotypes = panel
    sites, pair = sites_of(source), haplotypes[PERSON]
    single = sites.filter((pl.len().over("pos") == 1) & (pl.col("kind") == "snv"))
    taken = {row["pos"] for row in person_rows(sites, pair)}
    free = [row for row in single.iter_rows(named=True) if row["pos"] not in taken]
    other = next(base for base in "ACGT" if base not in (free[0]["ref"], free[0]["alt"]))
    outside = FIRST_POS + STEP // 2
    extra = [
        call(CONTIG, outside, "A", "C", [0, 1]),
        call(CONTIG, free[0]["pos"], free[0]["ref"], other, [0, 1]),
        call(CONTIG, free[1]["pos"], free[1]["ref"], free[1]["alt"], [1, None], split_signal="marker"),
        # A site split before it was read: a 0 beside the other row's alternate is that alternate.
        call(CONTIG, outside + 1, "A", "C", [1, 0], split_signal="slot_pattern"),
        call(CONTIG, outside + 1, "A", "G", [0, 1], split_signal="slot_pattern"),
        call(CONTIG, free[2]["pos"], free[2]["ref"], "<DEL>", [0, 1]),
        call(CONTIG, free[3]["pos"], free[3]["ref"], free[3]["alt"], [0, 1], ref_check="mismatch"),
        call(CONTIG, free[4]["pos"], free[4]["ref"], free[4]["alt"], [0, 1], ids=["a"]),
        call(CONTIG, free[4]["pos"], free[4]["ref"], free[4]["alt"], [1, 1], ids=["b"]),
        call("5", 100, "A", "C", [0, 1]),
        # No heterozygote: a half-call, one copy, an uncalled row, a row with no alternate.
        call(CONTIG, free[5]["pos"], free[5]["ref"], free[5]["alt"], [None, 1]),
        call(CONTIG, free[6]["pos"], free[6]["ref"], free[6]["alt"], [1]),
        call(CONTIG, free[7]["pos"], free[7]["ref"], free[7]["alt"], [None, None]),
        call(CONTIG, free[8]["pos"], free[8]["ref"], free[8]["alt"], [0, 0], alts=[]),
    ]
    person = facet_of([*person_rows(sites, pair), *extra])
    phased = run(person, source, StubEngine(sites, pair, wrong_genotype=9))
    table = phased.sites.with_columns(pl.col("reason").cast(pl.String))
    found = {(row["chrom"], row["pos"], row["alt"]): row["reason"] for row in table.iter_rows(named=True) if row["phased"] is not None}

    assert table.filter(pl.col("phased").is_not_null() & (pl.col("phased") == pl.col("reason").is_not_null())).is_empty()
    assert table.filter(pl.col("phased").is_null() & pl.col("reason").is_not_null()).is_empty()
    assert found[(CONTIG, outside, "C")] == "position_not_in_panel"
    assert found[(CONTIG, free[0]["pos"], other)] == "allele_not_in_panel"
    assert found[(CONTIG, free[1]["pos"], free[1]["alt"])] == "two_alternates"
    assert found[(CONTIG, outside + 1, "C")] == found[(CONTIG, outside + 1, "G")] == "two_alternates"
    assert found[(CONTIG, free[2]["pos"], "<DEL>")] == found[(CONTIG, free[3]["pos"], free[3]["alt"])] == "allele_unresolved"
    assert found[(CONTIG, free[4]["pos"], free[4]["alt"])] == "duplicate_record"
    assert found[("5", 100, "C")] == "contig_not_phased"
    assert {pos for _, pos, _ in found}.isdisjoint({free[i]["pos"] for i in (5, 6, 7, 8)})
    assert set(table["reason"].drop_nulls()) == {reason.value for reason in UnphasedReason}
    # P5: the panel's counts wherever it holds the allele, phased or not.
    counts = {(s["chrom"], s["pos"], s["ref"], s["alt"]): (s["ac"], s["an"]) for s in sites.iter_rows(named=True)}
    for row in table.filter(pl.col("alt").is_not_null()).iter_rows(named=True):
        stated = counts.get((row["chrom"], row["pos"], row["ref"], row["alt"]))
        if row["in_panel"] is None:
            assert row["reason"] == "allele_unresolved" and row["panel_ac"] is None
        else:
            assert row["in_panel"] == (stated is not None) and (row["panel_ac"], row["panel_an"]) == (stated or (None, None))


def test_a_genotype_the_engine_changed_leaves_ours_and_is_counted(panel: tuple) -> None:
    """P2, TP1 with an engine that breaks its promise."""
    source, haplotypes = panel
    sites, pair = sites_of(source), haplotypes[PERSON]
    person = facet_of(person_rows(sites, pair))
    nth = 5
    phased = run(person, source, StubEngine(sites, pair, wrong_genotype=nth))
    hets = phased.sites.filter(pl.col("sent") & pl.col("phased").is_not_null())
    changed = hets.with_row_index("nth").filter((pl.col("nth") + 1) % nth == 0)

    assert changed.height > 2
    assert genotypes(phased.loaded) == genotypes(person)
    assert phased.sites.filter(pl.col("genotype_disagrees"))["row"].to_list() == changed["row"].to_list()
    assert set(changed["reason"].cast(pl.String)) == {"engine_left_unphased"} and not changed["phased"].any()
    assert phased.record.markers["genotype_disagrees"] == changed.height
    assert any(warning.startswith(f"{changed.height} row(s) came back") for warning in phased.loaded.warnings)
    written = phased.loaded.calls.with_row_index("row").filter(pl.col("row").is_in(changed["row"].to_list())).collect()
    assert not written["phased"].list.any().any()


class Broken(StubEngine):
    """The true phase, but not linked at the heterozygotes in `at` (positions): a set starts there, and from there on
    the copies are the other way round, as a window that could not be linked comes. `seeds`: only those runs break."""

    def __init__(self, *args: object, at: list[int], seeds: frozenset[int] | None = None, **kwargs: object) -> None:
        super().__init__(*args, **kwargs)
        self.at, self.seeds = at, seeds

    def run(self, job: EngineJob) -> EngineResult:
        result = super().run(job)
        if self.seeds is not None and job.seed not in self.seeds:
            return result
        start = pl.col("pos").is_in(self.at) & (pl.col("hap1") != pl.col("hap2"))
        turned = start.cum_sum() % 2 == 1
        rows = result.rows.with_columns(
            (pl.col("starts_set") | start).alias("starts_set"),
            pl.when(turned).then("hap2").otherwise("hap1").alias("hap1"), pl.when(turned).then("hap1").otherwise("hap2").alias("hap2"),
        )
        return result.model_copy(update={"rows": rows})


def test_a_break_the_engine_reports_starts_a_new_set_and_joins_nobody(panel: tuple) -> None:
    """P4: a heterozygote not joined to the one before it begins a set. Skipping it would join its neighbours on a guess."""
    source, haplotypes = panel
    sites, pair = sites_of(source), haplotypes[PERSON]
    person = facet_of(person_rows(sites, pair))
    whole = run(person, source, StubEngine(sites, pair), repeats=0)
    places = whole.sites.filter(pl.col("phased") & pl.col("pos").is_unique()).sort("row")
    breaks = [places["pos"][places.height // 3], places["pos"][2 * places.height // 3]]
    broken = run(person, source, Broken(sites, pair, at=breaks), repeats=0)

    assert broken.sites["phased"].equals(whole.sites["phased"]), "the place itself is phased, in a set of its own making"
    assert broken.joins["pos_b"].to_list() == [pos for pos in whole.joins["pos_b"] if pos not in breaks]
    sets = broken.joins["phase_set"].unique(maintain_order=True).to_list()
    assert sets == [whole.joins["phase_set"][0], *map(str, breaks)]
    first = truth_first(sites, pair)
    known = {r["row"]: first[(r["chrom"], r["pos"], r["ref"], r["alt"])] for r in broken.sites.filter(pl.col("phased")).iter_rows(named=True)}
    assert all((known[a] == known[b]) == cis for a, b, cis in broken.joins.select("row_a", "row_b", "in_cis").iter_rows())


class Rewritten(StubEngine):
    """Every run's rows as `change` makes them."""

    def __init__(self, *args: object, change: object, **kwargs: object) -> None:
        super().__init__(*args, **kwargs)
        self.change = change

    def run(self, job: EngineJob) -> EngineResult:
        result = super().run(job)
        return result.model_copy(update={"rows": self.change(result.rows)})


def test_an_order_the_engine_does_not_state_is_never_read(panel: tuple) -> None:
    """P3: a `0/1` that comes back says neither what copy the alternate is on nor that a set starts there."""
    source, haplotypes = panel
    sites, pair = sites_of(source), haplotypes[PERSON]
    person = facet_of(person_rows(sites, pair))
    whole = run(person, source, StubEngine(sites, pair))
    places = whole.sites.filter(pl.col("phased") & pl.col("pos").is_unique()).sort("row")
    pos = places["pos"][places.height // 2]
    # As written the order is the wrong one: read, it would be seen in both joins.
    at = pl.col("pos") == pos
    swap = [pl.when(at).then("hap2").otherwise("hap1").alias("hap1"), pl.when(at).then("hap1").otherwise("hap2").alias("hap2")]
    unordered = run(person, source, Rewritten(sites, pair, change=lambda rows: rows.with_columns(*swap, (pl.col("phased") & ~at).alias("phased"))))

    lost = unordered.sites.filter(at & pl.col("sent"))
    assert lost.select("phased", pl.col("reason").cast(pl.String), "genotype_disagrees").rows() == [(False, "engine_left_unphased", False)]
    assert unordered.joins.filter((pl.col("pos_a") == pos) | (pl.col("pos_b") == pos)).is_empty()
    assert unordered.joins.height == whole.joins.height - 1 and unordered.joins["phase_set"].n_unique() == 1
    first = truth_first(sites, pair)
    known = {r["row"]: first[(r["chrom"], r["pos"], r["ref"], r["alt"])] for r in unordered.sites.filter(pl.col("phased")).iter_rows(named=True)}
    assert all((known[a] == known[b]) == cis for a, b, cis in unordered.joins.select("row_a", "row_b", "in_cis").iter_rows())
    # A break that stands on such a place is a break all the same, and one the engine leaves open is not taken for a link.
    for start in (at, pl.when(~at).then(False)):
        broken = run(person, source, Rewritten(sites, pair, change=lambda rows, start=start: rows.with_columns((pl.col("phased") & ~at).alias("phased"), start.alias("starts_set"))))
        assert broken.joins.height == whole.joins.height - 2 and broken.joins["phase_set"].n_unique() == 2


def test_a_break_on_a_place_that_is_left_out_is_still_a_break(panel: tuple) -> None:
    """P2, P3: a homozygote sent and returned heterozygous is left out; its neighbours are joined only if the engine joined them."""
    source, haplotypes = panel
    sites, pair = sites_of(source), haplotypes[PERSON]
    person = facet_of(person_rows(sites, pair))
    whole = run(person, source, StubEngine(sites, pair), repeats=0)
    inside = pl.col("pos").is_between(whole.joins["pos_b"].min(), whole.joins["pos_a"].max(), closed="none")
    pos = whole.sites.filter(pl.col("sent") & pl.col("phased").is_null() & inside)["pos"][0]
    at = pl.col("pos") == pos

    def returned(starts: bool) -> Phased:
        change = [pl.when(at).then(0).otherwise("hap2").cast(pl.UInt8).alias("hap2"), (at & starts).alias("starts_set")]
        return run(person, source, Rewritten(sites, pair, change=lambda rows: rows.with_columns(change)), repeats=0)

    linked, broken = returned(False), returned(True)
    assert linked.record.markers["genotype_disagrees"] == broken.record.markers["genotype_disagrees"] == 1
    assert linked.joins.equals(whole.joins)
    over = (pl.col("pos_a") < pos) & (pl.col("pos_b") > pos)
    assert whole.joins.filter(over).height == 1 and broken.joins.filter(over).is_empty() and broken.joins.height == whole.joins.height - 1


def test_two_alternates_at_one_base_are_two_alternates_however_they_are_written(panel: tuple, tmp_path: Path) -> None:
    """P1, TP4: rows that say one copy cannot hold both are never sent, whatever slot each writes its alternate in."""
    source, _ = panel
    sites = sites_of(source)
    pairs = [part for _, part in sites.group_by("pos", maintain_order=True) if part.height == 2]
    single = [row for row in sites.filter(pl.col("pos").is_unique() & (pl.col("kind") == "snv")).iter_rows(named=True)]
    x, y, z = single[3], single[4], single[5]
    longer = {**x, "alt": x["ref"] + "T", "kind": "indel"}, {**x, "ref": x["ref"] + "GG", "alt": x["ref"], "kind": "indel"}
    spanning = {**y, "pos": y["pos"] - 2, "ref": "AC" + y["ref"], "alt": "A", "kind": "indel"}
    both = pl.concat([sites, pl.DataFrame([*longer, spanning], schema=sites.schema)]).sort("chrom", "pos", maintain_order=True)
    held = source.model_copy(update={"sites": tmp_path / "sites.parquet", "digest": "a" * 64})
    both.write_parquet(held.sites)

    def reasons(*rows: tuple[dict, list[int]]) -> dict[str, str | None]:
        listed = [call(s["chrom"], s["pos"], s["ref"], s["alt"], gt) for s, gt in [*rows, (z, [0, 1])]]
        phased = run(facet_of(listed), held, StubEngine(both), repeats=0)
        assert phased.sites.filter(pl.col("phased").is_not_null() & (pl.col("phased") == pl.col("reason").is_not_null())).is_empty()
        return {(row["pos"], row["alt"]): None if row["phased"] else row["reason"] or "not sent" for row in phased.sites.iter_rows(named=True) if not (row["pos"] == z["pos"])}

    one, other = pairs[0].rows(named=True)
    for gts in (([0, 1], [0, 1]), ([0, 1], [1, 0]), ([1, 0], [0, 1])):
        assert set(reasons((one, gts[0]), (other, gts[1])).values()) == {"two_alternates"}
    # Three copies of an alternate at one base cannot be: neither row is believed, and the homozygote has no reason to give.
    assert reasons((one, [1, 1]), (other, [0, 1])) == {(one["pos"], one["alt"]): "not sent", (one["pos"], other["alt"]): "two_alternates"}
    assert reasons((one, [0, 0]), (other, [0, 1])) == {(one["pos"], one["alt"]): "not sent", (one["pos"], other["alt"]): None}
    # An insertion and a deletion after one base are two alternates of it; a base change beside either is not, nor a deletion over a changed base.
    assert set(reasons((longer[0], [0, 1]), (longer[1], [0, 1])).values()) == {"two_alternates"}
    assert set(reasons((x, [0, 1]), (longer[0], [0, 1])).values()) == {None}
    assert set(reasons((x, [0, 1]), (longer[1], [1, 0])).values()) == {None}
    assert set(reasons((spanning, [0, 1]), (y, [0, 1])).values()) == {None}


def test_a_repeat_that_breaks_at_a_join_says_nothing_of_it(panel: tuple) -> None:
    """P3: a repeat counts for or against a join only where it joined the two places itself."""
    source, haplotypes = panel
    sites, pair = sites_of(source), haplotypes[PERSON]
    person = facet_of(person_rows(sites, pair))
    whole = run(person, source, StubEngine(sites, pair), repeats=4)
    places = whole.sites.filter(pl.col("phased") & pl.col("pos").is_unique()).sort("row")
    pos = places["pos"][places.height // 2]
    broken = run(person, source, Broken(sites, pair, at=[pos], seeds=frozenset({12})), repeats=4)
    before, after = whole.joins.filter(pl.col("pos_b") == pos), broken.joins.filter(pl.col("pos_b") == pos)
    lost = before["repeats"].item() - after["repeats"].item()
    assert lost == before["agree"].item() - after["agree"].item() and lost in (0, 1)
    assert broken.joins["agree"].equals(broken.joins["repeats"]), "no repeat is counted against a join it did not make"
    assert broken.joins.height == whole.joins.height


def test_a_scrambled_engine_brings_joins_to_half_right(tmp_path: Path) -> None:
    """TP2: the control must fail, and does so beside the same person phased by their own haplotypes."""
    source, haplotypes = make_panel(tmp_path / "large", seed=3, places=1500, founders=12)
    sites, pair = sites_of(source), haplotypes[PERSON]
    person = facet_of(person_rows(sites, pair))
    first = truth_first(sites, pair)

    def wrong_share(phased: Phased) -> tuple[float, int]:
        rows = phased.sites.filter(pl.col("phased"))
        known = {r["row"]: first[(r["chrom"], r["pos"], r["ref"], r["alt"])] for r in rows.iter_rows(named=True)}
        wrong = [(known[a] == known[b]) != cis for a, b, cis in phased.joins.select("row_a", "row_b", "in_cis").iter_rows()]
        return sum(wrong) / len(wrong), len(wrong)

    share, joins = wrong_share(run(person, source, Scrambled(sites), repeats=6))
    assert joins > 200
    assert abs(share - 0.5) < 4 * math.sqrt(0.25 / joins)
    assert wrong_share(run(person, source, StubEngine(sites, pair), repeats=0))[0] == 0
    # The rank sees it too: random repeats keep a join half the time.
    votes = run(person, source, Scrambled(sites), repeats=6).joins.select(pl.col("agree").sum(), pl.col("repeats").sum()).row(0)
    assert abs(votes[0] / votes[1] - 0.5) < 4 * math.sqrt(0.25 / votes[1])


def test_a_join_is_counted_over_the_repeats_that_phased_both_places(panel: tuple) -> None:
    """P3: a repeat without one of the places counts neither way; one that turns every place agrees."""
    source, haplotypes = panel
    sites, pair = sites_of(source), haplotypes[PERSON]
    person = facet_of(person_rows(sites, pair))
    whole = run(person, source, StubEngine(sites, pair))
    held = whole.joins
    assert held.filter(pl.col("agree") != pl.col("repeats")).is_empty() and held["repeats"].max() == 4
    pos = held["pos_b"][held.height // 2]
    around = (pl.col("pos_a") == pos) | (pl.col("pos_b") == pos)

    lacking = run(person, source, Changed(sites, pair, main_seed=11, change=lambda rows: rows.filter(pl.col("pos") != pos))).joins
    assert set(lacking.filter(around)["repeats"]) == {0} and set(lacking.filter(around)["agree"]) == {0}
    assert lacking.filter(~around).equals(held.filter(~around))

    swap = [pl.col("hap2").alias("hap1"), pl.col("hap1").alias("hap2")]
    turned = run(person, source, Changed(sites, pair, main_seed=11, change=lambda rows: rows.with_columns(swap))).joins
    assert turned.equals(held)

    one = pl.col("pos") == pos
    flipped = [pl.when(one).then("hap2").otherwise("hap1").alias("hap1"), pl.when(one).then("hap1").otherwise("hap2").alias("hap2")]
    disputed = run(person, source, Changed(sites, pair, main_seed=11, change=lambda rows: rows.with_columns(flipped))).joins
    assert set(disputed.filter(around)["agree"]) == {0} and disputed["repeats"].equals(held["repeats"])
    assert disputed.filter(~around).equals(held.filter(~around))


def two_contigs(panel: Panel, folder: Path) -> Panel:
    """The panel with its one contig again as chr21."""
    contig = panel.contigs[CONTIG]
    folder.mkdir()
    raw = folder / "chr21.vcf"
    with pysam.BGZFile(str(contig.path)) as handle:
        raw.write_text(handle.read().decode().replace(f"chr{CONTIG}", "chr21").replace("length=50818468", "length=46709983"))
    path = Path(pysam.tabix_index(str(raw), preset="vcf", force=True))
    again = PanelContig(**{**contig.model_dump(), "chrom": "21", "path": path, "index": Path(f"{path}.tbi"), "sha256": digest(path), "contig_name": "chr21"})
    sites = sites_of(panel)
    both = folder / "sites.parquet"
    pl.concat([sites.with_columns(pl.lit("21").alias("chrom")), sites]).write_parquet(both)
    return panel.model_copy(update={"contigs": {"21": again, CONTIG: contig}, "sites": both, "digest": again.sha256})


def test_a_contig_whose_run_fails_is_reported_and_the_others_stand(tmp_path: Path, panel: tuple) -> None:
    """B5; and what failed is run again, never read back as a result."""
    source, haplotypes = panel
    pair = haplotypes[PERSON]
    both = two_contigs(source, tmp_path / "two")
    sites = sites_of(both)
    rows = person_rows(sites_of(source), pair)
    person = facet_of([*rows, *({**row, "chrom": "21"} for row in rows)])
    double = [one + one for one in pair]
    failing, sound = Failing(sites, double, contig="21"), StubEngine(sites, double)
    failing.sha256 = sound.sha256 = "f" * 64
    part = run(person, both, failing)
    # The same program, working this time: the partial result is not read back as the whole one, nor has its id.
    whole = run(person, both, sound)
    assert sound.jobs

    states = {contig.chrom: (contig.state, contig.reason) for contig in part.record.contigs}
    assert states == {"21": (ContigState.FAILED, FailureReason.OUT_OF_MEMORY), CONTIG: (ContigState.DONE, None)}
    assert part.joins.equals(whole.joins.filter(pl.col("chrom") == CONTIG)) and part.joins.height > 0
    lost = part.sites.filter((pl.col("chrom") == "21") & pl.col("sent") & pl.col("phased").is_not_null())
    assert set(lost["reason"].cast(pl.String)) == {"contig_not_phased"}
    assert genotypes(part.loaded) == genotypes(person)
    ids = {phased.loaded.facets.collect()["facet_id"][0] for phased in (whole, part)}
    assert len(ids) == 2

    jobs = len(failing.jobs)
    failing.sha256 = "e" * 64
    assert run(person, both, failing).joins.equals(part.joins)
    assert run(person, both, failing).joins.equals(part.joins)
    assert len(failing.jobs) == 3 * jobs
    only = run(person, both, StubEngine(sites, double), contigs=["chr21"])
    assert set(only.joins["chrom"]) == {"21"}
    assert set(only.sites.filter((pl.col("chrom") == CONTIG) & pl.col("phased").is_not_null())["reason"].cast(pl.String)) == {"contig_not_phased"}


def test_a_failed_repeat_keeps_the_phase_and_withholds_its_quality(panel: tuple) -> None:
    source, haplotypes = panel
    sites, pair = sites_of(source), haplotypes[PERSON]
    person = facet_of(person_rows(sites, pair))
    table = calibration(4, quality=20)
    whole = run(person, source, StubEngine(sites, pair), calibration=table)
    part = run(person, source, Failing(sites, pair, seeds=frozenset({12})), calibration=table)

    assert whole.joins["quality"].null_count() == 0
    assert part.joins["quality"].null_count() == part.joins.height
    assert part.joins.select("row_b", "in_cis").equals(whole.joins.select("row_b", "in_cis"))
    assert set(part.joins["repeats"]) <= {0, 1, 2, 3}
    assert part.record.contigs[0].state is ContigState.DONE and any("1 of 4 repeat(s) failed" in warning for warning in part.record.warnings)


def test_a_half_without_variation_does_not_lose_the_main_result(tmp_path: Path) -> None:
    """P3: two people who differ make a panel, and either alone makes none. The phase stands, unranked."""
    full, haplotypes = make_panel(tmp_path / "full", people=40)
    everyone = pl.read_parquet(full.people)
    # The people whose copies are equal at every place: a half of such people alone varies nowhere.
    raw = tmp_path / "two" / "chr22.vcf"
    raw.parent.mkdir()
    sites = sites_of(full).filter(pl.col("pos").is_unique()).head(30)
    names = ["P002", "P003"]
    header = ["##fileformat=VCFv4.2", f"##contig=<ID=chr{CONTIG},length=50818468>", '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
              "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *names])]
    raw.write_text("\n".join(header + [f"chr{CONTIG}\t{s['pos']}\t.\t{s['ref']}\t{s['alt']}\t.\tPASS\t.\tGT\t0|0\t1|1" for s in sites.iter_rows(named=True)]) + "\n")
    path = Path(pysam.tabix_index(str(raw), preset="vcf", force=True))
    contig = full.contigs[CONTIG].model_copy(update={"path": path, "index": Path(f"{path}.tbi"), "sha256": digest(path), "records": 30})
    counts = sites.with_columns(pl.lit(2, dtype=pl.UInt32).alias("ac"), pl.lit(4, dtype=pl.UInt32).alias("an"))
    counts.write_parquet(tmp_path / "two" / "sites.parquet")
    everyone.filter(pl.col("sample").is_in(names)).write_parquet(tmp_path / "two" / "people.parquet")
    small = Panel(name="two", release="1", assembly_label="GRCh38", folder=raw.parent, sites=raw.parent / "sites.parquet", people=raw.parent / "people.parquet", contigs={CONTIG: contig}, digest="b" * 64)
    person = facet_of([call(s["chrom"], s["pos"], s["ref"], s["alt"], [0, 1]) for s in sites.iter_rows(named=True)])
    phased = run(person, small, StubEngine(counts), calibration=calibration(4, quality=25))

    assert phased.sites["phased"].all() and phased.joins.height == 29
    assert phased.joins["quality"].null_count() == 29 and phased.joins["repeats"].max() == 0
    assert phased.record.contigs[0].state is ContigState.DONE
    assert any("4 of 4 repeat(s) failed (no_panel_half)" in warning for warning in phased.record.warnings)


def _phase_in_a_process(folder: Path, number: int, start: object, made: object) -> None:
    source, haplotypes = make_panel(folder / f"panel-{number}")
    real = phase_module.subset_panel

    def counted(*args: object, **kwargs: object) -> Panel:
        with made.get_lock():
            made.value += 1
        return real(*args, **kwargs)

    phase_module.subset_panel = counted
    start.wait()
    sites = sites_of(source)
    # A person each: one result would be waited for in the cache, and the halves never raced for.
    person = facet_of([{**row, "facet_id": f"person-{number}"} for row in person_rows(sites, haplotypes[PERSON])], facet_id=f"person-{number}")
    run(person, source, StubEngine(sites, haplotypes[PERSON]), folder=folder / "shared")


def test_processes_that_share_a_folder_make_each_half_once(tmp_path: Path) -> None:
    context = multiprocessing.get_context("spawn")
    start, made = context.Barrier(3), context.Value("i", 0)
    workers = [context.Process(target=_phase_in_a_process, args=(tmp_path, number, start, made)) for number in range(3)]
    for worker in workers:
        worker.start()
    for worker in workers:
        worker.join(110)
    assert [worker.exitcode for worker in workers] == [0, 0, 0]
    assert made.value == 2


def test_only_the_contigs_asked_for_are_halved_and_a_damaged_half_is_made_again(tmp_path: Path, panel: tuple) -> None:
    source, haplotypes = panel
    both = two_contigs(source, tmp_path / "two")
    sites, double = sites_of(both), [one + one for one in haplotypes[PERSON]]
    rows = person_rows(sites_of(source), haplotypes[PERSON])
    person = facet_of([*rows, *({**row, "chrom": "21"} for row in rows)])
    folder = tmp_path / "work"
    whole = run(person, both, StubEngine(sites, double), contigs=["21"], folder=folder)
    halves = [path.parent for path in (folder / "panel-halves").rglob("panel.json")]
    assert len(halves) == 2 and all((half / "chr21.vcf.gz").is_file() and not (half / "chr22.vcf.gz").exists() for half in halves)
    (halves[0] / "sites.parquet").write_bytes(b"cut short")
    assert run(person, both, StubEngine(sites, double), contigs=["21"], folder=folder).joins.equals(whole.joins)
    assert all(open_panel(half).contigs.keys() == {"21"} for half in halves)


def test_records_a_half_lacks_over_somebody_else_are_counted_in_the_record(tmp_path: Path, panel: tuple) -> None:
    """R2, C8: the panel left two records out over one person; the half without that person would hold them."""
    source, haplotypes = panel
    places = sites_of(source).filter((pl.col("ac") > 10) & (pl.col("ac") < 70) & pl.col("pos").is_unique())["pos"].to_list()[:2]
    with pysam.BGZFile(str(source.contigs[CONTIG].path)) as handle:
        lines = handle.read().decode().splitlines()
    column = next(line for line in lines if line.startswith("#CHROM")).split("\t").index("P009")
    for i, line in enumerate(lines):
        fields = line.split("\t")
        if len(fields) > column and fields[1] in map(str, places):
            fields[column] = "0/1"
            lines[i] = "\t".join(fields)
    raw = tmp_path / "chr22.vcf"
    raw.write_text("\n".join(lines) + "\n")
    built = build_panel({CONTIG: raw}, pl.read_parquet(source.people), tmp_path / "built", name="built", release="1")
    sites = sites_of(source)
    person = facet_of(person_rows(sites, haplotypes[PERSON]))
    counted = run(person, built, StubEngine(sites, haplotypes[PERSON]))
    assert set(places).isdisjoint(sites_of(built)["pos"]) and counted.record.settings["panel_half_records_lost"] == str(len(places))
    assert counted.joins["repeats"].max() == 4
    # This one keeps no account of what it left out: that is said, not taken for none.
    assert run(person, source, StubEngine(sites, haplotypes[PERSON])).record.settings["panel_half_records_lost"] == "unknown"


def test_a_contig_with_no_heterozygote_is_not_run_and_says_nothing_was_sent(panel: tuple) -> None:
    """P1: that a row could have gone in is not that it did."""
    source, haplotypes = panel
    sites, pair = sites_of(source), haplotypes[PERSON]
    person = facet_of([row for row in person_rows(sites, pair) if row["gt"] == [1, 1]])
    engine = StubEngine(sites, pair)
    for silence in (False, True):
        phased = run(person, source, engine, silence_as_reference=silence)
        assert engine.jobs == [] and phased.sites.height > 0 and not phased.sites["sent"].any()
        assert phased.record.markers["sent"] == phased.record.markers["sent_from_silence"] == phased.record.contigs[0].sent == 0


def test_an_alternate_returned_where_silence_was_sent_is_counted_apart(panel: tuple) -> None:
    """P2: such a place is no row of the person's, so it is missed among the rows."""
    source, haplotypes = panel
    sites, pair = sites_of(source), haplotypes[PERSON]
    rows = person_rows(sites, pair)
    free = [s["pos"] for s in sites.filter(pl.col("pos").is_unique() & (pl.col("kind") == "snv")).iter_rows(named=True) if s["pos"] not in {row["pos"] for row in rows}][:3]
    change = pl.when(pl.col("pos").is_in(free)).then(1).otherwise("hap1").cast(pl.UInt8).alias("hap1")
    phased = run(facet_of(rows), source, Rewritten(sites, pair, change=lambda out: out.with_columns(change)), silence_as_reference=True, repeats=0)
    assert phased.record.markers["genotype_disagrees"] == 0 and phased.record.markers["genotype_disagrees_from_silence"] == 3
    assert any(warning.startswith("3 place(s) sent as reference") for warning in phased.loaded.warnings)


def test_a_program_that_cannot_run_at_all_is_raised(panel: tuple) -> None:
    source, haplotypes = panel
    sites = sites_of(source)
    person = facet_of(person_rows(sites, haplotypes[PERSON]))
    with pytest.raises(EngineError) as caught:
        run(person, source, Failing(sites, reason=FailureReason.NO_ISOLATION))
    assert caught.value.reason is FailureReason.NO_ISOLATION


def test_the_same_call_gives_the_same_bytes(panel: tuple, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Charter 12: over a cache of its own the engine runs again; over the same cache it does not."""
    source, haplotypes = panel
    sites, pair = sites_of(source), haplotypes[PERSON]
    rows = person_rows(sites, pair)
    engine = Scrambled(sites)
    results, bytes_of = [], []
    for name, given in (("one", rows), ("two", list(reversed(rows)))):
        monkeypatch.setenv("JUST_VCF_CACHE_DIR", str(tmp_path / name))
        results.append(run(facet_of(given), source, engine))
        bytes_of.append({path.name: digest(path) for path in (tmp_path / name).rglob("*.parquet")})
    jobs = len(engine.jobs)

    assert jobs == 2 * 5
    assert bytes_of[0] == bytes_of[1] and {"calls-00000.parquet", "sites.parquet", "joins.parquet"} <= set(bytes_of[0])
    again = run(facet_of(rows), source, engine)
    assert len(engine.jobs) == jobs
    assert again.joins.equals(results[1].joins) and again.record == results[1].record
    # Another seed is another result under another id.
    other = run(facet_of(rows), source, engine, seed=12)
    assert not other.joins.equals(again.joins)
    assert other.loaded.facets.collect()["facet_id"][0] != again.loaded.facets.collect()["facet_id"][0]


def test_nothing_of_the_person_is_left_beside_the_panel_halves(panel: tuple, tmp_path: Path) -> None:
    """The halves are kept for the next person; every job's folder is gone."""
    source, haplotypes = panel
    sites = sites_of(source)
    folder = tmp_path / "work"
    engine = StubEngine(sites, haplotypes[PERSON])
    run(facet_of(person_rows(sites, haplotypes[PERSON])), source, engine, folder=folder)
    kept = {path for path in folder.rglob("*") if path.is_file()}
    assert {path.name for path in folder.iterdir()} == {"panel-halves"} and not any(job.folder.exists() for job in engine.jobs)
    run(facet_of(person_rows(sites, haplotypes["P006"])), source, StubEngine(sites, haplotypes["P006"]), folder=folder)
    assert {path for path in folder.rglob("*") if path.is_file()} == kept


def test_repeats_alternate_over_two_halves_that_keep_families_whole(panel: tuple) -> None:
    source, haplotypes = panel
    people = pl.read_parquet(source.people)
    everybody = people["sample"].to_list()
    halves = panel_halves(people, everybody, seed=11)
    trio = {"P000", "P001", people["sample"][-1]}

    assert halves[0].isdisjoint(halves[1]) and halves[0] | halves[1] == set(people["sample"])
    assert sorted(map(len, halves)) == [20, 20]
    for seed in range(20):
        assert any(trio <= half for half in panel_halves(people, everybody, seed=seed))
    assert panel_halves(people.reverse(), everybody[::-1], seed=11) == halves and panel_halves(people, everybody, seed=12) != halves

    # Brothers whose parents are not in the panel, and an uncle joined through a grandparent nobody listed, are one family too.
    apart = people.with_columns(
        pl.when(pl.col("sample").is_in(["P010", "P011"])).then(pl.lit("absent father")).when(pl.col("sample") == "P012").then(pl.lit("absent grandfather")).otherwise("father").alias("father"),
        pl.when(pl.col("sample") == "P011").then(pl.lit("P013")).when(pl.col("sample") == "P013").then(pl.lit("absent grandmother")).when(pl.col("sample") == "P012").then(pl.lit("absent grandmother")).otherwise("mother").alias("mother"),
    )
    assert all(any({"P010", "P011", "P012", "P013"} <= half for half in panel_halves(apart, everybody, seed=seed)) for seed in range(20))
    # P013, who joins the brothers to their uncle, is in the pedigree but not in the panel.
    held = [name for name in everybody if name != "P013"]
    for seed in range(20):
        halves_without = panel_halves(apart, held, seed=seed)
        assert halves_without[0] | halves_without[1] == set(held) and any({"P010", "P011", "P012"} <= half for half in halves_without)
    assert not all(any({"P010", "P011", "P012", "P013"} <= half for half in panel_halves(people, everybody, seed=seed)) for seed in range(20))

    sites = sites_of(source)
    engine = StubEngine(sites, haplotypes[PERSON])
    run(facet_of(person_rows(sites, haplotypes[PERSON])), source, engine)
    digests = [job.panel.sha256 for job in engine.jobs]
    assert digests[0] == source.contigs[CONTIG].sha256
    assert digests[1::2] == [digests[1]] * 2 and digests[2::2] == [digests[2]] * 2 and len(set(digests)) == 3
    assert len({job.seed for job in engine.jobs}) == 5 and not any(job.impute for job in engine.jobs)


# --- what is sent -------------------------------------------------------------------------------------


def test_silence_is_sent_only_where_it_reads_as_reference_and_was_asked_for(panel: tuple) -> None:
    source, haplotypes = panel
    sites, pair = sites_of(source), haplotypes[PERSON]
    rows = person_rows(sites, pair)
    panel_order = {key: i for i, key in enumerate(sites.select("pos", "ref", "alt").iter_rows())}

    def sent(person: Loaded, **options: object) -> dict[tuple, int]:
        engine = StubEngine(sites, pair)
        phased = run(person, source, engine, repeats=0, **options)
        target = engine.jobs[0].target
        keys = list(target.select("pos", "ref", "alt").iter_rows())
        assert [panel_order[key] for key in keys] == sorted(panel_order[key] for key in keys)
        assert phased.record.markers["sent"] == target["source_row"].count()
        assert phased.record.markers["sent_from_silence"] == target["source_row"].null_count()
        return dict(zip(keys, target["copies"], strict=True))

    stated = {(r["pos"], r["ref"], r["alts"][0]): sum(r["gt"]) for r in rows if None not in r["gt"]}
    assert sent(facet_of(rows)) == stated and 2 in stated.values()

    said = [(r["pos"], r["end_pos"]) for r in rows]
    silent = {key: 0 for key in panel_order if not any(a <= key[0] + len(key[1]) - 1 and b >= key[0] for a, b in said)}
    assert silent and sent(facet_of(rows), silence_as_reference=True) == stated | silent
    snvs = {key: 0 for key in silent if len(key[1]) == len(key[2]) == 1}
    assert len(snvs) < len(silent)
    assert sent(facet_of(rows, variant_classes=[{"variant_class": "snv", "alleles": 9}]), silence_as_reference=True) == stated | snvs

    # In a facet with blocks only what a reference block covers whole, and never by default.
    middle = FIRST_POS + 100 * STEP
    block = {"facet_id": "input", "chrom": CONTIG, "gq": 30, "dp_min": None, "gl": None}
    blocks = [{**block, "pos": FIRST_POS, "end_pos": middle, "kind": "ref"}, {**block, "pos": middle + 1, "end_pos": middle + 50 * STEP, "kind": "no_call"}]
    gvcf = facet_of(rows, blocks, absence_means="blocks")
    assert sent(gvcf) == stated
    covered = {key: 0 for key in silent if key[0] + len(key[1]) - 1 <= middle}
    assert covered and sent(gvcf, silence_as_reference=True) == stated | covered


def test_a_facet_whose_silence_says_nothing_is_refused_as_reference(panel: tuple) -> None:
    source, haplotypes = panel
    sites = sites_of(source)
    person = facet_of(person_rows(sites, haplotypes[PERSON]), callset_type="wes", absence_means="unknown")
    with pytest.raises(ValueError, match="does not read as reference"):
        run(person, source, StubEngine(sites), silence_as_reference=True)


@pytest.mark.parametrize(
    ("stated", "message"),
    [
        ({"assembly_label": "GRCh37"}, "GRCh37"),
        ({"assembly_label": None}, "unknown assembly"),
        ({"ref_seqcol_digest": None}, "resolve_ref"),
        ({"relation": None}, "normalize first"),
        ({"relation": PHASED_FROM, "derived_from": "x"}, "already"),
        ({"callset_type": "array", "absence_means": "unknown"}, "sequenced"),
    ],
)
def test_a_facet_that_is_not_ready_is_refused(panel: tuple, stated: dict, message: str) -> None:
    source, haplotypes = panel
    sites = sites_of(source)
    engine = StubEngine(sites)
    with pytest.raises(ValueError, match=message):
        run(facet_of(person_rows(sites, haplotypes[PERSON]), **stated), source, engine)
    assert engine.jobs == []


# --- the reads' own phase ------------------------------------------------------------------------------


BY_READS = "WhatsHap 1.7"
"""A `phasing_method` as `load` writes one for a file phased from reads."""


def with_read_phase(rows: list[dict], first: dict[tuple, int], names: list[str | None]) -> list[dict]:
    """The single-alternate heterozygotes phased as `first` says, in sets of `names`, a run of rows each."""
    hets = [i for i, row in enumerate(rows) if row["gt"] == [0, 1]]
    out = list(rows)
    for n, i in enumerate(hets):
        row, name = rows[i], names[n * len(names) // len(hets)]
        a = first[(row["chrom"], row["pos"], row["ref"], row["alts"][0])]
        out[i] = call(row["chrom"], row["pos"], row["ref"], row["alts"][0], [a, 1 - a], hq=row["hq"], phased=[True, True], phase_sets=[name, name], phase_set_kinds=["ps", "ps"])
    return out


def test_phase_from_reads_is_kept_apart_and_never_joined_with_the_panels(panel: tuple) -> None:
    """P7: a second witness in `sites` and `joins`; none of its sets is left in the derived facet."""
    source, haplotypes = panel
    sites, pair = sites_of(source), haplotypes[PERSON]
    rows, first = person_rows(sites, pair), truth_first(sites, pair)
    # The first name is the one the panel's own set will have, the last none (the implicit set).
    start = next(row["pos"] for row in rows if row["gt"] == [0, 1])
    names = [str(start), "7", None]
    person = facet_of(with_read_phase(rows, first, names), phasing_method=BY_READS)
    before = person.calls.collect()
    phased = run(person, source, StubEngine(sites, pair))

    assert person.calls.collect().equals(before)
    assert set_sizes(phased.loaded) == {str(start): phased.sites["phased"].sum()}
    hets = phased.sites.filter(pl.col("reads_first_is_alt").is_not_null())
    assert hets["reads_first_is_alt"].to_list() == [bool(first[key]) for key in hets.select("chrom", "pos", "ref", "alt").iter_rows()]
    assert set(hets["reads_phase_set"]) == set(names)
    set_of = dict(hets.select("row", "reads_phase_set").iter_rows())
    for join in phased.joins.iter_rows(named=True):
        same = set_of[join["row_a"]] == set_of[join["row_b"]]
        assert join["reads_in_cis"] == (join["in_cis"] if same else None)
    assert phased.joins["reads_in_cis"].null_count() == len(names) - 1

    # The same phase given as another facet of the person is read the same; the input's own then is not.
    unphased = facet_of(rows)
    other = facet_of([{**row, "facet_id": "reads"} for row in with_read_phase(rows, first, names)], facet_id="reads", relation=None, phasing_method=BY_READS)
    given = run(unphased, source, StubEngine(sites, pair), reads=other)
    assert given.sites.equals(phased.sites) and given.joins.equals(phased.joins)
    assert given.record.datasets["reads_facet"] == "reads"
    # A panel's answer that differs from the reads' stands beside it, unresolved.
    random_phase = run(person, source, Scrambled(sites))
    disputed = random_phase.joins.drop_nulls("reads_in_cis").filter(pl.col("reads_in_cis") != pl.col("in_cis"))
    assert disputed.height > 0 and random_phase.sites["reads_first_is_alt"].equals(phased.sites["reads_first_is_alt"])


def test_a_named_haplotype_is_read_by_its_name_not_its_slot(panel: tuple) -> None:
    """A PSL names a molecule: two rows whose alternates carry one name are in cis whichever slot holds them."""
    source, haplotypes = panel
    sites, pair = sites_of(source), haplotypes[PERSON]
    rows = [row for row in person_rows(sites, pair) if row["gt"] == [0, 1]][:3]
    kinds = {"phased": [True, True], "phase_set_kinds": ["psl", "psl"]}
    turned = {"gt": [1, 0], "gt_alleles": [rows[1]["alts"][0], rows[1]["ref"]]}
    person = facet_of([{**rows[0], **kinds, "phase_sets": ["a", "b"]}, {**rows[1], **turned, **kinds, "phase_sets": ["b", "a"]}, {**rows[2], **kinds, "phase_sets": ["b", "a"]}], phasing_method=BY_READS)
    phased = run(person, source, StubEngine(sites, pair))
    assert phased.joins["reads_in_cis"].to_list() == [True, False]
    assert set(phased.sites["reads_phase_set"]) == {"psl:a"}


@pytest.mark.parametrize(
    ("before", "after", "cis"),
    [
        (["a", "b"], ["c", "b"], True), (["a", "b"], ["b", "c"], False), (["a", "b"], ["a", None], True), (["a", None], [None, "a"], False),
        (["a", "b"], ["c", "d"], None), (["b", "z"], ["a", "b"], False), (["a", None], [None, "b"], None),
    ],
)
def test_two_places_are_compared_by_any_copy_they_share(panel: tuple, before: list, after: list, cis: bool | None) -> None:
    """P7: both rows write `0|1`; one shared name is enough, whichever of a row's two names it is."""
    source, haplotypes = panel
    sites, pair = sites_of(source), haplotypes[PERSON]
    rows = [row for row in person_rows(sites, pair) if row["gt"] == [0, 1]][:2]
    for kind, method in (("psl", BY_READS), ("cgi_haplink", None)):
        named = [{**row, "phased": [n is not None for n in names], "phase_sets": names, "phase_set_kinds": [None if n is None else kind for n in names]} for row, names in zip(rows, (before, after), strict=True)]
        assert run(facet_of(named, phasing_method=method), source, StubEngine(sites, pair), repeats=0).joins["reads_in_cis"].to_list() == [cis]
        other = facet_of([{**row, "facet_id": "reads"} for row in named], facet_id="reads", relation=None, phasing_method=method)
        assert run(facet_of(rows), source, StubEngine(sites, pair), repeats=0, reads=other).joins["reads_in_cis"].to_list() == [cis]


@pytest.mark.parametrize("method", ["Eagle 2.4", "SHAPEIT4 4.1.3", "stub 1", "WhatsHapper 1", None])
def test_phase_not_known_to_be_from_reads_is_no_witness(panel: tuple, method: str | None) -> None:
    """P7, charter 9: the origin has to be known. What is withheld is counted, and a second facet of it is refused."""
    source, haplotypes = panel
    sites, pair = sites_of(source), haplotypes[PERSON]
    rows = with_read_phase(person_rows(sites, pair), truth_first(sites, pair), ["7"])
    stated = sum(row["phased"] == [True, True] for row in rows)
    phased = run(facet_of(rows, phasing_method=method), source, StubEngine(sites, pair), repeats=0)
    for column in (phased.sites["reads_phase_set"], phased.sites["reads_first_is_alt"], phased.joins["reads_in_cis"]):
        assert column.null_count() == column.len()
    assert any(warning.startswith(f"{stated} heterozygous row(s) state a phase not known to be from reads") for warning in phased.loaded.warnings)
    other = facet_of([{**row, "facet_id": "reads"} for row in rows], facet_id="reads", relation=None, phasing_method=method)
    with pytest.raises(ValueError, match="no second witness"):
        run(facet_of(person_rows(sites, pair)), source, StubEngine(sites, pair), repeats=0, reads=other)
    for known in READ_PHASERS:
        seen = run(facet_of(rows, phasing_method=f"{known} 1.0"), source, StubEngine(sites, pair), repeats=0)
        assert seen.sites["reads_first_is_alt"].count() == stated


def test_clearing_either_source_removes_what_was_read_from_both(panel: tuple, tmp_path: Path) -> None:
    """P7: the second facet's phase is in the spill, in what is cut from it and in what later steps make of it."""
    source, haplotypes = panel
    sites, pair = sites_of(source), haplotypes[PERSON]
    rows = person_rows(sites, pair)
    digests = {"input": "1" * 64, "reads": "2" * 64}
    for wanted in digests:
        person = facet_of(rows, source_sha256=digests["input"], source_path=str(tmp_path / "input.vcf"))
        phase = [{**row, "facet_id": "reads"} for row in with_read_phase(rows, truth_first(sites, pair), ["7"])]
        reads = facet_of(phase, facet_id="reads", relation=None, phasing_method=BY_READS, source_sha256=digests["reads"], source_path=str(tmp_path / "reads.vcf"))
        phased = run(person, source, StubEngine(sites, pair), repeats=0, reads=reads)
        cut = cut_weak_joins(phased, 1)
        later = cache_module.derived_origin(cut.loaded.facets.collect().row(0, named=True), "later")
        assert later.source_sha256s == tuple(sorted(digests.values())) and len(later.source_paths) == 2
        # A facet that left the cache still names the file by digest.
        for by in (digests[wanted], tmp_path / f"{wanted}.vcf"):
            assert {entry.facet_id for entry in clear_cache(by, dry_run=True).removed} >= {one.loaded.facets.collect()["facet_id"][0] for one in (phased, cut)}
        assert clear_cache(digests[wanted]).removed
        alone = cache_module.root_sources(phased.loaded.facets.collect().row(0, named=True))[0]
        assert alone == set(digests.values())
        clear_cache()


# --- quality, and cutting by it --------------------------------------------------------------------------


def calibration(repeats: int, *, quality: int | None, silence: bool = False, **other: object) -> object:
    """A table that gives joins every repeat kept `quality`, and every other 3, measured under the protocol of the engine and panel it
    is called with; `other` states one part of the protocol otherwise."""

    def table(engine: StubEngine, panel: Panel) -> pl.DataFrame:
        protocol = {"engine": engine.name, "engine_version": engine.version, "engine_sha256": engine.sha256, "panel": panel_label(panel), "silence_as_reference": silence, "repeats": repeats, **other}
        cell = {**protocol, "max_distance": DISTANCE_BANDS[-1], "min_maf": 0.0, "joins": 900}
        return pl.DataFrame([{**cell, "min_agree_share": 1.0, "wrong": 0, "quality": quality}, {**cell, "min_agree_share": 0.0, "wrong": 400, "quality": 3}], schema=JOIN_CALIBRATION)

    return table


@pytest.fixture
def ranked(panel: tuple) -> tuple[Phased, Loaded]:
    """A person some of whose joins the repeats dispute, quality 25 on the others."""
    source, haplotypes = panel
    sites, pair = sites_of(source), haplotypes[PERSON]
    person = facet_of(person_rows(sites, pair))
    third = pl.col("pos") % (3 * STEP) == FIRST_POS % (3 * STEP)
    flipped = [pl.when(third).then("hap2").otherwise("hap1").alias("hap1"), pl.when(third).then("hap1").otherwise("hap2").alias("hap2")]
    engine = Changed(sites, pair, main_seed=11, change=lambda rows: rows.with_columns(flipped))
    return run(person, source, engine, calibration=calibration(4, quality=25)), person


def test_quality_comes_from_the_table_of_this_protocol_alone(panel: tuple, ranked: tuple) -> None:
    """P3: never the count's own formula; null without a table that was measured on such runs."""
    phased, person = ranked
    joins = phased.joins
    counted = joins.filter(pl.col("repeats") > 0)
    assert counted["quality"].to_list() == [25 if agree == repeats else 3 for agree, repeats in counted.select("agree", "repeats").iter_rows()]
    assert set(counted["quality"]) == {25, 3}
    assert joins.filter(pl.col("repeats") == 0)["quality"].null_count() == joins.height - counted.height
    written = phased.loaded.calls.with_row_index("row").collect()
    assert dict(joins.select("row_b", "quality").iter_rows()) == {row: written["phase_quality"][row] for row in joins["row_b"]}
    assert written["phase_quality"][joins["row_a"][0]] is None
    assert phased.record.calibration is not None

    source, haplotypes = panel
    engine = StubEngine(sites_of(source), haplotypes[PERSON])
    others = [
        calibration(5, quality=25), calibration(4, quality=25, silence=True), calibration(4, quality=25, engine="another"), calibration(4, quality=25, engine_version="2"),
        calibration(4, quality=25, engine_sha256="c" * 64), calibration(4, quality=25, panel="synthetic 2"), calibration(4, quality=25, engine_sha256=None),
    ]
    for other in others:
        unranked = run(person, source, engine, calibration=other)
        assert unranked.joins["quality"].null_count() == unranked.joins.height and unranked.record.calibration is None
        assert any("no row for this engine" in warning for warning in unranked.loaded.warnings)
    # The two uses of silence in one table: each run reads its own.
    for silence, best in ((False, 25), (True, 9)):
        joined = pl.concat([calibration(4, quality=25)(engine, source), calibration(4, quality=9, silence=True)(engine, source)])
        assert set(run(person, source, engine, calibration=joined, silence_as_reference=silence).joins["quality"].drop_nulls()) == {best}
    twice = pl.concat([calibration(4, quality=25)(engine, source), calibration(4, quality=9)(engine, source)])
    with pytest.raises(ValueError, match="more than once"):
        run(person, source, engine, calibration=twice)


def test_a_join_is_given_its_cell_by_distance_then_frequency_then_agreement() -> None:
    """P3: the rule of `JOIN_CALIBRATION`, each join's cell found here by trying the rows one by one."""
    fitted = fit_join_calibration(measured([(12, 900, 0), (11, 900, 40), (3, 900, 500)]))
    # A null quality is an answer: a join of that cell never falls through to a wider one.
    table = fitted.with_columns(pl.when((pl.col("min_agree_share") == 1.0) & (pl.col("max_distance") == 1_000)).then(None).otherwise(pl.int_range(pl.len()) + 1).cast(pl.UInt16).alias("quality")).sample(fraction=1.0, shuffle=True, seed=4)
    draw = random.Random(2)
    rows = [{"distance": draw.choice([1, 1_000, 1_001, 99_999, 5_000_000]), "min_maf": draw.choice([0.001, 0.01, 0.2]), "repeats": n, "agree": draw.randint(0, n)} for n in (draw.choice([0, 1, 12]) for _ in range(300))]
    joins = pl.DataFrame(rows, schema={"distance": pl.UInt32, "min_maf": pl.Float32, "agree": pl.UInt32, "repeats": pl.UInt32})
    expected = []
    for row in joins.iter_rows(named=True):
        fits = [
            (cell["max_distance"], -cell["min_maf"], -cell["min_agree_share"], index)
            for index, cell in enumerate(table.iter_rows(named=True))
            if row["repeats"] and row["distance"] <= cell["max_distance"] and row["min_maf"] >= cell["min_maf"] and pl.Series([row["agree"] / row["repeats"]], dtype=pl.Float32)[0] >= cell["min_agree_share"]
        ]
        expected.append(min(fits)[-1] if fits else None)
    got = join_cells(joins, table)
    assert got.schema == {"cell": pl.UInt32, "quality": pl.UInt16} and got["cell"].to_list() == expected
    assert got["quality"].to_list() == [None if cell is None else table["quality"][cell] for cell in expected]
    assert got.filter(pl.col("cell").is_not_null() & pl.col("quality").is_null()).height > 0
    assert join_cells(joins, table.clear())["cell"].null_count() == joins.height and join_cells(joins.clear(), table).is_empty()
    with pytest.raises(ValueError, match="more than one protocol"):
        join_cells(joins, pl.concat([table, table.with_columns(pl.lit("another").alias("engine"))]))
    with pytest.raises(ValueError, match="more than once"):
        join_cells(joins, pl.concat([table, table]))


def test_a_cut_never_joins_and_changes_no_genotype(ranked: tuple) -> None:
    """TP3, P4."""
    phased, person = ranked

    def sets(result: Phased) -> dict[int, tuple]:
        rows = result.loaded.calls.with_row_index("row").filter(pl.col("phased").list.all()).select("row", "chrom", pl.col("phase_sets").list.first()).collect()
        return {row: (chrom, name) for row, chrom, name in rows.iter_rows()}

    whole = sets(phased)
    for level in (0, 10, 26):
        cut = cut_weak_joins(phased, level)
        pieces = sets(cut)
        assert genotypes(cut.loaded) == genotypes(person) and set(pieces) == set(whole)
        weak = phased.joins.filter(pl.col("quality").is_null() | (pl.col("quality") < level))
        # One more set per join cut, each inside one of the sets there were.
        assert len(set(pieces.values())) == len(set(whole.values())) + weak.height
        assert len({(pieces[row], whole[row]) for row in whole}) == len(set(pieces.values()))
        for a, b in phased.joins.select("row_a", "row_b").iter_rows():
            assert (pieces[a] == pieces[b]) == (b not in set(weak["row_b"]))
        assert cut.joins["row_b"].to_list() == phased.joins.filter(~pl.col("row_b").is_in(weak["row_b"].to_list()))["row_b"].to_list()
        before, after = (result.loaded.calls.drop("facet_id", "phase_sets", "phase_quality").collect() for result in (phased, cut))
        assert before.equals(after)
        assert link_disagreements(cut.loaded.facets.collect(), cut.loaded.links.collect()) == []
    middle, high = cut_weak_joins(phased, 10), cut_weak_joins(phased, 26)
    assert 0 < middle.joins.height < phased.joins.height and high.joins.is_empty()
    assert middle.loaded.calls.collect()["phase_quality"].drop_nulls().min() >= 10
    # Cutting again at the same level cuts nothing, and in two steps is cutting once.
    assert cut_weak_joins(middle, 10).joins.equals(middle.joins)
    assert sets(cut_weak_joins(middle, 26)) == sets(high)


def test_phased_blocks_follow_the_cut(ranked: tuple) -> None:
    """P4: a CisPhasedBlock never spans a cut; the uncut facet's do, which is the control."""
    phased, _ = ranked
    weak = phased.joins.filter(pl.col("quality").is_null() | (pl.col("quality") < 10))["row_b"].to_list()
    rows = phased.loaded.calls.with_row_index("row").collect()
    allele = {row["row"]: row["vrs_allele_ids"][1] for row in rows.iter_rows(named=True)}
    spans = [({allele[r] for r in phased.joins.filter(pl.col("row_b") < b)["row_a"]} | {allele[a]}, {allele[r] for r in phased.joins.filter(pl.col("row_b") >= b)["row_b"]}) for a, b in phased.joins.filter(pl.col("row_b").is_in(weak)).select("row_a", "row_b").iter_rows()]

    def spanning(result: Phased) -> int:
        blocks = cis_phased_blocks(result.loaded).collect()
        members = [set(block) for block in blocks["members"].drop_nulls()]
        assert members
        return sum(bool(block & left) and bool(block & right) for block in members for left, right in spans)

    assert spans and spanning(phased) > 0
    assert spanning(cut_weak_joins(phased, 10)) == 0


def test_two_sets_that_start_at_one_position_keep_apart(tmp_path: Path) -> None:
    """TP3: a set's name is a position, so a base change and an insertion after it, cut from each other, need two names."""
    source, _ = make_panel(tmp_path / "panel")
    single = sites_of(source).filter(pl.col("pos").is_unique() & (pl.col("kind") == "snv"))[5:8]
    inserted = single[:1].with_columns((pl.col("ref") + "T").alias("alt"), pl.lit("indel").cast(single.schema["kind"]).alias("kind"))
    sites = pl.concat([single[:1], inserted, single[1:]])
    held = source.model_copy(update={"sites": tmp_path / "sites.parquet", "digest": "a" * 64})
    sites.write_parquet(held.sites)
    pos = single["pos"][0]
    phased = run(facet_of([call(CONTIG, s["pos"], s["ref"], s["alt"], [0, 1]) for s in sites.iter_rows(named=True)]), held, StubEngine(sites), repeats=0)
    assert set_sizes(phased.loaded) == {str(pos): 4}
    names = set_sizes(cut_weak_joins(phased, 0).loaded)
    assert set(names.values()) == {1} and len(names) == 4 and str(pos) in names


def test_a_facet_that_lost_rows_is_not_cut(ranked: tuple) -> None:
    phased, _ = ranked
    fewer = phased.model_copy(update={"loaded": phased.loaded.model_copy(update={"calls": phased.loaded.calls.slice(1)})})
    with pytest.raises(ValueError, match="not the ones"):
        cut_weak_joins(fewer, 10)


# --- the calibration ----------------------------------------------------------------------------------


@pytest.mark.parametrize(("joins", "wrong"), [(300, 0), (5000, 0), (1000, 7), (80, 40), (200_000, 60_000)])
def test_the_bound_is_the_rate_that_makes_so_few_errors_unlikely(joins: int, wrong: int) -> None:
    """Clopper and Pearson's definition, the binomial summed here term by term from zero."""
    bound = error_bound(joins, wrong)

    def at_most(p: float) -> float:
        return math.fsum(
            math.exp(math.lgamma(joins + 1) - math.lgamma(i + 1) - math.lgamma(joins - i + 1) + i * math.log(p) + (joins - i) * math.log1p(-p)) for i in range(wrong + 1)
        )

    assert wrong / joins < bound < 1
    assert at_most(bound) == pytest.approx(0.05, rel=1e-6) and binomial_at_most(joins, wrong, bound) == pytest.approx(0.05, rel=1e-6)
    if wrong == 0:
        assert bound == pytest.approx(1 - 0.05 ** (1 / joins))
    assert error_bound(joins, joins) == 1.0 and error_bound(0, 0) == 1.0


def measured(cells: list[tuple[int, int, int]], *, repeats: int = 12, distance: int = 500, maf: float = 0.2) -> pl.DataFrame:
    """Joins with truth: per `(agree, joins, wrong)`, that many of them."""
    rows = [{"agree": agree, "repeats": repeats, "distance": distance, "min_maf": maf, "right": i >= wrong} for agree, joins, wrong in cells for i in range(joins)]
    return pl.DataFrame(rows, schema={"agree": pl.UInt32, "repeats": pl.UInt32, "distance": pl.UInt32, "min_maf": pl.Float32, "right": pl.Boolean})


def stratum(table: pl.DataFrame, distance: int = 1_000, maf: float = 0.05) -> list[dict]:
    return table.filter((pl.col("max_distance") == distance) & (pl.col("min_maf") == pl.lit(maf, dtype=pl.Float32))).sort("min_agree_share").rows(named=True)


def test_a_cells_quality_is_what_its_joins_can_support() -> None:
    table = fit_join_calibration(measured([(12, 4000, 1), (11, 400, 60), (3, 500, 260)]), engine="stub", engine_version="1")
    assert table.schema == JOIN_CALIBRATION and set(table["repeats"]) == {12} and set(table["engine"]) == {"stub"}
    cells = {row["min_agree_share"]: row for row in stratum(table)}
    assert (cells[1.0]["joins"], cells[1.0]["wrong"]) == (4000, 1)
    assert cells[1.0]["quality"] == math.floor(-10 * math.log10(error_bound(4000, 1)))
    # Below the rate seen, and nothing like the count's own formula.
    assert cells[1.0]["quality"] < -10 * math.log10(1 / 4000)
    assert table["joins"].sum() == 4900 and table["wrong"].sum() == 321
    for (_, _), part in table.group_by("max_distance", "min_maf"):
        assert part["min_agree_share"].min() == SHARE_BANDS[0]


def test_quality_never_rises_as_agreement_falls() -> None:
    """The upper cell here did worse than the one below it: the two are one."""
    table = stratum(fit_join_calibration(measured([(12, 1000, 100), (11, 1000, 10), (3, 1000, 500)])))
    qualities = [row["quality"] for row in table if row["quality"] is not None]
    assert qualities == sorted(qualities)
    top = table[-1]
    assert (top["joins"], top["wrong"]) == (2000, 110) and top["min_agree_share"] == pytest.approx(0.9)


def test_too_few_joins_give_no_quality() -> None:
    few = stratum(fit_join_calibration(measured([(12, MIN_JOINS - 1, 0)])))
    assert all(row["quality"] is None for row in few)
    enough = stratum(fit_join_calibration(measured([(12, MIN_JOINS, 0)])))
    assert enough[-1]["quality"] is not None
    # Few at full agreement above many at less: never a gap above a measured cell.
    above = stratum(fit_join_calibration(measured([(12, 5, 0), (11, 2000, 4)])))
    assert above[-1]["joins"] == 2005 and above[-1]["quality"] is not None


def test_unscored_joins_are_not_read_and_missing_columns_are_named() -> None:
    joins = measured([(12, 500, 0)])
    unscored = joins.with_columns(pl.lit(None, dtype=pl.Boolean).alias("right"))
    unranked = joins.with_columns(pl.lit(0, dtype=pl.UInt32).alias("agree"), pl.lit(0, dtype=pl.UInt32).alias("repeats"))
    assert fit_join_calibration(pl.concat([joins, unscored, unranked])).equals(fit_join_calibration(joins))
    with pytest.raises(ValueError, match="right"):
        fit_join_calibration(joins.drop("right"))


def test_a_fitted_table_ranks_the_run_it_was_fitted_on(ranked: tuple, panel: tuple) -> None:
    """From joins to table to quality: what the known haplotypes call right gets the better quality."""
    phased, person = ranked
    source, haplotypes = panel
    sites, pair = sites_of(source), haplotypes[PERSON]
    # Every tenth disputed join is called wrong, many times over so that the cells hold enough.
    joins = phased.joins.filter(pl.col("repeats") > 0).with_columns(((pl.col("agree") == pl.col("repeats")) | (pl.col("row_b") % 2 == 0)).alias("right"))
    engine = StubEngine(sites, pair)

    def table(engine: StubEngine, panel: Panel) -> pl.DataFrame:
        return fit_join_calibration(
            pl.concat([joins] * MIN_JOINS), engine="stub", engine_version="1", engine_sha256=engine.sha256, panel=panel_label(panel), silence_as_reference=False, repeats=4
        )

    again = run(person, source, engine, calibration=table)
    assert again.joins.filter(pl.col("repeats") > 0)["quality"].null_count() < again.joins.height
    assert again.record.calibration is not None
