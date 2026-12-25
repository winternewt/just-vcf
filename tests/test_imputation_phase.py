"""`phase_from_panel`, `cut_weak_joins` and `fit_join_calibration` on synthetic people (RM365).

The person is drawn from the synthetic panel, so their two haplotypes are known; the facet is written as `normalize`
leaves one. The expected phase is read from those haplotypes, never from what the step returns. Engines are stubs:
one that knows the haplotypes, one that answers at random (the control), and ones that each break one promise.
"""

import math
import random
from collections import Counter
from itertools import count
from pathlib import Path

import polars as pl
import pytest

pysam = pytest.importorskip("pysam")

from imputation_fixtures import CONTIG, FIRST_POS, STEP, StubEngine, digest, make_panel  # noqa: E402

from just_vcf import cis_phased_blocks  # noqa: E402
from just_vcf.imputation.contract import (  # noqa: E402
    JOIN_CALIBRATION, JOINS, PHASE_SITES, ContigState, EngineError, EngineJob, EngineResult, FailureReason, Panel, PanelContig, UnphasedReason,
)
from just_vcf.imputation.phase import (  # noqa: E402
    DISTANCE_BANDS, MIN_JOINS, SHARE_BANDS, Phased, binomial_at_most, cut_weak_joins, error_bound, fit_join_calibration, panel_halves, phase_from_panel,
)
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
    assert not written["phased"].explode().any()


class Broken(StubEngine):
    """The true phase, but not linked at the heterozygotes in `at` (positions): `phased` is false there, and from there on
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
            (pl.col("phased") & ~start).alias("phased"),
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
    halves = panel_halves(people, seed=11)
    trio = {"P000", "P001", people["sample"][-1]}

    assert halves[0].isdisjoint(halves[1]) and halves[0] | halves[1] == set(people["sample"])
    assert sorted(map(len, halves)) == [20, 20]
    for seed in range(20):
        assert any(trio <= half for half in panel_halves(people, seed=seed))
    assert panel_halves(people.reverse(), seed=11) == halves and panel_halves(people, seed=12) != halves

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
    person = facet_of(with_read_phase(rows, first, names))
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
    other = facet_of([{**row, "facet_id": "reads"} for row in with_read_phase(rows, first, names)], facet_id="reads", relation=None)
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
    person = facet_of([{**rows[0], **kinds, "phase_sets": ["a", "b"]}, {**rows[1], **turned, **kinds, "phase_sets": ["b", "a"]}, {**rows[2], **kinds, "phase_sets": ["b", "a"]}])
    phased = run(person, source, StubEngine(sites, pair))
    assert phased.joins["reads_in_cis"].to_list() == [True, False]
    assert set(phased.sites["reads_phase_set"]) == {"psl:a"}


# --- quality, and cutting by it --------------------------------------------------------------------------


def calibration(repeats: int, *, quality: int | None, engine: str = "stub", version: str = "1") -> pl.DataFrame:
    """A table that gives joins every repeat kept `quality`, and every other 3."""
    cells = [(engine, version, repeats, 1.0, DISTANCE_BANDS[-1], 0.0, 900, 0, quality), (engine, version, repeats, 0.0, DISTANCE_BANDS[-1], 0.0, 900, 400, 3)]
    return pl.DataFrame(cells, schema=JOIN_CALIBRATION, orient="row")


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


def test_quality_comes_from_the_table_of_this_engine_and_repeats_alone(panel: tuple, ranked: tuple) -> None:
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
    for other in (calibration(5, quality=25), calibration(4, quality=25, engine="another"), calibration(4, quality=25, version="2")):
        unranked = run(person, source, engine, calibration=other)
        assert unranked.joins["quality"].null_count() == unranked.joins.height and unranked.record.calibration is None
        assert any("no row for this engine" in warning for warning in unranked.loaded.warnings)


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
    """TP3: a set's name is a position, so two alternates of one place cut from each other need two names."""
    source, haplotypes = make_panel(tmp_path / "panel")
    sites = sites_of(source)
    pos = next(p for p, n in Counter(sites["pos"]).items() if n == 2)
    rows = [call(CONTIG, s["pos"], s["ref"], s["alt"], [0, 1]) for s in sites.filter(pl.col("pos") >= pos).head(4).iter_rows(named=True)]
    assert [row["pos"] for row in rows][:2] == [pos, pos]
    phased = run(facet_of(rows), source, StubEngine(sites), repeats=0)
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
    table = fit_join_calibration(pl.concat([joins] * MIN_JOINS), engine="stub", engine_version="1", repeats=4)
    engine = StubEngine(sites, pair)
    again = run(person, source, engine, calibration=table)
    assert again.joins.filter(pl.col("repeats") > 0)["quality"].null_count() < again.joins.height
    assert again.record.calibration is not None
