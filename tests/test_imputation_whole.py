"""The imputation extra's own parts put together, with nothing stood in for: panel, map, marker fit, engine files, runner, view, phasing.

Each part's tests build the parts beside it by hand; here a synthetic person left out of a synthetic panel goes through the real ones.
The runs with a real engine are opt-in (`JUST_VCF_IMPUTATION_DIR`); the people are synthetic there too.
"""

from pathlib import Path

import polars as pl
import pytest

pytest.importorskip("pysam")
pytest.importorskip("numpy")

from just_vcf import load, write_vcf  # noqa: E402
from just_vcf.imputation.beagle import Beagle  # noqa: E402
from just_vcf.imputation.contract import FailureReason, Panel, PlaceState  # noqa: E402
from just_vcf.imputation.genetic_map import GeneticMap  # noqa: E402
from just_vcf.imputation.glimpse import Glimpse2  # noqa: E402
from just_vcf.imputation.panel import subset_panel  # noqa: E402
from just_vcf.imputation.phase import Phased, cut_weak_joins, phase_from_panel  # noqa: E402
from just_vcf.imputation.view import impute_chip, imputed_facet, joined_view  # noqa: E402
from just_vcf.formats.spec import Family  # noqa: E402
from just_vcf.loading import Loaded  # noqa: E402
from just_vcf.schema import FACETS  # noqa: E402
from imputation_fixtures import CONTIG, FIRST_POS, STEP, StubEngine, make_panel  # noqa: E402
from test_imputation_phase import Changed, calibration, facet_of, genotypes, person_rows, run  # noqa: E402
from test_imputation_view import Marker, chip_facet  # noqa: E402

PERSON = "P007"
KEY = ["chrom", "pos", "ref", "alt"]


@pytest.fixture(scope="module")
def people(tmp_path_factory: pytest.TempPathFactory) -> tuple[Panel, pl.DataFrame, list[list[int]]]:
    """A panel without the person, its site table, and the person's two haplotypes at those sites."""
    folder = tmp_path_factory.mktemp("whole")
    everyone, haplotypes = make_panel(folder / "all", seed=5, people=200, places=600)
    panel = subset_panel(everyone, folder / "without", exclude=[PERSON])
    every = pl.read_parquet(everyone.sites).select(KEY).with_columns(pl.Series("a", haplotypes[PERSON][0]), pl.Series("b", haplotypes[PERSON][1]))
    sites = pl.read_parquet(panel.sites)
    own = sites.join(every, on=KEY, how="left", maintain_order="left")
    assert PERSON not in pl.read_parquet(panel.people)["sample"].to_list() and own["a"].null_count() == 0
    return panel, sites, [own["a"].to_list(), own["b"].to_list()]


@pytest.fixture(scope="module")
def flat_map(tmp_path_factory: pytest.TempPathFactory) -> GeneticMap:
    """One centimorgan per million bases, read from a file as the publisher writes one."""
    path = tmp_path_factory.mktemp("map") / "plink.chrchr22.GRCh38.map"
    path.write_text("".join(f"chr22 . {pos / 1e6} {pos}\n" for pos in range(1_000_000, 50_000_001, 1_000_000)))
    return GeneticMap.from_plink(path)


def chip_of(sites: pl.DataFrame, pair: list[list[int]]) -> tuple[Loaded, dict[tuple, int], dict[tuple, int]]:
    """Every third base-change place with one alternate as a chip marker; the true copies at every record; and what the
    chip answers for: the record of each of its markers, the only one at the place, and no other."""
    copies = {tuple(row): a + b for row, a, b in zip(sites.select(KEY).iter_rows(), *pair, strict=True)}
    single = sites.filter((pl.col("kind") == "snv") & pl.col("pos").is_unique())[::3]
    markers, measured = [], {}
    for chrom, pos, ref, alt in single.select(KEY).iter_rows():
        n = copies[chrom, pos, ref, alt]
        markers.append(Marker(pos, ref, (ref,) * (2 - n) + (alt,) * n))
        measured[chrom, pos, ref, alt] = n
    chip = chip_facet(markers)
    # What `load` and `resolve_ref` leave on an export's facet and rows: `load_rows` states none of it.
    stated = {"family": Family.GENOTYPE_TABLE.value, "ref_seqcol_digest": "SQ.synthetic", "strand_check": "forward"}
    alts = [[] if len(set(m.called)) == 1 and m.called[0] == m.ref else [m.called[1]] for m in markers]
    rows = chip.calls.collect().with_columns(
        pl.Series("alts", alts, dtype=pl.List(pl.String)), pl.Series("gt", [[int(allele != m.ref) for allele in m.called] for m in markers], dtype=pl.List(pl.UInt8)),
        pl.lit(False).alias("source_ref_read"),
    )
    facets = chip.facets.with_columns(pl.lit(value).cast(FACETS[name]).alias(name) for name, value in stated.items())
    return chip.model_copy(update={"facets": facets, "calls": rows.lazy()}), copies, measured


def checked(panel: Panel, sites: pl.DataFrame, chip: Loaded, expected: dict[tuple, int], engine: object, flat_map: GeneticMap, folder: Path) -> tuple:
    imputed = impute_chip(chip, panel, engine, genetic_map=flat_map, seed=3, folder=folder)
    assert CONTIG not in imputed.failed and imputed.record.markers["sent"] == imputed.record.markers["total"] == chip.calls.collect().height
    assert not any(folder.iterdir()), "nothing of the person's stays behind"
    seen = joined_view(imputed, sites)
    assert seen.select(KEY).unique().height == seen.height
    # Neither side is read off the output: the chip's own list is measured, and the rest of the panel's is imputed.
    states = {tuple(row): (state, n) for *row, state, n in seen.select(*KEY, "state", "copies").iter_rows()}
    measured, imputes = PlaceState.MEASURED.value, PlaceState.IMPUTED.value
    assert states == {place: (measured, expected[place]) if place in expected else (imputes, None) for place in sites.select(KEY).iter_rows()}
    return imputed, seen


def test_a_chip_goes_through_the_real_parts(people: tuple, flat_map: GeneticMap, tmp_path: Path) -> None:
    panel, sites, pair = people
    chip, _, expected = chip_of(sites, pair)
    imputed, _ = checked(panel, sites, chip, expected, StubEngine(sites, pair), flat_map, tmp_path)
    assert imputed.rows.height == sites.height and set(expected.values()) == {0, 1, 2}


def test_a_person_with_the_reference_everywhere_goes_through_the_real_parts(people: tuple, flat_map: GeneticMap, tmp_path: Path) -> None:
    """T2, A1: every marker shows the reference alone, and the real fit still finds each one a record to be sent on, with no copies."""
    panel, sites, _ = people
    nothing = [[0] * sites.height] * 2
    chip, _, expected = chip_of(sites, nothing)
    engine = StubEngine(sites, nothing)
    checked(panel, sites, chip, expected, engine, flat_map, tmp_path)
    (job,) = engine.jobs
    assert {tuple(row): n for *row, n in job.target.select(*KEY, "copies").iter_rows()} == expected and set(expected.values()) == {0}


def test_one_marker_is_refused_by_beagle_before_it_starts_and_is_not_counted_as_sent(imputation_dir: Path, people: tuple, flat_map: GeneticMap, tmp_path: Path) -> None:
    """C8, through the real adapter: it needs two positions, so no program runs."""
    panel, sites, pair = people
    whole, _, _ = chip_of(sites, pair)
    chip = whole.model_copy(update={"calls": whole.calls.head(1)})
    imputed = impute_chip(chip, panel, Beagle(imputation_dir / "bin" / "beagle.jar"), genetic_map=flat_map, seed=3, folder=tmp_path)
    assert imputed.failed[CONTIG] is FailureReason.TOO_FEW_MARKERS
    assert (imputed.record.markers["sent"], imputed.record.markers["not_run"]) == (0, 1)


def test_beagle_imputes_a_synthetic_person_better_than_frequency_does(imputation_dir: Path, people: tuple, flat_map: GeneticMap, tmp_path: Path) -> None:
    """The whole array path with the real engine: files, network cut, output checks, view, and the facet written and read back."""
    panel, sites, pair = people
    chip, copies, expected = chip_of(sites, pair)
    engine = Beagle(imputation_dir / "bin" / "beagle.jar")
    imputed, seen = checked(panel, sites, chip, expected, engine, flat_map, tmp_path)
    filled = seen.filter(pl.col("state") == PlaceState.IMPUTED.value).join(sites.select(*KEY, (2 * pl.col("ac") / pl.col("an")).alias("expected")), on=KEY)
    truth = pl.Series([copies[tuple(row)] for row in filled.select(KEY).iter_rows()], dtype=pl.Float64)
    dosage = filled["p1"].cast(pl.Float64) + 2 * filled["p2"].cast(pl.Float64)
    assert ((dosage - truth) ** 2).mean() < 0.5 * ((filled["expected"] - truth) ** 2).mean()
    assert filled["q_engine"].is_finite().all() and (filled["q_engine_at_least"]).any()

    facet = imputed_facet(imputed, chip)
    write_vcf(facet, tmp_path / "imputed.vcf.gz")
    back = load(tmp_path / "imputed.vcf.gz").calls.select("pos", "gp", "dosage").collect()
    assert back["gp"].null_count() == 0 and back.sort("pos", "gp").equals(facet.calls.select("pos", "gp", "dosage").collect().sort("pos", "gp"))


def comes_back(phased: Phased, path: Path) -> None:
    """The written file read again says what the facet says, and its joins, made again from `PS`, `PQ` and the genotypes, are the result's."""
    write_vcf(phased.loaded, path)
    # An unphased row has no set, which the fixture spells as a null per copy and the loader as null.
    columns = ["pos", "alts", "gt", "phased", pl.col("phase_sets").list.first().alias("set"), "phase_quality"]
    back = load(path).calls.select(columns).collect()
    assert back.equals(phased.loaded.calls.select(columns).collect())
    placed = back.filter(pl.col("set").is_not_null())
    linked = placed.with_columns(
        pl.col("pos").shift(1).alias("pos_a"), pl.col("pos").alias("pos_b"), (pl.col("gt") == pl.col("gt").shift(1)).alias("in_cis"), pl.col("phase_quality").alias("quality"),
        (pl.col("set") == pl.col("set").shift(1)).alias("same"),
    ).filter("same")
    edges = ["pos_a", "pos_b", "in_cis", "quality"]
    assert linked.select(edges).equals(phased.joins.select(edges))


def test_a_measured_quality_survives_the_written_file(people: tuple, tmp_path: Path) -> None:
    """P3, TP3: the qualities the run itself stated, both kinds of them, through a write and a read, whole and cut."""
    panel, sites, pair = people
    third = pl.col("pos") % (3 * STEP) == FIRST_POS % (3 * STEP)
    flipped = [pl.when(third).then("hap2").otherwise("hap1").alias("hap1"), pl.when(third).then("hap1").otherwise("hap2").alias("hap2")]
    engine = Changed(sites, pair, main_seed=11, change=lambda rows: rows.with_columns(flipped))
    phased = run(facet_of(person_rows(sites, pair)), panel, engine, repeats=2, calibration=calibration(2, quality=25))
    assert set(phased.joins["quality"].drop_nulls()) == {25, 3}
    comes_back(phased, tmp_path / "phased.vcf.gz")
    cut = cut_weak_joins(phased, 10)
    assert 0 < cut.joins.height < phased.joins.height and set(cut.joins["quality"]) == {25}
    comes_back(cut, tmp_path / "cut.vcf.gz")


@pytest.mark.parametrize("name", ["beagle", "glimpse2"])
def test_a_real_engine_phases_a_synthetic_person(imputation_dir: Path, people: tuple, flat_map: GeneticMap, tmp_path: Path, name: str) -> None:
    """The whole phasing path: TP1 and the written file, with `PQ` and the sets surviving a write and a read."""
    panel, sites, pair = people
    person = facet_of(person_rows(sites, pair))
    engine = Beagle(imputation_dir / "bin" / "beagle.jar") if name == "beagle" else Glimpse2(imputation_dir / "bin")
    table = calibration(2, quality=20)(engine, panel)
    phased = phase_from_panel(person, panel, engine, genetic_map=flat_map, seed=3, repeats=2, calibration=table, folder=tmp_path / "work")
    assert genotypes(phased.loaded) == genotypes(person)
    first = {tuple(row): a for row, a in zip(sites.select(KEY).iter_rows(), pair[0], strict=True)}
    known = {row["row"]: first[tuple(row[k] for k in KEY)] for row in phased.sites.filter(pl.col("phased")).iter_rows(named=True)}
    joins = phased.joins
    wrong = sum((known[a] == known[b]) != cis for a, b, cis in joins.select("row_a", "row_b", "in_cis").iter_rows())
    assert joins.height > 50 and wrong / joins.height < 0.15, f"{wrong} of {joins.height} joins wrong"
    assert (joins["repeats"] > 0).any() and (joins["agree"] <= joins["repeats"]).all()

    assert joins["quality"].to_list() == [None if not n else 20 if agree == n else 3 for agree, n in joins.select("agree", "repeats").iter_rows()] and joins["quality"].max() == 20
    comes_back(phased, tmp_path / "phased.vcf.gz")
    comes_back(cut_weak_joins(phased, 20), tmp_path / "cut.vcf.gz")
    assert int(joins["pos_a"].min()) >= FIRST_POS and set(joins["chrom"]) == {CONTIG}
