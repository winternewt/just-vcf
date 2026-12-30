"""A file that lists only a person's variants, and does not say what its silence means, gets no ancestry answer (RM404).

0.2.2 read such a file only where the person carries `alt`, and named the group that carries `alt` more often. The panel
is made of two close groups, `alt` a little more common in one of them, and a third far off. Every person is drawn
from the first by its true frequencies, so the right answer is the parameter they were drawn by.
"""

from pathlib import Path

import polars as pl
import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("threadpoolctl")

from ancestry_drift import write_gvcf  # noqa: E402

from just_vcf import FACETS, Loaded, load, load_rows  # noqa: E402
from just_vcf.ancestry import (  # noqa: E402
    AncestryEstimate,
    build_pca_panel,
    build_prive_reference,
    consensus,
    infer_ancestry,
    pca,
    prive,
    prive_proportions,
    sites,
)
from just_vcf.ancestry.pca import load_pca_panel  # noqa: E402
from just_vcf.ancestry.sites import facet_of, site_dosages  # noqa: E402
from just_vcf.ancestry._projection import build_reference_pca  # noqa: E402
from just_vcf.schema import BLOCKS, conform  # noqa: E402

N_SITES = 16_000
N_REFERENCE = 100
N_PEOPLE = 10
CHROMS = ("1", "2", "3", "4", "5", "6", "7", "10")
SPACING = 40_000
GROUPS = {"AFR": "Africa (West)", "EAS": "Japan", "EUR": "Italy"}
"""The group people are drawn from, its close neighbour with more `alt`, and one far off, as each panel spells them."""
OWN, OTHER = "AFR", "EAS"


def _drift(rng: np.random.Generator, parent: np.ndarray, fst: float) -> np.ndarray:
    """Balding and Nichols: the frequencies of a population drifted from `parent` by `fst`."""
    scale, parent = (1 - fst) / fst, np.clip(parent, 0.001, 0.999)
    return rng.beta(parent * scale, (1 - parent) * scale)


class World:
    """Both panels on the same sites, and people of `OWN`."""

    def __init__(self, panel_dir: Path, n_people: int = N_PEOPLE) -> None:
        rng = np.random.default_rng(7)
        ancestor = rng.beta(0.5, 1.5, N_SITES)
        truth = np.stack([_drift(rng, ancestor, 0.01), np.clip(_drift(rng, ancestor, 0.01) * 1.08, 0, 1), _drift(rng, ancestor, 0.12)])
        genotypes = np.hstack([rng.binomial(2, f[:, None], (N_SITES, N_REFERENCE)) for f in truth]).astype(np.int8)
        varies = genotypes.std(axis=1) > 0
        each = N_SITES // len(CHROMS)
        self.sites = pl.DataFrame(
            {"chrom": np.repeat(CHROMS, each), "pos": np.tile(np.arange(1, each + 1) * SPACING, len(CHROMS)), "ref": "A", "alt": "C"}
        ).filter(pl.Series(varies))
        truth, genotypes = truth[:, varies], genotypes[varies]
        iids = [(group, i) for group in GROUPS for i in range(N_REFERENCE)]
        labels = pl.DataFrame({"iid": [f"{g}{i}" for g, i in iids], "superpop": [g for g, _ in iids], "population": [g for g, _ in iids]})
        self.dir = panel_dir
        build_pca_panel(genotypes, self.sites, labels, panel="close", assembly="GRCh37", panel_dir=panel_dir)
        loadings = build_reference_pca(genotypes, dim_ref=8).U[:, :16]
        key = self.sites.select(
            pl.col("chrom").alias("chr"), "pos", pl.col("ref").alias("a0"), pl.col("alt").alias("a1"), pl.format("rs{}", pl.int_range(1, pl.len() + 1)).alias("rsid")
        )
        key.with_columns(pl.Series(name, f) for name, f in zip(GROUPS.values(), truth, strict=True)).write_csv(panel_dir / "freqs.csv")
        key.with_columns(pl.Series(f"PC{i + 1}", loadings[:, i]) for i in range(16)).write_csv(panel_dir / "loadings.csv")
        build_prive_reference(panel_dir / "freqs.csv", panel_dir / "loadings.csv", panel_dir / "prive")
        self.people = [rng.binomial(2, truth[0]) for _ in range(n_people)]

    def rows(self, copies: np.ndarray, keep: np.ndarray) -> pl.DataFrame:
        letters = [["A"] * (2 - n) + ["C"] * n for n in copies[keep].tolist()]
        return self.sites.filter(pl.Series(keep)).select(
            "chrom", pl.col("pos").cast(pl.UInt32), pl.col("ref").alias("source_ref"), pl.concat_list("alt").alias("alts"), gt_alleles=pl.Series(letters)
        )

    def listed(self, copies: np.ndarray, keep: np.ndarray | None = None, *, absence: str = "unknown", callset_type: str | None = None) -> Loaded:
        """A person's file with rows at `keep`, by default only where they carry `alt`."""
        keep = copies > 0 if keep is None else keep
        return load_rows(self.rows(copies, keep), assembly="GRCh37", absence_means=absence, callset_type=callset_type, variant_classes=["snv", "indel"])

    def estimates(self, loaded: Loaded) -> tuple[AncestryEstimate, AncestryEstimate]:
        return infer_ancestry(loaded, self.dir, "close", jackknife=False), prive_proportions(loaded, self.dir / "prive", n_bootstrap=0)


@pytest.fixture(scope="module")
def world(tmp_path_factory: pytest.TempPathFactory) -> World:
    return World(tmp_path_factory.mktemp("close"))


@pytest.mark.parametrize("callset_type", ["wes", "imputed", "wgs", None])
def test_a_list_of_variants_with_an_unknown_silence_gets_no_answer(world: World, callset_type: str | None) -> None:
    """An exome, an imputed file, a lifted genome and a callset of unknown type; the consensus says the same reason."""
    copies = world.people[0]
    loaded = world.listed(copies, callset_type=callset_type)
    answers = world.estimates(loaded)
    for answer in (*answers, consensus(answers)):
        assert not answer and answer.reason == "carriers_only", answer.method
        assert answer.estimate is None and answer.proportions is None and answer.probabilities == {}
    for answer in answers:
        assert (answer.n_sites_observed, answer.n_sites_used) == (int((copies > 0).sum()),) * 2
        assert f"{int((copies == 0).sum())} usable sites have no row" in answer.detail
        assert " 0 are homozygous reference" in answer.detail


def test_such_a_list_named_the_wrong_one_of_two_close_groups(world: World, monkeypatch: pytest.MonkeyPatch) -> None:
    """0.2.2's fault, shown with the check alone taken away: read whole every person is named their own group, and the
    same people's lists of variants are named the other one for most."""
    whole = [world.estimates(world.listed(copies, absence="weak_reference")) for copies in world.people]
    assert [(knn.estimate, qp.estimate) for knn, qp in whole] == [(OWN, GROUPS[OWN])] * N_PEOPLE
    for module in (pca, prive):
        monkeypatch.setattr(module, "panel_carriers_only", lambda *_: None)
    silent = [world.estimates(world.listed(copies)) for copies in world.people]
    assert sum(knn.estimate == OTHER for knn, _ in silent) > N_PEOPLE / 2
    assert sum(qp.estimate == GROUPS[OTHER] for _, qp in silent) > N_PEOPLE / 2


def _file(world: World, kind: str, copies: np.ndarray) -> Loaded:
    """One person's file of a kind that must answer. `typed` is half of the panel's sites, drawn without a look at the person."""
    typed, everywhere = np.random.default_rng(404).random(copies.size) < 0.5, np.ones(copies.size, dtype=bool)
    if kind == "writes 0/0 rows":
        return world.listed(copies, everywhere, callset_type="imputed")
    if kind == "writes 0/0 rows at half the sites":
        return world.listed(copies, typed, callset_type="wes")
    if kind == "array of half the sites":
        rows = world.rows(copies, typed).select("chrom", "pos", "gt_alleles")
        return load_rows(rows, assembly="GRCh37", callset_type="array")
    if kind == "silence is reference":
        return world.listed(copies, absence="weak_reference", callset_type="wgs")
    assert kind == "gVCF"
    listed = world.listed(copies)
    facets = listed.facets.with_columns(pl.lit("blocks").cast(FACETS["absence_means"]).alias("absence_means"))
    reference = world.sites.filter(pl.Series((copies == 0) & typed))
    blocks = reference.lazy().select(
        pl.lit(listed.facets.select("facet_id").collect().item()).alias("facet_id"), "chrom",
        pl.col("pos").cast(pl.UInt32), pl.col("pos").cast(pl.UInt32).alias("end_pos"), pl.lit("ref").alias("kind"),
    )  # fmt: skip
    # Its variants at the sites the blocks do not reach are left out, as a caller that did not look there would.
    calls = listed.calls.join(world.sites.filter(pl.Series(typed)).lazy().select("chrom", pl.col("pos").cast(pl.UInt32)), on=["chrom", "pos"], how="semi")
    return Loaded(facets=facets, calls=calls, blocks=conform(blocks, BLOCKS))


@pytest.mark.parametrize("kind", ["writes 0/0 rows", "writes 0/0 rows at half the sites", "array of half the sites", "silence is reference", "gVCF"])
def test_a_file_that_shows_its_reference_sites_answers_as_before(world: World, monkeypatch: pytest.MonkeyPatch, kind: str) -> None:
    """The answer is the one the estimators give without the check, field by field."""
    files = [_file(world, kind, copies) for copies in world.people[:3]]
    checked = [world.estimates(loaded) for loaded in files]
    for module in (pca, prive):
        monkeypatch.setattr(module, "panel_carriers_only", lambda *_: None)
    assert checked == [world.estimates(loaded) for loaded in files]
    assert [(knn.estimate, qp.estimate) for knn, qp in checked] == [(OWN, GROUPS[OWN])] * 3


def _partial(world: World, person: int, tmp_path: Path, *, of_reference: float = 1.0, of_any: float = 1.0) -> Loaded:
    """A gVCF, read by `load`, with a record at `of_reference` of the person's reference sites and `of_any` of all sites."""
    copies, draw = world.people[person], np.random.default_rng([404, person])
    keep = ((copies > 0) | (draw.random(copies.size) < of_reference)) & (draw.random(copies.size) < of_any)
    loaded = load(write_gvcf(tmp_path / f"{person}.g.vcf", "GRCh37", world.sites, copies, keep))
    assert loaded.facets.select("absence_means").collect().item() == "blocks", "what no block covers is unknown"
    return loaded


@pytest.mark.parametrize("of_reference", [0.01, 0.25])
def test_a_gvcf_with_blocks_at_few_of_the_reference_sites_gets_no_answer(world: World, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, of_reference: float) -> None:
    """just-dna-lite's shape (their issue 72): every variant is listed and `<*>` stands on some records alone, so the file
    reads as a gVCF, its gaps are unknown, and its other records still cover a third or more of the panel, past the floors of
    both estimators. The control takes the check away: the same files are then answered, and with a hundredth of the
    reference sites most of the people are named the wrong group."""
    files = [_partial(world, i, tmp_path, of_reference=of_reference) for i in range(5)]
    for answers in map(world.estimates, files):
        assert {answer.reason for answer in answers} == {"carriers_only"}
        assert all(answer.n_sites_used > pca.DEFAULT_COVERAGE_FLOOR * world.sites.height for answer in answers), "no floor refuses it"
    for module in (pca, prive):
        monkeypatch.setattr(module, "panel_carriers_only", lambda *_: None)
    unchecked = [world.estimates(loaded) for loaded in files]
    assert all(answer for answers in unchecked for answer in answers)
    if of_reference == 0.01:
        assert sum(knn.estimate == OTHER for knn, _ in unchecked) > len(files) / 2
        assert sum(qp.estimate == GROUPS[OTHER] for _, qp in unchecked) > len(files) / 2


def test_a_gvcf_that_lacks_sites_whatever_the_genotype_answers(world: World, tmp_path: Path) -> None:
    """Half of the sites have no record, drawn without a look at the person: unknown sites, and no lean towards `alt`."""
    for person in range(3):
        knn, qp = world.estimates(_partial(world, person, tmp_path, of_any=0.5))
        assert (knn.estimate, qp.estimate) == (OWN, GROUPS[OWN]), (knn.detail, qp.detail)
        assert 0.4 < knn.coverage < 0.6


def _found_over_predicted(world: World, loaded: Loaded) -> float:
    """The share the check cuts on, worked out here: reference sites read over `sum (1 - f)^2` at the sites read."""
    model = load_pca_panel(world.dir, "close", "GRCh37")
    dosage, frequency = site_dosages(loaded, facet_of(loaded), model.sites).dosage, model.pca.mean.ravel() / 2
    read = dosage >= 0
    return float((dosage[read] == 0).sum() / ((1 - frequency[read]) ** 2).sum())


def test_a_gvcf_that_writes_part_of_its_reference_sites_is_refused_under_the_cut(world: World, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """A gVCF that wrote half of the person's reference sites reads about 0.82 of those predicted: still a lean towards
    `alt`, and refused. The cut was 0.75 first, and with that both estimators answer the same files."""
    files = [_partial(world, i, tmp_path, of_reference=0.5) for i in range(3)]
    assert all(0.75 < _found_over_predicted(world, loaded) < 0.85 for loaded in files)
    for answers in map(world.estimates, files):
        assert {answer.reason for answer in answers} == {"carriers_only"}
    monkeypatch.setattr(sites, "MIN_REFERENCE_SHARE", 0.75)
    assert all(answer for answers in map(world.estimates, files) for answer in answers)


def test_chance_at_few_sites_is_not_a_lean(monkeypatch: pytest.MonkeyPatch) -> None:
    """Complete people read at 41 sites fall under the share by chance and are not refused; a list of variants at those
    sites is, and so is a lean of a fifth where many sites are read, which chance does not reach."""
    rng = np.random.default_rng(404)
    frequency = rng.uniform(0.05, 0.6, 41)
    people = [rng.binomial(2, frequency) for _ in range(500)]
    refused = [sites.carriers_only(1, copies, frequency, copies.size) is not None for copies in people]
    under = [(copies == 0).sum() < sites.MIN_REFERENCE_SHARE * ((1 - frequency) ** 2).sum() for copies in people]
    assert np.mean(under) > 0.05 and np.mean(refused) < 0.01
    assert all(sites.carriers_only(1, np.maximum(copies, 1), frequency, copies.size) for copies in people)
    many = np.tile(frequency, 200)
    copies = rng.binomial(2, many)
    leaning = np.where((copies == 0) & (rng.random(copies.size) < 0.2), 1, copies)
    assert sites.carriers_only(1, copies, many, copies.size) is None
    assert sites.carriers_only(1, leaning, many, leaning.size)
    monkeypatch.setattr(sites, "CHANCE_DEVIATIONS", 0.0)
    assert np.mean([sites.carriers_only(1, c, frequency, c.size) is not None for c in people]) > 0.05


@pytest.mark.parametrize("frequency", [0.1, 0.3, 0.5, 0.7, 0.9])
def test_a_list_of_variants_is_refused_however_few_sites_are_read(frequency: float) -> None:
    """No reference site read where some are predicted: three standard deviations reach below zero there, so chance
    alone would let the list pass (at a frequency of 0.9, up to 891 sites)."""
    for n in (1, 5, 40, 200, 2_000):
        assert sites.carriers_only(1, np.ones(n), np.full(n, frequency), n)
    assert sites.carriers_only(1, np.ones(0), np.zeros(0), 0) is None


def test_a_complete_file_read_at_few_sites_still_answers(world: World, tmp_path: Path) -> None:
    """Sites missing whatever the genotype, down to just above each estimator's own floor: a fifth of the panel for the
    neighbours, 1,000 sites for Privé's method."""
    for person in range(3):
        knn = world.estimates(_partial(world, person, tmp_path, of_any=0.22))[0]
        assert knn and knn.coverage < 0.25, knn.detail
        qp = world.estimates(_partial(world, person, tmp_path, of_any=0.07))[1]
        assert qp and 1_000 <= qp.n_sites_used < 1_300, qp.detail


def test_a_consensus_beside_an_answer_or_another_reason(world: World) -> None:
    """A refused list says nothing against an estimate that answered, and beside another reason it is `no_estimates`."""
    copies = world.people[0]
    refused, answered = world.estimates(world.listed(copies))[0], world.estimates(world.listed(copies, absence="weak_reference"))[1]
    assert consensus([refused, answered]).estimate == consensus([answered]).estimate == OWN
    few = infer_ancestry(world.listed(copies), world.dir, "close", coverage_floor=0.99)
    assert few.reason == "too_few_sites"
    mixed = consensus([refused, few])
    assert mixed.reason == "no_estimates" and "carriers_only, too_few_sites" in mixed.detail
