"""What the four estimators on a counts panel (RM394, RM395) say of how the facet was read: the sites a region file took
(RM398) and a filtered genome whose silence was read as reference (RM400). One panel and one person for all four."""

from collections.abc import Callable
from pathlib import Path

import polars as pl
import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("threadpoolctl")

from ancestry_drift import ASSEMBLY, counts_panel, drift, facet, made_sites, write_gvcf  # noqa: E402

from just_vcf import FACETS, Loaded, load  # noqa: E402
from just_vcf.ancestry import AncestryPanel, ancient_mixture, classify_frequency, f4_ratio, group_mixture  # noqa: E402
from just_vcf.ancestry import _counts_reading, frequency  # noqa: E402
from just_vcf.site_genotypes import facet_of  # noqa: E402

N_SITES = 16_000
ROLES = {"source": "vindija", "sister": "altai", "outgroup": "chimp", "baseline": "africa"}
ESTIMATORS: dict[str, Callable[..., object]] = {
    "classify_frequency": classify_frequency,
    "group_mixture": group_mixture,
    "ancient_mixture": lambda loaded, panel, **given: ancient_mixture(loaded, panel, distance_limit=1.0, n_bootstrap=20, **given),
    "f4_ratio": lambda loaded, panel, **given: f4_ratio(loaded, panel, **ROLES, **given),
}
REGIONS = (("1", 1_000_000, 9_000_000), ("10", 0, 20_000_000))
"""BED's own numbers: a position is inside where `start < pos <= end`."""


@pytest.fixture(scope="module")
def panel(tmp_path_factory: pytest.TempPathFactory) -> AncestryPanel:
    rng = np.random.default_rng(398)
    ancestor = rng.uniform(0.1, 0.9, N_SITES)
    archaic = drift(rng, ancestor, 0.3)
    truth = {"africa": drift(rng, ancestor, 0.05), "chimp": drift(rng, ancestor, 0.2), "altai": drift(rng, archaic, 0.02), "vindija": drift(rng, archaic, 0.02)}
    counts = {token: (rng.binomial(100, f), np.full(N_SITES, 100)) for token, f in truth.items()}
    return counts_panel(tmp_path_factory.mktemp("panel"), made_sites(N_SITES, 40_000), counts)


@pytest.fixture(scope="module")
def copies(panel: AncestryPanel) -> np.ndarray:
    """A person half like `africa`, half like `vindija`, by the panel's own frequencies."""
    halves = panel.frequencies()[:, [panel.groups.index("africa"), panel.groups.index("vindija")]]
    return np.random.default_rng(400).binomial(2, halves.mean(axis=1))


def usable(name: str, panel: AncestryPanel) -> pl.Series:
    """The panel's sites an estimator reads: all of them, but for the ratio those where sister and outgroup differ."""
    if name != "f4_ratio":
        return pl.Series([True] * panel.table.height)
    return panel.table.select(pl.col("ac_altai") * pl.col("an_chimp") != pl.col("ac_chimp") * pl.col("an_altai")).to_series()


@pytest.mark.parametrize("name", ESTIMATORS)
def test_the_sites_a_region_file_took_are_counted(panel: AncestryPanel, copies: np.ndarray, tmp_path: Path, name: str) -> None:
    estimate, loaded = ESTIMATORS[name], facet(panel.table.select("chrom", "pos", "ref", "alt"), copies)
    inside = panel.table.select(pl.any_horizontal((pl.col("chrom") == c) & (pl.col("pos") > start) & (pl.col("pos") <= end) for c, start, end in REGIONS)).to_series()
    reads = usable(name, panel)
    covered = int((inside & reads).sum())
    assert 0 < covered < N_SITES // 4
    bed, everything = tmp_path / "some.bed", tmp_path / "all.bed"
    bed.write_text("".join(f"chr{c}\t{start}\t{end}\n" for c, start, end in REGIONS))
    everything.write_text("".join(f"{c}\t0\t{end}\n" for c, end in panel.table.group_by("chrom").agg(pl.col("pos").max()).sort("chrom").iter_rows()))

    plain, got = estimate(loaded, panel, min_sites=1_000), estimate(loaded, panel, min_sites=1_000, exclude_regions=bed)
    assert plain and got, (got.reason, got.detail)
    assert (plain.n_sites_excluded_region, got.n_sites_excluded_region) == (0, covered)
    assert plain.n_sites_used == int(reads.sum()) and got.n_sites_used == plain.n_sites_used - covered

    nothing = estimate(loaded, panel, min_sites=1_000, exclude_regions=everything)
    assert not nothing and nothing.reason == "too_few_sites"
    assert (nothing.n_sites_excluded_region, nothing.n_sites_used) == (int(reads.sum()), 0)
    assert f"{int(reads.sum())} more lie in regions left out" in nothing.detail


@pytest.mark.parametrize("name", ESTIMATORS)
def test_a_genome_cut_to_its_snvs_is_named_where_its_silence_was_read(panel: AncestryPanel, copies: np.ndarray, name: str) -> None:
    estimate, sites = ESTIMATORS[name], panel.table.select("chrom", "pos", "ref", "alt")

    def stated(loaded: Loaded, content_filter: str | None) -> Loaded:
        """Stated here for both: the loader reads a file with one indel among thousands of SNVs as cut to its SNVs."""
        facets = loaded.facets.with_columns(content_filter=pl.lit(content_filter).cast(FACETS["content_filter"]))
        return Loaded(facets=facets, calls=loaded.calls, blocks=loaded.blocks)

    made = facet(sites, copies)
    cut, whole = stated(made, "snv_only"), stated(made, None)
    of_cut, of_whole = estimate(cut, panel, min_sites=1_000), estimate(whole, panel, min_sites=1_000)
    assert of_cut and of_cut.n_sites_absent_as_reference > 0
    assert (of_cut.filtered_absence_facets, of_whole.filtered_absence_facets) == ((facet_of(whole).facet_id,), ())
    caveat = {"filtered_absence_facets"}
    assert of_cut.model_dump(exclude=caveat) == of_whole.model_dump(exclude=caveat), "the reading itself is the same"
    few = estimate(cut, panel, min_sites=N_SITES + 1)
    assert few.reason == "too_few_sites" and few.filtered_absence_facets == of_cut.filtered_absence_facets
    # Every site written: no silence was read, so there is nothing to say.
    assert estimate(stated(facet(sites, copies, write_reference=True), "snv_only"), panel, min_sites=1_000).filtered_absence_facets == ()


# --- a list of variants whose silence is unknown: the two reproductions of 2026-12-29 ---------------------------------------


def _alt_rare(rng: np.random.Generator) -> np.ndarray:
    return rng.beta(0.5, 1.5, N_SITES)


def _panel(rng: np.random.Generator, truth: dict[str, np.ndarray], panel_dir: Path) -> AncestryPanel:
    return counts_panel(panel_dir, made_sites(N_SITES, 40_000), {k: (rng.binomial(200, f), np.full(N_SITES, 200)) for k, f in truth.items()})


def test_a_list_of_variants_named_the_wrong_one_of_two_close_groups(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Two close groups, `b` with a little more `alt` everywhere, and 20 people of `a`. With their silence read as reference
    each is named `a`. As lists of variants with an unknown silence most were named `b`; now both estimators refuse them.
    The gate alone is taken away for the middle claim, so the reading and the estimators are the shipped ones."""
    rng = np.random.default_rng(7)
    ancestor = _alt_rare(rng)
    truth = {"a": drift(rng, ancestor, 0.01), "b": np.clip(drift(rng, ancestor, 0.01) * 1.08, 0, 1)}
    panel = _panel(rng, truth, tmp_path)
    people = [rng.binomial(2, truth["a"]) for _ in range(20)]
    silent = [facet(made_sites(N_SITES, 40_000), copies, absence="unknown") for copies in people]
    whole = [facet(made_sites(N_SITES, 40_000), copies) for copies in people]
    for estimator in (classify_frequency, group_mixture):
        assert {estimator(loaded, panel).reason for loaded in silent} == {"carriers_only"}
        assert {estimator(loaded, panel).estimate for loaded in whole} == {"a"}
    monkeypatch.setattr(frequency, "carriers_only", lambda *_: None)
    assert sum(classify_frequency(loaded, panel).estimate == "b" for loaded in silent) > len(silent) / 2
    share = [np.mean([group_mixture(loaded, panel).proportions["b"] for loaded in read]) for read in (whole, silent)]
    assert share[1] > 0.5 > share[0]


def test_a_list_of_variants_moved_the_mixture_of_three_groups(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Three groups far apart: the name stays right, and a European's share goes to the group with the most `alt`."""
    rng = np.random.default_rng(7)
    ancestor = _alt_rare(rng)
    truth = {"eur": drift(rng, ancestor, 0.12), "afr": np.clip(drift(rng, ancestor, 0.03) * 1.15, 0, 1), "eas": drift(rng, ancestor, 0.12)}
    panel = _panel(rng, truth, tmp_path)
    copies = rng.binomial(2, truth["eur"])
    whole, silent = (facet(made_sites(N_SITES, 40_000), copies, absence=absence) for absence in ("weak_reference", "unknown"))
    assert group_mixture(silent, panel).reason == classify_frequency(silent, panel).reason == "carriers_only"
    monkeypatch.setattr(frequency, "carriers_only", lambda *_: None)
    right, moved = group_mixture(whole, panel, n_bootstrap=20), group_mixture(silent, panel, n_bootstrap=20)
    assert moved.estimate == "eur"
    assert moved.proportion_low["afr"] > right.proportion_high["afr"], "past what either fit's own interval allows"


@pytest.mark.parametrize("name", ESTIMATORS)
def test_a_gvcf_with_blocks_at_few_of_the_reference_sites_is_refused(
    panel: AncestryPanel, copies: np.ndarray, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, name: str
) -> None:
    """`<*>` on some records alone (just-dna-lite's issue 72): the gaps are unknown and what is left is mostly the person's
    ALT. With the check taken away each estimator answers the same file, so nothing else refuses it; and a file that
    lacks half of its sites whatever the genotype is answered."""
    estimate, sites = ESTIMATORS[name], panel.table.select("chrom", "pos", "ref", "alt")
    draw = np.random.default_rng(404).random(copies.size)
    few = load(write_gvcf(tmp_path / "few.g.vcf", ASSEMBLY, sites, copies, (copies > 0) | (draw < 0.01)))
    half = load(write_gvcf(tmp_path / "half.g.vcf", ASSEMBLY, sites, copies, draw < 0.5))
    assert few.facets.select("absence_means").collect().item() == "blocks"
    assert estimate(few, panel, min_sites=1_000).reason == "carriers_only"
    assert estimate(half, panel, min_sites=1_000)
    for module in (frequency, _counts_reading):
        monkeypatch.setattr(module, "carriers_only", lambda *_: None)
    assert estimate(few, panel, min_sites=1_000)
