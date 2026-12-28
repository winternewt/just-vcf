"""What the four estimators on a counts panel (RM394, RM395) say of how the facet was read: the sites a region file took
(RM398) and a filtered genome whose silence was read as reference (RM400). One panel and one person for all four."""

from collections.abc import Callable
from pathlib import Path

import polars as pl
import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("threadpoolctl")

from ancestry_drift import counts_panel, drift, facet, made_sites  # noqa: E402

from just_vcf import FACETS, Loaded  # noqa: E402
from just_vcf.ancestry import AncestryPanel, ancient_mixture, classify_frequency, f4_ratio, group_mixture  # noqa: E402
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
