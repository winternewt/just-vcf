"""The distance-weighted vote on a reference-PCA panel (RM396, D24), on synthetic people whose group is known.

Every limit below is derived from how the panel was built, before the vote is run: the panel's three
populations are drawn from frequency vectors that differ at a third of the sites, and its leave-one-out
accuracy says it separates them. Nothing here is a number read off a result.
"""

import json
from pathlib import Path

import numpy as np
import polars as pl
import pytest

from just_vcf.ancestry.pca import infer_ancestry, load_pca_panel, panel_paths
from just_vcf.ancestry.sites import site_dosages
from just_vcf.site_genotypes import facet_of
from just_vcf.ancestry.vote import (
    DEFAULT_VOTE_DIM,
    VOTE_METHOD,
    fit_whitening,
    panel_coordinates,
    vote_ancestry,
)
from just_vcf.loading import load

from ancestry_drift import write_gvcf
from test_ancestry import POPULATIONS, SEED, person, synthetic_panel, with_absence, write_vcf  # noqa: E402
from just_vcf.ancestry.pca import build_pca_panel

pytestmark = pytest.mark.filterwarnings("ignore::DeprecationWarning")


@pytest.fixture(scope="module")
def vote_panel(tmp_path_factory: pytest.TempPathFactory):
    """Panel `synth` on GRCh37 and the frequencies its people were drawn from."""
    panel_dir = tmp_path_factory.mktemp("vote_panels")
    sites, freqs, genotypes, labels = synthetic_panel(SEED)
    built = build_pca_panel(genotypes, sites, labels, panel="synth", assembly="GRCh37", panel_dir=panel_dir)
    assert built.loo_accuracy >= 0.95, "the panel must separate its populations before a vote is read on it"
    return panel_dir, sites, freqs


def _loaded(tmp_path: Path, sites: pl.DataFrame, dosage: np.ndarray, name: str, **kwargs):
    return load(write_vcf(tmp_path / name, sites, dosage, **kwargs))


def _own_distances(panel_dir: Path, dim: int = DEFAULT_VOTE_DIM) -> np.ndarray:
    """Each panel person's whitened distance to the nearest population centre, read exactly as the vote
    reads a genome's: the spread of the panel's own people, which a cut is a quantile of."""
    model = load_pca_panel(panel_dir, "synth", "GRCh37")
    axes = min(dim, int(np.asarray(model.pca.s).shape[0]))
    coords = panel_coordinates(model.pca, axes)
    whiten = fit_whitening(coords, model.populations)
    whitened = whiten(coords)
    groups = sorted({str(label) for label in model.populations.tolist()})
    centroids = np.stack([whitened[model.populations == group].mean(axis=0) for group in groups])
    return np.sqrt(np.square(whitened[:, None, :] - centroids[None, :, :]).sum(axis=2)).min(axis=1)


@pytest.mark.parametrize("group", sorted(POPULATIONS))
def test_the_vote_names_the_population_a_person_was_drawn_from(vote_panel, tmp_path: Path, group: str) -> None:
    panel_dir, sites, freqs = vote_panel
    loaded = with_absence(_loaded(tmp_path, sites, person(freqs, group, seed=11), f"{group}.vcf"), "reference")
    answer = vote_ancestry(loaded, panel_dir, "synth")
    assert answer, answer.detail
    assert answer.method == VOTE_METHOD
    assert answer.estimate == POPULATIONS[group]
    # Three populations, so a vote that knew nothing would give each about a third.
    assert answer.probabilities[POPULATIONS[group]] > 1.0 / len(POPULATIONS)
    assert abs(sum(answer.probabilities.values()) - 1.0) < 1e-9
    assert answer.n_axes_read == min(DEFAULT_VOTE_DIM, int(np.asarray(load_pca_panel(panel_dir, "synth", "GRCh37").pca.s).shape[0]))


def test_a_person_of_no_population_is_outside_the_cut_and_one_of_the_panel_s_is_not(vote_panel, tmp_path: Path) -> None:
    """The cut is the widest distance the panel's own people show, derived before anything is read.

    The control is the second half: with the cut set ten times as wide, the same stranger passes. A cut that
    refused everybody would pass the first assertion alone, so both are needed.
    """
    panel_dir, sites, freqs = vote_panel
    cut = float(_own_distances(panel_dir).max())
    rng = np.random.default_rng(404)
    stranger = rng.binomial(2, rng.uniform(0.05, 0.95, sites.height)).astype(np.int8)
    outside = with_absence(_loaded(tmp_path, sites, stranger, "stranger.vcf"), "reference")
    member = with_absence(_loaded(tmp_path, sites, person(freqs, "AFR", seed=12), "member.vcf"), "reference")

    strange = vote_ancestry(outside, panel_dir, "synth", distance_limit=cut)
    assert strange.fits_a_group is False
    assert strange.estimate is not None, "a refused fit still names the nearest group"
    assert strange.centroid_distance > cut
    assert vote_ancestry(member, panel_dir, "synth", distance_limit=cut).fits_a_group is True
    assert vote_ancestry(outside, panel_dir, "synth", distance_limit=10.0 * cut).fits_a_group is True


def test_without_a_cut_the_fit_is_unknown_not_false(vote_panel, tmp_path: Path) -> None:
    panel_dir, sites, freqs = vote_panel
    loaded = with_absence(_loaded(tmp_path, sites, person(freqs, "EAS", seed=13), "eas.vcf"), "reference")
    answer = vote_ancestry(loaded, panel_dir, "synth")
    assert answer.fits_a_group is None
    assert answer.fits_reason == "no_distance_limit"
    assert answer.centroid_distance is not None


def test_a_file_that_lists_only_what_the_person_carries_gets_no_vote(vote_panel, tmp_path: Path) -> None:
    """The shared `carriers_only` check (RM395, RM404), not a second rule of this module's own."""
    panel_dir, sites, freqs = vote_panel
    dosage = person(freqs, "EUR", seed=14)
    carriers = _loaded(tmp_path, sites, dosage, "carriers.vcf", variant_only=True)
    assert vote_ancestry(carriers, panel_dir, "synth").reason == "carriers_only"
    # A gVCF whose blocks reach a hundredth of the reference sites (just-dna-lite's issue 72) is no better.
    few = (dosage > 0) | (np.random.default_rng(404).random(dosage.size) < 0.01)
    partial = load(write_gvcf(tmp_path / "few.g.vcf", "GRCh37", sites, dosage, few))
    assert partial.facets.select("absence_means").collect().item() == "blocks"
    assert vote_ancestry(partial, panel_dir, "synth").reason == "carriers_only"
    whole = with_absence(_loaded(tmp_path, sites, dosage, "whole.vcf", variant_only=True), "reference")
    assert vote_ancestry(whole, panel_dir, "synth"), "the same rows, with the silence read as reference, answer"


def test_merged_populations_are_one_label_whose_probability_is_the_sum(vote_panel, tmp_path: Path) -> None:
    panel_dir, sites, freqs = vote_panel
    loaded = with_absence(_loaded(tmp_path, sites, person(freqs, "AFR", seed=15), "merge.vcf"), "reference")
    apart = vote_ancestry(loaded, panel_dir, "synth")
    pair = sorted(apart.probabilities)[:2]
    together = vote_ancestry(loaded, panel_dir, "synth", merges={pair[0]: "pair", pair[1]: "pair"})
    assert "pair" in together.probabilities
    assert together.probabilities["pair"] == pytest.approx(apart.probabilities[pair[0]] + apart.probabilities[pair[1]], abs=2e-6)
    for other in set(apart.probabilities) - set(pair):
        assert together.probabilities[other] == pytest.approx(apart.probabilities[other], abs=2e-6)


def test_the_panel_states_its_merges_and_the_vote_reads_them(vote_panel, tmp_path: Path, tmp_path_factory) -> None:
    panel_dir, sites, freqs = vote_panel
    stated = tmp_path_factory.mktemp("stated")
    for path in panel_paths(panel_dir, "synth", "GRCh37").values():
        (stated / path.name).write_bytes(path.read_bytes())
    meta_path = stated / panel_paths(panel_dir, "synth", "GRCh37")["meta"].name
    meta = json.loads(meta_path.read_text())
    loaded = with_absence(_loaded(tmp_path, sites, person(freqs, "AFR", seed=16), "stated.vcf"), "reference")
    pair = sorted(vote_ancestry(loaded, panel_dir, "synth").probabilities)[:2]
    meta["label_merges"] = {pair[0]: "pair", pair[1]: "pair"}
    meta_path.write_text(json.dumps(meta))
    assert "pair" in vote_ancestry(loaded, stated, "synth").probabilities


def test_the_temperature_comes_from_the_panel_and_sharpens_the_vote(vote_panel, tmp_path: Path, tmp_path_factory) -> None:
    """A temperature below 1 sharpens: the leading probability can only rise, by construction of the softmax."""
    panel_dir, sites, freqs = vote_panel
    fitted_dir = tmp_path_factory.mktemp("fitted")
    for path in panel_paths(panel_dir, "synth", "GRCh37").values():
        (fitted_dir / path.name).write_bytes(path.read_bytes())
    meta_path = fitted_dir / panel_paths(panel_dir, "synth", "GRCh37")["meta"].name
    meta = json.loads(meta_path.read_text())
    meta["fitted"] = [{"method": VOTE_METHOD, "parameters": {"temperature": 0.5}, "basis": "a test's made-up number"}]
    meta_path.write_text(json.dumps(meta))
    loaded = with_absence(_loaded(tmp_path, sites, person(freqs, "EUR", seed=17), "fitted.vcf"), "reference")

    plain = vote_ancestry(loaded, panel_dir, "synth")
    sharp = vote_ancestry(loaded, fitted_dir, "synth")
    assert plain.fitted_from == "default" and plain.temperature == 1.0
    assert sharp.fitted_from == "panel" and sharp.temperature == 0.5
    assert sharp.fitted_basis == "a test's made-up number"
    assert sharp.probabilities[sharp.estimate] >= plain.probabilities[plain.estimate]
    assert vote_ancestry(loaded, fitted_dir, "synth", temperature=1.0).fitted_from == "caller"


def test_the_vote_is_deterministic(vote_panel, tmp_path: Path) -> None:
    panel_dir, sites, freqs = vote_panel
    loaded = with_absence(_loaded(tmp_path, sites, person(freqs, "EAS", seed=18), "again.vcf"), "reference")
    first = vote_ancestry(loaded, panel_dir, "synth")
    assert first.model_dump() == vote_ancestry(loaded, panel_dir, "synth").model_dump()


def test_the_counted_vote_is_untouched_by_the_weighted_one(vote_panel, tmp_path: Path) -> None:
    """`infer_ancestry` answers as it did: its method token, and none of RM396's fields filled."""
    panel_dir, sites, freqs = vote_panel
    loaded = with_absence(_loaded(tmp_path, sites, person(freqs, "AFR", seed=19), "knn.vcf"), "reference")
    old = infer_ancestry(loaded, panel_dir, "synth", resolution="population")
    assert old.method == "pca_knn"
    for field in ("n_axes_read", "centroid_distance", "centroid_distance_limit", "fits_a_group", "fits_reason", "temperature", "fitted_from", "fitted_basis"):
        assert getattr(old, field) is None, field


def test_a_facet_without_an_assembly_is_unknown(vote_panel, tmp_path: Path) -> None:
    panel_dir, sites, freqs = vote_panel
    loaded = _loaded(tmp_path, sites, person(freqs, "AFR", seed=20), "nobuild.vcf", contigs=False)
    assert vote_ancestry(loaded, panel_dir, "synth").reason == "assembly_unknown"
    assert vote_ancestry(loaded, tmp_path / "nowhere", "synth").reason == "panel_missing"


def test_the_vote_counts_silence_by_the_one_shared_rule(vote_panel, tmp_path: Path) -> None:
    """A row that states another REF is not silence (RM405 beside RM404).

    The facet below has a row at every panel site, so nothing about it is unexplained: three sites in
    four are spelled against a two-base reference and are `panel_ref_mismatch`, and at the rest the person
    carries `alt`, which is what a list of variants looks like. `SiteDosages.n_silent` is therefore 0 and
    the `carriers_only` check does not apply — the same reading `infer_ancestry` makes on the same file.
    """
    panel_dir, sites, freqs = vote_panel
    dosage = person(freqs, "EUR", seed=21)
    other = {"A": "C", "C": "A", "G": "T", "T": "G"}
    mismatch = np.random.default_rng(7).random(sites.height) < 0.75
    written = sites.with_columns(
        pl.Series("ref", [r + other[r] if m else r for r, m in zip(sites["ref"].to_list(), mismatch.tolist(), strict=True)])
    )
    loaded = with_absence(
        _loaded(tmp_path, written, np.where(mismatch, dosage, np.maximum(dosage, 1)), "another_ref.vcf"), "reference"
    )
    model = load_pca_panel(panel_dir, "synth", "GRCh37")
    counts = site_dosages(loaded, facet_of(loaded, None), model.sites)
    assert counts.n_panel_ref_mismatch > 0, "the file must reach the RM405 rule for this to say anything"
    assert counts.n_silent == 0, "every panel site has a row, so none of them is silent"

    answer = vote_ancestry(loaded, panel_dir, "synth")
    assert answer.reason != "carriers_only", answer.detail
    assert infer_ancestry(loaded, panel_dir, "synth").reason != "carriers_only"
