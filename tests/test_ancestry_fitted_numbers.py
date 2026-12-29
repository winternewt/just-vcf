"""Numbers a panel states as fitted: written after the panel exists, read back, and used (RM396 item 2).

`scripts/ancestry_calibrate.py` measures a temperature, a prior weight and a distance cut on people held out
of a panel, which can only happen once the panel is built, so `restate_fitted` puts them into the panel's own
file afterwards. What these tests pin is what that changes and what it must not.

The dividing line is algebra, not a number read off a result. A temperature divides scores that are already
fixed, and dividing by a positive number leaves their order alone, so the probabilities move and the name
ranked first does not. A prior weight is not of that kind: it goes into the likelihood itself, so the scores
move and the ranking may move with them — and the test says so by showing the scores differ, which is the
reason the "unless it should" in RM396's question is a real one.
"""

import json
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("threadpoolctl")

import numpy  # noqa: E402
import polars as pl  # noqa: E402

from just_vcf.ancestry import (  # noqa: E402
    DEFAULT_PRIOR_ALLELES,
    FREQUENCY_METHOD,
    VOTE_METHOD,
    AncestryPanel,
    FittedNumbers,
    PanelRefused,
    classify_frequency,
    consensus,
    load_panel,
    load_pca_panel,
    panel_files,
    restate_fitted,
    restate_pca_fitted,
    vote_ancestry,
)
from just_vcf.ancestry.pca import build_pca_panel, panel_paths  # noqa: E402
from just_vcf.loading import load  # noqa: E402

from test_ancestry import SEED, person, synthetic_panel, with_absence, write_vcf  # noqa: E402
from test_ancestry_frequency import ASSEMBLY, Made  # noqa: E402

pytestmark = pytest.mark.filterwarnings("ignore::DeprecationWarning")

BASIS = "measured by a test, on nobody"


@pytest.fixture(scope="module")
def pca_panel(tmp_path_factory: pytest.TempPathFactory) -> tuple[Path, pl.DataFrame, dict]:
    """A reference-PCA panel with no fitted numbers at all, and the frequencies its people came from."""
    panel_dir = tmp_path_factory.mktemp("fitted_pca")
    sites, freqs, genotypes, labels = synthetic_panel(SEED)
    built = build_pca_panel(genotypes, sites, labels, panel="synth", assembly="GRCh37", panel_dir=panel_dir)
    assert built.loo_accuracy >= 0.95, "the panel must separate its populations before anything is read on it"
    assert load_pca_panel(panel_dir, "synth", "GRCh37").fitted == ()
    return panel_dir, sites, freqs


def _copy(source: Path, into: Path, paths: dict[str, Path]) -> Path:
    into.mkdir(parents=True, exist_ok=True)
    for path in paths.values():
        (into / path.name).write_bytes((source / path.name).read_bytes())
    return into


@pytest.fixture
def stated_pca(pca_panel, tmp_path: Path) -> Path:
    """The same panel, copied, so a test may restate its fitted numbers without touching the shared one."""
    panel_dir, _, _ = pca_panel
    return _copy(panel_dir, tmp_path / "stated", panel_paths(panel_dir, "synth", "GRCh37"))


@pytest.fixture
def voter(pca_panel, tmp_path: Path):
    panel_dir, sites, freqs = pca_panel
    path = write_vcf(tmp_path / "voter.vcf", sites, person(freqs, "EUR", seed=396))
    return with_absence(load(path), "reference")


@pytest.mark.parametrize("temperature", [0.2, 0.5, 2.0, 5.0])
def test_a_temperature_the_panel_states_moves_the_probabilities_and_not_the_ranking(
    pca_panel, stated_pca: Path, voter, temperature: float
) -> None:
    panel_dir, _, _ = pca_panel
    restate_pca_fitted(
        stated_pca,
        "synth",
        "GRCh37",
        [FittedNumbers(method=VOTE_METHOD, parameters={"temperature": temperature}, basis=BASIS)],
    )
    plain = vote_ancestry(voter, panel_dir, "synth")
    stated = vote_ancestry(voter, stated_pca, "synth")

    assert plain.fitted_from == "default" and plain.temperature == 1.0
    assert stated.fitted_from == "panel" and stated.temperature == temperature
    assert stated.fitted_basis == BASIS
    order = sorted(plain.probabilities, key=lambda label: (-plain.probabilities[label], label))
    assert sorted(stated.probabilities, key=lambda label: (-stated.probabilities[label], label)) == order
    assert stated.estimate == plain.estimate
    # The control: a temperature that changed nothing would pass every line above.
    assert any(abs(stated.probabilities[label] - plain.probabilities[label]) > 1e-6 for label in order)
    leading = stated.probabilities[stated.estimate] - plain.probabilities[plain.estimate]
    assert leading > 0 if temperature < 1.0 else leading < 0


def test_restating_replaces_the_numbers_and_leaves_the_rest_of_the_panel_alone(stated_pca: Path) -> None:
    paths = panel_paths(stated_pca, "synth", "GRCh37")
    before = {name: paths[name].read_bytes() for name in ("sites", "refpcs")}
    meta = json.loads(paths["meta"].read_text())

    restate_pca_fitted(
        stated_pca, "synth", "GRCh37", [FittedNumbers(method=VOTE_METHOD, parameters={"temperature": 0.5}, basis=BASIS)]
    )
    second = restate_pca_fitted(
        stated_pca,
        "synth",
        "GRCh37",
        [FittedNumbers(method="pca_knn", parameters={"distance_cut": 1.3}, basis=BASIS)],
    )
    assert [numbers.method for numbers in second.fitted] == ["pca_knn"], "restating replaces, it does not add"
    assert second.fitted_for(VOTE_METHOD) is None
    for name, bytes_before in before.items():
        assert paths[name].read_bytes() == bytes_before, f"{name} was rewritten"
    after = json.loads(paths["meta"].read_text())
    assert {k: v for k, v in after.items() if k != "fitted"} == {k: v for k, v in meta.items() if k != "fitted"}


@pytest.fixture(scope="module")
def made_counts() -> Made:
    return Made()


@pytest.fixture
def counts_panel(made_counts: Made, tmp_path: Path) -> AncestryPanel:
    return made_counts.panel(tmp_path / "counts")


def _classified(made: Made, panel: AncestryPanel, tmp_path: Path, name: str, **given):
    path = made.vcf(tmp_path / name, made.person("ireland", seed=3961), assembly=ASSEMBLY)
    return classify_frequency(load(path), panel, **given)


def test_a_counts_panel_states_its_temperature_and_prior_and_the_classifier_reads_both(
    made_counts: Made, counts_panel: AncestryPanel, tmp_path: Path
) -> None:
    plain = _classified(made_counts, counts_panel, tmp_path, "plain.vcf")
    assert plain.fitted_from == "default" and plain.temperature_fitted is False

    stated = restate_fitted(
        tmp_path / "counts",
        counts_panel.metadata.panel,
        ASSEMBLY,
        [
            FittedNumbers(
                method=FREQUENCY_METHOD, parameters={"temperature": 12.0, "prior_alleles": 300.0}, basis=BASIS
            )
        ],
    )
    answer = _classified(made_counts, stated, tmp_path, "stated.vcf")
    assert answer.fitted_from == "panel" and answer.temperature_fitted is True
    assert (answer.temperature, answer.prior_alleles) == (12.0, 300.0)
    assert answer.fitted_basis == BASIS
    assert answer.estimate == "ireland", "the person was drawn from ireland's own frequencies"


def test_the_stated_temperature_leaves_the_log_likelihoods_and_the_order_alone_where_the_prior_does_not(
    made_counts: Made, counts_panel: AncestryPanel, tmp_path: Path
) -> None:
    """A temperature divides fixed scores; a prior weight is inside the likelihood that makes them."""
    warm = _classified(made_counts, counts_panel, tmp_path, "warm.vcf", temperature=50.0)
    cool = _classified(made_counts, counts_panel, tmp_path, "cool.vcf", temperature=1.0)
    assert warm.log_likelihoods == cool.log_likelihoods
    ranked = sorted(cool.probabilities, key=lambda g: (-cool.probabilities[g], g))
    assert sorted(warm.probabilities, key=lambda g: (-warm.probabilities[g], g)) == ranked
    assert any(abs(warm.probabilities[g] - cool.probabilities[g]) > 1e-6 for g in ranked)

    light = _classified(made_counts, counts_panel, tmp_path, "light.vcf", prior_alleles=2.0)
    heavy = _classified(made_counts, counts_panel, tmp_path, "heavy.vcf", prior_alleles=1600.0)
    moved = [abs(light.log_likelihoods[g] - heavy.log_likelihoods[g]) for g in light.log_likelihoods]
    assert min(moved) > 1.0, "the prior weight moves the scores themselves, so it may move the ranking too"


def test_restating_a_counts_panel_keeps_its_hashes_its_tables_and_its_parameters(
    counts_panel: AncestryPanel, tmp_path: Path
) -> None:
    paths = panel_files(tmp_path / "counts", counts_panel.metadata.panel, ASSEMBLY)
    sites_before = paths["sites"].read_bytes()
    again = restate_fitted(
        tmp_path / "counts",
        counts_panel.metadata.panel,
        ASSEMBLY,
        [FittedNumbers(method=FREQUENCY_METHOD, parameters={"temperature": 2.0}, basis=BASIS)],
    )
    # load_panel checks every hash, so that it read at all says the metadata still describes its tables.
    assert paths["sites"].read_bytes() == sites_before
    assert again.metadata.sites == counts_panel.metadata.sites
    assert again.metadata.parameters == counts_panel.metadata.parameters
    assert again.metadata.ref_collection == counts_panel.metadata.ref_collection
    assert again.metadata.groups == counts_panel.metadata.groups
    assert again.metadata.content_sha256 != counts_panel.metadata.content_sha256, "the fitted numbers are hashed too"
    assert again.table.equals(counts_panel.table)
    assert numpy.array_equal(again.counts().ac, counts_panel.counts().ac)


def test_restating_a_panel_changed_after_it_was_written_is_refused_and_writes_nothing(
    counts_panel: AncestryPanel, tmp_path: Path
) -> None:
    name = counts_panel.metadata.panel
    paths = panel_files(tmp_path / "counts", name, ASSEMBLY)
    good = {key: paths[key].read_bytes() for key in ("metadata", "sites")}
    numbers = [FittedNumbers(method=FREQUENCY_METHOD, parameters={"temperature": 2.0}, basis=BASIS)]

    edited = json.loads(good["metadata"])
    edited["version"] = edited["version"] + ".edited"
    paths["metadata"].write_text(json.dumps(edited))
    before = paths["metadata"].read_bytes()
    with pytest.raises(PanelRefused, match="metadata_hash_mismatch"):
        restate_fitted(tmp_path / "counts", name, ASSEMBLY, numbers)
    assert paths["metadata"].read_bytes() == before

    paths["metadata"].write_bytes(good["metadata"])
    table = pl.read_parquet(paths["sites"])
    count = next(column for column in table.columns if column.startswith("ac_"))
    table.with_columns(pl.lit(0).cast(table.schema[count]).alias(count)).write_parquet(paths["sites"])
    with pytest.raises(PanelRefused, match="table_hash_mismatch"):
        restate_fitted(tmp_path / "counts", name, ASSEMBLY, numbers)
    assert paths["metadata"].read_bytes() == good["metadata"]


def test_one_method_stated_twice_is_refused_by_a_pca_panel_too(stated_pca: Path) -> None:
    meta = panel_paths(stated_pca, "synth", "GRCh37")["meta"]
    before = meta.read_bytes()
    twice = [FittedNumbers(method=VOTE_METHOD, parameters={"temperature": t}, basis=BASIS) for t in (0.5, 3.0)]
    with pytest.raises(ValueError, match="two entries share one fitted method"):
        restate_pca_fitted(stated_pca, "synth", "GRCh37", twice)
    assert meta.read_bytes() == before


def test_the_panel_s_vote_numbers_are_read_only_at_the_settings_they_were_fitted_at(stated_pca: Path, voter) -> None:
    fitted = FittedNumbers(method=VOTE_METHOD, parameters={"temperature": 0.5, "distance_limit": 1000.0}, basis=BASIS)
    panel = restate_pca_fitted(stated_pca, "synth", "GRCh37", [fitted])
    assert vote_ancestry(voter, stated_pca, "synth").fits_a_group is True
    same = vote_ancestry(voter, stated_pca, "synth", knn_k=panel.knn_k)
    assert same.fitted_from == "panel", "naming the panel's own setting is no other setting"
    for other in ({"dim": 2}, {"resolution": "superpop"}, {"knn_k": panel.knn_k - 1}):
        answer = vote_ancestry(voter, stated_pca, "synth", **other)
        assert (answer.fitted_from, answer.temperature, answer.fitted_basis) == ("default", 1.0, None), other
        assert answer.fits_a_group is None and answer.fits_reason == "no_distance_limit"
    stated = vote_ancestry(voter, stated_pca, "synth", dim=2, distance_limit=1000.0)
    assert stated.fits_a_group is True and stated.fitted_from == "caller"


def test_a_consensus_reads_the_vote_s_own_far_test(pca_panel, voter) -> None:
    """The vote's `fits_a_group` stands where the counted vote's `within_panel` does (RM363)."""
    panel_dir, _, _ = pca_panel
    near = vote_ancestry(voter, panel_dir, "synth", distance_limit=1000.0)
    far = vote_ancestry(voter, panel_dir, "synth", distance_limit=1e-9)
    assert (near.fits_a_group, far.fits_a_group) == (True, False)
    assert consensus([near]).within_panel is True
    assert consensus([far]).within_panel is False
    assert consensus([vote_ancestry(voter, panel_dir, "synth")]).within_panel is None
    both = consensus([near, far])
    assert both.within_panel is True
    assert [len(w.set_aside) for w in both.witnesses] == [1]
