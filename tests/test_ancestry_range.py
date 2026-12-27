"""Whether a placed person lies within the range of the panel's own people of the group named (RM363, D11).

Synthetic panels from `test_ancestry`: three populations, each redrawing a third of the sites. A panel built
without one of them must flag that population's people as beyond its range while still naming a group, and
must not flag the people of a population it holds. Each person is drawn from a population's frequencies, not
from the panel's factors, written as a VCF and read through `load`.
"""

from pathlib import Path

import polars as pl
import pytest

np = pytest.importorskip("numpy")

import just_vcf.ancestry.pca as pca_module  # noqa: E402
from just_vcf import load  # noqa: E402
from just_vcf.ancestry import (  # noqa: E402
    DEFAULT_DISTANCE_CUT,
    MIN_DISTANCE_REFERENCES,
    WITHIN_PANEL_REASONS,
    AncestryEstimate,
    build_pca_panel,
    consensus,
    infer_ancestry,
    load_pca_panel,
)
from just_vcf.ancestry.consensus import within_all  # noqa: E402
from just_vcf.ancestry.pca import drawn_dosage, neighbour_distance, project_dosage, project_people  # noqa: E402
from test_ancestry import SEED, person, synthetic_panel, write_vcf  # noqa: E402

PEOPLE = 8
"""People drawn per population for each check."""

CUT = 1.2
"""The cut these synthetic panels are checked at, between the ratios their held groups' people reach (0.6 to 0.8) and
the missing group's (1.4 and more). The library's default is set on real held-out people (docs/ANCESTRY_PANELS.md),
whose spread is another; these tests check the rule, not that number."""


@pytest.fixture(scope="module")
def panels(tmp_path_factory: pytest.TempPathFactory) -> tuple[Path, pl.DataFrame, dict[str, np.ndarray]]:
    """`all3` holds the three populations; `no_eas` the same reference samples without EAS's."""
    panel_dir = tmp_path_factory.mktemp("range-panels")
    sites, freqs, genotypes, labels = synthetic_panel(SEED)
    build_pca_panel(genotypes, sites, labels, panel="all3", assembly="GRCh37", panel_dir=panel_dir)
    held = (labels["superpop"] != "EAS").to_numpy()
    build_pca_panel(genotypes[:, held], sites, labels.filter(pl.Series(held)), panel="no_eas", assembly="GRCh37", panel_dir=panel_dir)
    return panel_dir, sites, freqs


def _place(panels, tmp_path: Path, group: str, seed: int, panel: str, **options) -> AncestryEstimate:
    panel_dir, sites, freqs = panels
    loaded = load(write_vcf(tmp_path / f"{group}{seed}.vcf", sites, person(freqs, group, seed)))
    return infer_ancestry(loaded, panel_dir, panel, jackknife=False, **{"distance_cut": CUT, **options})


def test_a_group_the_panel_lacks_is_flagged_and_its_held_groups_are_not(panels, tmp_path: Path) -> None:
    """EAS people on `no_eas` are still given a group, and are beyond its range; AFR and EUR people on it, and
    EAS people on `all3`, are within. The control is the EAS people themselves: on the panel that holds them
    they pass, so the flag answers the panel's lack, not the person."""
    held = []
    for group in ("AFR", "EUR"):
        placed = [_place(panels, tmp_path, group, 100 + i, "no_eas") for i in range(PEOPLE)]
        assert all(e.estimate == group and e.within_panel is True for e in placed), [(e.estimate, e.neighbour_distance_ratio) for e in placed]
        held += placed
    missing = [_place(panels, tmp_path, "EAS", 200 + i, "no_eas") for i in range(PEOPLE)]
    assert all(e.estimate in {"AFR", "EUR"} for e in missing)
    assert all(e.within_panel is False and e.within_panel_reason is None for e in missing), [e.neighbour_distance_ratio for e in missing]
    # The rank says the same as the ratio: every missing person sits farther out among the group's people than any held one.
    assert min(e.neighbour_distance_rank for e in missing) > max(e.neighbour_distance_rank for e in held), (
        [e.neighbour_distance_rank for e in missing],
        [e.neighbour_distance_rank for e in held],
    )
    on_their_panel = [_place(panels, tmp_path, "EAS", 200 + i, "all3") for i in range(PEOPLE)]
    assert all(e.estimate == "EAS" and e.within_panel is True for e in on_their_panel)
    assert all(e.n_distance_references == 20 for e in missing + on_their_panel)


PREVIOUS_DEFAULT_CUT = 1.5
"""`DEFAULT_DISTANCE_CUT` until RM348 moved it to 1.3 on 50 held-out people (docs/ANCESTRY_PANELS.md)."""
BETWEEN_THE_CUTS = (611, 615)
"""EAS people (their `person` seeds) whom `no_eas` places at a ratio between the default and the previous cut, 1.42
and 1.40, with every site read."""


def test_the_default_cut_flags_people_the_old_one_let_through(panels, tmp_path: Path) -> None:
    """RM348: `infer_ancestry` with no `distance_cut` applies `DEFAULT_DISTANCE_CUT`. Two EAS people on `no_eas`, whose
    group it lacks, lie between it and the previous default: flagged now, where 1.5 let them through. The control:
    AFR and EUR people on the same panel stay within it at the default, so the lower cut does not flag a held group."""
    panel_dir, sites, freqs = panels
    assert DEFAULT_DISTANCE_CUT < PREVIOUS_DEFAULT_CUT
    for seed in BETWEEN_THE_CUTS:
        loaded = load(write_vcf(tmp_path / f"EAS{seed}.vcf", sites, person(freqs, "EAS", seed)))
        result = infer_ancestry(loaded, panel_dir, "no_eas", jackknife=False)
        assert DEFAULT_DISTANCE_CUT < result.neighbour_distance_ratio <= PREVIOUS_DEFAULT_CUT, (seed, result.neighbour_distance_ratio)
        assert result.within_panel is False and result.estimate in {"AFR", "EUR"}
        old = infer_ancestry(loaded, panel_dir, "no_eas", jackknife=False, distance_cut=PREVIOUS_DEFAULT_CUT)
        assert old.within_panel is True and old.neighbour_distance_ratio == result.neighbour_distance_ratio
    for group in ("AFR", "EUR"):
        for seed in range(700, 700 + PEOPLE):
            loaded = load(write_vcf(tmp_path / f"{group}{seed}.vcf", sites, person(freqs, group, seed)))
            result = infer_ancestry(loaded, panel_dir, "no_eas", jackknife=False)
            assert result.within_panel is True and result.estimate == group, (group, seed, result.neighbour_distance_ratio)


@pytest.mark.parametrize("share", [0.5, 0.3])
def test_the_comparison_is_made_at_the_facet_s_coverage(panels, tmp_path: Path, share: float) -> None:
    """A facet that read a share of the panel's sites is compared with the group's people projected on those
    same sites: a held person stays within and a missing one beyond, though every distance grows as sites go."""
    panel_dir, sites, freqs = panels
    rng = np.random.default_rng(SEED + int(share * 100))
    for group, panel, expected in (("EUR", "no_eas", True), ("EAS", "no_eas", False), ("EAS", "all3", True)):
        for i in range(PEOPLE // 2):
            read = np.sort(rng.choice(sites.height, int(share * sites.height), replace=False))
            dosage = person(panels[2], group, 400 + i)
            loaded = load(write_vcf(tmp_path / f"{group}{panel}{i}.vcf", sites[read], dosage[read]))
            result = infer_ancestry(loaded, panel_dir, panel, jackknife=False, coverage_floor=0.1, distance_cut=CUT)
            assert result.coverage == pytest.approx(read.size / sites.height)
            assert result.within_panel is expected, (group, panel, share, result.neighbour_distance_ratio)


def test_the_group_s_own_people_are_projected_on_the_facet_s_sites(panels) -> None:
    """`project_people` is `project_dosage` of each person with the unread sites at the missing mark."""
    panel_dir, sites, _ = panels
    model = load_pca_panel(panel_dir, "all3", "GRCh37")
    keep = np.random.default_rng(1).random(sites.height) < 0.4
    people = [drawn_dosage(model.pca, i) for i in (0, 7, 151)]
    for placed, dosage in zip(project_people(model.pca, people, keep), people, strict=True):
        assert placed == pytest.approx(project_dosage(model.pca, np.where(keep, dosage, pca_module.DEFAULT_MISSING)), abs=1e-9)
    assert np.array_equal(drawn_dosage(model.pca, 7), people[1])


def test_within_panel_is_unknown_where_the_group_is_too_small(panels, tmp_path: Path) -> None:
    """A leading group of fewer reference samples than `MIN_DISTANCE_REFERENCES` cannot say where its own people
    sit: the distance is given, the flag is None with its reason, and the group is still named."""
    panel_dir, sites, freqs = panels
    _, _, genotypes, labels = synthetic_panel(SEED)
    small = MIN_DISTANCE_REFERENCES - 1
    eas = np.flatnonzero((labels["superpop"] == "EAS").to_numpy())[:small]
    others = np.flatnonzero((labels["superpop"] != "EAS").to_numpy())
    columns = np.concatenate([others, eas])
    build_pca_panel(genotypes[:, columns], sites, labels[columns], panel="few_eas", assembly="GRCh37", panel_dir=panel_dir, knn_k=5)
    result = _place(panels, tmp_path, "EAS", 500, "few_eas")
    assert result.estimate == "EAS"
    assert result.within_panel is None and result.within_panel_reason == "too_few_group_samples"
    assert result.neighbour_distance is not None and result.neighbour_distance_ratio is None and result.n_distance_references is None
    held = _place(panels, tmp_path, "EUR", 501, "few_eas")
    assert held.estimate == "EUR" and held.within_panel is True


def test_the_check_can_be_skipped_and_repeats_exactly(panels, tmp_path: Path) -> None:
    skipped = _place(panels, tmp_path, "EAS", 600, "no_eas", check_range=False)
    assert skipped.within_panel is None and skipped.within_panel_reason == "not_requested"
    checked = _place(panels, tmp_path, "EAS", 600, "no_eas")
    assert skipped.neighbour_distance == checked.neighbour_distance and skipped.neighbour_distance_ratio is None
    assert checked == _place(panels, tmp_path, "EAS", 600, "no_eas")
    loose = _place(panels, tmp_path, "EAS", 600, "no_eas", distance_cut=checked.neighbour_distance_ratio)
    assert loose.within_panel is True and loose.neighbour_distance_ratio == checked.neighbour_distance_ratio


def test_a_within_panel_reason_stands_only_where_the_flag_is_unknown() -> None:
    answered = {"method": "pca_knn", "panel": "p", "estimate": "EUR"}
    with pytest.raises(ValueError, match="cannot sit beside"):
        AncestryEstimate(**answered, within_panel=True, within_panel_reason="not_requested")
    with pytest.raises(ValueError, match="cannot sit beside"):
        AncestryEstimate(method="pca_knn", panel="p", reason="too_few_sites", within_panel_reason="not_requested")
    with pytest.raises(ValueError, match="says nothing of the panel's range"):
        AncestryEstimate(method="pca_knn", panel="p", reason="too_few_sites", within_panel=False)
    with pytest.raises(ValueError, match="unknown within-panel reason"):
        AncestryEstimate(**answered, within_panel_reason="tired")
    assert {"not_requested", "too_few_group_samples"} == WITHIN_PANEL_REASONS


@pytest.mark.parametrize(
    ("flags", "expected"),
    [
        ([], None),
        ([True], True),
        ([True, True], True),
        ([True, None], None),
        ([None, None], None),
        ([True, False], False),
        ([None, False], False),
        ([False], False),
    ],
)
def test_within_all_is_kleene_and(flags: list, expected: bool | None) -> None:
    assert within_all(flags) is expected


def _knn(panel: str, dist: dict[str, float], within: bool | None) -> AncestryEstimate:
    return AncestryEstimate(method="pca_knn", panel=panel, estimate=max(dist, key=dist.get), probabilities=dist, within_panel=within)


def test_consensus_sets_a_far_placement_aside_where_another_is_not_far() -> None:
    """A far placement is no full evidence: beside an estimate within its range its readings are set aside, in
    view. Beside one that cannot say, or alone, it answers and the consensus is not within (unknown, or far)."""
    far = _knn("narrow", {"AMR": 0.95, "EUR": 0.05}, False)
    near = _knn("wide", {"EUR": 0.8, "SAS": 0.2}, True)
    unknown = AncestryEstimate(method="prive_qp", panel="prive", estimate="Italy", proportions={"Italy": 0.7, "Pakistan": 0.3})

    both = consensus([far, near])
    assert both.estimate == "EUR" and both.within_panel is True
    (witness,) = both.witnesses
    assert [(r.panel, r.within_panel) for r in witness.set_aside] == [("narrow", False)]
    assert [(r.panel, r.within_panel) for r in witness.readings] == [("wide", True)]
    assert both.probabilities == pytest.approx({"AFR": 0.0, "AMR": 0.0, "EAS": 0.0, "EUR": 0.8, "SAS": 0.2})

    beside_unknown = consensus([far, unknown])
    assert beside_unknown.within_panel is False and beside_unknown.witnesses[0].set_aside == ()
    assert {r.panel for r in beside_unknown.witnesses[0].readings} == {"narrow", "prive"}

    alone = consensus([far])
    assert alone.estimate == "AMR" and alone.within_panel is False and alone.witnesses[0].set_aside == ()

    two_far = consensus([far, _knn("wide", {"EUR": 0.6, "AMR": 0.4}, False)])
    assert two_far.within_panel is False and two_far.witnesses[0].set_aside == ()

    within = consensus([near, _knn("other", {"EUR": 1.0}, True)])
    assert within.within_panel is True


def test_a_far_placement_that_folds_onto_nothing_sets_nothing_aside() -> None:
    """Only an estimate that gives a reading can stand in for a far one: a near placement on a group that
    folds onto no continental group (a Middle Eastern group) leaves the far one to answer."""
    far = _knn("narrow", {"AMR": 0.95, "EUR": 0.05}, False)
    middle_east = _knn("wide", {"MID": 1.0}, True)
    fused = consensus([far, middle_east])
    assert fused.estimate == "AMR" and fused.within_panel is False
    (witness,) = fused.witnesses
    assert witness.set_aside == () and [r.panel for r in witness.left_out] == ["wide"]
