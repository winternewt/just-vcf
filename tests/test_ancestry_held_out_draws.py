"""The held-out script's random sites removed are each person's own (RM390).

`scripts/ancestry_held_out.py range` and `curve` remove a share of the panel's sites at random from each person read.
Until RM390 the draws were handed out by the person's place in the roster, so reading one more person redrew everyone
whose IID sorts after theirs and the tables in docs/ANCESTRY_PANELS.md moved with no change to the code. Each draw is
now keyed by the seed and the IID. Checked through `range` itself on a synthetic panel, so a caller still wired by
position fails too: a person's ratio and sites read with sites removed stay the same whoever else is read.
"""

from pathlib import Path

import polars as pl
import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("threadpoolctl")

import ancestry_aadr_held_out  # noqa: E402
import ancestry_held_out  # noqa: E402
from just_vcf.ancestry import build_pca_panel, load_pca_panel  # noqa: E402
from just_vcf.ancestry.pca import drawn_dosage  # noqa: E402
from test_ancestry import SEED, synthetic_panel  # noqa: E402

PANEL = "all3"
LEVEL = 0.6
TARGET = "m_target"
"""The person followed across rosters; the others' IIDs sort before it (`a_first`), after it (`z_last`) or between."""


@pytest.fixture(scope="module")
def panel(tmp_path_factory: pytest.TempPathFactory) -> tuple[Path, dict[str, np.ndarray]]:
    """A synthetic three-population panel and a dosage per IID, each drawn from one of its reference samples."""
    panel_dir = tmp_path_factory.mktemp("held-out-panel")
    sites, _, genotypes, labels = synthetic_panel(SEED)
    build_pca_panel(genotypes, sites, labels, panel=PANEL, assembly="GRCh37", panel_dir=panel_dir)
    pca = load_pca_panel(panel_dir, PANEL, "GRCh37").pca
    names = ("a_first", "f_between", TARGET, "t_twin", "z_last")
    dosages = {name: drawn_dosage(pca, 10 * n) for n, name in enumerate(names)}
    # `t_twin` carries the target's genotypes exactly, so only the draw can tell the two apart.
    dosages["t_twin"] = dosages[TARGET].copy()
    return panel_dir, dosages


def _range(panel, tmp_path: Path, roster: list[str], seed: int = ancestry_held_out.SEED) -> pl.DataFrame:
    """`range` run on a held-out directory holding `roster` alone, at `LEVEL` removed: its rows by IID."""
    panel_dir, dosages = panel
    out = tmp_path / "-".join(roster) / str(seed)
    (out / PANEL).mkdir(parents=True)
    for iid in roster:
        np.save(out / PANEL / f"{iid}.npy", dosages[iid].astype(np.float32))
    pl.DataFrame({"iid": roster, "population": "synthetic", "superpop": "synthetic"}).write_csv(out / "read.0.tsv", separator="\t")
    ancestry_held_out.range_(panel_dir, PANEL, out, assembly="GRCh37", levels=str(LEVEL), seed=seed)
    return pl.read_csv(out / PANEL / "range.tsv", separator="\t").sort("iid")


def _target(frame: pl.DataFrame) -> tuple[int, float]:
    row = frame.filter(pl.col("iid") == TARGET)
    return row["sites_read"].item(), row["ratio"].item()


def test_a_persons_draw_does_not_move_when_others_are_read(panel, tmp_path: Path) -> None:
    """The target's sites read and ratio are the same alone, beside people sorting after it, and with people added
    before it or removed from before it. Adding someone whose IID sorts last changed nobody under the position-keyed
    draw, so the rosters that matter here put someone first."""
    alone = _target(_range(panel, tmp_path, [TARGET]))
    assert alone[0] < len(panel[1][TARGET]), "the draw removed no site; the comparison would hold trivially"
    for roster in ([TARGET, "z_last"], ["a_first", TARGET], ["a_first", "f_between", TARGET, "z_last"], ["f_between", TARGET]):
        assert _target(_range(panel, tmp_path, roster)) == alone, roster


def test_each_person_and_seed_draws_their_own_sites(panel, tmp_path: Path) -> None:
    """The control for the test above: a draw keyed on the seed alone would also stay put across rosters. Two people
    with the same genotypes read different sites, and another seed gives the target another draw."""
    frame = _range(panel, tmp_path, [TARGET, "t_twin"])
    twin = frame.filter(pl.col("iid") == "t_twin")
    assert (twin["sites_read"].item(), twin["ratio"].item()) != _target(frame)
    assert _target(_range(panel, tmp_path, [TARGET], seed=1)) != _target(frame)


def test_curve_and_range_share_one_draw_per_iid() -> None:
    """`curve` takes its draws from the same `_masks` call as `range`: a person's numbers are the same whatever the
    roster around them, and two IIDs, or one IID under two seeds, get different numbers."""
    n_sites, seed = 1_000, ancestry_held_out.SEED
    alone = ancestry_held_out._masks(n_sites, [TARGET], seed)[0]
    for roster in (["a_first", TARGET], ["a_first", "f_between", TARGET, "z_last"], [TARGET, "z_last"]):
        assert np.array_equal(ancestry_held_out._masks(n_sites, roster, seed)[roster.index(TARGET)], alone), roster
    assert not np.array_equal(ancestry_held_out._masks(n_sites, ["t_twin"], seed)[0], alone)
    assert not np.array_equal(ancestry_held_out._masks(n_sites, [TARGET], 1)[0], alone)


def _placed(panel, roster: list[str], seed: int = ancestry_aadr_held_out.SEED) -> dict[str, dict]:
    """The AADR script's rows at `LEVEL` for `roster`, in that order, by IID; `mark` is a column carried along."""
    panel_dir, dosages = panel
    model = load_pca_panel(panel_dir, PANEL, "GRCh37")
    people = pl.DataFrame({"iid": roster, "mark": [f"of {iid}" for iid in roster]})
    frame = ancestry_aadr_held_out.place(model, people, np.column_stack([dosages[iid] for iid in roster]), [LEVEL], seed)
    return {row["iid"]: row for row in frame.iter_rows(named=True)}


def test_the_aadr_scripts_draws_do_not_move_when_the_roster_is_shuffled(panel) -> None:
    """Every person's whole row (sites read, vote, ratio and the columns carried along) is the same in every order of
    the roster and with people left out of it."""
    roster = sorted(panel[1])
    ordered = _placed(panel, roster)
    assert all(row["sites_read"] < len(panel[1][iid]) and row["mark"] == f"of {iid}" for iid, row in ordered.items())
    orders = [roster[::-1], *(np.random.default_rng(seed).permutation(roster).tolist() for seed in range(3))]
    assert any(order != roster for order in orders)
    for order in orders:
        assert _placed(panel, order) == ordered, order
    assert _placed(panel, [TARGET, "a_first"]) == {iid: ordered[iid] for iid in (TARGET, "a_first")}


def test_the_aadr_script_draws_each_person_and_seed_their_own_sites(panel) -> None:
    """The control: two people of the same genotypes read different sites, and another seed redraws the target. A
    draw keyed on the seed alone would pass the test above."""
    placed = _placed(panel, [TARGET, "t_twin"])
    read = lambda row: (row["sites_read"], row["ratio"])  # noqa: E731
    assert read(placed["t_twin"]) != read(placed[TARGET])
    assert read(_placed(panel, [TARGET], seed=1)[TARGET]) != read(placed[TARGET])
