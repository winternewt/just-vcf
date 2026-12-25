"""Gate C2's scoring (scripts/imputation_phasing_gate.py) on synthetic people whose phase, and whose planted switch errors, are known.

Nothing here runs an engine. A synthetic run is written from the truth with a switch planted at chosen joins, so every
expected count comes from what was planted. The rule's parts each have a control that must come out the other way.
"""

import gzip
import importlib.util
import itertools
import json
import math
import os
import random
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import polars as pl
import pytest
from imputation_fixtures import FIRST_POS, StubEngine, make_panel
from test_imputation_phase import facet_of, person_rows
from typer.testing import CliRunner

from just_vcf import load
from just_vcf.bgzf import BgzfWriter
from just_vcf.cache import cache_dir
from just_vcf.imputation import phase
from just_vcf.imputation.contract import JOIN_CALIBRATION, JOINS, PANEL_PEOPLE, PHASE_SITES, ContigState, UnphasedReason

_PATH = Path(__file__).resolve().parent.parent / "scripts" / "imputation_phasing_gate.py"
_spec = importlib.util.spec_from_file_location("imputation_phasing_gate", _PATH)
gate = importlib.util.module_from_spec(_spec)
sys.modules["imputation_phasing_gate"] = gate
_spec.loader.exec_module(gate)

FIRST, STEP, REPEATS = 20_000_000, 5_000, 12
KEY = "assembly"


def synthetic_run(
    places: int, *, switches: set[int] = frozenset(), disputes: dict[int, int] | None = None, unphased: set[int] = frozenset(), swap: bool = False, seed: int = 1
) -> tuple[pl.DataFrame, pl.DataFrame, pl.DataFrame]:
    """`JOINS`, `PHASE_SITES` and the key's `TRUTH` of one contig. Join `i` is between places `i - 1` and `i`; at each of
    `switches` the engine's phase turns over and stays so. `disputes`: how many repeats contradict join `i`."""
    draw = random.Random(seed)
    truth = [draw.random() < 0.5 for _ in range(places)]
    answer, turned = [], swap
    for i, first in enumerate(truth):
        turned ^= i in switches
        answer.append(first ^ turned)
    pos = [FIRST + i * STEP for i in range(places)]
    sites = pl.DataFrame(
        [
            {
                "row": i, "chrom": "22", "pos": pos[i], "ref": "A", "alt": "C", "in_panel": True, "panel_ac": 30, "panel_an": 100, "sent": True,
                "phased": i not in unphased, "reason": UnphasedReason.ENGINE_LEFT_UNPHASED.value if i in unphased else None,
            }
            for i in range(places)
        ],
        schema=PHASE_SITES,
    ).with_columns(pl.when("phased").then(pl.lit(str(pos[min(set(range(places)) - set(unphased))]))).alias("phase_set"))
    kept = [i for i in range(places) if i not in unphased]
    joins = pl.DataFrame(
        [
            {
                "chrom": "22", "phase_set": str(pos[kept[0]]), "row_a": a, "row_b": b, "pos_a": pos[a], "pos_b": pos[b], "distance": pos[b] - pos[a], "min_maf": 0.3,
                "in_cis": answer[a] == answer[b], "repeats": REPEATS, "agree": REPEATS - (disputes or {}).get(b, 0),
            }
            for a, b in itertools.pairwise(kept)
        ],
        schema=JOINS,
    )
    key = pl.DataFrame(
        [{"key": KEY, "chrom": "22", "pos": pos[i], "ref": "A", "alt": "C", "first_is_alt": truth[i], "phase_set": "1"} for i in range(places)], schema=gate.TRUTH
    )
    return joins, sites, key


def wrong_rows(joins: pl.DataFrame, sites: pl.DataFrame, truth: pl.DataFrame, keys: tuple[str, ...] = (KEY,)) -> set[int]:
    return set(gate.score_joins(joins, sites, truth, keys).filter("wrong")["row_b"])


# --- joins against the key ---------------------------------------------------------------------------


def test_the_planted_switch_errors_are_the_joins_found_wrong():
    """P3: each switch is one wrong join, the one it was planted at."""
    planted = {7, 8, 40, 199}
    assert wrong_rows(*synthetic_run(200, switches=planted)) == planted
    assert wrong_rows(*synthetic_run(200)) == set()


def test_a_flipped_block_costs_its_edges_and_not_every_join_in_it():
    """A block turned over from one place to the end costs one join; one inside the contig costs its two edges, however long it is."""
    assert wrong_rows(*synthetic_run(300, switches={50})) == {50}
    assert wrong_rows(*synthetic_run(300, switches={50, 250})) == {50, 250}


def test_swapping_the_two_haplotypes_costs_no_join():
    """P6: which haplotype is first says nothing, in the engine's answer or in the key's."""
    joins, sites, truth = synthetic_run(100, switches={30})
    assert wrong_rows(*synthetic_run(100, switches={30}, swap=True)) == {30}
    assert wrong_rows(joins, sites, truth.with_columns(~pl.col("first_is_alt"))) == {30}


def test_a_join_is_scored_only_where_the_key_phases_both_places_in_one_set():
    joins, sites, truth = synthetic_run(100, switches={50, 60})
    # The key starts a new set at place 50, with its two haplotypes named the other way round, and does not phase place 60.
    second = pl.col("pos") >= FIRST + 50 * STEP
    split = truth.with_columns(
        pl.when(second).then(pl.lit("2")).otherwise("phase_set").alias("phase_set"), pl.when(second).then(~pl.col("first_is_alt")).otherwise("first_is_alt").alias("first_is_alt")
    ).filter(pl.col("pos") != FIRST + 60 * STEP)
    scored = gate.score_joins(joins, sites, split, (KEY,))
    silent = set(scored.filter(pl.col("judged") == "key_silent")["row_b"])
    assert silent == {50, 60, 61}
    assert scored.filter(pl.col("row_b").is_in(silent))["wrong"].null_count() == len(silent)
    assert scored["wrong"].sum() == 0
    assert scored.height == joins.height


def test_a_join_the_two_keys_answer_differently_is_left_out_and_counted():
    """The second key turns over at place 20 and says nothing from place 80 on: one join disagrees, and none is lost where only one key speaks."""
    joins, sites, first = synthetic_run(100, switches={20, 90})
    other = first.filter(pl.col("pos") < FIRST + 80 * STEP).with_columns(pl.lit("other").alias("key"), (pl.col("first_is_alt") ^ (pl.col("pos") >= FIRST + 20 * STEP)).alias("first_is_alt"))
    scored = gate.score_joins(joins, sites, pl.concat([first, other]), (KEY, "other"))
    assert set(scored.filter(pl.col("judged") == "keys_disagree")["row_b"]) == {20}
    assert set(scored.filter("wrong")["row_b"]) == {90}
    assert scored["both_keys"].sum() == 79
    # The control: judged by the first key alone, the join left out is an error.
    assert wrong_rows(joins, sites, first) == {20, 90}


def test_places_the_engine_left_unphased_are_counted_as_neighbours_unjoined():
    joins, sites, truth = synthetic_run(50, unphased={10, 11, 30})
    counts = gate.unphased_pairs(joins, sites, truth, (KEY,))
    assert counts == {"neighbours_the_key_phases": 49, "end_left_unphased": 5, "in_different_sets": 0}
    without_one = joins.filter(pl.col("row_b") != 20)
    assert gate.unphased_pairs(without_one, sites, truth, (KEY,))["in_different_sets"] == 1


def test_a_join_naming_a_place_that_was_not_phased_is_refused():
    joins, sites, truth = synthetic_run(20)
    broken = sites.with_columns((pl.col("phased") & (pl.col("row") != 5)).alias("phased"))
    with pytest.raises(ValueError, match="not a phased place"):
        gate.score_joins(joins, broken, truth, (KEY,))


# --- people for the rule -------------------------------------------------------------------------------


NAMES = ["A", "B", "C"]
IN_BLOCK = 100
"""Joins to a block of the synthetic people."""


def labelled(joins: pl.DataFrame, person: str) -> pl.DataFrame:
    return joins.with_columns(pl.lit(person).alias("person"), pl.lit("stub").alias("engine"), pl.lit("stated").alias("setting"), gate.distance_class().alias("distance_class"), gate.band().alias("band"))


def person_joins(person: str, places: int, wrong_every: int, *, disputed_every: int = 10, seed: int = 1) -> pl.DataFrame:
    """Scored joins of one person: every `disputed_every`-th is disputed by 8 repeats and wrong every third time; of the
    others every `wrong_every`-th is wrong."""
    disputed = [i for i in range(1, places) if i % disputed_every == 0]
    clear = [i for i in range(1, places) if i % disputed_every]
    switches = {*disputed[::3], *(clear[wrong_every - 1 :: wrong_every] if wrong_every else [])}
    joins, sites, truth = synthetic_run(places, switches=switches, disputes=dict.fromkeys(disputed, 8), seed=seed)
    return labelled(gate.score_joins(joins, sites, truth, (KEY,)).with_columns(((pl.col("pos_b") - FIRST) // (IN_BLOCK * STEP)).cast(pl.Int64).alias("block")), person)


def people_joins(wrong_every: dict[str, int], places: int = 4001) -> pl.DataFrame:
    return pl.concat([person_joins(person, places, every, seed=i) for i, (person, every) in enumerate(wrong_every.items())])


def cell_joins(person: str, count: int, wrong: int, *, distance: int, blocks: int, agree: int = REPEATS) -> pl.DataFrame:
    """`count` joins of one cell, `wrong` of them wrong and spread evenly, over `blocks` equal blocks."""
    bad = {int((i + 0.5) * count / wrong) for i in range(wrong)}
    rows = [
        {"chrom": "22", "phase_set": "1", "row_a": i, "row_b": i + 1, "pos_a": i, "pos_b": i + 1, "distance": distance, "min_maf": 0.3, "in_cis": True, "repeats": REPEATS, "agree": agree}
        for i in range(count)
    ]
    more = [pl.Series("wrong", [i in bad for i in range(count)], dtype=pl.Boolean), pl.Series("block", [i * blocks // count for i in range(count)], dtype=pl.Int64)]
    return labelled(pl.DataFrame(rows, schema=JOINS).with_columns(more), person)


def telling(person: str) -> pl.DataFrame:
    """Joins too far apart to share a cell with any other here, disputed and half wrong: they make the rank tell, and show how errors cluster."""
    return cell_joins(person, 400, 200, distance=200_000, blocks=40, agree=2)


def control_joins(people: list[str], wrong_share: float) -> pl.DataFrame:
    """A control whose joins are wrong at `wrong_share`, evenly spread."""
    return pl.concat([cell_joins(person, 4000, round(4000 * wrong_share), distance=500, blocks=40) for person in people])


# --- the interval ---------------------------------------------------------------------------------------------


def test_the_beta_function_and_students_t_agree_with_published_values():
    """The two functions every interval rests on. I_x(a, b) against its finite binomial sum, t against the printed table."""
    for n, k, x in ((10, 3, 0.2), (200, 1, 0.01), (50, 49, 0.97), (4000, 12, 0.003)):
        tail = sum(math.comb(n, j) * x**j * (1 - x) ** (n - j) for j in range(k, n + 1)) if n < 1000 else 1 - sum(math.comb(n, j) * x**j * (1 - x) ** (n - j) for j in range(k))
        assert gate.incomplete_beta(k, n - k + 1, x) == pytest.approx(tail, rel=1e-9)
    assert [round(gate.t_quantile(df), 3) for df in (1, 10, 30, 120)] == [12.706, 2.228, 2.042, 1.98]
    assert gate.t_quantile(1e7) == pytest.approx(1.959964, abs=1e-5)


def test_independent_joins_in_many_blocks_get_the_exact_binomial_interval():
    """With a design effect of 1 and very many blocks the interval is Clopper and Pearson's: no error in n gives 1 - 0.025^(1/n)."""
    low, high = gate.interval(gate.Blocks((10,) * 5000, (0,) * 5000), gate.Clustering(1.0, 1))
    assert low == 0.0
    assert high == pytest.approx(1 - 0.025 ** (1 / 50_000), rel=2e-3)


def test_blocks_that_cannot_carry_an_interval_give_none():
    """Audit A, blocker 2: 4,000 joins without an error in one block, whose binomial interval would pass Q30. The control beside it: the same
    joins in 40 blocks of a person whose errors are known not to gather, one to a block, do pass."""
    lone = cell_joins("A", 400, 40, distance=200_000, blocks=40, agree=2)
    one_block = pl.concat([cell_joins("A", 4000, 0, distance=500, blocks=1), lone]).with_columns(pl.when(pl.col("distance") == 500).then(pl.lit(30, pl.UInt16)).alias("level"))
    spread = pl.concat([cell_joins("A", 4000, 0, distance=500, blocks=40), lone]).with_columns(pl.when(pl.col("distance") == 500).then(pl.lit(30, pl.UInt16)).alias("level"))
    assert 1 - 0.025 ** (1 / 4000) <= gate.LIMIT_FACTOR * 1e-3
    assert gate.verdicts(one_block, "level").select("verdict", "high").rows() == [("open", None)]
    assert gate.verdicts(spread, "level")["verdict"].to_list() == ["met"]


def test_blocks_are_counted_by_what_they_hold():
    """39 blocks of one join beside one of 2,000 are worth one block, not 40."""
    assert gate.Blocks((2000, *[1] * 39), (0,) * 40).effective == pytest.approx(1.04, abs=0.01)
    assert gate.interval(gate.Blocks((2000, *[1] * 39), (0,) * 40), gate.Clustering(1.0, 1)) is None


def test_a_level_without_an_error_takes_the_clustering_of_all_the_persons_joins():
    """Errors that gather elsewhere in the person widen the interval of a level that shows none; a person with too few errors to tell gives none."""
    def level(elsewhere: pl.DataFrame) -> dict:
        joins = pl.concat([cell_joins("A", 4000, 0, distance=500, blocks=40), elsewhere]).with_columns(pl.when(pl.col("distance") == 500).then(pl.lit(30, pl.UInt16)).alias("level"))
        return gate.verdicts(joins, "level").row(0, named=True)

    gathered = telling("A").with_columns((pl.col("block") < 20).alias("wrong"))
    assert gathered["wrong"].sum() == telling("A")["wrong"].sum()
    assert (max(gate.in_blocks(gathered, ["person"])["A",].wrong), max(gate.in_blocks(telling("A"), ["person"])["A",].wrong)) == (10, 5)
    assert level(gathered)["high"] == pytest.approx(2 * level(telling("A"))["high"], rel=0.01)
    few = telling("A").with_columns((pl.int_range(pl.len()) < gate.MIN_WRONG - 1).alias("wrong"))
    assert level(few)["high"] is None and level(few)["verdict"] == "open"


def test_the_interval_covers_clustered_errors_and_the_binomial_one_does_not():
    """The share of draws whose upper end falls at or below the true rate, 2.5% promised: part of the table in `interval`'s docstring."""
    draw, rate, reps = np.random.default_rng(7), 0.02, 200
    missed = naive = 0
    for _ in range(reps):
        per_block, spread = draw.gamma(2, 150, 40).astype(int) + 1, draw.gamma(1, 1, 40)
        other = draw.binomial(per_block, 0.05) + 1
        wrong, more = draw.binomial(per_block, np.minimum(1, rate * spread)), draw.binomial(other, np.minimum(1, 0.2 * spread))
        group = gate.Blocks(tuple(per_block.tolist()), tuple(wrong.tolist()))
        whole = gate.Blocks(tuple((per_block + other).tolist()), tuple((wrong + more).tolist()))
        found = gate.interval(group, gate.person_clustering(whole))
        missed += found is not None and found[1] <= rate
        count, errors = sum(group.joins), sum(group.wrong)
        naive += gate.rising_root(lambda p: gate.incomplete_beta(errors + 1, count - errors, p), 0.975, 0.0, 1.0) <= rate
    assert missed / reps <= 0.06
    assert naive / reps >= 0.15


def test_blocks_just_short_of_the_least_number_are_short():
    """Recheck of audit A: a control worth 19.96 blocks was rounded to 20 before the rule read it. Beside it 20 equal blocks, which are enough."""
    joins = people_joins({"A": 100, "B": 100, "C": 100})
    exact = cell_joins("C", 100, 50, distance=500, blocks=20)
    short = pl.concat([exact, exact.head(1)])
    for control, first in ((exact, "line 5"), (short, "line 2")):
        assert gate.evaluate(joins, pl.concat([control_joins(["A", "B"], 0.5), control]), NAMES, [], protocol={})["line"][:6] == first
    assert 19.9 < gate.with_interval(short, ["person"])["effective_blocks"].item() < 20


def test_a_group_without_an_error_is_bounded_as_if_one_failure_took_the_persons_worst_block():
    """Recheck of audit A: the clustering of other groups says little of a group that shows no error. The upper end is the exact one, 1 - 0.025^(1/n),
    for the joins over the most wrong joins of any one block; an error seen in the group never brings it down."""
    clean = gate.Blocks((100,) * 5000, (0,) * 5000)
    for largest in (1, 7, 40):
        assert gate.interval(clean, gate.Clustering(1.0, largest))[1] == pytest.approx(1 - 0.025 ** (largest / 500_000), rel=2e-3)
    one_error = gate.Blocks((100,) * 5000, (1, *[0] * 4999))
    assert gate.interval(one_error, gate.Clustering(1.0, 40))[1] >= gate.interval(clean, gate.Clustering(1.0, 40))[1]
    assert gate.person_clustering(gate.Blocks((100,) * 40, (5,) * 39 + (12,))).largest == 12


def test_a_level_is_met_missed_or_open_by_its_interval():
    """The three verdicts, each from a promise the planted share keeps, breaks, or cannot settle."""
    clear = cell_joins("A", 4000, 80, distance=500, blocks=40)

    def verdict(quality: int) -> str:
        judged = gate.verdicts(clear.with_columns(pl.lit(quality, pl.UInt16).alias("level")), "level").row(0, named=True)
        assert judged["promised"] == pytest.approx(10 ** (-quality / 10))
        assert judged["limit"] == pytest.approx(gate.LIMIT_FACTOR * judged["promised"])
        assert judged["low"] <= 0.02 <= judged["high"]
        return judged["verdict"]

    assert [verdict(quality) for quality in (15, 20, 25)] == ["met", "open", "missed"]  # allows 6.3%, 2.0% (the share itself), 0.6%


# --- the rank --------------------------------------------------------------------------------------------------


def test_the_separation_is_one_for_a_perfect_rank_and_a_half_for_none():
    right, wrong = cell_joins("A", 4000, 0, distance=500, blocks=40), telling("A").with_columns(pl.lit(True).alias("wrong"))
    perfect = gate.separation(pl.concat([right, wrong])).row(0, named=True)
    assert (perfect["separation"], perfect["low"]) == (1.0, 1.0)
    none = gate.separation(cell_joins("A", 4000, 2000, distance=500, blocks=40)).row(0, named=True)
    assert (none["separation"], none["low"]) == (0.5, 0.5)
    assert gate.separation(right).select("separation", "low").row(0) == (None, None), "no wrong join: it cannot be known"


def test_the_separation_is_the_share_of_pairs_ranked_right():
    """Against counting every pair by hand."""
    draw = random.Random(4)
    joins = cell_joins("A", 300, 0, distance=500, blocks=30).with_columns(
        pl.Series("agree", [draw.randrange(13) for _ in range(300)], dtype=pl.UInt32), pl.Series("wrong", [draw.random() < 0.3 for _ in range(300)])
    )
    bad, good = (joins.filter(pl.col("wrong") == state)["agree"].to_list() for state in (True, False))
    pairs = sum((a < b) + 0.5 * (a == b) for a in bad for b in good) / (len(bad) * len(good))
    row = gate.separation(joins).row(0, named=True)
    assert row["separation"] == pytest.approx(pairs)
    assert row["low"] < row["separation"]


def test_a_rank_that_says_nothing_offers_nothing():
    """Audit A, blocker 3: every join agreed on, half of them wrong, a fair control. The calibration's own promise would be kept."""
    joins = pl.concat([cell_joins(person, 4000, 2000, distance=500, blocks=40) for person in NAMES])
    result = gate.evaluate(joins, control_joins(NAMES, 0.5), NAMES, [], protocol={})
    assert (result["decision"], result["line"][:6]) == ("not offered", "line 3")
    assert "calibration" not in result
    never_wrong = pl.concat([cell_joins(person, 4000, 0, distance=500, blocks=40) for person in NAMES])
    assert gate.evaluate(never_wrong, control_joins(NAMES, 0.5), NAMES, [])["line"].startswith("line 3")


# --- the calibration that ships, and the decision ----------------------------------------------------------------


def test_the_rotation_never_fits_on_the_person_it_judges():
    """P3: the fit of each fold is given every other person's joins, all of them, and none of the person's own."""
    people = {"A": 40, "B": 50, "C": 0}
    joins = people_joins(people, places=501)
    expected = {name: (part.height, int(part["wrong"].sum())) for (name,), part in joins.partition_by("person", as_dict=True).items()}
    seen = []

    def recording(table: pl.DataFrame, *, repeats: int) -> pl.DataFrame:
        assert repeats == REPEATS, "stated, not guessed from the joins"
        seen.append((table.height, int((~table["right"]).sum())))
        return gate.as_calibration(pl.DataFrame({"min_agree_share": [0.0], "max_distance": [2**32 - 1], "min_maf": [0.0], "quality": [[30, 20, 10][len(seen) - 1]]}))

    folds = gate.fold_levels(joins, recording)
    assert seen == [tuple(sum(expected[other][i] for other in NAMES if other != name) for i in (0, 1)) for name in NAMES]
    assert len(set(seen)) == len(NAMES), "the folds must differ, or this test could not tell them apart"
    assert {name: set(levels) for name, levels in folds.items()} == {"A": {30}, "B": {20}, "C": {10}}
    assert set(gate.shipped_levels(folds)) == {10}
    with pytest.raises(ValueError, match="at least two people"):
        gate.fold_levels(joins.filter(pl.col("person") == "A"), recording)


def test_a_measured_quality_is_only_ever_lowered():
    assert [gate.lowered(quality) for quality in (None, 9, 10, 24, 25, 30, 47)] == [None, None, 10, 20, 25, 30, 30]
    assert gate.shipped_levels({"A": [30, 20, None, 25], "B": [25, 30, 10, 25]}) == [25, 20, None, 25]


def test_every_cell_of_the_shipped_table_holds_the_joins_a_fold_fitted_in_it():
    """The table of single cells and a fold's own table, whose cells may be pooled, say the same of every join."""
    joins = people_joins({"A": 50, "B": 20}, places=8001)
    draw = random.Random(9)
    joins = joins.with_columns(
        pl.Series("distance", [draw.choice((1, 1000, 1001, 10_000, 10_001, 100_001)) for _ in range(joins.height)], dtype=pl.UInt32),
        pl.Series("min_maf", [draw.choice((0.0, 0.009, 0.01, 0.049, 0.05, 0.5)) for _ in range(joins.height)], dtype=pl.Float32),
    )
    folds = gate.fold_levels(joins)
    for person, levels in folds.items():
        fitted = phase.fit_join_calibration(joins.filter(pl.col("person") != person).with_columns((~pl.col("wrong")).alias("right")))
        direct = [gate.lowered(quality) for quality in phase.join_cells(joins, fitted)["quality"]]
        table = gate.calibration_table(levels, joins, {})
        assert phase.join_cells(joins, table)["quality"].to_list() == direct
        assert (table["joins"].sum(), table["wrong"].sum()) == (joins.height, joins["wrong"].sum())
    assert any(level is not None for level in folds["A"])


def test_a_quality_is_never_offered_on_joins_that_are_all_wrong_in_one_person():
    """Audit A, blocker 1. In cell X all 10 joins of A are wrong and none of the others'; cell Y is alike in everybody. Without A
    both cells look the same, and A's few errors drown; the table that ships separates X, and there every join of A's is wrong."""
    x = [cell_joins("A", 10, 10, distance=500, blocks=10), cell_joins("B", 300, 0, distance=500, blocks=30), cell_joins("C", 300, 0, distance=500, blocks=30)]
    y = [cell_joins(person, 10_000, 40, distance=5_000, blocks=40) for person in NAMES]
    result = gate.evaluate(pl.concat([*x, *y, *map(telling, NAMES)]), control_joins(NAMES, 0.5), NAMES, [], protocol={})
    quality = {row["max_distance"]: row["quality"] for row in result["calibration"].filter((pl.col("min_maf") == pl.lit(0.05, pl.Float32)) & (pl.col("min_agree_share") == 1)).iter_rows(named=True)}
    assert quality[1_000] is None
    # The control: the cell alike in everybody is offered, so what withholds X is X.
    assert quality[10_000] == 20 and result["decision"] == "offered"


def test_what_is_judged_is_what_is_offered():
    """The joins that carry an offered level in the shipped table are, person by person, the joins its verdicts counted."""
    joins = people_joins({"A": 100, "B": 90, "C": 110})
    protocol = {"engine": "stub", "engine_version": "1", "engine_sha256": "a", "panel": "synthetic 1", "silence_as_reference": False, "repeats": REPEATS}
    result = gate.evaluate(joins, control_joins(NAMES, 0.5), NAMES, [], protocol=protocol)
    assert result["decision"] == "offered", result["line"]
    table = result["calibration"]
    assert table.schema == JOIN_CALIBRATION and table.select(*protocol).unique().rows(named=True) == [protocol]
    carried = joins.with_columns(phase.join_cells(joins, table)["quality"].alias("level")).drop_nulls("level").group_by("person", "level").agg(pl.len().alias("joins"), pl.col("wrong").sum())
    judged = result["shipped"].join(result["levels"].filter("offered"), on="level", how="semi")
    assert set(carried.rows()) == set(judged.select("person", "level", "joins", "wrong").rows())
    assert set(judged["verdict"]) == {"met"}


def test_one_person_unlike_the_others_withholds_the_level():
    """The control of the test above: C has twelve times the errors, which lowers the table that ships until C passes it; the one fitted without C still failed on C."""
    result = gate.evaluate(people_joins({"A": 100, "B": 100, "C": 8}), control_joins(NAMES, 0.5), NAMES, [], protocol={})
    assert (result["decision"], result["line"][:6]) == ("not offered", "line 4")
    assert set(result["shipped"]["verdict"]) == {"met"}, "judged on the shipped groups alone it would have been offered"
    assert result["levels"]["why_not"].to_list() == ["Q15 fitted without C is missed on them"]
    assert "calibration" not in result


def test_a_control_that_is_no_coin_toss_withholds_everything():
    """TP2: one person outside 45% to 55%, or without a control, or with one in too few blocks, is enough."""
    joins = people_joins({"A": 100, "B": 100, "C": 100})
    few = cell_joins("C", 4000, 2000, distance=500, blocks=10)
    for control in (pl.concat([control_joins(["A", "B"], 0.5), other]) for other in (control_joins(["C"], 0.40), control_joins(["C"], 0.60), few, control_joins(["A"], 0.5).clear())):
        result = gate.evaluate(joins, control, NAMES, [], protocol={})
        assert (result["decision"], result["line"][:6]) == ("not offered", "line 2")
        assert result["line"].endswith("on C")
        assert "calibration" not in result and not result["levels"]["offered"].any()


def test_missing_runs_leave_the_decision_open():
    result = gate.evaluate(people_joins({"A": 100, "B": 100}), control_joins(["A", "B"], 0.5), ["A", "B"], ["runs/C"])
    assert (result["decision"], result["line"][:6]) == ("not decided", "line 1")


def test_only_the_registered_plan_can_offer():
    """The same joins that are offered under the registered plan are exploratory under any other, subset or extension."""
    joins, control = people_joins({"A": 100, "B": 100, "C": 100}), control_joins(NAMES, 0.5)
    assert gate.evaluate(joins, control, NAMES, [], protocol={})["decision"] == "offered"
    assert gate.Plan().departure() is None
    assert gate.Plan(tuple(reversed(tuple(gate.PEOPLE))), tuple(reversed(gate.ENGINES))).departure() is None, "an order is no departure"
    for plan in (gate.Plan(people=("HG001", "HG002")), gate.Plan(engines=("beagle",)), gate.Plan(contigs=("21", "22")), gate.Plan(contigs=("21",))):
        result = gate.evaluate(joins, control, NAMES, [], departure=plan.departure(), protocol={})
        assert result["decision"] == "exploratory" and result["line"].startswith("line 0")
        assert "calibration" not in result and not result["levels"]["offered"].any()


def test_the_registered_plan_is_the_one_written_down():
    """docs/IMPUTATION_GATES.md: chromosome 22, three people, both engines, one silence setting decides, the other on HG002 with GLIMPSE2 alone."""
    plan = gate.Plan()
    assert {(one.person, one.engine) for one in plan.deciding()} == set(itertools.product(("HG001", "HG002", "HG005"), ("glimpse2", "beagle")))
    assert len(plan.deciding()) == 12 and sum(one.control for one in plan.deciding()) == 6
    assert {one.silence for one in plan.deciding()} == {gate.DECIDING_SILENCE} == {False}
    assert [(one.person, one.engine, one.silence, one.control) for one in plan.exploratory()] == [("HG002", "glimpse2", True, False)]
    assert {one.contig for one in plan.runs()} == {"22"}


# --- reported only --------------------------------------------------------------------------------------------


def test_fewer_repeats_are_the_mean_over_every_choice_of_them():
    """The closed form against drawing every subset of six repeats by hand."""
    draw = random.Random(5)
    votes = [[draw.random() < 0.8 for _ in range(6)] for _ in range(40)]
    wrong = [draw.random() < 0.3 for _ in votes]
    joins = pl.DataFrame({"engine": "stub", "setting": "stated", "repeats": 6, "agree": [sum(v) for v in votes], "wrong": wrong})
    curve = gate.repeats_curve(joins, 6, sizes=(3, 6, 9))
    assert curve["repeats"].to_list() == [3, 6]
    for size, row in zip((3, 6), curve.iter_rows(named=True)):
        choices = list(itertools.combinations(range(6), size))
        kept = [[all(v[i] for i in choice) for choice in choices] for v in votes]
        assert row["undisputed"] == pytest.approx(sum(sum(k) for k in kept) / len(choices))
        assert row["undisputed_wrong"] == pytest.approx(sum(sum(k) for k, w in zip(kept, wrong) if w) / len(choices))


def test_the_majority_turns_only_the_joins_most_repeats_contradict():
    joins = pl.DataFrame({"engine": "stub", "setting": "stated", "person": "A", "repeats": [12, 12, 12, 12, 0], "agree": [12, 3, 3, 6, 0], "wrong": [True, True, False, True, True]})
    row = gate.majority_table(joins).row(0, named=True)
    assert (row["main_run_wrong"], row["majority_wrong"], row["majority_contradicts"], row["of_these_main_run_wrong"]) == (4, 4, 2, 1)


def test_a_misplaced_place_is_told_from_a_lasting_switch():
    """Two wrong joins side by side are one place on the wrong copy; one alone, or the odd one of three, turns over the rest."""
    def shapes(joins: pl.DataFrame) -> tuple:
        named = joins.with_columns(engine=pl.lit("stub"), setting=pl.lit("stated"), person=pl.lit("A"))
        return gate.error_shapes(named).select("wrong", "misplaced_places", "lasting_switches", "beside_an_unscored_join").row(0)

    scored = gate.score_joins(*synthetic_run(100, switches={10, 11, 30, 50, 51, 52, 70, 72}), (KEY,))
    assert shapes(scored) == (8, 2, 4, 0)
    assert shapes(scored.sample(fraction=1.0, shuffle=True, seed=1)) == (8, 2, 4, 0), "the order of the rows says nothing"
    hidden = scored.with_columns(pl.when(pl.col("row_b") != 11).then(pl.col("wrong")).alias("wrong"))
    assert shapes(hidden) == (7, 1, 5, 1)
    apart = scored.with_columns(pl.when(pl.col("row_b") >= 11).then(pl.lit("second")).otherwise("phase_set").alias("phase_set"))
    assert shapes(apart) == (8, 1, 6, 0), "two joins of different phase sets are no pair"


def test_joins_with_an_indel_and_with_a_very_rare_allele_are_told_apart():
    joins, sites, truth = synthetic_run(20)
    sites = sites.with_columns(pl.when(pl.col("row") == 5).then(pl.lit("CA")).otherwise("alt").alias("alt"))
    truth = truth.with_columns(pl.when(pl.col("pos") == FIRST + 5 * STEP).then(pl.lit("CA")).otherwise("alt").alias("alt"))
    joins = joins.with_columns(pl.when(pl.col("row_b") == 9).then(pl.lit(0.0009, pl.Float32)).when(pl.col("row_b") == 10).then(pl.lit(0.001, pl.Float32)).otherwise("min_maf").alias("min_maf"))
    marked = gate.with_kind(gate.score_joins(joins, sites, truth, (KEY,)), sites)
    assert marked["row_b"].to_list() == joins["row_b"].to_list()
    assert set(marked.filter(pl.col("kind") != "two base changes")["row_b"]) == {5, 6}
    assert set(marked.filter(pl.col("rarest") == "under 0.1%")["row_b"]) == {9}


# --- prepare ------------------------------------------------------------------------------------------------------


RECORDS = [
    ("chr21", 5_000_000, "A", "G", "0|1", "PATMAT"),
    ("chr21", 5_000_100, "C", "T", "1|0", "PATMAT"),
    ("chr21", 5_000_200, "G", "A", "1|0", "5000200_G_A"),
    ("chr21", 5_000_300, "T", "C", "1/0", "PATMAT"),
    ("chr21", 5_000_400, "T", "C", "1|0", "."),
    ("chr21", 5_000_500, "A", "C", "1|1", "PATMAT"),
    ("chr21", 5_000_600, "A", "C,G", "2|1", "PATMAT"),
    ("chr22", 20_000_000, "A", "G", "0|1", "PATMAT"),
]


@pytest.fixture
def key_file(tmp_path: Path) -> Path:
    header = ["##fileformat=VCFv4.2", "##contig=<ID=chr21,length=46709983>", "##contig=<ID=chr22,length=50818468>", '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
              '##FORMAT=<ID=IGT,Number=1,Type=String,Description="Original genotype">', '##FORMAT=<ID=PS,Number=1,Type=String,Description="Phase set">',
              "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "INTEGRATION"])]
    rows = ["\t".join([chrom, str(pos), ".", ref, alt, "50", "PASS", ".", "GT:IGT:PS", f"{gt}:{gt}:{ps}"]) for chrom, pos, ref, alt, gt, ps in RECORDS]
    rows.append("\t".join(["chr22", "20000100", ".", "A", "G", "50", "failed", ".", "GT:IGT:PS", "0|1:0|1:PATMAT"]))
    path = tmp_path / "key.vcf.gz"
    with path.open("wb") as raw:
        writer = BgzfWriter(raw)
        writer.write("\n".join([*header, *rows, ""]).encode())
        writer.close()
    return path


def test_the_file_an_engine_run_reads_holds_no_phase(key_file: Path, tmp_path: Path):
    """The key's phase in every field that carries it (GT order, `|`, PS, IGT) is gone; the genotypes are all there."""
    header, unphased, _ = gate.read_key(key_file, ["21", "22"])
    path = gate.write_vcf(tmp_path / "people" / "X.vcf.gz", header, unphased)
    with gzip.open(path, "rt") as lines:
        records = [line.rstrip("\n").split("\t") for line in lines if not line.startswith("#")]
    assert len(records) == len(RECORDS)
    assert {record[8] for record in records} == {"GT:DP:GQ"}
    assert [record[9].split(":")[0] for record in records] == ["/".join(sorted(gt.replace("|", "/").split("/"))) for *_, gt, _ in RECORDS]
    calls = load(path).calls.collect()
    assert calls["phased"].explode(empty_as_null=False).fill_null(False).any() is False
    assert calls["phase_sets"].explode(empty_as_null=False).drop_nulls().is_empty()
    assert sorted(calls["pos"]) == sorted(record[1] for record in RECORDS)


def test_the_key_keeps_the_phase_of_named_sets_alone(key_file: Path, tmp_path: Path):
    """A homozygote, an unphased genotype, one of no named set and one of two alternates give no place to score."""
    header, _, phased = gate.read_key(key_file, ["21", "22"])
    loaded = load(gate.write_vcf(tmp_path / "truth" / "X.vcf.gz", header, phased))
    # Every REF here is a base the test wrote; reading a real one is `resolve_ref`'s own test.
    read = loaded.model_copy(update={"calls": loaded.calls.with_columns(pl.col("source_ref").alias("ref"))})
    places = gate.key_places(read, KEY).sort("chrom", "pos")
    assert places.select("chrom", "pos", "alt", "first_is_alt").rows() == [
        ("21", 5_000_000, "G", False), ("21", 5_000_100, "T", True), ("21", 5_000_200, "A", True), ("22", 20_000_000, "G", False)
    ]
    sets = places["phase_set"].to_list()
    assert sets[0] == sets[1] != sets[2]


def test_the_genotypes_are_the_whole_genome_and_the_phase_is_of_the_contigs_asked(key_file: Path):
    """Silence reads as reference only in a whole genome with read evidence, so the person's file keeps every autosome."""
    _, unphased, phased = gate.read_key(key_file, ["21"])
    assert {record.split("\t")[0] for record in unphased} == {"chr21", "chr22"}
    assert {record.split("\t")[0] for record in phased} == {"chr21"}
    assert gate.read_key(key_file, ["21"], genotypes=False)[1:] == ([], phased)


def test_a_key_still_being_downloaded_is_refused(key_file: Path):
    key_file.write_bytes(key_file.read_bytes()[:-10])
    with pytest.raises(ValueError, match="still being downloaded"):
        gate.read_key(key_file, ["21", "22"])


def test_a_persons_facet_is_cut_to_the_contigs_and_keeps_what_its_genome_says(key_file: Path, tmp_path: Path):
    """What silence means was read off the whole file, and stays; the rows of other contigs go."""
    header, unphased, _ = gate.read_key(key_file, ["21", "22"])
    whole = load(gate.write_vcf(tmp_path / "X.vcf.gz", header, unphased))
    kept = gate.write_facet(whole, tmp_path / "X", ["22"])
    cut = gate.open_facet(tmp_path / "X")
    assert cut.facets.collect().equals(whole.facets.collect())
    assert cut.calls.collect().equals(whole.calls.filter(pl.col("chrom") == "22").collect())
    assert kept == cut.calls.collect().height == sum(chrom == "chr22" for chrom, *_ in RECORDS)


# --- run ------------------------------------------------------------------------------------------------------------


def write_prepared(out: Path, person: str, contigs: list[str], truth: pl.DataFrame, note: str = "") -> None:
    """The files `prepare` leaves, the facet's frames standing in for real ones."""
    folder = gate.facet_path(out, person)
    folder.mkdir(parents=True, exist_ok=True)
    for name in gate.FRAMES:
        rows = pl.DataFrame({"person": [person + note]})
        if name == "calls":
            start = 1_000 * list(gate.PEOPLE).index(person) + len(note)
            rows = pl.DataFrame({"chrom": "22", "pos": range(start, start + 10), "ref": "A", "alts": [["C"]] * 10, "gt": [[0, 1]] * 10})
        rows.write_parquet(folder / f"{name}.parquet")
    for name in ("truth", "prepared"):
        (out / name).mkdir(exist_ok=True)
    truth.write_parquet(gate.truth_path(out, person))
    made = {"input_sha256": gate.facet_digest(out, person), "truth_sha256": gate.file_sha256(gate.truth_path(out, person)), "contigs": contigs, "collection": None, "versions": {}, "counts": {}}
    (out / "prepared" / f"{person}.json").write_text(json.dumps(made))


def a_truth(person: str) -> pl.DataFrame:
    return pl.DataFrame([{"key": KEY, "chrom": "22", "pos": 1 + list(gate.PEOPLE).index(person), "ref": "A", "alt": "C", "first_is_alt": True, "phase_set": "1"}], schema=gate.TRUTH)


@pytest.fixture
def stubbed(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> SimpleNamespace:
    """The `run` command with the package's parts stubbed: what is under test is which runs are made, and when again."""
    out = tmp_path / "out"
    for person in gate.PEOPLE:
        write_prepared(out, person, ["22"], a_truth(person))
    people = tmp_path / "people.parquet"
    pl.DataFrame([{"sample": "P1"}], schema=PANEL_PEOPLE).write_parquet(people)
    state = SimpleNamespace(out=out, calls=[], engine_sha256="a", behaviour="b", failing=set(), lost=0, caches=[])

    def phased(loaded, panel, engine, **named):
        (contig,) = named["contigs"]
        state.caches.append(cache_dir())
        state.calls.append((loaded, engine.name, contig, named["silence_as_reference"], named["repeats"], "scrambled" in panel.folder.name))
        joins, sites, _ = synthetic_run(5)
        done = loaded not in state.failing
        ran = SimpleNamespace(chrom=contig, state=ContigState.DONE if done else ContigState.FAILED, reason=None, sent=5, returned=5, window_cm=None, retries=0,
                              runs=[SimpleNamespace(peak_memory_mb=1.0, seconds=1.0)] * (1 + named["repeats"]))
        chrom = pl.lit(contig).alias("chrom")
        calls = sites.select("pos", pl.concat_list("phase_set", "phase_set").alias("phase_sets")).lazy()
        return SimpleNamespace(loaded=SimpleNamespace(calls=calls), joins=joins.with_columns(chrom), sites=sites.drop("phase_set").with_columns(chrom), record=SimpleNamespace(contigs=[ran], engine_version="1", settings={}, warnings=()))

    monkeypatch.setattr(gate, "phase_from_panel", phased)
    monkeypatch.setattr(gate, "open_panel", lambda folder: SimpleNamespace(folder=folder, name="p", release="1", digest=f"digest-of-{folder.name}", people=people, contigs={"21": None, "22": None}))
    monkeypatch.setattr(gate, "scramble_panel", lambda panel, to, **_: to.mkdir())
    monkeypatch.setattr(gate, "check_different_people", lambda out, people: {})
    monkeypatch.setattr(gate, "panel_manifest", lambda folder: SimpleNamespace(contigs={"22": SimpleNamespace(lost=state.lost)}))
    monkeypatch.setattr(gate, "open_facet", lambda folder: folder.name)
    monkeypatch.setattr(gate, "make_engine", lambda name, programs: SimpleNamespace(name=name, version="1", sha256=state.engine_sha256))
    monkeypatch.setattr(gate, "behaviour_digest", lambda: state.behaviour)
    monkeypatch.setattr(gate, "GeneticMap", SimpleNamespace(from_plink=lambda path: None))
    genetic_map = tmp_path / "map"
    genetic_map.write_text("")

    def invoke(*more: str):
        state.calls.clear()
        return CliRunner().invoke(gate.app, ["run", str(out), "--panel", str(tmp_path / "panel"), "--map", str(genetic_map), "--bin", str(tmp_path), *more])

    state.invoke, state.map = invoke, genetic_map
    return state


def test_a_finished_run_is_made_once_and_again_only_when_something_it_rests_on_changes(stubbed: SimpleNamespace):
    """R5: the person's file, the engine, the map, the package's behaviour and the settings, each on its own."""
    first = stubbed.invoke()
    assert first.exit_code == 0, first.output
    every = len(gate.Plan().runs())
    assert len(set(stubbed.calls)) == len(stubbed.calls) == every
    assert {call[4] for call in stubbed.calls if not call[5]} == {gate.REPEATS} and {call[4] for call in stubbed.calls if call[5]} == {0}

    assert stubbed.invoke().exit_code == 0 and stubbed.calls == []
    write_prepared(stubbed.out, "HG005", ["22"], a_truth("HG005"), note=" changed")
    stubbed.invoke()
    assert {call[0] for call in stubbed.calls} == {"HG005"} and len(stubbed.calls) == sum(one.person == "HG005" for one in gate.Plan().runs())
    stubbed.engine_sha256 = "other"
    stubbed.invoke()
    assert len(stubbed.calls) == every
    stubbed.behaviour = "other"
    stubbed.invoke()
    assert len(stubbed.calls) == every
    stubbed.map.write_text("other")
    stubbed.invoke()
    assert len(stubbed.calls) == every
    stubbed.invoke("--threads", "1")
    assert len(stubbed.calls) == every
    stubbed.invoke("--threads", "1")
    assert stubbed.calls == []


def test_runs_side_by_side_never_ask_for_more_cores_than_the_process_has(stubbed: SimpleNamespace, monkeypatch: pytest.MonkeyPatch):
    """The cores are those `taskset` left, not the machine's: fewer runs at a time, said; a single run too large for them is refused."""
    assert [gate.at_once(asked, 2, 8) for asked in (1, 3, 4, 9)] == [1, 3, 4, 4]
    assert gate.at_once(4, 3, 8) == 2
    assert gate.cores() == len(os.sched_getaffinity(0))
    monkeypatch.setattr(gate, "cores", lambda: 2)
    result = stubbed.invoke("--max-parallel", "4")
    assert result.exit_code == 0 and "1 at a time and not 4" in result.output
    assert len(stubbed.calls) == len(gate.Plan().runs()), "made one after another, in this process"
    refused = stubbed.invoke("--threads", "3")
    assert refused.exit_code == 2 and stubbed.calls == []


def test_a_run_whose_files_changed_is_made_again(stubbed: SimpleNamespace):
    """Recheck of audit A: a join taken out of a finished run's file left the run finished."""
    stubbed.invoke()
    for name in gate.RUN_FILES:
        folder = stubbed.out / gate.Plan().deciding()[-1].folder
        whole = pl.read_parquet(folder / name)
        whole.head(whole.height - 1).write_parquet(folder / name)
        stubbed.invoke()
        assert len(stubbed.calls) == 1
        assert pl.read_parquet(folder / name).height == whole.height


def test_every_run_has_a_cache_of_its_own_named_by_the_code(stubbed: SimpleNamespace, monkeypatch: pytest.MonkeyPatch, tmp_path: Path):
    """Recheck of audit A: phasing keeps its results by a version number, so a shared cache could answer with older code's."""
    monkeypatch.setenv("JUST_VCF_CACHE_DIR", str(tmp_path / "shared"))
    stubbed.invoke()
    assert len(set(stubbed.caches)) == len(gate.Plan().runs())
    assert all(folder.is_relative_to(stubbed.out / "cache" / "b") and not folder.exists() for folder in stubbed.caches)
    assert cache_dir() == tmp_path / "shared"


@pytest.mark.parametrize("lost", [1, None])
def test_a_panel_that_lost_records_or_does_not_know_is_refused(stubbed: SimpleNamespace, lost: int | None):
    stubbed.lost = lost
    result = stubbed.invoke()
    assert isinstance(result.exception, ValueError) and "lost records" in str(result.exception)
    assert stubbed.calls == []


def test_two_names_for_one_person_are_refused(tmp_path: Path):
    """Recheck of audit A: HG001's key under HG005's name would be both fitted on and judged. The same key is told by its digest, and a
    second key of one person by the genotypes; two people pass."""
    for person in gate.PEOPLE:
        write_prepared(tmp_path, person, ["22"], a_truth(person))
    assert set(gate.check_different_people(tmp_path, list(gate.PEOPLE)).values()) == {0.0}
    write_prepared(tmp_path, "HG005", ["22"], a_truth("HG001"))
    with pytest.raises(ValueError, match="HG001 and HG005 are one person"):
        gate.check_different_people(tmp_path, list(gate.PEOPLE))
    write_prepared(tmp_path, "HG005", ["22"], a_truth("HG005"))
    theirs = pl.read_parquet(gate.facet_path(tmp_path, "HG001") / "calls.parquet")
    theirs.with_columns(pl.when(pl.int_range(pl.len()) == 0).then(pl.lit([1, 1])).otherwise(pl.lit([1, 0])).alias("gt")).write_parquet(gate.facet_path(tmp_path, "HG005") / "calls.parquet")
    with pytest.raises(ValueError, match="82% of their genotypes"):
        gate.check_different_people(tmp_path, list(gate.PEOPLE))


def test_a_failed_run_is_said_and_tried_again_and_the_others_stand(stubbed: SimpleNamespace):
    stubbed.failing = {"HG001"}
    assert stubbed.invoke().exit_code == 1
    stubbed.failing = set()
    assert stubbed.invoke().exit_code == 0
    assert {call[0] for call in stubbed.calls} == {"HG001"}


def test_a_run_goes_through_the_packages_own_phasing_and_is_scored(monkeypatch: pytest.MonkeyPatch, tmp_path: Path):
    """The seam to `phase_from_panel`, only the engine a stub: it answers with the person's haplotypes, turned over at one place. A run says
    what it was asked, and the joins it writes hold one error against the haplotypes the person was made from."""
    panel, haplotypes = make_panel(tmp_path / "panel")
    sites = pl.read_parquet(panel.sites)
    pair = haplotypes["P005"]
    turned = [[one[i] if i < sites.height // 2 else other[i] for i in range(sites.height)] for one, other in (pair, pair[::-1])]
    planned = gate.Planned("HG005", "beagle", "22", False)
    assert gate.write_facet(facet_of(person_rows(sites, pair)), gate.facet_path(tmp_path, "HG005"), ["22"]) > 0
    genetic_map = tmp_path / "plink.map"
    genetic_map.write_text(f"chr22 . 0 {FIRST_POS - 1}\nchr22 . 2 {FIRST_POS + 2_000_000}\n")
    monkeypatch.setattr(gate, "open_panel", lambda folder: panel)
    monkeypatch.setattr(gate, "make_engine", lambda name, programs: StubEngine(sites, turned))
    name, failure = gate.execute(gate.Task(planned, tmp_path, panel.folder, genetic_map, tmp_path, {"seed": 1, "repeats": 0, "behaviour": "b"}, 1, 1.0))
    assert failure is None and name == str(planned)

    folder = tmp_path / planned.folder
    joins, places = pl.read_parquet(folder / "joins.parquet"), pl.read_parquet(folder / "sites.parquet")
    index = {row[:3]: i for i, row in enumerate(sites.select("pos", "ref", "alt").iter_rows())}
    truth = places.filter("phased").select(pl.lit(KEY).alias("key"), "chrom", "pos", "ref", "alt", pl.lit("1").alias("phase_set")).with_columns(
        pl.struct("pos", "ref", "alt").map_elements(lambda row: bool(pair[0][index[row["pos"], row["ref"], row["alt"]]]), return_dtype=pl.Boolean).alias("first_is_alt")
    )
    assert joins.height > 20
    assert wrong_rows(joins, places, truth) == {min(joins.filter(pl.col("pos_b") >= sites["pos"][sites.height // 2])["row_b"])}


def test_a_person_prepared_without_the_contig_or_changed_since_is_refused(tmp_path: Path):
    write_prepared(tmp_path, "HG002", ["22"], gate.TRUTH.to_frame())
    assert gate.prepared(tmp_path, "HG002", ["22"])["contigs"] == ["22"]
    with pytest.raises(ValueError, match="without 21"):
        gate.prepared(tmp_path, "HG002", ["21", "22"])
    pl.DataFrame({"person": ["other"]}).write_parquet(gate.facet_path(tmp_path, "HG002") / "calls.parquet")
    with pytest.raises(ValueError, match="not the ones"):
        gate.prepared(tmp_path, "HG002", ["22"])


def test_the_behaviour_digest_moves_with_code_and_not_with_comments(tmp_path: Path):
    """Audit A: a changed phasing step must not be answered by an old run; a reworded comment must not cost a night of runs."""
    source = Path(phase.__file__).parent
    texts = {name: (source / f"{name}.py").read_text() for name in gate.PHASING_MODULES}

    def digest(phase_text: str) -> str:
        for name, text in texts.items():
            (tmp_path / f"{name}.py").write_text(phase_text if name == "phase" else text)
        return gate.behaviour_digest(tmp_path)

    before = digest(texts["phase"])
    assert before == gate.behaviour_digest(source)
    assert digest(texts["phase"].replace('"""', '"""Reworded. ', 1) + "\n# a comment\n") == before
    assert digest(texts["phase"] + "\nMIN_JOINS = 1\n") != before


PEDIGREE = pl.DataFrame(
    [
        {"sample": "NA12878", "father": "NA12891", "mother": "NA12892"}, {"sample": "NA12891"}, {"sample": "NA12892"},
        {"sample": "CHILD", "mother": "NA12878"}, {"sample": "HALF_SIBLING", "father": "NOBODY", "mother": "HG002"}, {"sample": "P1"},
    ],
    schema=PANEL_PEOPLE,
)


def held_panel(folder: Path, people: list[str]) -> SimpleNamespace:
    folder.mkdir()
    PEDIGREE.filter(pl.col("sample").is_in(people)).write_parquet(folder / "people.parquet")
    return SimpleNamespace(folder=folder, digest="0" * 64, people=folder / "people.parquet")


def test_kin_are_found_through_parents_the_panel_does_not_hold(monkeypatch: pytest.MonkeyPatch, tmp_path: Path):
    """R2, audit A: a person named only as somebody's parent, and one whose own row is not held, both have kin in the panel."""
    monkeypatch.setattr(gate, "pedigree_of", lambda panel: PEDIGREE)
    panel = held_panel(tmp_path / "all", ["NA12891", "NA12892", "CHILD", "HALF_SIBLING", "P1"])
    assert gate.kin_in_panel(panel, gate.PEOPLE["HG001"]) == {"NA12891", "NA12892", "CHILD"}
    assert gate.kin_in_panel(panel, gate.PEOPLE["HG002"]) == {"HALF_SIBLING"}
    assert gate.kin_in_panel(panel, gate.PEOPLE["HG005"]) == frozenset()


def test_hg001s_parents_are_left_out_even_where_the_table_does_not_say_they_are(monkeypatch: pytest.MonkeyPatch, tmp_path: Path):
    monkeypatch.setattr(gate, "pedigree_of", lambda panel: PEDIGREE.with_columns(pl.lit(None, pl.String).alias("father"), pl.lit(None, pl.String).alias("mother")))
    panel = held_panel(tmp_path / "all", ["NA12878", "NA12891", "NA12892", "P1"])
    assert gate.kin_in_panel(panel, gate.PEOPLE["HG001"]) == {"NA12878", "NA12891", "NA12892"}


def test_a_panel_still_holding_a_relative_is_refused(monkeypatch: pytest.MonkeyPatch, tmp_path: Path):
    monkeypatch.setattr(gate, "pedigree_of", lambda panel: PEDIGREE)
    base = held_panel(tmp_path / "base", ["NA12878", "NA12891", "NA12892", "CHILD", "P1"])

    def without(left: list[str], out: Path) -> Path:
        def make(panel, folder, *, exclude, contigs, **_):
            assert exclude == ["CHILD", "NA12878", "NA12891", "NA12892"] and contigs == ["22"]
            held_panel(folder, left)

        monkeypatch.setattr(gate, "subset_panel", make)
        monkeypatch.setattr(gate, "open_panel", lambda folder: SimpleNamespace(people=folder / "people.parquet"))
        return gate.panel_without(base, "HG001", ["22"], out, 1)

    assert without(["P1"], tmp_path / "good").is_dir()
    with pytest.raises(ValueError, match="still holds 1 of the 4"):
        without(["P1", "NA12892"], tmp_path / "bad")
    assert gate.panel_without(base, "HG005", ["22"], tmp_path / "good", 1) == base.folder


# --- score and report ----------------------------------------------------------------------------------------------------


@pytest.fixture
def scored_runs(tmp_path: Path) -> SimpleNamespace:
    """Every run of the registered plan as `run` leaves it, about 40 blocks of 1 cM a person; the control's joins turn at half the places."""
    out, places, draw = tmp_path / "out", 4001, random.Random(3)
    genetic_map = tmp_path / "plink.map"
    genetic_map.write_text(f"chr22 . 0 {FIRST - 1_000_000}\nchr22 . 200 {FIRST + 99_000_000}\n")
    maps = gate.map_digest(genetic_map)
    panel = {name: SimpleNamespace(name="p", release="1", digest=name) for name in ("base", "scrambled")}
    disputed = [i for i in range(1, places) if i % 10 == 0]
    clear = [i for i in range(1, places) if i % 10]
    errors = {False: {*disputed[::3], *clear[99::100]}, True: {i for i in range(1, places) if draw.random() < 0.5}}
    for seed, person in enumerate(gate.PEOPLE):
        made = {control: synthetic_run(places, switches=turns, disputes=dict.fromkeys(disputed, 8), seed=seed) for control, turns in errors.items()}
        truth = made[False][2]
        write_prepared(out, person, ["22"], pl.concat([truth.with_columns(pl.lit(name).alias("key")) for name, _ in gate.PEOPLE[person].keys]))
        for planned in (one for one in gate.Plan().runs() if one.person == person):
            joins, sites, _ = made[planned.control]
            folder = out / planned.folder
            folder.mkdir(parents=True)
            joins.write_parquet(folder / "joins.parquet")
            sites.write_parquet(folder / "sites.parquet")
            key = gate.run_key(
                planned, made=gate.prepared(out, person, ["22"]), base=panel["base"], clean=panel["base"], used=panel["scrambled" if planned.control else "base"],
                engine=SimpleNamespace(name=planned.engine, version="1", sha256="a"), maps=maps, behaviour="b", threads=2, memory_gb=8.0,
            )
            gate.complete(folder, {"key": key, "seconds": 10.0, "program_runs": 13, "program_seconds": 9.0, "peak_memory_mb": 100.0, "sent": places, "retries": 0})

    def score(*more: str):
        return CliRunner().invoke(gate.app, ["score", str(out), "--map", str(genetic_map), *more])

    def decisions(folder: str = "score") -> dict[str, str]:
        return {one["engine"]: one["decision"] for one in json.loads((out / folder / "decision.json").read_text())["decisions"]}

    return SimpleNamespace(out=out, map=genetic_map, score=score, decisions=decisions)


def test_the_report_opens_with_the_decision_and_names_no_place(scored_runs: SimpleNamespace):
    """The two commands on files: the decision and its line first, no position and no phase set anywhere."""
    out = scored_runs.out
    result = scored_runs.score()
    assert result.exit_code == 0, result.exception
    assert scored_runs.decisions() == {"glimpse2": "offered", "beagle": "offered"}
    calibration = pl.read_parquet(out / "score" / "calibration-beagle.parquet")
    assert calibration.schema == JOIN_CALIBRATION and calibration.select("engine", "engine_sha256", "panel", "silence_as_reference", "repeats").unique().rows() == [("beagle", "a", "p 1", False, 12)]

    assert CliRunner().invoke(gate.app, ["report", str(out)], catch_exceptions=False).exit_code == 0
    text = (out / "report.md").read_text()
    assert text.index("offered") < text.index("## ")
    assert not any(str(FIRST + i * STEP) in text for i in range(4001))
    for title in ("misplaced places and lasting switches", "with an insertion or deletion apart", "with a very rare allele apart"):
        assert f"Reported only: {title}" in text or f"Reported only: single {title}" in text or f"Reported only: wrong joins {title}" in text


def test_a_missing_run_leaves_its_engine_undecided_and_the_exploratory_one_decides_nothing(scored_runs: SimpleNamespace):
    plan = gate.Plan()
    (scored_runs.out / plan.exploratory()[0].folder / "run.json").unlink()
    assert scored_runs.score().exit_code == 0
    assert scored_runs.decisions() == {"glimpse2": "offered", "beagle": "offered"}
    lost = next(one for one in plan.deciding() if one.engine == "beagle" and not one.control)
    (scored_runs.out / lost.folder / "run.json").unlink()
    assert scored_runs.score().exit_code == 0
    assert scored_runs.decisions() == {"glimpse2": "offered", "beagle": "not decided"}
    assert not (scored_runs.out / "score" / "calibration-beagle.parquet").exists()


def test_a_subset_is_scored_apart_and_offers_nothing(scored_runs: SimpleNamespace):
    """The registered scoring and its report stay as they were."""
    assert scored_runs.score().exit_code == 0
    kept = (scored_runs.out / "score" / "decision.json").read_text()
    assert scored_runs.score("--engine", "beagle").exit_code == 0
    assert scored_runs.score("--person", "HG001", "--person", "HG002").exit_code == 0
    assert set(scored_runs.decisions("score-exploratory").values()) == {"exploratory"}
    assert not list((scored_runs.out / "score-exploratory").glob("calibration*"))
    assert (scored_runs.out / "score" / "decision.json").read_text() == kept
    assert CliRunner().invoke(gate.app, ["report", str(scored_runs.out), "--exploratory"], catch_exceptions=False).exit_code == 0
    assert "Exploratory: this is not the registered plan" in (scored_runs.out / "report-exploratory.md").read_text()


@pytest.mark.parametrize(
    ("control", "name", "value"),
    [
        (False, "engine_sha256", "b"), (True, "engine_sha256", "b"), (True, "behaviour", "other"), (True, "base_panel_digest", "other"), (True, "threads", 3), (False, "clean_panel_digest", "other"),
        (False, "repeats", 3), (False, "seed", 2), (True, "panel_digest", "base"), (True, "input_sha256", "other"),
    ],
)
def test_runs_that_are_not_one_experiment_are_not_scored(scored_runs: SimpleNamespace, control: bool, name: str, value: object):
    """Audit A: main runs and controls are held to each other, not each kind to itself."""
    path = scored_runs.out / next(one for one in gate.Plan().deciding() if one.control == control).folder / "run.json"
    record = json.loads(path.read_text())
    assert record["key"][name] != value
    record["key"][name] = value
    path.write_text(json.dumps(record))
    result = scored_runs.score()
    assert isinstance(result.exception, ValueError) and name in str(result.exception)


def test_a_join_missing_from_a_run_is_noticed(scored_runs: SimpleNamespace):
    """Recheck of audit A, both guards: the digest of the file, and, where a run itself lost the join, the places of the set."""
    folder = scored_runs.out / next(one for one in gate.Plan().deciding() if not one.control).folder
    joins, record = pl.read_parquet(folder / "joins.parquet"), json.loads((folder / "run.json").read_text())
    joins.filter(pl.col("row_b") != 10).write_parquet(folder / "joins.parquet")
    assert "not the ones it wrote" in str(scored_runs.score().exception)
    gate.complete(folder, record)
    assert "1 are missing and 0 join others" in str(scored_runs.score().exception)
    joins.write_parquet(folder / "joins.parquet")
    gate.complete(folder, record)
    assert scored_runs.score().exit_code == 0


def test_the_joins_of_a_set_are_its_neighbouring_places():
    joins, sites, _ = synthetic_run(20, unphased={4, 12})
    gate.check_joins(joins, sites)
    broken = sites.with_columns(pl.when(pl.col("row") >= 8).then(pl.lit("second")).otherwise("phase_set").alias("phase_set")).with_columns(pl.when("phased").then("phase_set").alias("phase_set"))
    with pytest.raises(ValueError, match="1[0-9]* are missing"):
        gate.check_joins(joins, broken)
    gate.check_joins(joins.filter(pl.col("row_b") != 8).with_columns(pl.when(pl.col("row_b") > 8).then(pl.lit("second")).otherwise("phase_set").alias("phase_set")), broken)
    for wrong in (joins.filter(pl.col("row_b") != 19), pl.concat([joins, joins.tail(1)]), joins.with_columns(pl.when(pl.col("row_b") == 6).then(3).otherwise("row_a").cast(pl.UInt32).alias("row_a"))):
        with pytest.raises(ValueError, match="not the neighbouring places"):
            gate.check_joins(wrong, sites)


def test_scoring_reads_the_map_and_the_files_the_runs_were_made_with(scored_runs: SimpleNamespace):
    text = scored_runs.map.read_text()
    scored_runs.map.write_text(text.replace(" 200 ", " 300 "))
    assert "map_digest" in str(scored_runs.score().exception)
    scored_runs.map.write_text(text)
    assert scored_runs.score().exit_code == 0
    truth = gate.truth_path(scored_runs.out, "HG002")
    pl.read_parquet(truth).with_columns(~pl.col("first_is_alt")).write_parquet(truth)
    assert "not the ones `prepare` wrote" in str(scored_runs.score().exception)
