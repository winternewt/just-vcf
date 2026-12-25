"""Gate C2's scoring (scripts/imputation_phasing_gate.py) on synthetic people whose phase, and whose planted switch errors, are known.

Nothing here runs an engine. A synthetic run is written from the truth with a switch planted at chosen joins, so every
expected count comes from what was planted. The rule's parts each have a control that must come out the other way.
"""

import gzip
import importlib.util
import itertools
import json
import random
import sys
from pathlib import Path
from types import SimpleNamespace

import polars as pl
import pytest
from typer.testing import CliRunner

from just_vcf import load
from just_vcf.bgzf import BgzfWriter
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
    )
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


def person_joins(person: str, places: int, wrong_every: int, *, disputed_every: int = 10, seed: int = 1) -> pl.DataFrame:
    """Scored joins of one person: every `disputed_every`-th is disputed by 8 repeats and wrong every third time; of the
    others every `wrong_every`-th is wrong. Blocks of 200 joins."""
    disputed = [i for i in range(1, places) if i % disputed_every == 0]
    clear = [i for i in range(1, places) if i % disputed_every]
    switches = {*disputed[::3], *(clear[wrong_every - 1 :: wrong_every] if wrong_every else [])}
    joins, sites, truth = synthetic_run(places, switches=switches, disputes=dict.fromkeys(disputed, 8), seed=seed)
    return gate.score_joins(joins, sites, truth, (KEY,)).with_columns(
        pl.lit(person).alias("person"), pl.lit("stub").alias("engine"), pl.lit("1").alias("engine_version"), pl.lit("stated").alias("setting"), pl.lit(REPEATS).alias("asked"),
        ((pl.col("pos_b") - FIRST) // 1_000_000).cast(pl.Int64).alias("block"), gate.distance_class().alias("distance_class"), gate.band().alias("band"),
    )


def people_joins(wrong_every: dict[str, int], places: int = 4001) -> pl.DataFrame:
    return pl.concat([person_joins(person, places, every, seed=i) for i, (person, every) in enumerate(wrong_every.items())])


def one_cell(quality: int | None) -> pl.DataFrame:
    return pl.DataFrame([{"min_agree_share": 0.0, "max_distance": 2**32 - 1, "min_maf": 0.0, "joins": 1, "wrong": 0, "quality": quality}], schema=JOIN_CALIBRATION)


def control_joins(people: list[str], wrong_share: float) -> pl.DataFrame:
    """A control whose joins are wrong at `wrong_share`, evenly spread."""
    parts = []
    for person in people:
        whole = person_joins(person, 2001, 0)
        parts.append(whole.with_columns(((pl.int_range(pl.len()) * wrong_share).floor() != ((pl.int_range(pl.len()) + 1) * wrong_share).floor()).alias("wrong")))
    return pl.concat(parts)


def test_the_rotation_never_fits_on_the_person_it_judges():
    """P3: the fit of each fold is given every other person's joins, all of them, and none of the person's own."""
    people = {"A": 40, "B": 50, "C": 0}
    joins = people_joins(people, places=501)
    expected = {name: (part.height, int(part["wrong"].sum())) for (name,), part in joins.partition_by("person", as_dict=True).items()}
    seen = []

    def recording(table: pl.DataFrame, **named: object) -> pl.DataFrame:
        assert named == {"engine": "stub", "engine_version": "1", "repeats": REPEATS}
        seen.append((table.height, int((~table["right"]).sum())))
        return one_cell(len(seen))

    rotated = gate.held_out(joins, recording)
    names = sorted(people)
    assert seen == [tuple(sum(expected[other][i] for other in names if other != name) for i in (0, 1)) for name in names]
    assert len(set(seen)) == len(names), "the folds must differ, or this test could not tell them apart"
    stated = dict(rotated.group_by("person").agg(pl.col("stated").unique()).iter_rows())
    assert stated == {name: [i] for i, name in enumerate(names, start=1)}


def test_the_rotation_needs_more_than_one_person():
    with pytest.raises(ValueError, match="at least two people"):
        gate.held_out(people_joins({"A": 40}, places=101), lambda table, **_: one_cell(10))


def test_a_level_is_met_missed_or_open_by_its_interval():
    """The three verdicts, each from a promise the planted share keeps, breaks, or cannot settle."""
    joins = people_joins({"A": 50}, places=4001).filter(pl.col("agree") == REPEATS)
    share = joins["wrong"].mean()

    def verdict(rows: pl.DataFrame, quality: int) -> str:
        judged = gate.verdicts(rows.with_columns(pl.lit(quality, pl.UInt16).alias("stated")))
        assert judged["promised"].item() == pytest.approx(10 ** (-quality / 10))
        assert judged["limit"].item() == pytest.approx(gate.LIMIT_FACTOR * judged["promised"].item())
        assert judged["low"].item() <= rows["wrong"].mean() <= judged["high"].item()
        return judged["verdict"].item()

    assert share == pytest.approx(0.02, abs=0.001)
    assert verdict(joins, 17) == "met"  # promises 2.0%, allows 4.0%
    assert verdict(joins, 23) == "missed"  # promises 0.5%, allows 1.0%
    assert verdict(joins, 20) == "open"  # promises 1.0%, allows 2.0%: the share itself


def test_a_level_with_few_joins_and_no_error_is_open_and_not_met():
    joins = person_joins("A", 4001, 0).filter(pl.col("agree") == REPEATS)
    few = joins.head(20).with_columns(pl.lit(20, pl.UInt16).alias("stated"))
    assert few["wrong"].sum() == 0
    assert gate.verdicts(few)["verdict"].to_list() == ["open"]
    many = joins.with_columns(pl.lit(20, pl.UInt16).alias("stated"))
    assert gate.verdicts(many)["verdict"].to_list() == ["met"]


def test_errors_gathered_in_few_blocks_widen_the_interval():
    """The same count of errors, spread over the blocks or packed into one: joins of a block are not independent."""
    joins = person_joins("A", 4001, 0).filter(pl.col("agree") == REPEATS).with_row_index("i")
    spread = joins.with_columns((pl.col("i") % 60 == 0).alias("wrong"))
    packed = joins.with_columns((pl.col("i") < spread["wrong"].sum()).alias("wrong"))
    one, other = (gate.with_interval(frame, ["person"]).row(0, named=True) for frame in (spread, packed))
    assert one["wrong"] == other["wrong"] and one["blocks"] == other["blocks"]
    assert other["high"] - other["low"] > 2 * (one["high"] - one["low"])
    assert other["low"] <= other["share"] <= other["high"]


def test_a_join_takes_the_cell_the_contract_names():
    """The smallest distance that holds it, then the highest frequency and agreement it reaches; a cell without a quality states none."""
    grid = [(1.0, 1_000, 0.05, 30), (0.5, 1_000, 0.05, 12), (0.0, 1_000, 0.0, None), (0.9, 10_000, 0.05, 20), (0.0, 10_000, 0.0, 5)]
    table = pl.DataFrame(
        [{"min_agree_share": share, "max_distance": distance, "min_maf": maf, "joins": 1, "wrong": 0, "quality": quality} for share, distance, maf, quality in grid], schema=JOIN_CALIBRATION
    )
    cases = [(12, 12, 1_000, 0.05, 30), (11, 12, 999, 0.3, 12), (12, 12, 500, 0.01, None), (12, 12, 1_001, 0.05, 20), (6, 12, 5_000, 0.05, 5), (12, 12, 10_001, 0.3, None), (0, 0, 500, 0.3, None)]
    joins = pl.DataFrame(
        [{"agree": agree, "repeats": repeats, "distance": distance, "min_maf": maf} for agree, repeats, distance, maf, _ in cases], schema={name: JOINS[name] for name in ("agree", "repeats", "distance", "min_maf")}
    )
    assert gate.stated_quality(joins, table).to_list() == [case[-1] for case in cases]


# --- the decision ------------------------------------------------------------------------------------------


def test_people_alike_get_levels_offered_and_one_unlike_person_gets_none():
    """Gate C2 end to end with the package's own fit. The control: the same people, one of them with ten times the errors."""
    names = ["A", "B", "C"]
    control = control_joins(names, 0.5)
    alike = gate.evaluate(people_joins({"A": 50, "B": 50, "C": 50}), control, names, [])
    assert alike["decision"] == "offered", alike["line"]
    offered = alike["levels"].filter("offered")
    assert offered.height and (offered["offered_as"] <= offered["level"]).all()
    assert set(alike["calibration"]["quality"].drop_nulls()) == set(offered["offered_as"])

    unlike = gate.evaluate(people_joins({"A": 50, "B": 50, "C": 5}), control, names, [])
    faults = " ".join(unlike["levels"].filter(~pl.col("offered"))["why_not"])
    assert "missed on C" in faults
    top = unlike["levels"].sort("level", descending=True).row(0, named=True)
    assert not top["offered"]
    assert top["offered_as"] is None


def test_a_control_that_is_no_coin_toss_withholds_everything():
    """TP2: one person outside 45% to 55% is enough, and no calibration is then left to use."""
    names = ["A", "B", "C"]
    joins = people_joins({"A": 50, "B": 50, "C": 50})
    for share in (0.40, 0.60):
        control = pl.concat([control_joins(["A", "B"], 0.5), control_joins(["C"], share)])
        result = gate.evaluate(joins, control, names, [])
        assert (result["decision"], result["line"][:6]) == ("not offered", "line 2")
        assert result["line"].endswith("on C")
        assert result["calibration"]["quality"].null_count() == result["calibration"].height
    assert gate.evaluate(joins, control_joins(["A", "B"], 0.5), names, [])["line"].endswith("on C")


def test_missing_runs_leave_the_decision_open():
    result = gate.evaluate(people_joins({"A": 50, "B": 50}), control_joins(["A", "B"], 0.5), ["A", "B"], ["runs/C"])
    assert (result["decision"], result["line"][:6]) == ("not decided", "line 1")


def test_a_final_level_is_offered_only_where_every_fold_stated_and_met_it():
    joins = pl.concat([person_joins(name, 101, 0).with_columns(pl.lit(stated, pl.UInt16).alias("stated")) for name, stated in (("A", 21), ("B", 18), ("C", 25))])
    judged = pl.DataFrame({"person": ["A", "B", "C"], "stated": [21, 18, 25], "verdict": ["met"] * 3}, schema_overrides={"stated": pl.UInt16})
    people = ["A", "B", "C"]
    assert gate.offered_levels(joins, judged, one_cell(23), people).select("level", "offered", "offered_as").rows() == [(23, True, 18)]
    for verdict in ("open", "missed"):
        one_bad = judged.with_columns(pl.when(pl.col("person") == "B").then(pl.lit(verdict)).otherwise("verdict").alias("verdict"))
        assert gate.offered_levels(joins, one_bad, one_cell(23), people).select("offered", "why_not").rows() == [(False, f"Q18 {verdict} on B")]
    unstated = joins.with_columns(pl.when(pl.col("person") == "C").then(None).otherwise("stated").alias("stated"))
    assert gate.offered_levels(unstated, judged, one_cell(23), people)["offered"].to_list() == [False]
    assert gate.offered_levels(joins.filter(pl.col("person") != "C"), judged, one_cell(23), people)["why_not"].to_list() == ["no joins of C"]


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


def test_the_separation_is_one_for_a_perfect_rank_and_a_half_for_none():
    frame = pl.DataFrame({"engine": "stub", "setting": "stated", "person": "A", "repeats": 12, "agree": [12, 12, 2, 3], "wrong": [False, False, True, True]})
    assert gate.separation(frame)["wrong_ranks_below_right"].item() == 1.0
    assert gate.separation(frame.with_columns(pl.lit(7).alias("agree")))["wrong_ranks_below_right"].item() == 0.5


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
    assert calls["phased"].explode().fill_null(False).any() is False
    assert calls["phase_sets"].explode().drop_nulls().is_empty()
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


# --- run ------------------------------------------------------------------------------------------------------------


@pytest.fixture
def stubbed(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> SimpleNamespace:
    """The `run` command with the package's parts stubbed: what is under test is which runs are made, and when again."""
    out = tmp_path / "out"
    (out / "people").mkdir(parents=True)
    for person in gate.PEOPLE:
        gate.facet_path(out, person).write_text(person)
    people = tmp_path / "people.parquet"
    pl.DataFrame({"sample": ["P1"]}, schema_overrides=dict(PANEL_PEOPLE)).write_parquet(people)
    state = SimpleNamespace(out=out, calls=[], engine_sha256="a", failing=set())

    def phase(loaded, panel, engine, **named):
        state.calls.append((loaded, engine.name, *named["contigs"], named["silence_as_reference"], named["repeats"], panel.folder.name))
        joins, sites, _ = synthetic_run(5)
        done = loaded not in state.failing
        contig = SimpleNamespace(chrom=named["contigs"][0], state=ContigState.DONE if done else ContigState.FAILED, reason=None, sent=5, returned=5,
                                 runs=[SimpleNamespace(peak_memory_mb=1.0, seconds=1.0)] * (1 + named["repeats"]))
        chrom = pl.lit(named["contigs"][0]).alias("chrom")
        return SimpleNamespace(joins=joins.with_columns(chrom), sites=sites.with_columns(chrom), record=SimpleNamespace(contigs=[contig], engine_version="1", settings={}, warnings=()))

    panel_at = lambda folder: SimpleNamespace(folder=folder, digest=f"digest-of-{folder.name}", people=people, contigs={"21": None, "22": None})  # noqa: E731
    monkeypatch.setattr(gate, "phase_from_panel", phase)
    monkeypatch.setattr(gate, "open_panel", panel_at)
    monkeypatch.setattr(gate, "scramble_panel", lambda panel, to, *, seed: to.mkdir())
    monkeypatch.setattr(gate, "read_facet", lambda path, reference: path.read_text())
    monkeypatch.setattr(gate, "make_engine", lambda name, programs: SimpleNamespace(name=name, version="1", sha256=state.engine_sha256))
    monkeypatch.setattr(gate, "GeneticMap", SimpleNamespace(from_plink=lambda path: None))
    genetic_map = tmp_path / "map"
    genetic_map.write_text("")

    def invoke(*more: str):
        state.calls.clear()
        return CliRunner().invoke(gate.app, ["run", str(out), "--panel", str(tmp_path / "panel"), "--map", str(genetic_map), "--bin", str(tmp_path), "--engine", "beagle", "--contig", "21", "--contig", "22", *more])

    state.invoke = invoke
    return state


def test_a_finished_run_is_made_once_and_again_only_when_its_inputs_change(stubbed: SimpleNamespace):
    first = stubbed.invoke()
    assert first.exit_code == 0, first.output
    main = [call for call in stubbed.calls if not call[-1].endswith("-scrambled-1")]
    control = [call for call in stubbed.calls if call[-1].endswith("-scrambled-1")]
    assert len(set(main)) == len(main) == len(gate.PEOPLE) * 2 * len(gate.SETTINGS)
    assert {call[2] for call in control} == {gate.CONTROL_CONTIG} and len(control) == len(gate.PEOPLE) * len(gate.SETTINGS)
    assert {call[4] for call in main} == {gate.REPEATS}

    assert stubbed.invoke().exit_code == 0 and stubbed.calls == []
    gate.facet_path(stubbed.out, "HG005").write_text("HG005 changed")
    stubbed.invoke()
    assert {call[0] for call in stubbed.calls} == {"HG005 changed"} and len(stubbed.calls) == 3 * len(gate.SETTINGS)
    stubbed.engine_sha256 = "b"
    stubbed.invoke()
    assert len(stubbed.calls) == len(main) + len(control)


def test_a_failed_run_is_said_and_tried_again_and_the_others_stand(stubbed: SimpleNamespace):
    stubbed.failing = {"HG001"}
    assert stubbed.invoke().exit_code == 1
    stubbed.failing = set()
    assert stubbed.invoke().exit_code == 0
    assert {call[0] for call in stubbed.calls} == {"HG001"}


def test_a_panel_still_holding_a_relative_is_refused(monkeypatch: pytest.MonkeyPatch, tmp_path: Path):
    """R2: HG001 is in the panel as NA12878, with both parents."""
    people = pl.DataFrame(
        [{"sample": "NA12878", "father": "NA12891", "mother": "NA12892"}, {"sample": "NA12891"}, {"sample": "NA12892"}, {"sample": "P1"}], schema=PANEL_PEOPLE
    )
    people.write_parquet(tmp_path / "all.parquet")
    base = SimpleNamespace(folder=tmp_path / "base", digest="0" * 64, people=tmp_path / "all.parquet")

    def subset(left: list[str], out: Path) -> Path:
        def make(panel, folder, *, exclude, relatives, threads):
            assert exclude == ["NA12878"] and relatives
            folder.mkdir()
            people.filter(pl.col("sample").is_in(left)).write_parquet(folder / "people.parquet")

        monkeypatch.setattr(gate, "subset_panel", make)
        monkeypatch.setattr(gate, "open_panel", lambda folder: SimpleNamespace(people=folder / "people.parquet"))
        return gate.panel_without(base, "HG001", out, 1)

    assert subset(["P1"], tmp_path / "good").is_dir()
    with pytest.raises(ValueError, match="still holds 1 of the 3"):
        subset(["P1", "NA12892"], tmp_path / "bad")
    assert gate.panel_without(base, "HG002", tmp_path / "good", 1) == base.folder


# --- score and report ----------------------------------------------------------------------------------------------------


def write_runs(out: Path, wrong_every: dict[str, int], places: int = 4001) -> None:
    """Run files as `run` leaves them, for one engine: the control's joins turn at half the places."""
    draw = random.Random(3)
    for seed, person in enumerate(gate.PEOPLE):
        disputed = [i for i in range(1, places) if i % 10 == 0]
        clear = [i for i in range(1, places) if i % 10]
        every = wrong_every[person]
        runs = {False: {*disputed[::3], *clear[every - 1 :: every]}, True: {i for i in range(1, places) if draw.random() < 0.5}}
        for planned in gate.planned_runs([person], ["glimpse2"], ["22"], "22"):
            joins, sites, truth = synthetic_run(places, switches=runs[planned.control], disputes=dict.fromkeys(disputed, 8), seed=seed)
            folder = out / planned.folder
            folder.mkdir(parents=True)
            joins.write_parquet(folder / "joins.parquet")
            sites.write_parquet(folder / "sites.parquet")
            key = {"engine_version": "1", "engine_sha256": "a", "repeats": 0 if planned.control else REPEATS, "base_panel_digest": "p", "map_digest": "m"}
            record = {"key": key, "engine_version": "1", "code": "c", "threads": 2, "seconds": 10.0, "program_runs": 13, "program_seconds": 9.0, "peak_memory_mb": 100.0, "sent": places}
            (folder / "run.json").write_text(json.dumps(record))
        (out / "truth").mkdir(exist_ok=True)
        keys = [name for name, _ in gate.PEOPLE[person].keys]
        pl.concat([truth.with_columns(pl.lit(name).alias("key")) for name in keys]).write_parquet(out / "truth" / f"{person}.parquet")


def test_the_report_opens_with_the_decision_and_names_no_place(tmp_path: Path):
    """The two commands on files: the decision and its line first, no position and no phase set anywhere."""
    out = tmp_path / "out"
    write_runs(out, dict.fromkeys(gate.PEOPLE, 50))
    genetic_map = tmp_path / "plink.map"
    genetic_map.write_text(f"chr22 . 0 {FIRST - 1_000_000}\nchr22 . 100 {FIRST + 99_000_000}\n")
    options = ["--engine", "glimpse2", "--contig", "22"]
    scored = CliRunner().invoke(gate.app, ["score", str(out), "--map", str(genetic_map), *options], catch_exceptions=False)
    assert scored.exit_code == 0
    decisions = json.loads((out / "score" / "decision.json").read_text())["decisions"]
    assert {(one["setting"], one["decision"]) for one in decisions} == {(setting, "offered") for setting in gate.SETTINGS.values()}

    assert CliRunner().invoke(gate.app, ["report", str(out)], catch_exceptions=False).exit_code == 0
    text = (out / "report.md").read_text()
    assert text.index("offered") < text.index("## ")
    assert all(one["line"] in text for one in decisions)
    assert not any(str(FIRST + i * STEP) in text for i in range(4001))

    # A missing run leaves its setting undecided, and only its own.
    planned = gate.planned_runs(["HG005"], ["glimpse2"], ["22"], "22")
    lost = next(one for one in planned if one.silence and not one.control)
    (out / lost.folder / "run.json").unlink()
    CliRunner().invoke(gate.app, ["score", str(out), "--map", str(genetic_map), *options], catch_exceptions=False)
    decisions = {one["setting"]: one["decision"] for one in json.loads((out / "score" / "decision.json").read_text())["decisions"]}
    assert decisions == {gate.SETTINGS[False]: "offered", gate.SETTINGS[True]: "not decided"}


def test_runs_of_two_engine_builds_are_not_scored_together(tmp_path: Path):
    out = tmp_path / "out"
    write_runs(out, dict.fromkeys(gate.PEOPLE, 50), places=101)
    planned = gate.planned_runs(gate.PEOPLE, ["glimpse2"], ["22"], "22")
    path = out / next(one for one in planned if not one.control).folder / "run.json"
    record = json.loads(path.read_text())
    record["key"]["engine_sha256"] = "b"
    path.write_text(json.dumps(record))
    genetic_map = SimpleNamespace(cm=lambda chrom, positions: positions.cast(pl.Float64) / 1e6)
    with pytest.raises(ValueError, match="cannot be scored together"):
        gate.read_runs([one for one in planned if not one.control], out, genetic_map)


def test_a_large_level_with_no_error_is_open_unless_the_highest_quality_is_limited():
    """What the rule does with a perfect level, written down: `MAX_QUALITY` is the way out, and it only ever promises less."""
    names = ["A", "B", "C"]
    clean = people_joins(dict.fromkeys(names, 0)).filter(pl.col("agree") == REPEATS)
    assert clean["wrong"].sum() == 0
    as_it_stands = gate.verdicts(gate.held_out(clean))
    limited = gate.verdicts(gate.held_out(clean, max_quality=25))
    assert set(as_it_stands["verdict"]) == {"open"}
    assert set(limited["verdict"]) == {"met"}
    assert limited["promised"].min() > as_it_stands["promised"].max()
