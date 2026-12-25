"""GLIMPSE2's adapter (`just_vcf.imputation.glimpse`): its commands, its windows, what it refuses, and the links between windows (B1, B2, B6, B7).

The programs are replaced by a stand-in that writes a file as they would, so that `run` is exercised whole; the one test that
runs the real ones needs `JUST_VCF_IMPUTATION_DIR`.
"""

import random
import re
from pathlib import Path
from types import SimpleNamespace

import polars as pl
import pytest

pysam = pytest.importorskip("pysam")

from imputation_fixtures import make_panel  # noqa: E402

from just_vcf.imputation import glimpse  # noqa: E402
from just_vcf.imputation.contract import (  # noqa: E402
    ENGINE_ROWS, PANEL_SITES, TARGET, Engine, EngineError, EngineJob, FailureReason, Panel, PanelContig, ProgramRun, heterozygous, phase_block,
)
from just_vcf.imputation.glimpse import Glimpse2, Ladder, Window, mark_unlinked, windows  # noqa: E402

EVEN = Ladder((1, 60_000_001), (0.0, 60.0))
"""1 cM per million bases."""


# --- synthetic windows --------------------------------------------------------------------------


def _rows(positions: list[int], pairs: list[tuple[int, int]]) -> pl.DataFrame:
    return pl.DataFrame(
        [
            {"chrom": "22", "pos": pos, "ref": "A", "alt": "C", "sent": True, "imputed": False, "hap1": one, "hap2": two, "phased": True, "starts_set": False}
            for pos, (one, two) in zip(positions, pairs, strict=True)
        ],
        schema=ENGINE_ROWS,
    )


def _turned(rows: pl.DataFrame) -> pl.DataFrame:
    return rows.with_columns(hap1=pl.col("hap2"), hap2=pl.col("hap1"))


def _link(before: pl.DataFrame, after: pl.DataFrame) -> pl.DataFrame:
    """Two windows put together as the linking program does it: turn the second where more shared heterozygotes are against than
    for, keep it as it is otherwise, and change over halfway through the shared places."""
    both = before.join(after, on=["pos", "ref", "alt"], how="inner", suffix="_after")
    het = both.filter((pl.col("hap1") != pl.col("hap2")) & (pl.col("hap1_after") != pl.col("hap2_after")))
    same = het.filter(pl.col("hap1") == pl.col("hap1_after")).height
    if same < het.height - same:
        after = _turned(after)
    if both.is_empty():
        return pl.concat([before, after])
    change = both["pos"][both.height // 2]
    return pl.concat([before.filter(pl.col("pos") < change), after.filter(pl.col("pos") >= change)])


def _person(seed: int, places: int, *, het: float = 0.5) -> tuple[list[int], list[tuple[int, int]]]:
    draw = random.Random(seed)
    pairs = [draw.choice([(0, 1), (1, 0)]) if draw.random() < het else draw.choice([(0, 0), (1, 1)]) for _ in range(places)]
    return [1_000 * (i + 1) for i in range(places)], pairs


def _unlinked(rows: pl.DataFrame) -> list[int]:
    return rows.filter(pl.col("starts_set"))["pos"].to_list()


def _sent(rows: pl.DataFrame, copies: dict[int, int] | None = None) -> pl.DataFrame:
    """The target these rows answer: every genotype as it came back, except at the positions of `copies`."""
    own = (pl.col("hap1") + pl.col("hap2")).cast(pl.Int64)
    changed = pl.col("pos").cast(pl.Int64).replace_strict(copies or {-1: -1}, default=None, return_dtype=pl.Int64)
    return rows.with_row_index("source_row").with_columns(copies=pl.coalesce(changed, own)).select(list(TARGET)).cast(dict(TARGET))


# --- what it is and what it refuses -------------------------------------------------------------


def _job(folder: Path, panel: PanelContig, target: pl.DataFrame, **settings: object) -> EngineJob:
    return EngineJob(**({"panel": panel, "target": target, "genetic_map": None, "folder": folder, "impute": False, "seed": 7} | settings))


def _contig(folder: Path, chrom: str = "22") -> PanelContig:
    path = folder / "panel.vcf.gz"
    return PanelContig(chrom=chrom, path=path, index=Path(f"{path}.tbi"), sha256="0" * 64, contig_name=f"chr{chrom}", records=0, dropped={})


def _target(places: int = 3, chrom: str = "22") -> pl.DataFrame:
    return pl.DataFrame(
        [{"chrom": chrom, "pos": 1_000 * (i + 1), "ref": "A", "alt": "C", "copies": 1, "source_row": i} for i in range(places)], schema=TARGET
    )


def test_it_is_an_engine_that_gives_no_haplotype_probabilities() -> None:
    """B2, B8: the interface is met, and the one thing an array needs is declared absent."""
    engine = Glimpse2()
    assert isinstance(engine, Engine)
    assert engine.gives_haplotype_probabilities is False
    assert engine.map_format == "glimpse"


def test_imputing_is_refused_before_anything_is_looked_for(tmp_path: Path) -> None:
    """B8: an array needs per-haplotype probabilities, which this program does not print."""
    with pytest.raises(ValueError, match="per-haplotype"):
        Glimpse2(tmp_path).run(_job(tmp_path, _contig(tmp_path), _target(), impute=True))


@pytest.mark.parametrize("chrom", ["X", "Y", "MT"])
def test_a_contig_a_person_may_have_one_copy_of_is_refused(tmp_path: Path, chrom: str) -> None:
    """B4: 2.1.0 has known faults with one-copy samples."""
    with pytest.raises(EngineError) as refused:
        Glimpse2(tmp_path).run(_job(tmp_path, _contig(tmp_path, chrom), _target(chrom=chrom)))
    assert refused.value.reason is FailureReason.SEX_CHROMOSOME_COPIES


@pytest.mark.parametrize("settings", [{"seed": -1}, {"seed": 2**31}, {"threads": 0}, {"window_cm": 0.0}])
def test_a_setting_the_program_would_not_take_is_refused(tmp_path: Path, settings: dict[str, object]) -> None:
    with pytest.raises(ValueError, match=next(iter(settings)).split("_")[0]):
        Glimpse2(tmp_path).run(_job(tmp_path, _contig(tmp_path), _target(), **settings))


def test_a_missing_program_says_how_to_install_it(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """B2: found on the machine, never fetched unasked."""
    monkeypatch.setenv(glimpse.IMPUTATION_DIR, "")
    for engine in (Glimpse2(), Glimpse2(tmp_path)):
        with pytest.raises(EngineError, match="github.com/odelaneau/GLIMPSE/releases") as missing:
            engine.programs()
        assert missing.value.reason is FailureReason.ENGINE_NOT_FOUND


def test_the_programs_are_looked_for_under_the_imputation_folder(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """B2. The digests are replaced by the stand-in files' own, which is what makes them pass."""
    folder = tmp_path / "bin"
    folder.mkdir()
    for name in glimpse.DIGESTS:
        (folder / name).write_text(f"#!/bin/sh\n# {name}\n")
        (folder / name).chmod(0o755)
    monkeypatch.setenv(glimpse.IMPUTATION_DIR, str(tmp_path))
    with pytest.raises(EngineError) as changed:
        Glimpse2().programs()
    assert changed.value.reason is FailureReason.ENGINE_CHANGED

    monkeypatch.setattr(glimpse, "DIGESTS", {name: glimpse.program_digest(folder / name) for name in glimpse.DIGESTS})
    assert [path.name for path in Glimpse2().programs()] == [glimpse.PHASE_PROGRAM, glimpse.LIGATE_PROGRAM]
    (folder / glimpse.LIGATE_PROGRAM).chmod(0o644)
    with pytest.raises(EngineError, match="chmod") as unusable:
        Glimpse2().programs()
    assert unusable.value.reason is FailureReason.ENGINE_NOT_FOUND


# --- commands -----------------------------------------------------------------------------------


def test_the_command_always_states_seed_threads_regions_and_indels(tmp_path: Path) -> None:
    """B7, and the regions as `chr:start-end`, the only form the program takes."""
    job = _job(tmp_path, _contig(tmp_path), _target(), seed=11, threads=3, genetic_map=tmp_path / "map.gz")
    argv = glimpse.phase_command(Path("/p"), job, sent=tmp_path / "in.vcf.gz", window=Window(1, 101, 900, 1_000), out=tmp_path / "out.vcf.gz")
    value = dict(zip(argv, argv[1:], strict=False))
    assert (value["--seed"], value["--threads"]) == ("11", "3")
    assert (value["--input-region"], value["--output-region"]) == ("chr22:1-1000", "chr22:101-900")
    assert value["--map"] == str((tmp_path / "map.gz").resolve())
    assert "--use-gl-indels" in argv
    assert "--impute-reference-only-variants" not in argv

    without = glimpse.phase_command(
        Path("/p"), job.model_copy(update={"genetic_map": None}), sent=tmp_path / "in.vcf.gz", window=Window(1, 101, 900, 1_000), out=tmp_path / "o"
    )
    assert "--map" not in without
    link = glimpse.ligate_command(Path("/l"), job, listing=tmp_path / "list", out=tmp_path / "out.vcf.gz")
    assert dict(zip(link, link[1:], strict=False))["--seed"] == "11"


# --- the map and the windows --------------------------------------------------------------------


def test_a_map_is_read_and_followed_between_its_rungs(tmp_path: Path) -> None:
    path = tmp_path / "chr.gmap"
    path.write_text("pos\tchr\tcM\n1000\t22\t0\n2000\t22\t1\n5000\t22\t1\n6000\t22\t3\n")
    ladder = glimpse.read_map(path, "22")
    assert ladder.cm_at(1_500) == pytest.approx(0.5)
    assert (ladder.cm_at(1), ladder.cm_at(4_000), ladder.cm_at(9_999)) == (0.0, 1.0, 3.0)
    assert (ladder.pos_at(1.0), ladder.pos_at(2.0), ladder.pos_at(99.0)) == (2_000, 5_500, 6_000)


@pytest.mark.parametrize("body", ["1000\t22\t0\n", "2000\t22\t0\n1000\t22\t1\n", "1000\t22\t0\n2000\t22\tinf\n", "chr22 . 1.4 1000\nchr22 . 1.5 2000\n"])
def test_a_file_that_is_no_such_map_is_refused(tmp_path: Path, body: str) -> None:
    """R5: the checks are `genetic_map`'s own (`tests/test_imputation_genetic_map.py`)."""
    path = tmp_path / "chr.gmap"
    path.write_text("pos\tchr\tcM\n" + body)
    with pytest.raises(ValueError, match="chr.gmap"):
        glimpse.read_map(path, "22")


@pytest.mark.parametrize("contig", ["22", "chr22"])
def test_a_map_of_another_contig_is_refused(tmp_path: Path, contig: str) -> None:
    """R5 (audit A): the program reads past the contig column, so another chromosome's map would be used without a word."""
    path = tmp_path / "chr.gmap"
    path.write_text(f"pos\tchr\tcM\n1000\t{contig}\t0\n2000\t{contig}\t1\n")
    assert glimpse.read_map(path, "22").cm == (0.0, 1.0)
    with pytest.raises(ValueError, match="chromosome 21"):
        glimpse.read_map(path, "21")
    path.write_text(path.read_text() + "3000\t21\t2\n4000\t21\t3\n")
    with pytest.raises(ValueError, match="chromosome 22"):
        glimpse.read_map(path, "22")


def _holds(plan: list[Window], places: list[int]) -> list[set[int]]:
    return [{pos for pos in places if one.buffered_start <= pos <= one.buffered_stop} for one in plan]


@pytest.mark.parametrize("seed", range(6))
def test_windows_cover_the_contig_and_meet_what_the_linking_program_needs(seed: int) -> None:
    """Every base is in one window's own part; neighbours share enough places to be linked; none lies inside another or starts with it; no place is in three."""
    draw = random.Random(seed)
    # crowded and empty stretches, as around a centromere
    spots = [draw.randrange(0, 60) for _ in range(12)]
    places = sorted({draw.choice(spots) * 1_000_000 + draw.randrange(1, 1_000_000) for _ in range(6_000)})
    plan = windows(places, EVEN)
    assert len(plan) > 1
    assert plan[0].start == plan[0].buffered_start == 1
    assert plan[-1].stop == plan[-1].buffered_stop >= places[-1]
    assert all(after.start == before.stop + 1 for before, after in zip(plan, plan[1:], strict=False))
    held = _holds(plan, places)
    assert set().union(*held) == set(places)
    for before, after in zip(held, held[1:], strict=False):
        assert len(before & after) >= glimpse.MIN_SHARED_PLACES
        assert min(before) < min(after)
        assert max(before) < max(after)
    assert all(not (one & third) for one, third in zip(held, held[2:], strict=False))


def test_neighbours_share_the_places_asked_for_where_there_is_room() -> None:
    """Every 10,000 bases a place: half a cM on either side holds 100, so asking for 300 widens the buffers."""
    places = list(range(5_000, 40_000_000, 10_000))
    narrow, wide = (windows(places, EVEN, min_shared=wanted) for wanted in (50, 300))
    assert [one.start for one in narrow] == [one.start for one in wide]
    for plan, wanted in ((narrow, 50), (wide, 300)):
        held = _holds(plan, places)
        assert all(len(before & after) >= wanted for before, after in zip(held, held[1:], strict=False))
    assert wide[1].buffered_start < narrow[1].buffered_start


def test_borders_come_from_the_map_and_never_from_a_place() -> None:
    """B6: regions are program arguments, so they must not say where the person differs from the reference."""
    grid = {EVEN.pos_at(step * 4.0) for step in range(1, 16)}
    middles = random.Random(3)
    for _ in range(4):
        places = sorted(middles.sample(range(1, 60_000_000), 5_000))
        assert {one.start for one in windows(places, EVEN)[1:]} <= grid


def test_few_places_are_phased_in_one_window() -> None:
    """B1: a border goes where a window would hold too little to be phased by itself."""
    places = list(range(1_000_000, 50_000_000, 200_000))
    assert len(windows(places, EVEN)) == 1
    assert len(windows(places, EVEN, min_places=20, min_shared=5)) > 1


def test_a_region_bounds_the_windows() -> None:
    region = (20_000_001, 30_000_000)
    places = list(range(20_000_500, 30_000_000, 2_000))
    plan = windows(places, EVEN, region=region)
    assert (plan[0].buffered_start, plan[-1].buffered_stop) == region
    assert len(plan) > 1


def test_places_all_inside_a_neighbour_drop_the_border() -> None:
    """The places crowd at one border: without the check the two windows would hold the same ones, which the linking program refuses."""
    places = list(range(3_900_000, 4_100_000, 100))
    plan = windows(places, EVEN)
    assert len(plan) == 1


# --- links --------------------------------------------------------------------------------------


@pytest.mark.parametrize("seed", range(5))
@pytest.mark.parametrize("turn", [False, True])
def test_a_link_backed_by_shared_heterozygotes_stands(seed: int, turn: bool) -> None:
    """The program may return a window either way round; linked, the phase is the person's all along."""
    positions, pairs = _person(seed, 100)
    whole = _rows(positions, pairs)
    before, after = whole[:60], whole[40:]
    after = _turned(after) if turn else after
    linked = _link(before, after)
    marked = mark_unlinked(linked, [before, after], _sent(linked))
    assert _unlinked(marked) == []
    assert marked["hap1"].to_list() == whole["hap1"].to_list()


@pytest.mark.parametrize("turn", [False, True])
def test_without_a_shared_heterozygote_the_next_one_starts_anew(turn: bool) -> None:
    """The heart of it: the linking program joins such windows all the same. Whichever way round the second one came, the join is a guess."""
    positions, pairs = _person(4, 100)
    pairs = [(1, 1) if 40 <= i < 60 else pair for i, pair in enumerate(pairs)]
    whole = _rows(positions, pairs)
    before, after = whole[:60], whole[40:]
    after = _turned(after) if turn else after
    first_after = whole.filter((pl.col("pos") > positions[59]) & (pl.col("hap1") != pl.col("hap2")))["pos"][0]
    marked = mark_unlinked(_link(before, after), [before, after], _sent(_link(before, after)))
    assert _unlinked(marked) == [first_after]
    assert marked.drop("starts_set").equals(_link(before, after).drop("starts_set"))  # `phased` is the engine's word and stays

    blocks = marked.with_columns(phase_block())
    assert blocks.filter(pl.col("pos") < first_after)["phase_block"].unique().to_list() == [0]
    assert blocks.filter(pl.col("pos") >= first_after)["phase_block"].unique().to_list() == [1]


def test_windows_that_disagree_leave_the_one_answer_each_side_took() -> None:
    """As many shared heterozygotes for as against. Where they change over, the earlier window gave the join itself, so it stands."""
    positions = [1_000 * (i + 1) for i in range(8)]
    before = _rows(positions[:6], [(0, 1)] * 6)
    after = _rows(positions[2:], [(1, 0), (1, 0), (0, 1), (0, 1), (0, 1), (0, 1)])
    assert _unlinked(mark_unlinked(_link(before, after), [before, after], _sent(_link(before, after)))) == []


def test_a_join_both_windows_contradict_is_cut() -> None:
    """The control for the turn itself: two windows opposite throughout, put together without turning the second."""
    positions = [1_000 * (i + 1) for i in range(8)]
    before, after = _rows(positions[:6], [(0, 1)] * 6), _rows(positions[2:], [(1, 0)] * 6)
    assert _unlinked(mark_unlinked(_link(before, after), [before, after], _sent(_link(before, after)))) == []
    assert _unlinked(mark_unlinked(pl.concat([before[:4], after[2:]]), [before, after], _sent(before[:4].vstack(after[2:])))) == [positions[4]]


def test_a_stretch_without_heterozygotes_over_several_windows_is_one_break() -> None:
    positions, pairs = _person(9, 200)
    pairs = [(0, 0) if 30 <= i < 170 else (0, 1) for i in range(200)]
    whole = _rows(positions, pairs)
    parts = [whole[:70], whole[50:130], whole[110:]]
    assert _unlinked(mark_unlinked(whole, parts, _sent(whole))) == [positions[170]]


def _breaking(rows: pl.DataFrame, pos: int) -> pl.DataFrame:
    return rows.with_columns(starts_set=pl.col("pos") == pos)


def test_a_window_that_separates_two_places_does_not_join_them() -> None:
    """P3 (audit C): both ends in one window are a witness only where that window has them in one phase set. A set that starts inside
    a window is a break it named, not a fault of the linked file, and it uses up no border."""
    positions = [1_000 * (i + 1) for i in range(10)]
    whole = _rows(positions, [(0, 1)] * 10)
    before, after = whole[:6], whole[4:]
    inside = [_breaking(before, positions[2]), after]
    assert _unlinked(mark_unlinked(whole, inside, _sent(whole))) == [positions[2]]
    both = [_breaking(before, positions[5]), _breaking(after, positions[5])]
    assert _unlinked(mark_unlinked(whole, both, _sent(whole))) == [positions[5]]
    # the controls: the other window joins the two, and a file that keeps a window's own break is taken as it is
    assert _unlinked(mark_unlinked(whole, [before, _breaking(after, positions[5])], _sent(whole))) == []
    assert _unlinked(mark_unlinked(_breaking(whole, positions[2]), inside, _sent(whole))) == [positions[2]]
    # a named break and a border without a witness are two breaks
    apart = [_breaking(whole[:5], positions[2]), whole[5:]]
    assert _unlinked(mark_unlinked(whole, apart, _sent(whole))) == [positions[2], positions[5]]


def test_two_records_at_one_position_can_be_told_apart() -> None:
    """A base change and an insertion at one position, the windows changing over between them, with nothing shared on either side."""
    before, after = _rows([1_000, 2_000], [(0, 1), (0, 1)]), _rows([2_000, 3_000], [(0, 1), (0, 1)]).with_columns(alt=pl.Series(["AC", "C"]))
    linked = pl.concat([before, after])
    marked = mark_unlinked(linked, [before, after], _sent(linked))
    assert marked["starts_set"].to_list() == [False, False, True, False]
    assert marked["phased"].all()
    assert marked.with_columns(phase_block())["phase_block"].to_list() == [0, 0, 1, 1]


def _windows_joined_by(shared: int) -> tuple[pl.DataFrame, list[pl.DataFrame], list[int]]:
    """Two windows of heterozygotes that share the `shared` places in the middle and nothing else."""
    positions = [1_000 * (i + 1) for i in range(8 + shared)]
    whole = _rows(positions, [(0, 1)] * len(positions))
    return whole, [whole[: 4 + shared], whole[4:]], positions


@pytest.mark.parametrize("shared", [1, 2, 3])
def test_a_place_that_came_back_changed_links_nothing(shared: int) -> None:
    """P2, P3 (audit A): sent homozygous and returned heterozygous, a place is dropped afterwards. Windows that share only such
    places say nothing of the places on either side, though each join to a dropped one was given."""
    whole, parts, positions = _windows_joined_by(shared)
    between = positions[4 : 4 + shared]
    assert _unlinked(mark_unlinked(whole, parts, _sent(whole))) == []

    marked = mark_unlinked(whole, parts, _sent(whole, dict.fromkeys(between, 2)))
    assert _unlinked(marked) == [positions[4 + shared]]
    kept = marked.with_columns(phase_block()).filter(~pl.col("pos").is_in(between))
    assert kept.group_by("phase_block", maintain_order=True).len()["len"].to_list() == [4, 4]


def test_one_place_that_came_back_as_sent_is_enough_to_link() -> None:
    """The control of the test above: of three shared places the first and the last changed, and the middle one links."""
    whole, parts, positions = _windows_joined_by(3)
    assert _unlinked(mark_unlinked(whole, parts, _sent(whole, {positions[4]: 0, positions[6]: 2}))) == []


def test_a_place_that_was_never_sent_links_nothing() -> None:
    whole, parts, positions = _windows_joined_by(1)
    target = _sent(whole).filter(pl.col("pos") != positions[4])
    assert _unlinked(mark_unlinked(whole, parts, target)) == [positions[5]]


def test_a_place_written_out_of_order_links_nothing_and_breaks_nothing() -> None:
    """`phased` false: the order of its alleles is unknown. Neighbours one window holds stay joined over it; across windows it is no witness."""
    whole, parts, positions = _windows_joined_by(1)

    def unordered(rows: pl.DataFrame, pos: int) -> pl.DataFrame:
        return rows.with_columns(phased=pl.col("phased") & (pl.col("pos") != pos))

    inside, shared = positions[1], positions[4]
    assert _unlinked(mark_unlinked(unordered(whole, inside), [unordered(part, inside) for part in parts], _sent(whole))) == []
    marked = mark_unlinked(unordered(whole, shared), [unordered(part, shared) for part in parts], _sent(whole))
    assert _unlinked(marked) == [positions[5]]
    assert marked.filter(~pl.col("phased"))["pos"].to_list() == [shared]


def test_a_file_that_is_not_its_windows_put_together_is_refused() -> None:
    """B8. Each fault is made by hand; the untouched file passes."""
    positions, pairs = _person(2, 100, het=1.0)
    whole = _rows(positions, pairs)
    before, after = whole[:60], whole[40:]
    assert _unlinked(mark_unlinked(whole, [before, after], _sent(whole))) == []
    turned_inside = pl.concat([whole[:10], _turned(whole[10:])])
    another_genotype = pl.concat([whole[:10], whole[10:11].with_columns(hap1=pl.lit(1, pl.UInt8), hap2=pl.lit(1, pl.UInt8)), whole[11:]])
    for broken in (turned_inside, another_genotype, pl.concat([whole[:10], whole[11:]]), pl.concat([whole[:11], whole[10:]])):
        with pytest.raises(EngineError) as refused:
            mark_unlinked(broken, [before, after], _sent(whole))
        assert refused.value.reason is FailureReason.ENGINE_OUTPUT_INVALID


# --- the whole run, the programs replaced -------------------------------------------------------


class StandIn:
    """Writes what the two programs would: a window's sent places phased as `truth` says, every second window the other way round, and
    the windows linked by `_link`. Between the two positions of `homozygous` there is no heterozygote, whatever was sent. `commands` keeps each call."""

    def __init__(self, truth: dict[tuple[int, str, str], int], homozygous: tuple[int, int] = (0, 0)) -> None:
        self.truth, self.homozygous = truth, homozygous
        self.commands: list[list[str]] = []
        self.parts: list[pl.DataFrame] = []

    def __call__(self, argv: list[str], *, folder: Path, env: dict[str, str] | None = None, timeout_s: float | None = None) -> ProgramRun:
        self.commands.append(list(argv))
        value = dict(zip(argv, argv[1:], strict=False))
        if "--input-gl" in argv:
            start, stop = map(int, re.fullmatch(r"chr22:(\d+)-(\d+)", value["--input-region"]).groups())
            rows = []
            with pysam.VariantFile(value["--input-gl"]) as sent:
                for record in sent:
                    if not start <= record.pos <= stop:
                        continue
                    likelihoods = record.samples[0]["PL"]
                    copies = likelihoods.index(min(likelihoods))
                    if copies == 1 and self.homozygous[0] <= record.pos <= self.homozygous[1]:
                        copies = 2
                    first = self.truth[(record.pos, record.ref, record.alts[0])] if copies == 1 else copies // 2
                    rows.append({"chrom": "22", "pos": record.pos, "ref": record.ref, "alt": record.alts[0], "hap1": first, "hap2": copies - first})
            part = pl.DataFrame(rows, schema={name: ENGINE_ROWS[name] for name in ("chrom", "pos", "ref", "alt", "hap1", "hap2")})
            self.parts.append(_turned(part) if len(self.parts) % 2 else part)
            out = self.parts[-1]
        else:
            assert len(Path(value["--input"]).read_text().splitlines()) == len(self.parts)
            out = self.parts[0]
            for part in self.parts[1:]:
                out = _link(out, part)
        self._write(out, Path(value["--output"]))
        return ProgramRun(argv=tuple(argv), exit_code=0, seconds=1.5, peak_memory_mb=100.0 + len(self.commands), offline=True, stderr_tail="")

    @staticmethod
    def _write(rows: pl.DataFrame, path: Path) -> None:
        head = [
            "##fileformat=VCFv4.2", "##contig=<ID=chr22>", '##INFO=<ID=INFO,Number=A,Type=Float,Description="score">',
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">', '##FORMAT=<ID=DS,Number=1,Type=Float,Description="d">',
            '##FORMAT=<ID=GP,Number=G,Type=Float,Description="p">', "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample",
        ]  # fmt: skip
        lines = []
        for row in rows.iter_rows(named=True):
            copies = row["hap1"] + row["hap2"]
            chances = ",".join("1" if i == copies else "0" for i in range(3))
            lines.append(f"chr22\t{row['pos']}\t.\t{row['ref']}\t{row['alt']}\t.\t.\tINFO=1\tGT:DS:GP\t{row['hap1']}|{row['hap2']}:{copies}:{chances}")
        raw = path.with_suffix("")
        raw.write_text("\n".join(head + lines) + "\n")
        pysam.tabix_index(str(raw), preset="vcf", force=True)


@pytest.fixture
def phased_person(tmp_path: Path) -> tuple[Panel, pl.DataFrame, dict[tuple[int, str, str], int]]:
    """A person of the panel's own making as a target, and which copy carries each place's alternate."""
    panel, haplotypes = make_panel(tmp_path / "panel", places=2_000, seed=5)
    first, second = haplotypes["P003"]
    sites = pl.read_parquet(panel.sites, columns=list(PANEL_SITES)).with_columns(
        first=pl.Series(first, dtype=pl.UInt8), copies=pl.Series([a + b for a, b in zip(first, second, strict=True)], dtype=pl.UInt8)
    )
    one_each = sites.unique("pos", keep="first", maintain_order=True)
    target = one_each.with_row_index("source_row").select(list(TARGET)).cast(dict(TARGET))
    return panel, target, {(pos, ref, alt): copy for pos, ref, alt, copy in one_each.select("pos", "ref", "alt", "first").iter_rows()}


def _run(stand_in: StandIn, monkeypatch: pytest.MonkeyPatch, job: EngineJob):  # noqa: ANN202
    monkeypatch.setattr(Glimpse2, "programs", lambda self: (Path("/phase"), Path("/ligate")))
    monkeypatch.setattr(glimpse, "run_program", stand_in)
    job.folder.mkdir(exist_ok=True)
    return Glimpse2().run(job)


def test_a_contig_is_phased_in_windows_and_returned_whole(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, phased_person) -> None:  # noqa: ANN001
    """B1, B7: 10 million bases in windows of 2 cM. Every place sent comes back once with its genotype, phased as the person is, up to which copy is first."""
    panel, target, truth = phased_person
    stand_in = StandIn(truth)
    result = _run(stand_in, monkeypatch, _job(tmp_path / "job", panel.contigs["22"], target, window_cm=2.0))
    count = int(result.settings["windows"])
    assert count > 2
    assert len(stand_in.commands) == count + 1
    assert all("--seed" in command and "--threads" in command for command in stand_in.commands)
    assert result.settings["unlinked_windows"] == result.settings["not_returned"] == "0"
    assert result.rows.select("pos", "ref", "alt").equals(target.select("pos", "ref", "alt"))
    assert (result.rows["hap1"] + result.rows["hap2"]).to_list() == target["copies"].to_list()
    het = result.rows.filter(pl.col("hap1") != pl.col("hap2"))
    same = {first == truth[(pos, ref, alt)] for pos, ref, alt, first in het.select("pos", "ref", "alt", "hap1").iter_rows()}
    assert len(same) == 1
    assert result.run.seconds == pytest.approx(1.5 * (count + 1))
    assert result.run.peak_memory_mb == 100.0 + count + 1
    assert result.run.argv.count(";") == count


def test_one_window_needs_no_linking(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, phased_person) -> None:  # noqa: ANN001
    panel, target, truth = phased_person
    stand_in = StandIn(truth)
    region = (target["pos"][10], target["pos"][60])
    result = _run(stand_in, monkeypatch, _job(tmp_path / "job", panel.contigs["22"], target, region=region))
    assert [command[0] for command in stand_in.commands] == ["/phase"]
    assert result.settings["windows"] == "1"
    assert (result.rows["pos"].min(), result.rows["pos"].max()) == region


def test_a_run_says_where_two_windows_could_not_be_linked(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, phased_person) -> None:  # noqa: ANN001
    """The file still joins the two sides; the rows do not, though each is `phased` as the engine wrote it. The control is the same run without the empty stretch, which has no such row."""
    panel, target, truth = phased_person
    job = _job(tmp_path / "job", panel.contigs["22"], target, window_cm=2.0)
    whole = _run(StandIn(truth), monkeypatch, job)
    assert whole.rows["phased"].all()
    assert _unlinked(whole.rows) == []

    stretch = (22_900_000, 25_100_000)  # around the border at 24 cM
    result = _run(StandIn(truth, homozygous=stretch), monkeypatch, job.model_copy(update={"folder": tmp_path / "again"}))
    assert result.settings["unlinked_windows"] == "1"
    first_after = result.rows.filter((pl.col("hap1") != pl.col("hap2")) & (pl.col("pos") > stretch[1]))["pos"][0]
    assert _unlinked(result.rows) == [first_after]
    assert result.rows["phased"].all()


def test_no_place_sent_is_an_invalid_input(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    with pytest.raises(EngineError) as refused:
        _run(StandIn({}), monkeypatch, _job(tmp_path / "job", _contig(tmp_path), _target(), region=(500_000, 600_000)))
    assert refused.value.reason is FailureReason.INPUT_INVALID


def test_time_is_counted_over_all_the_programs(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, phased_person) -> None:  # noqa: ANN001
    panel, target, truth = phased_person
    clock = iter(range(0, 1_000, 40))
    monkeypatch.setattr(glimpse, "time", SimpleNamespace(monotonic=lambda: next(clock)))
    with pytest.raises(EngineError) as late:
        _run(StandIn(truth), monkeypatch, _job(tmp_path / "job", panel.contigs["22"], target, window_cm=2.0, timeout_s=100.0))
    assert late.value.reason is FailureReason.TIMED_OUT


# --- the real programs --------------------------------------------------------------------------


Truth = dict[tuple[int, str, str], tuple[int, int, str | None]]
"""A key's two copies at a place, and the phase set it puts them in; None where it does not phase them."""


def _judged_joins(rows: pl.DataFrame, target: pl.DataFrame, truth: Truth) -> tuple[int, int]:
    """Wrong and judged joins. The joins come first, as the engine makes them: each heterozygote that came back as sent with the
    one before it, in one phase set. Only then is the key asked, at the two ends; a join whose ends it does not phase in one set is not judged."""
    key = ["pos", "ref", "alt"]
    kept = (
        rows.with_columns(phase_block())
        .join(target.select(*key, "copies"), on=key, how="left", maintain_order="left")
        .filter(heterozygous() & pl.col("phased") & (pl.col("copies") == 1))
        .select(*key, "hap1", "phase_block")
        .rows()
    )
    wrong = judged = 0
    for (*before, first, block), (*after, second, next_block) in zip(kept, kept[1:], strict=False):
        ends = [truth.get(tuple(end), (0, 0, None)) for end in (before, after)]
        if block != next_block or ends[0][2] is None or ends[0][2] != ends[1][2] or any(one == two for one, two, _ in ends):
            continue
        judged += 1
        wrong += (first == second) != (ends[0][0] == ends[1][0])
    return wrong, judged


def test_a_join_is_judged_only_where_the_engine_made_it_and_the_key_phases_both_ends() -> None:
    """P3 (audit A). Six heterozygotes, the engine wrong once, between the fourth and the fifth. Filtering to the key's places first would
    make joins of its own over whatever lies between."""
    positions = [1_000 * (i + 1) for i in range(6)]
    rows = _rows(positions, [(0, 1)] * 4 + [(1, 0)] * 2)
    truth: Truth = {(pos, "A", "C"): (0, 1, "a") for pos in positions}
    assert _judged_joins(rows, _sent(rows), truth) == (1, 5)
    # the key does not phase the fourth: neither join it is in is judged, and the third and the fifth are no join
    assert _judged_joins(rows, _sent(rows), truth | {(positions[3], "A", "C"): (0, 1, None)}) == (0, 3)
    # the key's own set ends after the third: what lies between its sets it does not say
    assert _judged_joins(rows, _sent(rows), truth | {(pos, "A", "C"): (0, 1, "b") for pos in positions[3:]}) == (1, 4)
    assert _judged_joins(rows, _sent(rows), {place: call for place, call in truth.items() if place[0] != positions[3]}) == (0, 3)
    # a set starts at the fifth: the engine did not make that join
    broken = rows.with_columns(starts_set=pl.col("pos") == positions[4])
    assert _judged_joins(broken, _sent(rows), truth) == (0, 4)
    # the fourth came back changed: it is left out, and the join over it is the engine's own, and wrong
    assert _judged_joins(rows, _sent(rows, {positions[3]: 2}), truth) == (1, 4)


def test_the_real_programs_phase_two_linked_windows_of_hg002(imputation_dir: Path, tmp_path: Path) -> None:
    """B1, B2, B7 on public data: HG002 against the 1000 Genomes panel over 2 million bases of chromosome 22, in two windows. Of the
    joins the engine made whose two ends the family-based key phases, few may be wrong; the same joins against a shuffled key are the control."""
    panel, key = imputation_dir / "slice/panel5.vcf.gz", imputation_dir / "slice/hg002.split.vcf.gz"
    ladder = imputation_dir / "map/chr22.b38.gmap.gz"
    if not all(path.exists() for path in (panel, key, ladder)):
        pytest.skip("the chr22 slice or its map is absent")
    region = (25_000_001, 27_000_000)
    truth: Truth = {}
    with pysam.VariantFile(str(key)) as records:
        for record in records:
            call = record.samples[0]
            if record.pos <= region[1] and len(call["GT"]) == 2 and set(call["GT"]) <= {0, 1}:
                truth[(record.pos, record.ref, record.alts[0])] = (*call["GT"], str(call["PS"]) if call.phased and call.get("PS") is not None else None)
    with pysam.VariantFile(str(panel), drop_samples=True) as records:
        known = [(record.pos, record.ref, record.alts[0]) for record in records if record.pos <= region[1]]
    target = pl.DataFrame(
        [{"chrom": "22", "pos": k[0], "ref": k[1], "alt": k[2], "copies": sum(truth[k][:2]), "source_row": i} for i, k in enumerate(k for k in known if k in truth)],
        schema=TARGET,
    )
    contig = PanelContig(chrom="22", path=panel, index=Path(f"{panel}.tbi"), sha256="0" * 64, contig_name="chr22", records=len(known), dropped={})
    # a window of the region's own half, wherever the map puts it
    along = glimpse.read_map(ladder, "22")
    middle = (along.cm_at(region[0]) + along.cm_at(region[1])) / 2
    job = _job(tmp_path, contig, target, genetic_map=ladder, region=region, threads=2, window_cm=middle)
    result = Glimpse2(imputation_dir / "bin").run(job)

    assert result.settings["windows"] == "2"
    assert len(_unlinked(result.rows)) <= 1  # one border; real windows can disagree where they meet
    assert result.rows.select("pos", "ref", "alt").equals(target.select("pos", "ref", "alt"))
    assert result.decimals is not None
    assert result.decimals <= 3
    wrong, judged = _judged_joins(result.rows, target, truth)
    phased = [place for place, (one, two, phase_set) in truth.items() if phase_set is not None and one != two]
    turned = random.Random(0).choices([False, True], k=len(phased))
    shuffled = truth | {place: (truth[place][1], truth[place][0], truth[place][2]) if turn else truth[place] for place, turn in zip(phased, turned, strict=True)}
    assert judged > 500
    assert wrong / judged < 0.04
    assert _judged_joins(result.rows, target, shuffled)[0] / judged > 0.3
