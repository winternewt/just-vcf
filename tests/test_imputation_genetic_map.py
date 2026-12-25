"""The genetic map: reading, distances, writing for each engine, the parts of X, the test chromosomes (R5)."""

import gzip
import hashlib
import logging
import zipfile
from pathlib import Path

import polars as pl
import pytest

pytest.importorskip("numpy")

from just_vcf.imputation.genetic_map import AUTOSOMES, GeneticMap, test_chromosomes, x_region  # noqa: E402

ROWS = [(1_000, 0.5), (2_000, 0.5), (4_000, 1.5), (10_000, 1.75)]


def map_text(chrom: str, rows: list[tuple[int, float]] = ROWS, separator: str = " ") -> str:
    return "".join(separator.join([chrom, ".", str(cm), str(pos)]) + "\n" for pos, cm in rows)


def read(tmp_path: Path, text: str) -> GeneticMap:
    path = tmp_path / "one.map"
    path.write_text(text)
    return GeneticMap.from_plink(path)


def genome(tmp_path: Path, chroms: tuple[str, ...] = AUTOSOMES) -> GeneticMap:
    """Chromosome n runs from 3 cM to 3 + 10 * (23 - n) cM; X is longer than all of them."""
    lengths = {chrom: 10.0 * (23 - int(chrom)) for chrom in chroms} | {"X": 5_000.0}
    return read(tmp_path, "".join(map_text(f"chr{chrom}", [(1, 3.0), (1_000_000, 3.0 + length)]) for chrom, length in lengths.items()))


def test_a_file_a_folder_and_a_zip_read_alike_with_the_chromosome_taken_from_the_rows(tmp_path: Path) -> None:
    """R5. The names say nothing true, `chr` and bare copies of one chromosome are one, a README is passed over."""
    texts = {"a/plink.chrchr9.map": map_text("chr22"), "b/plink.chr9.map": map_text("22"), "b/x.map": map_text("23", separator="\t"), "a/ten.map": map_text("10")}
    folder, archive = tmp_path / "maps", tmp_path / "maps.zip"
    with zipfile.ZipFile(archive, "w") as out:
        out.writestr("a/", "")
        out.writestr("a/README.txt", "not a map")
        for name, text in texts.items():
            (folder / name).parent.mkdir(parents=True, exist_ok=True)
            (folder / name).write_text(text)
            out.writestr(name, text)
    (folder / "README.txt").write_text("not a map")

    from_folder, from_zip, alone = GeneticMap.from_plink(folder), GeneticMap.from_plink(archive), read(tmp_path, map_text("chr22"))
    assert from_folder.chroms == from_zip.chroms == ("10", "22", "X")
    asked = pl.Series([1_500, 3_000, 9_999])
    assert from_folder.cm("22", asked).to_list() == from_zip.cm("22", asked).to_list() == alone.cm("22", asked).to_list()
    assert from_zip.digest == hashlib.sha256(archive.read_bytes()).hexdigest()
    before = from_folder.digest
    assert GeneticMap.from_plink(folder).digest == before
    (folder / "a/ten.map").write_text(map_text("10", ROWS[:-1]))
    assert GeneticMap.from_plink(folder).digest != before


def test_a_gzip_file_and_windows_line_ends_read_as_the_plain_file(tmp_path: Path) -> None:
    packed, windows = tmp_path / "packed.map", tmp_path / "windows.map"
    packed.write_bytes(gzip.compress(map_text("22").encode()))
    windows.write_bytes(map_text("22").replace("\n", "\r\n").encode())
    asked = pl.Series([1_500, 3_000])
    assert GeneticMap.from_plink(packed).cm("22", asked).to_list() == GeneticMap.from_plink(windows).cm("22", asked).to_list() == [0.5, 1.0]


def test_two_different_maps_of_one_chromosome_are_refused(tmp_path: Path) -> None:
    (tmp_path / "a.map").write_text(map_text("chr22"))
    (tmp_path / "b.map").write_text(map_text("22", [*ROWS[:-1], (10_000, 1.76)]))
    with pytest.raises(ValueError, match="two different maps of chromosome 22"):
        GeneticMap.from_plink(tmp_path)


@pytest.mark.parametrize(
    ("text", "message"),
    [
        (map_text("22", [(1_000, 1.0), (2_000, 0.9)]), "line 2 has a distance on chromosome 22 below"),
        (map_text("22", [(1_000, 1.0), (900, 1.1)]), "line 2 has a position on chromosome 22 not above"),
        (map_text("22", [(1_000, 1.0), (1_000, 1.1)]), "line 2 has a position on chromosome 22 not above"),
        (map_text("22") + map_text("X") + map_text("22"), "line 9 has a position on chromosome 22 not above"),
        (map_text("22") + "22 . 1.8\n", "line 5 does not have the four fields"),
        ("pos\tchr\tcM\n1000\t22\t0.5\n", "line 1 does not have the four fields"),
        ("22 . far 1000\n", "line 1 has a distance that is no number"),
        ("22 . nan 1000\n", "line 1 has a distance that is no number"),
        ("22 . 0.5 1000\n22 . inf 2000\n", "line 2 has a distance that is no number"),
        (map_text("22") + "21 . 0.5 1000\n", "line 5 is the only marker of chromosome 21"),
        ("22 . 0.5 near\n", "line 1 has no position"),
        ("22 . 0.5 0\n", "line 1 has no position"),
        ("", "empty"),
        ("\n \n", "empty"),
    ],
)
def test_a_faulty_map_is_refused_with_its_line(tmp_path: Path, text: str, message: str) -> None:
    """R5. Rows are checked as the file orders them: sorted first, a row out of place would pass."""
    with pytest.raises(ValueError, match=message):
        read(tmp_path, text)


def glimpse_text(rows: list[tuple[object, object]], contig: str = "chr22") -> str:
    return "pos\tchr\tcM\n" + "".join(f"{pos}\t{contig}\t{cm}\n" for pos, cm in rows)


@pytest.mark.parametrize("packed", [False, True])
def test_a_map_in_glimpses_layout_reads_as_the_same_map_in_plinks(tmp_path: Path, packed: bool) -> None:
    """R5: one map, two layouts, one set of checks."""
    path = tmp_path / "chr22.gmap"
    path.write_bytes(gzip.compress(glimpse_text(ROWS).encode()) if packed else glimpse_text(ROWS).encode())
    own, other = GeneticMap.from_glimpse(path), read(tmp_path, map_text("22"))
    assert own.chroms == other.chroms == ("22",)
    assert all((a == b).all() for a, b in zip(own.markers["22"], other.markers["22"], strict=True))


@pytest.mark.parametrize(
    "rows",
    [
        [(1_000, 0.5)],
        [(1_000, 0.5), (2_000, "nan"), (3_000, 0.7)],
        [(1_000, 0.5), (2_000, "inf")],
        [(1_000, "-inf"), (2_000, 0.5)],
        [(1_000, 0.5), (2_000, "far")],
        [("near", 0.5), (2_000, 0.6)],
        [(0, 0.5), (2_000, 0.6)],
        [(2_000, 0.5), (1_000, 0.6)],
        [(1_000, 0.5), (1_000, 0.6)],
        [(1_000, 0.6), (2_000, 0.5)],
        [],
    ],
)
def test_both_layouts_refuse_the_same_faults(tmp_path: Path, rows: list[tuple[object, object]]) -> None:
    """R5 (audit A). Read apart, one layout took a lone marker and the other a distance of infinity."""
    plink, glimpse = tmp_path / "a.map", tmp_path / "a.gmap"
    plink.write_text("".join(f"chr22 . {cm} {pos}\n" for pos, cm in rows))
    glimpse.write_text(glimpse_text(rows))
    for reader, path in ((GeneticMap.from_plink, plink), (GeneticMap.from_glimpse, glimpse)):
        with pytest.raises(ValueError, match=path.name):
            reader(path)


def test_a_glimpse_map_without_its_header_is_refused(tmp_path: Path) -> None:
    """The first marker would be taken for the header and lost."""
    path = tmp_path / "chr22.gmap"
    path.write_text(glimpse_text(ROWS).split("\n", 1)[1])
    with pytest.raises(ValueError, match="no header"):
        GeneticMap.from_glimpse(path)


def test_a_folder_and_a_zip_without_a_map_are_refused(tmp_path: Path) -> None:
    folder, archive = tmp_path / "none", tmp_path / "none.zip"
    folder.mkdir()
    with zipfile.ZipFile(archive, "w") as out:
        out.writestr("README.txt", "nothing")
    for path in (folder, archive):
        with pytest.raises(ValueError, match="holds no genetic map"):
            GeneticMap.from_plink(path)


def test_a_distance_is_linear_between_markers_and_flat_beyond_the_ends(tmp_path: Path) -> None:
    own = read(tmp_path, map_text("22"))
    at_markers = pl.Series([pos for pos, _ in ROWS], dtype=pl.UInt32)
    assert own.cm("22", at_markers).to_list() == [cm for _, cm in ROWS]
    (left, low), (right, high) = ROWS[1], ROWS[2]
    assert own.cm("22", pl.Series([left + 500])).to_list() == pytest.approx([low + (high - low) * 500 / (right - left)])
    assert own.cm("22", pl.Series([1, 999, 10_001, 50_000_000])).to_list() == [ROWS[0][1]] * 2 + [ROWS[-1][1]] * 2


def test_order_nulls_name_and_emptiness_of_the_positions_survive(tmp_path: Path) -> None:
    own = read(tmp_path, map_text("22"))
    answer = own.cm("22", pl.Series("pos", [4_000, None, 1_000], dtype=pl.UInt32))
    assert (answer.name, answer.dtype, answer.to_list()) == ("pos", pl.Float64, [1.5, None, 0.5])
    for asked in (pl.Series("pos", [], dtype=pl.UInt32), pl.Series("pos", [None, None], dtype=pl.UInt32)):
        answer = own.cm("22", asked)
        assert (answer.dtype, answer.to_list()) == (pl.Float64, asked.to_list())


def test_an_unknown_chromosome_is_refused_never_answered(tmp_path: Path) -> None:
    own = read(tmp_path, map_text("22"))
    asks = (
        lambda: own.cm("21", pl.Series([1])), lambda: own.cm("chr22", pl.Series([1])),
        lambda: own.length_cm("21"), lambda: own.write(tmp_path / "out.map", "21", "plink", "chr21"),
    )
    for ask in asks:
        with pytest.raises(KeyError, match="no chromosome"):
            ask()
    assert not (tmp_path / "out.map").exists()


def test_a_length_runs_from_the_first_marker_to_the_last(tmp_path: Path) -> None:
    own = read(tmp_path, map_text("22") + map_text("21", [(5, 2.0), (9, 2.0)]))
    assert own.length_cm("22") == ROWS[-1][1] - ROWS[0][1]
    assert own.length_cm("21") == 0


@pytest.mark.parametrize("suffix", ["", ".gz"])
def test_each_engine_gets_its_own_layout_under_the_panels_contig_name(tmp_path: Path, suffix: str) -> None:
    """Beagle reads chromosome, id, cM, position; GLIMPSE2 a tab-separated table headed `pos chr cM`."""
    rows = [(1_000, 0.0), (2_000, 0.000001), (123_456_789, 74.109562)]
    own = read(tmp_path, map_text("22", rows))
    written = {}
    for map_format in ("plink", "glimpse"):
        data = own.write(tmp_path / f"{map_format}{suffix}", "22", map_format, "chr22").read_bytes()
        written[map_format] = (gzip.decompress(data) if suffix else data).decode().splitlines()
    assert written["plink"][1:] == ["chr22 . 0.000001 2000", "chr22 . 74.109562 123456789"]
    assert written["glimpse"][0].split("\t") == ["pos", "chr", "cM"]
    assert written["glimpse"][2:] == ["2000\tchr22\t0.000001", "123456789\tchr22\t74.109562"]
    glimpse_rows = [line.split("\t") for line in written["glimpse"][1:]]
    assert [(int(pos), float(cm)) for pos, _, cm in glimpse_rows] == rows
    again = GeneticMap.from_plink(tmp_path / f"plink{suffix}")
    assert again.cm("22", pl.Series([pos for pos, _ in rows])).to_list() == [cm for _, cm in rows]


def test_an_unknown_map_format_is_refused(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="unknown genetic map format 'shapeit'"):
        read(tmp_path, map_text("22")).write(tmp_path / "out", "22", "shapeit", "chr22")


def test_the_parts_of_x_change_at_the_assembly_records_bases() -> None:
    """R5: NCBI's GRCh38.p14 assembly regions file puts X's PAR1 at 10,001-2,781,479 and PAR2 at 155,701,383-156,030,895.
    `karyotype.PAR_BOUNDS` starts PAR2 one base later, as GIAB does; the panel and the map follow NCBI."""
    expected = {
        1: None, 10_000: None, 10_001: "par1", 2_781_479: "par1", 2_781_480: "non_par", 155_701_382: "non_par",
        155_701_383: "par2", 156_030_895: "par2", 156_030_896: None, None: None,
    }
    frame = pl.DataFrame({"pos": list(expected)}, schema={"pos": pl.UInt32})
    assert frame.select(x_region(pl.col("pos"))).to_series().to_list() == list(expected.values())
    assert frame.clear().select(x_region(pl.col("pos"))).to_series().to_list() == []


@pytest.mark.parametrize("share", [0.01, 0.25, 0.6, 1.0])
def test_test_chromosomes_reach_the_share_and_hold_no_x(tmp_path: Path, share: float) -> None:
    """Test protocol, section 1. X is longer than every autosome together here, and must count for nothing."""
    whole = genome(tmp_path)
    total = sum(whole.length_cm(chrom) for chrom in AUTOSOMES)
    for seed in range(20):
        drawn = test_chromosomes(whole, seed=seed, share=share)
        lengths = [whole.length_cm(chrom) for chrom in drawn]
        assert set(drawn) <= set(AUTOSOMES)
        assert list(drawn) == sorted(drawn, key=int)
        assert sum(lengths) >= share * total
        assert sum(lengths) - max(lengths) < share * total  # it stopped: not every chromosome drawn was spare
        assert drawn == test_chromosomes(whole, seed=seed, share=share)
        assert share < 1 or drawn == AUTOSOMES


def test_the_seed_decides_which_test_chromosomes_are_drawn(tmp_path: Path) -> None:
    whole = genome(tmp_path)
    draws = [test_chromosomes(whole, seed=seed) for seed in range(20)]
    assert len(set(draws)) > 1
    assert {chrom for drawn in draws for chrom in drawn} > set(draws[0])


def test_test_chromosomes_refuse_a_share_or_a_map_that_cannot_be_drawn_from(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    whole = genome(tmp_path)
    for share in (0.0, -0.1, 1.01, float("nan")):
        with pytest.raises(ValueError, match="share"):
            test_chromosomes(whole, seed=1, share=share)
    for text in (map_text("X"), map_text("22", ROWS[:2])):  # the first two are 0 apart
        with pytest.raises(ValueError, match="no length on any autosome"):
            test_chromosomes(read(tmp_path, text), seed=1)
    with caplog.at_level(logging.WARNING):
        assert test_chromosomes(genome(tmp_path, ("21", "22")), seed=1, share=1.0) == ("21", "22")
    assert "2 of 22 autosomes" in caplog.text
