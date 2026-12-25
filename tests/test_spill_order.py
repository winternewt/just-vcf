"""F27: `load` writes its spill in canonical order once, so the frames it returns read their part files
as they are, with no sort when they are read.

Before, each frame was one unsorted file read back one contig at a time, a filtered scan and a sort per
contig on every read (2,179 of them for a decoy-heavy GRCh38 gVCF). The expected frames here are that
old read, run at test time over the very bytes the loader staged before sorting: the answer `load`
gives must not change, row for row, only its plan.
"""

import random
import re
import shutil
import zipfile
from pathlib import Path

import polars as pl
import pytest
from test_cache import aged, write_entry
from test_load_cgi import LOCI, var_text
from test_load_cgi import write as write_cgi
from test_load_keyvalue import ROWS as KEYVALUE_ROWS
from test_load_keyvalue import write as write_keyvalue
from test_rerun import generations

from just_vcf import cache, load
from just_vcf import loading as loading_module
from just_vcf.schema import CONTIG_RANK, SCHEMA_VERSION, canonical_order


def canonical_order_per_contig(frame: pl.LazyFrame, contigs: list[str]) -> pl.LazyFrame:
    """The read every spill had before F27, kept here as the oracle: `canonical_order` for one facet,
    one contig at a time, each a filtered scan and a sort. `contigs` are the canonical `chrom` values to
    read; a row on any other contig is left out. Equals `canonical_order(frame)` row for row
    (`tests/test_schema.py`). It left `schema.py` once `rejoin_split`, its last caller, wrote its
    spill sorted."""
    ordered = sorted(set(contigs), key=lambda name: (CONTIG_RANK.get(name, len(CONTIG_RANK)), name))
    names = frame.collect_schema().names()
    keys: list[pl.Expr] = [pl.col("pos"), pl.col("end_pos")]
    if "source_ref" in names:
        keys += [pl.col("source_ref"), pl.col("alts").list.join(",")]
    parts = [frame.filter(pl.col("chrom") == name).sort(keys, nulls_last=True, maintain_order=True) for name in ordered]
    return pl.concat(parts, how="vertical", parallel=False) if parts else frame.clear()


DECOYS = [f"chrUn_JTFH0100{index:04d}v1_decoy" for index in range(60)]
CONTIGS = ["1", "2", "10", "X", "Y", "MT", "chrUn_KI270302v1", "GL000192.1", *DECOYS]


def decoy_vcf(tmp_path: Path, seed: int = 27) -> Path:
    """A zipped gVCF over 68 contigs, most of them decoys with a row or two, its records out of order:
    calls, multi-allelic calls, records sharing a position and a REF/ALT (a tie the sort must keep in
    file order), and reference blocks."""
    rng = random.Random(seed)
    meta = [
        "##fileformat=VCFv4.2",
        *[f"##contig=<ID={name},length=100000>" for name in CONTIGS],
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
    ]
    columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1"
    rows = []
    for _ in range(600):
        chrom = rng.choice(CONTIGS[:8]) if rng.random() < 0.8 else rng.choice(DECOYS)
        pos = rng.randint(1, 500)
        ref = rng.choice("ACGT")
        alts = [base for base in "ACGT" if base != ref]
        kind = rng.random()
        if kind < 0.25:
            rows.append(f"{chrom}\t{pos}\t.\t{ref}\t<*>\t.\t.\tEND={pos + rng.randint(0, 40)}\tGT:GQ\t0/0:{rng.randint(1, 99)}")
        elif kind < 0.35:
            rows.append(f"{chrom}\t{pos}\t.\t{ref}\t{alts[0]},{alts[1]}\t50\tPASS\t.\tGT:GQ\t1/2:{rng.randint(1, 99)}")
        elif kind < 0.45:
            # The same site twice, told apart only by GQ: a tie in every sort key.
            rows += [f"{chrom}\t{pos}\t.\t{ref}\t{alts[2]}\t50\tPASS\t.\tGT:GQ\t0/1:{gq}" for gq in rng.sample(range(1, 99), 2)]
        else:
            rows.append(f"{chrom}\t{pos}\t.\t{ref}\t{rng.choice(alts)}\t50\tPASS\t.\tGT:GQ\t{rng.choice(['0/1', '1/1'])}:{rng.randint(1, 99)}")
    path = tmp_path / "decoys.zip"
    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr("decoys.g.vcf", "\n".join([*meta, columns, *rows]) + "\n")
    return path


SOURCES = {
    "vcf": decoy_vcf,
    "cgi": lambda tmp_path: write_cgi(tmp_path, var_text(LOCI), "var-GS000000001-ASM.tsv.bz2"),
    "keyvalue": lambda tmp_path: write_keyvalue(tmp_path, KEYVALUE_ROWS),
}


@pytest.fixture
def staged(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> list[Path]:
    """Copies of every unsorted file the loader stages, taken just before it sorts them into parts."""
    copies: list[Path] = []
    real = loading_module.canonical_parts

    def spying(path: Path, name: str) -> list[Path]:
        copy = tmp_path / "staged" / f"{len(copies):03d}-{name}.parquet"
        copy.parent.mkdir(exist_ok=True)
        shutil.copyfile(path, copy)
        copies.append(copy)
        return real(path, name)

    monkeypatch.setattr(loading_module, "canonical_parts", spying)
    return copies


def read_the_old_way(copies: list[Path], name: str) -> pl.DataFrame:
    """What `load` handed back before F27: each facet's unsorted file sorted one contig at a time, the
    facets in `facet_id` order."""
    frames = []
    for copy in copies:
        if not copy.name.endswith(f"-{name}.parquet"):
            continue
        scan = pl.scan_parquet(copy)
        contigs = scan.select(pl.col("chrom").unique()).collect()["chrom"].drop_nulls().to_list()
        frames.append(canonical_order_per_contig(scan, contigs).collect())
    return pl.concat(sorted(frames, key=lambda frame: frame["facet_id"][0] if frame.height else ""), how="vertical")


@pytest.mark.parametrize("part_rows", [None, 7, 1])
@pytest.mark.parametrize("name", SOURCES)
def test_the_frames_are_the_old_per_contig_read_row_for_row(
    name: str, part_rows: int, staged: list[Path], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Content, row order, ties and schema, whatever the part bound: one part, parts of a few contigs,
    a part per contig (None keeps the default bound)."""
    if part_rows is not None:
        monkeypatch.setattr(loading_module, "SPILL_PART_ROWS", part_rows)
    loaded = load(SOURCES[name](tmp_path))
    calls, blocks = pl.collect_all([loaded.calls, loaded.blocks])

    for got, frame in ((calls, "calls"), (blocks, "blocks")):
        expected = read_the_old_way(staged, frame)
        assert got.schema == expected.schema
        assert got.equals(expected), frame
    assert calls.equals(canonical_order(calls.lazy()).collect())
    if name == "vcf":
        # Its records are out of order, so the comparison can tell a sorted frame from an unsorted one.
        (unsorted,) = [pl.read_parquet(copy) for copy in staged if copy.name.endswith("-calls.parquet")]
        assert not unsorted.equals(calls)


def test_the_decoy_vcf_has_ties_and_blocks_on_every_kind_of_contig(staged: list[Path], tmp_path: Path) -> None:
    """The fixture above exercises what it claims: ties, blocks, and the decoys as their own contigs."""
    calls, blocks = pl.collect_all([(loaded := load(decoy_vcf(tmp_path))).calls, loaded.blocks])
    keys = ["chrom", "pos", "end_pos", "source_ref", pl.col("alts").list.join(",")]
    assert calls.select(keys).is_duplicated().any()
    assert blocks.height and calls.height
    assert len(set(calls["chrom"]) | set(blocks["chrom"])) > 50


def scanned_files(plan: str) -> int:
    """The files a plan's scans read. polars 1.x draws a union of one scan per file, polars 2.x fuses
    the union into one scan of several files; both list a scan's files as `[first, ... N other
    sources]` once there are more than two."""
    total = 0
    for listed in re.findall(r"SCAN \[([^\]]*)\]", plan):
        more = re.search(r"\.\.\. (\d+) other sources?$", listed)
        total += 1 + int(more.group(1)) if more else listed.count(",") + 1
    return total


@pytest.mark.parametrize("name", SOURCES)
def test_a_loaded_facet_reads_its_spill_in_one_scan_with_no_sort(name: str, tmp_path: Path) -> None:
    """The plan of each frame is a scan of the part files: no sort node, one scan whatever the number
    of contigs (68 in the VCF), each facet one part file. The decoys with a row or two share a part with
    the rest (F24)."""
    loaded = load(SOURCES[name](tmp_path))
    facets = loaded.facets.collect().height
    # A key=value table holds no blocks: its `blocks` is an empty frame, not a scan of the spill.
    for frame, scans in ((loaded.calls, facets), (loaded.blocks, 0 if name == "keyvalue" else facets)):
        plan = frame.explain()
        assert "SORT" not in plan
        assert scanned_files(plan) == scans
    for entry in [cache.cache_dir() / f"frames/{facet_id}-{SCHEMA_VERSION}" for facet_id in loaded.facets.collect()["facet_id"]]:
        (generation,) = generations(entry)
        assert len(list(generation.glob("calls-*.parquet"))) == 1
        assert len(list(generation.glob("blocks-*.parquet"))) == 1


def test_a_contig_over_the_part_bound_is_a_part_of_its_own(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Parts hold whole contigs: none is cut across two files, and a part over the bound holds one."""
    monkeypatch.setattr(loading_module, "SPILL_PART_ROWS", 7)
    loaded = load(decoy_vcf(tmp_path))
    (facet_id,) = loaded.facets.collect()["facet_id"]
    (generation,) = generations(cache.cache_dir() / f"frames/{facet_id}-{SCHEMA_VERSION}")
    parts = sorted(generation.glob("calls-*.parquet"))
    assert len(parts) > 1
    seen: set[str] = set()
    for part in parts:
        rows = pl.read_parquet(part)
        chroms = set(rows["chrom"])
        assert not chroms & seen
        seen |= chroms
        assert rows.height <= 7 or len(chroms) == 1


def test_a_spill_in_the_unsorted_layout_is_not_read(staged: list[Path], tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """A generation an older version committed (one unsorted file per frame, keyed by its bytes and
    the facet id alone) sits in the same entry, used within the grace period so the sweep keeps it.
    A load of the same rows writes a sorted generation beside it and never reads the old one."""
    path = decoy_vcf(tmp_path)
    first = load(path)
    (facet_id,) = first.facets.collect()["facet_id"]
    expected = pl.collect_all([first.calls, first.blocks])
    calls_copy, blocks_copy = staged

    monkeypatch.setenv("JUST_VCF_CACHE_DIR", str(tmp_path / "older-cache"))
    old_versions = {"SCHEMA_VERSION": SCHEMA_VERSION, "SPILL_LAYOUT": cache.SPILL_LAYOUT}
    entry = write_entry("frames", f"{facet_id}-{SCHEMA_VERSION}", cache.FRAMES_SPILL, old_versions)
    (entry / "calls.parquet").unlink()
    # The older version's generation: the unsorted bytes, under the key that version gave them.
    old_key = cache.content_key([calls_copy, blocks_copy], {"facet_id": facet_id})
    old = entry / old_key
    old.mkdir()
    shutil.copyfile(calls_copy, old / "calls.parquet")
    shutil.copyfile(blocks_copy, old / "blocks.parquet")
    (old / "result.json").write_text(cache.Generation(files={"calls": ("calls.parquet",), "blocks": ("blocks.parquet",)}).model_dump_json())

    again = load(path)

    got = pl.collect_all([again.calls, again.blocks])
    assert all(a.equals(b) for a, b in zip(got, expected, strict=True))
    assert old in generations(entry) and len(generations(entry)) == 2
    assert "calls.parquet" not in again.calls.explain()


def test_load_sweeps_a_spill_in_the_unsorted_layout(tmp_path: Path) -> None:
    """A load spill whose manifest lacks `FRAMES_LAYOUT`, unused past the grace period, is removed."""
    before = aged(write_entry("frames", f"{'c' * 32}-{SCHEMA_VERSION}", cache.FRAMES_SPILL, {"SCHEMA_VERSION": SCHEMA_VERSION, "SPILL_LAYOUT": cache.SPILL_LAYOUT}))
    newer = aged(write_entry(
        "frames", f"{'d' * 32}-{SCHEMA_VERSION}", cache.FRAMES_SPILL,
        {"SCHEMA_VERSION": SCHEMA_VERSION, "SPILL_LAYOUT": cache.SPILL_LAYOUT, "FRAMES_LAYOUT": loading_module.FRAMES_LAYOUT + 1},
    ))
    load(decoy_vcf(tmp_path))
    assert not before.exists() and newer.exists()


def staged_calls(rows: list[tuple], path: Path) -> Path:
    """A staged `calls`-shaped parquet of (chrom, pos, end_pos, source_ref, alts, payload) rows, in the order given."""
    frame = pl.DataFrame(
        rows,
        schema={"chrom": pl.String, "pos": pl.UInt32, "end_pos": pl.UInt32, "source_ref": pl.String, "alts": pl.List(pl.String), "payload": pl.Int64},
        orient="row",
    ).with_columns(pl.lit("f" * 32).alias("facet_id"))
    frame.write_parquet(path)
    return path


SORTED_ROWS = [
    ("1", 10, 10, "A", ["G"], 0),
    ("1", 10, 10, "A", ["G"], 1),  # a tie: kept in its place
    ("1", 10, 10, "A", ["T"], 2),
    ("1", 10, 12, "ACG", ["A"], 3),
    ("1", 10, None, None, None, 4),  # nulls last
    ("2", 5, 5, "C", ["T"], 5),
    ("X", 1, 1, "G", ["A"], 6),
    ("chrUn_1", 3, 3, "T", ["C"], 7),
]


@pytest.mark.parametrize(
    "rows, in_order",
    [
        (SORTED_ROWS, True),
        ([SORTED_ROWS[1], SORTED_ROWS[0], *SORTED_ROWS[2:]], True),  # ties in either order are in order
        ([SORTED_ROWS[4], *SORTED_ROWS[:4], *SORTED_ROWS[5:]], False),  # a null end_pos first
        ([SORTED_ROWS[2], SORTED_ROWS[0], *SORTED_ROWS[3:]], False),  # alts out of order
        ([*SORTED_ROWS[:5], SORTED_ROWS[6], SORTED_ROWS[5], SORTED_ROWS[7]], False),  # X before 2
        (SORTED_ROWS[::-1], False),
    ],
)
def test_in_canonical_order_agrees_with_the_sort(tmp_path: Path, rows: list[tuple], in_order: bool) -> None:
    """RM372: the check says a frame is in order exactly where `canonical_order` would leave it as it is."""
    scan = pl.scan_parquet(staged_calls(rows, tmp_path / "staged.parquet"))
    assert loading_module.in_canonical_order(scan) is in_order
    assert canonical_order(scan).collect().equals(scan.collect()) is in_order


def test_a_part_already_in_canonical_order_is_written_with_no_sort(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """RM372: a part whose rows are in canonical order streams to its file, so the sort that holds the whole part in
    memory does not run; a part out of order is still sorted. Either way the parts hold the sorted rows."""
    sorts: list[int] = []
    real = loading_module.canonical_order
    monkeypatch.setattr(loading_module, "canonical_order", lambda frame: sorts.append(1) or real(frame))
    expected = pl.read_parquet(staged_calls(SORTED_ROWS, tmp_path / "expected.parquet"))
    for name in ("a", "b"):
        (tmp_path / name).mkdir()

    in_order = loading_module.canonical_parts(staged_calls(SORTED_ROWS, tmp_path / "a" / "calls.parquet"), "calls")
    assert sorts == []
    assert pl.concat([pl.read_parquet(part) for part in in_order]).equals(expected)

    out_of_order = loading_module.canonical_parts(staged_calls([SORTED_ROWS[6], *SORTED_ROWS[:6], SORTED_ROWS[7]], tmp_path / "b" / "calls.parquet"), "calls")
    assert sorts
    assert pl.concat([pl.read_parquet(part) for part in out_of_order]).equals(expected)


def test_a_streamed_part_keeps_its_order_across_row_groups(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """RM372: a part streamed with no sort keeps the staged order through many row groups and across several contigs
    sharing a part: the parts read back are `canonical_order` row for row, and none was sorted."""
    monkeypatch.setattr(loading_module, "SPILL_PART_ROWS", 1_500)
    sorts: list[int] = []
    real = loading_module.canonical_order
    monkeypatch.setattr(loading_module, "canonical_order", lambda frame: sorts.append(1) or real(frame))
    rng = random.Random(372)
    rows = []
    for chrom, count in (("1", 3_000), ("2", 900), ("3", 800), ("X", 700), ("MT", 50), ("chrUn_a", 30)):
        positions = sorted(rng.sample(range(1, 1_000_000), count))
        rows += [(chrom, pos, pos, "ACGT"[pos % 4], ["ACGT"[(pos + 1) % 4]]) for pos in positions]
    rows = [(*row, index) for index, row in enumerate(rows)]
    (tmp_path / "s").mkdir()
    staged = tmp_path / "s" / "calls.parquet"
    staged_calls(rows, tmp_path / "plain.parquet")
    pl.read_parquet(tmp_path / "plain.parquet").write_parquet(staged, row_group_size=97)
    parts = loading_module.canonical_parts(staged, "calls")
    assert sorts == [] and len(parts) > 2
    got = pl.concat([pl.read_parquet(part) for part in parts])
    assert got.equals(real(pl.scan_parquet(staged)).collect())
    assert got["payload"].to_list() == list(range(len(rows)))
