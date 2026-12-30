"""The cached `scan_stats` pass (F26): a load run again reads the warning counts its first run stored,
keyed by everything the pass depends on (`loaders.vcf.stats_key`), and never a result another input
or another version computed."""

import gzip
import hashlib
import json
import math
import struct
import threading
import time
import zipfile
from pathlib import Path

import polars as pl
import pytest

from just_vcf import cache, load, write_vcf_zarr
from just_vcf.bgzf import BgzfWriter
from just_vcf.loaders import text as text_loader
from just_vcf.loaders import vcf
from just_vcf.loaders import vcf_zarr as vcf_zarr_loader
from test_load_vcf import vcf_text, write

RECORDS = [
    "1\t1\t.\tA\t<*>\t.\t.\tEND=50\tGT:GQ:GP\t0/0:40:0,30,40",
    "1\t100\t.\tA\tG\t.\t.\t.\tGT:GQ:GP\t0/1:70000:0,20,30",
    "2\t5\t.\tC\tT\t.\t.\t.\tGT:GQ:GP\t1/1:30:30,20,0",
]
"""A block, an out-of-range GQ (a warning), GP (a float statistic) and two contigs."""


class Spy:
    """Counts the polars-bio stats passes `load` runs, and keeps what each returned and what `to_rows`
    was handed."""

    def __init__(self, monkeypatch: pytest.MonkeyPatch) -> None:
        self.passes: list[dict] = []
        self.handed: list[dict] = []
        scan_stats, to_rows = vcf.scan_stats, vcf.to_rows

        def counted(*args, **kwargs):
            result = scan_stats(*args, **kwargs)
            self.passes.append(result)
            return result

        def seen(records, header, stats, *args, **kwargs):
            self.handed.append(stats)
            return to_rows(records, header, stats, *args, **kwargs)

        monkeypatch.setattr(vcf, "scan_stats", counted)
        monkeypatch.setattr(vcf, "to_rows", seen)

    def runs(self, path: Path, **kwargs) -> tuple[int, tuple]:
        """Load `path`; how many passes that load ran, and what it gave (frames, facets, warnings)."""
        before = len(self.passes)
        loaded = load(path, **kwargs)
        calls, blocks, facets = pl.collect_all([loaded.calls, loaded.blocks, loaded.facets])
        return len(self.passes) - before, (calls, blocks, facets, loaded.warnings)


def same(first: tuple, second: tuple) -> bool:
    return all(a.equals(b) for a, b in zip(first[:3], second[:3], strict=True)) and first[3] == second[3]


def plain(tmp_path: Path) -> Path:
    """Read as it is: no copy, so the key takes the source's digest."""
    return write(tmp_path, vcf_text(RECORDS, fmt=("GT", "GQ", "GP"), info=("END",)))


def zipped(tmp_path: Path, records: list[str] = RECORDS) -> Path:
    """Read through a copy in the cache, so the key takes the copy's digest."""
    path = tmp_path / "calls.zip"
    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr("calls.vcf", vcf_text(records, fmt=("GT", "GQ", "GP"), info=("END",)))
    return path


def stats_files() -> list[Path]:
    return sorted((cache.cache_dir() / "stats").glob(f"*/{vcf.STATS_FILE}"))


@pytest.mark.parametrize("make", [plain, zipped], ids=["as_is", "copy"])
def test_a_load_run_again_reads_the_stats_its_first_run_counted(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, make) -> None:
    spy = Spy(monkeypatch)
    path = make(tmp_path)
    passes, first = spy.runs(path)
    assert passes == 1
    assert "1 GQ value(s) outside 0..65535 set to null" in first[3]
    passes, second = spy.runs(path)
    assert passes == 0
    assert same(first, second)
    # The loader is handed the same values, of the same types, as the pass returned.
    counted, (fresh, cached) = spy.passes[0], spy.handed
    assert fresh == cached and counted.keys() == cached.keys()
    for key, value in counted.items():
        assert type(cached[key]) is type(value), key
        assert cached[key] == value or (isinstance(value, float) and math.isnan(value) and math.isnan(cached[key])), key
    manifest = cache.CacheEntry.model_validate_json(stats_files()[0].parent.with_suffix(".json").read_bytes())
    assert manifest.kind == cache.SCAN_STATS
    assert manifest.facet_id == first[2]["facet_id"][0]
    assert manifest.versions == {name: str(value) for name, value in vcf.stats_versions().items()}


@pytest.mark.parametrize(
    "change",
    [
        pytest.param(lambda m: m.setattr(vcf, "STATS_VERSION", vcf.STATS_VERSION + 1), id="STATS_VERSION"),
        pytest.param(lambda m: m.setattr(vcf, "POLARS_BIO_VERSION", vcf.POLARS_BIO_VERSION + ".post1"), id="polars-bio"),
        pytest.param(lambda m: m.setattr(vcf, "_STATS_CODE", "0" * 64), id="code"),
        pytest.param(lambda m: m.setattr(vcf, "SCAN_OPTIONS", {**vcf.SCAN_OPTIONS, "chunk_size": 16}), id="scan options"),
        pytest.param(
            lambda m: m.setattr(vcf, "READER_DEFINITIONS", {**vcf.READER_DEFINITIONS, (4, 3): {**vcf.READER_DEFINITIONS[(4, 3)], "INFO/XX": "Integer"}}),
            id="reader definitions",
        ),
    ],
)
def test_a_changed_key_input_runs_the_pass_again(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, change) -> None:
    spy = Spy(monkeypatch)
    path = plain(tmp_path)
    assert spy.runs(path)[0] == 1
    with monkeypatch.context() as patched:
        change(patched)
        passes, changed = spy.runs(path)
        assert passes == 1
        assert spy.runs(path)[0] == 0
    passes, again = spy.runs(path)
    assert passes == 0 and same(changed, again)
    assert len(stats_files()) == 2


def test_another_sample_is_another_key(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    spy = Spy(monkeypatch)
    records = ["1\t100\t.\tA\tG\t.\t.\t.\tGT:GQ\t0/1:70000\t1/1:30", "1\t200\t.\tC\tT\t.\t.\t.\tGT:GQ\t0/0:20\t0/1:80000"]
    path = write(tmp_path, vcf_text(records, samples=("S1", "S2"), fmt=("GT", "GQ")))
    passes, first = spy.runs(path, sample="S1")
    assert passes == 1
    passes, second = spy.runs(path, sample="S2")
    assert passes == 1
    assert first[0]["gq"].to_list() == [None, 20] and second[0]["gq"].to_list() == [30, None]
    assert spy.runs(path, sample="S1")[0] == 0 and spy.runs(path, sample="S2")[0] == 0


def test_a_copy_with_other_bytes_is_counted_again(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """A copy written by code that changed without a `REWRITE_VERSION` bump is still the copy polars-bio
    reads: its bytes, not its name, key the stats."""
    spy = Spy(monkeypatch)
    path = zipped(tmp_path)
    passes, first = spy.runs(path)
    assert passes == 1 and first[2]["contig_map"][0].len() == 2
    (copy,) = (cache.cache_dir() / "vcf").glob("*/input.vcf.gz")
    extra = [*RECORDS, "3\t7\t.\tG\tA\t.\t.\t.\tGT:GQ:GP\t0/1:20:20,0,30"]
    with copy.open("wb") as raw, BgzfWriter(raw) as out:
        out.write(vcf_text(extra, fmt=("GT", "GQ", "GP"), info=("END",)).encode())
    passes, second = spy.runs(path)
    assert passes == 1
    assert second[2]["contig_map"][0].len() == 3 and second[0].height == first[0].height + 1


@pytest.mark.parametrize("damage", [lambda text: text[: len(text) // 2], lambda _: "\udcff not json"], ids=["truncated", "garbage"])
def test_a_stats_file_that_does_not_read_whole_is_counted_again(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, damage) -> None:
    spy = Spy(monkeypatch)
    path = plain(tmp_path)
    passes, first = spy.runs(path)
    (stored,) = stats_files()
    whole = stored.read_text()
    stored.write_bytes(damage(whole).encode("utf-8", errors="surrogateescape"))
    passes, second = spy.runs(path)
    assert passes == 1 and same(first, second)
    assert stored.read_text() == whole
    assert spy.runs(path)[0] == 0


def test_a_stats_file_for_another_key_is_counted_again(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    spy = Spy(monkeypatch)
    path = plain(tmp_path)
    spy.runs(path)
    (stored,) = stats_files()
    record = json.loads(stored.read_text())
    stored.write_text(json.dumps({"key": "0" * 64, "stats": {**record["stats"], "out_GQ": 99}}))
    passes, second = spy.runs(path)
    assert passes == 1 and "1 GQ value(s) outside 0..65535 set to null" in second[3]


def test_a_refused_read_is_not_stored_and_the_retry_is_reported_again(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    spy = Spy(monkeypatch)
    extra = ('##GATKCommandLine.X=<ID=X,Version=1,CommandLineOptions="reference=C:\\Users\\x\\ref.fa">',)
    path = write(tmp_path, vcf_text(["1\t100\t.\tA\tG\t.\t.\t.\tGT\t0/1"], extra_meta=extra))
    passes, first = spy.runs(path)
    assert passes == 1 and any("refused the file" in w for w in first[3])
    passes, second = spy.runs(path)
    assert passes == 0 and same(first, second)
    assert len(stats_files()) == 1


def test_a_bcf_load_run_again_reads_its_stats(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    pysam = pytest.importorskip("pysam", reason="pysam (the [reference] extra) writes the BCF fixture")
    text = write(tmp_path, vcf_text(RECORDS, fmt=("GT", "GQ", "GP"), info=("END",)))
    bcf = tmp_path / "calls.bcf"
    with pysam.VariantFile(str(text)) as source, pysam.VariantFile(str(bcf), "wb", header=source.header) as out:
        for record in source:
            out.write(record)
    spy = Spy(monkeypatch)
    passes, first = spy.runs(bcf)
    assert passes == 1
    passes, second = spy.runs(bcf)
    assert passes == 0 and same(first, second)


def test_a_second_session_waits_for_the_first_pass_and_reads_its_result() -> None:
    """The entry's lock is held through the pass: a second loader of the same key waits, then reads
    the first one's result instead of counting (and never sees half a file)."""
    origin = cache.Origin(source_sha256="0" * 64, source_path=None)
    key = "a" * 64
    started, release = threading.Event(), threading.Event()
    computed: list[str] = []
    results: dict[str, dict] = {}

    def first() -> dict:
        computed.append("first")
        started.set()
        release.wait(10)
        return {"n": 1}

    def second() -> dict:
        computed.append("second")
        return {"n": 2}

    one = threading.Thread(target=lambda: results.__setitem__("first", vcf.cached_stats(key, origin, first)))
    one.start()
    assert started.wait(10)
    two = threading.Thread(target=lambda: results.__setitem__("second", vcf.cached_stats(key, origin, second)))
    two.start()
    time.sleep(0.3)
    assert two.is_alive(), "the second loader waits on the entry's lock"
    release.set()
    one.join(10)
    two.join(10)
    assert computed == ["first"]
    assert results == {"first": {"n": 1}, "second": {"n": 1}}


def test_stats_counted_under_other_loader_code_are_swept(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Same `STATS_VERSION`, another `_STATS_CODE`: no load of this code reads that entry again, so the
    sweep retires it rather than leave it until `clear_cache`."""
    monkeypatch.setenv("JUST_VCF_CACHE_GRACE_DAYS", "0")
    path = plain(tmp_path)
    with monkeypatch.context() as edited:
        edited.setattr(vcf, "_STATS_CODE", "0" * 64)
        load(path)
    (old,) = stats_files()
    load(path)
    assert not old.exists()
    assert len(stats_files()) == 1


def test_a_newer_stats_versions_entry_is_kept_whatever_its_code(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """A newer install's entry (a `STATS_VERSION` ahead) is never swept, its code digest differing or not."""
    monkeypatch.setenv("JUST_VCF_CACHE_GRACE_DAYS", "0")
    path = plain(tmp_path)
    with monkeypatch.context() as newer:
        newer.setattr(vcf, "STATS_VERSION", vcf.STATS_VERSION + 1)
        newer.setattr(vcf, "_STATS_CODE", "0" * 64)
        load(path)
    (kept,) = stats_files()
    load(path)
    assert kept.exists()
    assert len(stats_files()) == 2


def test_an_older_stats_version_is_swept(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("JUST_VCF_CACHE_GRACE_DAYS", "0")
    path = plain(tmp_path)
    with monkeypatch.context() as older:
        older.setattr(vcf, "STATS_VERSION", vcf.STATS_VERSION - 1)
        load(path)
    (old,) = stats_files()
    load(path)
    assert not old.exists()
    assert len(stats_files()) == 1


def _store(tmp_path: Path) -> Path:
    """A VCF Zarr store written from `RECORDS` (RM362): its GQ out of range was nulled at load, so the store holds
    none, and its block is left out."""
    return write_vcf_zarr(load(plain(tmp_path)), tmp_path / "calls.vcz").path


def test_a_store_load_run_again_reads_the_stats_its_first_run_counted(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """RM362 (4): a VCF Zarr store's pass is cached as a VCF's is, under its content digest and its request."""
    store = _store(tmp_path)
    spy = Spy(monkeypatch)
    before = len(stats_files())
    passes, first = spy.runs(store)
    assert passes == 1 and len(stats_files()) == before + 1
    passes, second = spy.runs(store)
    assert passes == 0 and same(first, second)
    manifest = cache.CacheEntry.model_validate_json(stats_files()[-1].parent.with_suffix(".json").read_bytes())
    assert manifest.kind == cache.SCAN_STATS and manifest.versions == {name: str(value) for name, value in vcf.stats_versions().items()}


def test_a_changed_chunk_of_a_store_is_counted_again(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """The control: a GQ past 65535 written into the store's chunk after a first load is counted, and warned
    about, by the second; the first load's counts are not read for it."""
    store = _store(tmp_path)
    spy = Spy(monkeypatch)
    passes, first = spy.runs(store)
    assert passes == 1 and not any("GQ value(s) outside" in warning for warning in first[3])
    chunk = store / "call_GQ" / "0.0"
    raw = bytearray(gzip.decompress(chunk.read_bytes()))
    raw[0:4] = struct.pack("<i", 70000)
    chunk.write_bytes(gzip.compress(bytes(raw), mtime=0))
    passes, second = spy.runs(store)
    assert passes == 1
    assert "1 GQ value(s) outside 0..65535 set to null" in second[3]


def test_the_stats_code_digest_covers_the_store_loader() -> None:
    """`vcf_zarr.records` shapes the records the pass counts, so its source is in the code digest beside the VCF
    loader's: an edit to it never reads a count an older edit computed."""
    sources = b"".join(Path(module.__file__).read_bytes() for module in (vcf, text_loader, vcf_zarr_loader))
    assert vcf._STATS_CODE == hashlib.sha256(sources).hexdigest()


def every_key_counted(hq: pl.DataType = pl.Int32) -> pl.DataFrame:
    """Shaped records (`vcf.shape_records`' columns, every carried key in them) that give every count of
    `vcf.ZERO_WITHOUT` something to count, but the two of HQ values that are no whole number, which HQ read as text
    (`hq` String) gives."""
    schema = {"chrom": pl.String, "start": pl.UInt32, "ref": pl.String, "alt": pl.String}
    schema |= {f"fmt_{key}": vcf._dtype(number, kind) for key, (number, kind) in vcf.FORMAT_KEYS.items()}
    schema |= {f"info_{key}": pl.List(vcf._dtype("1", kind)) if key in vcf._LIST_INFO else vcf._dtype("1", kind) for key, (_, kind) in vcf.INFO_KEYS.items()}
    schema |= {"fmt_HQ": pl.List(hq), "fmt_GQ": pl.Int64, "fmt_DP": pl.Int64, "fmt_MIN_DP": pl.Int64, "info_SVLEN": pl.List(pl.Int64)}
    schema |= {f"info_{key}": pl.List(pl.String) for key in vcf.IMPUTATION_QUALITY}
    rows = [
        # Lengths that fit no allele count, values past every bound, a called and an uncalled allele with an HQ each.
        {"alt": "G", "fmt_GT": "0/1", "fmt_GQ": 70_000, "fmt_DP": -1, "fmt_MIN_DP": 2**32, "fmt_AD": [1], "fmt_PL": [1], "fmt_GL": [1.0],
         "fmt_GP": [0.2, 0.2], "fmt_PP": [1], "fmt_HQ": [99_999, 20], "fmt_PS": 5, "fmt_PSL": ["a", "b"], "fmt_PSO": [-1, 1], "fmt_PSQ": [70_000, 1]},
        {"alt": "G", "fmt_GT": "./1", "fmt_HQ": [20, 30], "fmt_PSL": ["a", "b"], "fmt_PSO": [1], "fmt_PSQ": [1]},
        {"alt": "G", "fmt_GT": "0|1", "fmt_HQ": [20, 30, 40], "fmt_PSL": ["a"]},
        {"alt": "<DEL>", "fmt_GT": "0/1", "info_END": 500, "info_SVLEN": [-3], "info_CIPOS": [1], "info_CIEND": [1], "info_CN": [1.0, 2.0], "info_SVCLAIM": ["X"],
         "info_JUST_VCF_EVIDENCE": "other"},
        {"alt": "<DEL>", "fmt_GT": "0/1", "info_SVLEN": [2**31], "info_SVCLAIM": ["D", "J"]},
        {"alt": "G", "fmt_GT": "0/1", "info_END": 900, "info_SVLEN": [1, 2]},
        {"alt": "G", "fmt_GT": "0/1", **{f"info_{key}": ["0.1", "0.2"] for key in vcf.IMPUTATION_QUALITY}},
        {"alt": "G", "fmt_GT": "0/1", **{f"info_{key}": ["x"] for key in vcf.IMPUTATION_QUALITY}},
        {"alt": "G", "fmt_GT": "0/1", "info_R2": ["0.1"], "info_DR2": ["0.2"]},
        {"alt": "<*>", "fmt_GT": "0/0", "info_END": 1200},
        {"alt": "", "fmt_GT": "0/0", "info_END": 1300},
    ]
    if hq == pl.String:
        texts = [["30.5", "x"], ["20", "99999"], ["20", "30", "40"]]
        rows = [{**row, "fmt_HQ": text} for row, text in zip(rows, texts)] + rows[3:]
    return pl.DataFrame([{"chrom": "1", "start": 100 * (i + 1), "ref": "A", **row} for i, row in enumerate(rows)], schema=schema)


@pytest.mark.parametrize("hq", [pl.Int32, pl.String], ids=["whole", "text"])
def test_a_count_no_row_can_give_is_the_pass_without_looking(hq: pl.DataType) -> None:
    """RM403: with a column null on every row, `scan_stats` told so gives what it gives by looking, for every
    column a count needs, alone and all together. The columns filled, the counts are not 0: the test sees them."""
    filled = every_key_counted(hq)
    counted = vcf.scan_stats(filled.lazy())
    silent = {"not_whole_HQ", "not_number_HQ"} if hq == pl.Int32 else set()
    assert {name for name in vcf.ZERO_WITHOUT if not counted[name]} == silent
    assert counted["gp_max"] is not None and counted["any_block"]
    columns = sorted({column for needed in vcf.ZERO_WITHOUT.values() for column in needed})
    for absent in [*({column} for column in columns), set(columns)]:
        records = filled.with_columns(pl.lit(None, dtype=filled.schema[column]).alias(column) for column in absent).lazy()
        looked, told = vcf.scan_stats(records), vcf.scan_stats(records, absent=frozenset(absent))
        assert told == looked, absent
        assert {name: type(value) for name, value in told.items()} == {name: type(value) for name, value in looked.items()}


def test_a_wrong_entry_in_the_table_of_zeros_is_seen(monkeypatch: pytest.MonkeyPatch) -> None:
    """The control: `any_block` reads more than INFO END (a `<*>` record is a block without it), so an entry
    saying it is 0 without END disagrees with the pass that looks."""
    filled = every_key_counted()
    records = filled.with_columns(pl.lit(None, dtype=filled.schema["info_END"]).alias("info_END")).lazy()
    monkeypatch.setitem(vcf.ZERO_WITHOUT, "any_block", ("info_END",))
    assert vcf.scan_stats(records)["any_block"] is True
    assert vcf.scan_stats(records, absent=frozenset({"info_END"}))["any_block"] == 0


ONE_OF_EACH = {
    "GQ": "30", "HQ": "20,30", "DP": "9", "AD": "4,5", "PL": "30,0,40", "GL": "-3,0,-4", "GP": "0.1,0.8,0.1", "PP": "30,0,40", "DS": "1", "FT": "PASS", "PS": "7", "MIN_DP": "3", "CN": "2",
}
"""A readable value of each FORMAT key a VCF 4.2 header can declare, on a `0|1` row of one ALT."""


def _declared(key: str) -> str:
    number, kind = vcf.FORMAT_KEYS[key]
    return f'##FORMAT=<ID={key},Number={number},Type={kind},Description="{key}">'


@pytest.mark.parametrize("keys", [(), *((key,) for key in ONE_OF_EACH), tuple(ONE_OF_EACH)], ids=lambda keys: "+".join(keys) or "GT")
def test_a_load_told_what_is_absent_gives_the_frames_of_one_that_looks(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, keys: tuple[str, ...]) -> None:
    """RM403: `absent_columns` names only columns no row fills, and the calls, blocks, warnings and counts of a load
    are those of a load told nothing."""
    records = [
        "\t".join(["1", str(pos), ".", "A", "G", "50", ".", ".", ":".join(["GT", *keys]), ":".join([gt, *(ONE_OF_EACH[key] for key in keys)])])
        for pos, gt in ((100, "0|1"), (200, "1/0"), (300, "0/1"))
    ]
    path = write(tmp_path, vcf_text(records, extra_meta=tuple(_declared(key) for key in keys)))
    seen: list[tuple[pl.DataFrame, frozenset[str]]] = []
    scan_stats = vcf.scan_stats

    def spied(frame: pl.LazyFrame, unsourced: pl.LazyFrame | None = None, absent: frozenset[str] = frozenset()) -> dict:
        seen.append((frame.collect(), absent))
        return scan_stats(frame, unsourced, absent)

    monkeypatch.setattr(vcf, "scan_stats", spied)
    told = load(path)
    told_frames = pl.collect_all([told.calls, told.blocks])
    ((frame, absent),) = seen
    empty = {name for name in frame.columns if name.startswith(("fmt_", "info_")) and frame[name].null_count() == frame.height}
    assert absent == empty
    cache.clear_cache()
    monkeypatch.setattr(vcf, "absent_columns", lambda *args: frozenset())
    looked = load(path)
    looked_frames = pl.collect_all([looked.calls, looked.blocks])
    assert seen[1][1] == frozenset() and scan_stats(frame.lazy()) == scan_stats(frame.lazy(), absent=absent)
    for ours, theirs in zip(told_frames, looked_frames, strict=True):
        assert ours.schema == theirs.schema and ours.equals(theirs)
    assert told.warnings == looked.warnings
    for column, key in (("hq", "HQ"), ("dosage", "DS"), ("gp", "GP")):
        assert (told_frames[0][column].null_count() == 0) == (key in keys or (column == "gp" and "PP" in keys)), column


@pytest.mark.parametrize("block", [False, True], ids=["no_block", "one_block"])
def test_a_file_without_a_block_is_not_read_again_for_its_blocks(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, block: bool) -> None:
    """RM403: where the stats pass met no block, the blocks plan reads no file; where it met one, it does, and the block
    is there."""
    plans: list[pl.LazyFrame] = []
    to_rows = vcf.to_rows

    def kept(*args, **kwargs):
        calls, blocks, warnings = to_rows(*args, **kwargs)
        plans.extend((calls, blocks))
        return calls, blocks, warnings

    monkeypatch.setattr(vcf, "to_rows", kept)
    loaded = load(write(tmp_path, vcf_text(RECORDS if block else RECORDS[1:], fmt=("GT", "GQ", "GP"), info=("END",))))
    calls, blocks = plans
    assert "SCAN" in calls.explain()
    assert ("PYTHON SCAN" in blocks.explain().upper()) is block
    assert loaded.blocks.collect().height == block and loaded.calls.collect().height == 2
