"""`load(..., keep_fields=[...])`: INFO and FORMAT keys the schema does not carry, opted in to one
`calls.extra` struct (SCHEMA.md Decision 9 B, RM310). The header is DRAGEN's shape: INFO DP beside
FORMAT DP, FORMAT JDP and AF, a Flag and a String."""

import gzip
import json
import math
import re
import struct
import zipfile
from pathlib import Path

import polars as pl
import polars_bio as pb
import pytest

from just_vcf import load, rejoin_split, write_vcf, write_vcf_zarr
from just_vcf.formats import REGISTRY, get_spec
from just_vcf.loaders.vcf import CARRIED_COLUMNS, FORMAT_KEYS, FORMATS, INFO_KEYS, SPLIT_INFO_KEY, SPLIT_MARKER_ID
from just_vcf.loading import LOADABLE_FORMATS
from just_vcf.schema import BLOCKS, CALLS, EXTRA
from just_vcf.store import Store, StoreError
from just_vcf import loading as loading_module
from test_load_fbvs import COLUMNS as MERGE_COLUMNS
from test_load_fbvs import FB_ONLY, FB_SHARED, VS_ONLY
from test_load_fbvs import META as MERGE_META
from test_spill_streams import fallback_nodes
from test_vcf_zarr import vlen

META = (
    "##fileformat=VCFv4.2",
    "##contig=<ID=chr1,length=248956422>",
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth (informative and non-informative)">',
    '##INFO=<ID=DB,Number=0,Type=Flag,Description="dbSNP membership">',
    '##INFO=<ID=TAG,Number=1,Type=String,Description="A text tag">',
    '##INFO=<ID=MQRS,Number=1,Type=Float,Description="Not kept by any test">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth (reads with MQ=255 or with bad mates are filtered)">',
    '##FORMAT=<ID=JDP,Number=1,Type=Integer,Description="Total depth from all alleles in duplicated regions">',
    '##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele fractions for alt alleles in the order listed">',
)
COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1"
RECORDS = (
    "chr1\t100\t.\tA\tG\t50\tPASS\tDP=14;DB;TAG=x;MQRS=0.5\tGT:DP:AF\t0/1:8:0.4",
    "chr1\t200\t.\tC\tT,G\t50\tPASS\tDP=30\tGT:DP:JDP:AF\t1/2:25:40:0.3,0.5",
    "chr1\t300\t.\tG\tA\t50\tPASS\t.\tGT:JDP\t1/1:12",
)
KEEP = ["info.TAG", "format.JDP", "info.DP", "format.AF", "info.DB"]
"""Not in sorted order: `extra` sorts its fields by name, whatever the caller's order."""


def write(tmp_path: Path, meta: tuple[str, ...] = META, records: tuple[str, ...] = RECORDS, name: str = "dragen.vcf",
          columns: str = COLUMNS) -> Path:
    path = tmp_path / name
    path.write_text("\n".join([*meta, columns, *records]) + "\n")
    return path


def extra_of(loaded) -> pl.DataFrame:
    return loaded.calls.select("pos", pl.col(EXTRA).struct.unnest()).collect()


def test_kept_fields_land_in_extra_sorted_typed_and_per_record(tmp_path: Path) -> None:
    loaded = load(write(tmp_path), keep_fields=KEEP)
    schema = loaded.calls.collect_schema()
    assert schema.names() == [*CALLS.names(), EXTRA]
    assert schema[EXTRA] == pl.Struct(
        {
            "format.AF": pl.List(pl.Float32),
            "format.JDP": pl.Int32,
            "info.DB": pl.Boolean,
            "info.DP": pl.Int32,
            "info.TAG": pl.String,
        }
    )
    rows = {row["pos"]: row for row in extra_of(loaded).iter_rows(named=True)}
    assert [rows[pos]["info.DP"] for pos in (100, 200, 300)] == [14, 30, None]
    assert [rows[pos]["format.JDP"] for pos in (100, 200, 300)] == [None, 40, 12]
    assert [rows[pos]["info.DB"] for pos in (100, 200, 300)] == [True, False, False]
    assert [rows[pos]["info.TAG"] for pos in (100, 200, 300)] == ["x", None, None]
    assert [rows[pos]["format.AF"] for pos in (100, 200, 300)] == [pytest.approx([0.4]), pytest.approx([0.3, 0.5]), None]
    # The schema's own dp is FORMAT/DP, untouched by INFO/DP beside it.
    assert loaded.calls.collect()["dp"].to_list() == [8, 25, None]


def test_a_kept_key_leaves_dropped_fields_and_the_rest_stays(tmp_path: Path) -> None:
    path = write(tmp_path)
    plain = load(path).facets.collect()["dropped_fields"][0].to_list()
    kept = load(path, keep_fields=["info.DP", "format.JDP"]).facets.collect()["dropped_fields"][0].to_list()
    assert set(plain) - set(kept) == {"INFO/DP", "FORMAT/JDP"}
    assert set(kept) == {"INFO/DB", "INFO/TAG", "INFO/MQRS", "FORMAT/AF"}


def test_without_keep_fields_the_frame_is_the_shared_schema_and_the_rows_are_the_same(tmp_path: Path) -> None:
    path = write(tmp_path)
    plain, kept = load(path), load(path, keep_fields=KEEP)
    empty_list = load(path, keep_fields=[])
    assert plain.calls.collect_schema() == CALLS
    assert empty_list.calls.collect_schema() == CALLS
    assert kept.calls.drop(EXTRA).collect().equals(plain.calls.collect())
    # keep_fields does not enter the facet's id: it identifies the data, as `subject` does not.
    assert kept.facets.collect()["facet_id"].to_list() == plain.facets.collect()["facet_id"].to_list()


def test_the_callers_order_does_not_change_extra(tmp_path: Path) -> None:
    path = write(tmp_path)
    forward, backward = load(path, keep_fields=KEEP), load(path, keep_fields=list(reversed(KEEP)))
    assert forward.calls.collect_schema()[EXTRA] == backward.calls.collect_schema()[EXTRA]
    assert forward.calls.collect().equals(backward.calls.collect())


def test_a_key_the_file_does_not_declare_is_null_and_warned_never_an_error(tmp_path: Path) -> None:
    records = (*RECORDS, "chr1\t400\t.\tT\tC\t50\tPASS\tXU=7\tGT:DP\t0/1:9")
    loaded = load(write(tmp_path, records=records), keep_fields=["info.DP", "info.NOPE", "format.NOPE", "info.XU"])
    extra = extra_of(loaded)
    assert extra.schema["info.NOPE"] == pl.String and extra.schema["format.NOPE"] == pl.String
    assert extra["info.NOPE"].null_count() == extra.height == extra["format.NOPE"].null_count() == extra["info.XU"].null_count()
    assert extra["info.DP"].to_list() == [14, 30, None, None]
    named = [w for w in loaded.warnings if "does not declare" in w]
    assert len(named) == 1 and all(name in named[0] for name in ("format.NOPE", "info.NOPE", "info.XU"))
    dropped = loaded.facets.collect()["dropped_fields"][0].to_list()
    # The rows use XU undeclared: not read, so still dropped. NOPE is in no row, so in no list.
    assert "INFO/XU" in dropped and "INFO/NOPE" not in dropped and "FORMAT/NOPE" not in dropped


@pytest.mark.parametrize("name", ["DP", "sample.DP", "INFO.DP", "info.", "format.", ".DP", "", 7])
def test_a_name_not_namespaced_is_refused_before_the_file_is_read(tmp_path: Path, name) -> None:
    with pytest.raises(ValueError, match="keep_fields") as refused:
        load(tmp_path / "absent.vcf", keep_fields=[name])
    assert repr(name) in str(refused.value)


def test_a_single_string_and_a_name_twice_are_refused(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="not one string"):
        load(tmp_path / "absent.vcf", keep_fields="info.DP")
    with pytest.raises(ValueError, match="'info.DP' given more than once"):
        load(tmp_path / "absent.vcf", keep_fields=["info.DP", "format.JDP", "info.DP"])


@pytest.mark.parametrize(
    "name", [f"format.{key}" for key in FORMAT_KEYS] + [f"info.{key}" for key in INFO_KEYS]
)
def test_every_carried_key_is_refused_naming_its_column(tmp_path: Path, name: str) -> None:
    """Every key the loader carries has a column named for it: a key added to FORMAT_KEYS or INFO_KEYS
    without its entry in CARRIED_COLUMNS fails here."""
    header = name.replace("format.", "FORMAT/").replace("info.", "INFO/")
    column = CARRIED_COLUMNS[header].split(" ")[0]
    frame, _, name_in_frame = column.partition(".")
    assert name_in_frame in {"calls": CALLS, "blocks": BLOCKS}[frame].names()
    with pytest.raises(ValueError, match=rf"carried already, as {re.escape(column)}\b"):
        load(tmp_path / "absent.vcf", keep_fields=[name])


@pytest.mark.parametrize("key", [SPLIT_MARKER_ID, SPLIT_INFO_KEY])
def test_a_split_marker_is_refused_naming_split_signal(tmp_path: Path, key: str) -> None:
    with pytest.raises(ValueError, match="split_signal"):
        load(tmp_path / "absent.vcf", keep_fields=[f"info.{key}"])


def test_a_split_marker_named_by_its_description_is_refused_once_the_header_is_read(tmp_path: Path) -> None:
    marker = '##INFO=<ID=OLD_REC,Number=1,Type=String,Description="Original variant. Format: CHR|POS|REF|ALT|USED_ALT_IDX">'
    with pytest.raises(ValueError, match="'info.OLD_REC' marks a split record in this file"):
        load(write(tmp_path, meta=(*META, marker)), keep_fields=["info.OLD_REC"])


NOT_VCF = sorted(spec.id for spec in REGISTRY if spec.id in LOADABLE_FORMATS - FORMATS and spec.example is not None)


@pytest.mark.parametrize("format_id", NOT_VCF)
def test_a_format_without_info_or_format_fields_refuses_keep_fields(tmp_path: Path, format_id: str) -> None:
    path = tmp_path / "example.zip"
    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr("example.txt", get_spec(format_id).example.encode())
    with pytest.raises(ValueError, match=rf"VCF, gVCF and VCF Zarr loads only: {format_id} has no INFO or FORMAT fields"):
        load(path, keep_fields=["info.DP"])
    assert EXTRA not in load(path, keep_fields=[]).calls.collect_schema()


def test_a_format_flag_cannot_be_read_and_stays_dropped(tmp_path: Path) -> None:
    """VCF allows no Flag in FORMAT and polars-bio refuses the header for one: the key is not carried,
    as Decision 9 has it, and the file loads as it does without keep_fields."""
    meta = (*META, '##FORMAT=<ID=FF,Number=0,Type=Flag,Description="A FORMAT flag">')
    path = write(tmp_path, meta=meta)
    plain, kept = load(path), load(path, keep_fields=["format.FF", "info.DP"])
    assert extra_of(kept)["format.FF"].to_list() == [None, None, None]
    assert extra_of(kept).schema["format.FF"] == pl.Boolean
    assert extra_of(kept)["info.DP"].to_list() == [14, 30, None]
    assert any("format.FF (Type=Flag" in w for w in kept.warnings), kept.warnings
    assert "FORMAT/FF" in kept.facets.collect()["dropped_fields"][0].to_list()
    assert kept.calls.drop(EXTRA).collect().equals(plain.calls.collect())


def test_a_type_the_version_refuses_cannot_be_read_and_stays_dropped(tmp_path: Path) -> None:
    """VCF 4.3 reserves INFO AF as Float; declared Integer, polars-bio's reader refuses the header."""
    meta = (
        "##fileformat=VCFv4.3",
        *META[1:],
        '##INFO=<ID=AF,Number=A,Type=Integer,Description="Allele frequency, mistyped">',
    )
    records = ("chr1\t100\t.\tA\tG\t50\tPASS\tDP=14;AF=1\tGT:DP\t0/1:8",)
    loaded = load(write(tmp_path, meta=meta, records=records), keep_fields=["info.AF", "info.DP"])
    assert extra_of(loaded).row(0, named=True) == {"pos": 100, "info.AF": None, "info.DP": 14}
    assert any("info.AF (Type=Integer, VCF 4.3 reserves Float" in w for w in loaded.warnings), loaded.warnings
    assert "INFO/AF" in loaded.facets.collect()["dropped_fields"][0].to_list()


def test_a_kept_list_value_polars_bio_cannot_parse_is_left_out_by_name(tmp_path: Path) -> None:
    records = (*RECORDS, "chr1\t400\t.\tT\tC\t50\tPASS\tDP=9\tGT:AF\t0/1:x")
    loaded = load(write(tmp_path, records=records), keep_fields=["format.AF", "info.DP"])
    extra = extra_of(loaded)
    assert extra["format.AF"].to_list() == [None] * 4 and extra["info.DP"].to_list() == [14, 30, None, 9]
    assert any(w.startswith("FORMAT/AF not carried: polars-bio cannot parse") for w in loaded.warnings), loaded.warnings
    assert "FORMAT/AF" in loaded.facets.collect()["dropped_fields"][0].to_list()


def test_a_kept_value_failing_with_no_key_named_leaves_every_kept_key_out_never_the_load(tmp_path: Path) -> None:
    """A single-value field that does not parse (INFO DP `30.5` under Integer) fails polars-bio's reader
    naming no key. Without keep_fields the structural copy leaves DP's line out and the file loads; with
    DP kept, the copy declaring it is refused too, and the loader reads again without the kept keys
    rather than fail a load the caller only added an opt-in to."""
    records = ("chr1\t100\t.\tA\tG\t50\tPASS\tDP=30.5\tGT:DP:JDP\t0/1:8:9",)
    path = write(tmp_path, records=records)
    plain, kept = load(path), load(path, keep_fields=["format.JDP", "info.DP"])
    assert kept.calls.drop(EXTRA).collect().equals(plain.calls.collect())
    assert extra_of(kept).row(0, named=True) == {"pos": 100, "format.JDP": None, "info.DP": None}
    assert any("refused the copy declaring the kept key(s)" in w and "format.JDP, info.DP" in w for w in kept.warnings), kept.warnings
    assert {"INFO/DP", "FORMAT/JDP"} <= set(kept.facets.collect()["dropped_fields"][0].to_list())


def test_a_structural_copy_without_the_kept_keys_is_never_reused_for_them(tmp_path: Path) -> None:
    """A header polars-bio refuses (a Windows path in a GATK command line) is read through a structural
    copy of only the lines the frames need. A load without keep_fields writes one without INFO/DP; a
    load asking for DP must not read that copy, where DP is undeclared and so null on every row."""
    meta = (*META, '##GATKCommandLine.X=<ID=X,Version=1,CommandLineOptions="reference=C:\\Users\\x\\ref.fa">')
    path = write(tmp_path, meta=meta)
    plain = load(path)
    assert any("refused the file" in w for w in plain.warnings)
    kept = load(path, keep_fields=["info.DP", "format.JDP"])
    assert extra_of(kept)["info.DP"].to_list() == [14, 30, None]
    assert extra_of(kept)["format.JDP"].to_list() == [None, 40, 12]
    # And the copy a load without keep_fields reads is still its own.
    assert load(path).calls.collect().equals(plain.calls.collect())


def test_a_multi_sample_file_keeps_the_chosen_samples_values(tmp_path: Path) -> None:
    records = (
        "chr1\t100\t.\tA\tG\t50\tPASS\tDP=14\tGT:DP:JDP\t0/1:8:11\t1/1:6:22",
        "chr1\t200\t.\tC\tT\t50\tPASS\tDP=30\tGT:DP:JDP\t0/0:25:33\t0/1:5:44",
    )
    path = write(tmp_path, records=records, columns=f"{COLUMNS}\tS2")
    first, second = (load(path, sample=sample, keep_fields=["format.JDP", "info.DP"]) for sample in ("S1", "S2"))
    assert extra_of(first)["format.JDP"].to_list() == [11, 33]
    assert extra_of(second)["format.JDP"].to_list() == [22, 44]
    assert extra_of(first)["info.DP"].to_list() == extra_of(second)["info.DP"].to_list() == [14, 30]


def test_the_store_refuses_extra_and_writes_nothing(tmp_path: Path) -> None:
    """A store reads every facet's calls back as one frame, which two shapes of `extra` cannot be: a
    Loaded carrying it is refused whole, and the same file loaded without keep_fields goes in."""
    path = write(tmp_path)
    store = Store.open(tmp_path / "store", subject="someone")
    with pytest.raises(StoreError, match="load without keep_fields"):
        store.add(load(path, subject="someone", keep_fields=["info.DP"]))
    assert store.facet_ids == ()
    assert len(store.add(load(path, subject="someone")).added) == 1


def test_a_gvcf_keeps_fields_on_its_calls_and_its_blocks_stay_the_shared_frame(tmp_path: Path) -> None:
    meta = (*META, '##INFO=<ID=END,Number=1,Type=Integer,Description="End">', '##ALT=<ID=NON_REF,Description="Any other allele">')
    records = (
        "chr1\t100\t.\tA\tG,<NON_REF>\t50\tPASS\tDP=14\tGT:DP:JDP\t0/1:8:9",
        "chr1\t101\t.\tC\t<NON_REF>\t.\t.\tEND=150;DP=20\tGT:DP\t0/0:20",
        "chr1\t151\t.\tT\tC,<NON_REF>\t50\tPASS\tDP=30\tGT:DP:JDP\t1/1:25:31",
    )
    plain, kept = (load(write(tmp_path, meta=meta, records=records, name="sample.g.vcf"), keep_fields=keep) for keep in (None, ["format.JDP", "info.DP"]))
    assert kept.blocks.collect_schema() == BLOCKS
    assert kept.blocks.collect().equals(plain.blocks.collect()) and kept.blocks.collect().height == 1
    assert extra_of(kept).rows() == [(100, 9, 14), (151, 31, 30)]


def test_a_merge_keeps_sf_beside_the_rows_it_selects(tmp_path: Path) -> None:
    """In PGP-HMS's freeBayes+VarScan2 merge INFO/SF also picks each caller's rows: kept, it is read
    for both, and each caller's facet carries the same shape of extra."""
    merge_meta = [line for line in MERGE_META]
    records = [FB_SHARED, FB_ONLY, VS_ONLY]
    path = tmp_path / "merge.vcf"
    path.write_text("\n".join([*merge_meta, f"{MERGE_COLUMNS}\tSample1", *records]) + "\n")
    plain, kept = load(path), load(path, keep_fields=["info.SF", "info.AC"])
    assert kept.facets.collect().height == 2
    assert kept.calls.drop(EXTRA).collect().equals(plain.calls.collect())
    rows = kept.calls.select("pos", pl.col(EXTRA).struct.unnest()).collect()
    assert sorted(rows.rows()) == sorted([(752566, [2], ["0", "1"]), (752721, [1], ["0"]), (776546, [1], ["1"])])
    for facet in kept.facets.collect().iter_rows(named=True):
        assert "INFO/SF" not in facet["dropped_fields"] and "INFO/AC" not in facet["dropped_fields"]


def test_a_merge_part_read_before_another_s_retry_keeps_its_declaration(tmp_path: Path) -> None:
    """Two callers' columns, one header: freeBayes's part reads FORMAT XL, then VarScan2's column holds a
    value polars-bio cannot parse and its retry leaves XL out. freeBayes's values keep their declaration;
    VarScan2's facet has none of them and lists XL dropped. A key no part read would have none."""
    meta = [*MERGE_META, '##FORMAT=<ID=XL,Number=.,Type=Integer,Description="A kept list">']
    records = [
        "chr1\t752566\t.\tG\tA\t425.3\tPASS\tAC=2;SF=0,1\tGT:XL\t0/1:1,2\t0/1:x,3",
        "chr1\t776546\t.\tA\tG\t.\tPASS\tAC=1;SF=1\tGT:XL\t./.:.\t0/1:4,5",
    ]
    path = tmp_path / "merge.vcf"
    path.write_text("\n".join([*meta, f"{MERGE_COLUMNS}\tFB\tVS", *records]) + "\n")
    for attempt in ("cold", "warm"):
        loaded = load(path, keep_fields=["format.XL"])
        facets = {row["caller"]: row for row in loaded.facets.collect().iter_rows(named=True)}
        values = {
            caller: loaded.calls.filter(pl.col("facet_id") == facet["facet_id"]).select(pl.col(EXTRA).struct.field("format.XL")).collect().to_series().to_list()
            for caller, facet in facets.items()
        }
        assert values == {"freeBayes": [[1, 2]], "VarScan2": [None, None]}, attempt
        assert "FORMAT/XL" in facets["VarScan2"]["dropped_fields"] and "FORMAT/XL" not in facets["freeBayes"]["dropped_fields"]
        assert [(d.name, d.number, d.type) for d in loaded.extra_declarations] == [("format.XL", ".", "Integer")], attempt


def test_a_bcf_keeps_fields_as_its_text_does(tmp_path: Path) -> None:
    pysam = pytest.importorskip("pysam", reason="pysam (the [reference] extra) writes the BCF")
    text = write(tmp_path)
    bcf = tmp_path / "dragen.bcf"
    with pysam.VariantFile(str(text)) as source, pysam.VariantFile(str(bcf), "wb", header=source.header) as out:
        for record in source:
            out.write(record)
    from_text, from_bcf = load(text, keep_fields=KEEP), load(bcf, keep_fields=KEEP)
    assert from_bcf.facets.collect()["format_id"].to_list() == ["bcf"]
    assert extra_of(from_bcf).equals(extra_of(from_text))
    assert from_bcf.extra_declarations == from_text.extra_declarations


def test_the_kept_struct_streams_in_the_spill(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """`extra` is built in the plan the loader sinks: no in-memory fallback node for it (F26)."""
    spill_files = loading_module._spill_files
    plans: list[tuple[str, pl.LazyFrame]] = []

    def watched(facet_id: str, calls: pl.LazyFrame, blocks: pl.LazyFrame, origin) -> tuple[list[Path], list[Path]]:
        plans.extend([("calls", calls), ("blocks", blocks)])
        return spill_files(facet_id, calls, blocks, origin)

    monkeypatch.setattr(loading_module, "_spill_files", watched)
    load(write(tmp_path), keep_fields=KEEP)
    assert EXTRA in dict(plans)["calls"].collect_schema()
    assert {frame: nodes for frame, plan in plans if (nodes := fallback_nodes(plan))} == {}


# --- RM312: the declarations, and extra written back out ------------------------------------------


def test_each_kept_key_read_carries_its_declaration(tmp_path: Path) -> None:
    meta = (*META, '##INFO=<ID=QT,Number=.,Type=String,Description="A \\"quoted\\" tag, back\\\\slash">')
    loaded = load(write(tmp_path, meta=meta), keep_fields=[*KEEP, "info.QT", "info.NOPE"])
    declared = {d.name: d for d in loaded.extra_declarations}
    # One per key read, sorted as extra's fields are; a key the file does not declare has none.
    assert [d.name for d in loaded.extra_declarations] == sorted(KEEP + ["info.QT"])
    for line in (*META[2:], meta[-1]):
        attrs = dict(re.findall(r'(\w+)=("(?:[^"\\]|\\.)*"|[^,>]*)', line[line.index("<") + 1 :]))
        name = f"{line[2:line.index('=')].lower()}.{attrs['ID']}"
        if name not in declared:
            continue
        assert (declared[name].number, declared[name].type) == (attrs["Number"], attrs["Type"])
        assert declared[name].description == re.sub(r'\\(["\\])', r"\1", attrs["Description"][1:-1])
        assert declared[name].dtype == loaded.calls.collect_schema()[EXTRA].to_schema()[name]
    assert declared["info.QT"].description == 'A "quoted" tag, back\\slash'
    assert load(write(tmp_path), keep_fields=[]).extra_declarations == ()


def test_a_key_left_out_by_a_retry_has_no_declaration(tmp_path: Path) -> None:
    records = (*RECORDS, "chr1\t400\t.\tT\tC\t50\tPASS\tDP=9\tGT:AF\t0/1:x")
    loaded = load(write(tmp_path, records=records), keep_fields=["format.AF", "info.DP"])
    assert [d.name for d in loaded.extra_declarations] == ["info.DP"]


def round_trip(loaded, path: Path):
    written = write_vcf(loaded, path, compress=False)
    return written, load(path, keep_fields=[field.name for field in loaded.calls.collect_schema()[EXTRA].fields])


def test_write_vcf_writes_extra_back_and_it_loads_as_it_was(tmp_path: Path) -> None:
    """DRAGEN's shape: INFO DP beside FORMAT DP, FORMAT JDP and AF (Number=A), a Flag and a String."""
    loaded = load(write(tmp_path), keep_fields=KEEP)
    written, again = round_trip(loaded, tmp_path / "out.vcf")
    assert not any("not written" in w for w in written.warnings), written.warnings
    assert again.calls.collect_schema() == loaded.calls.collect_schema()
    assert extra_of(again).equals(extra_of(loaded))
    assert again.extra_declarations == loaded.extra_declarations
    assert again.calls.drop(EXTRA, "facet_id").collect().select("dp", "gt", "alts").equals(loaded.calls.collect().select("dp", "gt", "alts"))
    lines = (tmp_path / "out.vcf").read_text().splitlines()
    # Each kept key under the source's own line, word for word.
    kept = {f"{'INFO' if name.startswith('info.') else 'FORMAT'}/{name.split('.', 1)[1]}" for name in KEEP}
    source_lines = [line for line in META if re.match(r"^##(INFO|FORMAT)=<ID=([^,]+)", line) and "/".join(re.match(r"^##(INFO|FORMAT)=<ID=([^,]+)", line).groups()) in kept]
    assert len(source_lines) == len(KEEP) and all(line in lines for line in source_lines)
    # The file is the one the same rows without extra give, plus the kept keys' lines and values.
    plain = write_vcf(load(write(tmp_path)), tmp_path / "plain.vcf", compress=False)
    assert plain.rows_written == written.rows_written


def test_text_values_are_percent_encoded_and_read_back_as_they_were(tmp_path: Path) -> None:
    meta = (
        "##fileformat=VCFv4.3",
        "##contig=<ID=chr1,length=248956422>",
        '##INFO=<ID=XS,Number=1,Type=String,Description="Text">',
        '##INFO=<ID=XL,Number=.,Type=String,Description="Texts">',
        '##INFO=<ID=XR,Number=R,Type=Integer,Description="Per allele">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=YS,Number=1,Type=String,Description="Sample text">',
        '##FORMAT=<ID=YL,Number=.,Type=String,Description="Sample texts">',
    )
    records = (
        "chr1\t100\t.\tA\tG,T\t50\tPASS\tXS=a%3Bb%3Dc%25d%2Ce%3Af;XL=p,q%2Cr,%2E,;XR=1,.,3\tGT:YS:YL\t1/2:u%3Av w%09x:.,.",
        "chr1\t200\t.\tC\tA\t50\tPASS\tXS=%2E;XL=.,.;XR=.\tGT:YS:YL\t0/1::,y",
        "chr1\t300\t.\tC\tA\t50\tPASS\tXS=\tGT\t0/1",
    )
    keep = ["info.XS", "info.XL", "info.XR", "format.YS", "format.YL"]
    loaded = load(write(tmp_path, meta=meta, records=records), keep_fields=keep)
    values = extra_of(loaded)
    # What the reader decodes, so what the writer must encode: every special character, `.` as text, empty text.
    assert values["info.XS"].to_list() == ["a;b=c%d,e:f", ".", ""]
    assert values["format.YS"].to_list()[0] == "u:v w\tx" and values["info.XL"].to_list()[0] == ["p", "q,r", ".", ""]
    written, again = round_trip(loaded, tmp_path / "out.vcf")
    assert extra_of(again).equals(values), (extra_of(again).to_dicts(), values.to_dicts())


def test_a_key_the_written_version_reserves_otherwise_is_left_out_and_the_file_loads(tmp_path: Path) -> None:
    """VCF 4.2 reserves no Type, so a 4.2 file's INFO AF declared Integer is read; the writer writes
    VCF 4.3, which reserves AF Float and whose reader refuses such a line: AF is left out, named, and
    the rest is written."""
    meta = (*META, '##INFO=<ID=AF,Number=A,Type=Integer,Description="Allele count, mistyped">')
    records = ("chr1\t100\t.\tA\tG\t50\tPASS\tDP=14;AF=1\tGT:DP\t0/1:8",)
    loaded = load(write(tmp_path, meta=meta, records=records), keep_fields=["info.AF", "info.DP"])
    assert extra_of(loaded).row(0, named=True) == {"pos": 100, "info.AF": [1], "info.DP": 14}
    written, again = round_trip(loaded, tmp_path / "out.vcf")
    assert any(
        w.startswith("1 kept field(s) in extra (keep_fields) not written by write_vcf: VCF 4.3 reserves the key with another Type")
        and w.endswith(": info.AF")
        for w in written.warnings
    ), written.warnings
    assert extra_of(again).row(0, named=True) == {"pos": 100, "info.AF": None, "info.DP": 14}


def test_a_field_without_a_declaration_of_its_own_type_is_not_written(tmp_path: Path) -> None:
    """A frame whose declarations are gone, or whose field another type holds (a person's widened
    struct), is not written under a guess: named in a warning, by reason."""
    loaded = load(write(tmp_path), keep_fields=["info.DP", "format.JDP", "info.NOPE"])
    widened = loaded.model_copy(
        update={"calls": loaded.calls.with_columns(pl.col(EXTRA).struct.with_fields(pl.field("info.DP").cast(pl.String)))}
    )
    written = write_vcf(widened, tmp_path / "out.vcf", compress=False)
    assert "1 kept field(s) in extra (keep_fields) not written by write_vcf: a declaration that does not read as the field's type: info.DP" in written.warnings
    assert "1 kept field(s) in extra (keep_fields) not written by write_vcf: no declaration (Number, Type, Description): info.NOPE" in written.warnings
    text = (tmp_path / "out.vcf").read_text()
    assert "##INFO=<ID=DP," not in text and "##FORMAT=<ID=JDP" in text
    bare = write_vcf(loaded.model_copy(update={"extra_declarations": ()}), tmp_path / "bare.vcf", compress=False)
    assert any(w.endswith("no declaration (Number, Type, Description): format.JDP, info.DP, info.NOPE") for w in bare.warnings)


MISSING, FILL = "<missing>", "<fill>"
"""VCF Zarr's two sentinels as `stored` reads them: no value, and padding past a row's own length."""


def stored(root: Path, array: str) -> list[list]:
    """An array's values per variant, decoded from its chunks' bytes: an integer -1 or text `.` as
    MISSING, -2 or empty text as FILL, a float as its 32 bits (its NaN sentinels as MISSING and FILL), so
    a value moved to another place, or blanked, shows where it is."""
    meta = json.loads((root / array / ".zarray").read_text())
    variants, per_row, chunk = meta["shape"][0], math.prod(meta["shape"][1:]), meta["chunks"][0]
    trailing = ".0" * (len(meta["shape"]) - 1)
    values: list = []
    for index in range(-(-variants // chunk)):
        raw = gzip.decompress((root / array / f"{index}{trailing}").read_bytes())
        values += decoded(meta["dtype"], raw)
    return [values[row * per_row : (row + 1) * per_row] for row in range(variants)]


def decoded(dtype: str, raw: bytes) -> list:
    if dtype == "|O":
        return [MISSING if v == "." else FILL if v == "" else v for v in vlen(raw)]
    if dtype == "|b1":
        return [bool(b) for b in raw]
    if dtype == "<f4":
        return [MISSING if v == 0x7F800001 else FILL if v == 0x7F800002 else v for v in struct.unpack(f"<{len(raw) // 4}I", raw)]
    return [MISSING if v == -1 else FILL if v == -2 else v for v in struct.unpack(f"<{len(raw) // 4}i", raw)]


def as_stored(value, dtype: str, width: int | None) -> list:
    """What `stored` should read for one row's value: a list element by element, MISSING where it holds
    none or holds a value VCF Zarr reads as a sentinel, FILL past its end to `width`; a scalar as one."""

    def one(v):
        if v is None or (dtype == "<i4" and v in (-1, -2)) or (dtype == "|O" and v in (".", "")):
            return MISSING
        return struct.unpack("<I", struct.pack("<f", v))[0] if dtype == "<f4" else v

    if width is None:
        return [bool(value)] if dtype == "|b1" else [one(value)]
    if value is None:
        return [MISSING] * width
    return [one(v) for v in value] + [FILL] * (width - len(value))


def dimension_sizes(root: Path) -> dict[str, int]:
    """Each dimension's size over every array of the store; fails where two arrays give one dimension two sizes."""
    sizes: dict[str, set[int]] = {}
    for zarray in root.glob("*/.zarray"):
        shape = json.loads(zarray.read_text())["shape"]
        dims = json.loads((zarray.parent / ".zattrs").read_text())["_ARRAY_DIMENSIONS"]
        for dim, size in zip(dims, shape):
            sizes.setdefault(dim, set()).add(size)
    assert all(len(found) == 1 for found in sizes.values()), {dim: found for dim, found in sizes.items() if len(found) > 1}
    return {dim: found.pop() for dim, found in sizes.items()}


def test_write_vcf_zarr_writes_extra_as_arrays_under_their_declarations(tmp_path: Path) -> None:

    records = (*RECORDS, "chr1\t400\t.\tT\tC\t50\tPASS\tDP=-1;TAG=%2E\tGT:JDP\t0/1:-2")
    loaded = load(write(tmp_path, records=records), keep_fields=KEEP)
    written = write_vcf_zarr(loaded, tmp_path / "out.vcz")
    root = written.path
    arrays = {"format.AF": "call_AF", "format.JDP": "call_JDP", "info.DB": "variant_DB", "info.DP": "variant_DP", "info.TAG": "variant_TAG"}
    assert set(arrays.values()) <= set(written.arrays)
    declared = {d.name: d for d in loaded.extra_declarations}
    dims = {
        "call_AF": ["variants", "samples", "alt_alleles"],
        "call_JDP": ["variants", "samples"],
        "variant_DB": ["variants"],
        "variant_DP": ["variants"],
        "variant_TAG": ["variants"],
    }
    for name, array in arrays.items():
        attrs = json.loads((root / array / ".zattrs").read_text())
        assert attrs == {"_ARRAY_DIMENSIONS": dims[array], "description": declared[name].description}
    values = extra_of(loaded)
    clashing = {name: sum(v in (-1, -2, ".", "") for v in values[name].to_list() if v is not None) for name in ("info.DP", "format.JDP", "info.TAG")}
    assert clashing == {"info.DP": 1, "format.JDP": 1, "info.TAG": 1}
    for name, count in clashing.items():
        assert f"{count} row(s) with a value of {name} (keep_fields) that VCF Zarr reads as a missing or fill value; written missing there" in written.warnings
    back = pb.scan_vcf_zarr(str(root), use_zero_based=False, info_fields=["DB", "DP", "TAG"]).collect()
    want_dp = [None if v in (None, -1, -2) else v for v in values["info.DP"].to_list()]
    assert [None if v in (-1, -2) else v for v in back["DP"].to_list()] == want_dp
    assert back["DB"].to_list() == [bool(v) for v in values["info.DB"].to_list()]
    assert [None if v == "." else v for v in back["TAG"].to_list()] == [None if v in (None, ".") else v for v in values["info.TAG"].to_list()]
    # The FORMAT arrays, read from their bytes: one value per sample, -1 where missing or clashing; AF on
    # alt_alleles as wide as the widest row's ALTs, NaN-missing throughout where a row holds none, padded past its ALTs.
    n = len(values)
    raw = gzip.decompress((root / "call_JDP" / "0.0").read_bytes())
    jdp = list(struct.unpack(f"<{n}i", raw[: 4 * n]))
    assert jdp == [-1 if v in (None, -1, -2) else v for v in values["format.JDP"].to_list()]
    widths = loaded.calls.select(pl.col("alts").list.len()).collect().to_series().to_list()
    meta = json.loads((root / "call_AF" / ".zarray").read_text())
    assert meta["shape"] == [n, 1, max(widths)] and meta["dtype"] == "<f4"
    raw = gzip.decompress((root / "call_AF" / "0.0.0").read_bytes())
    bits = list(struct.unpack(f"<{n * max(widths)}I", raw[: 4 * n * max(widths)]))
    want = []
    for value in values["format.AF"].to_list():
        row = [0x7F800001] * max(widths) if value is None else [struct.unpack("<I", struct.pack("<f", v))[0] for v in value]
        want += row + [0x7F800002] * (max(widths) - len(row))
    assert bits == want


def test_every_array_on_one_zarr_dimension_has_its_one_size(tmp_path: Path) -> None:
    """`genotypes` is as wide as the widest list on it, GL's or a kept Number=G field's, and every array on
    it is padded to that width; `alleles` likewise, AD's beside `variant_allele`'s. Here GL and AD are on
    the biallelic row only, a kept G list on the triallelic one (6 values), another on the biallelic one."""
    meta = (
        *META,
        '##FORMAT=<ID=GL,Number=G,Type=Float,Description="Genotype likelihoods">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">',
        '##FORMAT=<ID=XG,Number=G,Type=Integer,Description="Per genotype, kept">',
        '##FORMAT=<ID=XH,Number=G,Type=Integer,Description="Per genotype too, kept">',
    )
    records = (
        "chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT:GL:AD:XH\t0/1:-0.1,-0.2,-0.3:5,6:1,2,3",
        "chr1\t200\t.\tC\tT,G\t50\tPASS\t.\tGT:XG\t1/2:1,2,3,4,5,6",
        "chr1\t300\t.\tG\tA,T\t50\tPASS\t.\tGT:AD\t1/2:1,2,3",
    )
    loaded = load(write(tmp_path, meta=meta, records=records), keep_fields=["format.XG", "format.XH"])
    calls = loaded.calls.collect()
    root = write_vcf_zarr(loaded, tmp_path / "out.vcz").path
    sizes = dimension_sizes(root)
    widest = max(len(v) for name in ("gl", "gp") for v in calls[name].to_list() if v is not None)
    widest = max(widest, *(len(v) for name in ("format.XG", "format.XH") for v in calls[EXTRA].struct.field(name).to_list() if v is not None))
    assert sizes["genotypes"] == widest and sizes["alleles"] == calls["alts"].list.len().max() + 1
    assert stored(root, "call_GL") == [as_stored(value, "<f4", widest) for value in calls["gl"].to_list()]
    assert stored(root, "call_AD") == [as_stored(value, "<i4", sizes["alleles"]) for value in calls["ad"].to_list()]
    for name in ("format.XG", "format.XH"):
        want = [as_stored(value, "<i4", widest) for value in calls[EXTRA].struct.field(name).to_list()]
        assert stored(root, f"call_{name.split('.')[1]}") == want, name
    # An AD that is not one value per allele (no loader writes one: VCF's nulls it) would run past the
    # row's place in `alleles` and shift the rows after it: left out there, counted.
    longer = pl.lit([5, 6, 7, 8], dtype=pl.List(pl.UInt32))
    by_hand = loaded.calls.with_columns(pl.when(pl.col("pos") == 100).then(longer).otherwise(pl.col("ad")).alias("ad"))
    written = write_vcf_zarr(loaded.model_copy(update={"calls": by_hand}), tmp_path / "ad.vcz")
    assert "1 row(s) had AD that is not one value per written allele; left out of AD" in written.warnings, written.warnings
    assert dimension_sizes(written.path)["alleles"] == 3
    assert stored(written.path, "call_AD") == [[MISSING] * 3, [MISSING] * 3, [1, 2, 3]]
    # A kept FORMAT CIPOS of no fixed length beside the writer's INFO CIPOS (two per ALT): a dimension of its own.
    meta = (
        *META,
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">',
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
        '##INFO=<ID=CIPOS,Number=.,Type=Integer,Description="Interval around POS">',
        '##FORMAT=<ID=CIPOS,Number=.,Type=Integer,Description="Per sample, kept">',
    )
    records = ("chr1\t100\t.\tA\t<DEL>\t50\tPASS\tSVTYPE=DEL;END=200;CIPOS=-5,5\tGT:CIPOS\t0/1:1,2,3",)
    loaded = load(write(tmp_path, meta=meta, records=records, name="sv.vcf"), keep_fields=["format.CIPOS"])
    root = write_vcf_zarr(loaded, tmp_path / "sv.vcz").path
    assert dimension_sizes(root) and stored(root, "call_CIPOS") == [[1, 2, 3]] and stored(root, "variant_CIPOS") == [[-5, 5]]
    assert json.loads((root / "call_CIPOS" / ".zattrs").read_text())["_ARRAY_DIMENSIONS"][-1] == "call_CIPOS_dim"


def test_a_sentinel_element_of_a_kept_list_is_written_missing_alone(tmp_path: Path) -> None:
    """An element VCF Zarr reads as its own sentinel (text `.`, an Integer -1 or -2) is written missing in
    its place, counted by element; the list's other values stay where they were."""
    meta = (
        *META,
        '##INFO=<ID=XL,Number=.,Type=String,Description="Tags, kept">',
        '##INFO=<ID=XA,Number=A,Type=Integer,Description="Per ALT, kept">',
        '##FORMAT=<ID=YA,Number=A,Type=Integer,Description="Per ALT per sample, kept">',
    )
    records = (
        "chr1\t100\t.\tA\tG\t50\tPASS\tXL=p,%2E;XA=-2\tGT:YA\t0/1:-1",
        "chr1\t200\t.\tC\tT,G\t50\tPASS\tXL=q;XA=2,-1\tGT:YA\t1/2:7,-2",
    )
    loaded = load(write(tmp_path, meta=meta, records=records), keep_fields=["info.XL", "info.XA", "format.YA"])
    values = extra_of(loaded)
    assert values["info.XL"].to_list()[0] == ["p", "."] and values["info.XA"].to_list() == [[-2], [2, -1]]
    written = write_vcf_zarr(loaded, tmp_path / "out.vcz")
    sizes = dimension_sizes(written.path)
    for name, array, dtype in (("info.XL", "variant_XL", "|O"), ("info.XA", "variant_XA", "<i4"), ("format.YA", "call_YA", "<i4")):
        width = sizes[json.loads((written.path / array / ".zattrs").read_text())["_ARRAY_DIMENSIONS"][-1]]
        assert stored(written.path, array) == [as_stored(value, dtype, width) for value in values[name].to_list()], name
        count = sum(as_stored(value, dtype, None if value is None else len(value)).count(MISSING) - (value or []).count(None) for value in values[name].to_list())
        assert count and (
            f"{count} element(s) of {name} (keep_fields) that VCF Zarr reads as a missing or fill value; written missing there, "
            "the rest of the list kept"
        ) in written.warnings, (name, written.warnings)
    assert stored(written.path, "variant_XL")[0] == ["p", MISSING] and stored(written.path, "variant_XA")[1] == [2, MISSING]


def test_an_unknown_flag_is_written_as_not_set_only_with_a_warning_counting_it(tmp_path: Path) -> None:
    """`rejoin_split` withholds a Flag its split rows disagree on (null: unknown). VCF and VCF Zarr cannot
    say an unknown Flag, so both writers write it not set, and say how many, by field; never silently."""
    meta = (*META, '##INFO=<ID=OLD_MULTIALLELIC,Number=1,Type=String,Description="Original chr:pos:ref:alt encoding">')
    records = (
        "chr1\t100\t.\tA\tT\t50\tPASS\tOLD_MULTIALLELIC=chr1:100:A/G/T;DB\tGT\t0/1",
        "chr1\t100\t.\tA\tG\t50\tPASS\tOLD_MULTIALLELIC=chr1:100:A/G/T\tGT\t1/0",
        "chr1\t200\t.\tC\tG\t50\tPASS\tDB\tGT\t0/1",
        "chr1\t300\t.\tG\tA\t50\tPASS\t.\tGT\t0/1",
    )
    rejoined = rejoin_split(load(write(tmp_path, meta=meta, records=records), keep_fields=["info.DB"]))
    flags = extra_of(rejoined).sort("pos")["info.DB"].to_list()
    assert flags == [None, True, False]
    unknown = flags.count(None)
    for written in (write_vcf(rejoined, tmp_path / "out.vcf", compress=False), write_vcf_zarr(rejoined, tmp_path / "out.vcz")):
        assert [w for w in written.warnings if "unknown (null)" in w] == [
            f"{unknown} unknown (null) value(s) of kept Flag field(s) in extra (keep_fields) written as not set by "
            f"{'write_vcf' if written.path.suffix == '.vcf' else 'write_vcf_zarr'}, which cannot say a Flag is unknown: info.DB ({unknown})"
        ], written.warnings
    assert stored(tmp_path / "out.vcz", "variant_DB") == [[bool(flag)] for flag in flags]
    # Nothing to say where every Flag is known.
    plain = load(write(tmp_path, meta=meta, records=records[2:], name="plain.vcf"), keep_fields=["info.DB"])
    assert not any("unknown (null)" in w for w in write_vcf(plain, tmp_path / "plain.out.vcf", compress=False).warnings)


def test_a_kept_key_the_writer_writes_itself_is_left_out_named(tmp_path: Path) -> None:
    """A load refuses a carried key (`format.DP`), but a hand-built `Loaded` can declare one: the writer's
    own value stands, one header line declares the key, and the kept field is left out, named."""
    loaded = load(write(tmp_path), keep_fields=["format.JDP", "info.DP"])
    renamed = {"format.JDP": "format.DP", "info.DP": "info.CN"}
    calls = loaded.calls.with_columns(pl.col(EXTRA).struct.rename_fields(["format.DP", "info.CN"]))
    declarations = tuple(d.model_copy(update={"name": renamed[d.name]}) for d in loaded.extra_declarations)
    built = loaded.model_copy(update={"calls": calls, "extra_declarations": declarations})
    assert [field.name for field in calls.collect_schema()[EXTRA].fields] == ["format.DP", "info.CN"]
    written = write_vcf(built, tmp_path / "out.vcf", compress=False)
    reason = "a key the writer writes from the frames' own columns: format.DP, info.CN"
    assert f"2 kept field(s) in extra (keep_fields) not written by write_vcf: {reason}" in written.warnings, written.warnings
    lines = (tmp_path / "out.vcf").read_text().splitlines()
    assert sum(line.startswith("##FORMAT=<ID=DP,") for line in lines) == 1 and not any(line.startswith("##INFO=<ID=CN,") for line in lines)
    assert load(tmp_path / "out.vcf").calls.select("pos", "dp").collect().equals(loaded.calls.select("pos", "dp").collect())
    zarr = write_vcf_zarr(built, tmp_path / "out.vcz")
    assert f"2 kept field(s) in extra (keep_fields) not written by write_vcf_zarr: {reason}" in zarr.warnings, zarr.warnings
    assert stored(zarr.path, "call_DP") == [as_stored(dp, "<i4", None) for dp in loaded.calls.collect()["dp"].to_list()]


def test_a_description_s_quotes_and_backslashes_are_written_back_as_the_source_wrote_them(tmp_path: Path) -> None:
    line = '##INFO=<ID=QT,Number=.,Type=String,Description="A \\"quoted\\" tag, back\\\\slash">'
    records = ("chr1\t100\t.\tA\tG\t50\tPASS\tQT=a,b\tGT:DP\t0/1:8",)
    loaded = load(write(tmp_path, meta=(*META, line), records=records), keep_fields=["info.QT"])
    written, again = round_trip(loaded, tmp_path / "out.vcf")
    assert line in (tmp_path / "out.vcf").read_text().splitlines()
    assert again.extra_declarations == loaded.extra_declarations and extra_of(again).equals(extra_of(loaded))
