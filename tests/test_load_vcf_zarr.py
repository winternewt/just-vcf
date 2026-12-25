"""RM359: a VCF Zarr store loaded through polars-bio, first of all one `write_vcf_zarr` wrote.

The round trip loads a VCF, writes the facet as a store, loads the store, and compares the two facets'
`calls` column by column. What the store cannot carry is stated, and the expected frame is the original
with exactly those losses applied (`expected_back`), computed from the original at runtime: the GT text
(`source_gt`), a row with no GT (written as missing alleles, read as `./.` at the store's ploidy),
FILTER `PASS` where polars-bio renders a row with no flag the same way, and the few rules the writer
states (a split row's flag, a CI offset it writes missing). Every other column must come back as it
was; `test_the_comparison_catches_a_changed_value` breaks one written chunk and watches the comparison
name it. A column null in every fixture would pass vacuously, so
`test_every_calls_column_is_compared_or_named_as_not_in_the_store` requires each `CALLS` column to be
filled by a round-trip fixture or named in `NOT_IN_STORE` with its reason, and
`test_columns_not_in_the_store_come_back_null` loads facets that fill those.
"""

import gzip
import json
import shutil
import struct
import zipfile
from pathlib import Path

import polars as pl
import pytest

from just_vcf import ContigNames, KeepFieldsError, MultiSampleError, NoSampleError, VcfZarrStoreError, load, sniff, vcf_samples, write_vcf_zarr
from just_vcf.assembly import ASSEMBLY_LENGTHS
from just_vcf.formats import get_spec
from just_vcf.loaders import vcf as vcf_loader
from just_vcf.loaders import vcf_zarr as vcf_zarr_loader
from just_vcf.loaders.vcf_zarr import contigs, filter_flag_counts, open_store, store_sha256
from just_vcf.loading import Loaded
from just_vcf.schema import CALLS
from just_vcf.sniff import SniffOutcome
from test_vcf_zarr import GVCF, SV_META_45, sv_loaded
from test_write_vcf import HQ_RECORDS, RICH, RICH_FORMAT, hq_loaded, loaded_from, psl_loaded, vcf_text

EXAMPLE = Path(__file__).resolve().parent.parent / "assets" / "vcf_zarr" / "example.vcz"

CARRIED_FACET = (
    "sample",
    "header_contigs",
    "contig_map",
    "variant_classes",
    "callset_type",
    "absence_means",
    "content_filter",
    "content_filter_basis",
    "assembly_label",
    "assembly_label_basis",
    "sorted_name_length_pairs_digest",
    "split_marker",
)
"""Facet columns a store written from a VCF carries, so its load must give them back as they were."""


def round_trip(loaded: Loaded, tmp_path: Path, name: str = "out.vcz", chunk: int | None = None) -> tuple[pl.DataFrame, Loaded]:
    written = write_vcf_zarr(loaded, tmp_path / name, **({"variants_chunk_size": chunk} if chunk else {}))
    return loaded.calls.collect(), load(written.path)


def expected_back(original: pl.DataFrame, pass_withheld: bool) -> pl.DataFrame:
    """`original` as a store gives it back: no GT text; a row without a genotype as missing alleles at the
    store's ploidy, unphased (`./.`); a first haplotype's phase a VCF 4.4+ source withheld read as the store's
    VCF 4.3 reads it (phased unless a later slot is not, as `write_vcf` writes it); a split row's signal as
    the store's one flag says it (`marker`, as a `write_vcf` round trip reads it); a CIPOS or CIEND holding
    -1 or -2, which the writer writes missing (the spec's integer sentinels); and, where `pass_withheld`,
    FILTER PASS withheld."""
    ploidy = original["gt"].list.len().max()
    no_gt = pl.col("gt").is_null()
    first_withheld = pl.col("phased").list.first().is_null() & ~no_gt
    as_43 = pl.concat_list(pl.col("phased").list.slice(1).list.all(), pl.col("phased").list.slice(1))
    columns = [
        pl.lit(None, dtype=pl.String).alias("source_gt"),
        pl.when(no_gt).then(pl.lit([None] * ploidy, dtype=pl.List(pl.UInt8))).otherwise(pl.col("gt")).alias("gt"),
        pl.when(no_gt).then(pl.lit([None] * ploidy, dtype=pl.List(pl.String))).otherwise(pl.col("gt_alleles")).alias("gt_alleles"),
        pl.when(no_gt)
        .then(pl.lit([False] * ploidy, dtype=pl.List(pl.Boolean)))
        .when(first_withheld)
        .then(as_43)
        .otherwise(pl.col("phased"))
        .alias("phased"),
        pl.when(pl.col("split_signal").is_not_null()).then(pl.lit("marker")).alias("split_signal"),
        *[
            pl.when(pl.col(name).list.eval(pl.element().is_in([-1, -2])).list.any().fill_null(False)).then(None).otherwise(pl.col(name)).alias(name)
            for name in ("cipos", "ciend")
        ],
    ]
    if pass_withheld:
        columns.append(pl.when(pl.col("filters").list.join(";") == "PASS").then(None).otherwise(pl.col("filters")).alias("filters"))
    return original.with_columns(columns)


def differing_columns(want: pl.DataFrame, got: pl.DataFrame) -> list[str]:
    """The `calls` columns whose values differ, `facet_id` aside; a column only one side has differs."""
    names = (set(want.columns) | set(got.columns)) - {"facet_id"}
    return sorted(name for name in names if name not in want.columns or name not in got.columns or want[name].to_list() != got[name].to_list())


def test_a_vcf_round_trips_through_a_store_losing_only_what_the_store_cannot_hold(tmp_path: Path) -> None:
    loaded = loaded_from(tmp_path, RICH, fmt=RICH_FORMAT)
    original, back = round_trip(loaded, tmp_path)
    got = back.calls.collect()
    filters = original["filters"].to_list()
    # The fixture has both kinds of row polars-bio renders PASS, so every PASS is withheld, and said so.
    assert ["PASS"] in filters and None in filters
    assert differing_columns(expected_back(original, pass_withheld=True), got) == []
    assert any("every PASS is withheld" in warning for warning in back.warnings)
    # The losses are real in this fixture, so the comparison above is not vacuous.
    assert original["source_gt"].is_not_null().any() and original["gt"].is_null().any()
    assert set(differing_columns(original, got)) == {"source_gt", "gt", "gt_alleles", "phased", "filters"}

    facet, again = loaded.facets.collect().row(0, named=True), back.facets.collect().row(0, named=True)
    assert {name: again[name] for name in CARRIED_FACET} == {name: facet[name] for name in CARRIED_FACET}
    assert again["format_id"] == "vcf_zarr" and again["family"] == "variant_calls" and again["member"] is None
    assert again["source_sha256"] == store_sha256(tmp_path / "out.vcz") != facet["source_sha256"]
    # As the store states them, not as the source did: write_vcf_zarr writes VCF 4.3, and GL (PL read as GL).
    assert again["vcf_version"] == json.loads((tmp_path / "out.vcz" / ".zattrs").read_text())["vcf_meta_information"][0][1] == "VCFv4.3"
    assert facet["vcf_version"] == "VCFv4.2"
    assert again["gl_source"] == "gl" and facet["gl_source"] == "gl_over_pl"
    # The store holds no ##SAMPLE pair (write_vcf_zarr writes fileformat alone): unknown, where the VCF said none.
    assert again["sample_meta"] is None and facet["sample_meta"] == []
    assert again["derived_from"] is None and back.links.collect().height == 0


def test_the_comparison_catches_a_changed_value(tmp_path: Path) -> None:
    """The control: one DP changed in the written chunk, and the comparison names `dp` and nothing else."""
    loaded = loaded_from(tmp_path, RICH, fmt=RICH_FORMAT)
    original = loaded.calls.collect()
    store = write_vcf_zarr(loaded, tmp_path / "out.vcz").path
    chunk = store / "call_DP" / "0.0"
    values = list(struct.unpack(f"<{original.height}i", gzip.decompress(chunk.read_bytes())[: 4 * original.height]))
    row = next(index for index, value in enumerate(values) if value > 0)
    raw = bytearray(gzip.decompress(chunk.read_bytes()))
    raw[4 * row : 4 * row + 4] = struct.pack("<i", values[row] + 1)
    chunk.write_bytes(gzip.compress(bytes(raw), mtime=0))
    got = load(store).calls.collect()
    assert differing_columns(expected_back(original, pass_withheld=True), got) == ["dp"]


def test_filter_comes_back_exactly_where_every_row_has_one(tmp_path: Path) -> None:
    records = [line.split("\t") for line in RICH]
    for fields in records:
        fields[6] = "PASS" if fields[6] == "." else fields[6]
    original, back = round_trip(loaded_from(tmp_path, ["\t".join(fields) for fields in records], fmt=RICH_FORMAT), tmp_path)
    assert original["filters"].null_count() == 0
    assert differing_columns(expected_back(original, pass_withheld=False), back.calls.collect()) == []
    assert not any("FILTER" in warning for warning in back.warnings)


def test_filter_comes_back_missing_where_no_row_has_one(tmp_path: Path) -> None:
    records = [line.split("\t") for line in RICH]
    for fields in records:
        fields[6] = "."
    original, back = round_trip(loaded_from(tmp_path, ["\t".join(fields) for fields in records], fmt=RICH_FORMAT), tmp_path)
    assert original["filters"].null_count() == original.height
    assert differing_columns(expected_back(original, pass_withheld=False), back.calls.collect()) == []


def test_a_gvcfs_blocks_are_not_in_the_store_so_absence_is_unknown(tmp_path: Path) -> None:

    path = tmp_path / "g.vcf"
    path.write_text(vcf_text(GVCF, fmt=("GT", "GQ", "MIN_DP", "PL"), info=("END",)))
    loaded = load(path)
    original, back = round_trip(loaded, tmp_path)
    blocks = loaded.blocks.collect().height
    assert blocks > 0 and loaded.facets.collect()["absence_means"].to_list() == ["blocks"]
    assert back.blocks.collect().height == 0
    assert back.facets.collect()["absence_means"].to_list() == ["unknown"]
    assert f"{blocks} reference/no-call block(s) of the facet this store was written from were left out" in back.warnings[0]
    assert differing_columns(expected_back(original, pass_withheld=False), back.calls.collect()) == []


def test_symbolic_alleles_keep_their_extent_and_sv_fields(tmp_path: Path) -> None:
    """The store writes no INFO END: `end_pos` comes back from `variant_length`; CIPOS, CIEND, CN and SVLEN
    from their arrays, an interval the writer had to write missing (an offset of -1) excepted."""
    loaded = sv_loaded(tmp_path)
    original, back = round_trip(loaded, tmp_path)
    clashing = pl.col("cipos").list.eval(pl.element().is_in([-1, -2])).list.any().fill_null(False)
    assert original.filter(clashing).height == 1
    assert differing_columns(expected_back(original, pass_withheld=False), back.calls.collect()) == []
    assert original.filter(pl.col("end_pos") > pl.col("pos") + pl.col("source_ref").str.len_chars() - 1).height >= 2


def test_split_rows_come_back_flagged(tmp_path: Path) -> None:
    records = ["1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t1/0", "1\t100\t.\tA\tT\t50\tPASS\t.\tGT\t0/1", "1\t300\t.\tC\tG,T\t50\tPASS\t.\tGT\t1/2"]
    loaded = loaded_from(tmp_path, records)
    original, back = round_trip(loaded, tmp_path)
    assert original["split_signal"].is_not_null().any()
    assert differing_columns(expected_back(original, pass_withheld=False), back.calls.collect()) == []
    assert back.facets.collect()["split_marker"].to_list() == ["JUST_VCF_SPLIT"]


KEPT_META = (
    '##INFO=<ID=DB,Number=0,Type=Flag,Description="dbSNP">\n'
    '##INFO=<ID=XA,Number=A,Type=Integer,Description="Per ALT">\n'
    '##FORMAT=<ID=JDP,Number=1,Type=Integer,Description="Depth">\n'
    '##FORMAT=<ID=JAD,Number=R,Type=Integer,Description="Per allele">\n'
)
KEPT = ["info.DB", "info.XA", "format.JAD", "format.JDP"]


def test_kept_fields_come_back_from_the_store_they_were_written_to(tmp_path: Path) -> None:
    """RM362 (1): `keep_fields` reads a store's own INFO and FORMAT arrays into `extra`, as a VCF's keys are read:
    the fields `write_vcf_zarr` wrote come back as they were (a flag, a per-ALT and a per-allele list cut to the
    row's own count past a wider row's padding, a missing value null), with their declarations, and leave
    `dropped_fields`; without `keep_fields` they stay listed there; a key the store has no array for is all null
    in `extra`, said so."""
    path = tmp_path / "kept.vcf"
    records = [
        "1\t100\t.\tA\tG\t50\tPASS\tDB;XA=3\tGT:JDP:JAD\t0/1:12:5,7",
        "1\t200\t.\tA\tG,T\t50\tPASS\tXA=1,2\tGT:JDP:JAD\t1/2:.:0,4,6",
        "1\t300\t.\tC\tT\t50\tPASS\t.\tGT:JDP\t0/0:9",
    ]
    path.write_text(vcf_text(records, fmt=("GT",)).replace("#CHROM", KEPT_META + "#CHROM"))
    loaded = load(path, keep_fields=KEPT)
    want = loaded.calls.collect()["extra"]
    assert want.struct.field("format.JAD").to_list() == [[5, 7], [0, 4, 6], None]
    store = write_vcf_zarr(loaded, tmp_path / "kept.vcz").path
    assert {"variant_DB", "variant_XA", "call_JDP", "call_JAD"} <= {child.name for child in store.iterdir()}
    assert load(store).facets.collect()["dropped_fields"].to_list() == [["INFO/DB", "INFO/XA", "FORMAT/JAD", "FORMAT/JDP"]]
    back = load(store, keep_fields=KEPT)
    got = back.calls.collect()["extra"]
    assert got.struct.fields == want.struct.fields
    for field in want.struct.fields:
        assert got.struct.field(field).to_list() == want.struct.field(field).to_list(), field
    assert back.facets.collect()["dropped_fields"].to_list() == [[]]
    assert [(d.name, d.number, d.type) for d in back.extra_declarations] == [(d.name, d.number, d.type) for d in loaded.extra_declarations]
    absent = load(store, keep_fields=["format.NOPE"])
    assert absent.calls.collect()["extra"].struct.field("format.NOPE").null_count() == len(records)
    assert any("format.NOPE" in warning and "no array" in warning for warning in absent.warnings)


def test_a_fixed_number_above_one_comes_back_declared_as_written(tmp_path: Path) -> None:
    """RM380 (RM369 item 8): a kept key of a fixed Number above 1 gets a dimension of its own in the store, as a key of
    `Number=.` does, so the reader declared it `.`; `write_vcf_zarr` records the count in the array's `.zattrs` and the
    reader declares it as written, INFO and FORMAT alike, while a `.` key stays `.` at the same width."""
    meta = (
        '##INFO=<ID=XP,Number=2,Type=Integer,Description="Two">\n'
        '##INFO=<ID=XV,Number=.,Type=Integer,Description="Any">\n'
        '##FORMAT=<ID=JPL,Number=3,Type=Integer,Description="Three">\n'
    )
    path = tmp_path / "fixed.vcf"
    records = ["1\t100\t.\tA\tG\t50\tPASS\tXP=1,2;XV=4,5\tGT:JPL\t0/1:1,2,3", "1\t200\t.\tA\tG\t50\tPASS\tXP=3,4;XV=6,7\tGT:JPL\t1/1:4,5,6"]
    path.write_text(vcf_text(records, fmt=("GT",)).replace("#CHROM", meta + "#CHROM"))
    kept = ["info.XP", "info.XV", "format.JPL"]
    loaded = load(path, keep_fields=kept)
    store = write_vcf_zarr(loaded, tmp_path / "fixed.vcz").path
    back = load(store, keep_fields=kept)
    numbers = {d.name: d.number for d in back.extra_declarations}
    assert numbers == {d.name: d.number for d in loaded.extra_declarations} == {"info.XP": "2", "info.XV": ".", "format.JPL": "3"}
    got, want = back.calls.collect()["extra"], loaded.calls.collect()["extra"]
    for field in kept:
        assert got.struct.field(field).to_list() == want.struct.field(field).to_list(), field
    # Another tool's store of the same shape, without the count: `.` as before, never a count guessed from the width.
    attrs = json.loads((store / "variant_XP" / ".zattrs").read_text())
    attrs.pop("just_vcf_number")
    (store / "variant_XP" / ".zattrs").write_text(json.dumps(attrs))
    assert {d.name: d.number for d in load(store, keep_fields=kept).extra_declarations}["info.XP"] == "."


def test_a_copy_of_a_store_is_the_same_facet_and_a_changed_one_is_not(tmp_path: Path) -> None:
    store = write_vcf_zarr(loaded_from(tmp_path, RICH, fmt=RICH_FORMAT), tmp_path / "one" / "out.vcz").path
    copy = Path(shutil.copytree(store, tmp_path / "two" / "out.vcz"))
    first, second = load(store), load(copy)
    assert first.facets.collect()["facet_id"].to_list() == second.facets.collect()["facet_id"].to_list()
    attrs = json.loads((copy / ".zattrs").read_text())
    attrs["vcf_meta_information"].append(["source", "edited"])
    (copy / ".zattrs").write_text(json.dumps(attrs))
    assert load(copy).facets.collect()["facet_id"].to_list() != first.facets.collect()["facet_id"].to_list()


def test_two_stores_of_one_name_read_their_own_rows(tmp_path: Path) -> None:
    """polars-bio's `scan_vcf_zarr` registers a store under its directory's stem, where two stores named
    alike race on the one name from several threads (P6(a)) though each reads its own rows; the loader
    registers under a name of its own, and `a/out.vcz` and `b/out.vcz` each load their own rows."""
    a = write_vcf_zarr(loaded_from(tmp_path, RICH[:3], name="a.vcf", fmt=RICH_FORMAT), tmp_path / "a" / "out.vcz").path
    b = write_vcf_zarr(loaded_from(tmp_path, RICH[3:], name="b.vcf", fmt=RICH_FORMAT), tmp_path / "b" / "out.vcz").path
    first, second = load(a), load(b)
    assert first.calls.collect()["pos"].to_list() == [100, 200, 300]
    assert second.calls.collect().height == len(RICH) - 3


def test_sample_choice_and_listing(tmp_path: Path) -> None:
    store = write_vcf_zarr(loaded_from(tmp_path, RICH, fmt=RICH_FORMAT), tmp_path / "out.vcz").path
    assert vcf_samples(store) == ["SYNTHETIC_SAMPLE"]
    assert load(store, sample="SYNTHETIC_SAMPLE").facets.collect()["sample"].to_list() == ["SYNTHETIC_SAMPLE"]
    with pytest.raises(MultiSampleError):
        load(store, sample="ANOTHER")


def test_sniff_knows_a_store_by_its_attributes_not_its_name(tmp_path: Path) -> None:
    store = Path(shutil.copytree(EXAMPLE, tmp_path / "renamed_without_extension"))
    found = sniff(store)
    assert found and found.format == "vcf_zarr" and found.family.value == "variant_calls" and found.layers == ()
    # A directory named like a store but without the attributes is no store; its attributes file alone is no VCF.
    plain = tmp_path / "plain.vcz"
    plain.mkdir()
    (plain / ".zattrs").write_text(json.dumps({"vcf_zarr_version": 4}))
    assert sniff(plain).outcome is SniffOutcome.UNREADABLE and sniff(plain).reason == "not a file"
    assert sniff(store / ".zattrs").format != "vcf_zarr"


def test_a_store_polars_bio_cannot_read_is_refused_by_name(tmp_path: Path) -> None:
    other_version = Path(shutil.copytree(EXAMPLE, tmp_path / "v03.vcz"))
    attrs = json.loads((other_version / ".zattrs").read_text())
    (other_version / ".zattrs").write_text(json.dumps({**attrs, "vcf_zarr_version": "0.3"}))
    assert sniff(other_version).format == "vcf_zarr"
    with pytest.raises(VcfZarrStoreError, match="0.3"):
        load(other_version)
    v3 = tmp_path / "v3.vcz"
    v3.mkdir()
    (v3 / "zarr.json").write_text(json.dumps({"zarr_format": 3, "node_type": "group", "attributes": {"vcf_zarr_version": "0.4"}}))
    assert sniff(v3).format == "vcf_zarr"
    with pytest.raises(VcfZarrStoreError, match="Zarr format 3"):
        load(v3)


def test_the_committed_example_is_the_vcf_example_written(tmp_path: Path) -> None:
    """`assets/vcf_zarr/example.vcz` holds the `vcf` spec's example, as `scripts/vcf_zarr_example.py` says."""

    source = tmp_path / "example.vcf"
    source.write_text(get_spec("vcf").example)
    want = load(source).calls.collect()
    got = load(EXAMPLE).calls.collect()
    assert differing_columns(expected_back(want, pass_withheld=False), got) == []


def test_a_store_rewritten_in_place_is_read_anew(tmp_path: Path) -> None:
    """The registration is keyed on the store's files, not its path alone: a store removed and written
    again at the same path, with another sample and other arrays, is read as the new one."""
    target = tmp_path / "same.vcz"
    first = write_vcf_zarr(loaded_from(tmp_path, RICH, name="a.vcf", fmt=RICH_FORMAT), target).path
    assert vcf_samples(first) == ["SYNTHETIC_SAMPLE"] and load(first).calls.collect().height == len(RICH)
    shutil.rmtree(target)
    records = ["1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0/1", "1\t200\t.\tC\tT\t50\tPASS\t.\tGT\t1/1"]
    second = write_vcf_zarr(loaded_from(tmp_path, records, name="b.vcf", sample="ANOTHER_SAMPLE"), target).path
    assert vcf_samples(second) == ["ANOTHER_SAMPLE"]
    again = load(second)
    assert again.calls.collect()["pos"].to_list() == [100, 200]
    assert again.calls.collect()["dp"].null_count() == 2, "the second store has no call_DP"


ROUND_TRIPS = {
    "rich": lambda tmp_path: loaded_from(tmp_path, RICH, fmt=RICH_FORMAT),
    "sv": sv_loaded,
    "hq": lambda tmp_path: hq_loaded(tmp_path, HQ_RECORDS),
    "split": lambda tmp_path: loaded_from(
        tmp_path, ["1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t1/0", "1\t100\t.\tA\tT\t50\tPASS\t.\tGT\t0/1"], name="split.vcf"
    ),
    "svtype": lambda tmp_path: loaded_from(tmp_path, SVTYPED, name="svtype.vcf", info=("END",)),
}
"""Facets `test_each_round_trip_comes_back` compares column by column, by the fixtures they load."""

SVTYPED = ["1\t1000\tcnv\tN\t<DEL>\t.\tPASS\tSVTYPE=CNV;END=1500\tGT\t0/1", "1\t2000\tsnv\tA\tG\t.\tPASS\t.\tGT\t0/1"]
"""DRAGEN's way: SVTYPE stating a type the ALT does not (`CNV` on a `<DEL>`), which `sv_type` keeps."""


@pytest.mark.parametrize("chunk", [None, 2], ids=["one_chunk", "chunks_of_2"])
@pytest.mark.parametrize("name", list(ROUND_TRIPS))
def test_each_round_trip_comes_back(tmp_path: Path, name: str, chunk: int | None) -> None:
    """Each fixture, in one chunk and in chunks of two variants (polars-bio then reads several partitions,
    and the filter flags are counted chunk by chunk); the store's `dropped_fields` are the source's."""
    loaded = ROUND_TRIPS[name](tmp_path)
    original, back = round_trip(loaded, tmp_path, chunk=chunk)
    if chunk:
        assert len(list((tmp_path / "out.vcz" / "variant_position").glob("[0-9]*"))) > 1 or original.height <= chunk
    filters = original["filters"].to_list()
    mixed = ["PASS"] in filters and None in filters
    assert differing_columns(expected_back(original, pass_withheld=mixed), back.calls.collect()) == []
    assert back.facets.collect()["dropped_fields"].to_list() == loaded.facets.collect()["dropped_fields"].to_list()

NOT_IN_STORE = {
    "ref": (
        "Written as the store's REF (`ref`, else `source_ref`) and read back into `source_ref`: the loader never fills "
        "`ref`, which waits for `resolve_ref`, so it is null and `ref_check` is `not_run`."
    ),
    "vrs_allele_ids": "No array holds them: `mint_vrs_ids` mints them again from the loaded facet.",
    "vrs_errors": "No array holds them, as `vrs_allele_ids`.",
    "phase_set_ordinals": "VCF Zarr has no PSL, so no PSO: a PSL row is written unphased (a false negative, below).",
    "phase_set_qualities": "No PSQ, as `phase_set_ordinals`.",
    "imputation_r2": "`write_vcf_zarr` writes no INFO R2 or DR2 array: null.",
    "imputation_empirical_r2": "`write_vcf_zarr` writes no INFO ER2 array: null.",
    "sv_claim": "`write_vcf_zarr` writes no INFO SVCLAIM array: null.",
}
"""`calls` columns a store written by `write_vcf_zarr` does not carry, with why; the rest come back."""


def test_every_calls_column_is_compared_or_named_as_not_in_the_store(tmp_path: Path) -> None:
    """A column null in every round-trip fixture is compared vacuously; such a column must be named in
    `NOT_IN_STORE`, with its reason, or a fixture must fill it."""
    filled: set[str] = set()
    for name, build in ROUND_TRIPS.items():
        directory = tmp_path / name
        directory.mkdir()
        calls = build(directory).calls.collect()
        filled |= {column for column in calls.columns if calls[column].null_count() < calls.height}
    columns = set(CALLS.names()) - {"facet_id"}
    assert columns - filled - set(NOT_IN_STORE) == set()
    assert set(NOT_IN_STORE) <= columns


IMPUTED = [
    "1\t100\t.\tA\tG\t.\tPASS\tR2=0.95;ER2=0.91\tGT\t0|1",
    "1\t200\t.\tC\tT\t.\tPASS\tR2=0.88\tGT\t1|1",
]
IMPUTED_INFO = (
    '##INFO=<ID=R2,Number=1,Type=Float,Description="Estimated imputation accuracy">\n'
    '##INFO=<ID=ER2,Number=1,Type=Float,Description="Empirical imputation accuracy">\n'
)
SVCLAIM_LINE = '##INFO=<ID=SVCLAIM,Number=A,Type=String,Description="Claim made by the structural variant call">'
CLAIMED = ["1\t200\tdel\tT\t<DEL>\t.\t.\tSVLEN=300;SVCLAIM=D\tGT\t0/1", "1\t700\tdup\tA\t<DUP>\t.\t.\tSVLEN=50;SVCLAIM=J\tGT\t0/1"]


def test_columns_not_in_the_store_come_back_null(tmp_path: Path) -> None:
    """What `NOT_IN_STORE` says, on facets that fill those columns: imputation quality, SVCLAIM, PSO, PSQ."""
    imputed = tmp_path / "imputed.vcf"
    imputed.write_text(vcf_text(IMPUTED).replace("#CHROM", IMPUTED_INFO + "#CHROM"))
    claimed = tmp_path / "claimed.vcf"
    columns = "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "SYNTHETIC_SAMPLE"])
    claimed.write_text("\n".join(["##fileformat=VCFv4.5", "##contig=<ID=1,length=249250621>", *SV_META_45, SVCLAIM_LINE, columns, *CLAIMED]) + "\n")
    cases = {"imputed": load(imputed), "claimed": load(claimed), "psl": psl_loaded(tmp_path)}
    for name, loaded in cases.items():
        original, back = round_trip(loaded, tmp_path, f"{name}.vcz")
        filled = [column for column in NOT_IN_STORE if original[column].null_count() < original.height]
        assert filled, name
        got = back.calls.collect()
        assert {column: got[column].null_count() for column in filled} == {column: got.height for column in filled}, name


def test_a_phase_set_the_store_cannot_name_comes_back_unphased(tmp_path: Path) -> None:
    """A false negative, stated: `write_vcf_zarr` writes a row phased by a CGI hapLink, or with a slot in a
    VCF 4.5 PSL set, unphased (it warns then), and the store records neither which rows nor how many, so
    the load reads those rows as unphased, with no phase set. A PS row beside them keeps its phase."""
    loaded = psl_loaded(tmp_path)
    original, back = round_trip(loaded, tmp_path)
    got = back.calls.collect()
    in_psl = original["phase_set_kinds"].list.contains("psl").fill_null(False)
    assert in_psl.any() and (~in_psl).any()
    psl_rows = got.filter(in_psl)
    assert psl_rows["phase_sets"].null_count() == psl_rows.height
    assert all(not any(flags[1:]) for flags in psl_rows["phased"].to_list())
    kept = got.filter(~in_psl)
    assert kept["phase_sets"].to_list() == original.filter(~in_psl)["phase_sets"].to_list()


@pytest.mark.parametrize("style", [ContigNames.STORED, ContigNames.SOURCE])
def test_contigs_come_back_as_the_store_names_them(tmp_path: Path, style: ContigNames) -> None:
    """`header_contigs`, `contig_map` and the name-length digest are the store's names, `write_vcf_zarr`'s
    `contig_names` style: the source's own under `source`, the canonical ones under `stored`."""
    contigs = ("##contig=<ID=chr1,length=249250621>", "##contig=<ID=chr2,length=243199373>")
    loaded = loaded_from(tmp_path, ["chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0/1"], name="chr.vcf", contigs=contigs)
    written = write_vcf_zarr(loaded, tmp_path / "chr.vcz", contig_names=style)
    facet, again = loaded.facets.collect().row(0, named=True), load(written.path).facets.collect().row(0, named=True)
    names = [contig["name"] for contig in again["header_contigs"]]
    assert [contig["length"] for contig in again["header_contigs"]] == [contig["length"] for contig in facet["header_contigs"]]
    if style is ContigNames.SOURCE:
        assert again["header_contigs"] == facet["header_contigs"] and again["contig_map"] == facet["contig_map"]
        assert again["sorted_name_length_pairs_digest"] == facet["sorted_name_length_pairs_digest"]
    else:
        assert names == ["1", "2"] and again["contig_map"] == [{"source": "1", "chrom": "1"}]
        assert again["sorted_name_length_pairs_digest"] != facet["sorted_name_length_pairs_digest"]


def test_a_build_the_contig_lengths_give_comes_back(tmp_path: Path) -> None:
    """The store keeps `contig_length`, so a build inferred from the lengths is inferred again."""
    contigs = tuple(f"##contig=<ID={chrom},length={min(ASSEMBLY_LENGTHS['GRCh37'][chrom])}>" for chrom in ("1", "2", "3"))
    loaded = loaded_from(tmp_path, RICH[:3], name="b37.vcf", fmt=RICH_FORMAT, contigs=contigs)
    facet = loaded.facets.collect().row(0, named=True)
    assert (facet["assembly_label"], facet["assembly_label_basis"]) == ("GRCh37", "inferred")
    again = round_trip(loaded, tmp_path)[1].facets.collect().row(0, named=True)
    assert (again["assembly_label"], again["assembly_label_basis"]) == ("GRCh37", "inferred")


def test_a_stated_callset_type_is_not_carried_but_inferred_again(tmp_path: Path) -> None:
    """The callset type a header states is not in the store, so the load infers it again from the rows,
    as a `write_vcf` round trip does. An array export with no read-evidence key (no GQ, DP, AD, GL, PL)
    gives a store with no such array, so its type is unknown and absence in it is unknown, not reference.
    (An array VCF that writes GQ, as Illumina's GenotypingToVCF does, is classified by its rows alone.)"""
    records = [f"1\t{position}\t.\tA\tG\t.\tPASS\t.\tGT\t0/1" for position in range(1000, 9000, 1000)]
    path = tmp_path / "array.vcf"
    path.write_text(vcf_text(records).replace("#CHROM", "##workflow_type=Illumina_GenotypingToVCF\n#CHROM"))
    loaded = load(path)
    assert loaded.facets.collect()["callset_type"].to_list() == ["array"]
    store = write_vcf_zarr(loaded, tmp_path / "array.vcz").path
    assert not {"call_GQ", "call_DP", "call_AD", "call_GL"} & {child.name for child in store.iterdir()}
    again = load(store).facets.collect().row(0, named=True)
    assert again["callset_type"] is None and again["absence_means"] == "unknown"


OUTSIDE_STORE = Path(__file__).resolve().parent.parent / "data" / "interim" / "polars-bio" / "tests" / "data" / "io" / "vcf_zarr" / "multi_chrom.vcz"
"""bio2zarr 0.2.0's store in polars-bio's own test data, in the read-only mirror under `data/interim/`
(docs/POLARS_BIO_PENDING_FIXES.md has its pins): Blosc-compressed and sites-only, the one store another
tool wrote on this machine. Skipped where the mirror is not cloned (a worktree, another machine)."""


def test_a_store_another_tool_wrote_is_recognised_and_refused_as_sites_only() -> None:
    if not OUTSIDE_STORE.is_dir():
        pytest.skip("the polars-bio mirror is not under data/interim")
    found = sniff(OUTSIDE_STORE)
    assert found and found.format == "vcf_zarr"
    store = open_store(OUTSIDE_STORE)
    assert store.attrs["source"].startswith("bio2zarr")
    # Blosc: the standard library reads neither its contigs nor its filter flags, so both are unknown.
    assert contigs(store) is None and filter_flag_counts(store) is None
    assert vcf_samples(OUTSIDE_STORE) == []
    with pytest.raises(NoSampleError):
        load(OUTSIDE_STORE)


def _vlen(items: list[str]) -> bytes:
    """numcodecs' `vlen-utf8`, as `write_vcf_zarr` encodes a string chunk."""
    parts = [struct.pack("<I", len(items))]
    for item in items:
        parts += [struct.pack("<I", len(item.encode())), item.encode()]
    return b"".join(parts)


def _two_samples(store: Path, second: str, swap: dict[int, int]) -> None:
    """Widen a one-sample, GT-only store by hand to two samples: the second's genotype is the first's with
    each allele index mapped through `swap`, and every call of it unphased."""
    def widen(name: str, per_sample: int, code: str, value) -> None:
        meta = json.loads((store / name / ".zarray").read_text())
        meta["shape"][1], meta["chunks"][1] = 2, 2
        (store / name / ".zarray").write_text(json.dumps(meta))
        for chunk in sorted(p for p in (store / name).iterdir() if not p.name.startswith(".")):
            raw = gzip.decompress(chunk.read_bytes())
            values = list(struct.unpack(f"<{len(raw) // struct.calcsize(code)}{code}", raw))
            rows = [values[i : i + per_sample] for i in range(0, len(values), per_sample)]
            out = [v for row in rows for v in (*row, *value(row))]
            chunk.write_bytes(gzip.compress(struct.pack(f"<{len(out)}{code}", *out), mtime=0))

    meta = json.loads((store / "sample_id" / ".zarray").read_text())
    meta["shape"], meta["chunks"] = [2], [2]
    (store / "sample_id" / ".zarray").write_text(json.dumps(meta))
    first = _vlen_items(gzip.decompress((store / "sample_id" / "0").read_bytes()))
    (store / "sample_id" / "0").write_bytes(gzip.compress(_vlen([*first, second]), mtime=0))
    ploidy = json.loads((store / "call_genotype" / ".zarray").read_text())["shape"][2]
    widen("call_genotype", ploidy, "b", lambda row: [swap.get(v, v) for v in row])
    widen("call_genotype_phased", 1, "?", lambda row: [False])


def _vlen_items(raw: bytes) -> list[str]:
    (count,), offset, items = struct.unpack_from("<I", raw), 4, []
    for _ in range(count):
        (size,) = struct.unpack_from("<I", raw, offset)
        items.append(raw[offset + 4 : offset + 4 + size].decode())
        offset += 4 + size
    return items


def test_a_store_of_two_samples_loads_each_and_refuses_no_choice(tmp_path: Path) -> None:
    """A store of two samples (widened by hand: `write_vcf_zarr` writes one) loads the sample asked for,
    each with its own genotypes and facet, and refuses a load that names none."""
    records = ["1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0|1", "1\t200\t.\tC\tT,G\t.\tPASS\t.\tGT\t1/2", "1\t300\t.\tG\tC\t.\tPASS\t.\tGT\t0/0"]
    loaded = loaded_from(tmp_path, records, name="two.vcf", sample="FIRST")
    store = write_vcf_zarr(loaded, tmp_path / "two.vcz", variants_chunk_size=2).path
    _two_samples(store, "SECOND", swap={0: 1, 1: 0})
    assert vcf_samples(store) == ["FIRST", "SECOND"]
    with pytest.raises(MultiSampleError):
        load(store)
    first, second = load(store, sample="FIRST"), load(store, sample="SECOND")
    want = loaded.calls.collect()
    assert first.calls.collect()["gt"].to_list() == want["gt"].to_list() == [[0, 1], [1, 2], [0, 0]]
    assert second.calls.collect()["gt"].to_list() == [[1, 0], [0, 2], [1, 1]]
    assert second.calls.collect()["phased"].to_list() == [[False, False]] * 3
    facets = pl.concat([first.facets.collect(), second.facets.collect()])
    assert facets["sample"].to_list() == ["FIRST", "SECOND"] and facets["facet_id"].n_unique() == 2


def test_a_store_without_genotypes_withholds_what_needs_a_ploidy(tmp_path: Path) -> None:
    """No `call_genotype`: `gt` is null on every row, said so, and a GL or GP list, whose count needs the
    row's ploidy, is cut to nothing it cannot check: one the writer padded past its own genotypes is
    withheld, counted, never cut to a guessed ploidy; the per-allele AD keeps its count."""
    loaded = loaded_from(tmp_path, RICH, fmt=RICH_FORMAT)
    original = loaded.calls.collect()
    store = write_vcf_zarr(loaded, tmp_path / "out.vcz").path
    shutil.rmtree(store / "call_genotype")
    shutil.rmtree(store / "call_genotype_phased")
    back = load(store)
    got = back.calls.collect()
    assert got["gt"].null_count() == got.height and any(warning.startswith("no GT:") for warning in back.warnings)
    assert any("GL value(s) not one per genotype set to null" in warning for warning in back.warnings)
    assert got["ad"].to_list() == original["ad"].to_list()
    kept = [index for index, value in enumerate(got["gl"].to_list()) if value is not None]
    assert kept and all(got["gl"][index].to_list() == original["gl"][index].to_list() for index in kept)


def test_a_store_whose_small_arrays_cannot_be_read_keeps_its_rows_and_withholds_the_rest(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A store in a codec the standard library does not read (bio2zarr's Blosc), shown by refusing every
    array to the stdlib reader: polars-bio still reads the rows, unchanged, while the contigs (and the
    build and digest they give) are unknown and every PASS is withheld, each with its warning."""
    contigs = tuple(f"##contig=<ID={chrom},length={min(ASSEMBLY_LENGTHS['GRCh37'][chrom])}>" for chrom in ("1", "2", "3"))
    loaded = loaded_from(tmp_path, [line for line in RICH if not line.startswith("MT")], fmt=RICH_FORMAT, contigs=contigs)
    original = loaded.calls.collect()
    store = write_vcf_zarr(loaded, tmp_path / "out.vcz").path
    assert loaded.facets.collect()["assembly_label"].to_list() == ["GRCh37"]
    monkeypatch.setattr(vcf_zarr_loader, "_readable", lambda meta: False)
    back = load(store)
    assert differing_columns(expected_back(original, pass_withheld=True), back.calls.collect()) == []
    facet = back.facets.collect().row(0, named=True)
    assert facet["header_contigs"] is None and facet["assembly_label"] is None and facet["sorted_name_length_pairs_digest"] is None
    assert any(warning.startswith("contigs: the store's contig_id") for warning in back.warnings)
    assert any("filter flags are in a codec just-vcf does not read" in warning for warning in back.warnings)


def test_genotype_lists_above_diploid_are_cut_to_the_rows_own_count(tmp_path: Path) -> None:
    """RM362 (3): a store's G dimension is as wide as its widest row, so a triploid row beside a wider one is
    padded. The list is cut to C(alleles + ploidy - 1, ploidy) at the ploidy GT gives the row, and comes back
    as it was written; a diploid and a haploid row keep their cut as before."""
    records = [
        "1\t100\t.\tA\tG\t.\tPASS\t.\tGT:GL:GP\t0/1:-0.1,-1,-2:.",
        "1\t200\t.\tA\tG\t.\tPASS\t.\tGT:GL:GP\t0/1/1:-0.1,-1,-2,-3:0.1,0.2,0.3,0.4",
        "1\t300\t.\tA\tG\t.\tPASS\t.\tGT:GL:GP\t1:-0.1,-1:.",
        "1\t400\t.\tA\tG,T\t.\tPASS\t.\tGT:GL:GP\t0/1/2:.:" + ",".join(["0.1"] * 10),
        "1\t500\t.\tA\tG\t.\tPASS\t.\tGT:GL:GP\t0/0/1/1:-0.1,-1,-2,-3,-4:.",
    ]
    loaded = loaded_from(tmp_path, records, fmt=("GT", "GL", "GP"))
    original = loaded.calls.collect()
    assert original["gt"].list.len().to_list() == [2, 3, 1, 3, 4]
    back = load(write_vcf_zarr(loaded, tmp_path / "out.vcz").path).calls.collect()
    for column in ("gl", "gp"):
        assert back[column].to_list() == original[column].to_list(), column


def _write_flags(store: Path, ids: list[str], rows: list[list[bool]], chunk: int, absent: tuple[int, ...] = (), fill: bool | None = None) -> None:
    """Replace a store's `filter_id` and `variant_filter` with `ids` and one flag row per variant, uncompressed,
    `chunk` variants a chunk (the last padded to a whole chunk, as Zarr writes it), the chunks in `absent` not
    written (read as the fill value)."""
    width = len(ids)
    for name in ("filter_id", "variant_filter"):
        shutil.rmtree(store / name, ignore_errors=True)
        (store / name).mkdir()
    text = struct.pack("<I", width) + b"".join(struct.pack("<I", len(i.encode())) + i.encode() for i in ids)
    meta = {"chunks": [max(width, 1)], "compressor": None, "dtype": "|O", "fill_value": None, "filters": [{"id": "vlen-utf8"}],
            "order": "C", "shape": [width], "zarr_format": 2}  # fmt: skip
    (store / "filter_id" / ".zarray").write_text(json.dumps(meta))
    if width:
        (store / "filter_id" / "0").write_bytes(text)
    meta = {"chunks": [chunk, width], "compressor": None, "dimension_separator": ".", "dtype": "|b1", "fill_value": fill,
            "filters": None, "order": "C", "shape": [len(rows), width], "zarr_format": 2}  # fmt: skip
    (store / "variant_filter" / ".zarray").write_text(json.dumps(meta))
    for index, start in enumerate(range(0, len(rows), chunk)):
        if index in absent:
            continue
        part = rows[start : start + chunk] + [[False] * width] * (chunk - len(rows[start : start + chunk]))
        (store / "variant_filter" / f"{index}.0").write_bytes(bytes(int(flag) for row in part for flag in row))


FLAG_CASES = {
    "pass_and_others": (["PASS", "q10", "s50"], [[True, False, False], [False, False, False], [False, True, True], [True, False, False], [False, False, True]], 2, ()),
    "no_pass_id": (["q10", "s50"], [[False, False], [True, False], [False, True], [False, False], [True, True]], 2, ()),
    "no_filter_ids": ([], [[], [], []], 2, ()),
    "an_absent_chunk": (["PASS", "q10"], [[True, False], [False, True], [True, False], [True, False], [False, False]], 2, (1,)),
    "an_absent_chunk_filled_true": (["PASS", "q10"], [[True, False], [False, False], [False, False], [True, False], [False, False]], 2, (1,)),
    "one_chunk_at_the_edge": (["PASS", "q10"], [[True, False], [False, False], [False, True], [True, True]], 4, ()),
}  # fmt: skip


@pytest.mark.parametrize("case", list(FLAG_CASES))
def test_filter_flags_are_counted_row_by_row(tmp_path: Path, case: str) -> None:
    """RM362 (4): the counts `filter_flag_counts` gives, against the flags as written (an absent chunk read as
    its fill value): rows with no flag set, and rows with the PASS flag. A refactor's check: the per-variant
    loop it replaced gave the same counts on every case."""
    ids, rows, chunk, absent = FLAG_CASES[case]
    fill = case.endswith("_filled_true") or None
    store = tmp_path / "flags.vcz"
    shutil.copytree(EXAMPLE, store)
    _write_flags(store, ids, rows, chunk, absent, fill)
    read = [[bool(fill)] * len(ids) if index // chunk in absent else row for index, row in enumerate(rows)]
    counts = filter_flag_counts(open_store(store))
    assert counts is not None
    assert counts.rows_without_flag == sum(1 for row in read if not any(row))
    assert counts.rows_with_pass == (sum(1 for row in read if row[ids.index("PASS")]) if "PASS" in ids else 0)


def _zipped(store: Path, path: Path, prefix: str) -> Path:
    """`store`'s files in a zip at `path`, each under `prefix` (`""`: the store's root at the zip's root, as Zarr's
    ZipStore writes it; `"name.vcz/"`: the store's folder zipped whole)."""
    with zipfile.ZipFile(path, "w", zipfile.ZIP_STORED) as archive:
        for file in sorted(p for p in store.rglob("*") if p.is_file()):
            archive.write(file, prefix + file.relative_to(store).as_posix())
    return path


@pytest.mark.parametrize("prefix", ["", "example.vcz/"], ids=["root", "folder"])
def test_a_zipped_store_is_recognised_and_refused_by_name(tmp_path: Path, prefix: str) -> None:
    """RM362 (2): polars-bio 0.37.0 reads a store only as a directory ("VCF Zarr path is not a directory store"),
    so a zipped one is recognised by its root attributes and refused with its own reason, not read as an archive
    of unknown members and not extracted."""
    path = _zipped(EXAMPLE, tmp_path / "example.vcz.zip", prefix)
    found = sniff(path)
    assert found and found.format == "vcf_zarr" and found.layers == ("zip",)
    assert found.evidence == ("vcf_zarr_version 0.4",)
    for read in (load, vcf_samples):
        with pytest.raises(VcfZarrStoreError) as refused:
            read(path)
        assert (refused.value.reason, refused.value.version) == ("zipped", "0.4")
    # Only the zip's root, or the one folder every member sits in, is read as a store's root: a store two folders
    # down, or beside another top-level member, leaves the zip an archive of members, as before.
    assert sniff(_zipped(EXAMPLE, tmp_path / "deep.zip", "deep/er/")).format != "vcf_zarr"
    beside = _zipped(EXAMPLE, tmp_path / "beside.zip", "example.vcz/")
    with zipfile.ZipFile(beside, "a") as archive:
        archive.writestr("notes.txt", "a note\n")
    assert sniff(beside).format != "vcf_zarr"


def test_keep_fields_refuses_a_stores_split_marker(tmp_path: Path) -> None:
    """As for a VCF: a kept key the store's header reads as a split marker (bcftools norm's `--old-rec-tag`
    Description, here written onto a kept array's attributes) is refused, since `calls.split_signal` carries it."""
    path = tmp_path / "kept.vcf"
    path.write_text(vcf_text(["1\t100\t.\tA\tG\t50\tPASS\tXO=1|50|A|G,T|1\tGT\t0/1"], fmt=("GT",)).replace(
        "#CHROM", '##INFO=<ID=XO,Number=1,Type=String,Description="Old record">\n#CHROM'))
    store = write_vcf_zarr(load(path, keep_fields=["info.XO"]), tmp_path / "kept.vcz").path
    attrs = json.loads((store / "variant_XO" / ".zattrs").read_text())
    (store / "variant_XO" / ".zattrs").write_text(json.dumps({**attrs, "description": vcf_loader.BCFTOOLS_OLD_REC}))
    assert load(store).facets.collect()["split_marker"].to_list() == ["XO"], "the store's header reads XO as the marker"
    with pytest.raises(KeepFieldsError, match="marks a split record"):
        load(store, keep_fields=["info.XO"])
