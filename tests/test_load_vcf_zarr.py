"""RM359: a VCF Zarr store loaded through polars-bio, first of all one `write_vcf_zarr` wrote.

The round trip loads a VCF, writes the facet as a store, loads the store, and compares the two facets'
`calls` column by column. What the store cannot carry is stated, and the expected frame is the original
with exactly those losses applied (`expected_back`), computed from the original at runtime: the GT text
(`source_gt`), a row with no GT (written as missing alleles, read as `./.` at the store's ploidy), and
FILTER `PASS` where polars-bio renders a row with no flag the same way. Every other column must come
back as it was; `test_the_comparison_catches_a_changed_value` breaks one written chunk and watches the
comparison name it, so a column the helper cannot see would fail there first.
"""

import gzip
import json
import shutil
import struct
from pathlib import Path

import polars as pl
import pytest

from just_vcf import KeepFieldsError, MultiSampleError, VcfZarrStoreError, load, sniff, vcf_samples, write_vcf_zarr
from just_vcf.formats import get_spec
from just_vcf.loaders.vcf_zarr import store_sha256
from just_vcf.loading import Loaded
from just_vcf.sniff import SniffOutcome
from test_vcf_zarr import GVCF, sv_loaded
from test_write_vcf import HQ_RECORDS, RICH, RICH_FORMAT, hq_loaded, loaded_from, vcf_text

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


def round_trip(loaded: Loaded, tmp_path: Path, name: str = "out.vcz") -> tuple[pl.DataFrame, Loaded]:
    written = write_vcf_zarr(loaded, tmp_path / name)
    return loaded.calls.collect(), load(written.path)


def expected_back(original: pl.DataFrame, pass_withheld: bool) -> pl.DataFrame:
    """`original` as a store gives it back: no GT text; a row without a genotype as missing alleles at the
    store's ploidy, unphased (`./.`); a first haplotype's phase a VCF 4.4+ source withheld read as the store's
    VCF 4.3 reads it (phased unless a later slot is not, as `write_vcf` writes it); a split row's signal as
    the store's one flag says it (`marker`, as a `write_vcf` round trip reads it); and, where
    `pass_withheld`, FILTER PASS withheld."""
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
    # A store has no place for ##SAMPLE lines: unknown, where the VCF said none.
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
    want = expected_back(original, pass_withheld=False).with_columns(pl.when(clashing).then(None).otherwise(pl.col("cipos")).alias("cipos"))
    assert original.filter(clashing).height == 1
    assert differing_columns(want, back.calls.collect()) == []
    assert original.filter(pl.col("end_pos") > pl.col("pos") + pl.col("source_ref").str.len_chars() - 1).height >= 2


def test_haplotype_qualities_come_back_per_gt_slot(tmp_path: Path) -> None:
    original, back = round_trip(hq_loaded(tmp_path, HQ_RECORDS), tmp_path)
    assert original["hq"].is_not_null().any()
    assert differing_columns(expected_back(original, pass_withheld=False), back.calls.collect()) == []


def test_split_rows_come_back_flagged(tmp_path: Path) -> None:
    records = ["1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t1/0", "1\t100\t.\tA\tT\t50\tPASS\t.\tGT\t0/1", "1\t300\t.\tC\tG,T\t50\tPASS\t.\tGT\t1/2"]
    loaded = loaded_from(tmp_path, records)
    original, back = round_trip(loaded, tmp_path)
    assert original["split_signal"].is_not_null().any()
    assert differing_columns(expected_back(original, pass_withheld=False), back.calls.collect()) == []
    assert back.facets.collect()["split_marker"].to_list() == ["JUST_VCF_SPLIT"]


def test_kept_fields_written_to_the_store_are_listed_as_dropped(tmp_path: Path) -> None:
    """`keep_fields` does not read a store's own arrays yet: the arrays `write_vcf_zarr` wrote for them are
    named in `dropped_fields`, and asking for them is refused, not answered with nulls."""
    path = tmp_path / "kept.vcf"

    text = vcf_text(["1\t100\t.\tA\tG\t50\tPASS\tDB\tGT:JDP\t0/1:12"], fmt=("GT",)).replace(
        "#CHROM",
        '##INFO=<ID=DB,Number=0,Type=Flag,Description="dbSNP">\n##FORMAT=<ID=JDP,Number=1,Type=Integer,Description="Depth">\n#CHROM',
    )
    path.write_text(text)
    loaded = load(path, keep_fields=["info.DB", "format.JDP"])
    store = write_vcf_zarr(loaded, tmp_path / "kept.vcz").path
    assert {"variant_DB", "call_JDP"} <= {child.name for child in store.iterdir()}
    assert load(store).facets.collect()["dropped_fields"].to_list() == [["INFO/DB", "FORMAT/JDP"]]
    with pytest.raises(KeepFieldsError, match="VCF Zarr"):
        load(store, keep_fields=["format.JDP"])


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
    """polars-bio's `scan_vcf_zarr` registers a store under its directory's stem; the loader registers
    under a name of its own, so `a/out.vcz` and `b/out.vcz` never read each other's rows."""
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
