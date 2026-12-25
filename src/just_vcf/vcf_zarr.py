"""Export one facet's calls as a VCF Zarr store (RM276; docs/SCHEMA.md, "VCF Zarr export").

`write_vcf_zarr(loaded, path)` writes a VCF Zarr 0.4 store in Zarr format 2, which polars-bio reads
back with `scan_vcf_zarr`. It is an export at the edge, like `write_vcf`, and follows its rules for
which rows can be written: REF is `ref`, else `source_ref`, never the genotype (charter 10), and a row
VCF cannot hold is refused, counted per reason, unless `resolved_only=True`.

Written with the standard library alone: the metadata is JSON, strings are `vlen-utf8`, chunks are
`gzip` without a timestamp, so two writes of one frame give the same bytes (charter 12) and no extra
is needed. polars-bio's reader takes `gzip` (and no compressor); it refuses `zlib`.

**Blocks are not representable.** The VCF Zarr spec has no reference or no-call blocks (a gVCF's
`<*>` records): a facet's `blocks` stay in the parquet store (`just_vcf.store`) and are counted in
`blocks_not_written` and a warning, never written as calls. A load of the store reads its absence as
unknown wherever that count is not zero. The no-call blocks `load` made over a hard-masked edition's spans
(RM332) are named apart, in `blocks_restated` and a warning of their own, and not counted there: the
store's `reference` restates the edition, and a load derives them again (RM343). The store keeps no
contig md5, so spans stated by md5 alone are not restated and count among the blocks it lacks.

What is written:

- `contig_id` (and `contig_length` where the facet's header gave any length): the contigs the rows
  stand on, the facet's header declares, and the written rows' breakend ALTs name as mates, as
  `write_vcf` declares them (F30, F32); `variant_contig`,
  `variant_position` (1-based), `variant_length` (`end_pos - pos + 1`, so a symbolic ALT keeps its
  span), `variant_allele` (REF then ALTs, padded with `""`; a breakend's mate named as `write_vcf`
  names it, under the `contig_names` style CHROM is written under, `breakends.mate_renamed`, and a
  mate on a contig of the `##assembly` file, `<ctg1>`, written as held and listed nowhere),
  `variant_id` with `variant_id_mask`,
  `variant_quality`, `filter_id` (`PASS` first) and `variant_filter`;
- `sample_id`, `call_genotype` (`-1` an uncalled haplotype, `-2` past the row's ploidy) and
  `call_genotype_phased` (true where every separator after the first slot is `|`, as `write_vcf`
  writes GT; false on a row phased by a CGI hapLink or with a slot in a VCF 4.5 PSL phase set,
  neither of which has a field here: the spec's phase is one flag per call, read as PS's set or the
  chromosome's implicit one, so `true` would put the row in the wrong set);
- `call_HQ` where any row has `hq`: one haplotype quality per GT slot on the `ploidy` dimension, as
  `call_genotype` is, so `-1` on a slot with no score and `-2` past the row's ploidy; a row of any
  ploidy is written (`write_vcf`'s HQ, `Number=2`, holds two). An `hq` not one per GT slot is left out,
  counted;
- the FORMAT fields any row has: `call_GQ`, `call_DP`, `call_AD`, `call_GL`, `call_GP`, `call_DS`,
  `call_PS` (PS-kind phase sets, as integers), `call_FT`, `call_CN`; and the INFO fields any row has:
  `variant_SVTYPE`, `variant_CIPOS` and `variant_CIEND` (`cipos`, `ciend`: two offsets per ALT, on a
  dimension of their own, `CIPOS_dim` and `CIEND_dim`), `variant_CN` (`alt_copy_numbers`, on
  `alt_alleles`), `variant_SVLEN` (`svlen`, the source's own lengths, unsigned as VCF 4.5 writes them,
  on `alt_alleles`; unlike `write_vcf`, no END-restated fallback, since `variant_length` holds the
  extent), `variant_JUST_VCF_SPLIT`, and `variant_JUST_VCF_EVIDENCE` where a row `liftover` derived is written
  (its `evidence_basis`, `ref_block` from a reference call or `inferred_from_silence` from a whole-genome VCF's
  silence, as `write_vcf`'s INFO key; missing on a caller's own record, RM355, RM367). An interval holding an offset of -1 or -2, which an integer
  array can only read as missing or fill, is written missing on that row and counted. `call_AD`,
  `call_GL` and `call_GP` are written only where they are indexed over the written REF and ALTs, as
  in `write_vcf`. A fractional copy number is written as it is: `write_vcf`'s VCF 4.3 leaves it out
  because 4.3 reserves CN as Integer, and a float array has no such limit.

- the kept fields (`calls.extra`, RM312) `write_vcf` would write, under their declarations
  (`Loaded.extra_declarations`): `call_KEY` for a FORMAT key, `variant_KEY` for an INFO one, its
  Description the array's; Integer `<i4`, Float `<f4`, text `|O`, a Flag `|b1`; a list on
  `alt_alleles` (Number A), `alleles` (R), `genotypes` (G) or `KEY_dim` (a fixed count, recorded as
  `NUMBER_ATTRIBUTE` in the array's `.zattrs` where above 1, or `.`). A field
  no written row holds is not written. A value that is the spec's own sentinel (an Integer -1 or -2,
  text `.` or empty), and a per-allele list that does not hold its declared count, is written missing
  on its row, counted. A key whose array name the spec uses for another field (INFO `id`, FORMAT
  `genotype`) is left out, named.

Missing values are the spec's: `-1` for integers, the NaN `0x7F800001` for floats, `"."` for
strings; padding is `-2`, the NaN `0x7F800002` and `""`. The root's attributes name the facet
(`facet_id`, `source_sha256`, `format_id`, `derived_from`, the schema version) and never its
`source_path`; `vcf_meta_information` gives the `fileformat` `write_vcf` would write for the facet
(VCF 4.5 where a row holds a PSL phase set, else 4.3), and its `reference` where `write_vcf` writes one
(RM342), so a load reads the same edition.
"""

import gzip
import json
import logging
import os
import shutil
import struct
import sys
from array import array
from importlib.metadata import version
from math import prod
from pathlib import Path

import polars as pl
from pydantic import BaseModel, ConfigDict

from just_vcf import masked
from just_vcf.breakends import mate_renamed
from just_vcf.loaders.vcf import EVIDENCE_INFO_KEY, SPLIT_INFO_KEY
from just_vcf.loaders.vcf_zarr import NUMBER_ATTRIBUTE
from just_vcf.loading import Loaded
from just_vcf.schema import EXTRA, SCHEMA_VERSION, ExtraDeclaration, derived_evidence
from just_vcf.writing import (
    ContigNames,
    UnsortedRowsError,
    UnwritableRowsError,
    VCF_VERSION,
    VCF_VERSION_PSL,
    _bracketed,
    _contig_names,
    named_codes_warning,
    _has_haplink,
    _has_psl,
    _mate_chroms,
    _Names,
    _ps_text,
    _unwritable,
    _UNWRITABLE_REASONS,
    _vectors_indexable,
    _written_ref,
    extra_written,
    unknown_flags_warning,
)

logger = logging.getLogger(__name__)

VCF_ZARR_VERSION = "0.4"
"""The VCF Zarr spec version written, the one polars-bio reads."""

VARIANTS_CHUNK_SIZE = 10_000
"""Variants per chunk."""

_INT_MISSING, _INT_FILL = -1, -2
_FLOAT_MISSING, _FLOAT_FILL = 0x7F800001, 0x7F800002
"""The spec's float sentinels, as the bits of a float32 NaN."""
_STR_MISSING, _STR_FILL = ".", ""
_COMPRESSOR = {"id": "gzip", "level": 6}
_VLEN = [{"id": "vlen-utf8"}]
_TYPECODES = {"|i1": "b", "<i2": "h", "<i4": "i", "<i8": "q"}

_DESCRIPTIONS = {
    "GQ": "Conditional genotype quality",
    "HQ": "Haplotype qualities",
    "DP": "Read depth of this sample",
    "AD": "Read depth for each allele",
    "GL": "Genotype likelihoods, log10",
    "GP": "Genotype posterior probabilities",
    "DS": "Expected count of the alternate allele",
    "PS": "Phase set",
    "FT": "Sample filter",
    "CN": "Copy number of this sample",
}


class VcfZarrWritten(BaseModel):
    """What `write_vcf_zarr` wrote."""

    model_config = ConfigDict(frozen=True)

    path: Path
    rows_written: int
    rows_skipped: dict[str, int]
    """Rows left out under `resolved_only=True`, per reason. Empty when nothing was left out."""
    blocks_not_written: int
    """Every block of the facet but those `blocks_restated` counts: VCF Zarr has no reference or no-call blocks."""
    arrays: tuple[str, ...]
    """The arrays written, sorted."""
    warnings: tuple[str, ...] = ()
    blocks_restated: int = 0
    """The no-call blocks over a hard-masked edition's spans (RM332) that the store's `reference` restates,
    so a load derives them again (RM343): they are not counted among the blocks the store lacks."""


def write_vcf_zarr(
    loaded: Loaded,
    path: Path | str,
    *,
    contig_names: ContigNames = ContigNames.STORED,
    sample: str | None = None,
    resolved_only: bool = False,
    variants_chunk_size: int = VARIANTS_CHUNK_SIZE,
) -> VcfZarrWritten:
    """Write `loaded`'s one facet's calls to `path` as a VCF Zarr 0.4 store (a directory).

    `path` must not exist: a store is written whole beside it and renamed into place, never over
    another. `sample` and `contig_names` are `write_vcf`'s. The rows must be in the order `load`
    emits them; rows VCF cannot hold raise `UnwritableRowsError` unless `resolved_only=True`. The
    selected columns of the rows written are held in memory while the chunks are encoded.
    """
    path = Path(path)
    if path.exists():
        raise FileExistsError(f"{path.name} exists; a VCF Zarr store is never written over another")
    if variants_chunk_size < 1:
        raise ValueError("variants_chunk_size must be at least 1")
    facets = loaded.facets.collect()
    if facets.height != 1:
        raise ValueError(f"write_vcf_zarr takes one facet; this Loaded has {facets.height}")
    facet = facets.row(0, named=True)
    facet_id = facet["facet_id"]
    sample_name = sample if sample is not None else facet["sample"] if facet["sample"] is not None else facet_id

    calls = loaded.calls.with_columns(_unwritable().alias("_unwritable"))
    counts = calls.select(
        *[(pl.col("_unwritable") == reason).sum().alias(reason) for reason in _UNWRITABLE_REASONS],
        # As `write_vcf` decides its header: over every row, written or not.
        _has_psl().any().alias("v45"),
    ).collect().row(0, named=True)
    skipped = {reason: counts[reason] for reason in _UNWRITABLE_REASONS if counts[reason]}
    if skipped and not resolved_only:
        raise UnwritableRowsError(facet_id, skipped)
    frame_schema = loaded.calls.collect_schema()
    columns = _columns() + ([pl.col(EXTRA)] if EXTRA in frame_schema else [])
    rows = (calls.filter(pl.col("_unwritable").is_null()) if skipped else calls).select(columns).collect()
    _check_order(rows)
    block_count = loaded.blocks.select(pl.len()).collect().item()
    held = masked.span_blocks(loaded.blocks)

    # A breakend's mate is a contig of the store too: named inside `variant_allele` as CHROM is, and
    # listed in `contig_id`, as `write_vcf` names and declares it (F32). `_mate_chroms` reads the rows
    # written, and leaves out a mate on a contig of the assembly file, which `mate_renamed` keeps as held.
    brackets = rows.select(pl.col("_alleles").list.eval(_bracketed(pl.element())).list.any().any()).item()
    mates = _mate_chroms(calls) if brackets else []
    # A masked contig is listed even without a row, since `load` masks only the listed ones (RM342).
    chroms = sorted({*rows["chrom"].unique().to_list(), *(chrom for chrom, _ in mates), *held})
    names = _contig_names(contig_names, facet, chroms, mates)
    # The store keeps no contig md5 (`contig_id`, `contig_length`), so a load decides by the name alone.
    restated = masked.restate(facet, held, [{**contig, "md5": None} for contig in names.contigs], other_blocks=False)
    lacking = block_count - restated.blocks
    if mates:
        rows = rows.with_columns(pl.col("_alleles").list.eval(mate_renamed(pl.element(), names.mapping)))
    # By written name: two canonical names written as one share one `contig_id` entry (`_contig_names`).
    position = {contig["name"]: index for index, contig in enumerate(names.contigs)}
    contig_index = {chrom: position[name] for chrom, name in names.mapping.items()}
    extra, warnings = extra_written(frame_schema, loaded.extra_declarations, counts["v45"], "write_vcf_zarr")
    warnings += named_codes_warning(names)
    kept, kept_columns, kept_warnings = _extra_arrays(rows, extra)
    rows = rows.with_columns(kept_columns)
    if skipped:
        warnings.append(f"{sum(skipped.values())} row(s) not written: " + ", ".join(f"{n} {r}" for r, n in skipped.items()))
    warnings += restated.warnings
    if lacking:
        warnings.append(
            f"{lacking} reference/no-call block(s) not written: VCF Zarr has no blocks; they stay in the parquet store"
            + (f" (the {restated.blocks} over hard-masked spans apart)" if restated.blocks else "")
        )
    if restated.blocks:
        warnings.append(
            f"{restated.blocks} no-call block(s) over the hard-masked spans of the {masked.editions({chrom: held[chrom].mask for chrom in restated.restated})} on {', '.join(restated.restated)} "
            "not written as blocks: the store's reference restates the edition, and a load derives them again"
        )
    vectors_dropped = rows.filter(pl.col("_has_vector") & ~pl.col("_indexable")).height
    if vectors_dropped:
        warnings.append(
            f"{vectors_dropped} row(s) had GL/GP/AD indexed over another allele list than the written REF and ALTs; "
            "those vectors were left out"
        )
    for name, key in (("cipos", "CIPOS"), ("ciend", "CIEND")):
        clashing = rows.filter(pl.col(f"_{name}_sentinel")).height
        if clashing:
            warnings.append(
                f"{clashing} row(s) with a {key} offset of -1 or -2, which VCF Zarr reads as a missing or fill "
                f"value in an integer array; their {key} written missing"
            )
    ad_unfit = rows.filter(pl.col("_ad_unfit")).height
    if ad_unfit:
        warnings.append(f"{ad_unfit} row(s) had AD that is not one value per written allele; left out of AD")
    hq_unfit = rows.filter(pl.col("_hq_unfit")).height
    if hq_unfit:
        warnings.append(f"{hq_unfit} row(s) had haplotype qualities that are not one per GT allele; left out of HQ")
    mixed = rows.filter(pl.col("_mixed_phase")).height
    if mixed:
        warnings.append(f"{mixed} row(s) had phased and unphased slots in one genotype; written unphased")
    haplinked = rows.filter(pl.col("_haplink")).height
    if haplinked:
        warnings.append(f"{haplinked} row(s) phased by a CGI hapLink, which VCF Zarr has no field for; written unphased")
    in_psl = rows.filter(pl.col("_psl")).height
    if in_psl:
        warnings.append(f"{in_psl} row(s) with a slot in a VCF 4.5 PSL phase set, which VCF Zarr has no field for; written unphased")
    warnings += kept_warnings

    partial = path.with_name(path.name + ".partial")
    shutil.rmtree(partial, ignore_errors=True)
    try:
        fileformat = VCF_VERSION_PSL if counts["v45"] else VCF_VERSION
        written = _write_store(partial, rows, facet, sample_name, names, contig_index, lacking, variants_chunk_size, fileformat, kept, restated.reference)
    except BaseException:
        shutil.rmtree(partial, ignore_errors=True)
        raise
    os.rename(partial, path)
    for warning in warnings:
        logger.warning("%s: %s", facet_id, warning)
    return VcfZarrWritten(
        path=path,
        rows_written=rows.height,
        rows_skipped=skipped,
        blocks_not_written=lacking,
        arrays=tuple(sorted(written)),
        warnings=tuple(warnings),
        blocks_restated=restated.blocks,
    )


def _columns() -> list[pl.Expr]:
    """What the export reads from each row."""
    indexable = _vectors_indexable()
    phased = pl.col("phased").list.slice(1)
    unphaseable = _has_haplink() | _has_psl()
    return [
        pl.col("chrom"),
        pl.col("pos"),
        (pl.col("end_pos").cast(pl.Int64) - pl.col("pos").cast(pl.Int64) + 1).alias("_length"),
        pl.concat_list(_written_ref(), pl.col("alts")).alias("_alleles"),
        pl.col("ids").list.join(";").alias("_id"),
        pl.col("qual"),
        pl.col("filters"),
        pl.col("gt"),
        # A row phased by a CGI hapLink, or with a slot in a PSL set, is written unphased: no PS says
        # which set, so `true` would put it in the chromosome's implicit one. `write_vcf` writes the
        # hapLink's slots `/` and the PSL ones with PSL, which VCF Zarr has no array for.
        (~unphaseable & phased.list.len().fill_null(0).gt(0) & phased.list.eval(pl.element().fill_null(False)).list.all()).alias("_phased"),
        (~unphaseable & phased.list.eval(pl.element().fill_null(False)).list.any() & ~phased.list.eval(pl.element().fill_null(False)).list.all())
        .fill_null(False)
        .alias("_mixed_phase"),
        _has_haplink().alias("_haplink"),
        (_has_psl() & ~_has_haplink()).alias("_psl"),
        pl.col("gq"),
        # One score per GT slot, on the ploidy dimension; a list not parallel to `gt` says nowhere which
        # slot each value speaks for, and is left out, as `write_vcf` leaves it out of HQ.
        pl.when(pl.col("hq").list.len() == pl.col("gt").list.len()).then(pl.col("hq")).alias("_HQ"),
        (pl.col("hq").is_not_null() & ~(pl.col("hq").list.len() == pl.col("gt").list.len()).fill_null(False)).alias("_hq_unfit"),
        pl.col("dp"),
        # One depth per written allele, on `alleles`: a list of another length says nowhere which allele
        # each value is for (no loader writes one; VCF's nulls it), and is left out, counted.
        pl.when(indexable & _ad_fits()).then(pl.col("ad")).alias("_AD"),
        (indexable & pl.col("ad").is_not_null() & ~_ad_fits()).alias("_ad_unfit"),
        pl.when(indexable).then(pl.col("gl")).alias("_GL"),
        pl.when(indexable).then(pl.col("gp")).alias("_GP"),
        indexable.alias("_indexable"),
        pl.any_horizontal(pl.col(name).list.len().fill_null(0) > 0 for name in ("gl", "gp", "ad")).alias("_has_vector"),
        pl.col("dosage"),
        _ps_text().cast(pl.Int64, strict=False).alias("_PS"),
        pl.when(pl.col("sample_filters").list.len() > 0).then(pl.col("sample_filters").list.join(";")).alias("_FT"),
        pl.col("copy_number"),
        pl.col("sv_type"),
        # An offset of -1 or -2 is a real CIPOS/CIEND value, but VCF Zarr's integer missing and fill:
        # written, a reader would take it for "no value" or padding. Such a row's interval is written
        # missing, counted, rather than as a value the store does not hold.
        *[
            pl.when(_sentinel_offset(name)).then(None).otherwise(pl.col(name)).alias(f"_{name}")
            for name in ("cipos", "ciend")
        ],
        *[_sentinel_offset(name).alias(f"_{name}_sentinel") for name in ("cipos", "ciend")],
        pl.col("alt_copy_numbers"),
        pl.col("svlen"),
        pl.col("split_signal").is_not_null().alias("_split"),
        pl.when(derived_evidence()).then(pl.col("evidence_basis").cast(pl.String)).alias("_derived"),
    ]


def _ad_fits() -> pl.Expr:
    """True where `ad` holds one value per written allele (REF and each ALT)."""
    return (pl.col("ad").list.len() == pl.col("alts").list.len() + 1).fill_null(False)


def _sentinel_offset(name: str) -> pl.Expr:
    """True where a confidence interval holds -1 or -2, VCF Zarr's integer missing and fill values."""
    return pl.col(name).list.eval(pl.element().is_in([_INT_MISSING, _INT_FILL])).list.any().fill_null(False)


def _check_order(rows: pl.DataFrame) -> None:
    """Rows grouped by contig, positions ascending, as `load` emits them; `UnsortedRowsError` otherwise."""
    same = pl.col("chrom") == pl.col("chrom").shift(1)
    seen = rows.select(
        (same & (pl.col("pos") < pl.col("pos").shift(1))).fill_null(False).any().alias("back"),
        (~same).fill_null(True).sum().alias("runs"),
        pl.col("chrom").n_unique().alias("contigs"),
    ).row(0, named=True)
    if rows.height and (seen["back"] or seen["runs"] != seen["contigs"]):
        raise UnsortedRowsError("the rows are not grouped by contig with positions ascending")


class _Pad:
    """Padding past a row's own length: the spec's fill value, distinct from missing."""


_PAD = _Pad()


def _write_store(
    root: Path,
    rows: pl.DataFrame,
    facet: dict,
    sample_name: str,
    names: _Names,
    contig_index: dict[str, int],
    block_count: int,
    chunk: int,
    fileformat: str,
    kept: list["_KeptArray"],
    reference: str | None = None,
) -> list[str]:
    """Every array of the store under `root`; returns their names. `block_count` is the blocks the store
    lacks, `reference` the facet's reference as `write_vcf` writes it (`masked.restate`)."""
    root.mkdir(parents=True)
    _write_json(root / ".zgroup", {"zarr_format": 2})
    _write_json(
        root / ".zattrs",
        {
            "vcf_zarr_version": VCF_ZARR_VERSION,
            "source": f"just-vcf-{version('just-vcf')}",
            "vcf_meta_information": [["fileformat", fileformat], *([["reference", reference]] if reference else [])],
            "just_vcf": {
                "schema_version": SCHEMA_VERSION,
                "facet_id": facet["facet_id"],
                "source_sha256": facet["source_sha256"],
                "format_id": facet["format_id"],
                "derived_from": facet["derived_from"],
                "blocks_not_written": block_count,
            },
        },
    )
    variants = rows.height
    alleles = max(rows["_alleles"].list.len().max() or 1, 1)
    ploidy = max(rows["gt"].list.len().max() or 1, 1)
    gt_max = rows["gt"].list.max().max()
    filters = sorted({name for value in rows["filters"].drop_nulls().to_list() for name in value} - {"PASS"})
    filter_ids = ["PASS", *filters]
    contigs = names.contigs
    written: list[str] = []
    # One size per dimension, whichever arrays it is on: `alleles` and `alt_alleles` from the widest
    # row's alleles, `genotypes` from the widest list on it (GL's, GP's or a kept Number=G field's), and
    # every array on one padded to it. A dimension two arrays give two sizes is a store no reader can
    # align; `sized` refuses it rather than write one.
    genotypes = max([rows[f"_{key}"].list.len().max() or 0 for key in ("GL", "GP")] + [field.width for field in kept if field.dims[-1] == "genotypes"])
    dim_widths = {"alleles": alleles, "alt_alleles": alleles - 1, "genotypes": genotypes}
    sizes: dict[str, int] = {}

    def sized(name: str, dims: list[str], shape: list[int]) -> None:
        for dim, size in zip(dims, shape):
            if sizes.setdefault(dim, size) != size:
                raise RuntimeError(f"{name}: dimension {dim} would be {size} wide beside another array's {sizes[dim]}")

    def array_of(name: str, dims: list[str], dtype: str, width: tuple[int, ...], encode, fill, description: str | None = None, number: str | None = None) -> None:
        """One array over the variants: `encode(part)` gives a chunk's flat values, row-major."""
        sized(name, dims, [variants, *width])
        _write_meta(root / name, [variants, *width], [chunk, *width], dtype, fill, dims, description, number)
        per_row = prod(width)
        for index, start in enumerate(range(0, variants, chunk)):
            key = ".".join([str(index), *("0" for _ in width)])
            values = encode(rows.slice(start, chunk))
            # Zarr v2 stores every chunk whole: the last one is padded past the variants.
            values.extend([_PAD] * (chunk * per_row - len(values)))
            _write_chunk(root / name / key, _encode(dtype, values))
        written.append(name)

    def fixed(name: str, dims: list[str], dtype: str, values: list, fill) -> None:
        """A small array of its own dimension, in one chunk."""
        sized(name, dims, [len(values)])
        _write_meta(root / name, [len(values)], [max(len(values), 1)], dtype, fill, dims, None)
        if values:
            _write_chunk(root / name / "0", _encode(dtype, values))
        written.append(name)

    fixed("contig_id", ["contigs"], "|O", [contig["name"] for contig in contigs], _STR_FILL)
    lengths = [contig["length"] for contig in contigs]
    if any(length is not None for length in lengths):
        fixed("contig_length", ["contigs"], "<i8", lengths, _INT_FILL)
    fixed("filter_id", ["filters"], "|O", filter_ids, _STR_FILL)
    fixed("sample_id", ["samples"], "|O", [sample_name], _STR_FILL)

    contig_dtype = "|i1" if len(contigs) < 2**7 else "<i2" if len(contigs) < 2**15 else "<i4"
    array_of("variant_contig", ["variants"], contig_dtype, (), lambda part: [contig_index[c] for c in part["chrom"].to_list()], None)
    array_of("variant_position", ["variants"], "<i4", (), lambda part: part["pos"].to_list(), None, "The reference position")
    array_of(
        "variant_length", ["variants"], "<i4", (), lambda part: part["_length"].to_list(), None, "The length of the variant measured in bases"
    )
    array_of(
        "variant_allele",
        ["variants", "alleles"],
        "|O",
        (alleles,),
        lambda part: _padded(part["_alleles"], alleles),
        _STR_FILL,
        "List of the reference and alternate alleles",
    )
    array_of("variant_id", ["variants"], "|O", (), lambda part: [value or None for value in part["_id"].to_list()], None)
    array_of("variant_id_mask", ["variants"], "|b1", (), lambda part: [not value for value in part["_id"].to_list()], None)
    array_of("variant_quality", ["variants"], "<f4", (), lambda part: part["qual"].to_list(), "NaN", "Phred-scaled quality score")
    array_of(
        "variant_filter",
        ["variants", "filters"],
        "|b1",
        (len(filter_ids),),
        lambda part: [name in (value or ()) for value in part["filters"].to_list() for name in filter_ids],
        None,
        "Filter status of the variant",
    )
    if rows["sv_type"].is_not_null().any():
        array_of("variant_SVTYPE", ["variants"], "|O", (), lambda part: part["sv_type"].to_list(), None)
    # CIPOS and CIEND as the frame holds them, two offsets per ALT in ALT order (VCF 4.5's shape; a
    # copy-neutral segment's one pair), on a dimension of their own; CN one value per ALT, on
    # `alt_alleles` (VCF Zarr's dimension for `Number=A`, one fewer than `alleles`).
    for key, column, description in (
        ("CIPOS", "_cipos", "Confidence interval around POS, two values per ALT"),
        ("CIEND", "_ciend", "Confidence interval around END, two values per ALT"),
    ):
        width = rows[column].list.len().max() or 0
        if width:
            array_of(
                f"variant_{key}",
                ["variants", f"{key}_dim"],
                "<i4",
                (width,),
                lambda part, column=column, width=width: _padded(part[column], width),
                _INT_FILL,
                description,
            )
    if rows["alt_copy_numbers"].list.len().max():
        array_of(
            "variant_CN",
            ["variants", "alt_alleles"],
            "<f4",
            (alleles - 1,),
            lambda part: _padded(part["alt_copy_numbers"], alleles - 1),
            "NaN",
            "Copy number of each ALT allele, as the source wrote it",
        )
    # SVLEN as `svlen` holds it, the source's own lengths, one per ALT on `alt_alleles` (VCF 4.5's
    # unsigned `Number=A`); never END restated, which `variant_length` already states.
    if rows["svlen"].list.len().max():
        svlen_max = rows["svlen"].list.max().max() or 0
        array_of(
            "variant_SVLEN",
            ["variants", "alt_alleles"],
            "<i4" if svlen_max < 2**31 else "<i8",
            (alleles - 1,),
            lambda part: _padded(part["svlen"], alleles - 1),
            _INT_FILL,
            "Length of each structural variant allele, as the source stated it",
        )
    if rows["_split"].any():
        array_of(f"variant_{SPLIT_INFO_KEY}", ["variants"], "|b1", (), lambda part: part["_split"].to_list(), None)
    if rows["_derived"].is_not_null().any():
        # A row `liftover` derived rather than a caller recorded (RM355): its `evidence_basis`, as `write_vcf`'s INFO.
        array_of(
            f"variant_{EVIDENCE_INFO_KEY}", ["variants"], "|O", (), lambda part: part["_derived"].to_list(), None,
            "Where the row's evidence came from when not the caller's own record (just-vcf RM355, RM367): ref_block, a variant liftover "
            "derived from a reference block or 0/0 record where the target assembly has another base; inferred_from_silence, the same "
            "from a whole-genome VCF's silence there; no caller called it a variant",
        )

    gt_dtype = "|i1" if (gt_max or 0) < 2**7 else "<i2"
    array_of("call_genotype", ["variants", "samples", "ploidy"], gt_dtype, (1, ploidy), lambda part: _padded(part["gt"], ploidy), _INT_FILL)
    array_of("call_genotype_phased", ["variants", "samples"], "|b1", (1,), lambda part: part["_phased"].to_list(), None)
    if rows["_HQ"].is_not_null().any():
        array_of(
            "call_HQ",
            ["variants", "samples", "ploidy"],
            "<i4",
            (1, ploidy),
            lambda part: _per_gt_slot(part["gt"], part["_HQ"], ploidy),
            _INT_FILL,
            _DESCRIPTIONS["HQ"],
        )
    ps_max = rows["_PS"].abs().max() or 0
    ps_dtype = "<i4" if ps_max < 2**31 else "<i8"
    scalars = (("GQ", "gq", "<i4"), ("DP", "dp", "<i4"), ("DS", "dosage", "<f4"), ("PS", "_PS", ps_dtype), ("FT", "_FT", "|O"), ("CN", "copy_number", "<f4"))
    for key, column, dtype in scalars:
        if rows[column].is_not_null().any():
            array_of(
                f"call_{key}",
                ["variants", "samples"],
                dtype,
                (1,),
                lambda part, column=column: part[column].to_list(),
                _fill(dtype),
                _DESCRIPTIONS[key],
            )
    for key, dtype, dim in (("AD", "<i4", "alleles"), ("GL", "<f4", "genotypes"), ("GP", "<f4", "genotypes")):
        if rows[f"_{key}"].list.len().max():
            width = dim_widths[dim]
            array_of(
                f"call_{key}",
                ["variants", "samples", dim],
                dtype,
                (1, width),
                lambda part, key=key, width=width: _padded(part[f"_{key}"], width),
                _fill(dtype),
                _DESCRIPTIONS[key],
            )
    for field in kept:
        # Per ALT on `alt_alleles`, per allele on `alleles`, per genotype on `genotypes`, as VCF Zarr shapes
        # `Number=A`, `R` and `G` (CN, AD and GL above), each as wide as its dimension.
        width = dim_widths.get(field.dims[-1], field.width)
        if field.listed:
            shape: tuple[int, ...] = (1, width) if field.format else (width,)
            encode = lambda part, column=field.column, width=width: _padded(part[column], width)  # noqa: E731
        else:
            shape = (1,) if field.format else ()
            encode = lambda part, column=field.column: part[column].to_list()  # noqa: E731
        array_of(field.name, list(field.dims), field.dtype, shape, encode, None if field.dtype == "|b1" else _fill(field.dtype), field.description, field.number)
    return written


_ZARR_STRUCTURAL = frozenset(
    {
        "variant_contig",
        "variant_position",
        "variant_length",
        "variant_allele",
        "variant_id",
        "variant_id_mask",
        "variant_quality",
        "variant_filter",
        "call_genotype",
        "call_genotype_phased",
        "call_genotype_mask",
    }
)
"""The arrays VCF Zarr gives a meaning of its own: a kept key named so (INFO `id`, FORMAT `genotype`) is
not written over one."""

_ZARR_DTYPES = {"Integer": "<i4", "Float": "<f4", "String": "|O", "Character": "|O", "Flag": "|b1"}
"""A kept key's Type → its array's dtype."""


class _KeptArray(BaseModel):
    """One kept field of `extra` as an array: its name, dimensions and dtype, the row column holding its
    values, whether it is a list, and its width where that is not the allele dimensions'."""

    model_config = ConfigDict(frozen=True)

    name: str
    dims: tuple[str, ...]
    dtype: str
    column: str
    listed: bool
    format: bool
    width: int
    description: str
    number: str | None = None
    """A fixed Number above 1 on a dimension of the array's own (`KEY_dim`), recorded in its `.zattrs` as
    `NUMBER_ATTRIBUTE`, since the dimension cannot tell a fixed count from `.` (RM380)."""


def _extra_arrays(rows: pl.DataFrame, extra: list[ExtraDeclaration]) -> tuple[list[_KeptArray], list[pl.Expr], list[str]]:
    """Each `extra` field `write_vcf` would write (`extra_written`) as an array, `call_KEY` (FORMAT) or
    `variant_KEY` (INFO), with the column of the rows that holds its values and the warnings. Its
    Description is the array's; Integer `<i4`, Float `<f4`, text `|O`, a Flag `|b1` (false where not
    set, and where unknown, counted: a boolean array has no missing value); a list on `alt_alleles`
    (Number A), `alleles` (R), `genotypes` (G), or `KEY_dim` (a fixed count, `.`), as wide as its
    longest value (`_write_store` widens one on a shared dimension to the dimension's size). A field no
    written row holds a value of is not written, as the writer's own fields are not. A value VCF Zarr
    reads as its own sentinel (an Integer -1 or -2, text `.` or empty) is written missing, a list's
    element by element in its place; a per-allele list that does not hold its declared count is written
    missing on its row; each counted. A key whose array name VCF Zarr uses for another field is left
    out, counted."""
    arrays: list[_KeptArray] = []
    columns: list[pl.Expr] = []
    warnings: list[str] = []
    # The writer's own dimensions of this kind first, so a kept key named as one of them (FORMAT CIPOS
    # beside INFO CIPOS) at another width gets a dimension of its own.
    dim_widths = {f"{key}_dim": width for name, key in (("_cipos", "CIPOS"), ("_ciend", "CIEND")) if (width := rows[name].list.len().max() or 0)}
    clashing: list[str] = []
    unknown_flags: dict[str, int] = {}
    alts = pl.col("_alleles").list.len() - 1
    for declaration in extra:
        name = f"{'call' if declaration.namespace == 'FORMAT' else 'variant'}_{declaration.key}"
        if name in _ZARR_STRUCTURAL:
            clashing.append(declaration.name)
            continue
        value = pl.col(EXTRA).struct.field(declaration.name)
        dtype = _ZARR_DTYPES[declaration.type]
        listed = isinstance(declaration.dtype, pl.List)
        held = (value.fill_null(False) if dtype == "|b1" else value.is_not_null()).any()
        if not rows.select(held).item():
            continue
        column = f"_kept:{name}"
        if dtype == "|b1":
            columns.append(value.fill_null(False).alias(column))
            unknown_flags[declaration.name] = rows.select(value.is_null().sum()).item()
        else:
            sentinels = [_INT_MISSING, _INT_FILL] if dtype == "<i4" else [_STR_MISSING, _STR_FILL] if dtype == "|O" else []
            expected = {"A": alts, "R": alts + 1}.get(declaration.number) if listed else None
            misfit = (value.is_not_null() & (value.list.len() != expected)).fill_null(False) if expected is not None else pl.lit(False)
            if not sentinels:
                clash, cleared = pl.lit(0), value
            elif listed:
                # Element by element: only the element that reads as a sentinel is written missing, in its
                # place, so the list keeps its length and the rest of its values where they were.
                clash = value.list.eval(pl.element().is_in(sentinels)).list.sum().fill_null(0)
                cleared = value.list.eval(pl.when(pl.element().is_in(sentinels)).then(None).otherwise(pl.element()))
            else:
                clash = value.is_in(sentinels).fill_null(False).cast(pl.UInt32)
                cleared = pl.when(clash > 0).then(None).otherwise(value)
            columns.append(pl.when(misfit).then(None).otherwise(cleared).alias(column))
            clashes, misfits = rows.select(pl.when(misfit).then(0).otherwise(clash).sum().alias("clashes"), misfit.sum().alias("misfits")).row(0)
            if clashes:
                warnings.append(
                    f"{clashes} element(s) of {declaration.name} (keep_fields) that VCF Zarr reads as a missing or fill value; "
                    "written missing there, the rest of the list kept"
                    if listed
                    else f"{clashes} row(s) with a value of {declaration.name} (keep_fields) that VCF Zarr reads as a missing or "
                    "fill value; written missing there"
                )
            if misfits:
                per = "ALT" if declaration.number == "A" else "allele"
                warnings.append(
                    f"{misfits} row(s) whose {declaration.name} (keep_fields, Number={declaration.number}) does not hold one "
                    f"value per {per}; written missing there"
                )
        width = 1
        if not listed:
            dims: tuple[str, ...] = ("variants", "samples") if declaration.namespace == "FORMAT" else ("variants",)
        else:
            width = rows.select(value.list.len().max()).item() or 0
            dim = {"A": "alt_alleles", "R": "alleles", "G": "genotypes"}.get(declaration.number)
            if dim is None:
                # A dimension of its own, as CIPOS has; named for the array where INFO and FORMAT share a key at two widths.
                dim = f"{declaration.key}_dim" if dim_widths.get(f"{declaration.key}_dim", width) == width else f"{name}_dim"
                dim_widths[dim] = width
            dims = ("variants", "samples", dim) if declaration.namespace == "FORMAT" else ("variants", dim)
        arrays.append(
            _KeptArray(
                name=name,
                dims=dims,
                dtype=dtype,
                column=column,
                listed=listed,
                format=declaration.namespace == "FORMAT",
                width=width,
                description=declaration.description,
                number=declaration.number if listed and dims[-1].endswith("_dim") and declaration.number.isdigit() and int(declaration.number) > 1 else None,
            )
        )
    warnings += unknown_flags_warning(unknown_flags, "write_vcf_zarr")
    if clashing:
        warnings.append(
            f"{len(clashing)} kept field(s) in extra (keep_fields) not written by write_vcf_zarr: an array name VCF Zarr "
            f"uses for another field: {', '.join(clashing)}"
        )
    return arrays, columns, warnings


def _fill(dtype: str) -> object:
    """The `.zarray` fill value of a dtype: the spec's padding."""
    return _STR_FILL if dtype == "|O" else "NaN" if dtype == "<f4" else _INT_FILL


def _padded(column: pl.Series, width: int) -> list:
    """A list column as flat values, `width` per row: `None` for a missing element (a null list is
    missing throughout), `_PAD` past the row's own length. A row longer than `width` would shift every
    row after it, so it is refused, never written."""
    flat: list = []
    for value in column.to_list():
        if value is None:
            flat.extend([None] * width)
        elif len(value) > width:
            raise RuntimeError(f"{column.name}: a row of {len(value)} values on an array {width} wide")
        else:
            flat.extend(value)
            flat.extend([_PAD] * (width - len(value)))
    return flat


def _per_gt_slot(gt: pl.Series, column: pl.Series, ploidy: int) -> list:
    """A list column parallel to `gt` as flat values, `ploidy` per row, padded as `call_genotype` is:
    `None` for a slot with no value (a null list has none on any of the row's slots), `_PAD` past the
    row's own ploidy; a row without a genotype is missing throughout, as `call_genotype` writes it."""
    flat: list = []
    for slots, values in zip(gt.to_list(), column.to_list()):
        if slots is None:
            flat.extend([None] * ploidy)
            continue
        flat.extend(values if values is not None else [None] * len(slots))
        flat.extend([_PAD] * (ploidy - len(slots)))
    return flat


def _encode(dtype: str, values: list) -> bytes:
    """Flat values as a chunk's raw bytes, little-endian, with the spec's sentinels in place of `None`
    (missing) and `_PAD` (fill)."""
    if dtype == "|O":
        parts = [struct.pack("<I", len(values))]
        for value in values:
            text = (_STR_FILL if value is _PAD else _STR_MISSING if value is None else value).encode()
            parts.append(struct.pack("<I", len(text)))
            parts.append(text)
        return b"".join(parts)
    if dtype == "|b1":
        return bytes(1 if value is True else 0 for value in values)
    if dtype == "<f4":
        floats = array("f", (0.0 if value is None or value is _PAD else value for value in values))
        encoded = array("I")
        encoded.frombytes(floats.tobytes())
        for index, value in enumerate(values):
            if value is None:
                encoded[index] = _FLOAT_MISSING
            elif value is _PAD:
                encoded[index] = _FLOAT_FILL
    else:
        encoded = array(_TYPECODES[dtype], (_INT_MISSING if value is None else _INT_FILL if value is _PAD else value for value in values))
    if sys.byteorder == "big":
        encoded.byteswap()
    return encoded.tobytes()


def _write_meta(
    directory: Path, shape: list[int], chunks: list[int], dtype: str, fill: object, dims: list[str], description: str | None, number: str | None = None
) -> None:
    directory.mkdir()
    _write_json(
        directory / ".zarray",
        {
            "zarr_format": 2,
            "shape": shape,
            "chunks": chunks,
            "dtype": dtype,
            "compressor": _COMPRESSOR,
            "fill_value": fill,
            "order": "C",
            "filters": _VLEN if dtype == "|O" else None,
            "dimension_separator": ".",
        },
    )
    attrs = {"_ARRAY_DIMENSIONS": dims, **({"description": description} if description else {}), **({NUMBER_ATTRIBUTE: number} if number else {})}
    _write_json(directory / ".zattrs", attrs)


def _write_chunk(path: Path, raw: bytes) -> None:
    path.write_bytes(gzip.compress(raw, compresslevel=_COMPRESSOR["level"], mtime=0))


def _write_json(path: Path, value: dict) -> None:
    path.write_text(json.dumps(value, indent=1, sort_keys=True) + "\n")
