"""A chip's markers fitted to a reference panel: which are sent to an engine, on which record, and why the rest are not (A1 to A8).

`fit_markers` reads one array facet, never changes it, and answers with one row per row of its `calls` (`MARKER_REPORT`),
the rows an engine is given (`TARGET`) and the counts by chromosome and reason. The requirement ids are those of the
specification the extra is built from; its decision tables are cited here by section and row.

**Kind** (A3). A marker is an insertion or deletion where the file writes `I` or `D` codes, or where one of its alleles, or
its REF, is not one base long. The codes are read first: a resolved `DD` at an insertion site has a one-base REF and no
ALT, exactly what a homozygous base change looks like. A no-call written without codes shows no kind: it goes with the
markers it shares its position with, and is a base change where they are of both kinds or there are none. That guess moves
no call: an uncalled marker never displaces or contradicts a called one.

**Contigs.** PLINK's `XY` (the pseudo-autosomal regions, numbered on X) is reported and matched as `X`, the panel's name for it.

**Insertions and deletions are compared as spelled.** A panel is left-aligned and trimmed, and a chip's site need not be:
run `just_vcf.normalize` on the resolved facet first, or such a marker is reported as absent from the panel.
"""

from collections.abc import Iterable

import polars as pl
from pydantic import BaseModel, ConfigDict

from just_vcf.formats.spec import Family
from just_vcf.imputation.contract import MARKER_REPORT, TARGET, AlleleKind, MarkerReason
from just_vcf.loading import Loaded
from just_vcf.probes import snv_catalog
from just_vcf.schema import CallsetType, StrandCheck, canonical_chrom, canonical_order
from just_vcf.strand import withheld_reason
from just_vcf.writing import _unwritable

ASSEMBLY = "GRCh38"
"""The one build a chip is imputed on (DESIGN 1)."""

ALWAYS_ONE_COPY: tuple[str, ...] = ("Y", "MT")
"""Contigs where one letter is a whole call whatever the caller says. X is the caller's to state, from the copies counted (B4)."""

MARKER_COUNTS = pl.Schema(
    {
        "chrom": pl.String,
        "markers": pl.UInt32,
        "sent": pl.UInt32,
        "called": pl.UInt32,
        "called_in_panel": pl.UInt32,
        **{reason.value: pl.UInt32 for reason in MarkerReason},
        "disagreement": pl.Float64,
    }
)
"""One row per contig of the report. `called`: rows with a `valid_call`, its repeats not counted again; `called_in_panel`: those of them at a position the
panel holds; then one count per reason. `disagreement` is `allele_not_in_panel / called` (A7), null where nothing was called."""

TESTED = pl.Schema({"source_row": pl.UInt32, "alt": pl.String})
"""The alternate allele a marker's probe tests, by the marker's row. A row absent, or with a null `alt`, is not known."""

_BASES = r"^[ACGT]+$"
_CODES = r"^[ACGTID0./|, -]*[ID][ACGTID0./|, -]*$"
"""A genotype text holding an `I` or `D` code, and nothing but codes, bases, no-call marks and separators."""

_SEQUENCES = r"[ACGT]{3,}"
"""A genotype text the loader could not split that holds a sequence (Living DNA's two alleles back to back)."""

_SNV, _INDEL = pl.lit(AlleleKind.SNV.value), pl.lit(AlleleKind.INDEL.value)
_GROUP = ("chrom", "pos", "_kind")
_RECORD = ("chrom", "pos", "ref", "alt")


class MarkerFit(BaseModel):
    """What `fit_markers` found. The report and the target hold genotypes: they stay with the person's files (B6)."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    report: pl.DataFrame
    """`MARKER_REPORT`, in the order of the facet's rows. A row left out as `duplicate_same` is as valid as the row it
    repeats, so a position and kind can hold several rows with a `valid_call`, all of one call."""
    target: pl.DataFrame
    """`TARGET`, in the panel's record order, every contig of `sites` together."""
    counts: pl.DataFrame
    """`MARKER_COUNTS`. The limits of A7 are not applied here: they are reported until a test has set them."""

    def totals(self) -> dict[str, int]:
        """The whole input's counts, as `RunRecord.markers` holds them: `total`, `sent`, and one per reason."""
        names = ["markers", "sent", *(reason.value for reason in MarkerReason)]
        summed = self.counts.select(pl.col(names).cast(pl.Int64).sum()).row(0, named=True)
        return {"total" if name == "markers" else name: count for name, count in summed.items()}

    @property
    def disagreement(self) -> float | None:
        """The whole input's share of called markers whose allele the panel lacks (A7), or None where none was called."""
        absent, called = self.counts.select(pl.col(MarkerReason.ALLELE_NOT_IN_PANEL.value, "called").cast(pl.Int64).sum()).row(0)
        return absent / called if called else None


def fit_markers(
    loaded: Loaded,
    sites: pl.DataFrame | pl.LazyFrame,
    *,
    tested: pl.DataFrame | None = None,
    one_copy: Iterable[str | tuple[str, int, int]] | None = None,
) -> MarkerFit:
    """One array facet's markers against a panel's site table (DESIGN 1 to 3, and 6 for one-copy regions).

    `loaded`: one array facet on GRCh38 whose REF `resolve_ref` has read; anything else is refused with `ValueError`.
    `sites`: `PANEL_SITES` in the panel's record order, one contig or all; a lazy scan is read only at the chip's positions.
    `tested`: `TESTED`, from `tested_alleles`; None, or a row it does not name, means the tested alternate is not known.
    `one_copy`: the contigs, or `(chrom, start, end)` regions with both ends included, the person has one copy of; `Y` and
    `MT` always are. Elsewhere a genotype of one letter is half a call.
    """
    facet = _array_facet(loaded)
    markers = _markers(loaded, facet["strand_check"], _in_one_copy(one_copy))
    markers = markers.join(_checked_tested(tested), on="source_row", how="left", maintain_order="left")
    judged = _against_panel(_grouped(markers), _records_at(sites, markers))
    sent = pl.col("reason").is_null()
    report = judged.select(
        "source_row", "chrom", "pos", "ids",
        pl.when(pl.col("_resolved") | pl.col("source_gt").is_null()).then(pl.col("gt_alleles").list.join("/")).otherwise("source_gt").alias("call"),
        sent.alias("sent"),
        "reason",
        pl.when(pl.col("reason") == MarkerReason.UNRESOLVED_BY_LOADER.value).then("_detail").alias("detail"),
        pl.col("_valid").alias("valid_call"),
        pl.when(sent).then("ref").alias("ref"),
        pl.when(sent).then("_alt").alias("alt"),
        pl.when(sent).then("_copies").alias("copies"),
    ).cast(dict(MARKER_REPORT))  # fmt: skip
    if report.height != markers.height or report["source_row"].n_unique() != markers.height:
        raise RuntimeError(f"the marker report holds {report.height} row(s) for {markers.height} marker(s)")
    target = judged.filter(sent).sort("_order").select("chrom", "pos", "ref", pl.col("_alt").alias("alt"), pl.col("_copies").alias("copies"), "source_row")
    return MarkerFit(report=report, target=target.cast(dict(TARGET)), counts=_counts(judged))


def tested_alleles(loaded: Loaded) -> pl.DataFrame | None:
    """The alternate each base-change marker's probe tests (`TESTED`), or None where no manifest is configured.

    Read by rsid and contig from the allele pairs of every configured manifest (`probes.snv_catalog`), whichever chip the
    facet is of: a pair belongs to the variant. A marker is listed only where its rsids name one pair and that pair holds
    the marker's reference base. What an insertion or deletion marker tests is not in the catalog, and is never listed.
    """
    facet = _array_facet(loaded)
    catalog, manifests = snv_catalog()
    if not manifests:
        return None
    markers = _markers(loaded, facet["strand_check"], _in_one_copy(None)).filter((pl.col("_kind") == _SNV) & pl.col("ref").str.contains(r"^[ACGT]$"))
    pairs = catalog.select("rsid", _panel_contig().alias("chrom"), "plus").unique()
    found = (
        markers.select("source_row", "chrom", pl.col("ids").list.unique().alias("rsid")).explode("rsid", empty_as_null=False)
        .join(pairs, on=["rsid", "chrom"], how="inner")
        .group_by("source_row").agg(pl.col("plus").unique())
        .filter(pl.col("plus").list.len() == 1)
        .select("source_row", pl.col("plus").list.first())
    )  # fmt: skip
    first, second = pl.col("plus").list.get(0), pl.col("plus").list.get(1)
    return (
        markers.select("source_row", "ref").join(found, on="source_row", how="inner")
        .with_columns(pl.when(first == pl.col("ref")).then(second).when(second == pl.col("ref")).then(first).alias("alt"))
        .filter(pl.col("alt").is_not_null())
        .sort("source_row").select(TESTED.names()).cast(dict(TESTED))
    )  # fmt: skip


def _array_facet(loaded: Loaded) -> dict:
    """The facet's row, once it is shown to be one that can be fitted (DESIGN 1, step 1)."""
    facets = loaded.facets.collect()
    if facets.height != 1:
        raise ValueError(f"imputation takes one facet; this Loaded has {facets.height}")
    facet = facets.row(0, named=True)
    name = f"facet {facet['facet_id']}"
    # An array as `probes.chip_absence` tells one: a genotype table whose callset type is array, or not known.
    array = facet["family"] == Family.GENOTYPE_TABLE.value and facet["vcf_version"] is None and facet["callset_type"] in (None, CallsetType.ARRAY.value)
    if not array:
        raise ValueError(f"{name}: not an array export (family {facet['family']}, callset type {facet['callset_type']})")
    if facet["assembly_label"] != ASSEMBLY:
        raise ValueError(f"{name}: on {facet['assembly_label'] or 'an unknown build'}, and a chip is imputed on {ASSEMBLY}; lift it first (just_vcf.liftover)")
    if facet["ref_seqcol_digest"] is None:
        raise ValueError(f"{name}: REF has not been read; run just_vcf.resolve_ref first")
    return facet


def _panel_contig() -> pl.Expr:
    """`chrom` with PLINK's `XY` as the X its positions are numbered on."""
    return pl.when(pl.col("chrom") == "XY").then(pl.lit("X")).otherwise(pl.col("chrom"))


def _in_one_copy(one_copy: Iterable[str | tuple[str, int, int]] | None) -> pl.Expr:
    """Whether a marker (its `chrom` already the panel's) stands where the person has one copy."""
    if isinstance(one_copy, str):
        raise ValueError("one_copy is a collection of contigs or (chrom, start, end) regions, not one text")
    inside = pl.col("chrom").is_in(list(ALWAYS_ONE_COPY))
    for place in one_copy or ():
        if isinstance(place, str):
            inside = inside | (pl.col("chrom") == canonical_chrom(place))
            continue
        chrom, start, end = place
        if start > end:
            raise ValueError(f"one_copy region {chrom}:{start}-{end} ends before it starts")
        inside = inside | ((pl.col("chrom") == canonical_chrom(chrom)) & pl.col("pos").is_between(start, end))
    return inside


def _checked_tested(tested: pl.DataFrame | None) -> pl.DataFrame:
    if tested is None:
        return pl.DataFrame(schema={"source_row": pl.UInt32, "_tested": pl.String})
    if tested["source_row"].is_duplicated().any():
        raise ValueError("tested names a source_row more than once")
    return tested.select(pl.col("source_row").cast(pl.UInt32), pl.col("alt").cast(pl.String).alias("_tested"))


def _markers(loaded: Loaded, strand_check: str | None, one_copy: pl.Expr) -> pl.DataFrame:
    """The facet's rows, each with its index in canonical order and what it says by itself: its kind, whether part of its
    call is missing, the loader's reason where it is unresolved, and its two alleles where it is resolved."""
    columns = ("facet_id", "chrom", "pos", "end_pos", "ids", "ref", "source_ref", "ref_check", "alts", "gt_alleles", "gt", "source_gt")
    rows = canonical_order(loaded.calls.select(columns)).with_row_index("source_row").with_columns(_panel_contig().alias("chrom")).collect()
    called = pl.col("gt_alleles").list.drop_nulls()
    slots = pl.col("gt_alleles").list.len()
    text = pl.col("source_gt").str.to_uppercase()
    rows = rows.with_columns(
        one_copy.alias("_one"),
        pl.lit(strand_check is not None).alias("_strand_known"),
        text.str.contains(_CODES).fill_null(False).alias("_coded"),
        # A no-call has no allele here; a genotype the loader could not split is not a no-call.
        ((called.list.len() < slots) | (slots == 0) | ((slots == 1) & ~one_copy)).fill_null(False).alias("_missing"),
    )
    long = (
        pl.col("gt_alleles").list.eval(pl.element().str.len_chars() != 1).list.any()
        | (pl.col("ref").str.len_chars() > 1).fill_null(False)
        | (pl.col("gt_alleles").is_null() & text.str.contains(_SEQUENCES).fill_null(False))
    )
    shown = pl.when(pl.col("_coded") | long.fill_null(False)).then(_INDEL).when(called.list.len().fill_null(1) > 0).then(_SNV)
    rows = rows.with_columns(shown.alias("_shown"))
    only_indels = ((pl.col("_shown") == _INDEL).any() & ~(pl.col("_shown") == _SNV).any()).over("chrom", "pos")
    rows = rows.with_columns(pl.coalesce("_shown", pl.when(only_indels).then(_INDEL).otherwise(_SNV)).alias("_kind"))

    rows = rows.with_columns(_unresolved(strand_check).alias("_detail"))
    first = pl.col("gt").list.get(0, null_on_oob=True).cast(pl.Int64)
    second = pl.col("gt").list.get(1, null_on_oob=True).cast(pl.Int64)
    rows = rows.with_columns(
        (~pl.col("_missing") & pl.col("_detail").is_null()).alias("_resolved"),
        first.alias("_g0"),
        pl.when(slots == 1).then(first).otherwise(second).alias("_g1"),
    )
    alleles = {
        name: pl.when(pl.col("_resolved") & (pl.col(index) == 0)).then(pl.col("ref"))
        .when(pl.col("_resolved")).then(pl.col("alts").list.get(pl.when(pl.col(index) > 0).then(pl.col(index) - 1), null_on_oob=True))
        for name, index in (("_a0", "_g0"), ("_a1", "_g1"))
    }  # fmt: skip
    return rows.with_columns(**alleles)


def _unresolved(strand_check: str | None) -> pl.Expr:
    """Why `resolve_ref` left a marker unresolved, null where it did not. An array facet keeps no reason per row, so it is read
    off the row's columns: what only an array row can be first, then the reasons `write_vcf` leaves a row out for."""
    alleles = pl.col("gt_alleles")
    codes = alleles.list.eval(pl.element().is_in(["I", "D"])).list.any()
    withheld = pl.col("ref").is_not_null() & pl.col("alts").is_null() & pl.lit(strand_check == StrandCheck.MIXED.value)
    spelled = pl.col("ref").str.contains(_BASES) & alleles.list.drop_nulls().list.eval(pl.element().str.contains(_BASES)).list.all()
    return pl.coalesce(
        pl.when(alleles.is_null()).then(pl.lit("genotype_unreadable")),
        pl.when(codes).then(pl.lit("indel_code_unresolved")),
        pl.when(alleles.list.len() > 2).then(pl.lit("more_than_two_alleles")),
        pl.when(pl.col("ref").is_null()).then(pl.lit("ref_unresolved")),
        pl.when(withheld).then(pl.concat_str(pl.lit("strand_"), withheld_reason(alleles, pl.col("ref")))),
        _unwritable(),
        pl.when(~spelled).then(pl.lit("allele_not_bases")),
    )


def _grouped(markers: pl.DataFrame) -> pl.DataFrame:
    """The markers with `_duplicate`, the reason a row is left out for the others at its position and kind (DESIGN 2)."""
    resolved = pl.col("_resolved")
    ordered = pl.col("_a0") <= pl.col("_a1")
    call = pl.concat_str(
        "ref", pl.when(ordered).then("_a0").otherwise("_a1"), pl.when(ordered).then("_a1").otherwise("_a0"), separator="/"
    )  # fmt: skip
    markers = markers.with_columns(pl.when(resolved).then(call).alias("_call"), pl.when(resolved).then("source_row").alias("_called_row"))
    markers = markers.with_columns(
        (pl.col("_call").min() != pl.col("_call").max()).over(_GROUP).fill_null(False).alias("_conflict"),
        pl.col("_called_row").min().over(_GROUP).alias("_first_called"),
        pl.col("source_row").min().over(_GROUP).alias("_first"),
    )
    kept = pl.col("source_row") == pl.coalesce("_first_called", "_first")
    return markers.with_columns(
        pl.when(resolved & pl.col("_conflict")).then(pl.lit(MarkerReason.DUPLICATE_CONFLICT.value))
        .when(~kept & resolved).then(pl.lit(MarkerReason.DUPLICATE_SAME.value))
        .when(~kept).then(pl.lit(MarkerReason.DUPLICATE_UNCALLED.value))
        .alias("_duplicate")
    )  # fmt: skip


def _records_at(sites: pl.DataFrame | pl.LazyFrame, markers: pl.DataFrame) -> pl.DataFrame:
    """The panel's records at the markers' positions, each with its place in the panel's order."""
    positions = markers.lazy().select("chrom", "pos").unique()
    records = (
        sites.lazy().select("chrom", "pos", "ref", "alt", pl.col("kind").cast(pl.String).alias("_kind"), "ac", "an")
        .with_row_index("_order")
        .join(positions, on=["chrom", "pos"], how="semi")
        .collect().sort("_order")
    )  # fmt: skip
    repeated = records.select(pl.struct(_RECORD).is_duplicated().sum()).item()
    if repeated:
        raise ValueError(f"the panel's site table states {repeated} record(s) more than once at the chip's positions")
    return records


def _against_panel(markers: pl.DataFrame, records: pl.DataFrame) -> pl.DataFrame:
    """Each marker with `reason`, `_valid`, and for a sent one the panel record's `_alt` and `_order` and its `_copies`
    (DESIGN 3). Every join is on a key the panel holds once, so the rows stay the markers' own."""
    present = records.group_by("chrom", "pos").agg((pl.col("_kind") == _SNV).any().alias("_panel_snv"))
    share = (pl.col("ac") / pl.col("an")).fill_nan(0.0).fill_null(0.0)
    commonest = (
        records.filter(pl.col("_kind") == _SNV).with_columns(share.alias("_share"))
        .sort("_share", "_order", descending=[True, False])
        .group_by("chrom", "pos", "ref", maintain_order=True).agg(pl.col("alt").first().alias("_commonest"))
    )  # fmt: skip
    markers = markers.join(present, on=["chrom", "pos"], how="left", maintain_order="left")
    markers = markers.join(commonest, on=["chrom", "pos", "ref"], how="left", maintain_order="left")

    differ = pl.col("_g0") != pl.col("_g1")
    only_ref = (pl.col("_g0") == 0) & (pl.col("_g1") == 0)
    with_ref = (pl.col("_g0") == 0) | (pl.col("_g1") == 0)
    chosen = pl.coalesce("_tested", pl.when(pl.col("_kind") == _SNV).then("_commonest"))
    markers = markers.with_columns(
        pl.when(only_ref).then(chosen).when(pl.col("_g0") == 0).then("_a1").otherwise("_a0").alias("_alt"),
        (pl.col("_one") & differ).fill_null(False).alias("_two_on_one"),
        # Without a strand answer only R beside another allele reads the same on both strands (A2).
        (~pl.col("_strand_known") & ~(with_ref & differ)).fill_null(False).alias("_unchecked"),
    )
    keys = records.select("chrom", "pos", "ref", pl.col("alt").alias("_alt"), "_kind", "_order")
    markers = markers.join(keys, on=["chrom", "pos", "ref", "_alt", "_kind"], how="left", maintain_order="left")

    known = pl.col("_alt").is_not_null()
    no_record = pl.col("_order").is_null()
    # R itself is not the panel's at a position where it holds base changes: a disagreement, not an unknown test.
    other_ref = (pl.col("_kind") == _SNV) & pl.col("_panel_snv")
    reason = (
        pl.when(pl.col("_duplicate").is_not_null()).then("_duplicate")
        .when(pl.col("_panel_snv").is_null()).then(pl.lit(MarkerReason.POSITION_NOT_IN_PANEL.value))
        .when(pl.col("_missing")).then(pl.lit(MarkerReason.NO_CALL.value))
        .when(pl.col("_detail").is_not_null()).then(pl.lit(MarkerReason.UNRESOLVED_BY_LOADER.value))
        .when(pl.col("_two_on_one")).then(pl.lit(MarkerReason.TWO_ALLELES_ONE_COPY.value))
        .when(pl.col("_unchecked")).then(pl.lit(MarkerReason.STRAND_UNCHECKED.value))
        .when(differ & ~with_ref).then(pl.lit(MarkerReason.TWO_ALTERNATES.value))
        .when(no_record & (known | other_ref)).then(pl.lit(MarkerReason.ALLELE_NOT_IN_PANEL.value))
        .when(no_record).then(pl.lit(MarkerReason.TESTED_ALLELE_UNKNOWN.value))
    )  # fmt: skip
    disputed = (pl.col("_duplicate") == MarkerReason.DUPLICATE_CONFLICT.value).fill_null(False)
    copies = pl.when(only_ref).then(0).when(differ | pl.col("_one")).then(1).otherwise(2)
    return markers.with_columns(
        reason.alias("reason"),
        (pl.col("_resolved") & ~pl.col("_two_on_one") & ~pl.col("_unchecked") & ~disputed).alias("_valid"),
        copies.cast(pl.UInt8).alias("_copies"),
    )


def _counts(judged: pl.DataFrame) -> pl.DataFrame:
    called = pl.col("_valid") & pl.col("_duplicate").is_null()
    counts = judged.group_by("chrom", maintain_order=True).agg(
        pl.len().alias("markers"),
        pl.col("reason").is_null().sum().alias("sent"),
        called.sum().alias("called"),
        (called & pl.col("_panel_snv").is_not_null()).sum().alias("called_in_panel"),
        *[(pl.col("reason") == reason.value).sum().alias(reason.value) for reason in MarkerReason],
    )
    share = pl.when(pl.col("called") > 0).then(pl.col(MarkerReason.ALLELE_NOT_IN_PANEL.value) / pl.col("called"))
    return counts.with_columns(share.alias("disagreement")).cast(dict(MARKER_COUNTS))
