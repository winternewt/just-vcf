"""A chip's markers fitted to a reference panel: which are sent to an engine, on which record, and why the rest are not (A1 to A8).

`fit_markers` reads one array facet, never changes it, and answers with one row per row of its `calls` (`MARKER_REPORT`),
the rows an engine is given (`TARGET`) and the counts by chromosome and reason. The requirement ids are those of the
specification the extra is built from; its decision tables are cited here by section and row.

**Kind** (A3). A marker is an insertion or deletion where the file writes `I` or `D` codes, or where one of its alleles, or
its REF, is not one base long. The codes are read first: a resolved `DD` at an insertion site has a one-base REF and no
ALT, exactly what a homozygous base change looks like. A no-call written without codes shows no kind: it goes with the
markers it shares its position with, and is a base change where they are of both kinds or there are none. That guess moves
no call: an uncalled marker never displaces or contradicts a called one.

**A lift that dropped the codes.** `liftover` before `KEEPS_INDEL_CODES_SINCE` cleared `source_gt` on every row. On such a facet a marker that
shows only a one-base REF may be either kind, so it is left unresolved (`KIND_UNKNOWN` in `detail`, counted in
`kind_unknown`) unless `tested` names a one-base alternate for it. Lifting the chip again brings such markers back.

**One change, several spellings.** In a repeat an insertion or deletion can be written at several positions, and a chip's
place need not be the panel's. Both are compared by `allele_keys`, the leftmost and shortest spelling, which takes a
reference sequence; without one only spare bases are trimmed, and `unaligned` counts the markers that may be missed so.
A marker keeps its own row, contig and position in the report; the target holds the panel's record. A marker that shows
only REF names no change, so there is nothing to compare unless `tested` names its alternate.

**Contigs.** The report keeps the facet's own contig. PLINK's `XY` (the pseudo-autosomal regions, numbered on X) is matched as
`X`, the panel's name for it (`panel_contig`): `places`, `target` and `counts` are on the panel's.
"""

from collections.abc import Iterable, Mapping

import polars as pl
from pydantic import BaseModel, ConfigDict, Field

from just_vcf.formats.spec import Family
from just_vcf.imputation.contract import MARKER_REPORT, TARGET, AlleleKind, MarkerReason
from just_vcf.intervals import contig_join
from just_vcf.liftover import KEEPS_INDEL_CODES_SINCE
from just_vcf.links import LIFTOVER_TO, LINEAGE_RELATIONS
from just_vcf.loading import Loaded
from just_vcf.normalize import _left_align, _windows
from just_vcf.probes import snv_catalog
from just_vcf.reference import Contig, ReferenceStore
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
        "indels": pl.UInt32,
        "unaligned": pl.UInt32,
        "kind_unknown": pl.UInt32,
        "disagreement": pl.Float64,
    }
)
"""One row per contig, by the panel's name. `called`: rows with a `valid_call`, its repeats not counted again; `called_in_panel`: those of them at a position the
panel holds; then one count per reason. `indels`: insertion and deletion markers; `unaligned`: those of them naming an
alternate that could not be brought to its leftmost spelling (`allele_keys`), so that the panel may hold it unrecognised;
`kind_unknown`: markers left unresolved because a lift dropped what told their kind. `disagreement` is `allele_not_in_panel / called` (A7), null where nothing was called."""

TESTED = pl.Schema({"source_row": pl.UInt32, "alt": pl.String})
"""The alternate allele a marker's probe tests, by the marker's row. A row absent, or with a null `alt`, is not known."""

MARKER_PLACES = pl.Schema(
    {"source_row": pl.UInt32, "chrom": pl.String, "panel_chrom": pl.String, "pos": pl.UInt32, "place": pl.UInt32, "kind": pl.Enum([kind.value for kind in AlleleKind])}
)
"""Where each row of the report stands for the panel. `chrom` and `pos` are the facet's own; `panel_chrom` is the panel's name for
the contig. Rows with the same `panel_chrom`, `place` and `kind` were judged as markers of one position (DESIGN 2): `place` is
the marker's position, or the leftmost one of an insertion or deletion that is written in several. `kind` is null where not known."""

ALLELE_KEYS = pl.Schema({"key_pos": pl.UInt32, "key_ref": pl.String, "key_alt": pl.String, "key_aligned": pl.Boolean})
"""What `allele_keys` adds to a frame."""

KIND_UNKNOWN = "marker_kind_unknown"
"""The `detail` of a marker that a lift left without the text telling an insertion probe from a base probe."""

_BASES = r"^[ACGT]+$"
_CODES = r"^[ACGTID0./|, -]*[ID][ACGTID0./|, -]*$"
"""A genotype text holding an `I` or `D` code, and nothing but codes, bases, no-call marks and separators."""

_SEQUENCES = r"[ACGT]{3,}"
"""A genotype text the loader could not split that holds a sequence (Living DNA's two alleles back to back)."""

_SNV, _INDEL = pl.lit(AlleleKind.SNV.value), pl.lit(AlleleKind.INDEL.value)
_GROUP = ("chrom", "_place", "_kind")
_RECORD = ("chrom", "pos", "ref", "alt")
_KEY = ("key_pos", "key_ref", "key_alt")
_FAR = 1_000
"""A panel record whose REF is longer than this is looked at whatever its distance from a marker."""


class MarkerFit(BaseModel):
    """What `fit_markers` found. The report and the target hold genotypes: they stay with the person's files (B6)."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    report: pl.DataFrame
    """`MARKER_REPORT`, on the facet's own contigs and positions (a sent row's panel position is in `target`), in the order of the facet's rows. A row left out as `duplicate_same` is as valid as the row it
    repeats, so a position and kind can hold several rows with a `valid_call`, all of one call."""
    target: pl.DataFrame
    """`TARGET`, in the panel's record order, every contig of `sites` together."""
    counts: pl.DataFrame
    """`MARKER_COUNTS`. The limits of A7 are not applied here: they are reported until a test has set them."""
    places: pl.DataFrame = Field(default_factory=MARKER_PLACES.to_frame)
    """`MARKER_PLACES`, one row per row of the report, in its order."""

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
    reference: ReferenceStore | None = None,
) -> MarkerFit:
    """One array facet's markers against a panel's site table (DESIGN 1 to 3, and 6 for one-copy regions).

    `loaded`: one array facet on GRCh38 whose REF `resolve_ref` has read; anything else is refused with `ValueError`.
    `sites`: `PANEL_SITES` in the panel's record order, one contig or all; a lazy scan is read only at the chip's positions.
    `tested`: `TESTED`, from `tested_alleles`; None, or a row it does not name, means the tested alternate is not known.
    `one_copy`: the contigs, or `(chrom, start, end)` regions with both ends included, the person has one copy of; `Y` and
    `MT` always are. Elsewhere a genotype of one letter is half a call.
    `reference`: the store the facet's REF was read from, for insertions and deletions the panel writes elsewhere in a repeat
    (`allele_keys`). One that does not hold the facet's collection is refused.
    """
    facet = _array_facet(loaded)
    collection = facet["ref_seqcol_digest"]
    if reference is not None and collection not in reference.collections():
        raise ValueError(f"facet {facet['facet_id']}: the store does not hold collection {collection}, which REF was read from")
    markers = _markers(loaded, facet, _in_one_copy(one_copy), tested)
    changes = _changes(markers, reference, collection)
    records = _records_at(sites, markers, changes, reference, collection)
    markers = _placed(markers, changes)
    judged = _against_panel(_grouped(markers, changes), records, changes)
    sent = pl.col("reason").is_null()
    report = judged.select(
        "source_row", pl.col("_own_chrom").alias("chrom"), "pos", "ids",
        pl.when(pl.col("_resolved") | pl.col("source_gt").is_null()).then(pl.col("gt_alleles").list.join("/")).otherwise("source_gt").alias("call"),
        sent.alias("sent"),
        "reason",
        pl.when(pl.col("reason") == MarkerReason.UNRESOLVED_BY_LOADER.value).then("_detail").alias("detail"),
        pl.col("_valid").alias("valid_call"),
        pl.when(sent).then("_record_ref").alias("ref"),
        pl.when(sent).then("_record_alt").alias("alt"),
        pl.when(sent).then("_copies").alias("copies"),
    ).cast(dict(MARKER_REPORT))  # fmt: skip
    if report.height != markers.height or report["source_row"].n_unique() != markers.height:
        raise RuntimeError(f"the marker report holds {report.height} row(s) for {markers.height} marker(s)")
    target = judged.filter(sent).sort("_order").select(
        "chrom", pl.col("_record_pos").alias("pos"), pl.col("_record_ref").alias("ref"), pl.col("_record_alt").alias("alt"), pl.col("_copies").alias("copies"), "source_row"
    )
    places = judged.select(
        "source_row", pl.col("_own_chrom").alias("chrom"), pl.col("chrom").alias("panel_chrom"), "pos", pl.col("_place").alias("place"), pl.when(~pl.col("_lost")).then("_kind").alias("kind")
    )
    return MarkerFit(report=report, target=target.cast(dict(TARGET)), counts=_counts(judged), places=places.cast(dict(MARKER_PLACES)))


def allele_keys(frame: pl.DataFrame, reference: ReferenceStore | None = None, *, collection: str | None = None) -> pl.DataFrame:
    """`frame` (`chrom`, `pos`, `ref`, `alt`, one alternate a row) with `ALLELE_KEYS` added: its rows, in its order.

    Two rows of one contig state the same change exactly where their `key_pos`, `key_ref` and `key_alt` are equal, given that
    `key_aligned` is true for both. The key is the leftmost, shortest spelling. Bases shared at both ends are trimmed first; an
    insertion or deletion that could still move left is then moved along `reference`, in the collection of digest `collection`
    (by default the store's one GRCh38). `key_aligned` is false, and the key only trimmed, where such a change could not be
    moved: no reference given, a contig it lacks or holds twice, or a REF that is not its sequence. The key is null
    where there is no change to name: an allele missing or not of the bases A, C, G and T, or `alt` equal to `ref`.
    """
    asked = frame.lazy().select(
        pl.col("chrom").cast(pl.String), pl.col("pos").cast(pl.UInt32), pl.col("ref").cast(pl.String).str.to_uppercase(), pl.col("alt").cast(pl.String).str.to_uppercase()
    ).collect()  # fmt: skip
    named = pl.all_horizontal(pl.col("chrom", "pos").is_not_null(), pl.col("ref", "alt").str.contains(_BASES).fill_null(False)) & (pl.col("ref") != pl.col("alt"))
    plain = (pl.col("ref").str.len_chars() == 1) & (pl.col("alt").str.len_chars() == 1)
    # A base change is its own key; only the rest are worked out one by one, each spelling once.
    spelled = asked.filter(named & ~plain).unique(maintain_order=True)
    found = _long_keys(spelled, reference, collection)
    keyed = asked.with_columns(named.fill_null(False).alias("_named"), plain.fill_null(False).alias("_plain")).join(found, on=list(_RECORD), how="left", maintain_order="left")
    own = pl.col("_named") & pl.col("_plain")
    keys = keyed.select(
        pl.when(own).then("pos").otherwise("key_pos").alias("key_pos"),
        pl.when(own).then("ref").otherwise("key_ref").alias("key_ref"),
        pl.when(own).then("alt").otherwise("key_alt").alias("key_alt"),
        pl.when(own).then(True).otherwise("key_aligned").alias("key_aligned"),
    ).cast(dict(ALLELE_KEYS))
    return frame.with_columns(keys.get_columns())


def panel_contig(column: str = "chrom") -> pl.Expr:
    """A canonical contig name as the panel has it: PLINK's `XY` is the X its positions are numbered on."""
    return pl.when(pl.col(column) == "XY").then(pl.lit("X")).otherwise(pl.col(column))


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
    markers = _markers(loaded, facet, _in_one_copy(None), None)
    markers = markers.filter(((pl.col("_kind") == _SNV) | pl.col("_lost")) & pl.col("ref").str.contains(r"^[ACGT]$"))
    pairs = catalog.select("rsid", panel_contig().alias("chrom"), "plus").unique()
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


def _codes_dropped(loaded: Loaded, facet: dict) -> bool:
    """Whether a lift in the facet's past cleared the genotype texts, the `I`/`D` codes among them. A lift's link says which
    version made it, and every later step carries that link along. A facet that says it is lifted and has no such link is taken
    as one that lost them. So is one made by any other step with no lift on record: `normalize` puts its own relation over the lift's, and no
    other step clears the text of a call of the reference alone, which is the only sort of row this is asked for."""
    lifts = loaded.links.filter(pl.col("relation") == LIFTOVER_TO).select("to_facet_id", pl.col("provenance").struct.field("step_version").alias("version")).collect()
    version = pl.col("version").str.extract(r"^(\d+)").cast(pl.Int64).fill_null(0)
    unlinked = lifts.is_empty() and facet["relation"] in LINEAGE_RELATIONS
    unlinked = unlinked or (facet["relation"] == LIFTOVER_TO and facet["facet_id"] not in lifts["to_facet_id"].to_list())
    return unlinked or bool(lifts.select((version < KEEPS_INDEL_CODES_SINCE).any()).item())


def _markers(loaded: Loaded, facet: dict, one_copy: pl.Expr, tested: pl.DataFrame | None) -> pl.DataFrame:
    """The facet's rows, each with its index in canonical order and what it says by itself: its kind, whether part of its
    call is missing, the loader's reason where it is unresolved, its two alleles where it is resolved, and its tested alternate."""
    strand_check = facet["strand_check"]
    columns = ("facet_id", "chrom", "pos", "end_pos", "ids", "ref", "source_ref", "ref_check", "alts", "gt_alleles", "gt", "source_gt")
    rows = canonical_order(loaded.calls.select(columns)).with_row_index("source_row").with_columns(pl.col("chrom").alias("_own_chrom"), panel_contig().alias("chrom")).collect()
    rows = rows.join(_checked_tested(tested), on="source_row", how="left", maintain_order="left")
    called = pl.col("gt_alleles").list.drop_nulls()
    slots = pl.col("gt_alleles").list.len()
    text = pl.col("source_gt").str.to_uppercase()
    rows = rows.with_columns(
        one_copy.alias("_one"),
        pl.lit(strand_check is not None).alias("_strand_known"),
        (text.str.contains(_CODES).fill_null(False) | pl.col("gt_alleles").list.eval(pl.element().is_in(["I", "D"])).list.any().fill_null(False)).alias("_coded"),
        # A no-call has no allele here; a genotype the loader could not split is not a no-call.
        ((called.list.len() < slots) | (slots == 0) | ((slots == 1) & ~one_copy)).fill_null(False).alias("_missing"),
    )
    long = (
        pl.col("gt_alleles").list.eval(pl.element().str.len_chars() != 1).list.any()
        | (pl.col("ref").str.len_chars() > 1).fill_null(False)
        | (pl.col("gt_alleles").is_null() & text.str.contains(_SEQUENCES).fill_null(False))
    )
    one_base_ref = (pl.col("ref").str.len_chars() == 1) & (pl.col("alts").list.len() == 0) & (called.list.len() > 0)
    lost = pl.lit(_codes_dropped(loaded, facet)) & pl.col("source_gt").is_null() & one_base_ref & (pl.col("_tested").str.len_chars() != 1).fill_null(True)
    rows = rows.with_columns((lost & ~pl.col("_coded")).fill_null(False).alias("_lost"))
    shown = pl.when(pl.col("_coded") | long.fill_null(False)).then(_INDEL).when(pl.col("_lost")).then(None).when(called.list.len().fill_null(1) > 0).then(_SNV)
    rows = rows.with_columns(shown.alias("_shown"))
    only_indels = ((pl.col("_shown") == _INDEL).any() & ~(pl.col("_shown") == _SNV).any()).over("chrom", "pos")
    rows = rows.with_columns(pl.coalesce("_shown", pl.when(only_indels).then(_INDEL).otherwise(_SNV)).alias("_kind"))

    rows = rows.with_columns(pl.coalesce(_unresolved(strand_check), pl.when("_lost").then(pl.lit(KIND_UNKNOWN))).alias("_detail"))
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


def _long_keys(spelled: pl.DataFrame, reference: ReferenceStore | None, collection: str | None) -> pl.DataFrame:
    """`ALLELE_KEYS` beside each distinct spelling of `spelled`, none of them one base for one base."""
    keys: dict[tuple[str, int, str, str], tuple[int, str, str, bool]] = {}
    movable: dict[str, list[tuple[int, str, str, str]]] = {}
    for chrom, pos, ref, alt in spelled.iter_rows():
        at, short_ref, short_alt = _trimmed(pos, ref, alt)
        # Alleles that end alike once trimmed are an insertion or deletion that may stand further left; any other cannot move.
        moves = short_ref[-1] == short_alt[-1]
        keys[(chrom, pos, ref, alt)] = (at, short_ref, short_alt, not moves)
        if moves:
            movable.setdefault(chrom, []).append((pos, ref, alt))
    contigs = _contigs(reference, collection, movable) if reference is not None else {}
    for chrom, contig in contigs.items():
        wanted = [(pos, ref, alt, keys[(chrom, pos, ref, alt)][:3]) for pos, ref, alt in movable[chrom]]
        for (pos, ref, alt, _), left in zip(wanted, _leftmost([short for *_, short in wanted], reference, contig), strict=True):
            if left is not None:
                keys[(chrom, pos, ref, alt)] = (*left, True)
    schema = {"chrom": pl.String, "pos": pl.UInt32, "ref": pl.String, "alt": pl.String, **ALLELE_KEYS}
    return pl.DataFrame([(*spelling, *key) for spelling, key in keys.items()], schema=schema, orient="row")


def _trimmed(pos: int, ref: str, alt: str) -> tuple[int, str, str]:
    """The change without the bases its alleles share at the end, then at the start, one base of each kept."""
    end = 0
    while end < min(len(ref), len(alt)) - 1 and ref[-1 - end] == alt[-1 - end]:
        end += 1
    ref, alt = ref[: len(ref) - end], alt[: len(alt) - end]
    start = 0
    while start < min(len(ref), len(alt)) - 1 and ref[start] == alt[start]:
        start += 1
    return pos + start, ref[start:], alt[start:]


def _contigs(reference: ReferenceStore, collection: str | None, chroms: Iterable[str]) -> dict[str, Contig]:
    """The one sequence each of `chroms` is read from; a contig the collection lacks or holds twice is left out."""
    served = reference.contigs_by_chrom(collection if collection is not None else reference.collection_for(ASSEMBLY))
    return {chrom: served[chrom][0] for chrom in chroms if len(served.get(chrom, [])) == 1}


def _leftmost(changes: list[tuple[int, str, str]], reference: ReferenceStore, contig: Contig) -> list[tuple[int, str, str] | None]:
    """Each change at its leftmost spelling (`normalize`'s own rule), or None where its REF is not the contig's sequence."""
    found: list[tuple[int, str, str] | None] = [None] * len(changes)
    inside = [i for i, (pos, ref, _) in enumerate(changes) if pos >= 1 and pos - 1 + len(ref) <= contig.length]
    spans = [(changes[i][0] - 1, changes[i][0] - 1 + len(changes[i][1])) for i in inside]
    pending = [i for i, bases in zip(inside, reference.fetch(contig, spans), strict=True) if bases == changes[i][1]]
    width = 100
    while pending:
        again = []
        for i, (window, start) in zip(pending, _windows(reference, contig, [(changes[i][0], width) for i in pending]), strict=True):
            left = _left_align(*changes[i], window, start)
            if left is not None:
                found[i] = left[:3]
            elif start > 1:
                again.append(i)
        pending, width = again, width * 16
    return found


def _rightmost(changes: list[tuple[int, str, str]], reference: ReferenceStore, contig: Contig) -> list[int]:
    """For each leftmost change, the last position a spelling of it can start at: how far its repeat lets it move, and one base
    more for a spelling anchored on the base after it."""
    last = [pos + len(ref) for pos, ref, _ in changes]
    units = {}
    for i, (pos, ref, alt) in enumerate(changes):
        if 1 in (len(ref), len(alt)) and (ref[0] == alt[0] or ref[-1] == alt[-1]):
            longer = max(ref, alt, key=len)
            anchored = ref[0] == alt[0]
            # The bases that come or go, and the 0-based position of the first base after them.
            units[i] = (longer[1:] if anchored else longer[:-1], pos - 1 + (len(ref) if anchored else len(ref) - 1))
    pending, width = list(units), 100
    while pending:
        spans = {i: (units[i][1], min(units[i][1] + width, contig.length)) for i in pending}
        read = [i for i in pending if spans[i][1] > spans[i][0]]
        after = dict(zip(read, reference.fetch(contig, [spans[i] for i in read]), strict=True))
        again = []
        for i in read:
            unit, bases = units[i][0], after[i]
            text = unit + bases
            moved = next((k for k, base in enumerate(bases) if base != text[k]), len(bases))
            last[i] = changes[i][0] + len(changes[i][1]) + moved
            if moved == len(bases) and spans[i][1] < contig.length:
                again.append(i)
        pending, width = again, width * 16
    return last


def _changes(markers: pl.DataFrame, reference: ReferenceStore | None, collection: str) -> pl.DataFrame:
    """The changes the resolved markers name, with their keys, one row per marker and alternate: those the call shows, or for a
    call of R alone the tested one."""
    named = pl.when(pl.col("alts").list.len() > 0).then("alts").otherwise(pl.concat_list("_tested"))
    rows = (
        markers.filter("_resolved").select("source_row", "chrom", "pos", "ref", "_kind", named.list.drop_nulls().alias("alt"))
        .explode("alt", empty_as_null=False)
    )  # fmt: skip
    return allele_keys(rows, reference, collection=collection)


def _placed(markers: pl.DataFrame, changes: pl.DataFrame) -> pl.DataFrame:
    """The markers with `_place`: the position they are grouped by. An insertion or deletion stands both where the file has it and
    at its key, so markers that share either are at one place, which is the leftmost of all."""
    moved = changes.filter((pl.col("_kind") == _INDEL) & (pl.col("key_pos") != pl.col("pos"))).select("chrom", "pos", "key_pos").unique().sort("chrom", "pos", "key_pos")
    leader: dict[tuple[str, int], tuple[str, int]] = {}

    def first(node: tuple[str, int]) -> tuple[str, int]:
        while leader.get(node, node) != node:
            node = leader[node]
        return node

    for chrom, pos, key_pos in moved.iter_rows():
        low, high = sorted((first((chrom, pos)), first((chrom, key_pos))))
        leader[low], leader[high] = low, low
    table = pl.DataFrame(
        [(chrom, pos, AlleleKind.INDEL.value, first((chrom, pos))[1]) for chrom, pos in leader],
        schema={"chrom": pl.String, "pos": pl.UInt32, "_kind": pl.String, "_place": pl.UInt32}, orient="row",
    )  # fmt: skip
    return markers.join(table, on=["chrom", "pos", "_kind"], how="left", maintain_order="left").with_columns(pl.col("_place").fill_null(pl.col("pos")))


def _grouped(markers: pl.DataFrame, changes: pl.DataFrame) -> pl.DataFrame:
    """The markers with `_duplicate`, the reason a row is left out for the others at its place and kind (DESIGN 2). Two calls
    agree where they hold the same changes, however each is spelled."""
    resolved = pl.col("_resolved")
    name = changes.select("source_row", "alt", pl.coalesce(pl.format("{}:{}:{}", *_KEY), pl.format("{}:{}:{}", "pos", "ref", "alt")).alias("_name"))
    for side in ("0", "1"):
        named = name.rename({"alt": f"_a{side}", "_name": f"_n{side}"})
        markers = markers.join(named, on=["source_row", f"_a{side}"], how="left", maintain_order="left")
        markers = markers.with_columns(pl.when(pl.col(f"_g{side}") == 0).then(pl.lit("R")).otherwise(f"_n{side}").alias(f"_n{side}"))
    call = pl.concat_str(pl.min_horizontal("_n0", "_n1"), pl.max_horizontal("_n0", "_n1"), separator="/")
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


def _records_at(
    sites: pl.DataFrame | pl.LazyFrame, markers: pl.DataFrame, changes: pl.DataFrame, reference: ReferenceStore | None, collection: str
) -> pl.DataFrame:
    """The panel's records the markers can be about, each with its place in the panel's order and its key: those at the markers'
    positions, and the insertions and deletions standing anywhere a marker's own could be written."""
    records = sites.lazy().select("chrom", "pos", "ref", "alt", pl.col("kind").cast(pl.String).alias("_kind"), "ac", "an").with_row_index("_order")
    at_markers = records.join(markers.lazy().select("chrom", "pos").unique(), on=["chrom", "pos"], how="semi")
    rooms = _rooms(changes.filter(pl.col("_kind") == _INDEL), reference, collection)
    bins = rooms.select("chrom", pl.int_ranges((pl.col("_from") - _FAR) // _FAR, pl.col("_to") // _FAR + 1).alias("_bin")).explode("_bin", empty_as_null=False).unique()
    indels = records.filter(pl.col("_kind") == _INDEL).with_columns((pl.col("pos").cast(pl.Int64) // _FAR).alias("_bin"))
    near = indels.join(bins.lazy(), on=["chrom", "_bin"], how="semi")
    long = indels.filter((pl.col("ref").str.len_chars() > _FAR) & pl.col("chrom").is_in(rooms["chrom"].unique().to_list()))
    found, *candidates = pl.collect_all([at_markers, near.drop("_bin"), long.drop("_bin")])
    spans = pl.concat(candidates).unique("_order").with_columns(
        pl.col("pos").cast(pl.Int64).alias("_starts"), (pl.col("pos").cast(pl.Int64) + pl.col("ref").str.len_chars().cast(pl.Int64) - 1).alias("_ends")
    )  # fmt: skip
    met = contig_join(spans, rooms.rename({"chrom": "_room_chrom"}), "chrom", "_room_chrom", pl.col("_starts") <= pl.col("_to"), pl.col("_ends") >= pl.col("_from"))
    found = pl.concat([found, met.select(found.columns)]).unique("_order").sort("_order")
    repeated = found.select(pl.struct(_RECORD).is_duplicated().sum()).item()
    if repeated:
        raise ValueError(f"the panel's site table states {repeated} record(s) more than once at the chip's positions")
    return allele_keys(found, reference, collection=collection)


def _rooms(changes: pl.DataFrame, reference: ReferenceStore | None, collection: str) -> pl.DataFrame:
    """For each distinct key, the stretch (`_from` to `_to`, both included) that a spelling of the change must touch."""
    keys = changes.filter(pl.col("key_pos").is_not_null()).select("chrom", *_KEY, "key_aligned").unique().sort("chrom", *_KEY)
    rows: list[tuple[str, int, int]] = [(chrom, pos, pos + len(ref)) for chrom, pos, ref, _, aligned in keys.iter_rows() if reference is None or not aligned]
    if reference is not None:
        moved: dict[str, list[tuple[int, str, str]]] = {}
        for chrom, pos, ref, alt, aligned in keys.iter_rows():
            if aligned:
                moved.setdefault(chrom, []).append((pos, ref, alt))
        contigs: Mapping[str, Contig] = _contigs(reference, collection, moved)
        for chrom, wanted in moved.items():
            ends = _rightmost(wanted, reference, contigs[chrom]) if chrom in contigs else [pos + len(ref) for pos, ref, _ in wanted]
            rows += [(chrom, pos, end) for (pos, _, _), end in zip(wanted, ends, strict=True)]
    return pl.DataFrame(rows, schema={"chrom": pl.String, "_from": pl.Int64, "_to": pl.Int64}, orient="row").unique().sort("chrom", "_from", "_to")


def _against_panel(markers: pl.DataFrame, records: pl.DataFrame, changes: pl.DataFrame) -> pl.DataFrame:
    """Each marker with `reason`, `_valid`, and for a sent one the panel's record (`_record_*`, `_order`) and its `_copies`
    (DESIGN 3). Every join is on a key the right side holds once, so the rows stay the markers' own."""
    present = records.group_by("chrom", "pos").agg((pl.col("_kind") == _SNV).any().alias("_panel_snv"))
    share = (pl.col("ac") / pl.col("an")).fill_nan(0.0).fill_null(0.0)
    commonest = (
        records.filter(pl.col("_kind") == _SNV).with_columns(share.alias("_share"))
        .sort("_share", "_order", descending=[True, False])
        .group_by("chrom", "pos", "ref", maintain_order=True).agg(pl.col("alt").first().alias("_commonest"))
    )  # fmt: skip
    aligned = changes.group_by("source_row").agg(pl.col("key_aligned").fill_null(False).all().alias("_all_aligned"))
    markers = markers.join(aligned, on="source_row", how="left", maintain_order="left")
    markers = markers.join(present, on=["chrom", "pos"], how="left", maintain_order="left")
    markers = markers.join(commonest, on=["chrom", "pos", "ref"], how="left", maintain_order="left")

    # The panel has a marker's place also where one of its insertions or deletions, written elsewhere, stands there.
    elsewhere = _placed(records.filter(pl.col("_kind") == _INDEL).select("chrom", pl.col("key_pos").alias("pos"), "_kind").drop_nulls().unique(), changes)
    elsewhere = elsewhere.select("chrom", "_place", "_kind").unique().with_columns(pl.lit(True).alias("_panel_place"))
    markers = markers.join(elsewhere, on=list(_GROUP), how="left", maintain_order="left")
    markers = markers.with_columns((pl.col("_panel_snv").is_not_null() | pl.col("_panel_place").is_not_null()).alias("_present"))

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
    # The commonest record's own alternate needs no key: it is a base change at the marker's position.
    keys = changes.select("source_row", pl.col("alt").alias("_alt"), *_KEY, "key_aligned")
    markers = markers.join(keys, on=["source_row", "_alt"], how="left", maintain_order="left").with_columns(
        pl.coalesce("key_pos", "pos").alias("key_pos"), pl.coalesce("key_ref", "ref").alias("key_ref"), pl.coalesce("key_alt", "_alt").alias("key_alt")
    )
    # A panel that holds one change in two spellings is asked for the marker's own first, then for its earlier record.
    held = records.filter(pl.col("key_pos").is_not_null()).select(
        "chrom", *_KEY, "_kind", "_order", *(pl.col(name).alias(f"_record_{name}") for name in ("pos", "ref", "alt"))
    )  # fmt: skip
    exact = (pl.col("_record_pos") == pl.col("pos")) & (pl.col("_record_ref") == pl.col("ref")) & (pl.col("_record_alt") == pl.col("_alt"))
    chosen_record = (
        markers.filter(pl.col("_alt").is_not_null()).select("source_row", "chrom", "pos", "ref", "_alt", "_kind", *_KEY)
        .join(held, on=["chrom", *_KEY, "_kind"], how="inner")
        .sort("source_row", ~exact, "_order")
        .unique("source_row", keep="first", maintain_order=True)
        .select("source_row", "_order", "_record_pos", "_record_ref", "_record_alt")
    )  # fmt: skip
    markers = markers.join(chosen_record, on="source_row", how="left", maintain_order="left")

    known = pl.col("_alt").is_not_null()
    no_record = pl.col("_order").is_null()
    # R itself is not the panel's at a position where it holds base changes: a disagreement, not an unknown test.
    other_ref = (pl.col("_kind") == _SNV) & pl.col("_panel_snv")
    reason = (
        pl.when(pl.col("_duplicate").is_not_null()).then("_duplicate")
        .when(~pl.col("_present")).then(pl.lit(MarkerReason.POSITION_NOT_IN_PANEL.value))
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
        (called & pl.col("_present")).sum().alias("called_in_panel"),
        *[(pl.col("reason") == reason.value).sum().alias(reason.value) for reason in MarkerReason],
        (pl.col("_kind") == _INDEL).sum().alias("indels"),
        ((pl.col("_kind") == _INDEL) & ~pl.col("_all_aligned")).fill_null(False).sum().alias("unaligned"),
        pl.col("_lost").sum().alias("kind_unknown"),
    )
    share = pl.when(pl.col("called") > 0).then(pl.col(MarkerReason.ALLELE_NOT_IN_PANEL.value) / pl.col("called"))
    return counts.with_columns(share.alias("disagreement")).cast(dict(MARKER_COUNTS))
