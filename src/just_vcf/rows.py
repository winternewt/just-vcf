"""A facet from a caller's own genotype rows, as `load` makes one from a file (RM317).

A caller that keeps its own normalized rows (just-prs does) has no file for `load` to read, and nothing
about a frame says what a file's header, format and name say. `load_rows` takes the rows and what only
the caller knows: the assembly, what a position with no row means, which variant classes the rows carry,
and what kind of callset they are. **What the caller leaves unsaid is recorded as unknown, never
guessed**: an unstated absence is unknown, never homozygous reference (charter 9, 11). What the rows
themselves contradict is refused, with a count and never a row.

A row is one of two kinds, told by its `source_ref`:

- **Stated alleles** (`source_ref` set): a caller's record. `source_ref` is the REF the source wrote and
  `alts` its ALTs; the genotype is `gt_alleles` (one allele per haplotype, null where not called), `gt`
  (indices into `[source_ref] + alts`), or both where they agree. Rows that look like one multi-allelic
  site written one row per ALT are flagged as the VCF loader flags them (RM270).
- **Observed letters** (`source_ref` null): an array's row. `gt_alleles` holds the letters seen and nothing
  else is known: they are not REF and ALT, whichever the caller thinks is which. REF comes from
  `resolve_ref`, as for a 23andMe file. The `ref` column is refused for the same reason (charter 10).

The facet names no source (`source_sha256`, `format_id`, `family` null), so `facet_id` digests the rows and
the statements about them: the same rows stated alike give the same id and the same frames, in whatever
order they are given and on any polars release.
"""

import hashlib
import json
import logging
from collections.abc import Iterable

import polars as pl

from just_vcf import callset
from just_vcf.assembly import ASSEMBLY_LENGTHS
from just_vcf.loaders import vcf
from just_vcf.loaders.text import ALLELE_LETTERS, GT_INDEX_MAX, PAST_ALTS_WARNING, single_position_end
from just_vcf.loading import Loaded, _facet_frame
from just_vcf.schema import (
    BLOCKS,
    CALLS,
    CONTENT_FILTER_KEEPS,
    EMPTY_ALLELE,
    SOURCE_REF_READ,
    AbsenceMeans,
    AssemblyLabelBasis,
    CallsetType,
    ContentFilter,
    EvidenceBasis,
    RefCheck,
    VariantClass,
    canonical_chrom_expr,
    canonical_order,
    conform,
    contig_map,
    empty,
    past_autosomes_warning,
    stated_provenance,
)

logger = logging.getLogger(__name__)

ROW_COLUMNS: dict[str, str] = {
    "chrom": "the contig name, any spelling (Decision 7); required",
    "pos": "the 1-based position, of an integer type; 0 only for an insertion before the first base; required",
    "end_pos": "the last base of the site; by default the row's own REF span",
    "ids": "the source's identifiers, a list",
    "source_ref": "the REF the source wrote; null on a row of observed letters",
    "alts": "the source's ALT alleles, a list, empty where it wrote none",
    "gt_alleles": "the genotype as alleles, a list with one entry per haplotype, null where not called",
    "gt": "the genotype as indices into [source_ref] + alts, a list",
    "split_signal": "a `SplitSignal` the caller already knows; the patterns are looked for either way",
}
"""The columns `load_rows` reads, named as `calls` names them."""

_LISTS = {"ids": pl.String, "alts": pl.String, "gt_alleles": pl.String, "gt": pl.Int64}
_SILENT_CALLSETS = frozenset({CallsetType.ARRAY, CallsetType.WES, CallsetType.PANEL, CallsetType.IMPUTED})
"""Callsets whose silence says nothing outside what they looked at (Decision 4)."""
_DIGESTED = ("chrom", "pos", "end_pos", "ids", "source_ref", "alts", "gt_alleles", "gt", "source_gt", "split_signal")
_DIGEST_ROWS = 200_000
_REF_BASES = r"^[ACGTNacgtn]*$"
_POS_MAX = 2**32 - 1


def load_rows(
    rows: pl.DataFrame | pl.LazyFrame,
    *,
    assembly: str | None = None,
    absence_means: AbsenceMeans | str | None = None,
    variant_classes: Iterable[VariantClass | str] | None = None,
    callset_type: CallsetType | str | None = None,
    subject: str | None = None,
    stated_library: str | None = None,
    stated_aligner: str | None = None,
    stated_route: str | None = None,
) -> Loaded:
    """The caller's `rows` as a `Loaded` holding one facet, for whatever reads one.

    `rows` has the columns of `ROW_COLUMNS`: `chrom`, `pos` and a genotype (`gt_alleles`, or `gt` beside
    `source_ref` and `alts`) at least. It is collected. The module docstring says what each kind of row means.

    The statements, each unknown where left out:

    - `assembly`: the label of the rows' assembly, as `facets.assembly_label` writes it (`GRCh37`,
      `GRCh38`, `T2T-CHM13`). Nothing checks it here; `resolve_ref` compares each `source_ref` with it.
    - `absence_means`: what a position with no row means. `weak_reference`: a whole-genome caller looked
      and reported no variant. `reference`: every position left out was called reference. Refused: either
      of them for an `array`, `wes`, `panel` or `imputed` callset, and `blocks`, since no block is taken.
    - `variant_classes`: the classes of variant the rows were kept for. A silence reads as reference only
      for a class stated here that some row carries an allele of (`absence_support`). Alleles of a class
      left out of a statement are refused. One class alone (`snv`, `indel`, `sv`) is a content filter, as
      a file cut to one class has (Decision 4); left out, rows all but 1% of one class still show one, as a
      file's do. Rows of letters have no ALT to count, so the column stays
      null until `resolve_ref` counts it (RM301).
    - `callset_type`: `array` is what makes each row speak for its own probe alone (RM303).
    - `subject`: as `load` takes it. It does not enter `facet_id`.
    - `stated_library`, `stated_aligner`, `stated_route`: as `load` takes them (RM320). None enters
      `facet_id`. With no header there is no recorded aligner for `stated_aligner` to disagree with.

    An absence stated with no `variant_classes` is refused too: which classes the silence speaks for would be
    unknown here, and then filled by `resolve_ref`'s count of the rows as if the caller had said it.

    Refused with `ValueError`: the above, a column not in `ROW_COLUMNS`, a list column of another inner type
    (never cast: a Boolean `gt` would read a flag as REF and ALT), and rows that contradict
    themselves (an allele called that is neither REF nor an ALT, `gt` against `gt_alleles`, ALTs with no
    `source_ref`), counted by reason. Letters no array writes (other than A, C, G, T, D, I) leave the
    row's genotype unread, with a warning, as a file's do.
    """
    label = _stated_text("assembly", assembly)
    subject = _stated_text("subject", subject)
    stated = stated_provenance(stated_library, stated_aligner, stated_route)
    means = AbsenceMeans.UNKNOWN if absence_means is None else AbsenceMeans(absence_means)
    kind = None if callset_type is None else CallsetType(callset_type)
    classes = None if variant_classes is None else {VariantClass(member) for member in variant_classes}
    if means is AbsenceMeans.BLOCKS:
        raise ValueError("absence_means 'blocks' needs the reference blocks, which load_rows does not take; state 'unknown'")
    if means is not AbsenceMeans.UNKNOWN and kind in _SILENT_CALLSETS:
        raise ValueError(f"absence_means {means.value!r} contradicts callset_type {kind.value!r}: it says nothing of a position it has no row for")

    if means is not AbsenceMeans.UNKNOWN and classes is None:
        raise ValueError(f"absence_means {means.value!r} needs variant_classes: a silence speaks only for the classes the rows were kept for")

    warnings: list[str] = []
    frame = _typed(rows.lazy().collect())
    frame = _genotypes(frame, warnings)
    _refuse(frame, _row_faults())
    # The canonical order leaves rows alike in its keys as they came; here the caller's order is no part of
    # the data, so those are put in an order of their own first (charter 12).
    ties = [_joined(pl.col("gt_alleles")), _joined(pl.col("gt").cast(pl.List(pl.String))), _joined(pl.col("ids")), "source_gt", "split_signal"]
    calls = canonical_order(_calls(frame).lazy().sort(ties, nulls_last=True)).collect()
    flagged, marked = vcf.split_groups(calls.lazy(), calls["gt"].list.len().max() or 1)
    calls = vcf.with_split_groups(calls.lazy(), flagged).collect()
    warnings += _split_warnings(calls, flagged, marked)

    columns, class_warnings = _classes(calls, classes, kind, means)
    warnings += class_warnings
    if label is not None and label not in ASSEMBLY_LENGTHS:
        warnings.append(
            f"assembly {label!r} is none of the labels just-vcf gives an assembly ({', '.join(ASSEMBLY_LENGTHS)}); panels and "
            "reference collections are matched by the label as written"
        )
    # A caller's contig names are its own: PLINK's 23 to 26 are not read as X, Y, XY and MT here (RM357).
    contigs = contig_map(frame["chrom"].unique().to_list())
    if (past := past_autosomes_warning([entry["chrom"] for entry in contigs])) is not None:
        warnings.append(past)
    facet_id = _facet_id(calls, contigs, label, means, kind, classes)
    facet = {
        "facet_id": facet_id,
        "assembly_label": label,
        "assembly_label_basis": AssemblyLabelBasis.STATED.value if label else None,
        "callset_type": kind.value if kind else None,
        "absence_means": means.value,
        **columns,
        "contig_map": contigs,
        # Every column load_rows reads is carried: nothing dropped, which is not "no notion of fields".
        "dropped_fields": [],
        "subject": subject,
        **stated,
    }
    for warning in warnings:
        logger.warning("%s: %s", facet_id, warning)
    calls = calls.with_columns(pl.lit(facet_id).alias("facet_id"))
    return Loaded(facets=_facet_frame(facet), calls=calls.lazy(), blocks=empty(BLOCKS), warnings=tuple(warnings))


def _stated_text(name: str, value: str | None) -> str | None:
    if value is not None and not value.strip():
        raise ValueError(f"{name} must be a non-empty label, or None where it is not known")
    return value


def _typed(rows: pl.DataFrame) -> pl.DataFrame:
    """The caller's frame with every column of `ROW_COLUMNS`, the missing ones null, or a refusal."""
    if "ref" in rows.columns:
        raise ValueError("column ref holds a REF read from the assembly sequence (resolve_ref writes it); pass the REF the source wrote as source_ref")
    unknown = [name for name in rows.columns if name not in ROW_COLUMNS]
    if unknown:
        raise ValueError(f"column(s) load_rows does not read: {', '.join(unknown)}; it reads {', '.join(ROW_COLUMNS)}")
    missing = [name for name in ("chrom", "pos") if name not in rows.columns]
    if missing or not {"gt_alleles", "gt"} & set(rows.columns):
        raise ValueError(f"the rows have no column {' or '.join(missing) if missing else 'gt_alleles or gt'}")
    for name in ("pos", "end_pos"):
        if name in rows.columns and not (rows[name].dtype.is_integer() or rows[name].dtype == pl.Null):
            raise ValueError(f"column {name} is {rows[name].dtype}; 1-based positions are of an integer type")
    for name, inner in _LISTS.items():
        if name not in rows.columns or rows[name].dtype == pl.Null:
            continue
        dtype = rows[name].dtype
        if not isinstance(dtype, pl.List):
            raise ValueError(f"column {name} is {dtype}; it is a list")
        # Never cast across kinds: `[False, True]` would become the indices `[0, 1]` and `[0.9, 1.9]` would
        # truncate, a flag or a dosage read as REF and ALT. An integer of any width is an index as given.
        kept = dtype.inner == pl.Null or (dtype.inner.is_integer() if inner == pl.Int64 else dtype.inner == inner)
        if not kept:
            held = rows[name].drop_nulls().len()
            raise ValueError(f"column {name} holds {dtype} in {held} row(s); it is a list of {'integers' if inner == pl.Int64 else 'strings'}")
    dtypes = {
        "chrom": pl.String, "pos": pl.Int64, "end_pos": pl.Int64, "source_ref": pl.String,
        **{name: pl.List(inner) for name, inner in _LISTS.items()}, "split_signal": CALLS["split_signal"],
    }  # fmt: skip
    return rows.select(
        (pl.col(name).cast(dtypes[name]) if name in rows.columns else pl.lit(None, dtype=dtypes[name])).alias(name) for name in ROW_COLUMNS
    )


def _joined(alleles: pl.Expr) -> pl.Expr:
    """An allele list as one string, a null entry told from every allele: to compare two lists by."""
    return alleles.list.eval(pl.element().fill_null("\x00")).list.join("\t")


def _genotypes(rows: pl.DataFrame, warnings: list[str]) -> pl.DataFrame:
    """Both spellings of each genotype on a row of stated alleles, and the letters no array writes taken off
    the others. `_called` keeps the genotype as given, for `_row_faults`."""
    stated = pl.col("source_ref").is_not_null()
    none = pl.lit([], dtype=pl.List(pl.String))
    # `<NON_REF>` is `<*>` under its older name, as the VCF loader reads it.
    alts = pl.col("alts").list.eval(pl.when(pl.element() == "<NON_REF>").then(pl.lit("<*>")).otherwise(pl.element()))
    # A genotype of no haplotypes is no genotype.
    alts = pl.when((alts.list.len() == 1) & (alts.list.first() == ".")).then(none).otherwise(alts)  # VCF's "no ALT"
    held = [pl.when(pl.col(name).list.len() > 0).then(pl.col(name)).alias(name) for name in ("gt_alleles", "gt")]
    rows = rows.with_columns(*held, pl.when(stated).then(alts.fill_null(none)).otherwise(alts).alias("alts"))
    alleles = pl.concat_list("source_ref", "alts")
    # Guarded: a gather over index lists that are all null gives a list of a Null inner type (polars 1.44).
    slots = pl.col("gt").list.eval(pl.element().clip(lower_bound=0))
    gathered = pl.when(stated & pl.col("gt").is_not_null()).then(alleles.list.gather(slots, null_on_oob=True))
    rows = rows.with_columns(_called=pl.col("gt_alleles"), _gathered=gathered)
    past = rows.select((stated & (pl.col("gt").list.max() > pl.col("alts").list.len())).fill_null(False).sum()).item()
    if past:
        warnings.append(f"{past} {PAST_ALTS_WARNING}")
    rows = _indexed(rows)
    letters = pl.col("gt_alleles").list.eval(pl.element().is_null() | pl.element().is_in(list(ALLELE_LETTERS))).list.all()
    unread = ~stated & pl.col("gt_alleles").is_not_null() & ~letters
    n_unread = rows.select(unread.sum()).item()
    if n_unread:
        warnings.append(f"{n_unread} row(s) with no source_ref call something other than one array letter ({', '.join(ALLELE_LETTERS)}) per haplotype: their genotype is not read")
    return rows.with_columns(
        pl.when(unread).then(None).when(stated).then(pl.coalesce("gt_alleles", "_gathered")).otherwise(pl.col("gt_alleles")).alias("gt_alleles"),
        pl.coalesce("gt", "_found").alias("gt"),
    )


def _indexed(rows: pl.DataFrame) -> pl.DataFrame:
    """`_found`: the index of each called allele in `[source_ref] + alts`, for a row of stated alleles that
    gives no `gt`; `_foreign`: whether one of them is not there."""
    haplotypes = rows["gt_alleles"].list.len().max() or 1
    alts = rows["alts"].list.len().max() or 0
    asked = pl.col("source_ref").is_not_null() & pl.col("gt").is_null() & pl.col("gt_alleles").is_not_null()
    called = [pl.col("gt_alleles").list.get(slot, null_on_oob=True) for slot in range(haplotypes)]
    listed = [pl.col("source_ref"), *(pl.col("alts").list.get(k, null_on_oob=True) for k in range(alts))]
    indices = [pl.coalesce(pl.when(allele == other).then(pl.lit(k, dtype=pl.Int64)) for k, other in enumerate(listed)) for allele in called]
    foreign = pl.any_horizontal(allele.is_not_null() & index.is_null() for allele, index in zip(called, indices, strict=True))
    return rows.with_columns(
        pl.when(asked).then(pl.concat_list(indices).list.head(pl.col("gt_alleles").list.len())).alias("_found"),
        (asked & foreign).alias("_foreign"),
    )


def _row_faults() -> dict[str, pl.Expr]:
    """What a row can be refused for → whether it is; a null is no."""
    stated = pl.col("source_ref").is_not_null()
    alts = pl.col("alts")
    ref_end = pl.col("pos") + pl.col("source_ref").str.len_chars().cast(pl.Int64) - 1
    return {
        # `canonical_chrom("")` is `""`: a blank name would pass as a contig of its own.
        "no contig name": pl.col("chrom").is_null() | (pl.col("chrom").str.strip_chars() == ""),
        "no position": pl.col("pos").is_null(),
        # 0 is VCF 4.5's point before a contig's first base: an insertion there (an empty REF, as CGI writes it).
        "a position below 1 (0 only for an insertion before the first base, an empty source_ref)": (pl.col("pos") < 0)
        | ((pl.col("pos") == 0) & (pl.col("source_ref") != EMPTY_ALLELE).fill_null(True)),
        # `calls` holds positions in u32: past it `conform`'s strict cast would raise, uncounted.
        f"a position past {_POS_MAX:,} (pos, end_pos or the last base of source_ref)": pl.max_horizontal("pos", "end_pos", ref_end) > _POS_MAX,
        "an end_pos before pos": pl.col("end_pos") < pl.col("pos"),
        # The VCF loader never writes one: its end_pos is at least the REF span's last base (`vcf` `ref_end`).
        "an end_pos before the last base of source_ref": (pl.col("end_pos") >= pl.col("pos")) & (pl.col("end_pos") < ref_end),
        # As the VCF loader keeps REF, as written; empty is an insertion point (`EMPTY_ALLELE`). VCF 4.5 reduces
        # an IUPAC code to a base, so `R` is no REF, and a `Z` would be written as one unless resolve_ref ran.
        "a source_ref of other letters than A, C, G, T and N": ~pl.col("source_ref").str.contains(_REF_BASES),
        "ALTs or gt but no source_ref to read them against": ~stated & ((alts.list.len() > 0).fill_null(False) | pl.col("gt").is_not_null()),
        "an ALT equal to source_ref (an array's letters are no REF and ALT: leave source_ref null)": alts.list.contains(pl.col("source_ref")),
        "a null ALT": alts.list.eval(pl.element().is_null()).list.any(),
        "a called allele that is neither source_ref nor one of alts": pl.col("_foreign"),
        f"a gt index below 0 or past {GT_INDEX_MAX}": (pl.col("gt").list.min() < 0) | (pl.col("gt").list.max() > GT_INDEX_MAX),
        "gt and gt_alleles that name different alleles": pl.col("_called").is_not_null() & pl.col("_gathered").is_not_null() & (_joined(pl.col("_called")) != _joined(pl.col("_gathered"))),
        "a symbolic ALT whose extent needs an end_pos (<DEL>, <DUP>, <INV>, <CNV>)": pl.col("end_pos").is_null() & alts.list.eval(pl.element().str.contains(vcf._SV_PATTERN)).list.any(),
        "the shape of a reference block (ALT <*> alone, past its REF), which load_rows does not take": (alts.list.len() == 1) & (alts.list.first() == "<*>") & (pl.col("end_pos") > ref_end),
    }  # fmt: skip


def _refuse(rows: pl.DataFrame, faults: dict[str, pl.Expr]) -> None:
    counts = rows.select(fault.fill_null(False).sum().alias(str(i)) for i, fault in enumerate(faults.values())).row(0)
    found = [f"{n} with {name}" for name, n in zip(faults, counts, strict=True) if n]
    if found:
        raise ValueError(f"rows that cannot be read as given: {'; '.join(found)}")


def _calls(rows: pl.DataFrame) -> pl.DataFrame:
    """The rows as `calls`, as a loader writes them; `facet_id` is filled once it is known."""
    stated = pl.col("source_ref").is_not_null()
    # An insertion point (`source_ref` empty) covers no base: no end is filled for it, and `resolve_ref` gives
    # it its anchor's, as `cgi` writes it.
    point = pl.col("source_ref") == EMPTY_ALLELE
    ref_end = pl.when(~point).then(pl.col("pos") + pl.col("source_ref").str.len_chars().cast(pl.Int64) - 1)
    # The letters as an export writes them: `row_class_expr` reads an indel probe's I and D here once
    # `resolve_ref` has spelled the alleles as sequences.
    letters = pl.col("_called").list.eval(pl.element().fill_null("-")).list.join("")
    return conform(
        rows.lazy().select(
            pl.lit("").alias("facet_id"),
            canonical_chrom_expr("chrom").alias("chrom"),
            "pos",
            pl.coalesce("end_pos", pl.when(stated).then(ref_end).otherwise(single_position_end("gt_alleles", "pos"))).alias("end_pos"),
            "ids",
            "source_ref",
            stated.alias(SOURCE_REF_READ),
            pl.when(stated).then(pl.lit(RefCheck.NOT_RUN.value)).alias("ref_check"),
            pl.when(stated).then("alts").alias("alts"),
            "gt_alleles",
            "gt",
            pl.when(~stated).then(letters).alias("source_gt"),
            pl.lit(EvidenceBasis.ASSAY.value).alias("evidence_basis"),
            "split_signal",
        ),
        CALLS,
    ).collect()


def _split_warnings(calls: pl.DataFrame, flagged: pl.DataFrame, marked: int) -> list[str]:
    n = calls["split_signal"].count()
    warnings = []
    if n:
        warnings.append(
            f"{n} row(s) look like one multi-allelic site written one row per ALT ({marked} of them the caller flagged as marked): a 0 "
            "there may mean another ALT, not REF, so their genotypes are held back until rejoin_split (RM270)"
        )
    repeated = flagged.filter(pl.col("split_group") == vcf.REPEATED_ALLELE)
    if repeated.height:
        warnings.append(f"{repeated['rows'].sum()} row(s) at {repeated.height} position(s) repeat one REF and ALT: two records of one allele, left unflagged")
    return warnings


def _classes(calls: pl.DataFrame, stated: set[VariantClass] | None, kind: CallsetType | None, means: AbsenceMeans) -> tuple[dict, list[str]]:
    """`variant_classes` and the content filter from the caller's statement, checked against the rows; with no
    statement, the content filter the rows alone show."""
    silence = means is not AbsenceMeans.UNKNOWN
    counts = callset.variant_class_counts(calls.lazy())
    if stated is None:
        # Nothing stated, so the rows alone may show a filter, as a file's do (basis `rows`); the classes
        # themselves stay null for `resolve_ref` to count, so no absence reads as reference here.
        content = callset.infer_content_filter(counts, [], None)
        if kind is CallsetType.ARRAY or content.content_filter is None:
            return {}, []
        return {"content_filter": content.content_filter.value, "content_filter_basis": content.basis.value}, []
    codes = calls.select((~pl.col(SOURCE_REF_READ) & pl.col("gt_alleles").list.eval(pl.element().is_in(["I", "D"])).list.any()).fill_null(False).sum()).item()
    against = {cls: n for cls, n in counts.items() if n and cls not in stated}
    if codes and VariantClass.INDEL not in stated:
        against[VariantClass.INDEL] = against.get(VariantClass.INDEL, 0) + codes
    if against:
        raise ValueError(f"variant_classes leaves out a class the rows carry: {', '.join(f'{n} {cls.value}' for cls, n in against.items())} allele(s) or code row(s)")
    # One class stated alone is what a filter's header line states of a file; the rows may show one too. An
    # array's few indel probes are its design, so no filter is read off a chip (RM303).
    alone = [(kept, "the caller") for kept in ContentFilter if {CONTENT_FILTER_KEEPS[kept]} == stated]
    content = callset.infer_content_filter(counts, alone, None)
    columns: dict[str, object] = {}
    if kind is not CallsetType.ARRAY and content.content_filter is not None:
        columns = {"content_filter": content.content_filter.value, "content_filter_basis": content.basis.value if content.basis else None}
    warnings = []
    if calls.height and not calls[SOURCE_REF_READ].any():
        if silence:
            warnings.append("the rows state no REF, so variant_classes is counted only once resolve_ref reads it; until then no absence reads as reference")
        return columns, warnings
    columns["variant_classes"] = callset.counted_classes(counts)
    unseen = [cls.value for cls in VariantClass if cls in stated and not counts[cls]]
    if unseen and silence:
        warnings.append(f"no row carries an allele of {', '.join(unseen)}, though stated: no absence reads as reference for it")
    return columns, warnings


def _facet_id(
    calls: pl.DataFrame, contigs: list[dict[str, str]], label: str | None, means: AbsenceMeans, kind: CallsetType | None, classes: set[VariantClass] | None
) -> str:
    """A digest of the rows, as JSON text (polars' own row hash differs between releases), of the contig
    spellings they came with (`contig_map` keeps them) and of what was stated about them."""
    digest = hashlib.sha256()
    for part in calls.select(_DIGESTED).iter_slices(_DIGEST_ROWS):
        digest.update(part.write_ndjson().encode())
    key = {
        "rows": digest.hexdigest(),
        "contig_map": contigs,
        "assembly": label,
        "absence_means": means.value,
        "callset_type": kind.value if kind else None,
        "variant_classes": None if classes is None else [cls.value for cls in VariantClass if cls in classes],
    }
    return hashlib.sha256(json.dumps(key, sort_keys=True).encode()).hexdigest()[:32]
