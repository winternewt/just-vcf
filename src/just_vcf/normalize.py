"""Normalize a facet: split multi-allelic sites, left-align and trim indels, dedup, sort (RM6).

`normalize(loaded, reference)` returns a derived facet (charter 5: `relation = normalized`,
`derived_from` the parent, which is never changed). It needs a facet whose REF was read
(`resolve_ref`), and reads further bases from the same collection of the same `ReferenceStore`.
The rules are in docs/SCHEMA.md ("Normalizing"); in short:

1. **Split.** A row with two or more ALTs becomes one row per ALT, as `bcftools norm -m-any
   --multi-overlaps .`, vt decompose and Glow do: a GT slot holding another ALT is written null
   (`.`), never `0`, so a split row never claims a REF haplotype the person does not have, and its
   `hq` slot goes with it (a row left with no score has `hq` null). Each split
   row carries `split_signal = marker`. `ad` is sliced to `[REF, ALT]`; `gl` is sliced to the
   genotypes over `[REF, ALT]` (haploid or diploid) only where no GT slot holds another ALT, because
   otherwise the slice leaves out the genotype the caller chose; `gp` and `dosage` are withheld (a
   posterior over part of the genotypes no longer sums to 1, and making it do so changes the
   values). `<*>` beside concrete ALTs names no allele and gets no row; a site left with one ALT is
   an ordinary biallelic row, not flagged. A site whose genotype calls `<*>`, or that holds another
   symbolic allele (`<DEL>`, a breakend), is left as written.
2. **Left-align and trim** each biallelic sequence row whose REF matched the reference
   (`ref_check = match`), or whose REF the facet's relation read from its collection (a lifted
   facet, `REREADS_REF`), or, in a facet read from a file, whose REF `resolve_ref` read with no
   source REF base to check (an array row, a Genos row, a split Living DNA genotype, an insertion
   point's anchor), with the standard algorithm (Tan et al. 2015, vt, `bcftools norm -f`):
   drop a common last base, and when an allele runs empty, extend both to the left with the
   reference base before them; repeat; then drop common first bases while both alleles keep one. A
   row that moved or changed has `source_ref`, `ref_check`, `source_gt`, its VRS ids and its confidence
   intervals (`cipos`, `ciend`, offsets from the POS the source wrote) null: they
   described the representation the source wrote, at the position it wrote it, and keeping
   `ref_check = match` on bases read from the very sequence it checks would be a check agreeing with
   itself. `ref` holds the new REF, read from the reference. Rows whose REF was not shown to match
   pass through unchanged, counted; a row whose source REF states no base (`ref_check = unstated`, a
   REF of only `N`, F23) among them, since its ALT was spelled against that `N` and trimming it
   against the reference's base would rewrite an allele the source never wrote. A deletion written
   without its anchor base, as the empty ALT `""` (F12's `-`, which the loader reads so; CGI's native
   deletions and Genos's `-`: the REF bases at POS deleted), is anchored on the base before, then
   aligned like any deletion; at a contig's first base there is none, and VCF's rule anchors it on the
   base after its REF span instead.
3. **Dedup and sort.** Rows that state the same thing are kept once, counted: equal in every column
   but the ones a move clears (`_POSITIONAL`), so a moved indel and its unmoved twin with the same
   genotype and evidence are one row, the unmoved one; of any two, the one whose REF was stated and
   matched before one with no comparison, one stating no base or one the reference contradicts
   (`_KEPT_FIRST`). Rows for the same allele at the same position
   that differ in anything else are all kept, with a warning (charter 8: disagreement is data, never
   resolved by picking a winner). The result is in canonical order (SCHEMA.md Decision 11).

Rows the loader flagged as one record of a pre-split site (RM270) are left as written: a `0` there
may mean another ALT, and moving one row of such a site would keep `rejoin_split` from finding it.
Run `rejoin_split` before `resolve_ref` and `normalize`.

Coordinates: `pos` is 1-based; the store takes 0-based half-open ranges, converted in `_window`.
"""

import hashlib
import json
import logging
from collections import Counter
from pathlib import Path

import polars as pl

from just_vcf import cache
from just_vcf.liftover import RELATION as LIFT_RELATION
from just_vcf.links import NORMALIZED, STATED_RELATIONS, derived_links
from just_vcf.loading import SPILL_ROW_GROUP, Loaded, cache_dir, canonical_batches
from just_vcf.reference import Contig, ReferenceMismatchError, ReferenceStore
from just_vcf.schema import (
    CALLS,
    EMPTY_ALLELE,
    EXTRA,
    SCHEMA_VERSION,
    ExtraDeclaration,
    RefCheck,
    SplitSignal,
    calls_columns,
    calls_schema,
    canonical_order,
    empty,
    extra_list_fields,
    extra_lists_held,
    extra_per_allele,
    extra_rebuilt,
    extra_unfit_warning,
    extra_withheld_warning,
)

logger = logging.getLogger(__name__)

NORMALIZE_VERSION = 12
"""Part of the derived `facet_id`: bumped whenever the rule changes what `normalize` emits (6: RM282's
per-ALT SV columns split with their ALT, the intervals of a moved row cleared; 7: F19's scaffold aliases;
8: a split row's `hq` null on each GT slot it writes `.`; 9: RM3's anchored insertion points aligned, and
a deletion at a contig's first base anchored on the base after; 10: of two duplicates the one whose REF
was stated and matched is kept, `_KEPT_FIRST`; 11: schema 0.0.24's per-ALT `sv_claim` split with its ALT;
12: schema 0.0.25's per-ALT `svlen` split with its ALT).
How `normalize` carries `calls.extra` (keep_fields) is no bump: `keep_fields` does not enter `facet_id`,
so neither does what a step does with it (RM312's per-allele lists changed it without one); the spill's
key covers it instead (`_keyed`)."""

NORMALIZE_LAYOUT = 2
"""How a normalize spill's files hold the rows, a key in its manifest and in its generation's key: 1 is
the rows in canonical order in parts of whole contigs, grouped up to `loading.SPILL_PART_ROWS` rows
(`loading.canonical_batches`), so contigs with a few rows share a file (F24). A spill without the key
held one file per contig with rows. Its generation key lacks the key, so no run of this version finds
it, and the sweep retires such an entry once it is unused past the grace period. Not a
`NORMALIZE_VERSION` bump: the rows are the same, and that version is part of the derived `facet_id`.
Not `cache.SPILL_LAYOUT` either, which every other step's spill carries too.

2 since RM377: the same files, the generation keyed by the store's files too (`ReferenceStore.read_key`, RM375). A
generation of layout 1 was keyed without them, so no run since RM375 finds it; the bump lets the sweep retire an
entry no run has used since, once unused past the grace period. An entry a run of layout 2 wrote into keeps its
layout-1 generations beside the new one until `clear_cache` (the sweep retires entries, not generations)."""

RELATION = NORMALIZED
"""The derived facet's `relation`."""

REREADS_REF: frozenset[str] = frozenset({LIFT_RELATION})
"""Relations whose derived facet read every row's REF from its own collection (`ref_seqcol_digest`):
`liftover_to` reads REF from the target over the lifted span and keeps a row only where it equals one
of the row's alleles. Such a row's `ref_check` is null (it compared the source's REF on the source
assembly), yet its REF is the collection's, so `normalize` aligns it as it does a `match` row."""

_FIRST_WINDOW = 100
"""Reference bases read to the left of an indel on the first pass; a row that needs more is read again
with a window `_WINDOW_GROWTH` times wider, until it reaches the contig's start."""
_WINDOW_GROWTH = 16

_POSITIONAL = ("source_ref", "ref_check", "source_gt", "vrs_allele_ids", "vrs_errors", "cipos", "ciend")
"""Columns that describe the source's representation at the source's position: null on a row that
left-alignment or trimming changed."""

_KEPT_FIRST = {RefCheck.MATCH.value: 0, RefCheck.NOT_RUN.value: 2, RefCheck.UNSTATED.value: 3, RefCheck.MISMATCH.value: 4}
_KEPT_FIRST_NULL = 1
"""Which of two duplicates is kept, by `ref_check`, lowest first: a REF the source stated and the
reference confirmed (`match`); then one read from the reference with nothing to compare (null: a row
this step moved, a lifted or an array row); then one not compared (`not_run`); then a REF stating no
base (`unstated`: its sequence ALT is not read, Decision 2); last a REF the reference contradicts
(`mismatch`, unwritable). Ties keep canonical order. Before `NORMALIZE_VERSION` 10 canonical order
alone decided, so `N` → `A` was kept over `T` → `A` where the reference reads `T`."""


def normalize(loaded: Loaded, reference: "ReferenceStore | Path | str | None" = None) -> Loaded:
    """A derived facet with multi-allelic sites split, indels left-aligned and trimmed, exact
    duplicates dropped, and rows in canonical order.

    `loaded` holds one facet whose REF was read by `resolve_ref`. `reference` is the store it was read
    from (a `ReferenceStore` or its directory; default: the store at `reference_dir()`); it must hold
    the collection the facet names in `ref_seqcol_digest`. The input is not changed. What could not
    be normalized is left as written, each reason counted once in the warnings.

    Every contig of the collection the facet has rows on is checked intact before anything is read or a spill
    an earlier run wrote is reused, and the spill is kept under where their bytes are now (RM375,
    `ReferenceStore.require_intact`, `ReferenceStore.read_key`): raises `DamagedReferenceError` on a damaged one.
    """
    versions = {"SCHEMA_VERSION": SCHEMA_VERSION, "NORMALIZE_VERSION": NORMALIZE_VERSION, "SPILL_LAYOUT": cache.SPILL_LAYOUT, "NORMALIZE_LAYOUT": NORMALIZE_LAYOUT}
    cache.sweep_stale(cache.NORMALIZE_SPILL, versions)
    parent = loaded.facets.collect()
    if parent.height != 1:
        raise ValueError(f"normalize takes one facet; this Loaded has {parent.height}")
    facet = parent.row(0, named=True)
    digest = facet["ref_seqcol_digest"]
    if digest is None:
        raise ValueError(f"facet {facet['facet_id']}: REF has not been read; run resolve_ref first, then normalize")
    store = reference if isinstance(reference, ReferenceStore) else ReferenceStore.open(reference)
    if digest not in store.collections():
        raise ReferenceMismatchError(f"facet {facet['facet_id']}: the store does not hold collection {digest}, which REF was read from")
    contigs = _contigs_by_chrom(store, digest)

    facet_id = _derived_id(facet["facet_id"], digest)
    entry = cache_dir() / "frames" / f"{facet_id}-{SCHEMA_VERSION}"
    with cache.spilling(entry, cache.NORMALIZE_SPILL, versions, cache.derived_origin(facet, facet_id), ("calls",)) as spill:
        # Streamed to parquet once, so each group of contigs below is a filtered scan, not a replay of the
        # input's plan; its bytes key the result, so a run on the same input reuses what an earlier one wrote.
        staged = spill.stage / "input.parquet"
        loaded.calls.sink_parquet(staged, row_group_size=SPILL_ROW_GROUP)
        source = pl.scan_parquet(staged)
        sizes = dict(source.group_by("chrom").len().drop_nulls("chrom").collect().iter_rows())
        held = {chrom: contigs[chrom] for chrom in sorted(sizes) if chrom in contigs}
        store.require_intact(held, f"facet {facet['facet_id']}")
        key = spill.key([staged], {**_keyed(facet, loaded), "_reference_files": store.read_key(held.values())})
        done = spill.find(key)
        if done is None:
            counts: Counter[str] = Counter()
            parts: list[Path] = []
            rereads = facet["relation"] in REREADS_REF
            # An imputed facet stated as made from its chip was still read from its own file.
            from_file = facet["derived_from"] is None or facet["relation"] in STATED_RELATIONS
            # A part per group of whole contigs (`canonical_batches`), read in one scan and written as one
            # file (F24). A contig the collection holds is aligned on its own, against its one sequence;
            # the rows on every other contig of the group are split, deduplicated and sorted together,
            # since nothing is read for them.
            for index, batch in enumerate(canonical_batches(sizes)):
                rows = source.filter(pl.col("chrom").is_in(batch)).collect().with_columns(pl.lit(facet_id).alias("facet_id"))
                held = [chrom for chrom in batch if chrom in contigs]
                declared = loaded.extra_declarations
                pieces = [_normalize_contig(rows.filter(~pl.col("chrom").is_in(held)), store, None, counts, rereads, from_file, declared)]
                pieces += [
                    _normalize_contig(rows.filter(pl.col("chrom") == chrom), store, contigs[chrom], counts, rereads, from_file, declared)
                    for chrom in held
                ]
                del rows
                part = spill.stage / f"calls-{index:05d}.parquet"
                canonical_order(pl.concat(pieces, how="vertical").lazy()).collect().write_parquet(part, row_group_size=SPILL_ROW_GROUP)
                parts.append(part)
            staged.unlink()
            done = spill.commit(key, {"calls": parts}, _warnings(counts))
    parts = done.files("calls")

    warnings = done.warnings
    for warning in warnings:
        logger.warning("%s: %s", facet_id, warning)
    facets = parent.lazy().with_columns(
        pl.lit(facet_id).alias("facet_id"),
        pl.lit(facet["facet_id"]).alias("derived_from"),
        pl.lit(RELATION).alias("relation"),
    )
    return Loaded(
        facets=facets,
        calls=pl.scan_parquet(parts) if parts else empty(calls_schema(loaded.calls.collect_schema())),
        blocks=loaded.blocks.with_columns(pl.lit(facet_id).alias("facet_id")),
        links=derived_links(loaded.links, facet["facet_id"], facet_id, RELATION, step="normalize", step_version=str(NORMALIZE_VERSION)),
        warnings=loaded.warnings + tuple(warnings),
        schema_version=loaded.schema_version,
        extra_declarations=loaded.extra_declarations,
    )


_EXTRA_RULE = 2
"""How `normalize` carries `extra`, in the spill's key wherever the input has it (`_keyed`): 2 drops
duplicates on the schema's columns alone and withholds a kept value they disagree on (audit 20, 2026-12-12).
A generation written before held a row per kept value, and is not found by a run of this rule. Not a
`NORMALIZE_VERSION` bump: without `extra` the rows are the same, and that version names the derived facet."""


def _keyed(facet: dict, loaded: Loaded) -> dict:
    """What a normalize spill is keyed by beside its input's bytes: the facet, and, where the input
    carries `extra`, the declarations (RM312), which decide how its lists are split, and `_EXTRA_RULE`.
    Without `extra` the key is the facet alone, as before; with it, a generation an earlier rule wrote is
    not found."""
    if EXTRA not in loaded.calls.collect_schema():
        return facet
    declarations = [declaration.model_dump() for declaration in loaded.extra_declarations]
    return {**facet, "_extra_declarations": declarations, "_extra_rule": _EXTRA_RULE}


def _derived_id(parent_id: str, digest: str) -> str:
    key = json.dumps(
        {"derived_from": parent_id, "operation": RELATION, "reference": digest, "version": NORMALIZE_VERSION}, sort_keys=True
    )
    return hashlib.sha256(key.encode()).hexdigest()[:32]


def _contigs_by_chrom(store: ReferenceStore, digest: str) -> dict[str, Contig]:
    """The collection's contigs by the names `resolve_ref` matched them under (`ReferenceStore.contigs_by_chrom`,
    a scaffold's report names included, F19); a name the collection holds twice is left out."""
    return {chrom: matches[0] for chrom, matches in store.contigs_by_chrom(digest).items() if len(matches) == 1}


def _normalize_contig(
    rows: pl.DataFrame,
    store: ReferenceStore,
    contig: Contig | None,
    counts: Counter[str],
    rereads: bool = False,
    from_file: bool = False,
    declarations: tuple[ExtraDeclaration, ...] = (),
) -> pl.DataFrame:
    """One contig's rows split, aligned against `contig`, deduplicated and sorted; with `contig` None,
    the rows of any number of contigs the collection does not hold, which are split, deduplicated and
    sorted alike and not aligned (`_align` counts them). `rereads`: the facet's relation read
    every row's REF from its collection (`REREADS_REF`). `from_file`: the facet was read from a file
    (no `derived_from`, or a lineage the caller stated, `links.STATED_RELATIONS`), so a row's `ref` was written by `resolve_ref` alone.
    `declarations` are the kept `extra` fields' (`Loaded.extra_declarations`), which `_split` reads."""
    if rows.is_empty():
        return rows
    flagged = pl.col("split_signal").is_not_null()
    held = rows.filter(flagged)
    counts["flagged"] += held.height
    work = _align(_split(rows.filter(~flagged), counts, declarations), store, contig, counts, rereads, from_file)
    ordered = canonical_order(pl.concat([work, held], how="vertical").lazy()).collect()
    # A duplicate states what another row states: the columns a move clears describe how the source
    # wrote the row, not what it says, so they do not make two rows differ. Which of them is kept is
    # read from `ref_check` first (`_KEPT_FIRST`), then canonical order, which puts a row with
    # `source_ref` first, so of a moved indel and its unmoved twin the unmoved one is kept. The kept
    # row stays at its own place in canonical order. `extra` (keep_fields) is not what a row states
    # either: the rows of a derived facet are the same with it or without it, and a kept value the
    # duplicates disagree on is withheld on the row kept (`_extra_agreed`), as `rejoin_split` withholds one.
    subset = [name for name in ordered.columns if name not in _POSITIONAL and name != EXTRA]
    rank = pl.col("ref_check").cast(pl.String).replace_strict(_KEPT_FIRST, return_dtype=pl.UInt8).fill_null(_KEPT_FIRST_NULL)
    keyed = ordered.with_row_index("_order").with_columns(rank.alias("_rank")).sort("_rank", maintain_order=True)
    unique = keyed.unique(subset=subset, keep="first", maintain_order=True)
    if EXTRA in ordered.columns and unique.height < ordered.height:
        unique = keyed.with_columns(_extra_agreed(ordered.schema, subset)).unique(subset=subset, keep="first", maintain_order=True)
        counts["extra_duplicates_disagree"] += int(unique["_disagree"].sum())
        unique = unique.drop("_disagree")
    unique = unique.sort("_order").drop("_order", "_rank")
    counts["duplicates"] += ordered.height - unique.height
    written_ref = pl.coalesce(pl.col("ref"), pl.col("source_ref"))
    conflicts = (
        unique.group_by(pl.col("chrom"), pl.col("pos"), written_ref.alias("_ref"), pl.col("alts"))
        .agg(pl.len().alias("rows"))
        .filter(pl.col("rows") > 1)
    )
    counts["conflict_sites"] += conflicts.height
    counts["conflict_rows"] += int(conflicts["rows"].sum()) if conflicts.height else 0
    return unique


def _extra_agreed(schema: pl.Schema, subset: list[str]) -> list[pl.Expr]:
    """`extra` with each field null on every row of a group of duplicates (rows equal on `subset`) whose
    rows disagree on it (a null against a value is a disagreement, as in `rejoin_split`), and `_disagree`,
    true on a row that lost a value so."""
    fields = {field.name: pl.col(EXTRA).struct.field(field.name) for field in schema[EXTRA].fields}
    disagree = {name: value.n_unique().over(subset) > 1 for name, value in fields.items()}
    withheld = {name: pl.when(disagree[name]).then(None).otherwise(value) for name, value in fields.items()}
    return [*extra_rebuilt(schema, withheld), pl.any_horizontal(list(disagree.values())).alias("_disagree")]


_SYMBOLIC = r"^<|\[|\]"
"""A symbolic allele (`<DEL>`, `<*>`) or a breakend."""

UNSPECIFIED = "<*>"
"""VCF 4.5's unspecified allele (`<NON_REF>` is loaded as it)."""


def _slots(ploidy: int) -> list[pl.Expr]:
    return [pl.col("gt").list.get(slot, null_on_oob=True) for slot in range(ploidy)]


def _per_slot(values: list[pl.Expr]) -> pl.Expr:
    """A list of one value per GT slot, as long as the row's own `gt`; null where `gt` is null."""
    return pl.when(pl.col("gt").is_not_null()).then(pl.concat_list(values).list.head(pl.col("gt").list.len()))


def _split(rows: pl.DataFrame, counts: Counter[str], declarations: tuple[ExtraDeclaration, ...] = ()) -> pl.DataFrame:
    """Every multi-allelic row as one row per ALT; rows that are biallelic, or cannot be split, as they are.

    A kept `extra` list (keep_fields) follows its declaration (`declarations`, SCHEMA.md Decision 9 B): a
    per-ALT list (Number A) gives each row its ALT's value, a per-allele one (R) REF's and its ALT's, a
    fixed count stands as a scalar does, and any other list (G, `.`, undeclared) is withheld, as GP is."""
    multi = (pl.col("alts").list.len() >= 2).fill_null(False)
    # `<*>` (DeepVariant's non-reference allele beside the ALTs of a variant record) names no allele:
    # it gets no row of its own. Any other symbolic allele keeps its site as written.
    symbolic = pl.col("alts").list.eval(pl.element().str.contains(_SYMBOLIC) & (pl.element() != UNSPECIFIED)).list.any()
    star = pl.col("alts").list.contains(UNSPECIFIED)
    # A genotype calling `<*>` says a haplotype carries some other allele, which no split row can hold.
    # Guarded: over zero rows, or a contig whose every `gt` is null, `list.gather` makes a list of a Null
    # inner type, on which `list.contains` raises (records without GT failed normalize), in a select and
    # in a filter predicate alike.
    called = pl.when(pl.col("gt").is_not_null()).then(pl.concat_list(pl.lit(""), pl.col("alts")).list.gather(pl.col("gt"), null_on_oob=True))
    star_called = called.list.contains(UNSPECIFIED).fill_null(False)
    unindexed = pl.col("gt").is_null() & pl.col("gt_alleles").is_not_null()
    n_symbolic, n_star_called, n_unindexed = rows.select(
        (multi & symbolic).sum().alias("a"),
        (multi & ~symbolic & star_called).sum().alias("b"),
        (multi & ~symbolic & ~star_called & unindexed).sum().alias("c"),
    ).row(0)
    counts["unsplit_symbolic"] += n_symbolic
    counts["unsplit_star_called"] += n_star_called
    counts["unsplit_unindexed"] += n_unindexed
    target = multi & ~symbolic & ~star_called & ~unindexed
    work = rows.filter(target)
    if work.is_empty():
        return rows
    n = pl.col("alts").list.len().cast(pl.Int64)
    concrete = n - pl.col("alts").list.eval(pl.element() == UNSPECIFIED).list.sum().cast(pl.Int64)
    counts["star_sites"] += work.filter(star).height
    k = pl.col("_k")
    ploidy = work.select(pl.col("gt").list.len().max()).item() or 0
    slots = _slots(ploidy)
    # `_k` indexes the parent's ALTs, so the vector slices below read the parent's own order and length.
    pieces = (
        work.with_columns(pl.int_ranges(1, n + 1, dtype=pl.Int64).alias("_k"), concrete.alias("_concrete"), n.alias("_n"))
        .explode("_k", empty_as_null=False)
        .filter(pl.col("alts").list.get(k - 1) != UNSPECIFIED)
    )
    counts["split_sites"] += work.filter(concrete >= 2).height
    counts["split_rows"] += pieces.filter(pl.col("_concrete") >= 2).height
    alt = pl.col("alts").list.get(k - 1)
    other_alt = pl.any_horizontal([(g.is_not_null() & (g != 0) & (g != k)).fill_null(False) for g in slots]) if slots else pl.lit(False)
    # An anchored insertion point's vectors are indexed over its anchored alleles, REF the anchor base:
    # its source REF is the empty allele.
    indexed_ref = pl.when(pl.col("source_ref") == EMPTY_ALLELE).then(pl.col("ref")).otherwise(pl.col("source_ref"))
    indexable = (pl.col("source_alleles") == pl.concat_list(indexed_ref, pl.col("alts"))).fill_null(False)
    pieces = pieces.with_columns(other_alt.alias("_other"), indexable.alias("_indexable"))

    def pair(name: str) -> pl.Expr:
        column = pl.col(name)
        return pl.when(column.list.len() == n + 1).then(pl.concat_list(column.list.get(0), column.list.get(k)))

    het = k * (k + 1) // 2
    gl = pl.col("gl")
    usable = pl.col("_indexable") & ~pl.col("_other")
    sliced_gl = (
        pl.when(usable & (pl.col("gt").list.len() == 1) & (gl.list.len() == n + 1))
        .then(pl.concat_list(gl.list.get(0), gl.list.get(k)))
        .when(usable & (pl.col("gt").list.len() == 2) & (gl.list.len() == (n + 1) * (n + 2) // 2))
        .then(pl.concat_list(gl.list.get(0), gl.list.get(het), gl.list.get(het + k)))
    )
    ref = pl.coalesce(pl.col("ref"), pl.col("source_ref"))
    gt = _per_slot([pl.when(g == 0).then(0).when(g == k).then(1).cast(pl.UInt8) for g in slots]) if slots else pl.col("gt")
    gt_alleles = (
        _per_slot([pl.when((g == 0) | (g == k)).then(pl.col("gt_alleles").list.get(s, null_on_oob=True)) for s, g in enumerate(slots)])
        if slots
        else pl.col("gt_alleles")
    )
    # A haplotype quality speaks for the allele in its GT slot: it goes where that slot is nulled, and
    # a row left with no score has none, as the loaders write it.
    hq = pl.col("hq")
    if slots:
        slot_hq = _per_slot([pl.when((g == 0) | (g == k)).then(hq.list.get(s, null_on_oob=True)) for s, g in enumerate(slots)])
        hq = pl.when(hq.is_not_null() & slot_hq.list.drop_nulls().list.len().gt(0)).then(slot_hq)
    pieces = pieces.with_columns(
        pl.concat_list(alt).alias("alts"),
        (pl.col("pos").cast(pl.Int64) + ref.str.len_chars().cast(pl.Int64) - 1).cast(pl.UInt32).alias("end_pos"),
        gt.alias("gt"),
        gt_alleles.alias("gt_alleles"),
        hq.alias("hq"),
        pair("vrs_allele_ids").alias("vrs_allele_ids"),
        pair("vrs_errors").alias("vrs_errors"),
        pl.when(pl.col("_indexable")).then(pair("ad")).alias("ad"),
        # The SV columns that are per ALT follow their ALT: two interval values each, one copy number.
        # Read with `list.get`, never `list.slice` at a column offset: inside `when/then` on a frame of
        # one row (a contig's one `X,<*>` site), polars 1.44 takes that offset for a scalar after the
        # false predicate has nulled it, and raises "could not extract number from any-value of dtype: 'Null'".
        *[
            pl.when(pl.col(name).list.len() == 2 * n)
            .then(pl.concat_list(pl.col(name).list.get(2 * (k - 1)), pl.col(name).list.get(2 * k - 1)))
            .alias(name)
            for name in ("cipos", "ciend")
        ],
        pl.when(pl.col("alt_copy_numbers").list.len() == n).then(pl.concat_list(pl.col("alt_copy_numbers").list.get(k - 1))).alias("alt_copy_numbers"),
        pl.when(pl.col("sv_claim").list.len() == n).then(pl.concat_list(pl.col("sv_claim").list.get(k - 1))).alias("sv_claim"),
        # A row whose own ALT states no length holds none, as the loader leaves it (`svlen` null, not `[null]`).
        pl.when((pl.col("svlen").list.len() == n) & pl.col("svlen").list.get(k - 1, null_on_oob=True).is_not_null())
        .then(pl.concat_list(pl.col("svlen").list.get(k - 1, null_on_oob=True)))
        .alias("svlen"),
        sliced_gl.alias("gl"),
        pl.lit(None, dtype=CALLS["gp"]).alias("gp"),
        pl.lit(None, dtype=CALLS["dosage"]).alias("dosage"),
        # A site's imputation r² is the site's, not one ALT's: withheld with its dosage.
        pl.lit(None, dtype=CALLS["imputation_r2"]).alias("imputation_r2"),
        pl.lit(None, dtype=CALLS["imputation_empirical_r2"]).alias("imputation_empirical_r2"),
        pl.lit(None, dtype=CALLS["source_gt"]).alias("source_gt"),
        # One row of a site that had two or more ALTs; a site left with one beside `<*>` is an
        # ordinary biallelic row, with nothing for rejoin_split to join.
        pl.when(pl.col("_concrete") >= 2).then(pl.lit(SplitSignal.MARKER.value, dtype=CALLS["split_signal"])).alias("split_signal"),
        pl.col("gl").is_not_null().alias("_had_gl"),
        (pl.col("gl").is_not_null() | pl.col("ad").is_not_null()).alias("_had_vector"),
        pl.col("gp").is_not_null().alias("_had_gp"),
    )
    pieces = pieces.with_columns(
        pl.when(pl.col("ad").is_not_null() | pl.col("gl").is_not_null())
        .then(pl.concat_list(pl.col("source_alleles").list.get(0), pl.col("alts").list.first()))
        .alias("source_alleles")
    )
    tallies = pieces.select(
        (pl.col("_indexable") & pl.col("_had_gl") & pl.col("_other")).sum().alias("a"),
        (pl.col("_indexable") & pl.col("_had_gl") & ~pl.col("_other") & pl.col("gl").is_null()).sum().alias("b"),
        (~pl.col("_indexable") & pl.col("_had_vector")).sum().alias("c"),
        pl.col("_had_gp").sum().alias("d"),
    ).row(0)
    for key, value in zip(("gl_other_alt", "gl_unsliceable", "vectors_unindexed", "gp_withheld"), tallies):
        counts[key] += value
    # A kept list (keep_fields) over the parent's alleles follows its allele where its declaration says it
    # runs over them (A, R) and holds one value each; one that may run over them otherwise is withheld, as GP is.
    per_allele, fit = _split_per_allele(pieces.schema, declarations)
    counts["extra_lists_withheld"] += pieces.select(extra_lists_held(pieces.schema, declarations).sum()).item()
    counts["extra_lists_unfit"] += pieces.select(pl.any_horizontal(pl.lit(False), *[~ok for ok in fit]).sum()).item()
    withheld = {name: pl.lit(None) for name in extra_list_fields(pieces.schema, declarations)}
    pieces = pieces.with_columns(extra_rebuilt(pieces.schema, {**withheld, **per_allele}))
    return pl.concat([rows.filter(~target), pieces.select(calls_columns(pieces))], how="vertical")


def _split_per_allele(schema: pl.Schema, declarations: tuple[ExtraDeclaration, ...]) -> tuple[dict[str, pl.Expr], list[pl.Expr]]:
    """On a split row (`_k` its ALT's index among the parent's `_n` ALTs), each per-allele `extra` field
    (`extra_per_allele`) cut to the row's alleles: a Number A list to `[A[k-1]]`, a Number R list to
    `[R[0], R[k]]`; null where it does not hold the count its Number declares, and where every value cut
    is missing, as a source writing `.` reads. Also, per field, whether it fits (true where it is null),
    for the count of the lists withheld so. Read with `list.get` and `concat_list`, never `list.slice`
    at a column offset (polars 1.44's one-row case, CLAUDE.md §5)."""
    k, n = pl.col("_k"), pl.col("_n")
    fields: dict[str, pl.Expr] = {}
    fit: list[pl.Expr] = []
    for name, number in extra_per_allele(schema, declarations).items():
        value = pl.col(EXTRA).struct.field(name)
        fits = value.list.len() == (n if number == "A" else n + 1)
        cut = pl.concat_list(value.list.get(k - 1, null_on_oob=True)) if number == "A" else pl.concat_list(value.list.get(0, null_on_oob=True), value.list.get(k, null_on_oob=True))
        fields[name] = pl.when(fits & (cut.list.drop_nulls().list.len() > 0)).then(cut)
        fit.append(fits.fill_null(True) | value.is_null())
    return fields, fit


def _align(
    rows: pl.DataFrame, store: ReferenceStore, contig: Contig | None, counts: Counter[str], rereads: bool = False, from_file: bool = False
) -> pl.DataFrame:
    """Every biallelic sequence row whose REF was read from the collection and not contradicted,
    left-aligned and trimmed; the rest as they are, counted by why they were not aligned.

    A row qualifies when `ref_check = match`; when the facet's relation read every row's REF from
    its own collection (`rereads`: a lifted facet, whose `ref_check` is null because it compared the
    source's REF on the source assembly); or, in a facet read from a file (`from_file`), when it has
    `ref` and no `source_ref`: `resolve_ref` read that REF with nothing from the source to check it
    against (an array row, a split Living DNA genotype)."""
    alt = pl.col("alts").list.first()
    written = pl.coalesce(pl.col("ref"), pl.col("source_ref"))
    # The empty ALT (F12's `-`, CGI's unpadded deletions) deletes the REF bases at POS. It is anchored on
    # the base before by the same loop that left-aligns any deletion, once REF has been shown to match.
    empty_alt = ((pl.col("alts").list.len() == 1) & (alt == EMPTY_ALLELE) & (written.str.len_chars() > 0)).fill_null(False)
    shape = (
        (pl.col("alts").list.len() == 1)
        & (
            (alt.str.to_uppercase().str.contains(r"^[ACGTN]+$") & ((written.str.len_chars() > 1) | (alt.str.len_chars() > 1)))
            | empty_alt
        )
    ).fill_null(False)
    # No source REF base to check: an array row, a Genos row, or an insertion point (`source_ref` the
    # empty allele) whose anchor `resolve_ref` read.
    no_source_base = pl.col("source_ref").is_null() | (pl.col("source_ref") == EMPTY_ALLELE)
    unchecked_read = no_source_base & pl.col("ref_check").is_null() & pl.lit(from_file)
    read = pl.col("ref").is_not_null() & ((pl.col("ref_check") == RefCheck.MATCH.value).fill_null(False) | pl.lit(rereads) | unchecked_read)
    reason = (
        pl.when(~read)
        .then(pl.col("ref_check").cast(pl.String).fill_null("unchecked"))
        .when(pl.col("gt").is_null() & pl.col("gt_alleles").is_not_null())
        .then(pl.lit("unindexed"))
        .when((pl.col("gt").list.max() > 1).fill_null(False))
        .then(pl.lit("index_past_alts"))
    )
    # An ALT that is neither bases, the empty allele, `*`, symbolic nor a breakend is not a VCF allele;
    # it cannot be aligned, and is counted rather than passed over in silence.
    not_an_allele = ((pl.col("alts").list.len() == 1) & ~alt.str.to_uppercase().str.contains(r"^([ACGTN]*|\*)$") & ~alt.str.contains(_SYMBOLIC)).fill_null(False)
    rows = rows.with_row_index("_row").with_columns(
        pl.when(shape).then(reason).when(not_an_allele).then(pl.lit("not_an_allele")).alias("_reason"), shape.alias("_shape")
    )
    for name, count in rows.filter(pl.col("_reason").is_not_null()).group_by("_reason").len().iter_rows():
        counts[f"unaligned_{name}"] += count
    candidates = rows.filter(pl.col("_shape") & pl.col("_reason").is_null()).select(
        "_row", "pos", "ref", alt.str.to_uppercase().alias("_alt")
    )
    rows = rows.drop("_reason", "_shape")
    if candidates.is_empty():
        return rows.drop("_row")
    if contig is None:
        # REF matched, so the contig was read once; a collection naming it twice is not read again.
        counts["unaligned_contig"] += candidates.height
        return rows.drop("_row")

    changed: dict[str, list] = {"_row": [], "_pos": [], "_ref": [], "_alt": []}
    pending = list(candidates.iter_rows())
    first_base: list[tuple[int, int, str, str]] = []
    width = _FIRST_WINDOW
    while pending:
        windows = _windows(store, contig, [(pos, width) for _, pos, _, _ in pending])
        retry = []
        for (index, pos, ref, alt_text), (window, start) in zip(pending, windows):
            result = _left_align(pos, ref, alt_text, window, start)
            if result is None:
                if start == 1:
                    # The window already reaches the contig's first base: an allele empty at POS 1 (an
                    # unanchored deletion there) has no base before it, and VCF anchors it on the base after.
                    first_base.append((index, pos, ref, alt_text))
                else:
                    retry.append((index, pos, ref, alt_text))
                continue
            new_pos, new_ref, new_alt, at_start = result
            counts["aligned_at_start"] += at_start
            counts["empty_anchored"] += alt_text == EMPTY_ALLELE
            if (new_pos, new_ref, new_alt) != (pos, ref, alt_text):
                for key, value in zip(changed, (index, new_pos, new_ref, new_alt)):
                    changed[key].append(value)
        pending = retry
        width *= _WINDOW_GROWTH
    for index, pos, ref, alt_text in first_base:
        anchored = _anchor_after(store, contig, ref, alt_text)
        if anchored is None:
            counts["unaligned_no_anchor"] += 1
            continue
        counts["empty_anchored"] += alt_text == EMPTY_ALLELE
        counts["anchored_after"] += 1
        for key, value in zip(changed, (index, pos, *anchored)):
            changed[key].append(value)
    if not changed["_row"]:
        return rows.drop("_row")
    moved = pl.DataFrame(changed, schema={"_row": pl.UInt32, "_pos": pl.UInt32, "_ref": pl.String, "_alt": pl.String})
    return _moved(rows.join(moved, on="_row", how="left", maintain_order="left"), counts).drop("_row")


def _windows(store: ReferenceStore, contig: Contig, requests: list[tuple[int, int]]) -> list[tuple[str, int]]:
    """For each `(pos, width)`: up to `width` reference bases ending just before 1-based `pos`, and the
    1-based position of the window's first base. A window at the contig's start is empty."""
    starts = [max(1, pos - width) for pos, width in requests]
    # 1-based [start, pos - 1] is 0-based half-open [start - 1, pos - 1).
    ranges = [(start - 1, pos - 1) for start, (pos, _) in zip(starts, requests)]
    reads = [index for index, (begin, end) in enumerate(ranges) if end > begin]
    bases = store.fetch(contig, [ranges[index] for index in reads])
    windows = [""] * len(requests)
    for index, text in zip(reads, bases):
        windows[index] = text
    return list(zip(windows, starts))


def _anchor_after(store: ReferenceStore, contig: Contig, ref: str, alt: str) -> tuple[str, str] | None:
    """`(REF, ALT)` of an indel at position 1 with an empty allele, anchored on the base after its REF
    span, as VCF writes an event at a contig's first base; None when the span reaches the contig's end."""
    if len(ref) >= contig.length:
        return None
    # 1-based base len(ref) + 1 is 0-based [len(ref), len(ref) + 1).
    after = store.fetch(contig, [(len(ref), len(ref) + 1)])[0]
    return ref + after, alt + after


def _left_align(pos: int, ref: str, alt: str, window: str, start: int) -> tuple[int, str, str, bool] | None:
    """`(pos, REF, ALT, reached the contig start)` left-aligned and trimmed, or None when the reference
    `window` (bases at 1-based `start` .. `pos - 1`) ran out before the allele stopped moving.

    At the contig's start an allele that would run empty keeps its last base instead, so a deletion
    at position 1 stays anchored on the base after it, as VCF allows.
    """
    r, a, p = ref, alt, pos
    at_start = False
    while True:
        changed = False
        if r and a and r[-1] == a[-1]:
            if (len(r) == 1 or len(a) == 1) and p == 1:
                at_start = True
            else:
                r, a = r[:-1], a[:-1]
                changed = True
        if not r or not a:
            if p - 1 < start:
                return None
            base = window[p - 1 - start]
            r, a, p = base + r, base + a, p - 1
            changed = True
        if not changed:
            break
    while len(r) >= 2 and len(a) >= 2 and r[0] == a[0]:
        r, a, p = r[1:], a[1:], p + 1
    return p, r, a, at_start


def _moved(rows: pl.DataFrame, counts: Counter[str]) -> pl.DataFrame:
    """Rows with a new position or spelling (`_pos`, `_ref`, `_alt`) rewritten to it, positional columns
    cleared; the vectors follow when they were indexed over the row's own two alleles."""
    hit = pl.col("_pos").is_not_null()
    follow = (
        pl.col("source_alleles").list.eval(pl.element().str.to_uppercase())
        == pl.concat_list(pl.col("ref"), pl.col("alts").list.first().str.to_uppercase())
    ).fill_null(False)
    rows = rows.with_columns(follow.alias("_follow"))
    moved, trimmed, unindexed = rows.select(
        (hit & (pl.col("_pos") != pl.col("pos"))).sum().alias("a"),
        (hit & (pl.col("_pos") == pl.col("pos"))).sum().alias("b"),
        (hit & pl.col("source_alleles").is_not_null() & ~pl.col("_follow")).sum().alias("c"),
    ).row(0)
    counts["aligned_moved"] += moved
    counts["aligned_trimmed"] += trimmed
    counts["vectors_unindexed"] += unindexed
    ploidy = rows.filter(hit).select(pl.col("gt").list.len().max()).item() or 0
    slots = _slots(ploidy)
    gt_alleles = _per_slot([pl.when(g == 0).then(pl.col("_ref")).when(g == 1).then(pl.col("_alt")) for g in slots]) if slots else pl.col("gt_alleles")
    drop_vectors = hit & ~pl.col("_follow")
    return rows.with_columns(
        pl.when(hit).then(pl.col("_pos")).otherwise(pl.col("pos")).alias("pos"),
        pl.when(hit)
        .then((pl.col("_pos").cast(pl.Int64) + pl.col("_ref").str.len_chars().cast(pl.Int64) - 1).cast(pl.UInt32))
        .otherwise(pl.col("end_pos"))
        .alias("end_pos"),
        pl.when(hit).then(pl.col("_ref")).otherwise(pl.col("ref")).alias("ref"),
        pl.when(hit).then(pl.concat_list(pl.col("_alt"))).otherwise(pl.col("alts")).alias("alts"),
        pl.when(hit).then(gt_alleles).otherwise(pl.col("gt_alleles")).alias("gt_alleles"),
        pl.when(hit & pl.col("_follow"))
        .then(pl.concat_list(pl.col("_ref"), pl.col("_alt")))
        .when(hit)
        .then(None)
        .otherwise(pl.col("source_alleles"))
        .alias("source_alleles"),
        *[pl.when(drop_vectors).then(None).otherwise(pl.col(name)).alias(name) for name in ("gl", "gp", "ad")],
        *[pl.when(hit).then(None).otherwise(pl.col(name)).alias(name) for name in _POSITIONAL],
    ).drop("_pos", "_ref", "_alt", "_follow")


def _warnings(counts: Counter[str]) -> list[str]:
    lines = []
    if counts["split_sites"]:
        lines.append(
            f"{counts['split_sites']} multi-allelic site(s) split into {counts['split_rows']} row(s), one per ALT; "
            "a GT slot holding another ALT is written `.`, its haplotype quality with it, and each row carries "
            "split_signal = marker"
        )
    if counts["star_sites"]:
        lines.append(
            f"{counts['star_sites']} site(s) held `<*>` beside their ALTs: `<*>` dropped, it names no allele; a site "
            "left with one ALT is an ordinary biallelic row, not flagged as split"
        )
    if counts["gp_withheld"]:
        lines.append(f"{counts['gp_withheld']} split row(s): GP withheld (a posterior over part of the genotypes is not one)")
    if counts["extra_lists_withheld"]:
        lines.append(extra_withheld_warning(counts["extra_lists_withheld"], "a split row holds one ALT of its site"))
    if counts["extra_lists_unfit"]:
        lines.append(extra_unfit_warning(counts["extra_lists_unfit"], "a split row holds one ALT of its site"))
    if counts["gl_other_alt"]:
        lines.append(
            f"{counts['gl_other_alt']} split row(s): GL withheld, since the genotype holds another ALT and the slice "
            "would leave out the genotype the caller chose"
        )
    if counts["gl_unsliceable"]:
        lines.append(f"{counts['gl_unsliceable']} split row(s): GL withheld (not haploid or diploid, or not one value per genotype)")
    if counts["vectors_unindexed"]:
        lines.append(f"{counts['vectors_unindexed']} row(s): AD/GL/GP withheld, indexed over another allele list than the row's")
    moved, trimmed = counts["aligned_moved"], counts["aligned_trimmed"]
    if moved or trimmed:
        lines.append(f"{moved} row(s) left-aligned to another position and {trimmed} trimmed in place, against the reference")
    if counts["empty_anchored"]:
        lines.append(
            f'{counts["empty_anchored"]} deletion(s) written without their anchor base (the empty ALT "": an ALT `-`, F12, '
            "CGI's unpadded deletions, Genos's `-`) anchored on the base before (after, at a contig's first base), as VCF writes them"
        )
    if counts["anchored_after"]:
        lines.append(
            f"{counts['anchored_after']} deletion(s) at a contig's first base anchored on the base after their REF span, "
            "as VCF writes an event with no base before it"
        )
    if counts["aligned_at_start"]:
        lines.append(f"{counts['aligned_at_start']} row(s) reached their contig's start and stay anchored on the base after")
    reasons = {
        "unaligned_not_run": "REF not compared with the reference (ref_check not_run)",
        "unaligned_mismatch": "REF differs from the reference (ref_check mismatch)",
        "unaligned_unstated": "the source REF states no base (ref_check unstated)",
        "unaligned_unchecked": "no source REF was checked",
        "unaligned_no_ref": "no REF at all",
        "unaligned_unindexed": "a genotype that is not indexed",
        "unaligned_index_past_alts": "a genotype index past the row's ALTs",
        "unaligned_contig": "a contig the collection names twice",
        "unaligned_no_anchor": "a deletion without its anchor base covering its whole contig, with no base before or after it to anchor on (F12)",
        "unaligned_not_an_allele": "an ALT that is not a VCF allele",
    }
    for key, reason in reasons.items():
        if counts[key]:
            lines.append(f"{counts[key]} row(s) not left-aligned or trimmed: {reason}")
    if counts["unsplit_symbolic"]:
        lines.append(f"{counts['unsplit_symbolic']} multi-allelic row(s) left as written: a symbolic allele (`<DEL>`, a breakend)")
    if counts["unsplit_star_called"]:
        lines.append(
            f"{counts['unsplit_star_called']} multi-allelic row(s) left as written: the genotype calls `<*>`, which no "
            "split row could hold"
        )
    if counts["unsplit_unindexed"]:
        lines.append(f"{counts['unsplit_unindexed']} multi-allelic row(s) left as written: a genotype that is not indexed")
    if counts["flagged"]:
        lines.append(
            f"{counts['flagged']} row(s) flagged as one record of a pre-split site (RM270) left as written; "
            "run rejoin_split before resolve_ref and normalize"
        )
    if counts["duplicates"]:
        lines.append(f"{counts['duplicates']} exact duplicate row(s) dropped")
    if counts["extra_duplicates_disagree"]:
        lines.append(
            f"{counts['extra_duplicates_disagree']} row(s) kept of duplicates that disagree on kept value(s) in extra "
            "(keep_fields): those values withheld"
        )
    if counts["conflict_sites"]:
        lines.append(
            f"{counts['conflict_rows']} row(s) at {counts['conflict_sites']} position(s) state the same allele and differ "
            "otherwise; all kept, none chosen"
        )
    return lines
