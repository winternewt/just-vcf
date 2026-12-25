"""Re-join the rows a pre-split VCF wrote one per ALT into one site each (RM270, docs/SCHEMA.md).

The result is a derived facet (charter 5): the parent is never changed. Only rows the loader flagged
in `split_signal` take part, grouped by position. A group is joined from its rows alone, as
`bcftools norm -m+` does: no reference sequence and no reads. What split rows cannot give back (the
likelihood vectors over the whole allele list) is withheld, since rebuilding it would mean calling
genotypes again.
"""

import hashlib
import json
from collections import Counter
from itertools import groupby
from pathlib import Path

import polars as pl

from just_vcf import cache, phase_quality
from just_vcf.links import SPLIT_REJOINED, derived_links
from just_vcf.loading import SPILL_ROW_GROUP, Loaded, cache_dir, canonical_parts
from just_vcf.schema import (
    CALLS,
    EXTRA,
    SCHEMA_VERSION,
    EvidenceBasis,
    RefCheck,
    calls_schema,
    extra_list_fields,
    extra_per_allele,
    extra_withheld_warning,
    unstated_sequence_alt,
)

REJOIN_VERSION = 10
"""Part of the derived `facet_id`: bumped whenever the join rule changes what it emits (2: the SV
columns kept, RM282; 3: schema 0.0.15's `phase_set_ordinals` and `phase_set_qualities` kept where
the split rows agree; 4: schema 0.0.19's `hq` kept where they agree; 5: `hq` joined per GT slot, so
the rows `normalize` splits, which keep a score only on their own slots, give it back; 6: a group
with a sequence ALT spelled against a source REF of only `N`, `ref_check = unstated`, kept as written;
7: schema 0.0.24's per-ALT `sv_claim` joined in `alts` order; 8: schema 0.0.25's per-ALT `svlen`
joined in `alts` order, a row stating none read as a null per ALT; 9: schema 0.0.29's `phase_quality` kept
where the split rows agree, null after a joined site that lost its phase; 10: a site whose rows name different phase sets, or differ on
which slots are phased, withholds its phase, where it read as phased in the chromosome's implicit set).
How `rejoin_split` carries `calls.extra` (keep_fields) is no bump: `keep_fields` does not enter
`facet_id`, so neither does what a step does with it (RM312's per-allele lists changed it without one);
the spill's key covers it instead (its key is the result's bytes)."""

RELATION = SPLIT_REJOINED
"""The derived facet's `relation`."""

_KEPT_WHEN_EQUAL = ("dp", "qual", "sv_type", "copy_number")
"""Columns a joined row keeps only when every row of its group agrees; otherwise null (not known)."""

_NAMES_THE_SET = ("phased", "phase_sets", "phase_set_kinds")
_ABOUT_THE_SET = ("phase_set_ordinals", "phase_set_qualities", "phase_quality")
"""The phase columns, which `_phase` joins together: alone, a null `phase_sets` beside a kept `phase_set_kinds` would
say the chromosome's implicit set, not "not known"."""

_PER_ALT = {"cipos": 2, "ciend": 2, "alt_copy_numbers": 1, "sv_claim": 1}
"""Columns holding this many values per ALT: a joined row concatenates them in its `alts` order."""

_UNSTATED = "_unstated"
_UNSTATED_REASON = "a source REF of only N, which states no base (ref_check unstated)"
"""Why a group with a row whose sequence ALT was spelled against an `N` (`schema.unstated_sequence_alt`)
stays as written."""


def rejoin_split(loaded: Loaded) -> Loaded:
    """A derived facet in which each position's split-flagged rows are one site again.

    Per position, the rows with a `split_signal` are joined when they can be read as one site:
    REF is the longest `source_ref` (the others must be prefixes of it, and each ALT is extended by the
    REF bases it lacks); `alts` are the distinct extended alleles, sorted; each GT slot takes the one
    allele the rows place there, `0` when none places an ALT and a row says `0`, and null when every row
    is null there. A group that cannot be read so (two different ALTs in one slot, rows of different
    ploidy, a symbolic allele, REFs that disagree, a sequence ALT spelled against a source REF of only
    `N` on a facet whose REF was read) keeps its rows as written, counted in the warnings.
    """
    cache.sweep_stale(cache.REJOIN_SPILL, _VERSIONS)
    parent = loaded.facets.collect()
    if parent.height != 1:
        raise ValueError(f"rejoin_split takes one facet; this Loaded has {parent.height}")
    facet = parent.row(0, named=True)
    facet_id = _derived_id(facet["facet_id"])

    calls = phase_quality.marked_lazily(loaded.calls)
    flagged = calls.filter(pl.col("split_signal").is_not_null()).collect()
    schema = calls_schema(loaded.calls.collect_schema())
    marks = {name: phase_quality.MARKS[name] for name in phase_quality.marks_in(flagged.columns)}
    lists = frozenset(extra_list_fields(schema, loaded.extra_declarations))
    per_allele = extra_per_allele(schema, loaded.extra_declarations)
    withheld: Counter[str] = Counter()
    joined: list[dict] = []
    kept: list[dict] = []
    unjoined: Counter[str] = Counter()
    # Plain rows grouped in Python: a DataFrame per group costs far more than the join itself.
    ordered = flagged.with_columns(unstated_sequence_alt().alias(_UNSTATED)).sort("chrom", "pos")
    for _, group in groupby(ordered.iter_rows(named=True), key=lambda row: (row["chrom"], row["pos"])):
        rows = list(group)
        # A row whose sequence ALT was spelled against a source REF of only `N` (F23): joined, it would
        # carry `ref_check = not_run`, which every reader reads as written, and `resolve_ref` refuses a
        # facet already read, so nothing could mark it `unstated` again.
        spelled_against_n = [row.pop(_UNSTATED) for row in rows]
        result = _UNSTATED_REASON if any(spelled_against_n) else _join(rows)
        if isinstance(result, str):
            unjoined[result] += 1
            kept += rows
        else:
            if EXTRA in schema:
                result[EXTRA] = _joined_extra(rows, result, lists, per_allele, withheld)
            # The group is one place already (`phase_quality.marked`): the joined row is that place.
            result |= {name: rows[0][name] for name in marks}
            joined.append(result)

    warnings = []
    if joined:
        warnings.append(f"{len(joined)} split site(s) re-joined from {flagged.height - len(kept)} row(s)")
    warnings += [f"{count} split site(s) left as written: {reason}" for reason, count in sorted(unjoined.items())]
    if withheld["lists"]:
        warnings.append(extra_withheld_warning(withheld["lists"], "a re-joined site's rows each held their own ALT's"))
    if withheld["per_allele"]:
        warnings.append(
            f"{withheld['per_allele']} re-joined site(s) had kept per-allele list(s) in extra (keep_fields) withheld: a row "
            "does not give one value per ALT (Number=A), or REF's value and one per ALT (Number=R), or the rows disagree "
            "on REF's value or on an ALT they share"
        )
    if withheld["scalars"]:
        warnings.append(
            f"{withheld['scalars']} re-joined site(s) had kept value(s) in extra (keep_fields) withheld: its rows disagree on them"
        )

    if flagged.height:
        # Re-sorting the parent's lazy frame per contig would replay every contig's sort for each one.
        # The rows are spilled once instead, then written again in canonical order a part at a time, as
        # `load`'s spill is (F27), so the calls are one scan with no sort when they are read.
        rest = calls.filter(pl.col("split_signal").is_null())
        rebuilt = pl.DataFrame(kept + joined, schema=pl.Schema({**schema, **marks})).lazy()
        entry = cache_dir() / "frames" / f"{facet_id}-{SCHEMA_VERSION}"
        with cache.spilling(entry, cache.REJOIN_SPILL, _VERSIONS, cache.derived_origin(facet, facet_id), ("calls",)) as spill:
            staged = spill.stage / "calls.parquet"
            pl.concat([rest, rebuilt], how="vertical").with_columns(pl.lit(facet_id).alias("facet_id")).sink_parquet(
                staged, row_group_size=SPILL_ROW_GROUP
            )
            # Keyed by what it holds: the join is cheap next to the sink, so the result itself is the key.
            key = spill.key([staged], facet)
            done = spill.find(key)
            if done is None:
                parts = canonical_parts(staged, "calls")
                staged.unlink()
                settled: list[str] = []
                if marks:
                    # A part holds whole contigs, so whole PS sets, in the order the rows will stand in.
                    if lost := sum(_settle(part) for part in parts):
                        settled.append(phase_quality.lost_warning(lost, "a split site before it lost its phase when joined"))
                done = spill.commit(key, {"calls": parts}, warnings + settled)
        # Counted while the parts were written: a reused spill gives the count of the run that wrote it.
        warnings += [line for line in done.warnings if phase_quality.LOST in line]
        calls = pl.scan_parquet(done.files("calls"))
    else:
        calls = loaded.calls.with_columns(pl.lit(facet_id).alias("facet_id"))
    facets = parent.lazy().with_columns(
        pl.lit(facet_id).alias("facet_id"),
        pl.lit(facet["facet_id"]).alias("derived_from"),
        pl.lit(RELATION).alias("relation"),
    )
    return Loaded(
        facets=facets,
        calls=calls,
        blocks=loaded.blocks.with_columns(pl.lit(facet_id).alias("facet_id")),
        links=derived_links(loaded.links, facet["facet_id"], facet_id, RELATION, step="rejoin_split", step_version=str(REJOIN_VERSION)),
        warnings=loaded.warnings + tuple(warnings),
        schema_version=loaded.schema_version,
        extra_declarations=loaded.extra_declarations,
    )


def _settle(part: Path) -> int:
    """One spilled part rewritten with its phase qualities settled (`phase_quality.settled`); how many were nulled."""
    rows, lost = phase_quality.settled(pl.read_parquet(part))
    rows.write_parquet(part, row_group_size=SPILL_ROW_GROUP)
    return lost


REJOIN_LAYOUT = 1
"""How a rejoin spill's files hold the rows, a key in its manifest and in its generation's key: 1 is the
rows in canonical order, in parts of whole contigs (`loading.canonical_parts`), which the calls read as
they are (F27). A spill without the key held the rows unsorted in one file, sorted one contig at a time
on every read. Its generation key lacks the key, so no run of this version finds it. The sweep removes
such an entry once it is unused past the grace period, but only while its manifest still lacks the
key: a rejoin of this version into the same entry rewrites the manifest with the current versions, so
the old generation then stays beside the new one, costing disk only, until `clear_cache` removes the
entry. Not a `REJOIN_VERSION` bump: the rows are the same, and that
version is part of the derived `facet_id`, so bumping it would rename the facet and orphan every spill
made from it (resolve, normalize, VRS). Not `cache.SPILL_LAYOUT` either, which every other step's spill
carries too."""

_VERSIONS = {"SCHEMA_VERSION": SCHEMA_VERSION, "REJOIN_VERSION": REJOIN_VERSION, "SPILL_LAYOUT": cache.SPILL_LAYOUT, "REJOIN_LAYOUT": REJOIN_LAYOUT}
"""The version keys of a rejoin spill, in its cache manifest."""


def _derived_id(parent_id: str) -> str:
    key = json.dumps({"derived_from": parent_id, "operation": RELATION, "version": REJOIN_VERSION}, sort_keys=True)
    return hashlib.sha256(key.encode()).hexdigest()[:32]


def _join(rows: list[dict]) -> dict | str:
    """One joined row, or the reason the group stays as written."""
    if any(row["gt"] is None for row in rows):
        return "a row has no genotype"
    if any(row["source_ref"] is None for row in rows):
        return "a row has no source REF (normalize moved it)"
    if any(allele.startswith("<") or allele == "*" for row in rows for allele in row["alts"] or []):
        return "a symbolic allele"
    ref = max((row["source_ref"] for row in rows), key=len)
    if any(not ref.startswith(row["source_ref"]) for row in rows):
        return "REFs that are not prefixes of one another"
    if len({len(row["gt"]) for row in rows}) > 1:
        return "rows of different ploidy"
    extended = [[allele + ref[len(row["source_ref"]):] for allele in row["alts"] or []] for row in rows]
    alts = sorted({allele for row_alts in extended for allele in row_alts})

    gt: list[int | None] = []
    for slot in range(len(rows[0]["gt"])):
        placed = set()
        for row, row_alts in zip(rows, extended):
            index = row["gt"][slot]
            if index is not None and index > 0:
                if index > len(row_alts):
                    return "a genotype index past the row's ALTs"
                placed.add(row_alts[index - 1])
        if len(placed) > 1:
            return "two ALTs in one genotype slot"
        if placed:
            gt.append(alts.index(placed.pop()) + 1)
        elif any(row["gt"][slot] == 0 for row in rows):
            gt.append(0)
        else:
            gt.append(None)

    alleles = [ref, *alts]
    first = rows[0]  # every row of a group shares chrom and pos
    joined = {name: None for name in CALLS.names()}
    joined.update(
        chrom=first["chrom"],
        pos=first["pos"],
        end_pos=first["pos"] + len(ref) - 1,
        ids=sorted({value for row in rows for value in row["ids"] or []}) or None,
        source_ref=ref,
        # Every row of the group has a source REF (checked above): the joined alleles are the source's.
        source_ref_read=True,
        ref_check=RefCheck.NOT_RUN.value,
        alts=alts,
        gt=gt,
        gt_alleles=[None if index is None else alleles[index] for index in gt],
        evidence_basis=EvidenceBasis.ASSAY.value,
        filters=_filters(row["filters"] for row in rows),
        sample_filters=_filters(row["sample_filters"] for row in rows),
    )
    for name in _KEPT_WHEN_EQUAL:
        values = [row[name] for row in rows]
        joined[name] = values[0] if all(value == values[0] for value in values) else None
    joined.update(_phase(rows))
    joined["hq"] = _per_slot_hq(rows, gt)
    for name, width in _PER_ALT.items():
        joined[name] = _per_alt(rows, extended, alts, name, width)
    # `svlen` is null on a row whose ALT states no length (a sequence allele, VCF 4.5's `.`), which is
    # a value per ALT, not a list left unstated: that ALT's element is null, the list null if all are.
    stated = [row if row["svlen"] is not None else {**row, "svlen": [None] * len(row_alts or ())} for row, row_alts in zip(rows, extended)]
    svlen = _per_alt(stated, extended, alts, "svlen", 1)
    joined["svlen"] = svlen if svlen is not None and any(value is not None for value in svlen) else None
    return joined


def _phase(rows: list[dict]) -> dict:
    """The joined row's phase columns. Rows that name one set (`_NAMES_THE_SET` alike) give it, with what they agree
    on about it. Rows that do not leave the set unknown, and the phase is withheld as the VCF loader withholds one
    whose PS it cannot read: `phased` null on each slot a row says is phased, false where every row says not, and
    no set, so the row is never read as one in its chromosome's implicit set."""

    def agreed(name: str) -> object | None:
        return rows[0][name] if all(row[name] == rows[0][name] for row in rows) else None

    if all(row[name] == rows[0][name] for row in rows for name in _NAMES_THE_SET):
        return {name: agreed(name) for name in (*_NAMES_THE_SET, *_ABOUT_THE_SET)}
    flags = zip(*(row["phased"] or [None] * len(row["gt"]) for row in rows))
    return {**dict.fromkeys((*_NAMES_THE_SET, *_ABOUT_THE_SET)), "phased": [False if set(slot) == {False} else None for slot in flags]}


def _joined_extra(rows: list[dict], joined: dict, lists: frozenset[str], per_allele: dict[str, str], withheld: Counter[str]) -> dict:
    """A joined row's `extra` (keep_fields), field by field as its declaration reads (SCHEMA.md Decision 9
    B): a per-ALT list (`per_allele`, Number A) joined in the joined row's `alts` order, each row giving
    its own ALT's value, as `alt_copy_numbers` is (`_per_alt`); a per-allele list (R) the same after REF's
    value, which every row must give alike; a scalar or a fixed count kept where every row agrees (an INFO
    value each split row repeats), else null; any other list (`lists`: G, `.`, undeclared) null, since it
    cannot be told to follow each row's ALT. `withheld` counts the sites that lost a list held by any row
    (`lists`), a per-allele list the rows do not give whole (`per_allele`), and a value the rows disagree
    on (`scalars`)."""
    values = [row[EXTRA] or {} for row in rows]
    ref, alts = joined["source_ref"], joined["alts"]
    extended = [[allele + ref[len(row["source_ref"]) :] for allele in row["alts"] or []] for row in rows]
    out = {}
    lost = Counter()
    for name in values[0]:
        given = [value.get(name) for value in values]
        if name in lists:
            out[name] = None
            lost["lists"] += any(item is not None for item in given)
        elif name in per_allele:
            out[name] = _joined_per_allele(given, extended, alts, per_allele[name])
            lost["per_allele"] += out[name] is None and any(item is not None for item in given)
        elif all(item == given[0] for item in given):
            out[name] = given[0]
        else:
            out[name] = None
            lost["scalars"] += 1
    for reason, count in lost.items():
        withheld[reason] += count > 0
    return out


def _joined_per_allele(given: list, extended: list[list[str]], alts: list[str], number: str) -> list | None:
    """One per-allele `extra` field over a joined row's alleles, from each split row's own: Number A in
    `alts` order (`_per_alt`), Number R REF's value first, which every row must state alike. A row whose
    list is null states its values missing (`normalize` nulls a split row's list where every value it cut
    is missing, as a source writing `.` reads), one per allele of its own, as `_join` reads a row with no
    `svlen`. Null where a row does not give its declared count, rows sharing an ALT disagree on it, or
    every value is missing."""
    given = [[None] * (len(row_alts) + (number == "R")) if item is None else item for item, row_alts in zip(given, extended)]
    if number == "A":
        joined = _per_alt([{"value": item} for item in given], extended, alts, "value", 1)
    else:
        if any(len(item) < 1 for item in given) or len({item[0] for item in given}) > 1:
            return None
        rest = _per_alt([{"value": item[1:]} for item in given], extended, alts, "value", 1)
        joined = None if rest is None else [given[0][0], *rest]
    return joined if joined is not None and any(value is not None for value in joined) else None


def _per_slot_hq(rows: list[dict], gt: list[int | None]) -> list[int | None] | None:
    """Each joined GT slot's haplotype quality: the one value the rows give there, null where they give
    none or two, and null on an uncalled slot (no sequence for a score to speak for). A tool that
    splits a site copies HQ whole to every row (bcftools), or keeps it on a row's own slots only
    (`normalize`, vt's `.`); both read alike. Null when no slot is left with a score."""
    hq: list[int | None] = []
    for slot, index in enumerate(gt):
        given = {row["hq"][slot] for row in rows if row["hq"] is not None and slot < len(row["hq"]) and row["hq"][slot] is not None}
        hq.append(given.pop() if index is not None and len(given) == 1 else None)
    return hq if any(value is not None for value in hq) else None


def _per_alt(rows: list[dict], extended: list[list[str]], alts: list[str], name: str, width: int) -> list | None:
    """`name`'s values in `alts` order, `width` per ALT. Null (not known) unless every row with ALTs
    states one set per ALT and rows giving the same extended ALT agree on it."""
    by_alt: dict[str, list] = {}
    for row, row_alts in zip(rows, extended):
        if not row_alts:
            continue
        values = row[name]
        if values is None or len(values) != width * len(row_alts):
            return None
        for index, allele in enumerate(row_alts):
            part = list(values[width * index : width * (index + 1)])
            if by_alt.setdefault(allele, part) != part:
                return None
    if not alts:
        return None
    return [value for allele in alts for value in by_alt[allele]]


def _filters(lists) -> list[str] | None:
    """The union of the rows' filters, sorted; `PASS` only when no row failed one. Null when no row said."""
    found = {value for values in lists for value in values or []}
    if len(found) > 1:
        found.discard("PASS")
    return sorted(found) or None
