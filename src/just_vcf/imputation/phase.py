"""Phase a sequenced person's heterozygous places from a reference panel, with a confidence per join (RM365).

`phase_from_panel` hands an engine the called diploid genotypes the panel holds, once on the full panel and
then `repeats` times on halves of its people, and writes the full panel's answer onto a facet of its own
(`links.PHASED_FROM`). It decides nothing the engine did not say and changes no genotype:

- **What is sent.** A row goes in where its REF was read from the assembly, it holds one sequence allele, both
  copies were called, and the panel has a record with that position, REF and alternate (P1). Homozygous
  genotypes go in too: they tell the engine as much about the person's haplotypes. Silence is not sent. With
  `silence_as_reference=True` a panel place the facet is silent about goes in as zero copies, only where that silence reads
  as reference (`callset.absence_support`); in a facet with reference blocks, only the places a `ref` block
  covers whole. A stated reference block is **not** sent without that switch: a gVCF and a plain VCF of one person then
  send the same kind of place, and a calibration measured on one holds for the other.
  Two alternates of one kind at one position, each on a copy of its own, are one genotype of two alternates however many rows
  state it (`_two_at_one_base`): none of them is sent. A variant that only overlaps another stays.
- **What comes back.** A returned genotype that is not the one sent, or one whose order the engine does not state, leaves the row
  unphased; the former is counted (P2). A break the engine reports starts a new set, whichever place it falls on. Every heterozygote is phased or has one reason (TP4). A heterozygote is a call of two copies that
  differ; a half-call, a haploid call and one of three copies or more are none, and have no reason.
- **Phase sets** are kind `ps`, one per set of the engine's, named by the position of the first place. A join is between
  neighbouring places of a set; `agree` of `repeats` runs kept it, a rank. Its quality comes from a measured
  table alone (`fit_join_calibration`), measured under the run's own protocol, and is null without one (P3).
- **Phase the input already had** is taken off every row of the derived facet: its sets are named by positions as the
  panel's are, so left in place the two could merge. The input facet still holds it. It is kept in `sites.reads_*` as a second
  witness (P7) only where it is known to come from reads (`READ_PHASERS`, or a hapLink): phase from another panel is no witness, and one of
  unknown origin is withheld and counted. A haploid call stays phased (it has one copy), in no named set.
- Which haplotype is first is arbitrary and says nothing about either parent (P6).

A run whose every contig finished is kept in the cache with its tables and its record, and the same call reads
it back without running the engine. One with a failed contig, or a failed repeat, is a facet of another id and
is never taken for the whole result: the next call runs again.
"""

import hashlib
import json
import logging
import math
import random
import shutil
from collections.abc import Callable, Iterable, Mapping, Sequence
from pathlib import Path

import polars as pl
from pydantic import BaseModel, ConfigDict

from just_vcf import cache
from just_vcf.callset import absence_support
from just_vcf.imputation import PANEL_ROLE
from just_vcf.imputation.contract import (
    ENGINE_ROWS,
    JOIN_CALIBRATION,
    JOINS,
    PHASE_SITES,
    TARGET,
    AlleleKind,
    ContigRun,
    ContigState,
    Engine,
    EngineError,
    EngineJob,
    EngineResult,
    FailureReason,
    Panel,
    ProgramRun,
    RunRecord,
    UnphasedReason,
    phase_block,
)
from just_vcf.imputation.genetic_map import GeneticMap
from just_vcf.imputation.panel import families, open_panel, panel_manifest, pedigree_of, subset_panel
from just_vcf.imputation.runner import job_folder
from just_vcf.links import NORMALIZED, PHASED_FROM, derived_links
from just_vcf.loading import SPILL_ROW_GROUP, Loaded, cache_dir, canonical_batches
from just_vcf.person import SubjectError
from just_vcf.schema import (
    CALLS,
    FACETS,
    SCHEMA_VERSION,
    SEQUENCE_ALLELE,
    AbsenceMeans,
    BlockKind,
    CallsetType,
    PhaseSetKind,
    RefCheck,
    VariantClass,
    calls_columns,
    calls_schema,
    canonical_chrom,
    canonical_order,
    empty,
)

logger = logging.getLogger(__name__)

PHASE_VERSION = 2
"""Part of the derived `facet_id`: bumped whenever the rules here change what `phase_from_panel` or
`cut_weak_joins` writes."""

ASSEMBLY = "GRCh38"
"""The one assembly the extra's panels and maps are on."""

READ_PHASERS = ("CGAPipeline", "DRAGEN", "DeepVariant", "GATK HaplotypeCaller", "GATK ReadBackedPhasing", "HapCUT2", "WhatsHap")
"""The programs, as `facets.phasing_method` names them, that phase a person from that person's own reads. Grows as `just_vcf.source`
learns to read more of them. Eagle and SHAPEIT, which it reads too, phase from a panel."""

READS_ROLE = cache.READS_ROLE
"""The `role` of the reads facet's root file in `derivation_inputs`."""

SHARE_BANDS = (0.0, 0.5, 0.75, 0.9, 1.0)
DISTANCE_BANDS = (1_000, 10_000, 100_000, 2**32 - 1)
MAF_BANDS = (0.0, 0.01, 0.05)
"""The cells `fit_join_calibration` counts joins in: the lowest share of agreeing repeats, the longest distance
in bases, the lowest frequency of the rarer allele. Provisional: gate C2's people decide them."""

MIN_JOINS = 300
"""Joins a cell needs before its error rate is stated. Provisional: with none wrong of 300 the bound is about 1%."""

BOUND = 0.95
"""The one-sided confidence of the error rate's upper bound."""

_VERSIONS = {"SCHEMA_VERSION": SCHEMA_VERSION, "PHASE_VERSION": PHASE_VERSION, "SPILL_LAYOUT": cache.SPILL_LAYOUT}
_GROUPS = ("calls", "sites", "joins", "record")
_KEY = ["pos", "ref", "alt"]
_PROTOCOL = ["engine", "engine_version", "engine_sha256", "panel", "silence_as_reference", "repeats"]
_CELL = ["max_distance", "min_maf", "min_agree_share"]
_NOTHING_CAN_RUN = frozenset({FailureReason.ENGINE_NOT_FOUND, FailureReason.ENGINE_CHANGED, FailureReason.NO_ISOLATION})
"""Failures of the program or the system, not of one contig: raised, since no other contig could stand."""
_NO_HALF = "no_panel_half"
"""Beside `FailureReason`'s values: a repeat that had no half of the panel to run on."""
_NAMED_KINDS = [PhaseSetKind.PSL.value, PhaseSetKind.CGI_HAPLINK.value]
NAMED_BY_READS = PhaseSetKind.CGI_HAPLINK.value
"""The kind of phase set that is read evidence by itself: a hapLink joins alleles seen on one molecule."""
_CLASS_OF = {AlleleKind.SNV: VariantClass.SNV, AlleleKind.INDEL: VariantClass.INDEL}


class Phased(BaseModel):
    """What `phase_from_panel` returns."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    loaded: Loaded
    """The derived facet: the input's rows, phase written on the heterozygotes that got one."""
    sites: pl.DataFrame
    """`PHASE_SITES`."""
    joins: pl.DataFrame
    """`JOINS`."""
    record: RunRecord


def phase_from_panel(
    loaded: Loaded,
    panel: Panel,
    engine: Engine,
    *,
    genetic_map: GeneticMap | None,
    seed: int,
    repeats: int = 12,
    contigs: Sequence[str] | None = None,
    silence_as_reference: bool = False,
    calibration: pl.DataFrame | None = None,
    reads: Loaded | None = None,
    threads: int = 1,
    memory_gb: float = 8.0,
    folder: Path | None = None,
) -> Phased:
    """`loaded` with its heterozygous places phased from `panel` by `engine` (module docstring).

    `loaded` holds one GRCh38 facet whose REF was read (`resolve_ref`) and which `normalize` made; every other
    is refused with `ValueError`. Which calls pass is the caller's to decide first: no FILTER is read here.
    `contigs` limits the run (default: every contig the panel and the facet share). `reads` is another facet
    of the same person whose phase came from reads; given, it answers `reads_*` instead of the input's own phase. It is refused
    where nothing says that its phase is from reads (`READ_PHASERS`).
    `calibration` is a `JOIN_CALIBRATION` table; a row measured under any other protocol (engine, version and digest, panel name and release,
    silence, repeats) is not used, and a table that states one cell twice is refused.

    `folder` holds the job folders and keeps the halves of the panel's contigs for the next person (same panel and
    `seed`; processes that share it make each half once); without it the halves are made for this call alone. A contig whose run fails is in
    `record.contigs` with its reason and the others stand; one of whose repeats fails, or has no half of the panel to run on, keeps its phase, its
    joins counted over the repeats that finished and without a quality. `EngineError` is raised only where no contig could run.
    """
    facet = _checked(loaded, panel, repeats)
    names = None if contigs is None else _asked(contigs, panel)
    if calibration is not None:
        calibration = _calibration(calibration)
    read_phase, read_facet = (None, None) if reads is None else _reads(reads, facet, loaded.schema_version)
    if silence_as_reference:
        _silence_classes(facet)
    cache.sweep_stale(cache.PHASE_SPILL, _VERSIONS)

    with job_folder(folder) as work:
        staged = work / "input.parquet"
        loaded.calls.sink_parquet(staged, row_group_size=SPILL_ROW_GROUP)
        sizes = dict(pl.scan_parquet(staged).group_by("chrom").len().collect().iter_rows())
        planned = [chrom for chrom in _canonical(sizes) if chrom in panel.contigs and (names is None or chrom in names)]
        maps = _write_maps(genetic_map, engine, panel, planned, work)
        options = {
            "derived_from": facet["facet_id"],
            "operation": PHASED_FROM,
            "version": PHASE_VERSION,
            "engine": [engine.name, engine.version, engine.sha256],
            "panel": panel.digest,
            "genetic_map": {chrom: cache.file_sha256(path) for chrom, path in maps.items()},
            "seed": seed,
            "repeats": repeats,
            "contigs": None if names is None else sorted(names),
            "silence_as_reference": silence_as_reference,
            "calibration": None if calibration is None else _table_digest(calibration),
            "reads": None if read_facet is None else read_facet["facet_id"],
        }
        origins = [] if read_facet is None else [read_facet]
        facet_id = _derived_id(options)
        keyed = [staged]
        if read_phase is not None:
            keyed.append(work / "reads.parquet")
            read_phase.write_parquet(keyed[-1])
        if silence_as_reference:
            keyed.append(work / "blocks.parquet")
            loaded.blocks.select("chrom", "pos", "end_pos", "kind").sort("chrom", "pos", "end_pos", "kind").sink_parquet(keyed[-1])
        settings = {**facet, "_options": options, "_run": {"threads": threads, "memory_gb": memory_gb}}

        with cache.spilling(_entry(facet_id), cache.PHASE_SPILL, _VERSIONS, cache.derived_origin(facet, facet_id, origins), _GROUPS) as spill:
            key = spill.key(keyed, settings)
            done = spill.find(key)
            if done is None:
                run = _Run(
                    facet=facet, panel=panel, engine=engine, maps=maps, seed=seed, repeats=repeats, planned=frozenset(planned),
                    silent=keyed[-1] if silence_as_reference else None, calibration=calibration, read_backed=_read_backed(facet), read_phase=read_phase,
                    threads=threads, memory_gb=memory_gb, work=work, keep=work if folder is None else folder,
                )
                tables = run.all_contigs(staged, sizes)
                record = _record(run, tables, options)
                failures = run.failures()
                if not failures:
                    done = spill.commit(key, _write(spill.stage, facet_id, staged, sizes, tables, record), run.warnings(tables))
        if done is None:
            # Another facet than the whole result, under its own id: what is missing is part of what it is.
            facet_id = _derived_id({**options, "failed": failures})
            with cache.spilling(_entry(facet_id), cache.PHASE_SPILL, _VERSIONS, cache.derived_origin(facet, facet_id, origins), _GROUPS) as spill:
                files = _write(spill.stage, facet_id, staged, sizes, tables, record)
                key = spill.key([*keyed, *files["calls"], *files["sites"], *files["joins"]], settings)
                done = spill.find(key) or spill.commit(key, files, run.warnings(tables))

    for warning in done.warnings:
        logger.warning("%s: %s", facet_id, warning)
    inputs = [
        {"role": PANEL_ROLE, "name": f"{panel.name} {panel.release}", "sha256": panel.digest},
        {"role": "engine", "name": f"{engine.name} {engine.version}", "sha256": engine.sha256},
        *([{"role": "genetic_map", "name": None, "sha256": _digest(options["genetic_map"])}] if maps else []),
        *[{"role": READS_ROLE, "name": None, "sha256": sha256} for sha256 in sorted(set().union(*(cache.root_sources(one)[0] for one in origins)))],
        *([{"role": "calibration", "name": None, "sha256": options["calibration"]}] if calibration is not None else []),
    ]
    return Phased(
        loaded=_derived(loaded, facet, facet_id, done.files("calls"), done.warnings, "phase_from_panel", inputs, f"{engine.name} {engine.version}"),
        sites=pl.read_parquet(done.files("sites")),
        joins=pl.read_parquet(done.files("joins")),
        record=RunRecord.model_validate_json(done.files("record")[0].read_bytes()),
    )


# --- what may go in -------------------------------------------------------------------------------


def _one_facet(loaded: Loaded, what: str) -> dict:
    rows = loaded.facets.collect()
    if rows.height != 1:
        raise ValueError(f"{what} takes one facet; this Loaded has {rows.height}")
    return rows.row(0, named=True)


def _checked(loaded: Loaded, panel: Panel, repeats: int) -> dict:
    facet = _one_facet(loaded, "phase_from_panel")
    label = f"facet {facet['facet_id']}"
    if repeats < 0:
        raise ValueError(f"repeats must be 0 or more, not {repeats}")
    if facet["assembly_label"] != ASSEMBLY:
        raise ValueError(f"{label} is on {facet['assembly_label'] or 'an unknown assembly'}; phasing from a panel needs {ASSEMBLY}: lift it over first")
    if panel.assembly_label != ASSEMBLY:
        raise ValueError(f"panel {panel.name} is on {panel.assembly_label}, not {ASSEMBLY}")
    if facet["ref_seqcol_digest"] is None:
        raise ValueError(f"{label}: REF has not been read; run resolve_ref, then normalize")
    if facet["relation"] == PHASED_FROM:
        raise ValueError(f"{label} was phased from a panel already; pass the facet it was made from ({facet['derived_from']})")
    if facet["relation"] != NORMALIZED:
        raise ValueError(f"{label} is not normalised (one alternate per row, indels left-aligned); run normalize first")
    if facet["callset_type"] in (CallsetType.ARRAY.value, CallsetType.IMPUTED.value):
        raise ValueError(f"{label} is {facet['callset_type']} content; phase_from_panel takes a sequenced person's calls")
    return facet


def _asked(contigs: Sequence[str], panel: Panel) -> frozenset[str]:
    if isinstance(contigs, str):
        raise ValueError("contigs is a list of names, not one string")
    names = frozenset(canonical_chrom(name) for name in contigs)
    missing = sorted(names - set(panel.contigs))
    if missing:
        raise ValueError(f"panel {panel.name} does not hold contig(s) {', '.join(missing)}")
    return names


def _silence_classes(facet: Mapping[str, object]) -> list[AlleleKind]:
    """The kinds of allele the facet's silence, or its reference blocks, speak for; refused where it is neither."""
    if facet["absence_means"] == AbsenceMeans.BLOCKS.value:
        return list(AlleleKind)
    answers = {kind: absence_support(facet, wanted) for kind, wanted in _CLASS_OF.items()}
    kinds = [kind for kind, answer in answers.items() if answer.reads_reference is True]
    if not kinds:
        reasons = ", ".join(sorted({answer.reason.value for answer in answers.values()}))
        raise ValueError(f"facet {facet['facet_id']}: its silence does not read as reference ({reasons}); leave silence_as_reference off")
    return kinds


def _canonical(names: Iterable[str]) -> list[str]:
    return [chrom for batch in canonical_batches({name: 1 for name in names}) for chrom in batch]


def _write_maps(genetic_map: GeneticMap | None, engine: Engine, panel: Panel, planned: list[str], work: Path) -> dict[str, Path]:
    if genetic_map is None:
        return {}
    maps = {}
    for index, chrom in enumerate(planned):
        maps[chrom] = work / f"map-{index:02d}.txt"
        genetic_map.write(maps[chrom], chrom, engine.map_format, panel.contigs[chrom].contig_name)
    return maps


# --- reading the person's rows ----------------------------------------------------------------------


def _slot(column: str, slot: int) -> pl.Expr:
    return pl.col(column).list.get(slot, null_on_oob=True)


def _true(expr: pl.Expr) -> pl.Expr:
    return expr.fill_null(False)


def _genotype_columns(rows: pl.DataFrame) -> pl.DataFrame:
    """`rows` with what a heterozygote is judged by: `_het`, `_two_alternates`, `_known` (both copies indexed), and
    `_ref_read` (REF read from the assembly, and the genotype indexed over it)."""
    split = pl.col("split_signal").is_not_null()
    a, b = _slot("gt", 0), _slot("gt", 1)
    rows = rows.with_columns(
        _true(pl.coalesce(pl.col("gt").list.len(), pl.col("gt_alleles").list.len()) == 2).alias("_diploid"),
        _true(split & (a > 0)).any().over("chrom", "pos").alias("_split_a"),
        _true(split & (b > 0)).any().over("chrom", "pos").alias("_split_b"),
    )
    # `normalize` writes the other alternate's slot null; a file split before it was read writes 0, and the row
    # beside it carries the alternate on that copy. A half-call at a split site reads as the first of these.
    null_slot = split & ((a.is_null() & (b > 0)) | (b.is_null() & (a > 0)))
    zero_slot = split & (((a == 0) & (b > 0) & pl.col("_split_a")) | ((b == 0) & (a > 0) & pl.col("_split_b")))
    two_alternates = pl.col("_diploid") & (_true(null_slot) | _true(zero_slot) | _true((a > 0) & (b > 0) & (a != b)))
    unindexed = pl.col("gt").is_null() & (_slot("gt_alleles", 0) != _slot("gt_alleles", 1))
    return rows.with_columns(
        two_alternates.alias("_two_alternates"),
        (pl.col("_diploid") & (_true(a != b) | _true(unindexed))).alias("_differ"),
        (pl.col("_diploid") & a.is_not_null() & b.is_not_null()).alias("_known"),
        (pl.col("ref").is_not_null() & _true(pl.col("ref") != "") & (pl.col("ref_check").is_null() | _true(pl.col("ref_check") == RefCheck.MATCH.value))).alias("_ref_read"),
    ).with_columns((pl.col("_two_alternates") | pl.col("_differ")).alias("_het"))


def _two_at_one_base(rows: pl.DataFrame) -> pl.DataFrame:
    """`rows` (one contig, an alternate each) with `_two_alternates` true as well where another row carries another alternate of the same
    kind at the position: both replace the base there, or both are insertions or deletions after it. One copy holds one of the two, so
    they are the two copies' alleles whatever order the genotypes are written in. A base change beside an insertion or deletion after it can be on
    one copy, and so can variants that overlap from two positions: left-aligned one by one, an indel in a repeat may move over a base
    changed beside it."""
    after = _true((pl.col("_ref").str.head(1) == pl.col("_alt").str.head(1)) & (pl.col("_ref").str.len_bytes() != pl.col("_alt").str.len_bytes()))
    carried = pl.col("_allele") & _true(pl.col("gt").list.max() > 0)
    spelled = pl.when(carried).then(pl.concat_str("_ref", pl.lit(">"), "_alt"))
    rows = rows.with_columns(after.alias("_after"), spelled.alias("_spelled"))
    others = pl.col("_spelled").min().over("pos", "_after") != pl.col("_spelled").max().over("pos", "_after")
    return rows.with_columns((pl.col("_two_alternates") | (carried & _true(others))).alias("_two_alternates")).drop("_after", "_spelled")


def _read_backed(facet: Mapping[str, object]) -> bool:
    """Whether the facet says that its phase was read off the person's own reads."""
    method = facet["phasing_method"]
    return isinstance(method, str) and any(method == name or method.startswith(f"{name} ") for name in READ_PHASERS)


_WITNESS = ("reads_phase_set", "reads_first_is_alt", "_reads_alt", "_reads_ref")


def _read_phase_columns(backed: bool) -> list[pl.Expr]:
    """`_WITNESS`: what a row's own phase says as the reads' answer. `_reads_alt` and `_reads_ref` name the copy the alternate and the
    other allele are on, which is what two rows are compared by. A PS set orders copies by GT slot. A PSL or hapLink name is one copy, and
    `reads_phase_set`, which holds one name, is then `<kind>:<the lower of the row's names>`, its copy called the first.
    Null where the phase of either copy is not stated and, unless `backed`, on every row but a hapLink's, which is a molecule by definition."""
    usable = [NAMED_BY_READS] if not backed else _NAMED_KINDS
    phased = [_true(_slot("phased", slot)) for slot in (0, 1)]
    kinds = [_slot("phase_set_kinds", slot).cast(pl.String) for slot in (0, 1)]
    named = [pl.when(phased[slot] & _true(kinds[slot].is_in(usable))).then(pl.concat_str(kinds[slot], pl.lit(":"), _slot("phase_sets", slot))) for slot in (0, 1)]
    lower = pl.min_horizontal(named)
    is_named = lower.is_not_null() & ~_true(named[0] == named[1])
    no_name = ~_true(kinds[0].is_in(_NAMED_KINDS)) & ~_true(kinds[1].is_in(_NAMED_KINDS))
    by_slot = pl.lit(backed) & phased[0] & phased[1] & no_name & (pl.col("phased").list.len() == 2)
    ps = pl.coalesce(_slot("phase_sets", 0), _slot("phase_sets", 1))
    a, b = _true(_slot("gt", 0) > 0), _true(_slot("gt", 1) > 0)
    alt_slot = pl.when(pl.col("_het") & (a != b)).then(pl.when(a).then(0).otherwise(1))
    copy = [pl.when(is_named).then(named[slot]).when(by_slot).then(pl.concat_str(pl.lit("ps:"), ps.fill_null(""), pl.lit(f"/{slot}"))) for slot in (0, 1)]
    first = pl.when(is_named & _true(named[1] == lower)).then(1).otherwise(0)
    return [
        pl.when(is_named).then(lower).when(by_slot).then(ps).alias("reads_phase_set"),
        pl.when(is_named | by_slot).then(alt_slot == first).alias("reads_first_is_alt"),
        pl.when(alt_slot == 0).then(copy[0]).when(alt_slot == 1).then(copy[1]).alias("_reads_alt"),
        pl.when(alt_slot == 0).then(copy[1]).when(alt_slot == 1).then(copy[0]).alias("_reads_ref"),
    ]


def _reads_in_cis() -> pl.Expr:
    """What the reads say of a place and the one before it: the alternates share a copy (or the other alleles do), or one's
    alternate is on the copy of the other's other allele. Null where no copy is shared, or the two answers contradict."""
    alt, ref = pl.col("_reads_alt"), pl.col("_reads_ref")
    cis = _true(alt == alt.shift(1)) | _true(ref == ref.shift(1))
    trans = _true(alt == ref.shift(1)) | _true(ref == alt.shift(1))
    return pl.when(cis != trans).then(cis)


def _reads(reads: Loaded, facet: dict, schema_version: str) -> tuple[pl.DataFrame, dict]:
    """The phase another facet of the person read from reads, by allele, one row per heterozygote stated once; and that facet."""
    other = _one_facet(reads, "reads")
    label = f"the reads facet {other['facet_id']}"
    if reads.schema_version != schema_version:
        raise ValueError(f"facets of different schema versions: {schema_version}, {reads.schema_version}")
    if facet["subject"] is not None and other["subject"] is not None and facet["subject"] != other["subject"]:
        raise SubjectError(f"facet {facet['facet_id']} and {label} carry different subjects")
    if other["assembly_label"] != facet["assembly_label"] or other["ref_seqcol_digest"] is None:
        raise ValueError(f"{label} must be on {ASSEMBLY} with its REF read (resolve_ref)")
    columns = ["chrom", "pos", "ref", "ref_check", "alts", "gt", "gt_alleles", "split_signal", "phased", "phase_sets", "phase_set_kinds"]
    rows = _genotype_columns(reads.calls.select(columns).filter(pl.col("alts").list.len() == 1).collect())
    backed = _read_backed(other)
    stated = (
        rows.with_columns(_read_phase_columns(backed))
        .filter(pl.col("_ref_read"))
        .select("chrom", "pos", pl.col("ref").str.to_uppercase(), pl.col("alts").list.first().str.to_uppercase().alias("alt"), *_WITNESS)
        .unique(subset=["chrom", *_KEY], keep="none")
        .filter(pl.col("reads_first_is_alt").is_not_null())
        .sort("chrom", *_KEY)
    )
    if not backed and stated.is_empty():
        raise ValueError(
            f"{label}: nothing says that its phase is from the person's reads (phasing method: {other['phasing_method'] or 'not stated'}); "
            "phase from a panel, or of unknown origin, is no second witness"
        )
    return stated, other


def _merged(spans: pl.DataFrame, gap: int = 0) -> pl.DataFrame:
    """Closed spans (`start`, `end`, Int64) merged where they overlap, or lie within `gap` of each other."""
    ordered = spans.sort("start", "end")
    before = pl.col("end").cum_max().shift(1)
    return (
        ordered.with_columns(_true(pl.col("start") > before + gap).cum_sum().alias("_group"))
        .group_by("_group", maintain_order=True)
        .agg(pl.col("start").min(), pl.col("end").max())
        .select("start", "end")
        .sort("start")
    )


def _silent_places(sites: pl.DataFrame, rows: pl.DataFrame, blocks: pl.DataFrame, kinds: list[AlleleKind], by_blocks: bool) -> pl.DataFrame:
    """The panel records of one contig that go in as zero copies: no row and no `no_call` block touches the span of
    their REF, and, in a facet whose reference is in blocks, `ref` blocks cover it whole."""
    span = pl.col("pos").cast(pl.Int64)
    places = sites.filter(pl.col("kind").cast(pl.String).is_in([kind.value for kind in kinds])).with_columns(
        span.alias("_start"), (span + pl.col("ref").str.len_chars().cast(pl.Int64) - 1).alias("_end")
    )
    bounds = [span.alias("start"), pl.coalesce(pl.col("end_pos"), pl.col("pos")).cast(pl.Int64).alias("end")]
    stated_ref = pl.col("kind").cast(pl.String) == BlockKind.REF.value
    said = _merged(pl.concat([rows.select(bounds), blocks.filter(~stated_ref).select(bounds)]).with_columns(pl.max_horizontal("start", "end").alias("end")))
    places = places.sort("_end", maintain_order=True).join_asof(said, left_on="_end", right_on="start", strategy="backward")
    places = places.filter(~_true(pl.col("end") >= pl.col("_start"))).drop("start", "end", strict=False)
    if by_blocks:
        covered = _merged(blocks.filter(stated_ref).select(bounds), gap=1)
        places = places.sort("_start", maintain_order=True).join_asof(covered, left_on="_start", right_on="start", strategy="backward")
        places = places.filter(_true(pl.col("end") >= pl.col("_end")))
    return places.select(sites.columns)


# --- the runs ---------------------------------------------------------------------------------------


class _Tables(BaseModel):
    """What the runs of every contig came to."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    sites: pl.DataFrame
    joins: pl.DataFrame
    phases: pl.DataFrame
    """`row`, `_first` (copies of the alternate on the first haplotype), `_set`, `_quality`, per phased row."""
    from_silence: int
    silence_disagrees: int
    """Places sent from silence that came back carrying the alternate."""
    unread_phase: int


class _Run:
    """One call's engine runs, contig by contig."""

    def __init__(
        self, *, facet: dict, panel: Panel, engine: Engine, maps: dict[str, Path], seed: int, repeats: int, planned: frozenset[str], silent: Path | None,
        calibration: pl.DataFrame | None, read_phase: pl.DataFrame | None, read_backed: bool, threads: int, memory_gb: float, work: Path, keep: Path,
    ) -> None:
        self.facet, self.panel, self.engine, self.maps, self.seed, self.repeats = facet, panel, engine, maps, seed, repeats
        self.planned, self.silent, self.read_phase = planned, silent, read_phase
        self.threads, self.memory_gb, self.work, self.keep = threads, memory_gb, work, keep
        self.read_backed = read_backed
        self.cells = None if calibration is None else _cells_for(calibration, engine, panel, silent is not None, repeats)
        self.contigs: list[ContigRun] = []
        self.settings: dict[str, str] = {}
        self.failed_repeats: dict[str, list[str]] = {}
        self.from_silence = self.silence_disagrees = 0
        self.lost_records: dict[tuple[str, int], int | None] = {}
        """Per contig and half: records the half would hold, had the panel not left them out over somebody in the other half."""
        self._sides: tuple[frozenset[str], frozenset[str]] | None = None
        self._halves: dict[tuple[str, int], Panel | None] = {}

    def all_contigs(self, staged: Path, sizes: dict[str, int]) -> _Tables:
        sites, joins, phases = [PHASE_SITES.to_frame()], [JOINS.to_frame()], [_PHASES.to_frame()]
        offset = unread = 0
        for chrom in _canonical(sizes):
            rows = _contig_rows(staged, [chrom], offset, _SITE_COLUMNS)
            offset += rows.height
            table, target, lost = self._read(chrom, rows)
            unread += lost
            table, contig_joins, contig_phases = self._phase(chrom, table, target)
            sites.append(table.select(PHASE_SITES.names()).cast(dict(PHASE_SITES)))
            joins.append(contig_joins)
            phases.append(contig_phases)
        return _Tables(
            sites=pl.concat(sites), joins=pl.concat(joins), phases=pl.concat(phases), from_silence=self.from_silence, silence_disagrees=self.silence_disagrees,
            unread_phase=unread,
        )

    def _panel_sites(self, chrom: str, panel: Panel) -> pl.DataFrame:
        columns = ["pos", "ref", "alt", "kind", "ac", "an"]
        return pl.scan_parquet(panel.sites).filter(pl.col("chrom") == chrom).select(columns).collect().with_row_index("_order")

    def _read(self, chrom: str, rows: pl.DataFrame) -> tuple[pl.DataFrame, pl.DataFrame, int]:
        """One contig's `PHASE_SITES` before any run, `sent` saying what would go in; `TARGET` for the full panel; and how
        many rows state a phase that is not read as the reads'."""
        held = chrom in self.panel.contigs
        panel = self._panel_sites(chrom, self.panel) if held else pl.DataFrame(schema={"_order": pl.UInt32, "pos": pl.UInt32, "ref": pl.String, "alt": pl.String, "kind": pl.String, "ac": pl.UInt32, "an": pl.UInt32})
        table = _genotype_columns(rows).with_columns(_read_phase_columns(self.read_backed))
        stated = _true(pl.col("phased").list.eval(_true(pl.element())).list.any()) & pl.col("_het")
        lost = 0 if self.read_phase is not None else table.select((stated & pl.col("reads_first_is_alt").is_null()).sum()).item()
        nothing = pl.lit([None], dtype=pl.List(pl.String))
        table = table.with_columns((pl.col("alts").list.len() == 1).fill_null(False).alias("_one_alt"), pl.when(_true(pl.col("alts").list.len() > 0)).then(pl.col("alts")).otherwise(nothing).alias("alt"))
        table = table.explode("alt", empty_as_null=False).with_columns(pl.col("ref").str.to_uppercase().alias("_ref"), pl.col("alt").str.to_uppercase().alias("_alt"))
        sequence = _true(pl.col("_alt").str.contains(SEQUENCE_ALLELE) & (pl.col("_alt") != ""))
        table = table.with_columns((pl.col("_ref_read") & sequence).alias("_allele")).with_columns(
            (pl.col("_allele") & (pl.len().over("pos", "_ref", "_alt", "_allele") > 1)).alias("_repeated")
        )
        table = _two_at_one_base(table)
        found = panel.select("pos", pl.col("ref").alias("_ref"), pl.col("alt").alias("_alt"), pl.col("ac").alias("panel_ac"), pl.col("an").alias("panel_an"), "_order")
        table = table.join(found, on=["pos", "_ref", "_alt"], how="left", maintain_order="left").join(
            panel.select("pos").unique().with_columns(pl.lit(True).alias("_position")), on="pos", how="left", maintain_order="left"
        )
        # A row whose allele was not read asks the panel nothing.
        table = table.with_columns(
            pl.when("_allele").then(pl.col("_order").is_not_null()).alias("in_panel"),
            *[pl.when("_allele").then(pl.col(name)).alias(name) for name in ("panel_ac", "panel_an")],
        )
        if self.read_phase is not None:
            given = self.read_phase.filter(pl.col("chrom") == chrom).select("pos", pl.col("ref").alias("_ref"), pl.col("alt").alias("_alt"), *_WITNESS)
            table = table.drop(_WITNESS).join(given, on=["pos", "_ref", "_alt"], how="left", maintain_order="left").with_columns(
                pl.when(pl.col("_differ") & pl.col("_allele")).then(pl.col(name)).alias(name) for name in _WITNESS
            )
        usable = pl.col("_one_alt") & pl.col("_allele") & pl.col("_known") & ~pl.col("_two_alternates") & ~pl.col("_repeated")
        within = _true((_slot("gt", 0) <= 1) & (_slot("gt", 1) <= 1))
        planned = pl.lit(chrom in self.planned)
        reason = (
            pl.when(~pl.col("_het")).then(None)
            .when(~planned).then(pl.lit(UnphasedReason.CONTIG_NOT_PHASED.value))
            .when("_two_alternates").then(pl.lit(UnphasedReason.TWO_ALTERNATES.value))
            .when(~pl.col("_one_alt") | ~pl.col("_allele") | ~pl.col("_known") | ~within).then(pl.lit(UnphasedReason.ALLELE_UNRESOLVED.value))
            .when("_repeated").then(pl.lit(UnphasedReason.DUPLICATE_RECORD.value))
            .when(pl.col("_position").is_null()).then(pl.lit(UnphasedReason.POSITION_NOT_IN_PANEL.value))
            .when(pl.col("_order").is_null()).then(pl.lit(UnphasedReason.ALLELE_NOT_IN_PANEL.value))
        )
        table = table.with_columns(
            (planned & usable & within & pl.col("_order").is_not_null()).alias("sent"),
            (_slot("gt", 0) + _slot("gt", 1)).cast(pl.UInt8).alias("_copies"),
            reason.alias("reason"),
        )
        target = table.filter("sent").select("_order", "pos", pl.col("_ref").alias("ref"), pl.col("_alt").alias("alt"), pl.col("_copies").alias("copies"), pl.col("row").alias("source_row"))
        if self.silent is not None and chrom in self.planned:
            blocks = pl.scan_parquet(self.silent).filter(pl.col("chrom") == chrom).collect()
            by_blocks = self.facet["absence_means"] == AbsenceMeans.BLOCKS.value
            places = _silent_places(panel, rows, blocks, _silence_classes(self.facet), by_blocks)
            target = pl.concat([target, places.select("_order", *_KEY, pl.lit(0, dtype=pl.UInt8).alias("copies"), pl.lit(None, dtype=pl.UInt32).alias("source_row"))])
        return table, target.sort("_order").drop("_order").with_columns(pl.lit(chrom).alias("chrom")).select(TARGET.names()), lost

    def _phase(self, chrom: str, table: pl.DataFrame, target: pl.DataFrame) -> tuple[pl.DataFrame, pl.DataFrame, pl.DataFrame]:
        """The full panel's run and the repeats on one contig, read into its sites, joins and phases."""
        table = table.with_columns(pl.when("_het").then(False).alias("phased"), pl.lit(None, dtype=pl.Boolean).alias("genotype_disagrees"))
        if chrom not in self.planned:
            return table, JOINS.to_frame(), _PHASES.to_frame()
        hets = target.filter(pl.col("copies") == 1).height
        if not hets:
            # Nothing to phase: no engine is run, so nothing was sent.
            self.contigs.append(ContigRun(chrom=chrom, state=ContigState.DONE))
            return table.with_columns(pl.lit(False).alias("sent")), JOINS.to_frame(), _PHASES.to_frame()
        self.from_silence += target["source_row"].null_count()
        try:
            main, answer, sha256 = self._run(chrom, self.panel, target, self.seed)
        except EngineError as error:
            if error.reason in _NOTHING_CAN_RUN:
                raise
            logger.warning("contig %s was not phased: %s", chrom, error.reason.value)
            self.contigs.append(ContigRun(chrom=chrom, state=ContigState.FAILED, reason=error.reason, sent=target.height))
            failed = pl.when(pl.col("_het") & pl.col("sent")).then(pl.lit(UnphasedReason.CONTIG_NOT_PHASED.value)).otherwise(pl.col("reason"))
            return table.with_columns(failed.alias("reason")), JOINS.to_frame(), _PHASES.to_frame()
        self.silence_disagrees += answer.filter(pl.col("source_row").is_null() & pl.col("_disagrees")).height
        runs: list[ProgramRun] = [main.run]
        self.settings = self.settings or dict(main.settings)
        votes = []
        for index in range(self.repeats):
            half = self._half(chrom, index % 2)
            if half is None:
                self.failed_repeats.setdefault(chrom, []).append(_NO_HALF)
                continue
            wanted = self._panel_sites(chrom, half).select("_order", *_KEY)
            part = target.join(wanted, on=_KEY, how="inner").sort("_order").select(TARGET.names())
            if part.filter(pl.col("copies") == 1).height < 2:
                continue
            try:
                repeat, vote, _ = self._run(chrom, half, part, self.seed + 1 + index)
            except EngineError as error:
                if error.reason in _NOTHING_CAN_RUN:
                    raise
                logger.warning("contig %s: repeat %d of %d failed: %s", chrom, index + 1, self.repeats, error.reason.value)
                self.failed_repeats.setdefault(chrom, []).append(error.reason.value)
                continue
            runs.append(repeat.run)
            votes.append(vote)
        self.contigs.append(
            ContigRun(chrom=chrom, state=ContigState.DONE, sent=target.height, returned=answer.height, runs=tuple(runs), output_sha256=sha256)
        )
        return self._joined(chrom, table, answer, votes)

    def _joined(self, chrom: str, table: pl.DataFrame, answer: pl.DataFrame, votes: list[pl.DataFrame]) -> tuple[pl.DataFrame, pl.DataFrame, pl.DataFrame]:
        on = {"left_on": "row", "right_on": "source_row", "how": "left", "maintain_order": "left"}
        # A sent row is one row of `table`: it holds one alternate.
        table = table.join(answer.drop_nulls("source_row").select("source_row", "_first", "_disagrees", "_block"), **on).with_columns(
            pl.when("sent").then(pl.col("_disagrees")).alias("genotype_disagrees"),
            pl.when("_het").then(pl.col("sent") & pl.col("_first").is_not_null()).alias("phased"),
        ).with_columns(
            pl.when(pl.col("sent") & pl.col("_het") & ~pl.col("phased")).then(pl.lit(UnphasedReason.ENGINE_LEFT_UNPHASED.value)).otherwise(pl.col("reason")).alias("reason")
        )
        frequency = pl.col("panel_ac") / pl.col("panel_an")
        places = table.filter(_true(pl.col("phased"))).select(
            "row", "pos", "_first", "_block", pl.min_horizontal(frequency, 1 - frequency).alias("_maf"), "_reads_alt", "_reads_ref"
        )
        if places.is_empty():
            return table, JOINS.to_frame(), _PHASES.to_frame()
        names = [f"_vote_{index}" for index in range(len(votes))]
        for name, vote in zip(names, votes, strict=True):
            places = places.join(vote.drop_nulls("source_row").select("source_row", pl.col("_first").alias(name), pl.col("_block").alias(f"{name}_block")), **on)
        # A run joins two places only inside one of its own sets. The main run's sets are the result's.
        kept = [
            pl.when(pl.col(f"{name}_block") == pl.col(f"{name}_block").shift(1))
            .then((pl.col(name) == pl.col(name).shift(1)) == (pl.col("_first") == pl.col("_first").shift(1)))
            for name in names
        ]
        starts = pl.col("_block").ne_missing(pl.col("_block").shift(1)) | (pl.int_range(pl.len()) == 0)
        named = places.select("row", "pos", pl.lit(chrom).alias("chrom"), starts.alias("_starts"))
        places = places.join(_set_names(named.filter("_starts").drop("_starts"), named), on="row", how="left", maintain_order="left").with_columns(pl.col("_set").forward_fill())
        joins = places.with_columns(
            pl.lit(chrom).alias("chrom"),
            pl.col("_set").alias("phase_set"),
            pl.col("row").shift(1).alias("row_a"),
            pl.col("row").alias("row_b"),
            pl.col("pos").shift(1).alias("pos_a"),
            pl.col("pos").alias("pos_b"),
            (pl.col("pos") - pl.col("pos").shift(1)).alias("distance"),
            pl.min_horizontal(pl.col("_maf"), pl.col("_maf").shift(1)).cast(pl.Float32).alias("min_maf"),
            (pl.col("_first") == pl.col("_first").shift(1)).alias("in_cis"),
            # Null where a repeat lacks either place or does not join them: it counts neither for the join nor against it.
            pl.sum_horizontal(pl.lit(0, dtype=pl.UInt32), *[vote.is_not_null().cast(pl.UInt32) for vote in kept]).alias("repeats"),
            pl.sum_horizontal(pl.lit(0, dtype=pl.UInt32), *[_true(vote).cast(pl.UInt32) for vote in kept]).alias("agree"),
            _reads_in_cis().alias("reads_in_cis"),
        ).filter(pl.col("_set") == pl.col("_set").shift(1))
        stated = None if self.cells is None or chrom in self.failed_repeats else join_cells(joins, self.cells)["quality"]
        joins = joins.with_columns(pl.lit(None, dtype=pl.UInt16).alias("quality") if stated is None else stated).select(JOINS.names()).cast(dict(JOINS))
        phases = places.select("row", "_first", "_set").join(
            joins.select(pl.col("row_b").alias("row"), pl.col("quality").alias("_quality")), on="row", how="left", maintain_order="left"
        )
        return table, joins, phases.cast(dict(_PHASES))

    def _run(self, chrom: str, panel: Panel, target: pl.DataFrame, seed: int) -> tuple[EngineResult, pl.DataFrame, str | None]:
        """One engine run; per place sent and returned, `_first`, the copies of the alternate on the first haplotype where
        the place came back with the genotype sent and in a stated order, `_disagrees` (P2) and `_block`, the engine's own phase set, which a
        place we leave out may start; and the output's digest. The run's
        folder goes with it: it holds the person's genotypes."""
        folder = self.work / f"run-{_slug(chrom)}-{seed}"
        folder.mkdir()
        job = EngineJob(
            panel=panel.contigs[chrom], target=target, genetic_map=self.maps.get(chrom), folder=folder, impute=False, seed=seed, threads=self.threads,
            memory_gb=self.memory_gb, sites=self._panel_sites(chrom, panel).select(pl.lit(chrom).alias("chrom"), *_KEY),
        )
        try:
            result = self.engine.run(job)
            sha256 = cache.file_sha256(result.vcf) if result.vcf.is_file() else None
        finally:
            shutil.rmtree(folder, ignore_errors=True)
        # Before anything is left out: a break may stand on a place that is. One the engine does not deny is one.
        rows = result.rows.with_columns(pl.col("starts_set").fill_null(True)).with_columns(phase_block())
        rows = rows.filter(_true(pl.col("sent"))).select(*_KEY, "hap1", "hap2", "phased", "phase_block").cast({name: ENGINE_ROWS[name] for name in _KEY})
        if rows.select(_KEY).is_duplicated().any():
            raise EngineError(FailureReason.ENGINE_OUTPUT_INVALID, f"contig {chrom}: a place sent came back more than once")
        same = _true(pl.col("hap1") + pl.col("hap2") == pl.col("copies"))
        answer = target.join(rows, on=_KEY, how="inner", maintain_order="left").select(
            "source_row", pl.when(same & _true(pl.col("phased"))).then(pl.col("hap1")).alias("_first"), (~same).alias("_disagrees"), pl.col("phase_block").alias("_block")
        )
        return result, answer, sha256

    def _half(self, chrom: str, index: int) -> Panel | None:
        """One contig of one half of the panel, or None where it cannot be made: half the people may show no variation at
        the few places a small contig has. The main run stands without it."""
        if (chrom, index) not in self._halves:
            if self._sides is None:
                self._sides = panel_halves(pedigree_of(self.panel), pl.read_parquet(self.panel.people)["sample"].to_list(), seed=self.seed)
            try:
                half = self._kept_half(chrom, self._sides[index])
                self.lost_records[chrom, index] = panel_manifest(half.folder).contigs[chrom].lost
                self._halves[chrom, index] = half
            except ValueError as error:
                logger.warning("contig %s: half %d of the panel cannot be used: %s", chrom, index + 1, error)
                self._halves[chrom, index] = None
        return self._halves[chrom, index]

    def _kept_half(self, chrom: str, people: frozenset[str]) -> Panel:
        """One contig of one half: read back where an earlier run with this panel and seed made it, else made. The lock
        holds other processes back until it is there, so none makes it again."""
        root = self.keep / "panel-halves"
        root.mkdir(parents=True, exist_ok=True)
        folder = root / _digest({"panel": self.panel.digest, "contig": chrom, "people": sorted(people), "version": PHASE_VERSION})[:24]
        with cache.locked(folder.with_name(f"{folder.name}.lock")):
            if folder.exists():
                half = _opened(folder)
                if half is not None:
                    return half
                logger.warning("a half of the panel is not what was written; made again")
                shutil.rmtree(folder)
            # A half may lack a record the build left out over somebody in the other half: it is only ever voted with.
            return subset_panel(self.panel, folder, keep=people, relatives=False, contigs=[chrom], allow_lost=True, threads=self.threads)

    def lost(self) -> str:
        """The records the halves lack so, together; a panel that keeps no account of what it left out cannot say."""
        counts = list(self.lost_records.values())
        return "unknown" if None in counts else str(sum(count for count in counts if count is not None))

    def failures(self) -> dict[str, object]:
        """What did not finish, by contig: empty for a whole result."""
        whole = {run.chrom: run.reason.value for run in self.contigs if run.state is ContigState.FAILED and run.reason is not None}
        return {**whole, **{chrom: {"repeats": reasons} for chrom, reasons in self.failed_repeats.items()}}

    def warnings(self, tables: _Tables) -> list[str]:
        found = []
        for run in self.contigs:
            if run.state is ContigState.FAILED:
                found.append(f"contig {run.chrom} was not phased: {run.reason.value}")
        for chrom, reasons in sorted(self.failed_repeats.items()):
            found.append(f"contig {chrom}: {len(reasons)} of {self.repeats} repeat(s) failed ({', '.join(sorted(set(reasons)))}); its joins have no quality")
        disagree = tables.sites["genotype_disagrees"].sum()
        if disagree:
            found.append(f"{disagree} row(s) came back from the engine with another genotype than was sent; the row's own stands")
        if tables.silence_disagrees:
            found.append(f"{tables.silence_disagrees} place(s) sent as reference because the facet is silent there came back with the alternate")
        if tables.unread_phase and self.read_backed:
            found.append(f"{tables.unread_phase} heterozygous row(s) state a phase that names no copy of both alleles; not read as the reads' phase")
        elif tables.unread_phase:
            method = self.facet["phasing_method"] or "not stated"
            found.append(f"{tables.unread_phase} heterozygous row(s) state a phase not known to be from reads (phasing method: {method}); not read as the reads' phase")
        if self.cells is not None and self.cells.is_empty():
            found.append("the calibration has no row for this engine, panel, use of silence and number of repeats; no join has a quality")
        return found


_SITE_COLUMNS = (
    "chrom", "pos", "end_pos", "ref", "ref_check", "alts", "gt", "gt_alleles", "split_signal", "phased", "phase_sets", "phase_set_kinds", "facet_id", "source_ref",
)
_PHASES = pl.Schema({"row": pl.UInt32, "_first": pl.UInt8, "_set": pl.String, "_quality": pl.UInt16})


def _opened(folder: Path) -> Panel | None:
    try:
        return open_panel(folder)
    except (OSError, ValueError):
        return None


def _slug(chrom: str) -> str:
    """A contig name as part of a folder name."""
    return chrom if chrom.isalnum() else hashlib.sha256(chrom.encode()).hexdigest()[:12]


def _contig_rows(staged: Path, chroms: list[str], offset: int, columns: Sequence[str] | None = None) -> pl.DataFrame:
    """The staged rows of `chroms` in canonical order, `row` counting on from `offset`."""
    scan = pl.scan_parquet(staged).filter(pl.col("chrom").is_in(chroms))
    rows = canonical_order(scan if columns is None else scan.select(columns)).collect()
    return rows.with_columns(pl.int_range(offset, offset + pl.len(), dtype=pl.UInt32).alias("row"))


def panel_halves(pedigree: pl.DataFrame, samples: Sequence[str], *, seed: int) -> tuple[frozenset[str], frozenset[str]]:
    """The panel's people (`samples`) in two random halves, each family whole in one of them. Families are read from the whole pedigree
    (`panel.pedigree_of`), so that people joined only through somebody the panel does not hold stay together."""
    groups: dict[str, list[str]] = {}
    for name, group in families(pedigree, sorted(samples)).iter_rows():
        groups.setdefault(group, []).append(name)
    # The larger families first, so that single people even the halves out.
    order = sorted(groups.values(), key=lambda members: members[0])
    random.Random(seed).shuffle(order)
    order.sort(key=len, reverse=True)
    sides: tuple[list[str], list[str]] = ([], [])
    draw = random.Random(seed + 1)
    for members in order:
        lighter = draw.randrange(2) if len(sides[0]) == len(sides[1]) else int(len(sides[1]) < len(sides[0]))
        sides[lighter].extend(members)
    return frozenset(sides[0]), frozenset(sides[1])


# --- the derived facet --------------------------------------------------------------------------------


def _digest(value: object) -> str:
    return hashlib.sha256(json.dumps(value, sort_keys=True, default=str).encode()).hexdigest()


def _derived_id(options: dict) -> str:
    return _digest(options)[:32]


def _table_digest(table: pl.DataFrame) -> str:
    return _digest(table.rows())


def _entry(facet_id: str) -> Path:
    return cache_dir() / "frames" / f"{facet_id}-{SCHEMA_VERSION}"


def _pair(value: pl.Expr) -> pl.Expr:
    return pl.concat_list(value, value)


def _phase_written(rows: pl.DataFrame, phases: pl.DataFrame) -> pl.DataFrame:
    """`rows` with the phase of `phases`, and every phase they stated before taken off."""
    got = pl.col("_first").is_not_null()
    turned = _true(pl.col("_first") != _slot("gt", 0))
    copies = pl.col("phased").list.len()
    stated = _true(pl.col("phased").list.eval(_true(pl.element())).list.any())
    many, one = stated & (copies >= 2), stated & (copies == 1)
    named = _true(pl.col("phase_sets").list.eval(pl.element().is_not_null()).list.any()) | _true(pl.col("phase_set_kinds").list.eval(pl.element().cast(pl.String).is_in(_NAMED_KINDS)).list.any())
    ps = pl.lit(PhaseSetKind.PS.value, dtype=CALLS["phase_set_kinds"].inner)
    changed = {
        "phased": pl.when(got).then(_pair(pl.lit(True))).when(many).then(pl.lit(False).repeat_by(copies)),
        "phase_sets": pl.when(got).then(_pair(pl.col("_set"))).when(many | (one & named)).then(pl.lit(None, dtype=pl.String).repeat_by(copies)),
        "phase_set_kinds": pl.when(got).then(_pair(ps)).when(one & named).then(pl.concat_list(ps)).when(many).then(pl.lit(None, dtype=pl.String).repeat_by(copies).cast(CALLS["phase_set_kinds"])),
    }
    return (
        rows.join(phases, on="row", how="left", maintain_order="left")
        .with_columns(
            # `hq` holds a value per GT slot, so it turns with the genotype.
            *[pl.when(got & turned).then(pl.col(name).list.reverse()).otherwise(pl.col(name)).alias(name) for name in ("gt", "gt_alleles", "hq")],
            *[expr.otherwise(pl.col(name)).cast(CALLS[name]).alias(name) for name, expr in changed.items()],
            *[pl.when(~got & ~stated).then(pl.col(name)).alias(name) for name in ("phase_set_ordinals", "phase_set_qualities")],
            pl.when(got).then(pl.col("_quality")).when(~stated).then(pl.col("phase_quality")).alias("phase_quality"),
        )
    )


def _write_calls(
    stage: Path, facet_id: str, staged: Path, sizes: dict[str, int], changes: pl.DataFrame, change: Callable[[pl.DataFrame, pl.DataFrame], pl.DataFrame]
) -> list[Path]:
    """The staged rows with `change` applied, a part per group of whole contigs (`canonical_batches`)."""
    parts, offset = [], 0
    for index, batch in enumerate(canonical_batches(sizes)):
        rows = _contig_rows(staged, batch, offset)
        offset += rows.height
        columns = calls_columns(rows)
        part = stage / f"calls-{index:05d}.parquet"
        written = change(rows, changes.filter(pl.col("row").is_between(offset - rows.height, offset, closed="left")))
        written.with_columns(pl.lit(facet_id).alias("facet_id")).select(columns).write_parquet(part, row_group_size=SPILL_ROW_GROUP)
        parts.append(part)
    return parts


def _write(stage: Path, facet_id: str, staged: Path, sizes: dict[str, int], tables: _Tables, record: RunRecord) -> dict[str, list[Path]]:
    calls = _write_calls(stage, facet_id, staged, sizes, tables.phases, _phase_written)
    return {"calls": calls, **_write_tables(stage, tables.sites, tables.joins, record)}


def _write_tables(stage: Path, sites: pl.DataFrame, joins: pl.DataFrame, record: RunRecord) -> dict[str, list[Path]]:
    files = {"sites": stage / "sites.parquet", "joins": stage / "joins.parquet", "record": stage / "record.json"}
    sites.write_parquet(files["sites"], row_group_size=SPILL_ROW_GROUP)
    joins.write_parquet(files["joins"], row_group_size=SPILL_ROW_GROUP)
    files["record"].write_text(record.model_dump_json(indent=1) + "\n")
    return {name: [path] for name, path in files.items()}


def _derived(
    loaded: Loaded, facet: dict, facet_id: str, calls: list[Path], warnings: Sequence[str], step: str, inputs: list[dict], method: str | None
) -> Loaded:
    facets = loaded.facets.with_columns(
        pl.lit(facet_id).alias("facet_id"),
        pl.lit(facet["facet_id"]).alias("derived_from"),
        pl.lit(PHASED_FROM).alias("relation"),
        *([] if method is None else [pl.lit(method, dtype=pl.String).alias("phasing_method")]),
        pl.concat_list(pl.col("derivation_inputs").fill_null(pl.lit([], dtype=FACETS["derivation_inputs"])), pl.lit(inputs, dtype=FACETS["derivation_inputs"])).alias(
            "derivation_inputs"
        ),
    )
    return Loaded(
        facets=facets,
        calls=pl.scan_parquet(calls) if calls else empty(calls_schema(loaded.calls.collect_schema())),
        blocks=loaded.blocks.with_columns(pl.lit(facet_id).alias("facet_id")),
        links=derived_links(loaded.links, facet["facet_id"], facet_id, PHASED_FROM, step=step, step_version=str(PHASE_VERSION), derivation_inputs=inputs),
        warnings=loaded.warnings + tuple(warnings),
        schema_version=loaded.schema_version,
        extra_declarations=loaded.extra_declarations,
    )


def _record(run: _Run, tables: _Tables, options: dict) -> RunRecord:
    rows = tables.sites.unique(subset="row", keep="first", maintain_order=True)
    reasons = dict(rows.drop_nulls("reason").group_by("reason").len().iter_rows())
    return RunRecord(
        purpose="phase",
        facet_id=run.facet["facet_id"],
        facet_sha256=run.facet["source_sha256"],
        engine=run.engine.name,
        engine_version=run.engine.version,
        engine_sha256=run.engine.sha256,
        settings={
            **{f"engine.{name}": value for name, value in run.settings.items()},
            "repeats": str(run.repeats),
            "panel_half_records_lost": run.lost(),
            "silence_as_reference": str(run.silent is not None).lower(),
            "memory_gb": str(run.memory_gb),
        },
        seed=run.seed,
        threads=run.threads,
        panel=run.panel.name,
        panel_release=run.panel.release,
        panel_digest=run.panel.digest,
        datasets={
            **{f"genetic_map:{chrom}": digest for chrom, digest in options["genetic_map"].items()},
            **({} if options["reads"] is None else {"reads_facet": options["reads"]}),
        },
        markers={
            "total": rows.height,
            "sent": int(rows["sent"].sum()),
            "sent_from_silence": tables.from_silence,
            "heterozygous": int(rows["phased"].count()),
            "phased": int(rows["phased"].sum()),
            "genotype_disagrees": int(rows["genotype_disagrees"].sum()),
            "genotype_disagrees_from_silence": tables.silence_disagrees,
            **{reason.value: int(reasons.get(reason.value, 0)) for reason in UnphasedReason},
        },
        contigs=tuple(run.contigs),
        calibration=options["calibration"] if run.cells is not None and not run.cells.is_empty() else None,
        warnings=tuple(run.warnings(tables)),
    )


# --- cutting at weak joins ----------------------------------------------------------------------------


def cut_weak_joins(phased: Phased, min_quality: int) -> Phased:
    """`phased` with a new phase set begun at every join whose quality is below `min_quality`, or is null (P4).

    Nothing is joined, and no row or genotype changes: only `phase_sets` and `phase_quality` (null on the
    first place of a set). A place cut on both sides is a set of its own, which says nothing. A cut join is no
    longer in `joins`. A set is named by its first place's position; where two sets of a contig start at one
    position, the second takes the next number that is no set's name and no phased place's position.
    The result is a facet of its own, linked to the uncut one."""
    if min_quality < 0:
        raise ValueError(f"min_quality must be 0 or more, not {min_quality}")
    facet = _one_facet(phased.loaded, "cut_weak_joins")
    options = {"derived_from": facet["facet_id"], "operation": "cut_weak_joins", "version": PHASE_VERSION, "min_quality": min_quality}
    facet_id = _derived_id(options)
    kept = phased.joins.filter(_true(pl.col("quality") >= min_quality))
    places = phased.sites.filter(_true(pl.col("phased"))).select("row", "chrom", "pos").sort("row")
    starts = places.join(kept.select(pl.col("row_b").alias("row")), on="row", how="anti")
    names = _set_names(starts, places)
    sets = places.join(names, on="row", how="left", maintain_order="left").with_columns(pl.col("_set").forward_fill())
    joins = kept.drop("phase_set").join(sets.select(pl.col("row").alias("row_b"), pl.col("_set").alias("phase_set")), on="row_b", how="left", maintain_order="left").select(JOINS.names())
    changes = sets.rename({"pos": "_pos"}).drop("chrom").join(kept.select(pl.col("row_b").alias("row"), pl.col("quality").alias("_quality")), on="row", how="left", maintain_order="left")
    record = phased.record.model_copy(update={"settings": {**phased.record.settings, "cut_min_quality": str(min_quality)}})

    with cache.spilling(_entry(facet_id), cache.PHASE_SPILL, _VERSIONS, cache.derived_origin(facet, facet_id), _GROUPS) as spill:
        staged = spill.stage / "input.parquet"
        phased.loaded.calls.sink_parquet(staged, row_group_size=SPILL_ROW_GROUP)
        sizes = dict(pl.scan_parquet(staged).group_by("chrom").len().collect().iter_rows())
        files = _write_tables(spill.stage, phased.sites, joins, record)
        key = spill.key([staged, *files["sites"], *files["joins"], *files["record"]], {**facet, "_options": options})
        done = spill.find(key)
        if done is None:
            files["calls"] = _write_calls(spill.stage, facet_id, staged, sizes, changes, _sets_written)
            staged.unlink()
            done = spill.commit(key, files, [])
    return Phased(
        loaded=_derived(phased.loaded, facet, facet_id, done.files("calls"), (), "cut_weak_joins", [], None),
        sites=phased.sites,
        joins=joins,
        record=record,
    )


def _sets_written(rows: pl.DataFrame, changes: pl.DataFrame) -> pl.DataFrame:
    rows = rows.join(changes, on="row", how="left", maintain_order="left")
    got = pl.col("_set").is_not_null()
    if rows.select((got & ((pl.col("pos") != pl.col("_pos")) | ~_true(pl.col("phased").list.all()))).any()).item() or rows["_set"].count() != changes.height:
        raise ValueError("the facet's rows are not the ones its sites and joins describe")
    return rows.with_columns(
        pl.when(got).then(_pair(pl.col("_set"))).otherwise(pl.col("phase_sets")).alias("phase_sets"),
        pl.when(got).then(pl.col("_quality")).otherwise(pl.col("phase_quality")).alias("phase_quality"),
    )


def _set_names(starts: pl.DataFrame, places: pl.DataFrame) -> pl.DataFrame:
    """`row` and `_set` per set start: its position, or a free number where an earlier set of the contig has it."""
    named = starts.with_columns(pl.col("pos").cast(pl.String).alias("_set"), pl.col("pos").cum_count().over("chrom", "pos").alias("_nth"))
    clashes = named.filter(pl.col("_nth") > 1)
    if clashes.is_empty():
        return named.select("row", "_set")
    contigs = clashes["chrom"].unique().to_list()
    taken = {chrom: set(places.filter(pl.col("chrom") == chrom)["pos"].to_list()) for chrom in contigs}
    renamed = []
    for row, chrom, pos in clashes.select("row", "chrom", "pos").iter_rows():
        free = pos + 1
        while free in taken[chrom]:
            free += 1
        taken[chrom].add(free)
        renamed.append((row, str(free)))
    other = pl.DataFrame(renamed, schema={"row": pl.UInt32, "_other": pl.String}, orient="row")
    return named.join(other, on="row", how="left", maintain_order="left").select("row", pl.coalesce("_other", "_set").alias("_set"))


# --- what a rank is worth -------------------------------------------------------------------------------


def fit_join_calibration(
    joins_with_truth: pl.DataFrame, *, engine: str | None = None, engine_version: str | None = None, engine_sha256: str | None = None, panel: str | None = None,
    silence_as_reference: bool | None = None, repeats: int | None = None, min_joins: int = MIN_JOINS,
) -> pl.DataFrame:
    """The `JOIN_CALIBRATION` table measured on joins whose phase is known.

    `joins_with_truth` is `JOINS` with a boolean `right`; a join with `right` null was not scored and one no repeat
    counted has no rank, and neither is read. Joins are counted in cells of distance (`DISTANCE_BANDS`), frequency of the rarer allele
    (`MAF_BANDS`) and share of repeats that agree (`SHARE_BANDS`). A cell's quality is the PHRED value, rounded down, of the
    upper end of its error rate (`error_bound`), so it is what the joins measured can support and no more; null
    below `min_joins`.

    Within one distance and frequency, quality never rises as agreement falls: a cell that would break this, or that has too few joins where one of
    lower agreement has enough, is pooled with its neighbour below. Pooled cells are one row, from the lowest
    share they hold, with their joins together.

    `JOINS` does not say under which protocol it was made, so the caller does: the engine's name, version and digest, the panel (`panel_label`),
    and whether silence was sent as reference. A table that lacks one of them is applied to no run. `repeats` is the number asked for, by default the most any join was counted over."""
    needed = ["agree", "repeats", "distance", "min_maf", "right"]
    missing = [name for name in needed if name not in joins_with_truth.columns]
    if missing:
        raise ValueError(f"joins_with_truth lacks {', '.join(missing)}")
    if min_joins < 1:
        raise ValueError(f"min_joins must be 1 or more, not {min_joins}")
    asked = repeats if repeats is not None else joins_with_truth["repeats"].max()
    scored = joins_with_truth.select(needed).drop_nulls().filter(pl.col("repeats") > 0).with_columns(_share().alias("_share"))
    if scored.filter(pl.col("agree") > pl.col("repeats")).height or (asked is not None and scored.filter(pl.col("repeats") > asked).height):
        raise ValueError("a join is counted over more repeats than were run")
    # Nested, the last band the fall-through: a condition every u32 meets is folded to one value by polars 1.44.
    band: pl.Expr = pl.lit(DISTANCE_BANDS[-1], dtype=pl.UInt32)
    for top in reversed(DISTANCE_BANDS[:-1]):
        band = pl.when(pl.col("distance") <= top).then(pl.lit(top, dtype=pl.UInt32)).otherwise(band)
    cell = [
        band.alias("max_distance"),
        _reached(pl.col("min_maf"), MAF_BANDS).alias("_maf"),
        _reached(pl.col("_share"), SHARE_BANDS).alias("_band"),
    ]
    counts = {tuple(row[:3]): (row[3], row[4]) for row in scored.select(*cell, "right").group_by("max_distance", "_maf", "_band").agg(pl.len(), (~pl.col("right")).sum()).iter_rows()}
    rows = []
    for distance in DISTANCE_BANDS:
        for frequency in range(len(MAF_BANDS)):
            measured = [(share, *counts.get((distance, frequency, index), (0, 0))) for index, share in enumerate(SHARE_BANDS)]
            for share, joins, wrong in _pooled(measured, min_joins):
                rows.append((engine, engine_version, engine_sha256, panel, silence_as_reference, asked, share, distance, MAF_BANDS[frequency], joins, wrong, _phred(joins, wrong, min_joins)))
    return pl.DataFrame(rows, schema=JOIN_CALIBRATION, orient="row")


def _reached(value: pl.Expr, bands: Sequence[float]) -> pl.Expr:
    """The index of the highest band `value` reaches (bands ascend from 0)."""
    return pl.sum_horizontal([(value >= pl.lit(low, dtype=pl.Float32)).cast(pl.Int32) for low in bands]) - 1


def _share() -> pl.Expr:
    return pl.when(pl.col("repeats") > 0).then((pl.col("agree") / pl.col("repeats")).cast(pl.Float32))


def _phred(joins: int, wrong: int, min_joins: int) -> int | None:
    return None if joins < min_joins else math.floor(-10 * math.log10(error_bound(joins, wrong)))


def _pooled(cells: list[tuple[float, int, int]], min_joins: int) -> list[tuple[float, int, int]]:
    """Cells of one distance and frequency by rising share, neighbours pooled until quality never falls as the
    share rises and no unmeasured cell sits above a measured one."""
    held: list[tuple[float, int, int]] = []
    for cell in cells:
        held.append(cell)
        while len(held) > 1:
            (share, joins, wrong), (_, more, more_wrong) = held[-2], held[-1]
            lower, upper = _phred(joins, wrong, min_joins), _phred(more, more_wrong, min_joins)
            if lower is None or (upper is not None and upper >= lower):
                break
            held[-2:] = [(share, joins + more, wrong + more_wrong)]
    return held


def error_bound(joins: int, wrong: int, confidence: float = BOUND) -> float:
    """The one-sided upper bound of an error rate seen as `wrong` of `joins` (Clopper and Pearson's exact binomial
    one): the rate at which so few errors would be seen with chance `1 - confidence`. 1 where nothing was measured."""
    if not 0 <= wrong <= joins:
        raise ValueError(f"{wrong} wrong of {joins} joins")
    if wrong == joins:
        return 1.0
    low, high = wrong / joins, 1.0
    for _ in range(100):
        middle = (low + high) / 2
        if middle in (low, high):
            break
        low, high = (middle, high) if binomial_at_most(joins, wrong, middle) > 1 - confidence else (low, middle)
    return high


def binomial_at_most(n: int, k: int, p: float) -> float:
    """The chance of `k` or fewer of `n` at rate `p`, for `p` at or above `k / n`: the terms are summed down from `k`,
    where they only shrink, until they no longer count."""
    if p >= 1.0:
        return float(k >= n)
    if p <= 0.0:
        return 1.0
    top = math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1) + k * math.log(p) + (n - k) * math.log1p(-p)
    total = term = 1.0
    for i in range(k, 0, -1):
        term *= i * (1 - p) / ((n - i + 1) * p)
        total += term
        if term < total * 1e-17:
            break
    return min(1.0, math.exp(top) * total)


def panel_label(panel: Panel) -> str:
    """The panel as a calibration names it: a person left out of it changes its digest, not what was measured on it."""
    return f"{panel.name} {panel.release}"


def _calibration(table: pl.DataFrame) -> pl.DataFrame:
    missing = [name for name in JOIN_CALIBRATION.names() if name not in table.columns]
    if missing:
        raise ValueError(f"the calibration lacks {', '.join(missing)}")
    table = table.select(JOIN_CALIBRATION.names()).cast(dict(JOIN_CALIBRATION)).sort(*_PROTOCOL, *_CELL, nulls_last=True)
    if table.select(*_PROTOCOL, *_CELL).is_duplicated().any():
        raise ValueError("the calibration states one cell of one protocol more than once; which quality holds cannot be told")
    return table


def _cells_for(calibration: pl.DataFrame, engine: Engine, panel: Panel, silence_as_reference: bool, repeats: int) -> pl.DataFrame:
    """The calibration's rows measured under this run's protocol."""
    protocol = dict(zip(_PROTOCOL, (engine.name, engine.version, engine.sha256, panel_label(panel), silence_as_reference, repeats), strict=True))
    return calibration.filter(pl.all_horizontal(_true(pl.col(name) == value) for name, value in protocol.items()))


def join_cells(joins: pl.DataFrame, calibration: pl.DataFrame) -> pl.DataFrame:
    """Per row of `joins` (`JOINS`, in its order) the cell of `calibration` it belongs to: `cell`, the index of that row of
    `calibration` as given, and its `quality`.

    A join is in the cell with the smallest `max_distance` that holds it, then the highest `min_maf` and then the highest
    `min_agree_share` it reaches. `cell` is null where no cell holds the join or no repeat ranked it; `quality` is null there and where its cell
    states none. `calibration` is a `JOIN_CALIBRATION` table of one protocol; one of several, or one that states a cell twice, is refused."""
    _calibration(calibration)
    if calibration.select(_PROTOCOL).n_unique() > 1:
        raise ValueError("the calibration holds more than one protocol; choose the rows of one")
    cells = calibration.with_row_index("_cell").sort(_CELL, descending=[False, True, True])
    share, cell, quality = _share(), pl.lit(None, dtype=pl.UInt32), pl.lit(None, dtype=pl.UInt16)
    for row in reversed(cells.rows(named=True)):
        holds = _true(
            (pl.col("distance") <= row["max_distance"])
            & (pl.col("min_maf") >= pl.lit(row["min_maf"], dtype=pl.Float32))
            & (share >= pl.lit(row["min_agree_share"], dtype=pl.Float32))
        )
        cell = pl.when(holds).then(pl.lit(row["_cell"], dtype=pl.UInt32)).otherwise(cell)
        quality = pl.when(holds).then(pl.lit(row["quality"], dtype=pl.UInt16)).otherwise(quality)
    # Beside the joins' own columns, so that a table without rows gives as many nulls as there are joins.
    return joins.select("distance", "min_maf", "agree", "repeats").with_columns(cell.alias("cell"), quality.alias("quality")).select("cell", "quality")
