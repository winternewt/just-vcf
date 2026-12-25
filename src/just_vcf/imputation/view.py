"""A chip facet run through an engine, and the reading of each place afterwards (RM366).

`impute_chip` does the runs, `joined_view` reads off one place after another, and `imputed_facet` turns the engine's rows into
a facet. This text is about the reading: whether the chip, the engine or nobody speaks for an alternate allele (C3, C4).

The chip comes first. Its valid calls make two sorts of statement:

- *about one allele*: how many copies a call shows of each allele in it. A call of the reference alone states none of the
  alternate its probe tests, and none of the panel record it was sent on.
- *about a place*: a call with an allele other than the reference has used up what the probe could see, so any further
  alternate of that kind there has no copies. Base changes are one kind, insertions and deletions the other.

A place either sort covers is `measured`. The engine is asked about the rest, and speaks for the records of the panel on
contigs that ran: `imputed`. What is left is `not_visible`, with the first reason that fits:

| Reason | When |
|---|---|
| `chromosome_not_imputed` | the panel has the record, or nothing on a contig that was skipped, and no run finished there; the detail says why |
| `tested_allele_unknown` | the chip saw the reference alone at a probe whose alternate nobody has told us |
| `not_in_panel` | any other place |

An engine's value for something the chip states is therefore never handed out, and a missing row is no statement at all.

**One variant, one answer.** An insertion or deletion in a repeat can be written at several positions, and any allele with
more reference around it than it needs. Alleles are compared by `markers.allele_keys`, never by their text, so every spelling
gets the same state. Moving one through a repeat takes the reference sequence: pass `reference`. Without it only
the surplus bases are taken off, and the run record says how many calls that concerns. A panel may itself hold one variant as several
records. The one that comes first in the panel then answers for every spelling, the other records' own included. Where their
probabilities are farther apart than one unit of the last printed decimal, which rounding alone can put between them, the
engine contradicts itself: the place stays `imputed`, with no probability, chance or Q, and `Imputed.contradicted` counts such variants.

**A marker of unknown kind answers nothing.** A lift that dropped the file's codes leaves a call of one reference base that may be a base
probe's or an insertion probe's. `fit_markers` calls it unresolved, so its place is read as if the chip had been silent, for both
kinds, and `note` says that a marker was there. No base change is measured by it.

**"Reference" is a claim about every allele.** A record of A and C says how likely a copy of C is. No copy of C can still
be a G. So `chance_reference` is given only where nothing else can stand in the record's span: every other panel record that
overlaps it is printed with certainty as absent, and the chip shows no other allele there. Elsewhere it is null.

**`may_state_chance` has three answers**, a deliberate refinement of a yes or no: null where there is no chance to state (a measured place, one
that is not visible, or a variant the engine contradicts itself on), so that false always means that a chance exists and is held back, with its reason.

X, Y and MT are not run yet: `sex_chromosome_copies`.
"""

import hashlib
import logging
from collections.abc import Collection, Iterable, Mapping
from pathlib import Path
from typing import NamedTuple

import polars as pl
from pydantic import BaseModel, ConfigDict, Field

from just_vcf.cache import file_sha256
from just_vcf.imputation import state_imputed_from
from just_vcf.imputation.contract import (
    HAPLOTYPE_PROBABILITIES,
    ENGINE_ROWS,
    JOINED_VIEW,
    AlleleKind,
    ContigRun,
    ContigState,
    Engine,
    EngineError,
    EngineJob,
    EngineResult,
    FailureReason,
    FrequencyBand,
    MarkerReason,
    NotVisibleReason,
    Panel,
    PanelContig,
    PlaceState,
    RunRecord,
    WhyNoChance,
)
from just_vcf.imputation.engine_io import check_engine_rows
from just_vcf.imputation.genetic_map import GeneticMap
from just_vcf.imputation.markers import MarkerFit, allele_keys, fit_markers, panel_contig, tested_alleles
from just_vcf.imputation.quality import chance_of, frequency_band, phred
from just_vcf.imputation.runner import job_folder
from just_vcf.loading import Loaded
from just_vcf.reference import ReferenceStore
from just_vcf.rows import load_rows
from just_vcf.schema import CALLS, CONTIG_RANK, FACETS, CallsetType, PhaseSetKind, canonical_chrom, canonical_chrom_expr, canonical_order
from just_vcf.site_genotypes import AUTOSOMES

logger = logging.getLogger(__name__)

NOT_IMPUTED_YET = ("X", "Y", "MT")
"""Contigs no run is made for, whatever the panel holds."""

ENGINE_ESTIMATE = "engine_estimate"
"""`quality_origin` of the engine's own site quality, estimated from one person (C6)."""

NO_LIMITS = "the share of markers that disagree with the panel and the number of usable markers are counted, not checked against a limit: none is set yet"
"""On every record until the limits of A7 are measured."""

_ALLELE = ["chrom", "pos", "ref", "alt"]
_PLACE = ["chrom", "pos", "_kind"]
_KEY = ["chrom", "key_pos", "key_ref", "key_alt"]
_KINDS = [kind.value for kind in AlleleKind]
_BASES = r"^[ACGT]+$"
_FARTHEST_SHIFT = 10_000
"""Bases within which the records that can answer a place asked about are looked for: no spelling of it stands farther away."""
_ENGINE_NEVER_RAN = frozenset({FailureReason.ENGINE_NOT_FOUND, FailureReason.ENGINE_CHANGED, FailureReason.INPUT_INVALID, FailureReason.NO_ISOLATION})
"""Reasons an adapter gives before it starts its program. `too_few_markers` can be either: `_never_ran`."""
NOT_RUN = "not_run"
"""In `RunRecord.markers`: markers that fit a panel record on a contig no engine was started for."""
_DUPLICATES = [MarkerReason.DUPLICATE_UNCALLED.value, MarkerReason.DUPLICATE_SAME.value, MarkerReason.DUPLICATE_CONFLICT.value]
_NOT_CARRIED = ["INFO/IMP", "FORMAT/AP1", "FORMAT/AP2"]
"""What an engine's row holds and `calls` has no column for, spelled as a VCF load lists its `dropped_fields`."""

CHIP_ALLELES = pl.Schema(
    {
        "source_row": pl.UInt32,
        "ref": pl.String,
        "called": pl.List(pl.String),
        "tested": pl.List(pl.String),
    }
)
"""What the marker report cannot say of a marker that was not sent, one row per row of the report: the reference
allele, the alleles read, and the alternates the chip tests there (empty where not known).
It holds genotypes, as the report does."""


class Imputed(BaseModel):
    """What `impute_chip` made. It holds the person's genotypes: it stays with the person's files."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    fit: MarkerFit
    """The fit of the whole facet. Its `sent` says that a marker fits a record, also on a contig that was not run: `record.markers`
    counts what an engine was given."""
    alleles: pl.DataFrame
    """`CHIP_ALLELES`."""
    rows: pl.DataFrame
    """`ENGINE_ROWS`: every record the engine returned, sent ones included, as printed."""
    haplotypes: pl.DataFrame
    """`HAPLOTYPE_PROBABILITIES`, the same records. Which copy is first is arbitrary and may switch along a contig."""
    failed: dict[str, FailureReason]
    """Each contig that was not imputed, and why. One the caller left out is not here."""
    record: RunRecord
    reference: ReferenceStore | None = Field(default=None, repr=False)
    """The store the markers were fitted with, which `joined_view` compares alleles by unless it is given another."""
    contradicted: int = 0
    """Variants the panel holds as more than one record whose printed probabilities disagree: `joined_view` gives no chance for them."""
    collection: str | None = None
    """The digest of the collection in it that the facet's REF was read from."""


# --- the run ----------------------------------------------------------------------------------------


def impute_chip(
    loaded: Loaded,
    panel: Panel,
    engine: Engine,
    *,
    genetic_map: GeneticMap,
    seed: int,
    contigs: Iterable[str] | None = None,
    threads: int = 1,
    memory_gb: float = 8.0,
    folder: Path | None = None,
    reference: ReferenceStore | None = None,
) -> Imputed:
    """One array facet imputed from `panel` by `engine`, one run per autosome of the panel, or of `contigs`.

    The facet is on the panel's assembly with its REF read (`resolve_ref`); it is not changed (A8). A contig whose run
    fails is recorded with its reason and the others stand (B5). Job folders are made under `folder` (default: the
    runner's own choice) and removed on success and on failure (B6). `reference` is the store the facet's REF was read from:
    with it an insertion or deletion written elsewhere in a repeat still meets its panel record.

    Refused with `ValueError`: an engine that gives no per-haplotype probabilities (B8), a facet that is not one array
    facet, one on another assembly or with no REF read, and a contig the panel lacks.
    """
    if not engine.gives_haplotype_probabilities:
        raise ValueError(f"{engine.name} gives no per-haplotype probabilities, which imputing a chip needs (B8)")
    facet = _array_facet(loaded, panel)
    calls = canonical_order(loaded.calls).select("chrom", "pos", "ids", "ref", "gt_alleles").with_columns(panel_contig().alias("chrom")).collect()
    if calls["ref"].null_count() == calls.height:
        raise ValueError("no row of the facet has a REF read from its assembly; run resolve_ref on it first")
    wanted = _wanted(panel, contigs)

    sites = pl.read_parquet(panel.sites)
    tested = tested_alleles(loaded)
    fit = fit_markers(loaded, sites, tested=tested, reference=reference)
    alleles = _chip_alleles(calls, fit.report, tested)

    runs: list[ContigRun] = []
    results: dict[str, EngineResult] = {}
    maps: dict[str, str] = {}
    for chrom in wanted:
        run, result, map_digest = _run_contig(
            panel.contigs[chrom],
            engine,
            target=fit.target.filter(pl.col("chrom") == chrom),
            sites=sites.filter(pl.col("chrom") == chrom),
            genetic_map=genetic_map,
            seed=seed,
            threads=threads,
            memory_gb=memory_gb,
            folder=folder,
        )
        runs.append(run)
        if map_digest is not None:
            maps[f"genetic_map:{chrom}"] = map_digest
        if result is not None:
            results[chrom] = result
        logger.info("contig %s: %s, %d sent, %d returned", chrom, run.state.value, run.sent, run.returned)
    runs += [ContigRun(chrom=chrom, state=ContigState.FAILED, reason=FailureReason.SEX_CHROMOSOME_COPIES) for chrom in NOT_IMPUTED_YET]

    rows = pl.concat([ENGINE_ROWS.to_frame(), *(result.rows.select(ENGINE_ROWS.names()) for result in results.values())])
    failed = {run.chrom: run.reason for run in runs if run.reason is not None}
    # One engine under one set of settings prints one precision; a file whose every value is 0 or 1 shows fewer.
    decimals = max((result.decimals for result in results.values() if result.decimals is not None), default=None)
    contradicted = _one_per_variant(_Keys(reference, facet["ref_seqcol_digest"]).of(rows), decimals).filter("_contradicted").height
    record = RunRecord(
        purpose="impute",
        facet_id=facet["facet_id"],
        facet_sha256=facet["source_sha256"],
        chip=facet["chip"],
        chip_basis=facet["chip_basis"],
        engine=engine.name,
        engine_version=engine.version,
        engine_sha256=engine.sha256,
        settings=_settings(results),
        seed=seed,
        threads=threads,
        panel=panel.name,
        panel_release=panel.release,
        panel_digest=panel.digest,
        datasets=maps,
        markers=_marker_counts(fit, runs),
        contigs=tuple(runs),
        decimals=decimals,
        warnings=(NO_LIMITS, *_spelling_warning(fit, reference), *_contradiction_warning(contradicted), *(f"contig {chrom} was not imputed: {reason.value}" for chrom, reason in failed.items())),
    )
    return Imputed(fit=fit, alleles=alleles, rows=rows, haplotypes=rows.select(HAPLOTYPE_PROBABILITIES.names()), failed=failed, record=record, reference=reference, contradicted=contradicted, collection=facet["ref_seqcol_digest"])


def _marker_counts(fit: MarkerFit, runs: list[ContigRun]) -> dict[str, int]:
    """`fit.totals()` with `sent` cut down to what an engine was given, and the rest of it under `NOT_RUN`: the counts still add up."""
    totals, given = fit.totals(), sum(run.sent for run in runs)
    return {**totals, "sent": given, NOT_RUN: totals["sent"] - given}


def _spelling_warning(fit: MarkerFit, reference: ReferenceStore | None) -> tuple[str, ...]:
    valid = fit.report.filter("valid_call").select("source_row")
    count = fit.places.filter(pl.col("kind") == AlleleKind.INDEL.value).join(valid, on="source_row", how="semi").height
    if reference is not None or not count:
        return ()
    return (f"{count} insertion or deletion call(s) were compared without the reference sequence: one written elsewhere in a repeat is taken for another variant",)


def _contradiction_warning(count: int) -> tuple[str, ...]:
    return (f"{count} variant(s) stand in the panel as more than one record, with probabilities that disagree: no chance is given for them",) if count else ()


def _never_ran(error: EngineError) -> bool:
    """Whether the engine was refused before it started. A program's own complaint of too few markers has its failure as the cause."""
    return error.reason in _ENGINE_NEVER_RAN or (error.reason is FailureReason.TOO_FEW_MARKERS and error.__cause__ is None)


def _run_contig(
    contig: PanelContig,
    engine: Engine,
    *,
    target: pl.DataFrame,
    sites: pl.DataFrame,
    genetic_map: GeneticMap,
    seed: int,
    threads: int,
    memory_gb: float,
    folder: Path | None,
) -> tuple[ContigRun, EngineResult | None, str | None]:
    """One contig's run: its record, the checked result (None where it failed) and the digest of the map it used.

    The one place for resuming and retrying (B3, B5): a finished contig would be returned before the job is made, and
    `out_of_memory` would come round again here with a smaller `window_cm`. Neither is built.
    """
    if target.is_empty():
        return ContigRun(chrom=contig.chrom, state=ContigState.FAILED, reason=FailureReason.TOO_FEW_MARKERS), None, None
    map_digest = None
    try:
        with job_folder(folder) as job:
            map_path = job / "genetic_map.txt"
            genetic_map.write(map_path, contig.chrom, engine.map_format, contig.contig_name)
            map_digest = file_sha256(map_path)
            result = engine.run(
                EngineJob(
                    panel=contig, target=target, genetic_map=map_path, folder=job, impute=True, seed=seed, threads=threads, memory_gb=memory_gb,
                    sites=sites,
                )
            )
            _refuse_broken_promises(result.rows)
            check_engine_rows(result.rows, sites, result.decimals, need_haplotypes=True)
            output = file_sha256(result.vcf) if result.vcf.is_file() else None
    except EngineError as error:
        logger.warning("contig %s was not imputed: %s", contig.chrom, error.reason.value)
        given = 0 if _never_ran(error) else target.height
        return ContigRun(chrom=contig.chrom, state=ContigState.FAILED, reason=error.reason, sent=given), None, map_digest
    run = ContigRun(
        chrom=contig.chrom, state=ContigState.DONE, sent=target.height, returned=result.rows.height, runs=(result.run,), output_sha256=output
    )
    return run, result, map_digest


def _refuse_broken_promises(rows: pl.DataFrame) -> None:
    """What this module rests on, whatever the adapter checked: a filled place is marked so, and has every
    probability. Either one missing fails the contig, never leaving a best guess (B8)."""
    filled = ~pl.col("sent")
    unmarked, bare = rows.select(
        (filled & ~pl.col("imputed").fill_null(False)).sum().alias("unmarked"),
        (filled & pl.any_horizontal(pl.col(name).is_null() for name in ("gp0", "gp1", "gp2", "ap1", "ap2"))).sum().alias("bare"),
    ).row(0)
    if unmarked or bare:
        raise EngineError(FailureReason.ENGINE_OUTPUT_INVALID, f"{unmarked} filled record(s) not marked imputed, {bare} without all their probabilities")


def _array_facet(loaded: Loaded, panel: Panel) -> dict:
    facets = loaded.facets.collect()
    if facets.height != 1:
        raise ValueError(f"impute_chip takes one facet; this Loaded holds {facets.height}")
    facet = facets.row(0, named=True)
    if facet["callset_type"] != CallsetType.ARRAY.value:
        raise ValueError(f"impute_chip takes an array facet; this one's callset_type is {facet['callset_type']}")
    if facet["assembly_label"] != panel.assembly_label:
        raise ValueError(f"the facet is on {facet['assembly_label'] or 'an unknown assembly'} and the panel on {panel.assembly_label}; lift the facet first")
    return facet


def _wanted(panel: Panel, contigs: Iterable[str] | None) -> list[str]:
    """The autosomes to run, in contig order."""
    names = set(panel.contigs) if contigs is None else set(pl.DataFrame({"chrom": [canonical_chrom(name) for name in contigs]}, schema={"chrom": pl.String}).select(panel_contig()).to_series())
    names -= set(NOT_IMPUTED_YET)
    if missing := sorted(names - set(panel.contigs)):
        raise ValueError(f"the panel holds no contig {', '.join(missing)}")
    if other := sorted(names - AUTOSOMES):
        raise ValueError(f"only autosomes are imputed, not {', '.join(other)}")
    return sorted(names, key=lambda name: CONTIG_RANK[name])


def _settings(results: Mapping[str, EngineResult]) -> dict[str, str]:
    """Every setting the engine ran with: under its own name where all contigs agree, else once per contig."""
    names = sorted({name for result in results.values() for name in result.settings})
    out: dict[str, str] = {}
    for name in names:
        values = {chrom: result.settings[name] for chrom, result in results.items() if name in result.settings}
        if len(values) == len(results) and len(set(values.values())) == 1:
            out[name] = next(iter(values.values()))
        else:
            out |= {f"{name}[{chrom}]": value for chrom, value in values.items()}
    return out


# --- what the chip read -------------------------------------------------------------------------------


def _kind_of(ref: pl.Expr, alt: pl.Expr) -> pl.Expr:
    """`AlleleKind` by the alleles' lengths: a base change is one base for one base."""
    return pl.when((ref.str.len_chars() == 1) & (alt.str.len_chars() == 1)).then(pl.lit(AlleleKind.SNV.value)).otherwise(pl.lit(AlleleKind.INDEL.value))


def _chip_alleles(calls: pl.DataFrame, report: pl.DataFrame, tested: pl.DataFrame | None) -> pl.DataFrame:
    """`CHIP_ALLELES` for `report`, from the facet's own rows. `tested` holds `source_row` and `alt`, one row per
    alternate a marker tests; None where the chip's tested alleles are not known."""
    calls = calls.with_row_index("source_row").with_columns(pl.col("source_row").cast(pl.UInt32))
    keys = ["source_row", "chrom", "pos", "ids"]
    if not calls.select(keys).equals(report.sort("source_row").with_columns(panel_contig().alias("chrom")).select(keys)):
        raise ValueError("the marker report's rows are not the facet's rows in canonical order; its source_row cannot be read")
    if tested is None:
        listed = pl.DataFrame(schema={"source_row": pl.UInt32, "tested": pl.List(pl.String)})
    else:
        if missing := {"source_row", "alt"} - set(tested.columns):
            raise ValueError(f"the tested alleles have no column {', '.join(sorted(missing))}")
        listed = (
            tested.filter(pl.col("alt").is_not_null())
            .group_by("source_row")
            .agg(pl.col("alt").unique().sort().alias("tested"))
            .with_columns(pl.col("source_row").cast(pl.UInt32))
        )
    return (
        calls.join(listed, on="source_row", how="left", maintain_order="left")
        .select(
            "source_row",
            pl.col("ref").str.to_uppercase(),
            pl.col("gt_alleles").alias("called"),
            pl.col("tested").fill_null(pl.lit([], dtype=pl.List(pl.String))),
        )
    )


class _Keys(NamedTuple):
    """`allele_keys` with the store and collection to move insertions and deletions along, where there are any."""

    reference: ReferenceStore | None
    collection: str | None

    def of(self, frame: pl.DataFrame) -> pl.DataFrame:
        """`frame` with `_KEY`: an allele that has no key, being no plain sequence, is its own. So is one that is written as
        short and as far left as it can be, which its bases show: a panel's records mostly are, and need no working out one by one."""
        ref, alt = pl.col("ref"), pl.col("alt")
        short = pl.min_horizontal(ref.str.len_chars(), alt.str.len_chars()) == 1
        own = (ref.str.tail(1) != alt.str.tail(1)) & (short | (ref.str.head(1) != alt.str.head(1))) & ref.str.contains(_BASES) & alt.str.contains(_BASES)
        rows = frame.with_row_index("_row").with_columns(own.fill_null(False).alias("_own"))
        itself = [pl.col(name).alias(key) for key, name in zip(_KEY[1:], _ALLELE[1:], strict=True)]
        worked = allele_keys(rows.filter(~pl.col("_own")), self.reference, collection=self.collection)
        worked = worked.with_columns(pl.coalesce(key, name).alias(key) for key, name in zip(_KEY[1:], _ALLELE[1:], strict=True))
        columns = ["_row", *frame.columns, *_KEY[1:]]
        return pl.concat([rows.filter("_own").with_columns(itself).select(columns), worked.select(columns)]).sort("_row").drop("_row")


class _Chip(NamedTuple):
    """What the chip states, by comparison key. `named` holds the alleles as the chip or its panel record spells them."""

    named: pl.DataFrame
    """`chrom`, `pos`, `ref`, `alt`, the key, `_copies`: every allele a valid call says something of."""
    alleles: pl.DataFrame
    """One row per key: `_copies` and `_by`, the call it rests on; `_copies` null where calls disagree. `_given`: it was sent."""
    places: pl.DataFrame
    """`chrom`, `pos`, `_kind`, `_read`: where a call showed another allele than the reference, so every further one has no copies."""
    untold: pl.DataFrame
    """`chrom`, `pos`, `_kind`: the reference alone was read, and which alternate is tested is not known."""
    references: pl.DataFrame
    """`chrom`, `pos`, `_held`: the reference allele at each valid call."""
    notes: pl.DataFrame
    """`chrom`, `pos`, `_kind`, `_note`: why the marker there was not sent."""


def _either_kind(frame: pl.DataFrame) -> pl.DataFrame:
    """A row whose kind is not known stands for both: here for a note, or a place it cannot answer, never for a measured one."""
    kinds = pl.when(pl.col("_kind").is_null()).then(pl.lit(_KINDS)).otherwise(pl.concat_list("_kind"))
    return frame.with_columns(kinds.alias("_kind")).explode("_kind", empty_as_null=False)


def _chip_statements(imputed: Imputed, keys: _Keys) -> _Chip:
    rows = imputed.fit.report.select(
        "source_row", panel_contig().alias("chrom"), "pos", "call", "sent", pl.col("reason").cast(pl.String), "valid_call"
    ).join(
        imputed.alleles.select("source_row", pl.col("ref").alias("_ref"), "called", "tested"), on="source_row", how="left", maintain_order="left"
    ).join(imputed.fit.places.select("source_row", pl.col("kind").cast(pl.String).alias("_kind")), on="source_row", how="left", maintain_order="left")  # fmt: skip
    # The marker that stands for its group first: the one sent, else the one judged, before its duplicates.
    rows = rows.sort(~pl.col("sent"), pl.col("reason").is_in(_DUPLICATES).fill_null(False), "source_row").with_row_index("_rank")
    conflicts = rows.filter(pl.col("reason") == MarkerReason.DUPLICATE_CONFLICT.value).select(_PLACE)
    valid = rows.filter("valid_call").join(conflicts, on=_PLACE, how="anti", maintain_order="left")
    valid = valid.with_columns(pl.col("called").list.drop_nulls().list.eval(pl.element().str.to_uppercase()).alias("called"))
    other = pl.col("alt") != pl.col("ref")
    base = ["_rank", "chrom", "pos", "call", "_kind"]
    shown = (
        valid.select(*base, pl.col("_ref").alias("ref"), pl.col("called").alias("alt")).explode("alt", empty_as_null=False).filter(other)
        .group_by([*base, "ref", "alt"], maintain_order=True).agg(pl.len().cast(pl.UInt8).alias("_copies"))
    )  # fmt: skip
    plain = valid.join(shown, on="_rank", how="anti", maintain_order="left")
    tested = (
        valid.select(*base, pl.col("_ref").alias("ref"), pl.col("tested").alias("alt")).explode("alt", empty_as_null=False).filter(other)
        .join(shown, on=["_rank", "alt"], how="anti", maintain_order="left")
    )  # fmt: skip
    # The record sent may stand at another position than the marker.
    target = imputed.fit.target.select("source_row", "pos", "ref", "alt", pl.col("copies").alias("_copies"), pl.lit(True).alias("_given"))
    given = valid.drop("pos").join(target, on="source_row", how="inner", maintain_order="left").select(*base, "ref", "alt", "_copies", "_given")
    long = pl.concat(
        [
            given,
            shown.with_columns(pl.lit(False).alias("_given")),
            tested.with_columns(pl.lit(0, dtype=pl.UInt8).alias("_copies"), pl.lit(False).alias("_given")),
        ]
    ).sort("_rank", "_given", "alt", descending=[False, True, False])
    long = keys.of(long)

    first = pl.col("_copies").first()
    settled = pl.col("_given").any() | (pl.col("_copies").n_unique() == 1)
    ordered = long.sort(~pl.col("_given"), "_rank", maintain_order=True)
    alleles = ordered.group_by(_KEY, maintain_order=True).agg(
        pl.when(settled).then(first).alias("_copies"), pl.col("call").first().alias("_by"), pl.col("_given").any(), pl.lit(True).alias("_stated")
    )

    # A call written elsewhere in a repeat speaks for the place its alleles are compared at as well as for its own.
    at_key = _kind_of(pl.col("key_ref"), pl.col("key_alt")).alias("_kind")
    seen = long.filter(pl.col("_copies") > 0)
    places = pl.concat([seen.select("_rank", *_PLACE, "call"), seen.select("_rank", "chrom", pl.col("key_pos").alias("pos"), at_key, "call")])
    places = places.sort("_rank", maintain_order=True).unique(_PLACE, keep="first", maintain_order=True).select(*_PLACE, pl.col("call").alias("_read"))
    untold = _either_kind(plain.join(long, on="_rank", how="anti", maintain_order="left").select(_PLACE)).unique(maintain_order=True)

    moved = long.join(rows.filter(~pl.col("sent")).select("_rank", "reason"), on="_rank", how="inner", maintain_order="left")
    unsent = pl.concat([rows.filter(~pl.col("sent")).select("_rank", *_PLACE, "reason"), moved.select("_rank", "chrom", pl.col("key_pos").alias("pos"), at_key, "reason")])
    notes = (
        _either_kind(unsent.sort("_rank", maintain_order=True)).join(rows.filter("sent").select(_PLACE), on=_PLACE, how="anti", maintain_order="left")
        .unique(_PLACE, keep="first", maintain_order=True).select(*_PLACE, pl.col("reason").alias("_note"))
    )  # fmt: skip
    return _Chip(named=long.select(*_ALLELE, *_KEY[1:], "_copies"), alleles=alleles, places=places, untold=untold, references=valid.select("chrom", "pos", pl.col("_ref").alias("_held")), notes=notes)


# --- the joined view ----------------------------------------------------------------------------------


def joined_view(
    imputed: Imputed,
    sites: pl.DataFrame,
    *,
    asked: pl.DataFrame | None = None,
    passed: Mapping[str, Collection[FrequencyBand | str]] | None = None,
    reference: ReferenceStore | None = None,
) -> pl.DataFrame:
    """`JOINED_VIEW`: one row per position and alternate, in exactly one state each (C4); the module docstring says which.

    `sites` is the panel's site table (`PANEL_SITES`). `asked` holds `chrom`, `pos`, `ref` and `alt`; the answer keeps its
    order, one row per distinct pair. Left out, every record of `sites` is asked about, and every alternate a valid call
    of the chip shows or is known to test, in contig and position order. A marker that shows the reference alone,
    outside the panel and with no known tested alternate, names no alternate: it is in the marker report, and a caller
    who asks for an alternate there is told `tested_allele_unknown`.

    `passed` is the outcome of a test: chip → the frequency bands whose chances were found to hold (D4). A chip that is
    not in it, or not known, gives `chip_not_passed`; with the default no chip has passed. `may_state_chance` and
    `why_no_chance` are null where no chance arises: a measured place, one that is not visible, and a variant that several records of
    the panel answer for in different ways.

    `reference` is the assembly's sequence, by which two spellings of one insertion or deletion are known for one; left out,
    the one `impute_chip` was given. A place keeps the spelling it was asked by, whichever record answers.

    `q_corrected` is null (no correction exists), and so is `chance_words`. `quality` is the engine's own estimate.

    Refused with `ValueError`, with counts only: a pair whose REF and ALT are the same or missing, one whose REF disagrees with
    the panel's or the chip's reference at the position, an engine record with no probabilities, and a place that was
    sent but that no valid call answers for.
    """
    keys = _Keys(imputed.reference if reference is None else reference, imputed.collection)
    chip = _chip_statements(imputed, keys)
    known = sites.select(*_ALLELE, "ac", "an").with_row_index("_record")
    wanted = None if asked is None else _asked_pairs(asked)
    if wanted is not None:
        known = _near(known, wanted)
    known = keys.of(known)
    pairs = _every_pair(known, chip) if wanted is None else keys.of(wanted)

    engine = imputed.rows.select(*_ALLELE, pl.col("sent").alias("_sent"), "gp0", "gp1", "gp2", "engine_r2")
    records = known.join(engine, on=_ALLELE, how="left", maintain_order="left")
    if records.height != known.height or records.select(pl.struct(_ALLELE).is_duplicated().any()).item():
        raise ValueError("the site table or the engine's rows repeat a record")
    _refuse_other_reference(pairs, known, chip)
    contigs = pl.DataFrame(
        [(run.chrom, run.state is ContigState.DONE, run.reason.value if run.reason else None) for run in imputed.record.contigs],
        schema={"chrom": pl.String, "_done": pl.Boolean, "_failure": pl.String},
        orient="row",
    )
    rows = (
        pairs.join(_one_per_variant(records, imputed.record.decimals), on=_KEY, how="left", maintain_order="left")
        .join(_crowded(records, chip).drop("chrom", "_sent"), on="_record", how="left", maintain_order="left")
        .join(contigs, on="chrom", how="left", maintain_order="left")
        .join(chip.alleles, on=_KEY, how="left", maintain_order="left")
        .with_columns(_kind_of(pl.col("key_ref"), pl.col("key_alt")).alias("_kind"))
    )
    at_key = {"left_on": ["chrom", "key_pos", "_kind"], "right_on": _PLACE, "how": "left", "maintain_order": "left"}
    here = {"on": _PLACE, "how": "left", "maintain_order": "left"}
    untold = chip.untold.with_columns(pl.lit(True).alias("_untold"))
    rows = (
        rows.join(chip.places, **at_key)
        .join(untold, **here).join(untold.rename({"_untold": "_untold_at_key"}), **at_key)
        .join(chip.notes, **here).join(chip.notes.rename({"_note": "_note_at_key"}), **at_key)
    )  # fmt: skip
    if rows.height != pairs.height:
        raise RuntimeError(f"{pairs.height} pairs gave {rows.height} rows")

    rows = _answered(rows, sites["chrom"].unique().to_list())
    _refuse_unusable(rows)
    return _view_columns(rows, imputed.record, passed)


def _near(records: pl.DataFrame, places: pl.DataFrame) -> pl.DataFrame:
    """The records, in their order, within `_FARTHEST_SHIFT` bases of a place, and some a little farther."""
    block = pl.col("pos").cast(pl.Int64) // _FARTHEST_SHIFT
    around = places.select("chrom", pl.concat_list(block + step for step in (-1, 0, 1)).alias("_block")).explode("_block", empty_as_null=False).unique()
    return records.with_columns(block.alias("_block")).join(around, on=["chrom", "_block"], how="semi", maintain_order="left").drop("_block")


def _one_per_variant(records: pl.DataFrame, decimals: int | None) -> pl.DataFrame:
    """One row per key of `records` (the panel's, or an engine's rows of them, in the panel's order): the first record's own number
    where it has one, whether any of them was sent, and `_contradicted`, whether their probabilities differ by more than one printed unit."""
    unit = 10.0**-decimals if decimals else 0.0
    apart = [pl.col(name).cast(pl.Float64).max() - pl.col(name).cast(pl.Float64).min() > unit + 1e-6 for name in ("gp0", "gp1", "gp2")]
    first = [pl.col("_record").first(), pl.col("_sent").any()] if "_record" in records.columns else []
    return records.group_by(_KEY, maintain_order=True).agg(*first, pl.any_horizontal(apart).fill_null(False).alias("_contradicted"))


def _crowded(records: pl.DataFrame, chip: _Chip) -> pl.DataFrame:
    """`records` with `_crowded`: whether another allele than the record's two may stand in its span. That is another
    record overlapping it that is not printed as certainly absent, or an allele the chip shows."""
    end = pl.col("pos").cast(pl.Int64) + pl.col("ref").str.len_chars().cast(pl.Int64) - 1
    start = pl.col("pos").cast(pl.Int64)
    possible = (pl.col("gp0") < 1 - 1e-6).fill_null(True)
    spans = records.select("_record", "chrom", start.alias("start"), end.alias("end"), possible.alias("possible"))
    shown = chip.named.filter(pl.col("_copies") > 0).select("chrom", start.alias("start"), end.alias("end"))
    counted = []
    for (chrom,), part in spans.partition_by("chrom", as_dict=True, maintain_order=True).items():
        for others, own in ((part.filter("possible"), part["possible"].cast(pl.Int64)), (shown.filter(pl.col("chrom") == chrom), 0)):
            # Those that start by this end, less those that are over before this start.
            begun = others["start"].sort().search_sorted(part["end"], side="right").cast(pl.Int64)
            over = others["end"].sort().search_sorted(part["start"], side="left").cast(pl.Int64)
            counted.append(part.select("_record", (begun - over - own > 0).alias("_crowded")))
    if not counted:
        return records.with_columns(pl.lit(None, dtype=pl.Boolean).alias("_crowded"))
    either = pl.concat(counted).group_by("_record").agg(pl.col("_crowded").any())
    return records.drop(*_KEY[1:], "pos", "ref", "alt").join(either, on="_record", how="left", maintain_order="left")


def _asked_pairs(asked: pl.DataFrame) -> pl.DataFrame:
    if missing := [name for name in _ALLELE if name not in asked.columns]:
        raise ValueError(f"asked has no column {', '.join(missing)}")
    pairs = asked.select(
        canonical_chrom_expr("chrom").alias("chrom"), pl.col("pos").cast(pl.UInt32), pl.col("ref").cast(pl.String).str.to_uppercase(), pl.col("alt").cast(pl.String).str.to_uppercase()
    ).with_columns(panel_contig().alias("chrom"))
    bad = pairs.select((pl.any_horizontal(pl.col(name).is_null() for name in _ALLELE) | (pl.col("ref") == pl.col("alt")).fill_null(False)).sum()).item()
    if bad:
        raise ValueError(f"{bad} asked place(s) name no reference and alternate allele; the chance of the reference is chance_reference on an alternate's row")
    return pairs.unique(maintain_order=True)


def _every_pair(known: pl.DataFrame, chip: _Chip) -> pl.DataFrame:
    """Every record of the panel, and once each the variants only the chip names, with their keys."""
    named = chip.named.sort(*_KEY, *_ALLELE).unique(_KEY, keep="first", maintain_order=True).join(known, on=_KEY, how="anti")
    rank = pl.col("chrom").replace_strict(CONTIG_RANK, default=len(CONTIG_RANK), return_dtype=pl.UInt16)
    columns = [*_ALLELE, *_KEY[1:]]
    return pl.concat([known.select(columns), named.select(columns)]).sort(rank, *_ALLELE)


def _same_reference(one: pl.Expr, other: pl.Expr) -> pl.Expr:
    """Whether two reference alleles read from one position can both be true: one begins the other."""
    return one.str.starts_with(other) | other.str.starts_with(one)


def _refuse_other_reference(pairs: pl.DataFrame, known: pl.DataFrame, chip: _Chip) -> None:
    """A REF that is not the reference (REF and ALT swapped, another build) would be answered `not_in_panel`, or measured
    with no copies of an allele the person has."""
    held = pl.concat([known.select("chrom", "pos", pl.col("ref").alias("_held")), chip.references])
    held = held.drop_nulls().unique(["chrom", "pos"], keep="first", maintain_order=True)
    wrong = pairs.join(held, on=["chrom", "pos"], how="inner").select((~_same_reference(pl.col("ref"), pl.col("_held"))).sum()).item()
    if wrong:
        raise ValueError(f"{wrong} place(s) name another reference allele than the panel or the chip's assembly holds there: REF and ALT swapped, or another build")


def _answered(rows: pl.DataFrame, panel_contigs: list[str]) -> pl.DataFrame:
    """`_state`, `_why`, `_detail`, `_copies` and `_call` of each row, by the module docstring's order."""
    stated = pl.col("_stated").fill_null(False)
    rows = rows.with_columns(
        # Calls that disagree about an allele leave it to the engine, whatever is said of the place.
        pl.when(stated).then("_copies").when(pl.col("_read").is_not_null()).then(pl.lit(0, dtype=pl.UInt8)).alias("_copies"),
        pl.when(stated).then("_by").otherwise("_read").alias("_call"),
        (pl.col("_untold").fill_null(False) | pl.col("_untold_at_key").fill_null(False)).alias("_unnamed"),
        pl.col("_done").fill_null(False),
        pl.col("_record").is_not_null().alias("_in_panel"),
    )
    measured = pl.col("_copies").is_not_null()
    not_run = ~pl.col("_done") & (pl.col("_in_panel") | (pl.col("_failure").is_not_null() & ~pl.col("chrom").is_in(panel_contigs)))
    why = (
        pl.when(measured | (pl.col("_in_panel") & pl.col("_done"))).then(None)
        .when(not_run).then(pl.lit(NotVisibleReason.CHROMOSOME_NOT_IMPUTED.value))
        .when(pl.col("_unnamed")).then(pl.lit(NotVisibleReason.TESTED_ALLELE_UNKNOWN.value))
        .otherwise(pl.lit(NotVisibleReason.NOT_IN_PANEL.value))
    )  # fmt: skip
    rows = rows.with_columns(measured.alias("_measured"), why.alias("_why"))
    return rows.with_columns(
        pl.when("_measured").then(pl.lit(PlaceState.MEASURED.value))
        .when(pl.col("_why").is_null()).then(pl.lit(PlaceState.IMPUTED.value))
        .otherwise(pl.lit(PlaceState.NOT_VISIBLE.value)).alias("_state"),
        pl.when(pl.col("_why") == NotVisibleReason.CHROMOSOME_NOT_IMPUTED.value).then(pl.coalesce("_failure", pl.lit(FailureReason.NOT_REQUESTED.value))).alias("_detail"),
    )  # fmt: skip


def _refuse_unusable(rows: pl.DataFrame) -> None:
    imputed = rows.filter(pl.col("_state") == PlaceState.IMPUTED.value)
    two_copies = pl.col("chrom").is_in(sorted(AUTOSOMES))
    bare, sent = imputed.select(
        (pl.col("gp0").is_null() | pl.col("gp1").is_null() | (two_copies & pl.col("gp2").is_null())).sum().alias("bare"),
        pl.col("_sent").fill_null(False).sum().alias("sent"),
    ).row(0)
    if bare:
        raise ValueError(f"{bare} place(s) on imputed contigs have no genotype probabilities from the engine: no best guess stands in for them")
    if sent:
        raise ValueError(f"{sent} place(s) were sent to the engine and have no valid call in the marker report: the engine's value is not shown for them")


def _view_columns(rows: pl.DataFrame, record: RunRecord, passed: Mapping[str, Collection[FrequencyBand | str]] | None) -> pl.DataFrame:
    if record.decimals is None and (rows["_state"] == PlaceState.IMPUTED.value).any():
        raise ValueError("the run record holds no number of printed decimals, so no Q can be capped")
    imputed = (pl.col("_state") == PlaceState.IMPUTED.value) & ~pl.col("_contradicted").fill_null(False)
    p0, p1, p2 = pl.col("gp0"), pl.col("gp1"), pl.col("gp2")
    q, at_least = phred(p0, p1, p2, record.decimals or 0)
    alternate, reference = chance_of(p0, p1, p2)
    band = frequency_band(pl.col("ac"), pl.col("an"))
    bands = None if passed is None or record.chip is None else passed.get(record.chip)
    if bands is None:
        why = pl.lit(WhyNoChance.CHIP_NOT_PASSED.value)
    else:
        held = pl.Series([FrequencyBand(member).value for member in bands], dtype=pl.String).to_list()
        in_band = pl.any_horizontal(pl.lit(False), *((band.cast(pl.String) == member).fill_null(False) for member in held))
        why = pl.when(~in_band).then(pl.lit(WhyNoChance.BAND_NOT_PASSED.value))
    why = pl.when(imputed).then(why)
    measured = pl.col("_measured")
    columns = {
        "chrom": pl.col("chrom"),
        "pos": pl.col("pos"),
        "ref": pl.col("ref"),
        "alt": pl.col("alt"),
        "state": pl.col("_state"),
        "not_visible_reason": pl.col("_why"),
        "not_visible_detail": pl.col("_detail"),
        "call": pl.when(measured).then("_call"),
        "copies": pl.col("_copies"),
        "p0": pl.when(imputed).then(p0),
        "p1": pl.when(imputed).then(p1),
        "p2": pl.when(imputed).then(p2),
        "chance_alternate": pl.when(imputed).then(alternate),
        "chance_reference": pl.when(imputed & ~pl.col("_crowded")).then(reference),
        "q_engine": pl.when(imputed).then(q),
        "q_engine_at_least": pl.when(imputed).then(at_least),
        "frequency_band": band,
        "may_state_chance": pl.when(imputed).then(why.is_null()),
        "why_no_chance": why,
        "quality": pl.when(imputed).then("engine_r2"),
        "quality_origin": pl.when(imputed & pl.col("engine_r2").is_not_null()).then(pl.lit(ENGINE_ESTIMATE)),
        "note": pl.when(~pl.col("_given").fill_null(False)).then(pl.coalesce("_note", "_note_at_key")),
    }
    return rows.select(columns.get(name, pl.lit(None)).cast(dtype).alias(name) for name, dtype in JOINED_VIEW.items())


# --- the imputed facet ----------------------------------------------------------------------------------


def imputed_facet(imputed: Imputed, chip: Loaded) -> Loaded:
    """The engine's rows as a facet of `callset_type` `imputed`, linked to `chip` as `imputed_from` (C7).

    Every record the engine returned is in it, sent ones included, with its probabilities as printed (`gp`), `dosage`, the
    engine's site quality (`imputation_r2`) and its best guess (`gt`), phased along the contig as the engine wrote it. No
    measured call and no correction is put into it, and nothing is left out for being uncertain (C1, C2). The
    per-haplotype probabilities have no column in `calls`: they are `imputed.haplotypes`, and named in `dropped_fields`.

    Made from the rows, not by loading the engine's file: that file goes with its job folder, there is one per contig, and
    under the header Beagle writes a load withholds the probabilities of a whole file when one row's rounded values
    are off a sum of 1 by more than 0.02. `facet_id` digests the rows and the probabilities.

    Refused with `ValueError`: a `chip` that is not the facet the run read, a run that imputed no contig, and rows that repeat
    a record or lack a probability.
    """
    facet = chip.facets.collect()
    if facet["facet_id"].to_list() != [imputed.record.facet_id]:
        raise ValueError("chip is not the facet this run read")
    rows = imputed.rows
    if rows.is_empty():
        raise ValueError("no contig was imputed: there is no facet to make")
    if repeated := int(rows.select(_ALLELE).is_duplicated().sum()):
        raise ValueError(f"{repeated} engine rows repeat a record")
    if bare := rows.select(pl.any_horizontal(pl.col(name).is_null() for name in ("gp0", "gp1", "gp2")).sum()).item():
        raise ValueError(f"{bare} engine rows have no genotype probabilities")

    stated = rows.select("chrom", "pos", pl.col("ref").alias("source_ref"), pl.concat_list("alt").alias("alts"), pl.concat_list("hap1", "hap2").alias("gt"))
    loaded = load_rows(stated, assembly=facet["assembly_label"][0], callset_type=CallsetType.IMPUTED, subject=facet["subject"][0])

    printed = rows.select(
        "chrom", "pos", pl.col("ref").alias("source_ref"), pl.col("alt").alias("_alt"), pl.concat_list("gp0", "gp1", "gp2").alias("_gp"),
        pl.col("dosage").alias("_dosage"), pl.col("engine_r2").alias("_r2"), pl.col("phased").alias("_phased"),
    )  # fmt: skip
    # "|" with no phase set named is VCF's implicit one, kept as a VCF load keeps it.
    implicit = pl.lit([PhaseSetKind.PS.value] * 2, dtype=CALLS["phase_set_kinds"])
    calls = (
        loaded.calls.collect()
        .with_columns(pl.col("alts").list.first().alias("_alt"))
        .join(printed, on=["chrom", "pos", "source_ref", "_alt"], how="left", maintain_order="left")
        .with_columns(
            pl.concat_list("source_ref", "_alt").alias("source_alleles"),
            pl.col("_gp").alias("gp"),
            pl.col("_dosage").alias("dosage"),
            pl.col("_r2").alias("imputation_r2"),
            pl.concat_list("_phased", "_phased").alias("phased"),
            pl.when("_phased").then(pl.lit([None, None], dtype=CALLS["phase_sets"])).alias("phase_sets"),
            pl.when("_phased").then(implicit).alias("phase_set_kinds"),
        )
    )
    facet_id = _with_probabilities(loaded.facets.select("facet_id").collect().item(), calls)
    calls = calls.with_columns(pl.lit(facet_id).alias("facet_id")).select(pl.col(name).cast(dtype) for name, dtype in CALLS.items())
    facets = loaded.facets.with_columns(pl.lit(facet_id).alias("facet_id"), pl.lit(_NOT_CARRIED, dtype=FACETS["dropped_fields"]).alias("dropped_fields"))
    record = imputed.record
    return state_imputed_from(
        loaded.model_copy(update={"facets": facets, "calls": calls.lazy()}),
        chip,
        tool=record.engine,
        tool_version=record.engine_version,
        panel=f"{record.panel} {record.panel_release}",
        panel_sha256=record.panel_digest,
    )


def _with_probabilities(facet_id: str, calls: pl.DataFrame) -> str:
    """`load_rows` digests the genotypes; two runs may agree on every best guess and differ in what they are sure of.
    Millionths as whole numbers: a float's text may differ between polars releases."""
    whole = [(pl.col(name).cast(pl.Float64) * 1e6).round().cast(pl.Int64) for name in ("dosage", "imputation_r2")]
    gp = pl.col("gp").list.eval((pl.element().cast(pl.Float64) * 1e6).round().cast(pl.Int64))
    digest = hashlib.sha256(facet_id.encode())
    for part in calls.select(gp, *whole, "phased").iter_slices(200_000):
        digest.update(part.write_ndjson().encode())
    return digest.hexdigest()[:32]
