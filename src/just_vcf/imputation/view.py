"""One person's chip through an engine, and what may be read from the result (RM366).

`impute_chip` fits the chip to the panel, runs the engine once per contig and keeps what it printed. `joined_view`
answers for places: each position and alternate allele is measured by the chip, imputed with the chance of each genotype,
or not visible, with exactly one of the three (C4). `imputed_facet` gives the engine's rows as a facet of its own.

**Who answers** belongs to a position and one alternate, and base changes are judged apart from insertions and deletions.
In the order they are looked at:

1. *measured*: a valid call at the position shows an allele other than the reference, and the alternate asked about is of the
   same kind (its copies are counted, none for an alternate that was not seen); or the call shows the reference alone and the
   alternate is the one the chip tests, or the one the marker was sent as (no copies).
2. *imputed*: otherwise, where the panel holds the record and its contig was imputed.
3. *not visible*, `chromosome_not_imputed`: the panel holds the record, or nothing at all on that contig, and the contig was not
   imputed. The detail is the contig's failure, or `not_requested` where the caller left the contig out.
4. *not visible*, `tested_allele_unknown`: the chip read the reference alone, which alternate it tests is not known,
   and the panel lacks the one asked about.
5. *not visible*, `not_in_panel`: everything else.

So an engine's value is never shown for a place that was sent, or beside a valid call that answers (C3). A row left out of
an answer never means the reference: a place nobody asked about has no row.

Autosomes only for now: X, Y and MT come back as not imputed (`sex_chromosome_copies`).
"""

import hashlib
import logging
from collections.abc import Collection, Iterable, Mapping
from pathlib import Path

import polars as pl
from pydantic import BaseModel, ConfigDict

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
from just_vcf.imputation.markers import MarkerFit, fit_markers, tested_alleles
from just_vcf.imputation.quality import chance_of, frequency_band, phred
from just_vcf.imputation.runner import job_folder
from just_vcf.loading import Loaded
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
_DUPLICATES = [MarkerReason.DUPLICATE_UNCALLED.value, MarkerReason.DUPLICATE_SAME.value, MarkerReason.DUPLICATE_CONFLICT.value]
_NOT_CARRIED = ["INFO/IMP", "FORMAT/AP1", "FORMAT/AP2"]
"""What an engine's row holds and `calls` has no column for, spelled as a VCF load lists its `dropped_fields`."""

CHIP_ALLELES = pl.Schema(
    {
        "source_row": pl.UInt32,
        "kind": pl.Enum([kind.value for kind in AlleleKind]),
        "ref": pl.String,
        "called": pl.List(pl.String),
        "tested": pl.List(pl.String),
    }
)
"""What the marker report cannot say of a marker that was not sent, one row per row of the report: the reference
allele, the alleles read, and the alternates the chip tests there (empty where not known). `kind` is null where nothing was read.
It holds genotypes, as the report does."""


class Imputed(BaseModel):
    """What `impute_chip` made. It holds the person's genotypes: it stays with the person's files."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    fit: MarkerFit
    alleles: pl.DataFrame
    """`CHIP_ALLELES`."""
    rows: pl.DataFrame
    """`ENGINE_ROWS`: every record the engine returned, sent ones included, as printed."""
    haplotypes: pl.DataFrame
    """`HAPLOTYPE_PROBABILITIES`, the same records. Which copy is first is arbitrary and may switch along a contig."""
    failed: dict[str, FailureReason]
    """Each contig that was not imputed, and why. One the caller left out is not here."""
    record: RunRecord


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
) -> Imputed:
    """One array facet imputed from `panel` by `engine`, one run per autosome of the panel, or of `contigs`.

    The facet is on the panel's assembly with its REF read (`resolve_ref`); it is not changed (A8). A contig whose run
    fails is recorded with its reason and the others stand (B5). Job folders are made under `folder` (default: the
    runner's own choice) and removed on success and on failure (B6).

    Refused with `ValueError`: an engine that gives no per-haplotype probabilities (B8), a facet that is not one array
    facet, one on another assembly or with no REF read, and a contig the panel lacks.
    """
    if not engine.gives_haplotype_probabilities:
        raise ValueError(f"{engine.name} gives no per-haplotype probabilities, which imputing a chip needs (B8)")
    facet = _array_facet(loaded, panel)
    calls = canonical_order(loaded.calls).select("chrom", "pos", "ids", "ref", "gt_alleles", "source_gt").collect()
    if calls["ref"].null_count() == calls.height:
        raise ValueError("no row of the facet has a REF read from its assembly; run resolve_ref on it first")
    wanted = _wanted(panel, contigs)

    sites = pl.read_parquet(panel.sites)
    tested = tested_alleles(loaded)
    fit = fit_markers(loaded, sites, tested=tested)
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
    decimals = [result.decimals for result in results.values() if result.decimals is not None]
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
        markers=_marker_counts(fit.report),
        contigs=tuple(runs),
        # One engine under one set of settings prints one precision; a file whose every value is 0 or 1 shows fewer.
        decimals=max(decimals, default=None),
        warnings=(NO_LIMITS, *(f"contig {chrom} was not imputed: {reason.value}" for chrom, reason in failed.items())),
    )
    return Imputed(fit=fit, alleles=alleles, rows=rows, haplotypes=rows.select(HAPLOTYPE_PROBABILITIES.names()), failed=failed, record=record)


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
        return ContigRun(chrom=contig.chrom, state=ContigState.FAILED, reason=error.reason, sent=target.height), None, map_digest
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
    names = set(panel.contigs) if contigs is None else {canonical_chrom(name) for name in contigs}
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


def _marker_counts(report: pl.DataFrame) -> dict[str, int]:
    found = dict(report["reason"].cast(pl.String).drop_nulls().value_counts().iter_rows())
    return {"total": report.height, "sent": int(report["sent"].sum()), **{r.value: found[r.value] for r in MarkerReason if r.value in found}}


# --- what the chip read -------------------------------------------------------------------------------


def _kind_of(ref: pl.Expr, alt: pl.Expr) -> pl.Expr:
    """`AlleleKind` by the alleles' lengths: a base change is one base for one base."""
    return pl.when((ref.str.len_chars() == 1) & (alt.str.len_chars() == 1)).then(pl.lit(AlleleKind.SNV.value)).otherwise(pl.lit(AlleleKind.INDEL.value))


def _chip_alleles(calls: pl.DataFrame, report: pl.DataFrame, tested: pl.DataFrame | None) -> pl.DataFrame:
    """`CHIP_ALLELES` for `report`, from the facet's own rows. `tested` holds `source_row` and `alt`, one row per
    alternate a marker tests; None where the chip's tested alleles are not known."""
    calls = calls.with_row_index("source_row").with_columns(pl.col("source_row").cast(pl.UInt32))
    keys = ["source_row", "chrom", "pos", "ids"]
    if not calls.select(keys).equals(report.sort("source_row").select(keys)):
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
    called = pl.col("gt_alleles")
    single = called.list.eval(pl.element().str.len_chars() == 1).list.all() & (pl.col("ref").str.len_chars() == 1)
    # A homozygous-reference insertion probe reads as one base for one base; the file's own code says what it is.
    coded = pl.col("source_gt").str.contains("[ID]").fill_null(False)
    kind = (
        pl.when(pl.col("sent")).then(_kind_of(pl.col("sent_ref"), pl.col("sent_alt")))
        .when(called.list.drop_nulls().list.len().fill_null(0) == 0).then(None)
        .when(coded).then(pl.lit(AlleleKind.INDEL.value))
        .when(pl.col("ref").is_null()).then(None)
        .when(single).then(pl.lit(AlleleKind.SNV.value))
        .otherwise(pl.lit(AlleleKind.INDEL.value))
    )  # fmt: skip
    return (
        calls.join(report.select("source_row", "sent", pl.col("ref").alias("sent_ref"), pl.col("alt").alias("sent_alt")), on="source_row", how="left", maintain_order="left")
        .join(listed, on="source_row", how="left", maintain_order="left")
        .select(
            "source_row",
            kind.cast(CHIP_ALLELES["kind"]).alias("kind"),
            pl.col("ref").str.to_uppercase(),
            called.alias("called"),
            pl.col("tested").fill_null(pl.lit([], dtype=pl.List(pl.String))),
        )
    )


def _chip_places(imputed: Imputed) -> tuple[pl.DataFrame, pl.DataFrame]:
    """The valid call at each position and kind, one row each, and the `note` of each position and kind whose
    marker was not sent (`_kind` null where the marker's kind is not known)."""
    rows = imputed.fit.report.select(
        "source_row", "chrom", "pos", "call", "sent", pl.col("reason").cast(pl.String), "valid_call", pl.col("ref").alias("_sent_ref"), pl.col("alt").alias("_sent_alt")
    ).join(
        imputed.alleles.select("source_row", pl.col("kind").cast(pl.String).alias("_kind"), pl.col("ref").alias("_ref"), "called", "tested"),
        on="source_row", how="left", maintain_order="left",
    )  # fmt: skip
    # The marker that stands for its group first: the one sent, else the one judged, before its duplicates.
    rows = rows.sort(~pl.col("sent"), pl.col("reason").is_in(_DUPLICATES).fill_null(False), "source_row")
    sent = rows.filter("sent").select(_PLACE)
    notes = (
        rows.filter(~pl.col("sent")).join(sent, on=_PLACE, how="anti", maintain_order="left")
        .unique(_PLACE, keep="first", maintain_order=True)
        .select(*_PLACE, pl.col("reason").alias("_note"))
    )  # fmt: skip
    conflicts = rows.filter(pl.col("reason") == MarkerReason.DUPLICATE_CONFLICT.value).select(_PLACE)
    valid = rows.filter("valid_call").join(conflicts, on=_PLACE, how="anti", maintain_order="left")
    # Probes that agree may test different alternates: the one call answers for each of them.
    tested = valid.group_by(_PLACE).agg(pl.col("tested").explode(empty_as_null=False).drop_nulls().unique().sort().alias("_tested"))
    places = valid.unique(_PLACE, keep="first", maintain_order=True).drop("tested", "source_row", "reason", "sent", "valid_call")
    return places.join(tested, on=_PLACE, how="left", maintain_order="left"), notes


# --- the joined view ----------------------------------------------------------------------------------


def joined_view(
    imputed: Imputed,
    sites: pl.DataFrame,
    *,
    asked: pl.DataFrame | None = None,
    passed: Mapping[str, Collection[FrequencyBand | str]] | None = None,
) -> pl.DataFrame:
    """`JOINED_VIEW`: one row per position and alternate, in exactly one state each (C4); the module docstring says which.

    `sites` is the panel's site table (`PANEL_SITES`). `asked` holds `chrom`, `pos`, `ref` and `alt`; the answer keeps its
    order, one row per distinct pair. Left out, every record of `sites` is asked about, and every alternate a valid call
    of the chip shows or is known to test, in contig and position order. A marker that shows the reference alone,
    outside the panel and with no known tested alternate, names no alternate: it is in the marker report, and a caller
    who asks for an alternate there is told `tested_allele_unknown`.

    `passed` is the outcome of a test: chip → the frequency bands whose chances were found to hold (D4). A chip that is
    not in it, or not known, gives `chip_not_passed`; with the default no chip has passed. `may_state_chance` and
    `why_no_chance` are null where no chance arises: a measured place, and one that is not visible.

    `q_corrected` is null (no correction exists), and so is `chance_words`. `quality` is the engine's own estimate.

    Refused with `ValueError`, with counts only: a pair whose REF and ALT are the same or missing, one whose REF disagrees with
    the panel's or the chip's reference at the position, an engine record with no probabilities, and a place that was
    sent but that no valid call answers for.
    """
    places, notes = _chip_places(imputed)
    known = sites.select(*_ALLELE, pl.col("kind").cast(pl.String).alias("_site_kind"), "ac", "an", pl.lit(True).alias("_in_panel"))
    pairs = _every_pair(known, places) if asked is None else _asked_pairs(asked)
    contigs = pl.DataFrame(
        [(run.chrom, run.state is ContigState.DONE, run.reason.value if run.reason else None) for run in imputed.record.contigs],
        schema={"chrom": pl.String, "_done": pl.Boolean, "_failure": pl.String},
        orient="row",
    )
    engine = imputed.rows.select(*_ALLELE, pl.col("sent").alias("_sent"), "gp0", "gp1", "gp2", "engine_r2")
    unread_kind = notes.filter(pl.col("_kind").is_null()).select("chrom", "pos", pl.col("_note").alias("_unread_note"))

    rows = (
        pairs.join(known, on=_ALLELE, how="left", maintain_order="left")
        .with_columns(pl.col("_in_panel").fill_null(False), pl.coalesce("_site_kind", _kind_of(pl.col("ref"), pl.col("alt"))).alias("_kind"))
        .join(places, on=_PLACE, how="left", maintain_order="left")
        .join(notes.filter(pl.col("_kind").is_not_null()), on=_PLACE, how="left", maintain_order="left")
        .join(unread_kind, on=["chrom", "pos"], how="left", maintain_order="left")
        .join(contigs, on="chrom", how="left", maintain_order="left")
        .join(engine, on=_ALLELE, how="left", maintain_order="left")
    )
    if rows.height != pairs.height:
        raise ValueError(f"{pairs.height} pairs gave {rows.height} rows: the site table or the engine's rows repeat a record")
    _refuse_other_reference(pairs, known, places)

    rows = _answered(rows, sites["chrom"].unique().to_list())
    _refuse_unusable(rows)
    return _view_columns(rows, imputed.record, passed)


def _asked_pairs(asked: pl.DataFrame) -> pl.DataFrame:
    if missing := [name for name in _ALLELE if name not in asked.columns]:
        raise ValueError(f"asked has no column {', '.join(missing)}")
    pairs = asked.select(
        canonical_chrom_expr("chrom").alias("chrom"), pl.col("pos").cast(pl.UInt32), pl.col("ref").cast(pl.String).str.to_uppercase(), pl.col("alt").cast(pl.String).str.to_uppercase()
    )
    bad = pairs.select((pl.any_horizontal(pl.col(name).is_null() for name in _ALLELE) | (pl.col("ref") == pl.col("alt")).fill_null(False)).sum()).item()
    if bad:
        raise ValueError(f"{bad} asked place(s) name no reference and alternate allele; the chance of the reference is chance_reference on an alternate's row")
    return pairs.unique(maintain_order=True)


def _every_pair(known: pl.DataFrame, places: pl.DataFrame) -> pl.DataFrame:
    """Every record of the panel, and what the chip itself names beside them. A sent marker names its panel record."""
    shown = pl.when(pl.col("_sent_alt").is_null()).then(pl.col("called"))
    named = (
        places.select("chrom", "pos", pl.col("_ref").alias("ref"), pl.concat_list(shown.fill_null(pl.lit([], dtype=pl.List(pl.String))), "_tested").alias("alt"))
        .explode("alt", empty_as_null=False)
        .filter(pl.col("alt") != pl.col("ref"))
        .unique()
        .join(known, on=_ALLELE, how="anti")
    )
    rank = pl.col("chrom").replace_strict(CONTIG_RANK, default=len(CONTIG_RANK), return_dtype=pl.UInt16)
    return pl.concat([known.select(_ALLELE), named.select(_ALLELE)]).sort(rank, *_ALLELE)


def _same_reference(one: pl.Expr, other: pl.Expr) -> pl.Expr:
    """Whether two reference alleles read from one position can both be true: one begins the other."""
    return one.str.starts_with(other) | other.str.starts_with(one)


def _refuse_other_reference(pairs: pl.DataFrame, known: pl.DataFrame, places: pl.DataFrame) -> None:
    """A REF that is not the reference (REF and ALT swapped, another build) would be answered `not_in_panel`, or measured
    with no copies of an allele the person has."""
    held = pl.concat([known.select("chrom", "pos", pl.col("ref").alias("_held")), places.select("chrom", "pos", pl.col("_ref").alias("_held"))])
    held = held.drop_nulls().unique(["chrom", "pos"], keep="first", maintain_order=True)
    wrong = pairs.join(held, on=["chrom", "pos"], how="inner").select((~_same_reference(pl.col("ref"), pl.col("_held"))).sum()).item()
    if wrong:
        raise ValueError(f"{wrong} place(s) name another reference allele than the panel or the chip's assembly holds there: REF and ALT swapped, or another build")


def _spelled(against: pl.Expr) -> pl.Expr:
    """The row's `alt` as it is written beside the reference allele `against`, which starts at the same position; null
    where it cannot be (`A` to `AT` beside `AC` is `ATC`)."""
    ref, alt = pl.col("ref"), pl.col("alt")
    extra = ref.str.slice(against.str.len_chars())
    keep = (alt.str.len_chars().cast(pl.Int64) - extra.str.len_chars().cast(pl.Int64)).clip(lower_bound=0)
    return (
        pl.when(against.str.len_chars() >= ref.str.len_chars())
        .then(pl.concat_str(alt, against.str.slice(ref.str.len_chars())))
        .when(alt.str.ends_with(extra))
        .then(alt.str.slice(0, keep))
    )


def _answered(rows: pl.DataFrame, panel_contigs: list[str]) -> pl.DataFrame:
    """`_state`, `_why`, `_detail` and `_copies` of each row, by the module docstring's order."""
    called = [pl.col("called").list.get(slot, null_on_oob=True) for slot in (0, 1)]
    rows = rows.with_columns(
        pl.any_horizontal((allele != pl.col("_ref")).fill_null(False) for allele in called).alias("_shows_other"),
        pl.sum_horizontal((allele == _spelled(pl.col("_ref"))).fill_null(False).cast(pl.UInt8) for allele in called).cast(pl.UInt8).alias("_seen"),
        pl.any_horizontal(
            (_spelled(pl.col("_sent_ref")) == pl.col("_sent_alt")).fill_null(False),
            pl.col("_tested").list.contains(_spelled(pl.col("_ref"))).fill_null(False),
        ).alias("_named"),
        (pl.col("_sent_alt").is_null() & (pl.col("_tested").list.len() == 0)).fill_null(False).alias("_unnamed"),
        pl.col("_done").fill_null(False),
        pl.col("_ref").is_not_null().alias("_has_call"),
    )
    measured = pl.col("_has_call") & (pl.col("_shows_other") | pl.col("_named"))
    not_run = ~pl.col("_done") & (pl.col("_in_panel") | (pl.col("_failure").is_not_null() & ~pl.col("chrom").is_in(panel_contigs)))
    why = (
        pl.when(measured | (pl.col("_in_panel") & pl.col("_done"))).then(None)
        .when(not_run).then(pl.lit(NotVisibleReason.CHROMOSOME_NOT_IMPUTED.value))
        .when(pl.col("_has_call") & pl.col("_unnamed")).then(pl.lit(NotVisibleReason.TESTED_ALLELE_UNKNOWN.value))
        .otherwise(pl.lit(NotVisibleReason.NOT_IN_PANEL.value))
    )  # fmt: skip
    rows = rows.with_columns(measured.alias("_measured"), why.alias("_why"))
    return rows.with_columns(
        pl.when("_measured").then(pl.lit(PlaceState.MEASURED.value))
        .when(pl.col("_why").is_null()).then(pl.lit(PlaceState.IMPUTED.value))
        .otherwise(pl.lit(PlaceState.NOT_VISIBLE.value)).alias("_state"),
        pl.when(pl.col("_why") == NotVisibleReason.CHROMOSOME_NOT_IMPUTED.value).then(pl.coalesce("_failure", pl.lit(FailureReason.NOT_REQUESTED.value))).alias("_detail"),
        pl.when("_measured").then("_seen").alias("_copies"),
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
    imputed = pl.col("_state") == PlaceState.IMPUTED.value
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
        "call": pl.when(measured).then("call"),
        "copies": pl.col("_copies"),
        "p0": pl.when(imputed).then(p0),
        "p1": pl.when(imputed).then(p1),
        "p2": pl.when(imputed).then(p2),
        "chance_alternate": pl.when(imputed).then(alternate),
        "chance_reference": pl.when(imputed).then(reference),
        "q_engine": pl.when(imputed).then(q),
        "q_engine_at_least": pl.when(imputed).then(at_least),
        "frequency_band": band,
        "may_state_chance": pl.when(imputed).then(why.is_null()),
        "why_no_chance": why,
        "quality": pl.when(imputed).then("engine_r2"),
        "quality_origin": pl.when(imputed & pl.col("engine_r2").is_not_null()).then(pl.lit(ENGINE_ESTIMATE)),
        "note": pl.when(pl.col("_sent_alt").is_null()).then(pl.coalesce("_note", "_unread_note")),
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
