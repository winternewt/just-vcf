"""What the imputation extra's modules hand each other: vocabularies, frames, the engine interface, the run record.

Nothing here runs a program or reads a file, and nothing here needs the extra's packages. The requirement
ids in this package (A1, B8, P3, Q3, ...) are those of the specification the extra is built from (RM365,
RM366). Coordinates are 1-based VCF positions; `chrom` is just-vcf's canonical name (`22`, not `chr22`).
An allele is always a pair with its position: a panel record is `(chrom, pos, ref, alt)`, one alternate each.
"""

from enum import Enum
from pathlib import Path
from typing import Protocol, runtime_checkable

import polars as pl
from pydantic import BaseModel, ConfigDict

SAMPLE = "sample"
"""The one sample name an engine ever sees (never the facet's own, which can be a person's)."""


# --- vocabularies -------------------------------------------------------------------------------


class AlleleKind(str, Enum):
    """Base changes, and insertions or deletions, are judged apart at one position (A3)."""

    SNV = "snv"
    INDEL = "indel"


class MarkerReason(str, Enum):
    """Why a chip marker was not sent to the engine: one per marker (A5)."""

    DUPLICATE_UNCALLED = "duplicate_uncalled"
    DUPLICATE_SAME = "duplicate_same"
    DUPLICATE_CONFLICT = "duplicate_conflict"
    POSITION_NOT_IN_PANEL = "position_not_in_panel"
    NO_CALL = "no_call"
    UNRESOLVED_BY_LOADER = "unresolved_by_loader"
    TWO_ALLELES_ONE_COPY = "two_alleles_one_copy"
    STRAND_UNCHECKED = "strand_unchecked"
    TWO_ALTERNATES = "two_alternates"
    ALLELE_NOT_IN_PANEL = "allele_not_in_panel"
    TESTED_ALLELE_UNKNOWN = "tested_allele_unknown"


class UnphasedReason(str, Enum):
    """Why a heterozygous place came back unphased: one per place (P1, TP4)."""

    POSITION_NOT_IN_PANEL = "position_not_in_panel"
    ALLELE_NOT_IN_PANEL = "allele_not_in_panel"
    TWO_ALTERNATES = "two_alternates"
    ALLELE_UNRESOLVED = "allele_unresolved"
    """The row's REF, ALT or genotype index is unresolved, or the ALT is no sequence allele."""
    DUPLICATE_RECORD = "duplicate_record"
    """Several rows of the facet state this position and alternate; none was sent."""
    ENGINE_LEFT_UNPHASED = "engine_left_unphased"
    """Sent, and the engine did not return it, returned it with another genotype (P2), or did not state the order of its alleles."""
    CONTIG_NOT_PHASED = "contig_not_phased"
    """The panel lacks the contig, the caller left it out, or its run failed."""


class PlaceState(str, Enum):
    """The one state of a position and alternate allele asked about (C4)."""

    MEASURED = "measured"
    IMPUTED = "imputed"
    NOT_VISIBLE = "not_visible"


class NotVisibleReason(str, Enum):
    NOT_IN_PANEL = "not_in_panel"
    TESTED_ALLELE_UNKNOWN = "tested_allele_unknown"
    CHROMOSOME_NOT_IMPUTED = "chromosome_not_imputed"


class WhyNoChance(str, Enum):
    """Why a chance may not be stated, in the order they are looked at (D3, D4)."""

    PERSON_NOT_REPRESENTED = "person_not_represented"
    CHIP_NOT_PASSED = "chip_not_passed"
    BAND_NOT_PASSED = "band_not_passed"


class FrequencyBand(str, Enum):
    """By the panel-wide frequency of the rarer allele."""

    COMMON = "at_least_5_percent"
    LOW = "1_to_5_percent"
    RARE = "below_1_percent"


class ContigState(str, Enum):
    PENDING = "pending"
    RUNNING = "running"
    DONE = "done"
    FAILED = "failed"


class FailureReason(str, Enum):
    ENGINE_NOT_FOUND = "engine_not_found"
    ENGINE_CHANGED = "engine_changed"
    """The program's digest is not the pinned one (docs/TRUST.md)."""
    ENGINE_REJECTED = "engine_rejected"
    ENGINE_OUTPUT_INVALID = "engine_output_invalid"
    INPUT_INVALID = "input_invalid"
    OUT_OF_MEMORY = "out_of_memory"
    TIMED_OUT = "timed_out"
    TOO_FEW_MARKERS = "too_few_markers"
    NOT_REQUESTED = "not_requested"
    """The caller left the contig out."""
    SEX_CHROMOSOME_COPIES = "sex_chromosome_copies"
    NO_ISOLATION = "no_isolation"
    """The system offers no way to run a program without network, so nothing was run (B6)."""


class EngineError(RuntimeError):
    """An engine run that gave no usable output. The message never holds a genotype."""

    def __init__(self, reason: FailureReason, message: str, *, source_rows: tuple[int, ...] = ()) -> None:
        self.reason = reason
        self.source_rows = source_rows
        """Rows of the source the failure names, where it names any."""
        super().__init__(f"{reason.value}: {message}")


# --- frames ---------------------------------------------------------------------------------------


def _enum(vocabulary: type[Enum]) -> pl.Enum:
    return pl.Enum([member.value for member in vocabulary])


SUPER_POPULATIONS = ("AFR", "AMR", "EAS", "EUR", "SAS")

_ALLELE = {"chrom": pl.String, "pos": pl.UInt32, "ref": pl.String, "alt": pl.String}

PANEL_SITES = pl.Schema(
    {
        **_ALLELE,
        "kind": _enum(AlleleKind),
        "ac": pl.UInt32,
        "an": pl.UInt32,
        **{f"{count}_{group}": pl.UInt32 for group in SUPER_POPULATIONS for count in ("ac", "an")},
    }
)
"""The panel's site table, in the panel file's own record order. Frequencies are `ac / an`, never stored."""

PANEL_PEOPLE = pl.Schema(
    {
        "sample": pl.String,
        "population": pl.String,
        "super_population": pl.String,
        "family": pl.String,
        "father": pl.String,
        "mother": pl.String,
        "sex": pl.UInt8,
    }
)
"""`father`, `mother` and `family` null where the source lists none; `sex` as the source codes it (1 male, 2 female)."""

TARGET = pl.Schema({**_ALLELE, "copies": pl.UInt8, "source_row": pl.UInt32})
"""What is sent for one contig: one row per panel record sent, in the panel's order, `copies` of `alt` (0, 1, 2).
On a one-copy region `copies` is 0 or 1 and the adapter writes the allele twice. `source_row` names the row it came from."""

ENGINE_ROWS = pl.Schema(
    {
        **_ALLELE,
        "sent": pl.Boolean,
        "imputed": pl.Boolean,
        "hap1": pl.UInt8,
        "hap2": pl.UInt8,
        "phased": pl.Boolean,
        "starts_set": pl.Boolean,
        "gp0": pl.Float32,
        "gp1": pl.Float32,
        "gp2": pl.Float32,
        "ap1": pl.Float32,
        "ap2": pl.Float32,
        "dosage": pl.Float32,
        "engine_r2": pl.Float32,
    }
)
"""One row per record the engine returned, in its order. `phased` says the genotype was written in order (`|`): false, the order
of its two alleles says nothing and is never read. `starts_set` true on a heterozygote means that it is not joined to the
heterozygote before it: **a new phase set starts there** (`phase_block`), whether or not the place itself is kept. The two are
never one: a place whose order is unknown is left out, and a break stays a break. `sent`: it was in `TARGET`. `imputed`: the engine marked
it so. Probabilities as printed, null where the engine printed none (an adapter that requires them has failed by then)."""


def heterozygous() -> pl.Expr:
    """Whether an `ENGINE_ROWS` row holds two different alleles."""
    return (pl.col("hap1") != pl.col("hap2")).fill_null(False)


def phase_block() -> pl.Expr:
    """Over one contig's `ENGINE_ROWS` in order: the number of the phase set each row is in. Two heterozygotes are joined by
    the engine only where their numbers are equal."""
    return (heterozygous() & pl.col("starts_set")).cum_sum().alias("phase_block")


MARKER_REPORT = pl.Schema(
    {
        "source_row": pl.UInt32,
        "chrom": pl.String,
        "pos": pl.UInt32,
        "ids": pl.List(pl.String),
        "call": pl.String,
        "sent": pl.Boolean,
        "reason": _enum(MarkerReason),
        "detail": pl.String,
        "valid_call": pl.Boolean,
        "ref": pl.String,
        "alt": pl.String,
        "copies": pl.UInt8,
    }
)
"""One row per row of the array facet's `calls`. `source_row` is that row's index in canonical order, not a line
of the file: a facet keeps no line number (A5's departure, docs/IMPUTATION_EXTRA.md). `ids`, `chrom` and `pos` find the marker in the file. `reason` null exactly where `sent`; `ref`, `alt`, `copies` are the panel record sent, or
null. `detail` carries the loader's own reason for `unresolved_by_loader`. It holds genotypes: it stays with the person's files."""

JOINED_VIEW = pl.Schema(
    {
        **_ALLELE,
        "state": _enum(PlaceState),
        "not_visible_reason": _enum(NotVisibleReason),
        "not_visible_detail": _enum(FailureReason),
        "call": pl.String,
        "copies": pl.UInt8,
        "p0": pl.Float32,
        "p1": pl.Float32,
        "p2": pl.Float32,
        "chance_alternate": pl.Float32,
        "chance_reference": pl.Float32,
        "q_engine": pl.Float32,
        "q_engine_at_least": pl.Boolean,
        "q_corrected": pl.Float32,
        "q_corrected_at_least": pl.Boolean,
        "frequency_band": _enum(FrequencyBand),
        "may_state_chance": pl.Boolean,
        "why_no_chance": _enum(WhyNoChance),
        "chance_words": pl.String,
        "quality": pl.Float32,
        "quality_origin": pl.String,
        "note": _enum(MarkerReason),
    }
)
"""One row per position and alternate asked about (C4). `p0..p2` empty unless imputed; `p2` null in a one-copy region.
`q_*` is `-10 log10(1 - P(best genotype))`, computed here and never stored in place of the probabilities (Q1, Q2);
`q_*_at_least` says the value is the most the printed decimals can tell (Q3)."""

HAPLOTYPE_PROBABILITIES = pl.Schema({**_ALLELE, "ap1": pl.Float32, "ap2": pl.Float32})
"""The side table for the per-haplotype chances: `calls` has no column for them."""

PHASE_SITES = pl.Schema(
    {
        "row": pl.UInt32,
        **_ALLELE,
        "in_panel": pl.Boolean,
        "panel_ac": pl.UInt32,
        "panel_an": pl.UInt32,
        "sent": pl.Boolean,
        "phased": pl.Boolean,
        "reason": _enum(UnphasedReason),
        "genotype_disagrees": pl.Boolean,
        "reads_phase_set": pl.String,
        "reads_first_is_alt": pl.Boolean,
    }
)
"""One row per row and alternate of the person's `calls` (`row` is the canonical index): whether the panel holds the
allele and its counts there (P5), and for a heterozygote either `phased` or exactly one `reason` (P1). `reads_*` is the
phase the person's own reads gave, kept apart (P7); null where none was given."""

JOINS = pl.Schema(
    {
        "chrom": pl.String,
        "phase_set": pl.String,
        "row_a": pl.UInt32,
        "row_b": pl.UInt32,
        "pos_a": pl.UInt32,
        "pos_b": pl.UInt32,
        "distance": pl.UInt32,
        "min_maf": pl.Float32,
        "in_cis": pl.Boolean,
        "repeats": pl.UInt32,
        "agree": pl.UInt32,
        "quality": pl.UInt16,
        "reads_in_cis": pl.Boolean,
    }
)
"""One row per join between a phased heterozygote and the one before it in its phase set (P3). `in_cis`: both alternates
on one copy, in the main run. `agree` of `repeats` runs kept the join: a rank, not a probability. `quality` is the measured
error rate of joins of that rank on the PHRED scale, null without a calibration. `reads_in_cis` is the reads' own answer (P7)."""

JOIN_CALIBRATION = pl.Schema(
    {
        "engine": pl.String,
        "engine_version": pl.String,
        "engine_sha256": pl.String,
        "panel": pl.String,
        "silence_as_reference": pl.Boolean,
        "repeats": pl.UInt32,
        "min_agree_share": pl.Float32,
        "max_distance": pl.UInt32,
        "min_maf": pl.Float32,
        "joins": pl.UInt32,
        "wrong": pl.UInt32,
        "quality": pl.UInt16,
    }
)
"""The measured table a join's quality is read from, one row per cell. It holds for the protocol it was measured under and no
other: the engine by version and digest, the panel (`Panel.name` and `release`, a space between), whether silence was sent as
reference, the number of repeats. A run that differs in any of them gets no quality from it. The genetic map is
not part of it: the run record names the map's digest, and a quality measured under another map is the caller's to weigh. A join belongs to the cell with the highest
`min_agree_share` and `min_maf` it reaches and the smallest `max_distance` that holds it. `quality` null: too few joins measured."""


# --- the panel ------------------------------------------------------------------------------------


class PanelContig(BaseModel):
    """One contig of an engine-ready panel: a bgzipped VCF with its `.tbi` (Beagle reads no BCF), one record per alternate,
    every genotype phased. A man's one copy on X is written twice there, and counted once in the site table."""

    model_config = ConfigDict(frozen=True)

    chrom: str
    path: Path
    index: Path
    sha256: str
    contig_name: str
    """The name the file uses (`chr22`)."""
    records: int
    dropped: dict[str, int]
    """Records of the source left out, by reason."""


class Panel(BaseModel):
    """An engine-ready reference panel on disk (R1). `digest` covers every contig's file and the tables."""

    model_config = ConfigDict(frozen=True)

    name: str
    release: str
    assembly_label: str
    folder: Path
    sites: Path
    """Parquet, `PANEL_SITES`."""
    people: Path
    """Parquet, `PANEL_PEOPLE`: the people the panel holds, in its sample order."""
    contigs: dict[str, PanelContig]
    excluded: tuple[str, ...] = ()
    """People left out on purpose, relatives included (R2)."""
    digest: str


# --- engines ----------------------------------------------------------------------------------------


class ProgramRun(BaseModel):
    """How one external program ran. `argv` holds paths inside the job folder and settings, never a genotype."""

    model_config = ConfigDict(frozen=True)

    argv: tuple[str, ...]
    exit_code: int
    seconds: float
    peak_memory_mb: float | None
    offline: bool
    stderr_tail: str
    """What the program's own words are known to mean, as fixed phrases and counts of lines: never its words, which can quote a genotype."""


class EngineJob(BaseModel):
    """One contig of one person."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    panel: PanelContig
    target: pl.DataFrame
    """`TARGET`."""
    sites: pl.DataFrame | None = None
    """The contig's records in the panel's site table (`chrom`, `pos`, `ref`, `alt` at least), which the input and the output are
    checked against. None: an adapter that needs them reads the panel's file."""
    one_copy: bool = False
    """The person has one copy of the region: `copies` is 0 or 1 and the adapter writes the allele twice. The rows then come back
    with two equal haplotypes and a dosage up to 2, and the caller halves them. Never guessed from the copies."""
    genetic_map: Path | None
    """In the format the engine's `map_format` names."""
    folder: Path
    """The job's own folder: every file the run writes is in it."""
    impute: bool
    """False: phase the sent places only."""
    region: tuple[int, int] | None = None
    seed: int
    threads: int = 1
    memory_gb: float = 8.0
    window_cm: float | None = None
    """The engine's own window, for a smaller-memory retry (B3); None takes its default."""
    timeout_s: float | None = None


class EngineResult(BaseModel):
    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    rows: pl.DataFrame
    """`ENGINE_ROWS`."""
    vcf: Path
    """The engine's file as written, still in the job folder."""
    decimals: int | None
    """Decimals its probabilities are printed with, read off the file (C2)."""
    run: ProgramRun
    settings: dict[str, str]


@runtime_checkable
class Engine(Protocol):
    """An external program behind files and a command line (B2). Never bundled, never fetched unasked."""

    name: str
    version: str
    sha256: str
    map_format: str
    """`plink` or `glimpse` (`genetic_map`)."""
    gives_haplotype_probabilities: bool

    def run(self, job: EngineJob) -> EngineResult:
        """Write the input, check it, run offline, check the output (B8). Raises `EngineError`."""
        ...


# --- the run record ---------------------------------------------------------------------------------


class ContigRun(BaseModel):
    model_config = ConfigDict(frozen=True)

    chrom: str
    state: ContigState
    reason: FailureReason | None = None
    sent: int = 0
    returned: int = 0
    window_cm: float | None = None
    retries: int = 0
    runs: tuple[ProgramRun, ...] = ()
    output_sha256: str | None = None


class RunRecord(BaseModel):
    """What was run, on what, with which settings (C8). No genotype, and nothing that identifies the person."""

    model_config = ConfigDict(frozen=True)

    purpose: str
    """`phase` or `impute`."""
    facet_id: str
    facet_sha256: str | None
    chip: str | None = None
    chip_basis: str | None = None
    x_copies: str | None = None
    y_present: bool | None = None
    engine: str
    engine_version: str
    engine_sha256: str
    settings: dict[str, str]
    seed: int
    threads: int
    panel: str
    panel_release: str
    panel_digest: str
    datasets: dict[str, str]
    """Every other dataset used, by name: its release or digest."""
    markers: dict[str, int]
    """Counts: `total`, `sent` (given to an engine), `not_run` (would fit, on a contig no engine ran), and one per reason."""
    contigs: tuple[ContigRun, ...]
    decimals: int | None = None
    calibration: str | None = None
    warnings: tuple[str, ...] = ()
