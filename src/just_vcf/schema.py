"""The frames every loader emits: `facets`, `calls` and `blocks`, and the `links` between facets (docs/SCHEMA.md).

This module is the contract in code: column names, dtypes, the closed vocabularies, contig naming
(SCHEMA.md Decision 7) and the canonical row order (Decision 11). It does no I/O of its own (NCBI36's, GRCh37's
and GRCh38's accessions come from the package table `just_vcf.contig_names` reads). A test compares the
column lists here with the tables in docs/SCHEMA.md, so the two cannot drift apart silently.

Closed vocabularies are `str` enums with a matching `pl.Enum` dtype. Vocabularies that grow
additively (`format_id`, `relation`, `vrs_errors`) stay `pl.String`, because adding a category to a
`pl.Enum` changes the frame's dtype.
"""

import re
from collections.abc import Iterable, Sequence
from itertools import combinations_with_replacement
from enum import Enum

import polars as pl
from pydantic import BaseModel, ConfigDict, field_validator

from just_vcf.contig_names import PRIMARY_ACCESSIONS
from just_vcf.formats.spec import Family

SCHEMA_VERSION = "0.0.30"
"""The frame schema version. Written into parquet metadata as `just_vcf.schema_version` on export."""

SCHEMA_VERSION_KEY = "just_vcf.schema_version"

EMPTY_ALLELE = ""
"""The one spelling of a zero-length allele in `ref`, `source_ref`, `alts`, `source_alleles` and
`gt_alleles`, as VRS writes a zero-length literal: an insertion point's REF (CGI's native files), a
deletion written without its anchor base (CGI's native files, an upload's ALT `-`, F12), and Genos's
`-`. `source_gt` keeps what the file wrote. Such a row is unanchored: `resolve_ref` reads an insertion
point's anchor base and writes it into every allele (RM3), `normalize` anchors a deletion once
`resolve_ref` has read its REF, and `write_vcf` refuses the row until then (VCF has no empty allele).
An anchored insertion point keeps `source_ref = ""`, what the file wrote."""


class RefCheck(str, Enum):
    """The outcome of comparing `source_ref` with `ref` read from the assembly sequence."""

    NOT_RUN = "not_run"
    MATCH = "match"
    MISMATCH = "mismatch"
    UNSTATED = "unstated"
    """`source_ref` is made only of `N` (any case) where the reference reads a base: the source stated
    none to compare (a copy-number caller's REF, F23). Neither a match nor a mismatch; `ref` is read.
    Where the reference reads `N` too (a gap) the letters agree, and the row is `match`."""


SEQUENCE_ALLELE = r"^[ACGTN]*$"
"""A sequence allele, matched against the uppercased string: bases only, the empty allele included
(VRS's zero-length literal). Not `*`, `<*>`, a symbolic allele, a breakend or an ambiguity code."""


def genotype_count(alleles: pl.Expr, ploidy: pl.Expr) -> pl.Expr:
    """VCF's number of genotypes for a Number=G list, C(alleles + ploidy - 1, ploidy), for ploidy 1 to 4;
    null beyond, and where either side is null."""
    a = alleles.cast(pl.Int64)
    return (
        pl.when(ploidy == 1).then(a)
        .when(ploidy == 2).then(a * (a + 1) // 2)
        .when(ploidy == 3).then(a * (a + 1) * (a + 2) // 6)
        .when(ploidy == 4).then(a * (a + 1) * (a + 2) * (a + 3) // 24)
        .otherwise(None)
    )  # fmt: skip


def unstated_sequence_alt() -> pl.Expr:
    """True where a `calls` row's source REF states no base (`ref_check = unstated`, F23) and one of its
    ALTs is a sequence allele: that ALT was spelled against the `N`, not against `ref`, so no reader
    takes it as stated (Decision 2). `N` → `NAC` read beside the reference's `C` would be `C` → `NAC`, an
    allele the source never wrote. A symbolic ALT, no ALT and the REF slot are not affected. False
    where `ref_check` is null (an array row) or `alts` is."""
    sequence = pl.col("alts").list.eval(pl.element().str.to_uppercase().str.contains(SEQUENCE_ALLELE)).list.any()
    return ((pl.col("ref_check") == RefCheck.UNSTATED.value) & sequence).fill_null(False)


SOURCE_REF_READ = "source_ref_read"
"""The `calls` column saying whether the loader read a REF from the source for the row (0.0.27, RM314):
True where it did (any value, CGI's empty REF of an insertion point and a REF of only `N` included: the
row's alleles are the source's), False where the source gave none it could read (an array row, a site
table's row whose REF text was unreadable: its alleles are derived from the genotype against the REF
`resolve_ref` reads), null where it is not known (a row a store migrated from an earlier version could
not prove, Decision 6). Set by every loader and carried by every step: `normalize` and `liftover` clear
`source_ref` on every row they move, so `source_ref` alone no longer says which rows are array rows."""


def source_ref_read_at_load() -> pl.Expr:
    """A loader's `source_ref_read`: True on each row it wrote a `source_ref` for, False on the rest.
    Every loader sets it so before any step can clear `source_ref` (RM314)."""
    return pl.col("source_ref").is_not_null().alias(SOURCE_REF_READ)


def array_row(vcf: bool = False) -> pl.Expr:
    """True on a `calls` row whose alleles are derived from its genotype, not stated by the source: one
    whose loader read no REF (`source_ref_read` False). Where the marker is null (unknown: a migrated
    row, Decision 6) the rule before it is read, which a moved row can defeat: none in a facet the VCF
    loader read (`vcf`), else a row with no `source_ref`. A caller that routes by it counts the rows
    `array_row_unknown` selects and says so."""
    fallback = pl.lit(False) if vcf else pl.col("source_ref").is_null()
    return pl.when(pl.col(SOURCE_REF_READ).is_not_null()).then(~pl.col(SOURCE_REF_READ)).otherwise(fallback)


def array_row_unknown() -> pl.Expr:
    """True on a `calls` row whose `source_ref_read` is null, so that `array_row` read it by the rule
    before the marker: its count goes into the reader's warnings, never passed over."""
    return pl.col(SOURCE_REF_READ).is_null()


class EvidenceBasis(str, Enum):
    """Where a row's evidence came from. Which quantities it has is said by `gl`, `gp` and `dosage`."""

    ASSAY = "assay"
    """The source wrote a record at this position."""
    REF_BLOCK = "ref_block"
    """Materialised from a reference call: a reference block, or, on a `calls` row, a row `liftover` derived
    from a reference call (a `ref` block's base, or a `0/0` record naming an ALT whose lift adds the target's REF)
    where the target assembly writes another base than the source (RM355, D9; a single-base `0/0` record with no ALT
    derives nothing since D17, RM378). Such a row states the source's base as an ALT
    on the target, which no caller called a variant."""
    ABSENCE = "absence"
    """Materialised from a whole-genome callset's silence (charter 11)."""
    INFERRED_FROM_SILENCE = "inferred_from_silence"
    """On a `calls` row: a variant `liftover` inferred from a whole-genome VCF's silence where the target assembly
    writes another base than the source, when asked to (`liftover(..., from_silence=True)`, RM367, D13). Nothing
    covered the base: no row, no block. The facet's silence read as weak reference (`absence_support`), so the
    row states the source's base as an ALT on the target, homozygous at the ploidy of the calls either side; no
    caller called it, and nobody measured it (no `gq`, no `dp`). Weaker than `ref_block`, where a caller stated
    the reference call: silence may also mean the place was never read. Appended last (schema 0.0.30)."""


DERIVED_EVIDENCE: frozenset[str] = frozenset({EvidenceBasis.REF_BLOCK.value, EvidenceBasis.INFERRED_FROM_SILENCE.value})
"""The `evidence_basis` values of a `calls` row `liftover` derived rather than a caller recorded: `ref_block`, a
variant restating a reference call where the target writes another base (RM355), and `inferred_from_silence`, the
same variant inferred from a whole-genome VCF's silence (RM367, D13). Every reader that must tell such a row from a
caller's call tests membership here, never one value: `write_vcf` writes it as `JUST_VCF_EVIDENCE=<value>` and
`load` reads back any value listed here. Not `absence`, which marks a row `genotype_evidence_at` materialises,
never a stored one."""


def derived_evidence() -> pl.Expr:
    """True on a `calls` row whose `evidence_basis` is one of `DERIVED_EVIDENCE` (RM355), False elsewhere."""
    return pl.col("evidence_basis").cast(pl.String).is_in(sorted(DERIVED_EVIDENCE)).fill_null(False)


class BlockKind(str, Enum):
    """What a row of the `blocks` frame covers."""

    REF = "ref"
    NO_CALL = "no_call"


class PhaseSetKind(str, Enum):
    """Which field a phase set came from. Sets of different kinds never merge, even when spelled alike."""

    PS = "ps"
    PSL = "psl"
    CGI_HAPLINK = "cgi_haplink"
    """Complete Genomics' `hapLink` (native `var` and `masterVarBeta`): an id on one haplotype of a
    locus, shared by the haplotypes of other loci on the same molecule. Like a PSL name it is one
    haplotype, not a GT slot; unlike PSL it is keyed per chromosome. just-vcf's own term; VCF has none."""


class AbsenceMeans(str, Enum):
    """What a position absent from a facet means (SCHEMA.md Decision 4)."""

    UNKNOWN = "unknown"
    WEAK_REFERENCE = "weak_reference"
    BLOCKS = "blocks"
    REFERENCE = "reference"
    """Every position the file omits was called reference by its producer: Complete Genomics' VCF,
    which writes its variants and its no-called spans and leaves out what it called reference. Stronger
    than `weak_reference`, whose silence is only the caller not reporting a variant. A position a block
    covers is not omitted: the block says what it is. just-vcf's own term; GA4GH has none."""


class CallsetType(str, Enum):
    """What kind of callset a facet is (RM4). Null when not known."""

    WGS = "wgs"
    WES = "wes"
    PANEL = "panel"
    ARRAY = "array"
    IMPUTED = "imputed"


class SplitSignal(str, Enum):
    """Why a `calls` row looks like one record of a multi-allelic site written one row per ALT (RM270).

    In such a row a `0` can mean another ALT, not REF. Where more than one fits, the first listed wins.
    """

    MARKER = "marker"
    """The row carries a split marker: INFO `OLD_MULTIALLELIC` (vt, Glow), or a bcftools
    `--old-rec-tag` value with its `USED_ALT_IDX` field."""
    SLOT_PATTERN = "slot_pattern"
    """Two or more non-reference rows at one position, each GT slot non-zero in at most one of them."""
    ALL_ZERO_BESIDE_ALT = "all_zero_beside_alt"
    """A fully called all-`0` row beside a non-reference row at the same position."""


class SvClaim(str, Enum):
    """VCF 4.5's INFO `SVCLAIM`, per ALT: what a structural-variant allele claims (SCHEMA.md Decision 6).

    The values are the spec's tokens, verbatim. `.` (the spec's missing value, which for `<CNV>` means
    `D` and for `<INV>`, `<INS>` and a breakend `J`) is kept as a null, never resolved by the type here.
    """

    ABUNDANCE = "D"
    """Copy number changed (read depth, allele frequency), with no evidence of a junction."""
    ADJACENCY = "J"
    """A non-reference adjacency (a break junction), with no evidence of a change in abundance."""
    BOTH = "DJ"
    """Both, consistent with each other: a simple, isolated deletion or tandem duplication."""


class VariantClass(str, Enum):
    """The kind of change one ALT allele makes against its REF."""

    SNV = "snv"
    MNV = "mnv"
    INDEL = "indel"
    SV = "sv"
    """A symbolic ALT (`<DEL>`, `<DUP:TANDEM>`, `<CNV>`) or a breakend. A deletion written out base
    by base is an `indel` whatever its length: the class follows how the file writes the allele."""


class ContentFilter(str, Enum):
    """The one variant class a facet's rows were cut down to (SCHEMA.md Decision 4). Null: none found."""

    SNV_ONLY = "snv_only"
    INDEL_ONLY = "indel_only"
    SV_ONLY = "sv_only"


CONTENT_FILTER_KEEPS: dict[ContentFilter, VariantClass] = {
    ContentFilter.SNV_ONLY: VariantClass.SNV,
    ContentFilter.INDEL_ONLY: VariantClass.INDEL,
    ContentFilter.SV_ONLY: VariantClass.SV,
}
"""The class each content filter keeps; every other class was cut."""


class ContentFilterBasis(str, Enum):
    """What `content_filter` rests on, strongest first."""

    ROWS = "rows"
    """The rows themselves: one class, the others a residue."""
    STATED = "stated"
    """A header line records the filtering command (`bcftools view -v snps`, GATK SelectVariants)."""
    FILE_NAME = "file_name"
    """Only the file name (`.snp.`, `.indel.`): indirect evidence."""


class AssemblyLabelBasis(str, Enum):
    """How a facet's `assembly_label` was obtained."""

    STATED = "stated"
    INFERRED = "inferred"


class ChipBasis(str, Enum):
    """How a facet's `chip` was obtained: written in the file's header, or read off its probe set."""

    STATED = "stated"
    INFERRED = "inferred"


class StrandCheck(str, Enum):
    """What `resolve_ref` found about the strand an array facet's genotypes are written on (F13).

    Null when the check did not run: not an array, REF not read yet, or too few heterozygous rows.
    """

    FORWARD = "forward"
    """Heterozygous rows carry the reference base, as forward-strand genotypes must."""
    MIXED = "mixed"
    """A share of heterozygous rows carry the complement of the reference base and not the base itself:
    part of the probes is written on the minus strand."""


class GlSource(str, Enum):
    """The FORMAT key(s) a VCF facet's `gl` is read from, by the header's declarations (Decision 3).

    GL and PL state one quantity, likelihoods, on two scales, and load equal into `gl`; this says which
    was written. Null: the facet carries no likelihoods (not a VCF, or a header declaring neither key
    with a genotype count). just-vcf's own vocabulary."""

    GL = "gl"
    """GL alone: log10 likelihoods as written (CGAPipeline's phred-unit GL as GL / 10)."""
    PL = "pl"
    """PL alone: phred-scaled likelihoods, read as `-PL/10`."""
    GL_OVER_PL = "gl_over_pl"
    """Both declared: a row's `gl` is its GL, and its PL only where the GL is missing or does not fit
    the genotypes. Which key a given row took is not kept."""


def enum_dtype(vocabulary: type[Enum]) -> pl.Enum:
    """The `pl.Enum` dtype for a closed vocabulary, categories in declaration order."""
    return pl.Enum([member.value for member in vocabulary])


STEP_ROLES: frozenset[str] = frozenset({"align", "call", "filter", "normalize", "merge", "lift", "annotate", "phase", "other"})
"""What a step of `facets.method_steps` did (SCHEMA.md Decision 5). An open vocabulary that grows
additively, so the column is `pl.String`: `other` holds a step the header records whose role is none
of the rest (a format conversion, a gvcftools pass)."""

STATED_ROUTES: frozenset[str] = frozenset({"linear", "lifted_reads", "graph_projected"})
"""How the reads reached the reference the calls are on, as the caller states it (`facets.stated_route`,
SCHEMA.md Decision 5, RM320): `linear`, aligned to it by a linear aligner; `lifted_reads`, aligned to
another assembly and the alignments lifted onto it before calling; `graph_projected`, aligned to a
pangenome graph and projected onto it. A constrained vocabulary that grows additively, so the column is
`pl.String` and `stated_route` refuses anything else. A lift of the calls is no route: that is a
`liftover_to` link (Decision 12)."""

STATED_COLUMNS: tuple[str, ...] = ("stated_library", "stated_aligner", "stated_route")
"""The `facets` columns the caller states and no reader fills (RM320), in schema order."""


def stated_route(value: str | None) -> str | None:
    """`value` if it is one of `STATED_ROUTES` or None (not stated); anything else is refused."""
    if value is not None and value not in STATED_ROUTES:
        raise ValueError(f"stated_route {value!r} is not one of {', '.join(sorted(STATED_ROUTES))}; leave it None where it is not known")
    return value


def stated_provenance(library: str | None, aligner: str | None, route: str | None) -> dict[str, str | None]:
    """The `STATED_COLUMNS` of a facet from what the caller states, each None where not stated: a blank
    library or aligner is refused, as is a route outside `STATED_ROUTES`."""
    for name, value in (("stated_library", library), ("stated_aligner", aligner)):
        if value is not None and not value.strip():
            raise ValueError(f"{name} must be a non-empty label, or None where it is not stated")
    return dict(zip(STATED_COLUMNS, (library, aligner, stated_route(route))))


METHOD_STEP = pl.Struct(
    {"tool": pl.String, "version": pl.String, "role": pl.String, "options": pl.List(pl.String), "line": pl.String}
)
"""One step of the method chain a header records, in the order the steps ran (`just_vcf.source`)."""

_CONTIG_MAP = pl.List(pl.Struct({"source": pl.String, "chrom": pl.String}))

FACETS = pl.Schema(
    {
        "facet_id": pl.String,
        "source_sha256": pl.String,
        "source_path": pl.String,
        "member": pl.String,
        "format_id": pl.String,
        "family": enum_dtype(Family),
        "vendor": pl.String,
        "caller": pl.String,
        "caller_version": pl.String,
        "ploidy_statements": pl.List(pl.String),
        "sample": pl.String,
        "assembly_label": pl.String,
        "assembly_label_basis": enum_dtype(AssemblyLabelBasis),
        "seqcol_digest": pl.String,
        "sorted_name_length_pairs_digest": pl.String,
        "ref_seqcol_digest": pl.String,
        "resolve_version": pl.UInt32,
        "resolve_inputs": pl.String,
        "callset_type": enum_dtype(CallsetType),
        "absence_means": enum_dtype(AbsenceMeans),
        "variant_classes": pl.List(pl.Struct({"variant_class": enum_dtype(VariantClass), "alleles": pl.UInt64})),
        "content_filter": enum_dtype(ContentFilter),
        "content_filter_basis": enum_dtype(ContentFilterBasis),
        "phasing_method": pl.String,
        "reference": pl.String,
        "aligner": pl.String,
        "aligner_version": pl.String,
        "stated_library": pl.String,
        "stated_aligner": pl.String,
        "stated_route": pl.String,
        "method_steps": pl.List(METHOD_STEP),
        "derived_from": pl.String,
        "relation": pl.String,
        "contig_map": _CONTIG_MAP,
        "header_contigs": pl.List(pl.Struct({"name": pl.String, "length": pl.UInt64, "md5": pl.String})),
        "vcf_version": pl.String,
        "sample_meta": pl.List(pl.String),
        "dropped_fields": pl.List(pl.String),
        "split_marker": pl.String,
        "gl_source": enum_dtype(GlSource),
        "derivation_inputs": pl.List(pl.Struct({"role": pl.String, "name": pl.String, "sha256": pl.String})),
        "chip": pl.String,
        "chip_basis": enum_dtype(ChipBasis),
        "strand_check": enum_dtype(StrandCheck),
        "subject": pl.String,
    }
)
"""One row per facet (SCHEMA.md Decision 5)."""

CALLS = pl.Schema(
    {
        "facet_id": pl.String,
        "chrom": pl.String,
        "pos": pl.UInt32,
        "end_pos": pl.UInt32,
        "ids": pl.List(pl.String),
        "ref": pl.String,
        "source_ref": pl.String,
        "source_ref_read": pl.Boolean,
        "ref_check": enum_dtype(RefCheck),
        "alts": pl.List(pl.String),
        "source_alleles": pl.List(pl.String),
        "vrs_allele_ids": pl.List(pl.String),
        "vrs_errors": pl.List(pl.String),
        "gt_alleles": pl.List(pl.String),
        "gt": pl.List(pl.UInt8),
        "source_gt": pl.String,
        "phased": pl.List(pl.Boolean),
        "phase_sets": pl.List(pl.String),
        "phase_set_kinds": pl.List(enum_dtype(PhaseSetKind)),
        "phase_set_ordinals": pl.List(pl.UInt32),
        "phase_set_qualities": pl.List(pl.UInt16),
        "gl": pl.List(pl.Float32),
        "gp": pl.List(pl.Float32),
        "dosage": pl.Float32,
        "imputation_r2": pl.Float32,
        "imputation_empirical_r2": pl.Float32,
        "evidence_basis": enum_dtype(EvidenceBasis),
        "gq": pl.UInt16,
        "hq": pl.List(pl.UInt16),
        "dp": pl.UInt32,
        "ad": pl.List(pl.UInt32),
        "qual": pl.Float32,
        "filters": pl.List(pl.String),
        "sample_filters": pl.List(pl.String),
        "split_signal": enum_dtype(SplitSignal),
        "sv_type": pl.String,
        "cipos": pl.List(pl.Int32),
        "ciend": pl.List(pl.Int32),
        "copy_number": pl.Float32,
        "alt_copy_numbers": pl.List(pl.Float32),
        "sv_claim": pl.List(enum_dtype(SvClaim)),
        "svlen": pl.List(pl.UInt32),
    }
)
"""One row per site per facet (SCHEMA.md Decision 6)."""

EXTRA = "extra"
"""The optional last `calls` column of a VCF load given `keep_fields` (SCHEMA.md Decision 9 B): a struct
whose fields are the kept INFO and FORMAT keys, named by namespace (`info.DP`, `format.JDP`). Its
shape differs per facet, so it is not part of `CALLS`: a frame without it is the shared schema."""


def calls_schema(frame_schema: pl.Schema) -> pl.Schema:
    """`CALLS`, with `extra` after its last column where `frame_schema` holds one (Decision 9 B)."""
    if EXTRA not in frame_schema:
        return CALLS
    return pl.Schema({**CALLS, EXTRA: frame_schema[EXTRA]})


def calls_columns(frame: pl.LazyFrame | pl.DataFrame) -> list[str]:
    """The names of `CALLS`, and `extra` where `frame` holds it: what a step that keeps the calls'
    columns selects, so a kept field passes through it."""
    return calls_schema(frame.collect_schema()).names()


EXTRA_TYPES: frozenset[str] = frozenset({"Integer", "Float", "Flag", "Character", "String"})
"""The Types a header declares an INFO or FORMAT key with (VCF 4.3 §1.4.2, `ExtraDeclaration.type`)."""

EXTRA_PER_ALLELE: frozenset[str] = frozenset({"A", "R"})
"""The Numbers of a list with one value per ALT (`A`) or per allele, REF first (`R`): the lists a step
that splits, joins or swaps alleles carries value by value (SCHEMA.md Decision 9 B)."""

EXTRA_NUMBER = re.compile(r"\A(?:\d+|[ARG.])\Z")
_EXTRA_KEY = re.compile(r'\A[^\s,;=:<>"]+\Z')
"""A key a header line and a record can hold. VCF 4.3's own rule is narrower (`VCF_KEY`): a key a 4.2
file declares outside it is read, kept and described here, and left out by the writers."""

VCF_KEY = re.compile(r"\A(?:[A-Za-z_][0-9A-Za-z_.]*|1000G)\Z")
"""The INFO and FORMAT keys VCF 4.3 allows (§1.6.1): the version `write_vcf` writes."""


def declared_dtype(number: str, kind: str) -> pl.DataType:
    """The dtype polars-bio reads a key declared with `number` and `kind` (its Type) as: Integer as
    `i32`, Float as `f32`, String and Character as text, Flag as a boolean; a list wherever the Number
    is not 1 (A, R, G, ., a count above one), a Flag excepted. A Type that is none of these is text."""
    if kind == "Flag":
        return pl.Boolean
    scalar = {"Integer": pl.Int32, "Float": pl.Float32}.get(kind, pl.String)
    return scalar if number == "1" else pl.List(scalar)


class ExtraDeclaration(BaseModel):
    """How the header declared one key `keep_fields` read into `calls.extra` (SCHEMA.md Decision 9 B,
    RM312): what `write_vcf` and `write_vcf_zarr` write it back under, and what tells a step that moves
    alleles whether a list runs over them. `Loaded.extra_declarations` holds one per field of `extra`
    that was read, sorted by name; a field with none (a key the file does not declare, or one that could
    not be read) is null on every row and is written by neither writer."""

    model_config = ConfigDict(frozen=True)

    name: str
    """The field's name in `extra`: `info.DP`, `format.JDP`."""
    number: str
    """The declaration's Number as written: `1`, `A`, `R`, `G`, `.` or another count."""
    type: str
    """The declaration's Type, one of `EXTRA_TYPES`."""
    description: str
    """The declaration's Description, its quotes and their escapes (`\\"`, `\\\\`) undone."""

    @field_validator("name")
    @classmethod
    def _named(cls, value: str) -> str:
        namespace, dot, key = value.partition(".")
        if not dot or namespace not in ("info", "format") or not _EXTRA_KEY.match(key):
            raise ValueError(f"{value!r} is not 'info.KEY' or 'format.KEY' with a key a header line can hold")
        return value

    @field_validator("number")
    @classmethod
    def _numbered(cls, value: str) -> str:
        if not EXTRA_NUMBER.match(value):
            raise ValueError(f"Number {value!r} is not a count, A, R, G or .")
        return value

    @field_validator("type")
    @classmethod
    def _typed(cls, value: str) -> str:
        if value not in EXTRA_TYPES:
            raise ValueError(f"Type {value!r} is not one of {', '.join(sorted(EXTRA_TYPES))}")
        return value

    @field_validator("description")
    @classmethod
    def _one_line(cls, value: str) -> str:
        if any(char in value for char in "\r\n"):
            raise ValueError("a Description holds no line break")
        return value

    @property
    def namespace(self) -> str:
        """`INFO` or `FORMAT`, as the header names it."""
        return self.name.partition(".")[0].upper()

    @property
    def key(self) -> str:
        """The key as the header names it: `DP` for `info.DP`."""
        return self.name.partition(".")[2]

    @property
    def dtype(self) -> pl.DataType:
        """The dtype the field holds when read under this declaration (`declared_dtype`)."""
        return declared_dtype(self.number, self.type)


def extra_declared(frame_schema: pl.Schema, declarations: Sequence[ExtraDeclaration]) -> dict[str, ExtraDeclaration]:
    """The fields of `extra` with a declaration of the same name whose dtype is the one the field holds,
    each → its declaration. A field without one, or held under another dtype (a person's struct widened
    across files, a frame built by hand), is not described by it, and nothing is read from a guess."""
    if EXTRA not in frame_schema:
        return {}
    by_name = {declaration.name: declaration for declaration in declarations}
    return {
        field.name: by_name[field.name]
        for field in frame_schema[EXTRA].fields
        if field.name in by_name and by_name[field.name].dtype == field.dtype
    }


def extra_per_allele(frame_schema: pl.Schema, declarations: Sequence[ExtraDeclaration]) -> dict[str, str]:
    """The fields of `extra` declared per ALT or per allele (`EXTRA_PER_ALLELE`) → `A` or `R`: the lists a
    step that splits, joins or swaps alleles carries value by value."""
    declared = extra_declared(frame_schema, declarations)
    return {name: declaration.number for name, declaration in declared.items() if declaration.number in EXTRA_PER_ALLELE}


def genotype_order(alleles: int, ploidy: int) -> list[tuple[int, ...]]:
    """VCF's genotype order over `alleles` alleles at `ploidy` (VCF 4.3 §1.6.2, Number=G): each genotype
    as its allele indices ascending, ordered by the last index first, then the one before it, and so on.
    Diploid `j/k` (j <= k) is at `k(k+1)/2 + j`; haploid `a` at `a`."""
    return sorted(combinations_with_replacement(range(alleles), ploidy), key=lambda genotype: genotype[::-1])


def genotypes_shifted(values: list, alleles: int, ploidy: int) -> list:
    """A per-genotype list over `alleles` alleles at `ploidy`, re-placed for one allele added before them all
    (every index one higher, RM352): each value moves to its genotype's new place, and every genotype holding the
    added allele is missing (None), since no value was given for it."""
    order = genotype_order(alleles + 1, ploidy)
    index = {genotype: position for position, genotype in enumerate(order)}
    out: list = [None] * len(order)
    for position, genotype in enumerate(genotype_order(alleles, ploidy)):
        out[index[tuple(a + 1 for a in genotype)]] = values[position]
    return out


def extra_per_genotype(frame_schema: pl.Schema, declarations: Sequence[ExtraDeclaration]) -> list[str]:
    """The FORMAT fields of `extra` declared per genotype (Number `G`): the lists `liftover`'s swap
    reorders by the genotype permutation the swap implies, at the ploidy the call's GT shows (RM313). An
    INFO list declared G is not one of them: it is the site's, and no one call's GT tells its ploidy."""
    declared = extra_declared(frame_schema, declarations)
    return [name for name, declaration in declared.items() if declaration.number == "G" and declaration.namespace == "FORMAT"]


def extra_list_fields(frame_schema: pl.Schema, declarations: Sequence[ExtraDeclaration] = (), *, genotypes: bool = False) -> list[str]:
    """The list fields of `extra` a step that splits, joins or reorders a row's alleles withholds: a list
    over the genotypes (Number `G`), whose slice for one ALT is part of a vector that may be a
    distribution (a posterior over part of the genotypes is not one, as `normalize` withholds GP); a list
    of no fixed length (`.`), which may or may not run over the alleles; and any list with no declaration
    (`extra_declared`). A per-allele list (`extra_per_allele`) is carried by the step, and a fixed count
    (`Number=2`) stands as a scalar does: it is the site's or the sample's, not an allele's. `genotypes`
    is for a step that only reorders a row's alleles (`liftover`'s swap): it carries a FORMAT list over
    the genotypes too (`extra_per_genotype`), so such a list is not named here."""
    if EXTRA not in frame_schema:
        return []
    declared = extra_declared(frame_schema, declarations)
    carried = set(extra_per_genotype(frame_schema, declarations)) if genotypes else set()
    return [
        field.name
        for field in frame_schema[EXTRA].fields
        if isinstance(field.dtype, pl.List)
        and field.name not in carried
        and not (field.name in declared and (declared[field.name].number in EXTRA_PER_ALLELE or declared[field.name].number.isdigit()))
    ]


def extra_rebuilt(frame_schema: pl.Schema, fields: dict[str, pl.Expr]) -> list[pl.Expr]:
    """`extra` with the named fields given by `fields` (each cast to the field's dtype), the rest as they
    are; nothing for a frame without `extra` or with no field to replace."""
    if EXTRA not in frame_schema or not fields:
        return []
    struct = pl.col(EXTRA).struct
    return [
        pl.struct(
            [
                (fields[field.name].cast(field.dtype) if field.name in fields else struct.field(field.name)).alias(field.name)
                for field in frame_schema[EXTRA].fields
            ]
        ).alias(EXTRA)
    ]


def extra_lists_withheld(
    frame_schema: pl.Schema, where: pl.Expr, declarations: Sequence[ExtraDeclaration] = (), *, genotypes: bool = False
) -> list[pl.Expr]:
    """`extra` with each list field `extra_list_fields` names null where `where` holds (a row whose
    alleles a step split, joined or reordered), the rest as they are; nothing for a frame without such a
    field. A value that cannot be told to follow its allele is withheld, never guessed. `genotypes` as for
    `extra_list_fields`."""
    struct = pl.col(EXTRA).struct
    lists = extra_list_fields(frame_schema, declarations, genotypes=genotypes)
    return extra_rebuilt(frame_schema, {name: pl.when(where).then(None).otherwise(struct.field(name)) for name in lists})


def extra_lists_held(frame_schema: pl.Schema, declarations: Sequence[ExtraDeclaration] = (), *, genotypes: bool = False) -> pl.Expr:
    """True on a row where any field `extra_list_fields` names holds a value: what `extra_lists_withheld`
    would withhold there, for its count. False on a frame with none. `genotypes` as for `extra_list_fields`."""
    lists = extra_list_fields(frame_schema, declarations, genotypes=genotypes)
    if not lists:
        return pl.lit(False)
    return pl.any_horizontal(pl.col(EXTRA).struct.field(name).is_not_null() for name in lists).fill_null(False)


def extra_withheld_warning(rows: int, step: str) -> str:
    """The one warning a step gives for the rows whose `extra` list fields it withheld."""
    return (
        f"{rows} row(s) had kept list field(s) in extra (keep_fields) withheld: {step}, and the list runs over the "
        "genotypes (Number=G), has no fixed length (Number=.) or has no declaration that says which"
    )


def extra_unfit_warning(rows: int, step: str) -> str:
    """The one warning a step gives for the rows whose per-allele `extra` lists (`extra_per_allele`), or
    per-genotype ones on a swap (`extra_per_genotype`), it withheld because a list did not hold the count
    its Number declares."""
    return (
        f"{rows} row(s) had kept per-allele list field(s) in extra (keep_fields) withheld: {step}, and the list does not "
        "hold one value per ALT (Number=A), per allele (Number=R) or per genotype at the call's ploidy (Number=G) as declared"
    )


BLOCKS = pl.Schema(
    {
        "facet_id": pl.String,
        "chrom": pl.String,
        "pos": pl.UInt32,
        "end_pos": pl.UInt32,
        "kind": enum_dtype(BlockKind),
        "gq": pl.UInt16,
        "dp_min": pl.UInt32,
        "gl": pl.List(pl.Float32),
        "ploidy": pl.UInt8,
    }
)
"""Reference and no-call intervals, for formats that have them (SCHEMA.md Decision 4). `ploidy` is the number of
haplotypes the block's own GT was written with (`0/0` two, `0` one, `./.` two), null where the source wrote no GT
or a GT that shows none (schema 0.0.29, RM355)."""

_DERIVATION_INPUTS = pl.List(pl.Struct({"role": pl.String, "name": pl.String, "sha256": pl.String}))

LINKS = pl.Schema(
    {
        "from_facet_id": pl.String,
        "to_facet_id": pl.String,
        "relation": pl.String,
        "provenance": pl.Struct({"step": pl.String, "step_version": pl.String, "derivation_inputs": _DERIVATION_INPUTS}),
    }
)
"""One row per link between two facets: the facet graph's edges (SCHEMA.md Decision 12, `just_vcf.links`)."""


# Contig names (Decision 7). Every accepted spelling is listed; nothing is stripped by pattern, so
# `chrM` cannot turn into `M` and fall out of a join against `MT`.
_PRIMARY = [str(n) for n in range(1, 23)] + ["X", "Y"]
CONTIG_ALIASES: dict[str, str] = {
    **{name: name for name in _PRIMARY},
    **{f"{prefix}{name}": name for prefix in ("chr", "Chr", "CHR") for name in _PRIMARY},
    **{spelling: "MT" for spelling in ("MT", "M", "chrM", "chrMT", "ChrM", "CHRM")},
    "XY": "XY",
}
"""Source spelling → canonical `chrom`. A name not listed keeps its source spelling. PLINK's numeric codes
are not spellings and are not here (`PLINK_CONTIG_CODES`)."""

PLINK_CONTIG_CODES: dict[str, str] = {"23": "X", "24": "Y", "25": "XY", "26": "MT"}
"""PLINK's chromosome codes past the autosomes: 23 X, 24 Y, 25 the X pseudo-autosomal region (`XY`, PLINK's
name for it), 26 the mitochondrion. Only the formats that write them read them (`plink_codes=True`): PLINK's
text tables and the array exports that follow its numbering, a panel's integer chromosome, a PLINK 2 fileset
of a human set (`loading.pgen_human`), and a VCF PLINK wrote for a human genome (`plink_numbered_vcf`,
RM364). `--output-chr chr26`'s spelling, `chr23` to `chr26`, is `PLINK_CHR_CODES`, read wherever these are. Any other VCF, a BAM or a coverage file names its contigs in its own header, where a contig 23 is a
genome's 23rd (any genome with more than 22 numbered autosomes) and stays `23` (RM357, S13)."""

PLINK_CHR_CODES: dict[str, str] = {f"chr{code}": name for code, name in PLINK_CONTIG_CODES.items()}
"""The codes as PLINK writes them under `--output-chr chr26`, "'chr' followed by a numeric code"
(https://www.cog-genomics.org/plink/2.0/data): `chr23` to `chr26`, lower case. Read wherever the bare codes are
(`plink_codes=True`, RM368): a file that numbers X 23 numbers it so with the prefix too."""

PLINK_CODE_NAMES: dict[str, str] = {**PLINK_CONTIG_CODES, **PLINK_CHR_CODES}
"""Every spelling of a PLINK code (`PLINK_CONTIG_CODES`, `PLINK_CHR_CODES`) → the contig it numbers."""

PLINK_CHR_NAMES: dict[str, str] = {"chrXY": "XY"}
"""PLINK's code 25 under `--output-chr chrM` (or `chrMT`), which writes "'chr' followed by a letter code"
(https://www.cog-genomics.org/plink/2.0/data): `chrXY`, X's pseudo-autosomal region (RM376 item 3). The other letter
codes it writes, `chrX`, `chrY` and `chrM`, are spellings every reader takes (`CONTIG_ALIASES`); this one is read only
where the codes are (`plink_codes=True`), so a facet that maps it to `XY` read them (`reads_plink_codes`)."""

CHM13_ACCESSIONS: dict[str, str] = {
    # GenBank, GCA_009914755.4: chr1 is CP068277.2 counting down to chr22 CP068256.2 and chrX CP068255.2.
    **{f"CP0682{77 - index:02d}.2": name for index, name in enumerate([*_PRIMARY[:22], "X"])},
    "CP086569.2": "Y",
    "CP068254.1": "MT",
    # RefSeq, GCF_009914755.1: NC_060925.1 (chr1) to NC_060948.1 (chrY). RefSeq has no mitochondrion.
    **{f"NC_0609{25 + index}.1": name for index, name in enumerate(_PRIMARY)},
}
"""T2T-CHM13v2.0's sequence accessions → canonical `chrom`, versions verbatim, from NCBI's assembly
report for GCA_009914755.4 (docs/PROVENANCE.md). An accession names one sequence of one assembly, so
mapping it is safe in a way a bare `chr` strip is not. NCBI36's, GRCh37's and GRCh38's assembled
molecules map the same way (`just_vcf.contig_names.PRIMARY_ACCESSIONS`, F19, RM4); their scaffolds keep their source
name and are matched against a reference store by `contig_names.scaffold_names`."""

CONTIG_ALIASES.update(CHM13_ACCESSIONS)
CONTIG_ALIASES.update(PRIMARY_ACCESSIONS)
_PLINK_ALIASES: dict[str, str] = {**CONTIG_ALIASES, **PLINK_CODE_NAMES, **PLINK_CHR_NAMES}
"""`CONTIG_ALIASES` with PLINK's codes added, bare and `chr`-prefixed (`PLINK_CODE_NAMES`), and `chrXY`
(`PLINK_CHR_NAMES`): what `plink_codes=True` reads by."""

CONTIG_RANK: dict[str, int] = {name: rank for rank, name in enumerate([*_PRIMARY, "MT", "XY"])}
"""Sort rank of the canonical names; any other contig sorts after them, by name."""


def canonical_chrom(name: str, *, plink_codes: bool = False) -> str:
    """The canonical `chrom` for a source contig name; with `plink_codes`, PLINK's codes 23 to 26 read as
    the contigs they number (`PLINK_CONTIG_CODES`), for the formats that write them."""
    return (_PLINK_ALIASES if plink_codes else CONTIG_ALIASES).get(name, name)


def canonical_chrom_expr(column: str, *, plink_codes: bool = False) -> pl.Expr:
    """`canonical_chrom` as a Polars expression over a string column, applied one batch at a time.

    polars 1.44's streaming engine runs `replace` with a mapping as a columnar function it cannot
    split into batches (an in-memory fallback), and holds every other column of the plan beside it
    until that function has the whole column: `load`'s `calls` sink over a 9.65M-call gVCF held 8 GB
    for 2.6 GB of rows (F26). The mapping is elementwise, so each batch is mapped on its own and the
    plan streams; the values are the ones `replace` over the whole column gives."""
    return pl.col(column).map_batches(_canonical_plink_batch if plink_codes else _canonical_batch, return_dtype=pl.String, is_elementwise=True)


def _canonical_batch(names: pl.Series) -> pl.Series:
    return names.cast(pl.String).replace(CONTIG_ALIASES)


def _canonical_plink_batch(names: pl.Series) -> pl.Series:
    return names.cast(pl.String).replace(_PLINK_ALIASES)


def contig_map(source_names: list[str], *, plink_codes: bool = False) -> list[dict[str, str]]:
    """The facet's `contig_map`: every source name seen, with its canonical name (`canonical_chrom`, read
    with `plink_codes` as the loader read the rows), sorted by source."""
    return [{"source": name, "chrom": canonical_chrom(name, plink_codes=plink_codes)} for name in sorted(set(source_names))]


def reads_plink_codes(mapping: Sequence[dict] | None) -> bool:
    """Whether a facet's `contig_map` shows PLINK's codes read: a code, bare or `chr`-prefixed (`PLINK_CODE_NAMES`),
    mapped to the contig it numbers (`23` or `chr23` to `X`), or `chrXY` mapped to `XY` (`PLINK_CHR_NAMES`). Without the codes a code maps to itself, so this is
    exact wherever the facet has rows on a coded contig, and False where it has none."""
    return any(PLINK_CODE_NAMES.get(entry["source"], PLINK_CHR_NAMES.get(entry["source"])) == entry["chrom"] for entry in mapping or [])


def header_chrom(name: str, mapping: Sequence[dict] | None) -> str:
    """The canonical name of a header contig (`header_contigs`) as its facet read the rows: by the facet's
    `contig_map` where the contig has rows, else with PLINK's codes where the map shows them read
    (`reads_plink_codes`). A PLINK VCF's `##contig=<ID=23>` is then the X its rows are on, not a second contig."""
    for entry in mapping or []:
        if entry["source"] == name:
            return entry["chrom"]
    return canonical_chrom(name, plink_codes=reads_plink_codes(mapping))


_PLINK_SOURCE = re.compile(r"^PLINKv\d")
"""The `##source` PLINK writes into a VCF: `PLINKv1.9` (`plink --recode vcf`, 1.9's `plink_data.c`) and
`PLINKv2.0` (`plink2 --export vcf`, `AppendVcfHeaderStart` in 2.0's `plink2_data.cc`)."""

_PLINK_HIGHEST_HUMAN_CODE = 26


def plink_numbered_vcf(meta: Sequence[str], names: Iterable[str]) -> bool:
    """Whether a VCF's contigs 23 to 26 are PLINK's codes for X, Y, XY and MT (RM364).

    PLINK 1.9 writes its codes into a VCF by default (`--output-chr 26`); PLINK 2 writes X, Y and MT by name
    by default, and the codes under `--output-chr 26`. Read so where `##source` names PLINK (`_PLINK_SOURCE`)
    and the header has no `##chrSet` line, the rule `loaders.pgen` reads a `.pvar` by: PLINK 2 writes one
    whenever the chromosome set is not the human default. PLINK 1.9 never writes `##chrSet`, so its
    `--dog` or `--cow` VCF looks human by that rule; a contig numbered past 26 (`names`: the header's and
    the rows') is then no human code, and every contig stays as named (`plink_human_set`). The loader also
    reads the header's lengths: a coded contig longer than any human contig its code numbers is no human one
    (`assembly.codes_longer_than_human`, RM368). What neither tells apart is stated in docs/SCHEMA.md."""
    if not any(line.startswith("##source=") and _PLINK_SOURCE.match(line[len("##source=") :]) for line in meta):
        return False
    return plink_human_set(meta, names)


def plink_human_set(meta: Sequence[str], names: Iterable[str]) -> bool:
    """Whether a file PLINK wrote numbers a human chromosome set, as far as its names and header say: no `##chrSet`
    line (PLINK 2 writes one for any other set) and no contig numbered past 26, bare or `chr`-prefixed (PLINK 1.9
    writes no `##chrSet`, and its dog's X is 39). Read for a VCF PLINK wrote (`plink_numbered_vcf`) and a PLINK 2
    fileset (`loaders.pgen`, `meta` its `.pvar`'s `##` lines, `names` its rows' and header's contigs)."""
    if any(line.startswith("##chrSet=") for line in meta):
        return False
    return not any((number := _contig_number(name)) is not None and number > _PLINK_HIGHEST_HUMAN_CODE for name in names)


_AUTOSOME_COUNT = 22
"""How many numbered autosomes a human genome has; a contig numbered past it is no human one's."""


def _contig_number(name: str) -> int | None:
    """The number a contig name is, bare (`23`) or after a `chr`, `Chr` or `CHR` (`chr23`, a dog's VCF); None
    for any other name, one with a leading zero included. Read for detection only: the name is kept as written."""
    digits = name[3:] if name[:3] in _CHR_PREFIXES else name
    return int(digits) if digits.isascii() and digits.isdigit() and not digits.startswith("0") else None


_CHR_PREFIXES = frozenset({"chr", "Chr", "CHR"})


def numbered_past_autosomes(chroms: Iterable[str]) -> list[str]:
    """The canonical contig names that are a number past 22 (`23`, `chr38`), in numeric order. A human genome
    numbers no contig so once PLINK's codes have been read (`PLINK_CONTIG_CODES`); a genome with more
    autosomes does (S13), bare or `chr`-prefixed, which `CONTIG_ALIASES` leaves as written past `chr22`."""
    numbered = {name: number for name in chroms if (number := _contig_number(name)) is not None}
    return sorted((name for name, number in numbered.items() if number > _AUTOSOME_COUNT), key=lambda name: (numbered[name], name))


def past_autosomes_warning(chroms: Iterable[str]) -> str | None:
    """The one warning for a file whose contigs are numbered past 22 (`numbered_past_autosomes`), or None.
    The contigs are kept as named; the file is not read as a human genome's, whose X, Y and mitochondrion
    PLINK numbers 23 to 26 in its own tables and in the VCFs it writes. A human VCF written with PLINK's
    numbering by another tool, whose `##source` does not name PLINK, gets it too: its 23 is kept as 23, never
    guessed to be X (`plink_numbered_vcf`)."""
    past = numbered_past_autosomes(chroms)
    if not past:
        return None
    shown = ", ".join(past[:8]) + (", ..." if len(past) > 8 else "")
    return (
        f"{len(past)} contig(s) numbered past 22 ({shown}) kept as named: a human genome numbers 22 autosomes, so these "
        "are not read as X, Y, XY or MT (PLINK's codes, read only in its text tables, the array exports and a VCF PLINK wrote), and "
        "what just-vcf reads by a human genome's layout (the build from contig lengths, the karyotype, the callset type) "
        "does not describe a genome with more autosomes; no callset type is inferred from the rows"
    )


def canonical_order(frame: pl.LazyFrame) -> pl.LazyFrame:
    """Sort a `calls` or `blocks` frame into the canonical order (Decision 11).

    `facet_id`, then contig rank (the canonical names first, then other names as strings), then
    `pos`, `end_pos`, and for `calls` `source_ref` and `alts`. Nulls sort last. Until a facet's
    sequence collection is known, the rank is the fixed one in `CONTIG_RANK`.
    """
    return frame.sort(canonical_keys(frame.collect_schema().names()), nulls_last=True, maintain_order=True)


def canonical_keys(names: Sequence[str]) -> list[pl.Expr]:
    """The sort keys of `canonical_order` for a frame with columns `names` (`source_ref` and `alts` where it
    has them), to be sorted with nulls last and the input order kept among ties."""
    rank = pl.col("chrom").replace_strict(CONTIG_RANK, default=len(CONTIG_RANK), return_dtype=pl.UInt16)
    keys: list[pl.Expr] = [pl.col("facet_id"), rank, pl.col("chrom"), pl.col("pos"), pl.col("end_pos")]
    if "source_ref" in names:
        keys += [pl.col("source_ref"), pl.col("alts").list.join(",")]
    return keys


def empty(schema: pl.Schema) -> pl.LazyFrame:
    """An empty frame of `schema`."""
    return pl.LazyFrame(schema=schema)


def conform(frame: pl.LazyFrame, schema: pl.Schema) -> pl.LazyFrame:
    """`frame` with exactly `schema`'s columns, in order: missing columns are added as nulls.

    A column present in `frame` with another dtype is cast strictly, so a value that does not fit
    (a position past `u32`) raises instead of turning into a null.
    """
    present = frame.collect_schema()
    unknown = [name for name in present.names() if name not in schema]
    if unknown:
        raise ValueError(f"columns not in the schema: {', '.join(unknown)}")
    return frame.select(
        [
            pl.col(name).cast(dtype, strict=True) if name in present else pl.lit(None, dtype=dtype).alias(name)
            for name, dtype in schema.items()
        ]
    )
