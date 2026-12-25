"""Load a PLINK 2 fileset (`pgen`): the `.pgen` genotype matrix with its `.pvar` and `.psam` (RM358).

polars-bio reads the fileset (`register_pgen`, queried by `pb.sql`: `registered`), one row per `.pvar` variant
with the chosen sample's genotype, and this module makes `calls` rows of it, one facet per sample. What the fileset does not
state stays unknown: it has no depth, quality, FILTER, reference blocks or caller, and its build is
known only where the `.pvar` header states it (`##reference`, `##contig` lengths, read by the VCF rules).

**Whose REF.** A `.pvar` writes REF and ALT, but PLINK 2 keeps, in the `.pgen` header, whether each REF
is known or *provisional*: a PLINK 1 import gives every variant a provisional REF (A2, by PLINK 1's
convention the major allele, not the reference's).
The control byte's bits 6-7 say it for the fileset (`PROVISIONAL_STATEMENTS`): no REF provisional, every
REF provisional, or one flag per variant; 0 (not stored) states nothing either way. A row whose REF the
header states as known is a VCF-shaped row (`source_ref`, `alts`, `gt` indices, `ref_check = not_run`):
`resolve_ref` compares that REF with the reference. Every other row is a row of observed letters, as an
array's: `gt_alleles` only, `source_ref_read` False, so `resolve_ref` reads REF from the reference and
derives the ALTs, and never confirms an A1/A2 guess. Letters are read only at a site whose every allele is
one base: at an indel, which allele is REF decides the span, and a lone `A` of `AT`/`A` would read as a
reference base, so such a genotype is left unread. A headerless `.pvar` in BIM column order is read the
same way whatever the header says, since BIM's allele columns are A1/A2.

**Genotypes.** A PGEN hardcall is two alleles: PLINK 2 writes a haploid call (a male's X outside the
pseudo-autosomal regions) as a homozygous pair, so the pair is not the file's statement of ploidy. The
`.psam`'s SEX is (RM360): for a male (`1`, `M`, `m`) the homozygous and missing calls on X and Y outside the
PARs are written haploid (`HaploidRule`), a het there keeps its two alleles, counted; a female's (`2`, `F`, `f`)
pairs are diploid as written; any other value, or no SEX column, states nothing, and `karyotype` withholds the
X and Y ploidy of such a facet. MT is haploid for every sample of a human set, as PLINK reads it (RM369): its
homozygous and missing calls are written with one allele, a het (a heteroplasmy) keeps both, counted (`ploidy_statements` carries the SEX the rows were read by). `phased` is read for a heterozygous call only (PGEN keeps phase for
those), `[true, true]` or `[false, false]`; a homozygous call says nothing about phase and has none.
`dosage` is the ALT dosage the file stores (`DS_STORED`), on a biallelic row whose REF is known; polars-bio's
`DS` derives one from the hardcall where none is stored, which is not the file's and is not read.

**INFO.** polars-bio reads none; the loader reads END and the imputation qualities from the `.pvar` itself
(`info_columns`, RM360).

**A site list** (`load(..., sites=...)`, RM372) keeps the rows at the sites it lists (`SiteList`): every
variant is still decoded (polars-bio cannot be handed a list of sites, `docs/POLARS_BIO_PENDING_FIXES.md` P34), but
only the kept rows are read further, written, counted and sorted. Each row keeps its `.pvar` index, which the
per-variant REF flags and the INFO lines are met by, and how the fileset's contigs are read (`loading.pgen_human`)
is decided on every variant, so a kept row reads as it does in a load of the whole fileset.
"""

import hashlib
import io
import logging
import struct
import uuid
from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import dataclass, field
from enum import Enum
from pathlib import Path

import polars as pl
import polars_bio as pb

from just_vcf.assembly import PAR_BOUNDS
from just_vcf.loaders.text import GT_INDEX_MAX, UNPLACED_CHROMS, ids_expr, scan_text_lines, single_position_end
from just_vcf.loaders.vcf import (
    IMPUTATION_QUALITY,
    SVLEN_MAX,
    MultiSampleError,
    NoSampleError,
    _end_pos,
    _imputation_quality_stats,
    _imputation_r2,
    _one_value,
    _svlen_stats,
    _svlens,
    imputation_quality_warnings,
    read_header,
)
from just_vcf.schema import CALLS, EvidenceBasis, RefCheck, canonical_chrom_expr, conform, contig_map, source_ref_read_at_load

logger = logging.getLogger(__name__)

FORMATS: frozenset[str] = frozenset({"pgen"})
"""Format ids this loader reads."""

GENOTYPE_FIELDS = ("GT", "PHASED", "DS_STORED")
"""What polars-bio is asked for (`registered`): the hardcall, its phase, and the dosage the file stores (null where it
stores none; polars-bio's `DS` fills those from the hardcall, which is not the file's)."""

PVAR_FIXED = ("CHROM", "POS", "ID", "REF", "ALT")
"""The `.pvar` columns polars-bio reads; of the others, INFO is read here in part (`INFO_READ`), and QUAL, FILTER
and CM are listed in `dropped_fields`."""

_BIM_ORDER = {5: ["CHROM", "ID", "POS", "ALT", "REF"], 6: ["CHROM", "ID", "CM", "POS", "ALT", "REF"]}
"""A headerless `.pvar`'s columns by width (PLINK 2's BIM order, as polars-bio reads it)."""

SPLIT_PAR_NAMES: dict[str, str] = {"PAR1": "XY", "PAR2": "XY"}
"""`plink2 --split-par`'s names for X's pseudo-autosomal rows, which PLINK reads as its code 25 (RM360): read as
`XY`, the contig `schema.PLINK_CONTIG_CODES` maps 25 to (placed on X by `resolve_ref`, PAR to `karyotype`), under the
same rule as the codes, only where the `.pvar` declares no chromosome set. The name is kept in `contig_map`."""


RESTRICTED_ROW_GROUP = 4096
"""Rows per row group of a restricted load's working parquet (RM372). A kept row is a slice of the scan's batch, and
its strings still point into that batch's buffers, so a sink that holds kept rows until a row group fills holds every
batch they came from: with `loading.SPILL_ROW_GROUP`'s 200,000 rows, a list sparser than that held the whole scan's
strings (5M synthetic variants at 50,000 sites: 1,198 MB against 838 MB at 4,096 rows, below the unrestricted load's
900 MB)."""

SITE_LIST_ROLE = "site_list"
"""The `role` of a restricted load's site list in the facet's `derivation_inputs` (RM372)."""


class SiteListError(ValueError):
    """A site list `load` cannot read: not a frame or a parquet or tab-separated file with a header, no `chrom` or
    `pos` column, only one of `ref` and `alt`, a blank contig or a position that is not a whole number of 1 or more,
    or given for a format other than a PLINK 2 fileset. Carries no row."""


@dataclass(frozen=True)
class SiteList:
    """The sites a restricted load keeps rows at (RM372): `chrom` read by `schema.canonical_chrom` (PLINK's codes are
    not read here: a list naming `23` names contig 23), `pos` 1-based, and with `alleles` the site's two alleles,
    unordered (`allele_lo`, `allele_hi`), so a row is kept where both are among its own; one row per distinct site,
    sorted."""

    frame: pl.DataFrame
    alleles: bool
    sha256: str
    """Over the sorted rows as tab-separated lines: what `facet_id` and `derivation_inputs` digest."""

    @property
    def positions(self) -> pl.DataFrame:
        """One row per distinct (`chrom`, `pos`)."""
        return self.frame.select("chrom", "pos").unique(maintain_order=True)


def site_list(sites: "pl.DataFrame | pl.LazyFrame | Path | str") -> SiteList:
    """`sites` read as a `SiteList`: a frame, or a parquet file (by its magic) or a tab-separated file with a header
    line, with columns `chrom` and `pos` and optionally both `ref` and `alt`; any other column is not read. Refused
    with `SiteListError` where it cannot be read as one; an empty list is a list (a load keeps no row)."""
    if isinstance(sites, (str, Path)):
        path = Path(sites)
        if not path.is_file():
            raise SiteListError("the site list is not a file")
        with path.open("rb") as handle:
            parquet = handle.read(4) == b"PAR1"
        frame = pl.read_parquet(path) if parquet else pl.read_csv(path, separator="\t", infer_schema=False)
    elif isinstance(sites, pl.LazyFrame):
        frame = sites.collect()
    elif isinstance(sites, pl.DataFrame):
        frame = sites
    else:
        raise SiteListError(f"a site list is a polars frame or a path, not {type(sites).__name__}")
    names = frame.columns
    if "chrom" not in names or "pos" not in names:
        raise SiteListError("a site list names its columns chrom and pos (and optionally ref and alt)")
    if ("ref" in names) != ("alt" in names):
        raise SiteListError("a site list gives both ref and alt, or neither")
    alleles = "ref" in names
    read = frame.select(
        pl.col("chrom").cast(pl.String).str.strip_chars(),
        pl.col("pos").cast(pl.String).str.strip_chars().cast(pl.Int64, strict=False).alias("pos"),
        *([pl.col("ref").cast(pl.String).str.to_uppercase(), pl.col("alt").cast(pl.String).str.to_uppercase()] if alleles else []),
    )
    blank = read.filter(pl.col("chrom").is_null() | (pl.col("chrom") == "")).height
    unreadable = read.filter(pl.col("pos").is_null() | (pl.col("pos") < 1) | (pl.col("pos") > 0xFFFFFFFF)).height
    missing = read.filter(pl.col("ref").is_null() | pl.col("alt").is_null()).height if alleles else 0
    if blank or unreadable or missing:
        raise SiteListError(
            f"the site list has {blank} row(s) with no contig, {unreadable} whose position is not a whole number from 1 to "
            f"{0xFFFFFFFF}, and {missing} with an allele missing"
        )
    read = read.with_columns(canonical_chrom_expr("chrom").alias("chrom"), pl.col("pos").cast(pl.UInt32))
    if alleles:
        ordered = pl.col("ref") <= pl.col("alt")
        read = read.select(
            "chrom",
            "pos",
            pl.when(ordered).then("ref").otherwise("alt").alias("allele_lo"),
            pl.when(ordered).then("alt").otherwise("ref").alias("allele_hi"),
        )
    columns = ["chrom", "pos", *(["allele_lo", "allele_hi"] if alleles else [])]
    read = read.select(columns).unique().sort(columns)
    digest = hashlib.sha256("".join("\t".join(str(value) for value in row) + "\n" for row in read.iter_rows()).encode()).hexdigest()
    return SiteList(frame=read, alleles=alleles, sha256=digest)


def row_chrom(column: str, human: bool) -> pl.Expr:
    """A fileset's contig names as its rows read them: PLINK's codes 23 to 26 (`schema.PLINK_CODE_NAMES`) and
    `--split-par`'s PAR1 and PAR2 (`SPLIT_PAR_NAMES`) only where the set is human's (`loading.pgen_human`); under a
    `##chrSet` each is a contig of its own, as written (RM357, RM360), and so past 26 or past a human length (RM368)."""
    if not human:
        return canonical_chrom_expr(column)
    return pl.when(pl.col(column).is_in(list(SPLIT_PAR_NAMES))).then(pl.lit("XY")).otherwise(canonical_chrom_expr(column, plink_codes=True))


def contig_map_of(source_chroms: list[str], human: bool) -> list[dict[str, str]]:
    """The facet's `contig_map`: PLINK's codes and the split-PAR names read as the rows read them."""
    return [{**entry, "chrom": SPLIT_PAR_NAMES.get(entry["source"], entry["chrom"]) if human else entry["chrom"]} for entry in contig_map(source_chroms, plink_codes=human)]


INFO_READ = ("END", "SVLEN", *IMPUTATION_QUALITY)
"""The `.pvar` INFO keys read (RM360): END, and SVLEN (RM369 item 6), a symbolic allele's extent by the VCF loader's
rule (`vcf._end_pos`: END where given, else POS + |SVLEN|) and SVLEN its `svlen`, as stated; and the imputation
qualities (`vcf.IMPUTATION_QUALITY`: R2, DR2, ER2). polars-bio reads no INFO, so the loader reads the column itself, a
`.pvar` row per variant, met by its index."""

_INFO_KEY = r"(?:^|;){key}=([^;]*)"

_BLOCK_VARIANTS = 1 << 16
"""Variants per block of a variable-width `.pgen` header."""

_HEADER_LINES_CAP = 1 << 20
"""`.pvar` header lines read at most; a header is a few hundred lines."""


class PgenFilesetError(ValueError):
    """The fileset cannot be read: the `.pgen` is not a plain file named `.pgen`, a companion is missing,
    or the `.psam` names no sample by which one can be chosen. Carries no path or sample name."""


class Provisional(str, Enum):
    """What a `.pgen` header says about its REF alleles (control byte bits 6-7)."""

    NONE = "none"
    """`01`: every REF is the reference's."""
    ALL = "all"
    """`10`: every REF is provisional."""
    PER_VARIANT = "per_variant"
    """`11`: one flag per variant, set where the REF is provisional."""
    UNSTATED = "unstated"
    """`00`: not stored. PLINK reads every REF as known then; the file itself says nothing."""


PROVISIONAL_STATEMENTS = {0: Provisional.UNSTATED, 1: Provisional.NONE, 2: Provisional.ALL, 3: Provisional.PER_VARIANT}
"""Bits 6-7 of the header's control byte → what they say (pgenlib: "00 = unstored, 01 = all ref/alt,
10 = never ref/alt, 11 = explicitly stored"; 10 sets `kfPgenGlobalAllNonref`)."""


@dataclass(frozen=True)
class PgenHeader:
    """What the `.pgen` (or its `.pgi`) header says that polars-bio does not hand on."""

    mode: int
    provisional: Provisional
    flags: tuple[bool, ...] | None = None
    """With `Provisional.PER_VARIANT`, one flag per variant in `.pvar` order, True where REF is provisional."""

    def provisional_indices(self) -> list[int]:
        return [index for index, flag in enumerate(self.flags or ()) if flag]


@dataclass(frozen=True)
class PvarHeader:
    """What the `.pvar` says before its rows."""

    meta: list[str]
    """The `##` lines, verbatim; empty for a headerless or unread `.pvar`."""
    columns: list[str]
    bim_order: bool
    """No `#CHROM` line: the columns are PLINK 2's BIM order, whose alleles are A1/A2."""
    read: bool
    """False where the header could not be read: a zstd-compressed `.pvar` whose head is not UTF-8 text."""
    contigs: list[dict] | None
    """`##contig` lines as the VCF loader reads them; None where no header was read."""
    chr_set: str | None
    """A `##chrSet` line's value, verbatim. No form of it is read as human here, so any such line keeps codes 23
    to 26 as they are written."""
    info: tuple[str, ...] = ()
    """The INFO keys the header declares (an imputation's `R2` survives a `.pvar` written from its VCF)."""
    zstd: bool = False
    """The `.pvar` is zstd-compressed (a `.pvar.zst`, by its magic bytes)."""


@dataclass(frozen=True)
class Psam:
    """The `.psam`'s sample ids and columns."""

    iids: list[str]
    """IID per sample, in file order. They can be real names: treat them as identifying."""
    columns: list[str]
    sexes: list[str | None] = field(default_factory=list)
    """The SEX value per sample as the file writes it, in file order; None throughout where there is no SEX column."""


class Sex(str, Enum):
    """What a `.psam` SEX value states (PLINK 2: `1`/`M`/`m` male, `2`/`F`/`f` female, anything else unknown)."""

    MALE = "male"
    FEMALE = "female"
    UNKNOWN = "unknown"


_SEX_VALUES = {"1": Sex.MALE, "M": Sex.MALE, "m": Sex.MALE, "2": Sex.FEMALE, "F": Sex.FEMALE, "f": Sex.FEMALE}

SEX_STATEMENT = "SEX="
"""How a facet's `ploidy_statements` carries the `.psam` SEX the rows were read by: `SEX=<value as written>`."""


def sex_of(value: str | None) -> Sex:
    """A SEX value as PLINK 2 reads it; `0`, `NA`, `-9`, an empty field, a word, or no value are unknown, never female."""
    return _SEX_VALUES.get(value or "", Sex.UNKNOWN)


def stated_sex(ploidy_statements: list[str] | None) -> Sex:
    """The sex a PLINK 2 facet's rows were read by, from its `ploidy_statements` (`SEX_STATEMENT`); unknown
    where none is there."""
    found = [line.removeprefix(SEX_STATEMENT) for line in ploidy_statements or () if line.startswith(SEX_STATEMENT)]
    return sex_of(found[0]) if len(found) == 1 else Sex.UNKNOWN


@dataclass(frozen=True)
class HaploidRule:
    """Where a male's calls are written haploid (RM360): X and Y outside the PARs. `bounds` are the build's PARs
    (`assembly.PAR_BOUNDS`) where the build is known; without one, X and Y are read as PLINK reads them for a
    male, haploid throughout, since PLINK keeps a PAR row apart only on XY (`--split-par`'s PAR1 and PAR2)."""

    bounds: dict[str, tuple[tuple[int, int], tuple[int, int]]] | None

    @classmethod
    def for_sample(cls, sex: Sex, assembly_label: str | None, human: bool) -> "HaploidRule | None":
        if sex is not Sex.MALE or not human:
            return None
        return cls(bounds=PAR_BOUNDS.get(assembly_label) if assembly_label else None)

    def outside_pars(self) -> pl.Expr:
        """True on a row of X or Y outside the PARs (or anywhere on them, without bounds)."""
        chrom, pos = pl.col("chrom"), pl.col("pos")
        sex_chromosome = chrom.is_in(["X", "Y"])
        if self.bounds is None:
            return sex_chromosome
        inside = pl.lit(False)
        for name, arms in self.bounds.items():
            inside = inside | ((chrom == name) & pl.any_horizontal([pos.is_between(start, end) for start, end in arms]))
        return sex_chromosome & ~inside


def fileset(path: Path) -> tuple[Path, Path, Path | None]:
    """The `.pvar` (or `.pvar.zst`), the `.psam` and, where present, the `.pgi` beside a `.pgen`, as
    polars-bio finds them: by the `.pgen`'s own name. Refused with `PgenFilesetError` where the name does
    not end `.pgen` or a companion is missing."""
    if path.suffix.lower() != ".pgen":
        raise PgenFilesetError(
            "a PLINK 2 fileset is read from its .pgen, by that name: the file is not named .pgen (a PLINK 1 "
            ".bed/.bim/.fam set converts with `plink2 --bfile <prefix> --make-pgen --out <prefix>`, docs/FORMATS.md)"
        )
    stem = path.with_suffix("")
    pvar = next((candidate for candidate in (Path(f"{stem}.pvar"), Path(f"{stem}.pvar.zst")) if candidate.is_file()), None)
    psam = Path(f"{stem}.psam")
    if pvar is None or not psam.is_file():
        missing = [name for name, found in ((".pvar", pvar is not None), (".psam", psam.is_file())) if not found]
        raise PgenFilesetError(f"the fileset has no {' or '.join(missing)} beside its .pgen")
    pgi = Path(f"{path}.pgi")
    return pvar, psam, pgi if pgi.is_file() else None


def read_pgen_header(path: Path, pgi: Path | None) -> PgenHeader:
    """The storage mode and the provisional-REF statement of a `.pgen` (the header sits in the `.pgi` for
    modes 0x20 and 0x21). The layout is PLINK 2's: magic `6c 1b`, the mode, the variant and sample counts
    (u32 LE each) and the control byte, whose bits 6-7 give the statement; with explicit flags (`11`) a
    bitarray follows, after the per-block record index of a variable-width file. Only the header is read,
    never the genotypes."""
    with path.open("rb") as handle:
        mode = handle.read(3)[2]
    source = pgi if mode in (0x20, 0x21) else path
    if source is None:
        raise PgenFilesetError(f"storage mode 0x{mode:02x} keeps its index in a .pgi, and none is beside the .pgen")
    with source.open("rb") as handle:
        head = handle.read(12)
        variants, _ = struct.unpack_from("<II", head, 3)
        control = head[11]
        provisional = PROVISIONAL_STATEMENTS[control >> 6]
        if provisional is not Provisional.PER_VARIANT:
            return PgenHeader(mode=mode, provisional=provisional)
        if mode in (0x02, 0x03, 0x04):
            return PgenHeader(mode=mode, provisional=provisional, flags=tuple(_bits(handle.read((variants + 7) // 8), variants)))
        type_storage = control & 0x0F
        length_width = 1 + (type_storage & 3)
        allele_width = (control >> 4) & 3
        blocks = (variants + _BLOCK_VARIANTS - 1) // _BLOCK_VARIANTS
        handle.seek(12 + 8 * blocks)
        flags: list[bool] = []
        for block in range(blocks):
            count = min(_BLOCK_VARIANTS, variants - block * _BLOCK_VARIANTS)
            # Skip the block's record types, record lengths and allele counts; its flags follow them.
            handle.seek(((count + 1) // 2 if type_storage < 4 else count) + count * length_width + count * allele_width, 1)
            flags += _bits(handle.read((count + 7) // 8), count)
    return PgenHeader(mode=mode, provisional=provisional, flags=tuple(flags))


def _bits(data: bytes, count: int) -> list[bool]:
    """`count` flags of a PLINK bitarray, least significant bit first."""
    return [bool(data[index // 8] >> (index % 8) & 1) for index in range(count)]


ZSTD_MAGIC = b"\x28\xb5\x2f\xfd"
"""A zstd frame's first four bytes: how a `.pvar.zst` is told (by its bytes, not its name)."""


def _pvar_head(pvar: Path, compressed: bool) -> list[str] | None:
    """The `.pvar`'s lines up to the first that is neither a `##` line nor blank, that one included. A zstd-compressed
    one is read through polars (`scan_lines` decompresses it, on both majors) a growing number of lines at a time, so
    only its head is decompressed (RM380); None where that head is not UTF-8 text, which polars refuses. A stream cut
    short before the head ends is refused (`PgenFilesetError`): the fileset cannot be read."""
    ends = lambda line: not line.startswith("##") and line.strip() != ""  # noqa: E731
    if not compressed:
        lines: list[str] = []
        with pvar.open("rb") as handle:
            for raw in handle:
                lines.append(raw.decode("utf-8", errors="replace").rstrip("\r\n"))
                if ends(lines[-1]):
                    break
        return lines
    for count in (1 << 8, 1 << 14, _HEADER_LINES_CAP + 1):
        try:
            lines = scan_text_lines(pvar, "line").head(count).collect().to_series().to_list()
        except pl.exceptions.ComputeError:
            return None
        except OSError as error:
            # polars' zstd reader: a frame cut short, which polars-bio cannot read either.
            raise PgenFilesetError(f"the .pvar.zst is not a whole zstd stream ({error})") from None
        end = next((at for at, line in enumerate(lines) if ends(line)), None)
        if end is not None:
            return lines[: end + 1]
        if len(lines) < count:
            break
    return lines


def read_pvar_header(pvar: Path) -> PvarHeader:
    """The `.pvar`'s `##` lines and columns, plain or zstd-compressed (a `.pvar.zst`, RM380)."""
    with pvar.open("rb") as handle:
        zstd = handle.read(4) == ZSTD_MAGIC
    head = _pvar_head(pvar, zstd)
    if head is None:
        return PvarHeader(meta=[], columns=[], bim_order=False, read=False, contigs=None, chr_set=None, zstd=zstd)
    meta = [line for line in head if line.startswith("##")][:_HEADER_LINES_CAP]
    last = head[-1] if head and not head[-1].startswith("##") and head[-1].strip() else None
    columns = last[1:].split() if last is not None and last.startswith("#") else []
    first_row = last if last is not None and not last.startswith("#") else None
    if not columns:
        width = len(first_row.split()) if first_row else 0
        return PvarHeader(meta=[], columns=_BIM_ORDER.get(min(width, 6), []), bim_order=True, read=True, contigs=None, chr_set=None, zstd=zstd)
    header, _ = read_header(io.BytesIO("".join(f"{line}\n" for line in [*meta, "#" + "\t".join(columns)]).encode()))
    chr_set = next((line.split("=", 1)[1] for line in meta if line.startswith("##chrSet=")), None)
    return PvarHeader(meta=meta, columns=columns, bim_order=False, read=True, contigs=header.contigs, chr_set=chr_set, info=tuple(header.info), zstd=zstd)


def read_psam(psam: Path) -> Psam:
    """The `.psam`'s IIDs and columns, by polars-bio's rule: a `#FID` or `#IID` line names the columns;
    without one the file is in `.fam` order (FID, IID, PAT, MAT, SEX, and PHENO1 where a sixth field is)."""
    header: list[str] | None = None
    rows: list[list[str]] = []
    for line in psam.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("#"):
            if header is None and not rows and (line.startswith("#FID") or line.startswith("#IID")):
                header = line[1:].split()
            continue
        if line.strip():
            rows.append(line.split())
    if header is None:
        width = len(rows[0]) if rows else 0
        header = ["FID", "IID", "PAT", "MAT", "SEX", "PHENO1"][: max(5, min(width, 6))]
    if "IID" not in header:
        raise PgenFilesetError("the .psam names no IID column")
    at = header.index("IID")
    kept = [row for row in rows if len(row) > at]
    sex_at = header.index("SEX") if "SEX" in header else None
    sexes = [row[sex_at] if sex_at is not None and len(row) > sex_at else None for row in kept]
    return Psam(iids=[row[at] for row in kept], columns=header, sexes=sexes)


def sample_index(psam: Psam, sample: str | None) -> int:
    """The index of the sample to load: the only one, or the one named."""
    if not psam.iids:
        raise NoSampleError("pgen: the .psam lists no sample")
    if len(set(psam.iids)) != len(psam.iids):
        raise PgenFilesetError(
            f"pgen: {len(psam.iids) - len(set(psam.iids))} IID(s) repeat in the .psam, so a sample cannot be chosen by its IID"
        )
    if sample is None:
        if len(psam.iids) > 1:
            raise MultiSampleError(f"pgen: {len(psam.iids)} samples; pass sample= to load one (just_vcf.pgen_samples lists them)")
        return 0
    if sample not in psam.iids:
        raise MultiSampleError("pgen: the requested sample is not in the .psam")
    return psam.iids.index(sample)


def dropped_fields(pvar: PvarHeader, psam: Psam) -> list[str]:
    """The `.pvar` and `.psam` columns no frame column carries, namespaced by file, in file order. Of the
    `.pvar`'s INFO, the keys read (`INFO_READ`) are carried and each other key its header declares is listed
    (`pvar.INFO/AF`); with none declared the column is listed whole (`pvar.INFO`), its keys unknown without a
    read of every row. The `.psam`'s IID and SEX are read (SEX into `ploidy_statements` and the rows' ploidy, RM360)."""
    listed: list[str] = []
    for name in pvar.columns:
        if name in PVAR_FIXED:
            continue
        if name == "INFO" and pvar.info:
            listed += [f"pvar.INFO/{key}" for key in pvar.info if key not in INFO_READ]
        else:
            listed.append(f"pvar.{name}")
    return listed + [f"psam.{name}" for name in psam.columns if name not in ("IID", "SEX")]


def ploidy_statements(psam: Psam, index: int) -> list[str] | None:
    """The facet's `ploidy_statements`: the sample's SEX as the `.psam` writes it (`SEX_STATEMENT`), the statement
    its X and Y rows were read by; None where the `.psam` has no SEX column."""
    value = psam.sexes[index] if psam.sexes else None
    return None if value is None else [f"{SEX_STATEMENT}{value}"]


def zstd_info_unread(pvar: PvarHeader) -> bool:
    """A `.pvar.zst` with an INFO column whose header declares none of `INFO_READ`'s keys: its rows are not read for
    INFO (RM380). Reading them decompresses the whole file once more beside polars-bio's own parse, minutes on the
    84M-variant HGDP+1kGP release, whose header declares AC, AF and the like and none of these; a plain `.pvar`'s rows
    are read whatever its header declares."""
    return pvar.zstd and pvar.read and "INFO" in pvar.columns and not set(pvar.info) & set(INFO_READ)


def info_columns(pvar_path: Path, pvar: PvarHeader) -> pl.LazyFrame | None:
    """The `.pvar`'s INFO keys `INFO_READ` names, one row per variant in file order (`_variant`, as `calls_rows`
    indexes polars-bio's rows): `info_END` as a whole number and each imputation quality as the list of its
    comma-separated values, as the VCF reader gives them (`info_R2`…). None where the `.pvar` has no INFO column or
    is headerless (BIM order), and for a `.pvar.zst` whose header declares none of the keys read (`zstd_info_unread`).
    Fields are split at whitespace, as polars-bio splits a `.pvar` line."""
    if not pvar.read or pvar.bim_order or "INFO" not in pvar.columns or zstd_info_unread(pvar):
        return None
    line = pl.col("line")
    fields = line.str.extract_all(r"\S+")
    info = fields.list.get(pvar.columns.index("INFO"), null_on_oob=True)
    missing = pl.when(pl.element() == ".").then(None).otherwise(pl.element())
    return (
        scan_text_lines(pvar_path, "line")
        .filter(~line.str.starts_with("#") & (line.str.strip_chars() != ""))
        .with_row_index("_variant")
        .select(
            "_variant",
            # The row's own CHROM and POS, which `calls_rows` checks against polars-bio's before it reads the INFO.
            fields.list.get(pvar.columns.index("CHROM"), null_on_oob=True).alias("_info_chrom"),
            fields.list.get(pvar.columns.index("POS"), null_on_oob=True).cast(pl.Int64, strict=False).alias("_info_pos"),
            info.str.extract(_INFO_KEY.format(key="END")).cast(pl.Int64, strict=False).alias("info_END"),
            info.str.extract(_INFO_KEY.format(key="SVLEN")).str.split(",").list.eval(missing).alias("info_SVLEN"),
            # `.` is a missing value, as the VCF reader reads it.
            *[info.str.extract(_INFO_KEY.format(key=key)).str.split(",").list.eval(missing).alias(f"info_{key}") for key in IMPUTATION_QUALITY],
        )
    )


@contextmanager
def registered(path: Path, sample: str) -> Iterator[pl.LazyFrame]:
    """The fileset's variants with `sample`'s genotype fields, 1-based, for as long as the block runs (RM380).

    polars-bio parses the whole `.pvar` into a table at each registration. `scan_pgen` registers the fileset when the
    frame is built and keeps that table registered after (so `pb.sql` can query it, P34), and every collect registers
    and parses it again: two parsed `.pvar` tables at once in each collect, and one more per collect. Registered once
    here under a name of its own and queried through `pb.sql`, every collect of the frame reads the one table, which
    is dropped when the block ends, whatever ends it. On 5M synthetic variants (polars-bio 0.37.0, two threads) the
    load's two passes peaked at 488 MB above the import against 922 MB through `scan_pgen`, at half the CPU."""
    name = f"just_vcf_pgen_{uuid.uuid4().hex}"
    pb.register_pgen(str(path), name, genotype_fields=GENOTYPE_FIELDS, samples=[sample], use_zero_based=False)
    try:
        yield pb.sql(f'SELECT * FROM "{name}"')
    finally:
        pb.sql(f'DROP TABLE IF EXISTS "{name}"')


def calls_rows(
    variants: pl.LazyFrame,
    header: PgenHeader,
    pvar: PvarHeader,
    human: bool,
    haploid: HaploidRule | None = None,
    info: pl.LazyFrame | None = None,
    sites: SiteList | None = None,
) -> pl.LazyFrame:
    """`calls` rows (without `facet_id`) for the one sample `variants` holds, plus `source_chrom`; rows on
    chromosome 0 are left out (`stats` counts them). `human` reads PLINK's codes 23 to 26 as X, Y, XY and MT
    (`loading.pgen_human`). With `haploid` (a male's sample), the homozygous and
    missing calls on X and Y outside the PARs are written with one allele, and a stored dosage there is
    withheld: its scale on a haploid call is not stated here. `info` (`info_columns`) gives INFO END, read as a
    symbolic allele's extent where REF is stated, and the imputation qualities, read on every row (an r² does
    not depend on which allele is REF). With `sites` only the rows at a listed site are kept (`restrict`), each
    after its `.pvar` index is taken, so its REF flag and its INFO line are its own."""
    if pvar.bim_order or header.provisional in (Provisional.ALL, Provisional.UNSTATED):
        provisional: pl.Expr = pl.lit(True)
    elif header.provisional is Provisional.PER_VARIANT:
        provisional = pl.col("_variant").is_in(header.provisional_indices())
    else:
        provisional = pl.lit(False)
    genotypes = pl.col("genotypes")
    gt16 = genotypes.struct.field("GT").list.first().arr.to_list()
    gt = pl.col("_gt16").cast(pl.List(pl.UInt8), strict=False)
    alleles = pl.concat_list(pl.col("_ref"), pl.col("_alt"))
    het = pl.col("_gt16").list.get(0, null_on_oob=True) != pl.col("_gt16").list.get(1, null_on_oob=True)
    known = ~pl.col("_provisional")
    # A row of letters is readable only at a site whose every allele is one base: elsewhere which allele is REF
    # decides the span (`AT`/`A` is a deletion or an insertion), and a lone `A` would read as a base at `pos`.
    one_base_site = alleles.list.eval(pl.element().str.contains(r"^[ACGT]$")).list.all()
    indexed = variants.with_row_index("_variant")
    if sites is not None:
        indexed = restrict(indexed, sites, row_chrom("chrom", human), pl.col("start").cast(pl.UInt32), pl.concat_list(pl.col("ref"), pl.col("alt")))
        if info is not None:
            # The INFO lines too, by their own CHROM and POS: a join holds its right side whole, so the whole `.pvar`'s
            # INFO would otherwise be held; a line whose CHROM or POS is not its row's is not read in either case.
            info = restrict(info, sites, row_chrom("_info_chrom", human), pl.col("_info_pos").cast(pl.UInt32, strict=False), None)
    if info is None:
        met = pl.lit(None, dtype=pl.Boolean)
        info_values = [pl.lit(None, dtype=pl.Int64).alias("info_END"), *[pl.lit(None, dtype=pl.List(pl.String)).alias(f"info_{key}") for key in ("SVLEN", *IMPUTATION_QUALITY)]]
    else:
        indexed = indexed.join(info, on="_variant", how="left", maintain_order="left")
        # Two readers met by position: a row whose CHROM and POS differ from polars-bio's reads no INFO, counted.
        met = ((pl.col("_info_chrom") == pl.col("chrom")) & (pl.col("_info_pos") == pl.col("start").cast(pl.Int64))).fill_null(False)
        info_values = [pl.when(met).then(pl.col(f"info_{key}")).alias(f"info_{key}") for key in INFO_READ]
    rows = (
        indexed
        .select(
            pl.col("chrom").alias("source_chrom"),
            pl.col("start").cast(pl.UInt32).alias("pos"),
            pl.col("id"),
            pl.col("ref").alias("_ref"),
            pl.col("alt").alias("_alt"),
            gt16.alias("_gt16"),
            genotypes.struct.field("PHASED").list.first().alias("_phased"),
            genotypes.struct.field("DS_STORED").list.first().alias("_ds_stored"),
            provisional.alias("_provisional"),
            met.alias("_info_met"),
            *info_values,
        )
        .filter(~pl.col("source_chrom").is_in(sorted(UNPLACED_CHROMS)))
        .with_columns(
            row_chrom("source_chrom", human).alias("chrom"),
            ids_expr("id").alias("ids"),
            # Guarded: a `list.gather` over a batch of null genotypes makes a list of a Null inner type (CLAUDE.md §5).
            # A missing hardcall is a no-call of both alleles, as VCF's `./.` reads: `[null, null]`, not unreadable.
            pl.when(pl.col("_gt16").is_null())
            .then(pl.lit([None, None], dtype=pl.List(pl.String)))
            .when(known | one_base_site)
            .then(alleles.list.gather(pl.col("_gt16"), null_on_oob=True))
            .alias("gt_alleles"),
            (~known & ~one_base_site & pl.col("_gt16").is_not_null()).alias("_unread"),
            pl.when(known).then(pl.col("_ref")).alias("source_ref"),
            pl.when(known).then(pl.col("_alt")).alias("alts"),
            # SVLEN is read where REF is stated, as END is: on a row of letters a symbolic allele's genotype is unread.
            pl.when(known).then(pl.col("info_SVLEN")).alias("info_SVLEN"),
            pl.when(known & pl.col("_gt16").is_not_null()).then(gt).when(known).then(pl.lit([None, None], dtype=pl.List(pl.UInt8))).alias("gt"),
            pl.when(known).then(pl.lit(RefCheck.NOT_RUN.value)).alias("ref_check"),
            pl.when(het & pl.col("_phased").is_not_null() & (known | one_base_site)).then(pl.concat_list(pl.col("_phased"), pl.col("_phased"))).alias("phased"),
            pl.when(known & (pl.col("_alt").list.len() == 1)).then(pl.col("_ds_stored").cast(pl.Float32)).alias("dosage"),
            pl.lit(EvidenceBasis.ASSAY.value).alias("evidence_basis"),
            _imputation_r2().alias("imputation_r2"),
            _one_value("ER2").alias("imputation_empirical_r2"),
        )
        .with_columns(_haploid_columns(haploid, human))
        .with_columns(pl.col("pos").alias("start"), pl.lit(None, dtype=pl.Int64).alias("fmt_LEN"))
        .with_columns(
            # The VCF loader's extent (`vcf._end_pos`): REF's own, or a symbolic SV allele's INFO END, else POS + |SVLEN|.
            # It reads `start`, INFO END and SVLEN, and FORMAT LEN, which a fileset does not have.
            pl.when(known)
            .then(_end_pos(pl.col("_alt"), pl.col("_ref")))
            .otherwise(single_position_end("gt_alleles", "pos"))
            .alias("end_pos"),
            pl.when(known).then(_svlens(pl.col("_alt"))).alias("svlen"),
        )
    )
    return rows


def restrict(rows: pl.LazyFrame, sites: SiteList, chrom: pl.Expr, pos: pl.Expr, alleles: pl.Expr | None) -> pl.LazyFrame:
    """The `rows` at a site of `sites`, met by `chrom` and `pos` as the rows read them and, where the list gives
    alleles and `alleles` is given, where both of the site's are among the row's (REF and ALTs as the `.pvar` writes
    them, in either order). The rows' own order and columns are kept; a row two listed sites meet is kept once."""
    keyed = rows.with_columns(chrom.alias("_site_chrom"), pos.alias("_site_pos"))
    keys = {"left_on": ["_site_chrom", "_site_pos"], "right_on": ["chrom", "pos"]}
    if not sites.alleles or alleles is None:
        kept = keyed.join(sites.positions.lazy(), how="semi", maintain_order="left", **keys)
    else:
        kept = (
            keyed.with_columns(alleles.alias("_site_alleles"))
            .join(sites.frame.lazy(), how="inner", maintain_order="left", **keys)
            .filter(pl.col("_site_alleles").list.contains(pl.col("allele_lo")) & pl.col("_site_alleles").list.contains(pl.col("allele_hi")))
            .drop("allele_lo", "allele_hi", "_site_alleles")
        )
        # Two listed allele pairs can both sit in one multi-allelic row: keep it once, in its place.
        kept = kept.filter(pl.col("_variant").is_first_distinct())
    return kept.drop("_site_chrom", "_site_pos")


def site_list_warning(rows: pl.LazyFrame, sites: SiteList) -> str:
    """The one line a restricted load says (RM372): the rows kept and the listed sites none of them is at."""
    kept = rows.select(pl.len()).collect().item()
    missed = sites.positions.lazy().join(rows.select("chrom", "pos").unique(), on=["chrom", "pos"], how="anti").select(pl.len()).collect().item()
    by_alleles = " whose alleles are both among the row's" if sites.alleles else ""
    return (
        f"load restricted to {sites.positions.height} listed site(s){by_alleles}: {kept} row(s) kept, {missed} listed site(s) "
        "with no row; the fileset's other variants are not in the facet"
    )


def _haploid_columns(haploid: HaploidRule | None, mt: bool = False) -> list[pl.Expr]:
    """`gt`, `gt_alleles` and `dosage` cut to one allele where a rule says: `haploid` (a male's homozygous or missing
    calls on X and Y outside the PARs) and, with `mt` (a human set's), every sample's on MT, which PLINK reads haploid
    whatever the sex (RM369 item 5). With `_haploid` and `_mt_haploid` (written so), `_het_haploid` and `_mt_het` (a
    het there, kept as two alleles: on MT a heteroplasmy PLINK keeps) and `_dosage_haploid` and `_mt_dosage` (a stored
    dosage withheld there) for the counts; nothing changes without a rule."""
    names = ("_haploid", "_het_haploid", "_dosage_haploid", "_mt_haploid", "_mt_het", "_mt_dosage")
    if haploid is None and not mt:
        return [pl.lit(False).alias(name) for name in names]
    sex_region = haploid.outside_pars() if haploid is not None else pl.lit(False)
    mt_region = pl.col("chrom") == "MT" if mt else pl.lit(False)
    region = sex_region | mt_region
    first, second = pl.col("_gt16").list.get(0, null_on_oob=True), pl.col("_gt16").list.get(1, null_on_oob=True)
    het = pl.col("_gt16").is_not_null() & (first != second)
    write = region & ~het
    written = write & pl.col("gt_alleles").is_not_null()
    stored = pl.col("dosage").is_not_null()
    return [
        pl.when(write).then(pl.col("gt").list.head(1)).otherwise(pl.col("gt")).alias("gt"),
        pl.when(write).then(pl.col("gt_alleles").list.head(1)).otherwise(pl.col("gt_alleles")).alias("gt_alleles"),
        pl.when(region).then(None).otherwise(pl.col("dosage")).alias("dosage"),
        (written & sex_region).alias("_haploid"),
        (sex_region & het).alias("_het_haploid"),
        (sex_region & stored).alias("_dosage_haploid"),
        (written & mt_region).alias("_mt_haploid"),
        (mt_region & het).alias("_mt_het"),
        (mt_region & stored).alias("_mt_dosage"),
    ]


@dataclass(frozen=True)
class ScanCounts:
    """What one pass over the fileset's variants (no genotype read) gives the load: the highest position per contig
    as the `.pvar` names it, which tells a headerless `.pvar` or `.bim`'s set from a human one where no `##contig`
    length does (`loading.pgen_human`), the variants on chromosome 0, and every other contig name in order."""

    spans: dict[str, int]
    unplaced: int
    source_chroms: list[str]


def scan_counts(variants: pl.LazyFrame) -> ScanCounts:
    """`ScanCounts` over every variant of the scan, in one pass (RM372): no genotype is read."""
    per_contig = variants.group_by("chrom").agg(pl.col("start").max().alias("end"), pl.len().alias("rows")).collect()
    unplaced = sorted(UNPLACED_CHROMS)
    return ScanCounts(
        spans={chrom: int(end) for chrom, end, _ in per_contig.iter_rows() if end is not None},
        unplaced=int(per_contig.filter(pl.col("chrom").is_in(unplaced))["rows"].sum()),
        source_chroms=sorted(chrom for chrom in per_contig["chrom"].to_list() if chrom is not None and chrom not in UNPLACED_CHROMS),
    )


def stats(rows: pl.LazyFrame) -> dict:
    """The counts the warnings and the facet need from `calls_rows` output (its private columns kept); the scan's
    own come from `scan_counts`."""
    stored = pl.col("_ds_stored").is_not_null()
    provisional = pl.col("_provisional")
    counted = rows.select(
        pl.len().alias("rows"),
        pl.col("_gt16").is_null().sum().alias("no_call"),
        provisional.sum().alias("provisional"),
        pl.col("_unread").sum().alias("provisional_unread"),
        (~provisional & pl.col("_gt16").is_not_null() & pl.col("gt").list.eval(pl.element().is_null()).list.any()).sum().alias("past_gt"),
        (stored & provisional).sum().alias("dosage_provisional"),
        (stored & ~provisional & (pl.col("_alt").list.len() > 1)).sum().alias("dosage_multiallelic"),
        (stored & pl.col("_gt16").is_null()).sum().alias("dosage_only"),
        *_imputation_quality_stats(),
        *[count.fill_null(0) for count in _svlen_stats(pl.col("_alt"))],
        (pl.col("_info_met") == False).sum().alias("info_unmet"),  # noqa: E712 (null: no INFO read, not counted)
        pl.col("_haploid").sum().alias("haploid"),
        pl.col("_het_haploid").sum().alias("het_haploid"),
        pl.col("_dosage_haploid").sum().alias("dosage_haploid"),
        pl.col("_mt_haploid").sum().alias("mt_haploid"),
        pl.col("_mt_het").sum().alias("mt_het"),
        pl.col("_mt_dosage").sum().alias("mt_dosage"),
        (pl.col("chrom") == "X").sum().alias("x_rows"),
        (pl.col("chrom") == "XY").sum().alias("xy_rows"),
    )
    return counted.collect().row(0, named=True)


def warnings_for(counts: dict, header: PgenHeader, pvar: PvarHeader, haploid: HaploidRule | None = None) -> list[str]:
    found = []
    found += imputation_quality_warnings(counts)
    if counts["unfit_info_SVLEN"]:
        found.append(f"{counts['unfit_info_SVLEN']} INFO SVLEN value(s) not one per ALT set to null (neither svlen nor end_pos reads them)")
    if counts["over_info_SVLEN"]:
        found.append(f"{counts['over_info_SVLEN']} INFO SVLEN length(s) past {SVLEN_MAX}, the largest a VCF Integer holds, left out of svlen")
    if counts["info_unmet"]:
        found.append(
            f"{counts['info_unmet']} row(s) whose .pvar line, read for its INFO, names another CHROM or POS than polars-bio's "
            "row at that index: their INFO is not read"
        )
    if counts["haploid"]:
        found.append(
            f"{counts['haploid']} row(s) on X and Y outside the pseudo-autosomal regions written haploid, as the .psam's SEX "
            "(male) states: plink2 writes a haploid call as a homozygous pair"
        )
    if counts["het_haploid"]:
        found.append(
            f"{counts['het_haploid']} heterozygous call(s) on X and Y outside the pseudo-autosomal regions kept as two alleles, "
            "though the .psam's SEX is male: one allele cannot hold them"
        )
    if counts["dosage_haploid"]:
        found.append(f"{counts['dosage_haploid']} stored dosage(s) on X and Y outside the pseudo-autosomal regions of a male left out: their scale on a haploid call is not stated")
    if counts["mt_haploid"]:
        found.append(f"{counts['mt_haploid']} row(s) on MT written haploid: PLINK reads MT haploid whatever the sex, and plink2 writes a haploid call as a homozygous pair")
    if counts["mt_het"]:
        found.append(f"{counts['mt_het']} heterozygous call(s) on MT kept as two alleles (a heteroplasmy): one allele cannot hold them")
    if counts["mt_dosage"]:
        found.append(f"{counts['mt_dosage']} stored dosage(s) on MT left out: their scale on a haploid call is not stated")
    if haploid is not None and haploid.bounds is None and counts["x_rows"] and not counts["xy_rows"]:
        found.append(
            "the build is unknown and the fileset's PARs are not split (no PAR1, PAR2 or XY rows): a male's X is read haploid "
            "throughout, as PLINK reads it, so X rows inside the PARs, if any, are read haploid too"
        )
    if counts["unplaced"]:
        found.append(f"{counts['unplaced']} row(s) on chromosome 0 (variants with no mapped position) dropped")
    if counts["provisional"]:
        why = (
            "the .pvar has no header line, so its columns are PLINK's BIM order, whose alleles are A1/A2"
            if pvar.bim_order
            else {
                Provisional.ALL: "the .pgen marks every REF provisional",
                Provisional.UNSTATED: "the .pgen header does not say whether its REF alleles are the reference's",
                Provisional.PER_VARIANT: "the .pgen marks their REF provisional",
                Provisional.NONE: "",
            }[header.provisional]
        )
        found.append(
            f"{counts['provisional']} row(s) read as observed alleles, with no source REF ({why}): resolve_ref reads REF "
            "from the reference and derives the ALTs"
        )
    if counts["provisional_unread"]:
        found.append(
            f"{counts['provisional_unread']} of those row(s) are at a site with an allele that is not one base (an indel, "
            "an MNV or a symbolic allele), where which allele is REF decides the span: genotype left unread (gt_alleles null)"
        )
    if counts["no_call"]:
        found.append(f"{counts['no_call']} row(s) with no hardcall for the sample kept as a no-call of both alleles")
    if counts["dosage_only"]:
        found.append(f"{counts['dosage_only']} of those row(s) store a dosage without a hardcall")
    if counts["dosage_provisional"]:
        found.append(f"{counts['dosage_provisional']} stored dosage(s) on a row whose REF is provisional left out: the ALT they count is not known")
    if counts["dosage_multiallelic"]:
        found.append(f"{counts['dosage_multiallelic']} stored dosage(s) on a multi-allelic row left out: dosage holds one ALT's")
    if counts["past_gt"]:
        found.append(f"{counts['past_gt']} genotype(s) naming an allele index past {GT_INDEX_MAX}, which gt cannot hold, read with that slot null")
    if not pvar.read:
        found.append("a .pvar.zst whose header is not UTF-8 text: its header is not read, so no build or contig is stated")
    if zstd_info_unread(pvar):
        found.append(
            f"a .pvar.zst whose header declares none of the INFO keys read ({', '.join(INFO_READ)}): its INFO column is not "
            "read, so END, SVLEN and imputation qualities stay unread even where a row writes one"
        )
    if pvar.chr_set is not None:
        found.append(f"the .pvar declares a chromosome set ({pvar.chr_set}): codes 23 to 26 are kept as written, not read as human X, Y, XY and MT")
    return found


def to_calls_frame(rows: pl.LazyFrame, facet_id: str) -> pl.LazyFrame:
    """`calls_rows` output as a `calls` frame for `facet_id`."""
    private = [name for name in rows.collect_schema().names() if name.startswith(("_", "info_", "fmt_")) or name in ("id", "source_chrom", "start")]
    return conform(rows.drop(private).with_columns(pl.lit(facet_id).alias("facet_id"), source_ref_read_at_load()), CALLS)
