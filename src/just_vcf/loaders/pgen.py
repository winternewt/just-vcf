"""Load a PLINK 2 fileset (`pgen`): the `.pgen` genotype matrix with its `.pvar` and `.psam` (RM358).

polars-bio reads the fileset (`scan_pgen`), one row per `.pvar` variant with the chosen sample's
genotype, and this module makes `calls` rows of it, one facet per sample. What the fileset does not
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
pseudo-autosomal regions) as a homozygous pair, so `gt` has two entries wherever a call was made and the
ploidy is not the file's statement. `phased` is read for a heterozygous call only (PGEN keeps phase for
those), `[true, true]` or `[false, false]`; a homozygous call says nothing about phase and has none.
`dosage` is the ALT dosage the file stores (`DS_STORED`), on a biallelic row whose REF is known; polars-bio's
`DS` derives one from the hardcall where none is stored, which is not the file's and is not read.
"""

import io
import logging
import struct
from dataclasses import dataclass
from enum import Enum
from pathlib import Path

import polars as pl
import polars_bio as pb

from just_vcf.loaders.text import GT_INDEX_MAX, UNPLACED_CHROMS, ids_expr, single_position_end
from just_vcf.loaders.vcf import MultiSampleError, NoSampleError, read_header
from just_vcf.schema import CALLS, EvidenceBasis, RefCheck, canonical_chrom_expr, conform, contig_map, source_ref_read_at_load

logger = logging.getLogger(__name__)

FORMATS: frozenset[str] = frozenset({"pgen"})
"""Format ids this loader reads."""

GENOTYPE_FIELDS = ("GT", "PHASED", "DS_STORED")
"""What `scan_pgen` is asked for: the hardcall, its phase, and the dosage the file stores (null where it
stores none; polars-bio's `DS` fills those from the hardcall, which is not the file's)."""

PVAR_FIXED = ("CHROM", "POS", "ID", "REF", "ALT")
"""The `.pvar` columns polars-bio reads; any other (QUAL, FILTER, INFO, CM) is listed in `dropped_fields`."""

_BIM_ORDER = {5: ["CHROM", "ID", "POS", "ALT", "REF"], 6: ["CHROM", "ID", "CM", "POS", "ALT", "REF"]}
"""A headerless `.pvar`'s columns by width (PLINK 2's BIM order, as polars-bio reads it)."""

SPLIT_PAR_NAMES: dict[str, str] = {"PAR1": "XY", "PAR2": "XY"}
"""`plink2 --split-par`'s names for X's pseudo-autosomal rows, which PLINK reads as its code 25 (RM360): read as
`XY`, the contig `schema.PLINK_CONTIG_CODES` maps 25 to (placed on X by `resolve_ref`, PAR to `karyotype`), under the
same rule as the codes, only where the `.pvar` declares no chromosome set. The name is kept in `contig_map`."""


def contig_map_of(source_chroms: list[str], human: bool) -> list[dict[str, str]]:
    """The facet's `contig_map`: PLINK's codes and the split-PAR names read as the rows read them."""
    return [{**entry, "chrom": SPLIT_PAR_NAMES.get(entry["source"], entry["chrom"]) if human else entry["chrom"]} for entry in contig_map(source_chroms, plink_codes=human)]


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
    """False for a `.pvar.zst`, whose header is not read here (zstd is not a dependency)."""
    contigs: list[dict] | None
    """`##contig` lines as the VCF loader reads them; None where no header was read."""
    chr_set: str | None
    """A `##chrSet` line's value, verbatim. No form of it is read as human here, so any such line keeps codes 23
    to 26 as they are written."""
    info: tuple[str, ...] = ()
    """The INFO keys the header declares (an imputation's `R2` survives a `.pvar` written from its VCF)."""


@dataclass(frozen=True)
class Psam:
    """The `.psam`'s sample ids and columns."""

    iids: list[str]
    """IID per sample, in file order. They can be real names: treat them as identifying."""
    columns: list[str]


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


def read_pvar_header(pvar: Path) -> PvarHeader:
    """The `.pvar`'s `##` lines and columns, read from a plain `.pvar`; a `.pvar.zst` is not read."""
    if pvar.suffix.lower() == ".zst":
        return PvarHeader(meta=[], columns=[], bim_order=False, read=False, contigs=None, chr_set=None)
    meta: list[str] = []
    columns: list[str] = []
    first_row: str | None = None
    with pvar.open("rb") as handle:
        for raw in handle:
            line = raw.decode("utf-8", errors="replace").rstrip("\r\n")
            if line.startswith("##") and len(meta) < _HEADER_LINES_CAP:
                meta.append(line)
            elif line.startswith("#"):
                columns = line[1:].split()
                break
            elif line.strip():
                first_row = line
                break
    if not columns:
        width = len(first_row.split()) if first_row else 0
        return PvarHeader(meta=[], columns=_BIM_ORDER.get(min(width, 6), []), bim_order=True, read=True, contigs=None, chr_set=None)
    header, _ = read_header(io.BytesIO("".join(f"{line}\n" for line in [*meta, "#" + "\t".join(columns)]).encode()))
    chr_set = next((line.split("=", 1)[1] for line in meta if line.startswith("##chrSet=")), None)
    return PvarHeader(meta=meta, columns=columns, bim_order=False, read=True, contigs=header.contigs, chr_set=chr_set, info=tuple(header.info))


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
    return Psam(iids=[row[at] for row in rows if len(row) > at], columns=header)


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
    """The `.pvar` and `.psam` columns no frame column carries, namespaced by file, in file order. The
    `.pvar`'s INFO keys are not listed one by one: polars-bio reads no INFO, so the column is listed whole."""
    return [f"pvar.{name}" for name in pvar.columns if name not in PVAR_FIXED] + [f"psam.{name}" for name in psam.columns if name != "IID"]


def scan(path: Path, sample: str) -> pl.LazyFrame:
    """The fileset's variants with `sample`'s genotype fields, 1-based."""
    return pb.scan_pgen(str(path), genotype_fields=GENOTYPE_FIELDS, samples=[sample], use_zero_based=False)


def calls_rows(variants: pl.LazyFrame, header: PgenHeader, pvar: PvarHeader) -> pl.LazyFrame:
    """`calls` rows (without `facet_id`) for the one sample `variants` holds, plus `source_chrom`; rows on
    chromosome 0 are left out (`stats` counts them)."""
    if pvar.bim_order or header.provisional in (Provisional.ALL, Provisional.UNSTATED):
        provisional: pl.Expr = pl.lit(True)
    elif header.provisional is Provisional.PER_VARIANT:
        provisional = pl.col("_variant").is_in(header.provisional_indices())
    else:
        provisional = pl.lit(False)
    human = pvar.chr_set is None
    genotypes = pl.col("genotypes")
    gt16 = genotypes.struct.field("GT").list.first().arr.to_list()
    gt = pl.col("_gt16").cast(pl.List(pl.UInt8), strict=False)
    alleles = pl.concat_list(pl.col("_ref"), pl.col("_alt"))
    het = pl.col("_gt16").list.get(0, null_on_oob=True) != pl.col("_gt16").list.get(1, null_on_oob=True)
    known = ~pl.col("_provisional")
    # A row of letters is readable only at a site whose every allele is one base: elsewhere which allele is REF
    # decides the span (`AT`/`A` is a deletion or an insertion), and a lone `A` would read as a base at `pos`.
    one_base_site = alleles.list.eval(pl.element().str.contains(r"^[ACGT]$")).list.all()
    rows = (
        variants.with_row_index("_variant")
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
        )
        .filter(~pl.col("source_chrom").is_in(sorted(UNPLACED_CHROMS)))
        .with_columns(
            # PLINK's codes 23 to 26 (`schema.PLINK_CONTIG_CODES`) and `--split-par`'s PAR1 and PAR2 (`SPLIT_PAR_NAMES`)
            # only where the `.pvar` declares no chromosome set: under a `##chrSet` each is a contig of its own, as
            # written (RM357, RM360).
            (
                pl.when(pl.col("source_chrom").is_in(list(SPLIT_PAR_NAMES))).then(pl.lit("XY")).otherwise(canonical_chrom_expr("source_chrom", plink_codes=True))
                if human
                else canonical_chrom_expr("source_chrom")
            ).alias("chrom"),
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
            pl.when(known & pl.col("_gt16").is_not_null()).then(gt).when(known).then(pl.lit([None, None], dtype=pl.List(pl.UInt8))).alias("gt"),
            pl.when(known).then(pl.lit(RefCheck.NOT_RUN.value)).alias("ref_check"),
            pl.when(het & pl.col("_phased").is_not_null() & (known | one_base_site)).then(pl.concat_list(pl.col("_phased"), pl.col("_phased"))).alias("phased"),
            pl.when(known & (pl.col("_alt").list.len() == 1)).then(pl.col("_ds_stored").cast(pl.Float32)).alias("dosage"),
            pl.lit(EvidenceBasis.ASSAY.value).alias("evidence_basis"),
        )
        .with_columns(
            pl.when(known)
            .then((pl.col("pos").cast(pl.Int64) + pl.col("_ref").str.len_chars() - 1).cast(pl.UInt32))
            .otherwise(single_position_end("gt_alleles", "pos"))
            .alias("end_pos"),
        )
    )
    return rows


def stats(variants: pl.LazyFrame, rows: pl.LazyFrame) -> dict:
    """The counts the warnings and the facet need: from the scan, the rows on chromosome 0 and every contig
    name as the `.pvar` writes it; from `calls_rows` output (its private columns kept), the rest."""
    stored = pl.col("_ds_stored").is_not_null()
    provisional = pl.col("_provisional")
    scanned = variants.select(
        pl.col("chrom").is_in(sorted(UNPLACED_CHROMS)).sum().alias("unplaced"),
        pl.col("chrom").filter(~pl.col("chrom").is_in(sorted(UNPLACED_CHROMS))).unique().sort().implode().alias("source_chroms"),
    )
    counted = rows.select(
        pl.len().alias("rows"),
        pl.col("_gt16").is_null().sum().alias("no_call"),
        provisional.sum().alias("provisional"),
        pl.col("_unread").sum().alias("provisional_unread"),
        (~provisional & pl.col("_gt16").is_not_null() & pl.col("gt").list.eval(pl.element().is_null()).list.any()).sum().alias("past_gt"),
        (stored & provisional).sum().alias("dosage_provisional"),
        (stored & ~provisional & (pl.col("_alt").list.len() > 1)).sum().alias("dosage_multiallelic"),
        (stored & pl.col("_gt16").is_null()).sum().alias("dosage_only"),
    )
    first, second = pl.collect_all([scanned, counted])
    return {**first.row(0, named=True), **second.row(0, named=True)}


def warnings_for(counts: dict, header: PgenHeader, pvar: PvarHeader) -> list[str]:
    found = []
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
        found.append("a .pvar.zst: its header is not read (zstd is not a dependency), so no build or contig is stated")
    if pvar.chr_set is not None:
        found.append(f"the .pvar declares a chromosome set ({pvar.chr_set}): codes 23 to 26 are kept as written, not read as human X, Y, XY and MT")
    return found


def to_calls_frame(rows: pl.LazyFrame, facet_id: str) -> pl.LazyFrame:
    """`calls_rows` output as a `calls` frame for `facet_id`."""
    private = [name for name in rows.collect_schema().names() if name.startswith("_") or name in ("id", "source_chrom")]
    return conform(rows.drop(private).with_columns(pl.lit(facet_id).alias("facet_id"), source_ref_read_at_load()), CALLS)
