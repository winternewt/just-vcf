"""PLINK 2 binary filesets: a `.pgen` genotype matrix beside its `.pvar` variants and `.psam` samples.

PLINK's text exports (`--recode 23`) are rsid tables (`formats.rsid_tables`); this module holds the binary
fileset only. PLINK 1 filesets (`.bed`, `.bim`, `.fam`) are not declared: polars-bio does not read them,
and `plink2 --make-pgen` converts one losslessly (RM358).
"""

from just_vcf.formats.spec import Coordinates, Detection, Family, FormatSpec, HeaderMode
from just_vcf.formats.vcf import VCF

PGEN = FormatSpec(
    id="pgen",
    family=Family.GENOTYPE_TABLE,
    vendor="PLINK 2",
    description=(
        "A PLINK 2 fileset: the `.pgen` genotype matrix, recognised by its magic bytes `6c 1b` and a PLINK 2 "
        "storage mode, read through polars-bio with the `.pvar` and `.psam` beside it."
    ),
    detection=Detection(patterns=(r"\A(?!)",)),
    comment_prefix=None,
    delimiter=None,
    header=HeaderMode.VCF,
    coordinates=Coordinates.ONE_BASED,
    genotype_encoding=(
        "binary hardcalls, two bits per sample (hom REF, het, hom ALT, missing), with optional phase, "
        "multi-allelic and dosage tracks; the alleles are the `.pvar`'s REF and ALT"
    ),
    # The `.pvar` header is VCF-shaped (`##contig`, `##reference`), so the same statements name the build.
    build_hints=VCF.build_hints,
    notes=(
        "polars-bio reads a fileset only from a path ending `.pgen`, and finds the `.pvar` (or `.pvar.zst`) and "
        "`.psam` beside it by that name; a `.pgen` inside an archive or a compression layer is refused.",
        "The `.pgen` header says whether each REF is known or provisional (PLINK 2's provisional reference, "
        "control byte bits 6-7); a provisional REF, as from a PLINK 1 import, is not read as the source's REF "
        "(docs/SCHEMA.md, 'PLINK 2 filesets').",
        "The fileset states no depth, quality, FILTER, reference blocks or caller; the build only where the "
        "`.pvar` header states it.",
        "Contig codes 23 to 26 are PLINK's X, Y, XY and MT, unless a `##chrSet` line declares a non-human set.",
        "No real PLINK 2 fileset has been read here yet (2026-12-24): these notes come from PLINK 2's layout and "
        "polars-bio's reader, and the tests write their filesets byte by byte.",
    ),
)

SPECS: tuple[FormatSpec, ...] = (PGEN,)
FALLBACKS: tuple[FormatSpec, ...] = ()
