"""Write one facet back out as a VCF: the export at the edge (charter, RM6).

`write_vcf(loaded, path)` writes a `Loaded`'s `calls` rows as a single-sample VCF 4.3 (4.5 when a row
holds a PSL phase set), BGZF-compressed
by default. The frames stay the product; the file is one way out of them, written by this module's own
text writer rather than polars-bio's `sink_vcf`, because the writer has to own every byte: the GT text
with its per-haplotype phasing, the float formatting that makes two writes of one frame identical
(charter 12), and the declaration of every key it writes (polars-bio drops an undeclared column
silently on write, P13).

What is written, and the rules it follows:

- **REF** is `ref` (read from the assembly sequence) when there is one, else `source_ref` (what the
  file wrote). It is never taken from the genotype (charter 10). A row whose source REF states no
  base (`ref_check = unstated`, a copy-number caller's `N`, F23) is written with `ref`, the base the
  reference holds there, and its ALTs as the source wrote them when none is a sequence allele (a
  symbolic ALT, or none). A row with neither, or with the
  empty REF `""` (an insertion point whose anchor base `resolve_ref` did not read), a row without
  `alts` (an array row before RM3, or one RM3 withheld in a mixed-strand facet, F13), a row whose
  `ref_check` is `mismatch`, an `unstated` row with a sequence ALT (`ref_unstated`: spelled against the
  `N`, it would read back as a stated `match`), a row with an ALT that is no VCF allele (the empty allele `""` of a
  deletion written without its anchor base, F12's `-` among them, until `normalize` anchors it), a row with a genotype that
  is not indexed (`gt` null beside `gt_alleles`) and a row whose `gt` points past its ALTs cannot be
  written as valid VCF. The writer refuses them with `UnwritableRowsError`, counted per reason, unless
  the caller passes `resolved_only=True`; then the rest is written and the counts are reported.
- **FORMAT** is per row: a key is listed where the row has a value for it, so a field the source
  left out stays out. GT is rebuilt from `gt` and `phased` (`source_gt` is null on derived facets and
  VCF 4.4+ files). A haplotype phased by a CGI hapLink is written `/`: VCF has no field for the
  hapLink, and `|` without its set would read back as the implicit one. `gl` is written as GL: the
  frame holds log10 likelihoods and does not remember
  whether the source wrote PL. `gl`, `gp` and `ad` are written as they are when `source_alleles`, the order
  they are indexed over, is the written `[REF] + ALTs`. Where `source_alleles` is the written ALTs and REF none of
  them (a lift added the target's REF, RM352), AD is written with a missing first value and GL and GP re-placed in
  VCF's genotype order over the one more allele at the GT's ploidy, every genotype holding the added REF missing.
  Otherwise, or where a vector's length does not fit, they are left out and counted.
  `hq` is written as HQ, declared `Number=2` as VCF reserves it: `.` per unscored allele, and a
  haploid row's second value missing (`51,.`, as CGI's vcfBeta writes it), which the loader reads back
  as the one value. A row with more than two GT alleles cannot be written under `Number=2`, and its
  `hq` is left out, counted.
- **VCF 4.3**, not 4.4+: GP is a probability from 4.3 on, which is what `gp` holds, and the writer
  emits no leading phase indicator, so the first haplotype's phase follows 4.3's implicit rule.
  **VCF 4.5 when a row holds a PSL phase set**, which 4.3 has no field for: FORMAT `PSL`, `PSO` and
  `PSQ` (`Number=P`) are written from `phase_sets`, `phase_set_ordinals` and `phase_set_qualities` on
  those rows, the set name on each slot in it and `.` elsewhere, and PS on the others. GT then carries
  a leading `|` or `/` where the first haplotype's known phase differs from the implicit one; just-vcf's
  own load reads that phase back only where PSL names the slot's set (P4), and the rows that lose it so
  are counted. CN is declared Float, as 4.5 reserves it, so a fractional copy number is written.
- **INFO** carries `END` where `end_pos` is not the REF span (symbolic alleles), the SV keys
  `SVTYPE`, `CIPOS`, `CIEND` and `CN` from `sv_type`, `cipos`, `ciend` and `alt_copy_numbers`, and in a
  VCF 4.5 file `SVCLAIM` from `sv_claim` (4.3 has no SVCLAIM: left out there, counted, the light choice
  over writing 4.5 for it; a reload then holds no claim) (FORMAT
  `CN` is `copy_number`; a copy number that is not whole cannot be written as 4.3's Integer CN and
  is left out, counted), `SVLEN` from `svlen` where the row holds the source's lengths (each ALT's own,
  an `<INS>`'s included, `.` where it holds none: the list is written as stated, never mixed with a
  length derived from END); on a row whose `svlen` is null, on a length-type SV allele (`<DEL>`,
  `<DUP>`, `<INV>`, `<CNV>`, `<CNn>`) as `end_pos - pos`, `.` on the record's other ALTs, END restated
  in the spelling VCF 4.5 asks for (a reload reads that back as a stated `svlen`, equal to the extent).
  VCF 4.3 has it `Number=.` and negative for a deletion, as its examples do; 4.5 `Number=A` and
  unsigned. The END-restated fallback, on a record with several length-type ALTs, is written only where
  VCF 4.5 says they share one length (copy-number alleles alone, or `<DEL>`/`<DUP>`/`<CNV>` beside
  FORMAT CN); elsewhere it is left out, counted. And
  `JUST_VCF_SPLIT` on rows flagged as one record of a split multi-allelic site (`split_signal`:
  `normalize`'s split rows, and rows RM270 flagged). Those rows are written as the frame holds them,
  with a warning and the tag, so a reader is told that a `0` there may mean another ALT. `load` reads
  the tag back as a marker (`split_signal = marker`), so a written normalized facet keeps its flag.
  `rejoin_split` joins them first, if that is what the caller wants. And `JUST_VCF_EVIDENCE=<evidence_basis>` on
  a row `liftover` derived (`evidence_basis` in `DERIVED_EVIDENCE`): `ref_block` where a reference block or a
  `0/0` record covered a base the target writes otherwise (RM355), `inferred_from_silence` where a whole-genome
  VCF's silence did (RM367); a variant no caller called either way. The key is declared in the header, written
  only where such a row is, and counted in a warning per value; a reader that ignores it still reads a valid
  record, and `load` reads it back into `evidence_basis`.
- **Kept fields** (`calls.extra`, `load`'s `keep_fields`, RM312) are written back under their own
  header lines, the source's Number, Type and Description (`Loaded.extra_declarations`), after the
  writer's own INFO and FORMAT keys: an INFO value as `KEY=value` (a Flag as its bare key where set), a
  FORMAT value in the sample column, a list comma-joined with `.` per missing element. Text is
  percent-encoded where VCF gives a character a meaning (`%`, `;`, `=`, `,`, `:`, tab, line ends), and
  a value that is `.` is written `%2E`, so each reads back as it was. A field is left out, named in a
  warning by reason, where it has no declaration or one that does not read as its type (nothing
  faithful to write), its key is not one VCF 4.3 allows, or the written version reserves it with
  another Type, which polars-bio refuses on reading the file back.
- **Blocks** are written only with `blocks=True`, as gVCF reference blocks; otherwise they are
  counted. A block record needs the reference base at its start, which the `blocks` frame does not
  hold: it is read from the collection `resolve_ref` read the facet's REF from, never made up, and a
  facet whose REF was not read is refused. Each block is `REF <*>` (or `<NON_REF>`), INFO `END`,
  FORMAT GT, GQ, MIN_DP and GL where the frame holds them (it holds no block DP). GT is `0/0` for a
  `ref` block and `./.` for a `no_call` one, at the block's own `ploidy` (its GT's, schema 0.0.29), else
  the ploidy its GL implies, else the ploidy of the contig's calls; `load` reads the ploidy back. Blocks and calls are merged one contig at a time, by position, calls first.
- **A whole genome's no-call blocks** are refused (`NoCallSpansError`) where the file would hold no
  block at all, `blocks=False` or every block `block_ref_unread` (RM382). A load of a file without
  blocks reads its silence as a whole genome's, weak reference, so the positions the facet reads as
  no call would come back stronger than the caller said. `blocks=True` writes them;
  `drop_no_calls=True` leaves them out, with a warning saying what a load then reads there. Writing
  them alone as `./.` records was rejected: each needs a REF base (a resolved facet and its store,
  which a `blocks=False` caller did not pass), and one such record makes the file read as a gVCF,
  its silence everywhere else unknown. The guard reads the facet's own `callset_type`, never a guess
  at what a load of the file will infer, so a whole genome its header states (a CGI `var` file's) is
  refused even where its rows are too few for a load to call them one. A facet of any other callset
  type is written as before: a load infers the type from the rows, which do not show a whole genome.
  A whole-genome gVCF (`absence_means = blocks`) is refused so even without a no-call block (RM383):
  its positions outside every block are unknown, and a load of a file without blocks reads them as
  weak reference too (`NoCallSpansError.outside_blocks`); `drop_no_calls=True` leaves them out as well.
- **A hard-masked edition** (RM332) is written as `##reference=`, the facet's `reference` as held (a
  base name, `<file>`, names joined by `/`), beside the `##contig` md5s the facet stated, so a load of
  the file reads the same edition (RM342). The no-call blocks `load` made over its masked spans are not
  the caller's and are never written as records, with `blocks=True` or not: where they are the only
  blocks, the header restates them and a load derives them again (`blocks_restated`); `./.` records
  would make the file read as a gVCF, its silence everywhere else unknown. Beside blocks of the facet's
  own, a load reads the file as a gVCF and derives none, and reads the spans as outside its blocks; those
  span blocks are counted in `blocks_not_written`, with a warning. Every masked contig is declared, row or
  not, since a load masks only declared contigs. A facet the load did not mask though its header named the
  edition (a recorded liftover, two references named: the written header holds neither) gets no
  `##reference` line, with a warning (`masked.restate`).
- **Contig names** are written as stored (the canonical `chrom`), with the `chr` prefix (`MT` becomes
  `chrM`), or as the source spelled them (`contig_map`). The header's `##contig` lines follow the same
  names and the rows' order. A breakend ALT's mate (`t[p[` and the other three forms, `p` being
  `contig:position`) is a contig of the file too: its contig is read canonically, as `load` reads
  CHROM, and written under the one mapping CHROM is written under, and it gets a `##contig` line
  whether or not a row stands on it (VCF 4.3 §1.4.7; F30). Under `stored` and `chr`, a mate the style
  has no other name for keeps its canonical name, as such a CHROM does. Under `source`, a mate is
  written as the facet spells its contig (`contig_map`, `header_contigs`), even where the ALT spelled
  it another way, so the file agrees with its own CHROM column; a contig the facet does not know (no
  row, no header line) is written as the ALT spelled it, and refused if ALTs spelled it two ways, as
  a CHROM spelled two ways is. Two canonical names written as one name (a lifted scaffold under the
  chain's name and the FASTA's) get one `##contig` line. Single breakends, symbolic alleles and
  brackets that are none of the four forms are written as held. So is a mate in angle
  brackets (`]<ctg1>:7]T`, VCF 4.3 §5.4.2): it names a contig of the `##assembly` file, not of the
  reference, and gets no `##contig` line (htslib refuses `<ctg1>` as a contig name). Only the written
  rows' mates are declared: a row `resolved_only` leaves out declares none.

- **A tabix index** (`<path>.tbi`) is written beside BGZF output by default, from the byte offsets
  the writer itself produced (`just_vcf.tabix`), so the file is region-queryable by htslib without a
  second pass over it. Each record's interval is the one htslib's VCF preset reads back: from `POS`,
  to INFO `END` where the line writes one, else over REF. A plain-text write has no index, and a
  write without one removes a stale `<path>.tbi`.

The header names the facet (`facet_id`, `source_sha256`, `format_id`, the parent of a derived facet)
and this package's version. It never names `source_path` or the source's `##SAMPLE` lines, which can
carry a real name; the sample column is the facet's `sample`, as given.
"""

import hashlib
import io
import logging
import math
import os
from dataclasses import dataclass
from enum import Enum
from importlib.metadata import version
from collections.abc import Iterator
from pathlib import Path
from typing import BinaryIO

import polars as pl
from pydantic import BaseModel, ConfigDict

from just_vcf import masked
from just_vcf.bgzf import BgzfWriter
from just_vcf.breakends import assembly_mate, breakend_parts, mate_contig, mate_renamed
from just_vcf.loaders.vcf import _SV_PATTERN, _SVLEN_PATTERN, EVIDENCE_INFO_KEY, FORMAT_KEYS, INFO_KEYS, READER_DEFINITIONS, SPLIT_INFO_KEY, V43_RESERVED_TYPES
from just_vcf.loading import Loaded
from just_vcf.reference import Contig, ReferenceMismatchError, ReferenceStore, _store_for
from just_vcf.schema import (
    CONTIG_RANK,
    EMPTY_ALLELE,
    EXTRA,
    SCHEMA_VERSION,
    VCF_KEY,
    AbsenceMeans,
    BlockKind,
    CallsetType,
    EvidenceBasis,
    ExtraDeclaration,
    PhaseSetKind,
    RefCheck,
    PLINK_CHR_NAMES,
    PLINK_CODE_NAMES,
    derived_evidence,
    extra_declared,
    genotypes_shifted,
    header_chrom,
    unstated_sequence_alt,
)
from just_vcf.tabix import TabixIndexer

logger = logging.getLogger(__name__)

VCF_VERSION = "VCFv4.3"

VCF_VERSION_PSL = "VCFv4.5"
"""The version written when a row holds a PSL phase set, which VCF 4.4 introduced: 4.3 has no PSL."""

_FORMAT_DESCRIPTIONS = {
    "GT": "Genotype",
    "GQ": "Conditional genotype quality",
    "HQ": "Haplotype qualities",
    "DP": "Read depth of this sample",
    "MIN_DP": "Minimum read depth over the block",
    "AD": "Read depth for each allele",
    "GL": "Genotype likelihoods, log10",
    "GP": "Genotype posterior probabilities",
    "DS": "Expected count of the alternate allele",
    "FT": "Sample filter",
    "PS": "Phase set",
    "PSL": "Phase set list",
    "PSO": "Phase set list ordinal",
    "PSQ": "Phase set list quality",
    "CN": "Copy number of this sample",
}
"""The FORMAT keys the writer can emit, in the order they are written. Number and Type come from the
loader's `FORMAT_KEYS`, so a written file declares each key the way the loader reads it back."""

_NO_STRINGS = pl.lit([], dtype=pl.List(pl.String))

_SV_INFO = {
    "SVLEN": (".", "Integer", "Length of the structural variant as the source stated it, else END minus POS; under VCF 4.3 negative for a deletion"),
    "SVTYPE": ("1", "String", "Type of structural variant, as the source wrote it"),
    "CIPOS": (".", "Integer", "Confidence interval around POS, two values per ALT"),
    "CIEND": (".", "Integer", "Confidence interval around END, two values per ALT"),
    "CN": ("A", V43_RESERVED_TYPES["INFO/CN"], "Copy number of each ALT allele, as the source wrote it"),
    "SVCLAIM": ("A", "String", "Claim of each ALT allele, as the source wrote it: D abundance, J adjacency, DJ both"),
}
"""The structural-variant INFO keys the writer emits (RM282, RM6), in the order they are written: SVLEN
as VCF 4.3 declares it (`Number=.`, signed), CIPOS and CIEND as VCF 4.5 declares them (two values per
ALT, which is how the frame holds them), CN with the Integer Type VCF 4.3 reserves, since polars-bio
refuses a 4.3 CN declared Float. A 4.5 file takes each key's Number and Type from `INFO_KEYS`: SVLEN
`Number=A` and unsigned, CN Float. SVCLAIM is written only in a 4.5 file, which alone defines it."""


def _has_claim() -> pl.Expr:
    """A row whose `sv_claim` holds a claim (not only `.`)."""
    return pl.col("sv_claim").list.drop_nulls().list.len().fill_null(0).gt(0)

_DELETION_ALLELE = r"^<DEL(:[^>]*)?>$"
_COPY_NUMBER_ALLELE = r"^<(CNV|CN\d+)(:[^>]*)?>$"
_SEGMENT_ALLELE = r"^<(DEL|DUP|CNV|CN\d+)(:[^>]*)?>$"
"""Symbolic alleles by what VCF 4.5 says of their SVLEN: every copy-number allele of a record has the
same SVLEN (the segment), and beside FORMAT CN so has every `<DEL>`, `<DUP>` and `<CNV>`."""


def _whole(value: pl.Expr, v45: bool = False) -> pl.Expr:
    """True where a copy number can be written. VCF 4.3 reserves CN as Integer, and polars-bio
    refuses a 4.3 header declaring it Float, so a fractional one is not written (counted). VCF 4.5
    reserves it as Float, so any value is."""
    return pl.lit(True) if v45 else value == value.round()


def _whole_list(name: str, v45: bool = False) -> pl.Expr:
    return pl.col(name).list.eval(_whole(pl.element(), v45) | pl.element().is_null()).list.all() & (pl.col(name).list.len() > 0)


def _copy_number_text(value: pl.Expr, v45: bool) -> pl.Expr:
    return _number_text(value) if v45 else value.cast(pl.Int64).cast(pl.String)


def _all_alts(pattern: str) -> pl.Expr:
    """True where every length-type SV ALT of the row matches `pattern`."""
    return pl.col("alts").list.eval(~pl.element().str.contains(_SV_PATTERN) | pl.element().str.contains(pattern)).list.all()


def _svlen_count() -> pl.Expr:
    """How many of the row's ALTs are length-type SV alleles (`<DEL>`, `<DUP>`, `<INV>`, `<CNV>`, `<CNn>`)."""
    return pl.col("alts").list.eval(pl.element().str.contains(_SV_PATTERN)).list.sum().fill_null(0)


def extent_is_each_alts_own() -> pl.Expr:
    """True where the record's extent, `end_pos - pos`, is the length of each of its length-type SV
    ALTs (`<DEL>`, `<DUP>`, `<INV>`, `<CNV>`, `<CNn>`); False where it may be only one of them's.

    `end_pos` is the record's extent, END or `POS + |SVLEN|`, the largest over its alleles. With one
    length-type ALT that is its length. With several it is each one's only where VCF 4.5 says they
    share it: copy-number alleles alone, or `<DEL>`, `<DUP>` and `<CNV>` beside FORMAT CN. Elsewhere
    the ALTs' own lengths are not kept apart. Read on the record whole, before its ALTs are taken one
    by one: `write_vcf` writes SVLEN from the extent only where this holds (`_svlen_writable`), and
    `concordance` sizes an allele that states no SVLEN by the extent only where it holds."""
    count = _svlen_count()
    return ((count == 1) | _all_alts(_COPY_NUMBER_ALLELE) | (pl.col("copy_number").is_not_null() & _all_alts(_SEGMENT_ALLELE))).fill_null(False)


def _svlen_writable() -> pl.Expr:
    """True where `end_pos - pos` is each length-type SV ALT's own length (`extent_is_each_alts_own`),
    so SVLEN can be written from it on a row whose `svlen` states none (the fallback, END restated).
    Elsewhere SVLEN is left out (counted) rather than written as a length one of the ALTs may not have.
    REF must be the one padding base a symbolic record writes, so that `end_pos` is the event's end and
    not REF's."""
    length = pl.col("end_pos").cast(pl.Int64) - pl.col("pos").cast(pl.Int64)
    return ((_svlen_count() > 0) & extent_is_each_alts_own() & (_written_ref().str.len_chars() == 1) & (length > 0)).fill_null(False)


def _svlen_stated() -> pl.Expr:
    """`svlen` where it holds one value per ALT, as every loader writes it; null otherwise (a frame built
    or edited elsewhere), so the row falls back to the END-restated rule."""
    return pl.when(pl.col("svlen").list.len() == pl.col("alts").list.len()).then(pl.col("svlen").cast(pl.List(pl.Int64)))


def _svlen_partial() -> pl.Expr:
    """True where `svlen` is written as stated but holds no length for a length-type SV ALT (the source
    wrote `.` there, or a lift withheld it): that ALT's SVLEN is `.`, counted (`n_svlen_partial`)."""
    missing = pl.col("alts").list.eval(pl.element().str.contains(_SV_PATTERN).cast(pl.Int64)) * _svlen_stated().list.eval(
        pl.element().is_null().cast(pl.Int64)
    )
    return (_svlen_stated().is_not_null() & (missing.list.sum() > 0)).fill_null(False)


def _svlen_text(v45: bool) -> pl.Expr:
    """SVLEN per ALT. Where the frame holds the source's lengths (`svlen`), those, each ALT's own, `.`
    where it holds none (an `<INS>`'s inserted length included). Elsewhere `end_pos - pos` on a
    length-type SV allele where `_svlen_writable`, `.` on any other ALT (`<INS>`, a breakend, a sequence
    allele: VCF 4.5's missing value there). VCF 4.3 signs it as its own examples do, negative for a
    deletion; 4.5 writes it unsigned."""
    deletion = 1 if v45 else -1

    def signed(pattern: str) -> pl.Expr:
        return pl.col("alts").list.eval(
            pl.when(pl.element().str.contains(_DELETION_ALLELE))
            .then(pl.lit(deletion, dtype=pl.Int64))
            .when(pl.element().str.contains(pattern))
            .then(pl.lit(1, dtype=pl.Int64))
            .otherwise(None)
        )

    stated = signed(_SVLEN_PATTERN) * _svlen_stated()
    restated = signed(_SV_PATTERN) * (pl.col("end_pos").cast(pl.Int64) - pl.col("pos").cast(pl.Int64))

    def text(values: pl.Expr) -> pl.Expr:
        return values.list.eval(pl.element().cast(pl.String).fill_null(".")).list.join(",")

    return pl.when(_svlen_stated().is_not_null()).then(text(stated)).when(_svlen_writable()).then(text(restated))


_WRITTEN_KEYS = {"INFO": frozenset({"END", *_SV_INFO, SPLIT_INFO_KEY, EVIDENCE_INFO_KEY}), "FORMAT": frozenset(_FORMAT_DESCRIPTIONS)}
"""Every key `write_vcf` can write from the frames' own columns, per namespace, whether or not a given
facet uses it: a kept key named so is left out (`extra_written`). `write_vcf_zarr`'s own arrays are
named from the same keys (`call_DP`, `variant_CN`)."""


def _sv_info_values(v45: bool = False) -> dict[str, pl.Expr]:
    """Each SV INFO key's `KEY=value` text per row, null where the row has no value for it."""
    texts = {
        "SVLEN": _svlen_text(v45),
        "SVTYPE": pl.col("sv_type"),
        "CIPOS": _list_text("cipos"),
        "CIEND": _list_text("ciend"),
        "CN": pl.when(_whole_list("alt_copy_numbers", v45)).then(
            pl.col("alt_copy_numbers").list.eval(_copy_number_text(pl.element(), v45).fill_null(".")).list.join(",")
        ),
        # VCF 4.5's alone: a 4.3 file has no SVCLAIM, so there it is left out, counted (`n_sv_claim_unwritten`).
        "SVCLAIM": (
            pl.when(pl.col("sv_claim").is_not_null()).then(pl.col("sv_claim").list.eval(pl.element().cast(pl.String).fill_null(".")).list.join(","))
            if v45
            else pl.lit(None, dtype=pl.String)
        ),
    }
    return {key: pl.when(text.is_not_null()).then(pl.concat_str(pl.lit(f"{key}="), text)) for key, text in texts.items()}


_UNWRITABLE_REASONS = (
    "ref_unresolved",
    "ref_mismatch",
    "ref_unstated",
    "alts_unresolved",
    "alt_not_an_allele",
    "genotype_unindexed",
    "genotype_index_past_alts",
)

_VCF_ALLELE = r"^([ACGTNacgtn]+|\*|<[^<>]+>|\.[ACGTNacgtn]+|[ACGTNacgtn]+\.)$|\[|\]"
"""An ALT VCF can write: bases, `*`, a symbolic allele, a single breakend (`.A`, `A.`) or a breakend
(`A[2:500[`). Anything else is not one, the empty allele `""` of an unanchored deletion included
(F12's `-` loads as it), and htslib refuses the file."""


class ContigNames(str, Enum):
    """How contig names are spelled in a written VCF."""

    STORED = "stored"
    """The canonical `chrom`: `1`–`22`, `X`, `Y`, `MT`, `XY`; other contigs as the source spelled them."""
    CHR = "chr"
    """`chr1`–`chr22`, `chrX`, `chrY`, `chrM`; every other contig as stored."""
    SOURCE = "source"
    """As the source file spelled them, from the facet's `contig_map` and `header_contigs`; a breakend
    mate's contig the facet does not know, as the ALT spelled it. A contig the source numbered with PLINK's
    codes (an array export's `23`) is written by name (`X`), with a warning: a VCF's `23` is a genome's own. A
    prefixed code (`--output-chr chr26`'s `chr23`, `chrM`'s `chrXY`) is written by its prefixed name where it has
    one every reader takes (`chrX`, `chrY`, `chrM`), so the file keeps one spelling; `XY` has none and stays `XY`."""


_CHR_NAMES = {**{str(n): f"chr{n}" for n in range(1, 23)}, "X": "chrX", "Y": "chrY", "MT": "chrM"}
"""Canonical → `chr`-prefixed, listed name by name: `MT` is `chrM`, and nothing is prefixed by pattern."""


class BlockAllele(str, Enum):
    """How a gVCF reference block's ALT is spelled. `load` reads both as `<*>`."""

    STAR = "<*>"
    """VCF 4.3's own symbol for any allele other than REF."""
    NON_REF = "<NON_REF>"
    """GATK's spelling, which GATK's own tools (GenotypeGVCFs, CombineGVCFs) expect."""


_BLOCK_ALT_DESCRIPTION = "Represents any possible alternative allele not already represented at this location by REF and ALT"


class UnwritableRowsError(ValueError):
    """Rows that cannot be written as valid VCF, counted per reason. `resolved_only=True` skips them."""

    def __init__(self, facet_id: str, counts: dict[str, int]) -> None:
        self.counts = counts
        detail = ", ".join(f"{count} {reason}" for reason, count in counts.items())
        super().__init__(
            f"{facet_id}: {sum(counts.values())} row(s) cannot be written as VCF ({detail}); "
            "pass resolved_only=True to write the rest"
        )


class UnsortedRowsError(ValueError):
    """The rows are not grouped by contig with positions ascending, which a VCF requires."""


class NoCallSpansError(ValueError):
    """A whole genome's positions it reads as no call or unknown that a file holding no block at all would leave
    out (RM382, RM383). A load of such a file reads its silence as a whole genome's, so they would come back as
    weak reference: its no-call blocks (`count`) and, on a gVCF (`absence_means = blocks`), every position outside
    its blocks, which it reads as unknown (`outside_blocks`). `blocks=True`, with
    the reference store REF was read from, writes the blocks, and a load of a file with blocks reads its
    silence outside them as unknown again; `drop_no_calls=True` leaves them out on purpose."""

    def __init__(self, facet_id: str, count: int, outside_blocks: bool = False) -> None:
        self.count = count
        self.outside_blocks = outside_blocks
        what = f"{count} no-call block(s)" + (" and the positions outside every block of a gVCF" if outside_blocks else "")
        super().__init__(
            f"{facet_id}: {what} of a whole genome would not be written, and a load of a file that holds no block "
            "reads their positions as weak reference; pass blocks=True with the reference store REF was read from to "
            "write the blocks, or drop_no_calls=True to leave them out"
        )


class VcfWritten(BaseModel):
    """What `write_vcf` wrote."""

    model_config = ConfigDict(frozen=True)

    path: Path
    sha256: str
    """Digest of the bytes written, compressed or not."""
    rows_written: int
    rows_skipped: dict[str, int]
    """Rows left out under `resolved_only=True`, per reason. Empty when nothing was left out."""
    blocks_not_written: int
    """Blocks not written: all of them without `blocks=True`, else the ones counted in `rows_skipped`;
    never the masked spans the header restates (`blocks_restated`)."""
    warnings: tuple[str, ...] = ()
    blocks_written: int = 0
    blocks_restated: int = 0
    """The no-call blocks over a hard-masked edition's spans (RM332) left out because the header restates
    the edition (`##reference`, the `##contig` md5s) and `load` derives them again from it (RM342)."""
    index_path: Path | None = None
    """The tabix index written beside a BGZF file (`<path>.tbi`); None when none was written."""


class _Hashing:
    """A binary sink that digests what passes through it."""

    def __init__(self, raw: BinaryIO) -> None:
        self._raw = raw
        self.digest = hashlib.sha256()

    def write(self, data: bytes) -> int:
        self.digest.update(data)
        return self._raw.write(data)


def write_vcf(
    loaded: Loaded,
    path: Path | str,
    *,
    contig_names: ContigNames = ContigNames.STORED,
    sample: str | None = None,
    resolved_only: bool = False,
    compress: bool = True,
    index: bool | None = None,
    blocks: bool = False,
    reference: "ReferenceStore | Path | str | None" = None,
    block_allele: BlockAllele = BlockAllele.STAR,
    drop_no_calls: bool = False,
) -> VcfWritten:
    """Write `loaded`'s one facet to `path` as a VCF 4.3, or 4.5 where a row holds a PSL phase set
    (BGZF unless `compress=False`).

    `sample` names the sample column; the default is the facet's `sample`, then its `facet_id` for a
    source that names none (an array export). Rows that cannot be valid VCF raise
    `UnwritableRowsError` unless `resolved_only=True`. The rows must be in the order `load` emits
    them (grouped by contig, positions ascending); otherwise `UnsortedRowsError`. The same frames and
    options give the same bytes.

    `index` writes a tabix index, `<path>.tbi`, beside the file; the default is to write one whenever
    the output is BGZF. A plain-text file cannot be indexed (`index=True` with `compress=False` is
    refused), and a write without an index removes a `<path>.tbi` left from an earlier write, which
    would no longer describe the file.

    `blocks=True` writes the `blocks` frame too, as gVCF reference blocks interleaved with the calls
    (ALT `block_allele`, INFO `END`, FORMAT GT, GQ, MIN_DP and GL as the frame holds them). A block
    record needs the reference base at its start, which the frame does not hold: it is read from
    `reference` (a store or its directory; default the store at `reference_dir()`), from the
    collection `resolve_ref` read the facet's REF from. A facet whose REF was not read is refused;
    a block whose base cannot be read counts as `block_ref_unread`.

    The header writes the facet's `reference` as `##reference=`. The no-call blocks `load` made over a
    hard-masked edition's spans (RM332) are never written as records, with `blocks=True` or not: the
    header restates the edition, and a load of the file derives the same blocks from it, where they are
    the only blocks it holds (`blocks_restated`). Written as `./.` blocks, they would make the file read
    as a gVCF, its silence everywhere else unknown (`masked.restate`).

    A whole genome's no-call blocks (`callset_type = wgs`) are refused with `NoCallSpansError` where the
    file would hold no block at all (`blocks=False`, or every block `block_ref_unread`) and they would not
    be restated: a load of the file reads its silence as a whole genome's, weak reference, where the facet
    reads them as no call (RM382). So is a whole-genome gVCF (`absence_means = blocks`), blocks or none, since
    every position outside its blocks is unknown there and a load of the file reads it as weak reference too
    (RM383). `blocks=True` writes them; `drop_no_calls=True` leaves them out, with a warning that says what
    a load of the file then reads there.
    """
    path = Path(path)
    if index and not compress:
        raise ValueError("a tabix index needs BGZF output; pass compress=True or leave index unset")
    indexed = compress if index is None else index
    index_path = path.with_name(path.name + ".tbi")
    facets = loaded.facets.collect()
    if facets.height != 1:
        raise ValueError(f"write_vcf takes one facet; this Loaded has {facets.height}")
    facet = facets.row(0, named=True)
    facet_id = facet["facet_id"]
    sample_name = sample if sample is not None else facet["sample"] if facet["sample"] is not None else facet_id
    if not sample_name or any(char in sample_name for char in "\t\n\r"):
        raise ValueError("the sample name must be non-empty and hold no tab or line break")

    calls = loaded.calls.with_columns(_unwritable().alias("_unwritable"))
    stats = _scan(calls)
    skipped = {reason: stats[f"n_{reason}"] for reason in _UNWRITABLE_REASONS if stats[f"n_{reason}"]}
    # The blocks `load` made over a masked edition's spans are not the facet's own and are never written
    # as records (RM342): the header restates the edition instead.
    held = masked.span_blocks(loaded.blocks)
    own_blocks = loaded.blocks.filter(~masked.span_block({chrom: h.mask for chrom, h in held.items()})) if held else loaded.blocks
    plan = _block_plan(own_blocks, facet, calls, reference, block_allele) if blocks else None
    if plan is not None and plan.unreadable:
        skipped["block_ref_unread"] = plan.unreadable
    if skipped and not resolved_only:
        raise UnwritableRowsError(facet_id, skipped)
    block_count = loaded.blocks.select(pl.len()).collect().item()
    own_count = block_count - sum(h.blocks for h in held.values())
    blocks_written = own_count - plan.unreadable if plan is not None else 0

    # A breakend's mate is a contig of the file too (VCF 4.3 §1.4.7): it gets a `##contig` line and the
    # name CHROM would get, through the one mapping (F30); under `source`, a contig only ALTs name
    # keeps their spelling.
    mates = stats["mate_chroms"] or []
    # A masked contig is declared even without a row, since `load` reads only the declared ones (RM342).
    chroms = sorted({*stats["chroms"], *(chrom for chrom, _ in mates), *(plan.chroms if plan is not None else []), *held})
    names = _contig_names(contig_names, facet, chroms, mates)
    extra, warnings = extra_written(loaded.calls.collect_schema(), loaded.extra_declarations, stats["v45"], "write_vcf")
    warnings += named_codes_warning(names)
    restated = masked.restate(facet, held, names.contigs, other_blocks=bool(blocks_written))
    warnings += restated.warnings
    unrestated = sum(h.blocks for h in held.values()) - restated.blocks
    # A file without a single block reads its silence as a whole genome's where its rows show one, which a
    # whole-genome facet's do: its no-call blocks left out would read as weak reference
    # there, stronger than the caller said (RM382). Writing them as `./.` records needs a REF base, and
    # makes the file a gVCF whose silence everywhere else is unknown, so they are refused instead.
    # A gVCF's positions outside every block are unknown in the facet too, and read as weak reference from such
    # a file just the same (RM383). Read from the facet's own `absence_means`, never from a count of gaps: the
    # positions past a contig's last block, and every contig with no block, are outside them too, and a
    # contig's length is not always stated.
    dropped_no_calls = 0
    outside_blocks = False
    if not blocks_written and facet["callset_type"] == CallsetType.WGS.value:
        own_no_calls = own_blocks.filter(pl.col("kind") == BlockKind.NO_CALL.value).select(pl.len()).collect().item()
        dropped_no_calls = own_no_calls + unrestated
        outside_blocks = facet["absence_means"] == AbsenceMeans.BLOCKS.value
    if (dropped_no_calls or outside_blocks) and not drop_no_calls:
        raise NoCallSpansError(facet_id, dropped_no_calls, outside_blocks)
    if skipped:
        warnings.append(f"{sum(skipped.values())} row(s) not written: " + ", ".join(f"{n} {r}" for r, n in skipped.items()))
    if stats["n_vectors_dropped"]:
        warnings.append(
            f"{stats['n_vectors_dropped']} row(s) had GL/GP/AD indexed over another allele list than the written "
            "REF and ALTs; those vectors were left out"
        )
    if stats["n_hq_polyploid"]:
        warnings.append(
            f"{stats['n_hq_polyploid']} row(s) had haplotype qualities for more than two GT alleles, which HQ "
            "(Number=2) cannot write; left out"
        )
    if stats["n_hq_unfit"]:
        warnings.append(f"{stats['n_hq_unfit']} row(s) had haplotype qualities that are not one per GT allele; left out of HQ")
    if stats["n_ps_dropped"]:
        warnings.append(f"{stats['n_ps_dropped']} row(s) had a PS phase set that is not an integer, which PS cannot write; left out")
    if stats["n_haplink_unwritten"]:
        warnings.append(
            f"{stats['n_haplink_unwritten']} row(s) phased by a CGI hapLink, which VCF has no field for; their "
            "haplotypes written unphased"
        )
    if stats["v45"] and stats["n_first_phase_unread"]:
        warnings.append(
            f"{stats['n_first_phase_unread']} row(s) state their first haplotype's phase, written as VCF 4.5's leading "
            "GT indicator where the implicit one differs; just-vcf's own load reads it back as unknown unless PSL "
            "names the haplotype's set (polars-bio drops the indicator, P4)"
        )
    if stats["n_cn_fractional"]:
        warnings.append(
            f"{stats['n_cn_fractional']} row(s) had a copy number that is not a whole number, which VCF 4.3 "
            "cannot write (it reserves CN as Integer); left out"
        )
    if stats["n_svlen_withheld"]:
        warnings.append(
            f"{stats['n_svlen_withheld']} row(s) with SV alleles whose own lengths the frame does not keep apart "
            "(no svlen, and END alone cannot tell them); SVLEN left out, INFO END states the record's extent"
        )
    if stats["n_svlen_partial"]:
        warnings.append(
            f"{stats['n_svlen_partial']} row(s) whose svlen states no length for one of their deletions, duplications, "
            "inversions or copy-number alleles; SVLEN written as stated, `.` there (never filled from END)"
        )
    if stats["n_sv_claim_unwritten"]:
        warnings.append(
            f"{stats['n_sv_claim_unwritten']} row(s) with an SV claim (sv_claim) written as VCF 4.3, which has no "
            "SVCLAIM; left out, so a reload holds no claim, and concordance then decomposes a <DEL> or <DUP> that "
            "claimed abundance only (D) into breakends"
        )
    if stats["n_split"]:
        warnings.append(
            f"{stats['n_split']} row(s) look split one row per ALT (RM270) and were written as held, tagged "
            f"INFO/{SPLIT_INFO_KEY}: a `0` there may mean another ALT, not REF; rejoin_split joins them first"
        )
    if stats["n_derived"] - stats["n_silence"]:
        warnings.append(
            f"{stats['n_derived'] - stats['n_silence']} row(s) derived from a reference call (evidence_basis ref_block: liftover wrote them "
            f"where the target writes another base than the source's block or 0/0 record, RM355), tagged INFO/{EVIDENCE_INFO_KEY}: "
            "no caller called them variants, and a reader that ignores the key takes them for calls"
        )
    if stats["n_silence"]:
        warnings.append(
            f"{stats['n_silence']} row(s) inferred from a whole-genome VCF's silence (evidence_basis inferred_from_silence: liftover wrote "
            f"them where the target writes another base and the source wrote nothing, RM367), tagged INFO/{EVIDENCE_INFO_KEY}: no caller "
            "called them, and a reader that ignores the key takes them for calls"
        )
    if own_count and plan is None:
        warnings.append(
            f"{own_count} reference/no-call block(s) not written: pass blocks=True, with the reference store REF "
            "was read from, to write them as gVCF reference blocks"
        )
    if dropped_no_calls or outside_blocks:
        left_out = " and ".join(
            [*([f"{dropped_no_calls} no-call block(s)"] if dropped_no_calls else []), *(["the positions outside every block"] if outside_blocks else [])]
        )
        read_here = "as no call" if not outside_blocks else "as no call or, outside every block, unknown" if dropped_no_calls else "as unknown"
        warnings.append(
            f"{left_out} of a whole genome not written (drop_no_calls=True): the file holds no block, so a load reads its "
            f"silence as a whole genome's and their positions as weak reference, where this facet reads them {read_here}"
        )
    if unrestated and blocks_written:
        warnings.append(
            f"{unrestated} no-call block(s) over hard-masked spans not written: the file holds blocks of the facet's own, so "
            "a load reads it as a gVCF and derives no spans; it reads them as outside its blocks, unknown as before"
        )
    elif unrestated and not dropped_no_calls:
        warnings.append(
            f"{unrestated} no-call block(s) over hard-masked spans not written: the header does not restate them, so a "
            "load reads them as the file's silence, which says nothing on a facet that is not a whole genome"
        )

    in_blocks = plan.has if plan is not None and blocks_written else {}
    declared = [key for key in _FORMAT_DESCRIPTIONS if stats[f"has_{key}"] or in_blocks.get(key, False)]
    header_stats = {**stats, "has_END": stats["has_END"] or bool(blocks_written)}
    alt_lines = [f'##ALT=<ID={block_allele.value.strip("<>")},Description="{_BLOCK_ALT_DESCRIPTION}">'] if blocks_written else []
    header = _header(facet, sample_name, names, declared, header_stats, alt_lines, extra, restated.reference)
    rows = calls.filter(pl.col("_unwritable").is_null()) if skipped else calls
    if flags := [declaration.name for declaration in extra if declaration.type == "Flag"]:
        unknown = rows.select(pl.col(EXTRA).struct.field(name).is_null().sum().alias(name) for name in flags).collect().row(0, named=True)
        warnings += unknown_flags_warning(unknown, "write_vcf")
    lines = rows.select(
        _line(names.mapping, stats["ploidy"], stats["v45"], bool(mates), extra).alias("line"),
        "chrom",
        "pos",
        *_index_columns(names.mapping),
    )
    if plan is None:
        batches: Iterator[pl.DataFrame] = lines.collect_batches()
    else:
        _check_order(rows.select("chrom", "pos"))
        _check_order(own_blocks.select("chrom", "pos"))
        batches = _interleaved(lines, plan, names.mapping)

    # Written beside the target and moved over it at the end, so a refused or failed write leaves no
    # half-written VCF (or index) behind under the requested name.
    partial = path.with_name(path.name + ".partial")
    index_partial = index_path.with_name(index_path.name + ".partial")
    indexer = TabixIndexer() if indexed else None
    try:
        with partial.open("wb") as raw:
            sink = _Hashing(raw)
            if compress:
                with BgzfWriter(sink, level=6) as out:
                    written = _write_body(out, header, batches, indexer)
                if indexer is not None:
                    with index_partial.open("wb") as raw_index, BgzfWriter(raw_index, level=6) as index_out:
                        index_out.write(indexer.build(out.virtual_offset))
            else:
                written = _write_body(sink, header, batches, None)
    except BaseException:
        partial.unlink(missing_ok=True)
        index_partial.unlink(missing_ok=True)
        raise
    os.replace(partial, path)
    if indexer is not None:
        os.replace(index_partial, index_path)
    else:
        index_path.unlink(missing_ok=True)

    for warning in warnings:
        logger.warning("%s: %s", facet_id, warning)
    return VcfWritten(
        path=path,
        sha256=sink.digest.hexdigest(),
        rows_written=written - blocks_written,
        rows_skipped=skipped,
        blocks_not_written=block_count - blocks_written - restated.blocks,
        blocks_written=blocks_written,
        blocks_restated=restated.blocks,
        warnings=tuple(warnings),
        index_path=index_path if indexer is not None else None,
    )


def _write_body(out: BinaryIO | BgzfWriter | _Hashing, header: str, batches: Iterator[pl.DataFrame], indexer: TabixIndexer | None) -> int:
    """The header, then every line batch by batch, checking the order as it goes and handing each
    record's interval and byte offsets to `indexer`. Returns the line count."""
    head = header.encode()
    out.write(head)
    offset = len(head)
    order = _OrderCheck()
    written = 0
    for batch in batches:
        order.check(batch)
        buffer = io.BytesIO()
        batch.select("line").write_csv(buffer, include_header=False, quote_style="never", line_terminator="\n")
        data = buffer.getvalue()
        out.write(data)
        if indexer is not None:
            size = pl.col("line").str.len_bytes().cast(pl.Int64) + 1
            located = batch.select(
                pl.col("_ix_name").alias("name"),
                pl.col("_ix_beg").alias("beg"),
                pl.col("_ix_end").alias("end"),
                (offset + size.cum_sum()).alias("u_end"),
            ).with_columns((pl.col("u_end") - batch.select(size).to_series()).alias("u_start"))
            if batch.height and located["u_end"][-1] != offset + len(data):
                raise RuntimeError("the written lines' sizes do not add up to the bytes written; the index would be wrong")
            indexer.add(located)
        offset += len(data)
        written += batch.height
    return written


def _index_columns(mapping: dict[str, str]) -> list[pl.Expr]:
    """Each record's contig as written and its interval as htslib's VCF preset reads it back: 0-based
    from `POS - 1`, to INFO `END` where the line writes one, else to `POS - 1 + len(REF)`."""
    ref_span_end = pl.col("pos").cast(pl.Int64) + _written_ref().str.len_chars().cast(pl.Int64) - 1
    end = pl.col("end_pos").cast(pl.Int64)
    return [
        pl.col("chrom").replace(mapping).alias("_ix_name"),
        (pl.col("pos").cast(pl.Int64) - 1).alias("_ix_beg"),
        pl.when((end != ref_span_end).fill_null(False)).then(end).otherwise(ref_span_end).alias("_ix_end"),
    ]


def _written_ref() -> pl.Expr:
    """REF as written: `ref` from the sequence when known, else what the file wrote."""
    return pl.coalesce(pl.col("ref"), pl.col("source_ref"))


def _unwritable() -> pl.Expr:
    """Why a row cannot be written as valid VCF, first reason first; null when it can."""
    return (
        # An empty REF is an insertion point whose anchor base `resolve_ref` did not read (CGI's native
        # files, a CASAVA indel table): VCF's REF is at least one base, and that base is the reference's,
        # so the row's REF is unresolved.
        pl.when(_written_ref().is_null() | (_written_ref() == EMPTY_ALLELE))
        .then(pl.lit("ref_unresolved"))
        .when(pl.col("ref_check") == RefCheck.MISMATCH.value)
        .then(pl.lit("ref_mismatch"))
        # A sequence ALT spelled against a source REF of only `N` (F23): written beside the reference's
        # base, `N` → `NAC` would read back as a stated `C` → `NAC`, `ref_check = match`.
        .when(unstated_sequence_alt())
        .then(pl.lit("ref_unstated"))
        .when(pl.col("alts").is_null())
        .then(pl.lit("alts_unresolved"))
        .when(~pl.col("alts").list.eval(pl.element().str.contains(_VCF_ALLELE)).list.all())
        .then(pl.lit("alt_not_an_allele"))
        .when(pl.col("gt").is_null() & pl.col("gt_alleles").is_not_null())
        .then(pl.lit("genotype_unindexed"))
        .when(pl.col("gt").list.max().cast(pl.Int64) > pl.col("alts").list.len().cast(pl.Int64))
        .then(pl.lit("genotype_index_past_alts"))
        .otherwise(None)
    )


def _vectors_indexable() -> pl.Expr:
    """True where `gl`, `gp` and `ad` are indexed over the written `[REF] + ALTs`."""
    return (pl.col("source_alleles") == pl.concat_list(_written_ref(), pl.col("alts"))).fill_null(False)


def _vectors_added() -> pl.Expr:
    """True where `source_alleles` are the written ALTs and REF is none of them: a lift added the target's REF
    before the row's alleles (RM352), so each vector's values are those of ALT 1 onwards, and the added REF has
    none."""
    source = pl.col("source_alleles")
    return ((source == pl.col("alts")) & ~source.list.contains(_written_ref())).fill_null(False)


def _added_genotype_batch(batch: pl.Series) -> pl.Series:
    """Per-genotype values (`gl`, `gp`) of rows whose REF a lift added (`_vectors_added`), re-placed in VCF's
    genotype order over one more allele, every genotype holding the added REF missing (`schema.genotypes_shifted`);
    null on every other row, and where the vector does not hold one value per genotype at the GT's ploidy. Mapped a
    batch at a time, so the plan streams; only the few such rows are worked in Python."""
    present = batch.is_not_null().arg_true()
    if present.len() == 0:
        return pl.Series(batch.name, [], dtype=pl.List(pl.Float32)).extend_constant(None, len(batch))
    values = []
    for row in batch.gather(present).to_list():
        alleles, ploidy, vector = row["alleles"], row["ploidy"], row["values"]
        fits = vector is not None and ploidy and len(vector) == math.comb(alleles + ploidy - 1, ploidy)
        values.append(genotypes_shifted(vector, alleles, ploidy) if fits else None)
    moved = pl.DataFrame({"_i": present, "_v": pl.Series(values, dtype=pl.List(pl.Float32))})
    every = pl.DataFrame({"_i": pl.int_range(0, len(batch), eager=True, dtype=present.dtype)})
    return every.join(moved, on="_i", how="left", maintain_order="left")["_v"].alias(batch.name)


def _vector_texts() -> dict[str, pl.Expr]:
    """AD, GL and GP as written: as they are where `source_alleles` is the written `[REF] + ALTs`; on a row whose
    REF a lift added (`_vectors_added`), AD with a missing first value and GL and GP re-placed over the one more
    allele (`_added_genotype_batch`), where they hold one value per source allele or genotype; null otherwise."""
    exact, added = _vectors_indexable(), _vectors_added()
    alleles = pl.col("source_alleles").list.len()
    texts = {"AD": pl.when(exact).then(_list_text("ad")).when(added & (pl.col("ad").list.len() == alleles)).then(pl.concat_str(pl.lit(".,"), _list_text("ad")))}
    for key, name in (("GL", "gl"), ("GP", "gp")):
        moved = (
            pl.when(added & (pl.col(name).list.len() > 0))
            .then(pl.struct(pl.col(name).alias("values"), alleles.alias("alleles"), pl.col("gt").list.len().alias("ploidy")))
            .map_batches(_added_genotype_batch, return_dtype=pl.List(pl.Float32), is_elementwise=True)
        )
        text = moved.list.eval(_number_text(pl.element()).fill_null(".")).list.join(",")
        texts[key] = pl.when(exact).then(_list_text(name)).otherwise(text)
    return texts


def _vectors_dropped() -> pl.Expr:
    """True on a row with a GL, GP or AD value that `_vector_texts` does not write."""
    return pl.any_horizontal((pl.col(name).list.len().fill_null(0) > 0) & text.is_null() for name, text in zip(("ad", "gl", "gp"), _vector_texts().values()))


def _has_haplink() -> pl.Expr:
    """True on a row with a slot phased by a CGI hapLink, which VCF has no field for: a hapLink names a
    molecule, not a GT slot, so it is no PS, and `|` without its set would read back as the
    chromosome's implicit one. Such a slot is written unphased."""
    return pl.col("phase_set_kinds").list.contains(PhaseSetKind.CGI_HAPLINK.value).fill_null(False)


def _phase(slot: int) -> pl.Expr:
    """The phase written for GT slot `slot`: `phased`, null where the slot is phased by a hapLink."""
    kind = pl.col("phase_set_kinds").list.get(slot, null_on_oob=True).cast(pl.String)
    phased = pl.col("phased").list.get(slot, null_on_oob=True)
    return pl.when((kind == PhaseSetKind.CGI_HAPLINK.value).fill_null(False)).then(None).otherwise(phased)


def _has_psl() -> pl.Expr:
    """True on a row with a slot in a PSL phase set."""
    return pl.col("phase_set_kinds").list.contains("psl").fill_null(False)


def _ps_text() -> pl.Expr:
    """PS: the row's PS-kind phase set, as an integer. Null where there is none or the row has a PSL
    set (VCF 4.5: a genotype has PS or PSL, never both; its implicit-set slots are PSL's `.`), or a
    CGI hapLink (`_has_haplink`)."""
    value = pl.col("phase_sets").list.drop_nulls().list.first()
    return pl.when(_has_psl() | _has_haplink()).then(None).otherwise(value.cast(pl.Int64, strict=False)).cast(pl.String)


def _psl_texts(ploidy: int) -> dict[str, pl.Expr]:
    """PSL, PSO and PSQ (`Number=P`, one value per GT allele) on a row with a PSL set: the set name on
    each of its slots and `.` elsewhere (unphased, or the implicit set); PSO and PSQ where the row
    holds any, `.` per slot without one. Null on every other row."""
    names = []
    for slot in range(ploidy):
        kind = pl.col("phase_set_kinds").list.get(slot, null_on_oob=True).cast(pl.String)
        name = pl.col("phase_sets").list.get(slot, null_on_oob=True)
        names.append(pl.when(pl.col("gt").list.len() > slot).then(pl.when(kind == "psl").then(name).otherwise(pl.lit("."))))
    return {
        "PSL": pl.when(_has_psl()).then(pl.concat_str(names, separator=",", ignore_nulls=True)),
        "PSO": pl.when(_has_psl()).then(_list_text("phase_set_ordinals")),
        "PSQ": pl.when(_has_psl()).then(_list_text("phase_set_qualities")),
    }


def _number_text(value: pl.Expr) -> pl.Expr:
    """A number as text: the shortest form that reads back to the same value, and `0.0` for `-0.0`
    (a PL of 0 becomes a GL of -0.0, which is the same likelihood)."""
    return pl.when(value == 0).then(value.abs()).otherwise(value).cast(pl.String)


def _list_text(name: str) -> pl.Expr:
    """A list column as VCF's comma-separated text, `.` per missing element; null when empty or null."""
    column = pl.col(name)
    text = column.list.eval(_number_text(pl.element()).fill_null(".")).list.join(",")
    return pl.when(column.list.len() > 0).then(text).otherwise(None)


def _gt_text(ploidy: int, v45: bool = False) -> pl.Expr:
    """GT from `gt` and `phased`: `.` per uncalled haplotype, `|` before a phased one, else `/`.

    Under VCF 4.5 the first haplotype's phase is its own: a leading `|` or `/` is written where
    `phased[0]` is known and differs from the implicit one (`/` if any later slot is `/`, else `|`),
    and none where it agrees or is unknown. VCF 4.3 has no leading indicator. A slot phased by a CGI
    hapLink is written unphased (`_phase`)."""
    gt = pl.col("gt")
    parts = [gt.list.get(0, null_on_oob=True).cast(pl.String).fill_null(".")]
    later_phased = []
    for slot in range(1, ploidy):
        phased = _phase(slot).fill_null(False)
        separator = pl.when(phased).then(pl.lit("|")).otherwise(pl.lit("/"))
        allele = gt.list.get(slot, null_on_oob=True).cast(pl.String).fill_null(".")
        parts.append(pl.when(gt.list.len() > slot).then(pl.concat_str(separator, allele)))
        later_phased.append(pl.when(gt.list.len() > slot).then(phased).otherwise(pl.lit(True)))
    if v45:
        implicit = pl.all_horizontal(later_phased) if later_phased else pl.lit(True)
        first = _phase(0)
        lead = pl.when(first.is_not_null() & (first != implicit)).then(pl.when(first).then(pl.lit("|")).otherwise(pl.lit("/")))
        parts.insert(0, lead)
    return pl.when(gt.list.len() > 0).then(pl.concat_str(parts, ignore_nulls=True))


def _hq_writable() -> pl.Expr:
    """True where `hq` holds a score and fits HQ's reserved `Number=2`: one value per GT allele, for
    one or two alleles."""
    hq = pl.col("hq")
    return (
        hq.list.drop_nulls().list.len().fill_null(0).gt(0) & (hq.list.len() == pl.col("gt").list.len()) & hq.list.len().is_between(1, 2)
    ).fill_null(False)


def _hq_text() -> pl.Expr:
    """HQ: `hq` with `.` per unscored allele, and a haploid row's second value written missing (`51,.`),
    as `Number=2` asks and as CGI's vcfBeta writes it; the loader reads it back as the one value."""
    text = pl.when(pl.col("hq").list.len() == 1).then(pl.concat_str(_list_text("hq"), pl.lit(",."))).otherwise(_list_text("hq"))
    return pl.when(_hq_writable()).then(text)


def _format_values(ploidy: int, v45: bool = False) -> dict[str, pl.Expr]:
    """Each FORMAT key's text per row, null where the row has no value for it."""
    vectors = _vector_texts()
    return {
        "GT": _gt_text(ploidy, v45),
        "GQ": pl.col("gq").cast(pl.String),
        "HQ": _hq_text(),
        "DP": pl.col("dp").cast(pl.String),
        "MIN_DP": pl.lit(None, dtype=pl.String),
        "AD": vectors["AD"],
        "GL": vectors["GL"],
        "GP": vectors["GP"],
        "DS": _number_text(pl.col("dosage")),
        "FT": pl.when(pl.col("sample_filters").list.len() > 0).then(pl.col("sample_filters").list.join(";")),
        "PS": _ps_text(),
        **_psl_texts(ploidy),
        "CN": pl.when(_whole(pl.col("copy_number"), v45)).then(_copy_number_text(pl.col("copy_number"), v45)),
    }


def _scan(calls: pl.LazyFrame) -> dict:
    """One pass for the header and the warnings: which keys occur, the filters, the contigs, the counts."""
    first = (
        calls.select(
            pl.col("gt").list.len().max().alias("ploidy"),
            _has_psl().any().alias("v45"),
            pl.col("alts").list.eval(_bracketed(pl.element())).list.any().any().alias("brackets"),
        )
        .collect()
        .row(0, named=True)
    )
    ploidy, v45 = first["ploidy"] or 1, bool(first["v45"])
    values = _format_values(ploidy, v45)
    ref_span_end = pl.col("pos").cast(pl.Int64) + _written_ref().str.len_chars().cast(pl.Int64) - 1
    row = (
        calls.select(
            *[(pl.col("_unwritable") == reason).sum().alias(f"n_{reason}") for reason in _UNWRITABLE_REASONS],
            *[text.is_not_null().any().alias(f"has_{key}") for key, text in values.items()],
            *[text.is_not_null().any().alias(f"has_info_{key}") for key, text in _sv_info_values(v45).items()],
            (_vectors_dropped() & pl.col("_unwritable").is_null()).sum().alias("n_vectors_dropped"),
            *[
                (pl.col("hq").list.drop_nulls().list.len().fill_null(0).gt(0) & ~_hq_writable() & pl.col("_unwritable").is_null() & fits)
                .sum()
                .alias(name)
                for name, fits in (
                    ("n_hq_polyploid", (pl.col("hq").list.len() == pl.col("gt").list.len()).fill_null(False)),
                    ("n_hq_unfit", (pl.col("hq").list.len() != pl.col("gt").list.len()).fill_null(True)),
                )
            ],
            (pl.col("phase_sets").list.drop_nulls().list.len().fill_null(0).gt(0) & _ps_text().is_null() & ~_has_psl() & ~_has_haplink())
            .sum()
            .alias("n_ps_dropped"),
            _has_haplink().sum().alias("n_haplink_unwritten"),
            (
                _phase(0).is_not_null()
                & (pl.col("phase_set_kinds").list.get(0, null_on_oob=True).cast(pl.String) != "psl").fill_null(True)
            )
            .sum()
            .alias("n_first_phase_unread"),
            (
                (pl.col("copy_number").is_not_null() & ~_whole(pl.col("copy_number"), v45).fill_null(True))
                | (pl.col("alt_copy_numbers").list.len().fill_null(0).gt(0) & ~_whole_list("alt_copy_numbers", v45).fill_null(True))
            )
            .sum()
            .alias("n_cn_fractional"),
            ((_svlen_count() > 0) & _svlen_stated().is_null() & ~_svlen_writable() & pl.col("_unwritable").is_null()).sum().alias("n_svlen_withheld"),
            (_svlen_partial() & pl.col("_unwritable").is_null()).sum().alias("n_svlen_partial"),
            (pl.lit(not v45) & _has_claim() & pl.col("_unwritable").is_null()).sum().alias("n_sv_claim_unwritten"),
            pl.col("split_signal").is_not_null().sum().alias("n_split"),
            _derived().sum().alias("n_derived"),
            (pl.col("evidence_basis").cast(pl.String) == EvidenceBasis.INFERRED_FROM_SILENCE.value).fill_null(False).sum().alias("n_silence"),
            (pl.col("end_pos").cast(pl.Int64) != ref_span_end).fill_null(False).any().alias("has_END"),
            pl.concat_list(pl.col("filters").fill_null(_NO_STRINGS), pl.col("sample_filters").fill_null(_NO_STRINGS))
            .explode(empty_as_null=False)
            .drop_nulls()
            .unique()
            .sort()
            .implode()
            .alias("filters"),
            pl.col("chrom").unique().sort().implode().alias("chroms"),
        )
        .collect()
        .row(0, named=True)
    )
    row["ploidy"] = ploidy
    row["v45"] = v45
    row["mate_chroms"] = _mate_chroms(calls) if first["brackets"] else []
    return row


def _derived() -> pl.Expr:
    """A row `liftover` derived rather than a caller recorded (`evidence_basis` in `DERIVED_EVIDENCE`, RM355): the
    values `load` reads back from `EVIDENCE_INFO_KEY`."""
    return derived_evidence()


def _bracketed(alt: pl.Expr) -> pl.Expr:
    """True on an ALT holding a bracket: a breakend, or brackets that are none of its forms."""
    return alt.str.contains("[", literal=True) | alt.str.contains("]", literal=True)


def _mate_chroms(calls: pl.LazyFrame) -> list[tuple[str, str]]:
    """Each (canonical contig, spelling) the written rows' breakend ALTs name as mates, the canonical
    as `breakend_parts` reads it and the spelling as the ALT wrote it (`source` writes a contig the
    facet does not know by it). A row left out as unwritable (`_unwritable`) declares nothing, and a
    mate on a contig of the assembly file (`<ctg1>`, `breakends.assembly_mate`) is no reference
    contig and gets no `##contig` line. A pass of its own over the bracketed ALTs alone, run only
    when `_scan`'s first pass found one (on 4.8 million rows without a breakend, the bracket search
    0.1 s, this pass 0.2 s; the regex read inside each row's list, 1.9 s). Not an expression in
    `_scan`'s one select: over `alts` exploded there, polars 1.44's common-subexpression pass mixes
    the exploded length with the rows' and raises a ShapeError."""
    alts = (
        calls.filter(pl.col("_unwritable").is_null())
        .select(pl.col("alts").explode(empty_as_null=False).alias("_alt"))
        .filter(_bracketed(pl.col("_alt")))
        .filter(~assembly_mate(pl.col("_alt")).fill_null(False))
    )
    # `_mate_chrom` is null on an ALT that is none of the four forms, so `drop_nulls` keeps the mates.
    _, canonical, _ = breakend_parts(pl.col("_alt"))
    found = (
        alts.select(canonical, mate_contig(pl.col("_alt")).alias("_spelled"))
        .drop_nulls()
        .unique()
        .sort("_mate_chrom", "_spelled")
        .collect()
    )
    return list(found.iter_rows())


def named_codes_warning(names: "_Names") -> list[str]:
    """The writer's warning for contigs written by name where the source numbered them with PLINK's codes."""
    if not names.named_codes:
        return []
    return [
        f"{len(names.named_codes)} contig(s) the source numbered with PLINK's codes written by name ({', '.join(names.named_codes)}): "
        "a VCF's numbered contig is a genome's own, so a code written here would not read back as the contig it numbers"
    ]


@dataclass(frozen=True)
class _Names:
    """Canonical `chrom` → written name, and the `##contig` lines in the rows' order."""

    mapping: dict[str, str]
    contigs: list[dict]
    named_codes: tuple[str, ...] = ()
    """Under `source`, the contigs the source numbered with PLINK's codes and that are written by name instead
    (`_contig_names`), as `code→name`, for the writer's warning."""


def _contig_names(style: ContigNames, facet: dict, chroms: list[str], mates: list[tuple[str, str]] | None = None) -> _Names:
    """The written name of every contig in the rows, in the facet's `##contig` lines and among the
    breakend mates (`mates`: each canonical contig with a spelling an ALT gave it, `_mate_chroms`).

    Under `source`, a contig is written as the facet spells it (`contig_map`, then `header_contigs`),
    the one spelling its CHROM column uses, even where an ALT spelled it another way: the file stays
    consistent with its own CHROM column. A contig only ALTs name keeps the ALTs' spelling, not its
    canonical name. A contig spelled two ways (two CHROM or header spellings, or two ALT spellings
    of a contig only ALTs name) is refused: which one the source meant cannot be told.

    A contig the source numbered with PLINK's codes (an array export's `23`, read as X; RM364) is written by
    its name under `source` too (by its `chr` name, `chrX`, where the source prefixed it, `chr23`; RM376): a VCF's `23` is a genome's 23rd contig, so just-vcf's own load, and any other
    reader, would take a `23` written here as no X, and the facet would come back on another contig. Only the
    spelling is lost; `named_codes` lists them for the writer's warning.

    A header contig is read as the facet read its rows (`schema.header_chrom`): a PLINK VCF's `##contig=<ID=23>`
    is the X its rows are on, one contig, not a second one beside it."""
    named: list[str] = []
    if style is ContigNames.SOURCE:
        # `contig_map` holds the contigs that have rows; a `##contig` with none is spelled by the header.
        by_chrom: dict[str, set[str]] = {}
        for entry in facet["contig_map"] or []:
            by_chrom.setdefault(entry["chrom"], set()).add(entry["source"])
        for contig in facet["header_contigs"] or []:
            by_chrom.setdefault(header_chrom(contig["name"], facet["contig_map"]), set()).add(contig["name"])
        # Only after the facet's own spellings, so an ALT's never competes with CHROM's.
        by_alt: dict[str, set[str]] = {}
        for chrom, spelled in mates or []:
            if chrom not in by_chrom:
                by_alt.setdefault(chrom, set()).add(spelled)
        by_chrom.update(by_alt)
        clashes = sorted(chrom for chrom, sources in by_chrom.items() if len(sources) > 1)
        if clashes:
            raise ValueError(f"the source spelled {', '.join(clashes)} more than one way; its spelling cannot be restored")
        source = {chrom: sources.pop() for chrom, sources in by_chrom.items()}
        for chrom, spelled in sorted(source.items()):
            if PLINK_CODE_NAMES.get(spelled, PLINK_CHR_NAMES.get(spelled)) == chrom:
                # `chr23` (`--output-chr chr26`) and `chrXY` (`chrM`) by the file's own prefixed spelling where every
                # reader takes one (`chrX`), else the stored name; a bare code by the stored name (RM376 item 2).
                source[chrom] = _CHR_NAMES.get(chrom, chrom) if spelled.startswith("chr") else chrom
                named.append(f"{spelled}→{source[chrom]}")

    def written(chrom: str) -> str:
        if style is ContigNames.CHR:
            return _CHR_NAMES.get(chrom, chrom)
        if style is ContigNames.SOURCE:
            return source.get(chrom, chrom)
        return chrom

    declared: dict[str, dict] = {}
    for contig in facet["header_contigs"] or []:
        chrom = header_chrom(contig["name"], facet["contig_map"])
        declared.setdefault(chrom, {"length": contig["length"], "md5": contig["md5"]})
    for chrom in chroms:
        declared.setdefault(chrom, {"length": None, "md5": None})
    ordered = sorted(declared, key=lambda chrom: (CONTIG_RANK.get(chrom, len(CONTIG_RANK)), chrom))
    # Two canonical names can be written as one: a lifted row's contig under the chain's name and its
    # mate's under the target FASTA's (`chrUn_KI270742v1` and `KI270742.1`), both `KI270742.1` under
    # `source`. That is one contig, so it gets one `##contig` line, its first stated length and md5.
    contigs: dict[str, dict] = {}
    for chrom in ordered:
        line = contigs.setdefault(written(chrom), {"name": written(chrom), "length": None, "md5": None})
        for key in ("length", "md5"):
            if line[key] is None:
                line[key] = declared[chrom][key]
    return _Names(mapping={chrom: written(chrom) for chrom in ordered}, contigs=list(contigs.values()), named_codes=tuple(named))


def _header(
    facet: dict,
    sample: str,
    names: _Names,
    declared: list[str],
    stats: dict,
    alt_lines: list[str],
    extra: list[ExtraDeclaration],
    reference: str | None = None,
) -> str:
    lines = [
        f"##fileformat={VCF_VERSION_PSL if stats['v45'] else VCF_VERSION}",
        f"##source=just-vcf {version('just-vcf')}",
        f"##just_vcf_schema_version={SCHEMA_VERSION}",
        f"##just_vcf_facet_id={facet['facet_id']}",
    ]
    for key in ("source_sha256", "format_id", "derived_from", "relation", "assembly_label"):
        if facet[key] is not None:
            lines.append(f"##just_vcf_{key}={facet[key]}")
    if reference:
        # The facet's `reference`, a base name or `<file>` (`source`), so a load reads the same edition (RM342).
        lines.append(f"##reference={reference}")
    filters = stats["filters"] or []
    lines.append('##FILTER=<ID=PASS,Description="All filters passed">')
    lines += [
        f'##FILTER=<ID={name},Description="Carried from the source; its description was not kept">'
        for name in filters
        if name != "PASS"
    ]
    if stats["has_END"]:
        lines.append('##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the record">')
    for key, (number, kind, description) in _SV_INFO.items():
        number, kind = INFO_KEYS[key] if stats["v45"] and key in INFO_KEYS else (number, kind)
        if stats[f"has_info_{key}"]:
            lines.append(f'##INFO=<ID={key},Number={number},Type={kind},Description="{description}">')
    if stats["n_split"]:
        lines.append(
            f'##INFO=<ID={SPLIT_INFO_KEY},Number=1,Type=String,Description="This row looks like one record of a '
            'multi-allelic site written one row per ALT (just-vcf RM270): a 0 in GT may mean another ALT, not REF">'
        )
    if stats["n_derived"]:
        lines.append(
            f'##INFO=<ID={EVIDENCE_INFO_KEY},Number=1,Type=String,Description="Where the row\'s evidence came from when not the '
            'caller\'s own record (just-vcf RM355, RM367): ref_block, a variant liftover derived from a reference block or 0/0 record '
            'where the target assembly has another base; inferred_from_silence, the same from a whole-genome VCF\'s silence there; '
            'no caller called it a variant">'
        )
    lines += [_extra_line(declaration) for declaration in extra if declaration.namespace == "INFO"]
    for key in declared:
        number, kind = FORMAT_KEYS[key]
        kind = kind if stats["v45"] else V43_RESERVED_TYPES.get(f"FORMAT/{key}", kind)
        lines.append(f'##FORMAT=<ID={key},Number={number},Type={kind},Description="{_FORMAT_DESCRIPTIONS[key]}">')
    lines += [_extra_line(declaration) for declaration in extra if declaration.namespace == "FORMAT"]
    lines += alt_lines
    for contig in names.contigs:
        attrs = f"ID={contig['name']}"
        if contig["length"] is not None:
            attrs += f",length={contig['length']}"
        if contig["md5"]:
            attrs += f",md5={contig['md5']}"
        lines.append(f"##contig=<{attrs}>")
    lines.append("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", sample]))
    return "\n".join(lines) + "\n"


def _line(mapping: dict[str, str], ploidy: int, v45: bool = False, mates: bool = False, extra: list[ExtraDeclaration] = ()) -> pl.Expr:
    """One VCF data line per row. With `mates`, each breakend ALT's mate contig is written through
    `mapping`, as CHROM is (F30); without, no ALT names one and the ALTs are written as held. `extra`'s
    fields are written after the writer's own keys, INFO and FORMAT alike (`extra_written`)."""
    ref = _written_ref()
    alts = pl.col("alts").list.eval(mate_renamed(pl.element(), mapping)) if mates else pl.col("alts")
    ref_span_end = pl.col("pos").cast(pl.Int64) + ref.str.len_chars().cast(pl.Int64) - 1
    end = pl.when(pl.col("end_pos").cast(pl.Int64) != ref_span_end).then(pl.concat_str(pl.lit("END="), pl.col("end_pos").cast(pl.String)))
    split = pl.when(pl.col("split_signal").is_not_null()).then(
        pl.concat_str(pl.lit(f"{SPLIT_INFO_KEY}="), pl.col("split_signal").cast(pl.String))
    )
    derived = pl.when(_derived()).then(pl.concat_str(pl.lit(f"{EVIDENCE_INFO_KEY}="), pl.col("evidence_basis").cast(pl.String)))
    kept_info = [_extra_info(declaration) for declaration in extra if declaration.namespace == "INFO"]
    info = pl.concat_str([end, *_sv_info_values(v45).values(), split, derived, *kept_info], separator=";", ignore_nulls=True)
    kept_format = {declaration.key: extra_text(declaration) for declaration in extra if declaration.namespace == "FORMAT"}
    values = {**_format_values(ploidy, v45), **kept_format}
    keys = pl.concat_str([pl.when(text.is_not_null()).then(pl.lit(key)) for key, text in values.items()], separator=":", ignore_nulls=True)
    sample = pl.concat_str(list(values.values()), separator=":", ignore_nulls=True)
    # A row with no FORMAT value at all still needs both columns: GT, uncalled.
    nothing = keys == ""
    return pl.concat_str(
        [
            pl.col("chrom").replace(mapping),
            pl.col("pos").cast(pl.String),
            pl.when(pl.col("ids").list.len() > 0).then(pl.col("ids").list.join(";")).otherwise(pl.lit(".")),
            ref,
            pl.when(alts.list.len() > 0).then(alts.list.join(",")).otherwise(pl.lit(".")),
            _number_text(pl.col("qual")).fill_null("."),
            pl.when(pl.col("filters").list.len() > 0).then(pl.col("filters").list.join(";")).otherwise(pl.lit(".")),
            pl.when(info == "").then(pl.lit(".")).otherwise(info),
            pl.when(nothing).then(pl.lit("GT")).otherwise(keys),
            pl.when(nothing).then(pl.lit(".")).otherwise(sample),
        ],
        separator="\t",
    )


_PERCENT = (("%", "%25"), (";", "%3B"), ("=", "%3D"), (",", "%2C"), (":", "%3A"), ("\t", "%09"), ("\n", "%0A"), ("\r", "%0D"))
"""The characters VCF 4.3 gives a meaning inside INFO and FORMAT (§1.2), percent-encoded in a kept text
value, `%` first; polars-bio decodes each on reading back."""


def extra_written(
    frame_schema: pl.Schema, declarations: tuple[ExtraDeclaration, ...], v45: bool, writer: str
) -> tuple[list[ExtraDeclaration], list[str]]:
    """The declarations of the `extra` fields a writer writes, in `extra`'s order, and one warning per
    reason a field is left out, naming the fields (never a value): it has no declaration
    (`Loaded.extra_declarations`), or one that does not read as the field's type (a struct widened
    across files, a frame built by hand), so nothing faithful can be written for it; its key is one
    VCF 4.3 does not allow (a 4.2 file's), or the written version (4.3, or 4.5 with a PSL phase set)
    reserves it with another Type, which polars-bio refuses on reading the file back; it is a key the
    writer writes itself (`_WRITTEN_KEYS`: FORMAT DP, INFO CN), whose value and header line would
    otherwise be written twice, which a load cannot give (`keep_fields` refuses a carried key) but a
    hand-built `Loaded` can; or it is a FORMAT Flag, which VCF does not allow. A guessed declaration
    would read back as the file's own."""
    if EXTRA not in frame_schema:
        return [], []
    by_name = {declaration.name: declaration for declaration in declarations}
    described = extra_declared(frame_schema, declarations)
    version = (4, 5) if v45 else (4, 3)
    reserved = READER_DEFINITIONS[version]
    written: list[ExtraDeclaration] = []
    left_out: dict[str, list[str]] = {}
    for field in frame_schema[EXTRA].fields:
        declaration = described.get(field.name)
        if field.name not in by_name:
            reason = "no declaration (Number, Type, Description)"
        elif declaration is None:
            reason = "a declaration that does not read as the field's type"
        elif not VCF_KEY.match(declaration.key):
            reason = f"a key VCF {version[0]}.{version[1]} does not allow"
        elif declaration.key in _WRITTEN_KEYS[declaration.namespace]:
            reason = "a key the writer writes from the frames' own columns"
        elif reserved.get(f"{declaration.namespace}/{declaration.key}", declaration.type) != declaration.type:
            reason = f"VCF {version[0]}.{version[1]} reserves the key with another Type, which polars-bio refuses"
        elif declaration.namespace == "FORMAT" and declaration.type == "Flag":
            reason = "a FORMAT Flag, which VCF does not allow"
        else:
            written.append(declaration)
            continue
        left_out.setdefault(reason, []).append(field.name)
    warnings = [
        f"{len(names)} kept field(s) in extra (keep_fields) not written by {writer}: {reason}: {', '.join(names)}"
        for reason, names in left_out.items()
    ]
    return written, warnings


def unknown_flags_warning(unknown: dict[str, int], writer: str) -> list[str]:
    """The one warning for the kept Flag values a writer wrote as not set though they are unknown (null:
    `rejoin_split` withholds a Flag its rows disagree on), with the count per field (`unknown`, by field
    name; a field with none is not named). A Flag is set or not: VCF has no missing Flag, and VCF Zarr's
    boolean array no missing value, so neither file can say unknown, and the writer says so here."""
    named = {name: count for name, count in unknown.items() if count}
    if not named:
        return []
    return [
        f"{sum(named.values())} unknown (null) value(s) of kept Flag field(s) in extra (keep_fields) written as not set by "
        f"{writer}, which cannot say a Flag is unknown: " + ", ".join(f"{name} ({count})" for name, count in named.items())
    ]


def _extra_line(declaration: ExtraDeclaration) -> str:
    """The meta line a kept key is written under: its own Number, Type and Description, the Description's
    backslashes and quotes escaped again."""
    description = declaration.description.replace("\\", "\\\\").replace('"', '\\"')
    return f'##{declaration.namespace}=<ID={declaration.key},Number={declaration.number},Type={declaration.type},Description="{description}">'


def _extra_scalar_text(kind: str, value: pl.Expr) -> pl.Expr:
    """One kept value as VCF text: a number as polars writes it (the shortest text that reads back to the
    same value), text percent-encoded (`_PERCENT`), and a text value that is `.` written `%2E`, which
    polars-bio reads back as `.`, where a bare `.` reads back as missing."""
    if kind not in ("String", "Character"):
        return value.cast(pl.String)
    text = value
    for char, code in _PERCENT:
        text = text.str.replace_all(char, code, literal=True)
    return pl.when(text == ".").then(pl.lit("%2E")).otherwise(text)


def extra_text(declaration: ExtraDeclaration) -> pl.Expr:
    """A kept field's value as VCF text, null where the row holds none: a list as its elements joined by
    commas, `.` for a missing element (a list of only missing elements is written so, `.,.`, as the
    source wrote it, and reads back the same), an empty list as no value. A Flag gives its key where it
    is set (`_extra_info`)."""
    value = pl.col(EXTRA).struct.field(declaration.name)
    if isinstance(declaration.dtype, pl.List):
        text = value.list.eval(_extra_scalar_text(declaration.type, pl.element()).fill_null(".")).list.join(",")
        return pl.when(value.list.len() > 0).then(text)
    return _extra_scalar_text(declaration.type, value)


def _extra_info(declaration: ExtraDeclaration) -> pl.Expr:
    """A kept INFO key's entry: `KEY=value`, the bare key for a Flag that is set, null where the record
    held none (a Flag not set, or unknown, which `write_vcf` counts in `unknown_flags_warning`)."""
    if declaration.type == "Flag":
        return pl.when(pl.col(EXTRA).struct.field(declaration.name).fill_null(False)).then(pl.lit(declaration.key))
    text = extra_text(declaration)
    return pl.when(text.is_not_null()).then(pl.concat_str(pl.lit(f"{declaration.key}="), text))


class _OrderCheck:
    """Raises `UnsortedRowsError` when a contig comes back after another, or a position goes down."""

    def __init__(self) -> None:
        self._seen: set[str] = set()
        self._last: tuple[str, int] | None = None

    def check(self, batch: pl.DataFrame) -> None:
        if batch.is_empty():
            return
        chroms = batch["chrom"]
        positions = batch["pos"].cast(pl.Int64)
        starts = (chroms != chroms.shift(1)).fill_null(True)
        if ((positions.diff().fill_null(0) < 0) & ~starts).any():
            raise UnsortedRowsError("positions go down within a contig; write the frames in the order load emits them")
        for index in starts.arg_true().to_list():
            chrom, pos = chroms[index], positions[index]
            if index == 0 and self._last is not None and chrom == self._last[0]:
                if pos < self._last[1]:
                    raise UnsortedRowsError(f"positions go down within contig {chrom}")
                continue
            if chrom in self._seen:
                raise UnsortedRowsError(f"contig {chrom} comes back after another; the rows are not grouped by contig")
            self._seen.add(chrom)
        self._last = (chroms[-1], positions[-1])


def _check_order(rows: pl.LazyFrame) -> None:
    """`UnsortedRowsError` unless `rows` are grouped by contig with positions ascending, read as a stream."""
    order = _OrderCheck()
    for batch in rows.collect_batches():
        order.check(batch)


@dataclass(frozen=True)
class _BlockPlan:
    """What writing the `blocks` frame needs: the reference contigs to read a base from, the ploidy a
    block's GT is written with when its GL does not say, and which FORMAT keys the frame holds."""

    blocks: pl.LazyFrame
    """The blocks, with `_readable` saying whether the base at `pos` can be read."""
    store: ReferenceStore
    contigs: dict[str, Contig]
    ploidy: dict[str, int]
    fallback_ploidy: int
    allele: BlockAllele
    chroms: list[str]
    unreadable: int
    has: dict[str, bool]


def _block_plan(frame: pl.LazyFrame, facet: dict, calls: pl.LazyFrame, reference: "ReferenceStore | Path | str | None", allele: BlockAllele) -> _BlockPlan:
    """Check that each block's REF base can be read, contig by contig, before anything is written."""
    digest = facet["ref_seqcol_digest"]
    if digest is None:
        raise ValueError(
            f"facet {facet['facet_id']}: REF has not been read; a block's REF base comes from the facet's assembly, "
            "so run resolve_ref first, then write_vcf(blocks=True, reference=…)"
        )
    store, _ = _store_for(reference)
    if digest not in store.collections():
        raise ReferenceMismatchError(
            f"facet {facet['facet_id']}: the reference store does not hold collection {digest}, which REF was read "
            "from; pass reference= with the store resolve_ref read"
        )
    # A contig the collection names once, whose length the facet stated the same or not at all: the
    # check resolve_ref made for the calls' contigs, made again for contigs only blocks use.
    stated: dict[str, set[int]] = {}
    for entry in facet["header_contigs"] or []:
        if entry["length"] is not None:
            stated.setdefault(header_chrom(entry["name"], facet["contig_map"]), set()).add(entry["length"])
    contigs = {
        chrom: found[0]
        for chrom, found in store.contigs_by_chrom(digest).items()
        if len(found) == 1 and stated.get(chrom, {found[0].length}) == {found[0].length}
    }
    lengths = {chrom: contig.length for chrom, contig in contigs.items()}
    readable = pl.col("pos").cast(pl.Int64) <= pl.col("chrom").replace_strict(lengths, default=0, return_dtype=pl.Int64)
    blocks = frame.with_columns(readable.alias("_readable"))
    summary = (
        blocks.select(
            (~pl.col("_readable")).sum().alias("unreadable"),
            pl.col("gq").is_not_null().any().alias("GQ"),
            pl.col("dp_min").is_not_null().any().alias("MIN_DP"),
            (pl.col("gl").list.len() > 0).any().alias("GL"),
            pl.col("chrom").unique().sort().implode().alias("chroms"),
        )
        .collect()
        .row(0, named=True)
    )
    # The contigs a block's base is read from, checked intact before a line is written (RM375).
    store.require_intact({chrom: contigs[chrom] for chrom in summary["chroms"] or [] if chrom in contigs}, f"facet {facet['facet_id']}")
    per_contig = calls.group_by("chrom").agg(pl.col("gt").list.len().max().alias("ploidy")).drop_nulls().collect()
    ploidy = dict(per_contig.iter_rows())
    return _BlockPlan(
        blocks=blocks,
        store=store,
        contigs=contigs,
        ploidy=ploidy,
        fallback_ploidy=max(ploidy.values(), default=2),
        allele=allele,
        chroms=summary["chroms"] or [],
        unreadable=summary["unreadable"] or 0,
        has={"GT": True, "GQ": bool(summary["GQ"]), "MIN_DP": bool(summary["MIN_DP"]), "GL": bool(summary["GL"])},
    )


def _interleaved(lines: pl.LazyFrame, plan: _BlockPlan, mapping: dict[str, str]) -> Iterator[pl.DataFrame]:
    """One contig at a time, in the header's order: its call lines and its block lines merged by
    position, calls first where both start at one position. One contig is held in memory at a time."""
    for chrom in mapping:
        calls = lines.filter(pl.col("chrom") == chrom).collect()
        blocks = _block_lines(plan, chrom, mapping)
        if calls.is_empty() and blocks.is_empty():
            continue
        merged = pl.concat([calls.with_columns(pl.lit(0).alias("_source")), blocks.with_columns(pl.lit(1).alias("_source"))], how="vertical")
        yield merged.sort("pos", "_source", maintain_order=True).drop("_source")


_LINE_SCHEMA = {"line": pl.String, "chrom": pl.String, "pos": pl.UInt32, "_ix_name": pl.String, "_ix_beg": pl.Int64, "_ix_end": pl.Int64}


def _block_lines(plan: _BlockPlan, chrom: str, mapping: dict[str, str]) -> pl.DataFrame:
    """One contig's writable blocks as VCF lines, with the REF base read at each block's start."""
    rows = plan.blocks.filter((pl.col("chrom") == chrom) & pl.col("_readable")).collect()
    if rows.is_empty():
        return pl.DataFrame(schema=_LINE_SCHEMA)
    starts = rows["pos"].unique().sort()
    # `pos` is 1-based; the store takes 0-based half-open ranges (charter 13).
    bases = plan.store.fetch(plan.contigs[chrom], [(pos - 1, pos) for pos in starts.to_list()])
    table = pl.DataFrame({"pos": starts, "_ref": [base.upper() for base in bases]})
    rows = rows.join(table, on="pos", how="left", maintain_order="left")
    # A `ref` block asserts reference, a `no_call` block nothing. Its ploidy is the one its GT was written with
    # (`ploidy`, 0.0.29), else its own GL's (k + 1 genotypes over [REF, <*>] for ploidy k), else the contig's calls'.
    ploidy = (
        pl.when(pl.col("ploidy").is_not_null())
        .then(pl.col("ploidy").cast(pl.Int64))
        .when(pl.col("gl").list.len() > 1)
        .then(pl.col("gl").list.len().cast(pl.Int64) - 1)
        .otherwise(pl.lit(plan.ploidy.get(chrom, plan.fallback_ploidy), dtype=pl.Int64))
    )
    allele = pl.when(pl.col("kind") == BlockKind.REF.value).then(pl.lit("0")).otherwise(pl.lit("."))
    gt = pl.concat_str(allele, pl.concat_str(pl.lit("/"), allele).repeat_by(ploidy - 1).list.join(""))
    values = {
        "GT": gt,
        "GQ": pl.col("gq").cast(pl.String),
        "MIN_DP": pl.col("dp_min").cast(pl.String),
        "GL": _list_text("gl"),
    }
    keys = pl.concat_str([pl.when(text.is_not_null()).then(pl.lit(key)) for key, text in values.items()], separator=":", ignore_nulls=True)
    sample = pl.concat_str(list(values.values()), separator=":", ignore_nulls=True)
    name = pl.col("chrom").replace(mapping)
    return rows.select(
        pl.concat_str(
            [
                name,
                pl.col("pos").cast(pl.String),
                pl.lit("."),
                pl.col("_ref"),
                pl.lit(plan.allele.value),
                pl.lit("."),
                pl.lit("."),
                pl.concat_str(pl.lit("END="), pl.col("end_pos").cast(pl.String)),
                keys,
                sample,
            ],
            separator="\t",
        ).alias("line"),
        "chrom",
        "pos",
        name.alias("_ix_name"),
        (pl.col("pos").cast(pl.Int64) - 1).alias("_ix_beg"),
        pl.col("end_pos").cast(pl.Int64).alias("_ix_end"),
    )
