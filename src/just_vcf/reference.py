"""REF read from the reference sequence (RM3, charter invariant 10).

`resolve_ref(loaded, reference)` reads each call's REF from the facet's assembly sequence, held in a
gtars `RefgetStore`, and returns the same facet with the slots SCHEMA.md leaves open until then filled:

- a VCF row (it has `source_ref`): `ref` is the reference's bases over the same span, and `ref_check`
  says whether the source agreed (`match`, `mismatch`), or stated no base to compare (`unstated`: a
  source REF made only of `N` over bases the reference reads, as a copy-number caller writes it, F23).
  `source_ref` is never touched;
- an array row (no `source_ref`, single-base alleles): `ref` is the reference base, `alts` are the
  observed alleles other than REF, sorted, and `gt` indexes `[ref] + alts`. REF is never taken from
  the genotype; the genotype only decides which of its alleles are not REF;
- a Living DNA row whose genotype is two allele sequences written back to back (`CCA`, F4): split
  where exactly one split fits the reference (`_split_concatenated`), and given REF and ALT only where
  the two alleles say which of them is the reference;
- an insertion point (an empty `source_ref`: CGI's native files, a CASAVA indel table; a Genos row of
  zero length): the anchor base VCF writes, the reference base at `pos` (the base after, at a contig's
  start), is `ref` and is written into every allele (`_anchor_points`); a point that calls no inserted
  allele (every called haplotype the empty allele: "no insertion here") is left unread;
- a Genos row (`SPANNED_GENOTYPES`): REF over the span the row states, whatever its length, and its
  alleles derived against it as an array row's are.

Before any base is read the reference has to be shown to be the facet's assembly, contig by contig
(`ContigCheck`). A facet that stated contig lengths (VCF `##contig`) is checked by length and md5;
one that did not (arrays) by its assembly label against the label the reference's own lengths give.
An array that states no label either has one inferred from its rows against each collection first
(F9, `just_vcf.assembly.infer_assembly_from_rows`), or is refused with the scores.
An autosome of another length or md5 means another assembly, and the whole facet is refused
(`ReferenceMismatchError`). Any other contig that cannot be shown to match is left unresolved, with
its rows counted in the warnings: X, Y and MT among them, where assemblies of one build legitimately
differ (F20). Nothing falls back to an unchecked read.

Nor to an unchecked sequence (RM374): before a base is read, each contig the facet's rows are read from is
read back whole and must hash to the sha512t24u and md5 the store recorded when it wrote it
(`ReferenceStore.check_intact`). A store on a failing disk once returned GRCh37 chr7 with 11,455 letters
that are no base while its records still read correct; a contig that fails refuses the facet
(`DamagedReferenceError`). `ReferenceStore.verify` reads a whole store back the same way. Every other reader of the
store checks the same way before it reads (RM375, `ReferenceStore.require_intact`, and `fetch` itself), and a result a
step keeps is keyed by where the bytes it read are now (`ReferenceStore.read_key`), so a store repaired under the same
collection digest never finds what its damaged state computed.

Coordinates: `pos` is 1-based; the store takes 0-based half-open ranges. `_span` is the one place
that converts between them (charter 13).
"""

import base64
import hashlib
import json
import logging
import os
from collections import Counter
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from datetime import datetime, timezone
from enum import Enum
from pathlib import Path

import polars as pl
from gtars.refget import RefgetStore
from pydantic import BaseModel, ConfigDict, ValidationError

from just_vcf.assembly import RowsInference, infer_assembly_from_rows, sample_snv_rows
from just_vcf import cache, callset, masked
from just_vcf.contig_names import scaffold_names
from just_vcf.loading import SPILL_ROW_GROUP, Loaded, cache_dir, canonical_batches
from just_vcf.loaders.vcf import FORMATS as VCF_FORMATS
from just_vcf.probes import (
    IdGate,
    IdOrientation,
    IndelSite,
    Manifest,
    Orientation,
    catalog_digest,
    id_calibration,
    id_orientation,
    indel_catalog,
    locate_indel,
    orientation_digest,
    place_indel,
    snv_catalog,
    window_for,
)
from just_vcf.schema import (
    CALLS,
    CONTIG_RANK,
    EMPTY_ALLELE,
    FACETS,
    SCHEMA_VERSION,
    AssemblyLabelBasis,
    RefCheck,
    StrandCheck,
    array_row,
    calls_columns,
    calls_schema,
    canonical_chrom,
    canonical_order,
    empty,
    extra_lists_withheld,
    header_chrom,
)
from just_vcf.strand import COMPLEMENT, StrandResult, check_strand, withheld_reason

logger = logging.getLogger(__name__)

RESOLVE_VERSION = 15
"""Part of the spill key: bumped whenever the rule changes what `resolve_ref` writes (10: an insertion
point's anchor base, and REF over a Genos row's stated span; 11: a point whose every called haplotype is
the empty allele is left unread, not anchored as a hom-ref call at the base before it; 12: the row sample
the build inference and the strand check score leaves out rows not over one base, a Genos insertion site
among them, so a facet's inferred label and `strand_check`, and the rows a mixed strand withholds, can
change; the strand is not in the spill key; 13: a source REF made only of `N` over bases the reference
reads is `ref_check = unstated`, not `mismatch`, F23; 14: 23andMe v3 and v4 read their `I`/`D` codes per
probe, by the orientation table learned from whole genomes, a `flipped` probe's codes swapped, RM281; 15: a
facet whose `variant_classes` load left null, a genotype table, has them counted from the rows read, RM301:
the rows are as 14 wrote them, but the facet is not, and a store tells the two apart by this version).

Not bumped for RM364's reading of the stated lengths through `schema.header_chrom` (RM368): `_plan` checks only the
contigs a facet has rows on, and for every one of those the new reading and the old (the `contig_map`'s name, else
`canonical_chrom` without codes) give one contig, since a header contig with rows is in the map. They differ only
for a header contig named by a code with no row under that name while the contig it numbers has rows under another
(a `##contig=<ID=23>` beside rows on `X`), which no PLINK file writes; `tests/test_contig_codes.py` pins it. A load
RM364 changed (a PLINK VCF's rows now on X) is another input, whose rows already key another spill."""

RESOLVE_LAYOUT = 2
"""How a resolve spill's files hold the rows, a key in its manifest and in its generation's key: 1 is the
rows in canonical order in parts of whole contigs, grouped up to `loading.SPILL_PART_ROWS` rows
(`loading.canonical_batches`), so contigs with a few rows share a file (F24). A spill without the key
held one file per contig with rows (943 for a decoy-heavy GRCh38 Manta file). Its generation key lacks
the key, so no run of this version finds it, and the sweep retires such an entry once it is unused past
the grace period. Not a `RESOLVE_VERSION` bump: the rows are the same, and that version is written into
`facets.resolve_version`. Not `cache.SPILL_LAYOUT` either, which every other step's spill carries too.

2 since RM377: the same files, the generation keyed by the store's files too (`ReferenceStore.read_key`, RM375). A
generation of layout 1 was keyed without them, so no run since RM375 finds it; the bump lets the sweep retire an
entry no run has used since, once unused past the grace period. An entry a run of layout 2 wrote into keeps its
layout-1 generations beside the new one until `clear_cache` (the sweep retires entries, not generations)."""

CONCATENATED_ALLELES: frozenset[str] = frozenset({"living_dna"})
"""Formats whose multi-letter genotype text is the two allele sequences written back to back, as the
vendor states it ("both allele sequences concatenated"). Only these are split against the reference:
another format's long genotype text may mean something else."""

SPANNED_GENOTYPES: frozenset[str] = frozenset({"genos"})
"""Genotype-table formats whose rows state their reference span (Genos's 0-based half-open BEGIN/END,
loaded as `pos`..`end_pos`) and spell each allele as a plus-strand sequence, `""` the empty allele. REF
is read over that span, whatever its length, and a row of zero length (an insertion site: `end_pos`
null) is anchored. Only these: in an array export a null `end_pos` means the span is unknown (`I`/`D`
codes), not that it is empty."""

_SEQUENCE_ALLELE = r"^[ACGTN]*$"
"""A spanned row's allele that REF and ALT can be read against: bases, or the empty allele."""

_CONCATENATED = r"^[ACGT]{3,}$"
"""A genotype text that can be two allele sequences: bases only, at least one of them two long."""

ASSEMBLY_NAMESPACE = "just_vcf_assembly"
"""Collection-alias namespace for an assembly label a caller asserted when adding a FASTA."""

_FASTA_NAMESPACE = "just_vcf_fasta"
"""Collection-alias namespace mapping a FASTA file's fingerprint to its collection, so a FASTA already
added is not digested again. It is also the store's record of case: a collection here came in through
gtars' FASTA import, which uppercases every base (`ReferenceStore.fetch`)."""

CHR1_LENGTHS: dict[int, str] = {247_249_719: "GRCh36", 249_250_621: "GRCh37", 248_956_422: "GRCh38", 248_387_328: "T2T-CHM13"}
"""Contig 1's length per assembly, the fingerprint that names a reference's assembly. Domain constants."""

PRIMARY: frozenset[str] = frozenset([str(n) for n in range(1, 23)] + ["X", "Y"])
"""The primary chromosomes. `concordance` and `liftover` take one of these whose sequence differs as
another assembly; `resolve_ref` takes only an autosome so (`AUTOSOMES`)."""

AUTOSOMES: frozenset[str] = frozenset(str(n) for n in range(1, 23))
"""Contigs whose stated length or md5 differing from the reference means another assembly, so
`resolve_ref` refuses the facet. X, Y and MT are not among them: assemblies of one build differ there
legitimately (a PAR N-masked in one release and not in another; Complete Genomics' GRCh37 chrY has
another md5 than Ensembl's, F20; rCRS against the Yoruba MT), so a mismatch there leaves that contig
unread and the matching contigs are read."""

LABEL_UNVERIFIABLE: dict[str, frozenset[str]] = {
    "GRCh36": frozenset({"MT"}),
    "GRCh37": frozenset({"MT"}),
    "T2T-CHM13": frozenset({"MT"}),
}
"""Contigs a label cannot vouch for: `GRCh37` covers both hg19, whose chrM is the Yoruba sequence
(16,571 bases), and GRCh37, whose MT is rCRS (16,569). Only a stated length tells them apart.
`GRCh36` likewise: NCBI36 and hg18 carry the Yoruba sequence, and an array labelled build 36 does not
say whether its MT positions are on it or on rCRS. `T2T-CHM13` covers `chm13v2.0.fa`, whose chrM is
the CHM13 cell line's own mitochondrion (CP068254.1), and the T2T analysis set's
`chm13v2.0_maskedY_rCRS.fa.gz`, which puts rCRS (NC_012920.1) there: both 16,569 bases, so even a
stated length does not tell them apart, only a stated md5 or the REF check."""

_REF_SPAN_FOR = {"XY": "X"}
"""Canonical names read from another reference contig: array code 25 (`XY`, the X pseudo-autosomal
region) is positioned on X."""

_IUPAC: dict[str, frozenset[str]] = {
    "R": frozenset("AG"), "Y": frozenset("CT"), "S": frozenset("CG"), "W": frozenset("AT"),
    "K": frozenset("GT"), "M": frozenset("AC"), "B": frozenset("CGT"), "D": frozenset("AGT"),
    "H": frozenset("ACT"), "V": frozenset("ACG"), "N": frozenset("ACGT"),
}  # fmt: skip
"""Ambiguity codes and the bases each stands for. VCF 4.5 writes such a reference base as a concrete
one, so a mismatch against one of these is expected and is counted apart."""

_BASES = ["A", "C", "G", "T"]


class ReferenceMismatchError(ValueError):
    """The reference cannot serve this facet: another assembly, or nothing could be shown to match."""


class DamagedReferenceError(ReferenceMismatchError):
    """A contig the facet's rows are read from returns bases that do not hash to the digests the store
    recorded when it wrote them, or cannot be read at all (RM374): the store is damaged, not another
    assembly. `verification` holds every contig checked. A subclass of `ReferenceMismatchError`, so a
    caller that catches that one still refuses."""

    def __init__(self, message: str, verification: "StoreVerification") -> None:
        super().__init__(message)
        self.verification = verification


class SequenceOutcome(str, Enum):
    """What reading one sequence back from the store found (`ReferenceStore.verify`)."""

    MATCH = "match"
    """Every base read, as many as recorded, hashing to the recorded sha512t24u digest and, where the store
    recorded one, md5."""
    MISMATCH = "mismatch"
    """Read whole, but another length or another digest than the store recorded: the bytes changed."""
    UNREADABLE = "unreadable"
    """The store could not return the bases (a file missing or cut short)."""


class SequenceCheck(BaseModel):
    """One sequence read back from the store and checked against what the store recorded at write."""

    model_config = ConfigDict(frozen=True)

    name: str
    digest: str
    """The refget sequence digest the store keeps the sequence under (`SQ.` stripped)."""
    length: int
    """The length the store recorded."""
    outcome: SequenceOutcome
    bases_read: int
    recorded_md5: str
    """The md5 the store recorded, `""` where it recorded none."""
    computed_md5: str | None
    """The md5 of the bases read; None where they could not all be read."""
    md5_matches: bool | None
    """None where the store recorded no md5 or the bases could not all be read."""
    digest_matches: bool | None
    """Whether the bases read hash to `digest`; None where they could not all be read."""
    letters: dict[str, int] = {}
    """Each letter read that is not A, C, G, T or N, with its count (uppercase, as `fetch` returns bases)."""
    non_acgtn: int = 0
    """Letters read outside A, C, G, T and N: IUPAC ambiguity codes, which an assembly may legitimately
    hold (GRCh37's chr3 has an M and two R), and anything else."""
    non_iupac: int = 0
    """Letters read outside A, C, G, T, N and the IUPAC ambiguity codes: no base at all (a `U`, a digit)."""
    error: str | None = None
    """Why an unreadable sequence could not be read: gtars' message, which can name the store's path."""
    collections: tuple[str, ...] = ()
    """The checked collections that hold the sequence."""
    from_verdict: bool = False
    """True where `check_intact` took a match recorded for this same file instead of reading it again."""


class StoreVerification(BaseModel):
    """The outcome of reading a store's sequences back (`ReferenceStore.verify`, `check_intact`).

    True only when every sequence checked matched. `intact` is None when there was nothing to check
    (an empty store): unknown, not intact."""

    model_config = ConfigDict(frozen=True)

    sequences: tuple[SequenceCheck, ...]

    @property
    def intact(self) -> bool | None:
        if not self.sequences:
            return None
        return all(check.outcome is SequenceOutcome.MATCH for check in self.sequences)

    def __bool__(self) -> bool:
        return self.intact is True

    @property
    def mismatches(self) -> tuple[SequenceCheck, ...]:
        return tuple(check for check in self.sequences if check.outcome is SequenceOutcome.MISMATCH)

    @property
    def unreadable(self) -> tuple[SequenceCheck, ...]:
        return tuple(check for check in self.sequences if check.outcome is SequenceOutcome.UNREADABLE)

    def counts(self, collection: str | None = None) -> dict[str, int]:
        """Sequences per outcome, every outcome named; of one collection's sequences when given."""
        found = Counter(check.outcome.value for check in self.sequences if collection is None or collection in check.collections)
        return {outcome.value: found.get(outcome.value, 0) for outcome in SequenceOutcome}


VERIFY_VERSION = 1
"""Part of a kept verdict's key (`check_intact`): bumped whenever what makes a sequence `match` changes, so
no verdict an older rule wrote is taken."""

_VERIFY_WINDOW = 1 << 23
"""Bases read at once when a sequence is read back: a bounded window, so a chromosome is never held whole."""

_IUPAC_LETTERS = frozenset(_IUPAC)
"""The ambiguity codes, N among them: a letter outside these and A, C, G, T is no base at all."""

_CHECKS_DIR = "reference_checks"
"""Where under `cache_dir()` `check_intact` keeps its verdicts, one small JSON file per sequence file."""


class ContigCheck(str, Enum):
    """How a facet's contig was matched against a reference contig. The first two allow reading."""

    LENGTH = "length"
    """The facet stated the contig's length (and md5, if any), and the reference agrees."""
    LABEL = "label"
    """The facet stated no length; its assembly label is the one the reference's lengths give."""
    NOT_IN_REFERENCE = "not_in_reference"
    AMBIGUOUS = "ambiguous"
    """Two reference contigs have the same canonical name (`1` and `chr1`)."""
    LENGTH_MISMATCH = "length_mismatch"
    MD5_MISMATCH = "md5_mismatch"
    LABEL_UNVERIFIABLE = "label_unverifiable"
    """Verified by label, but the label covers two sequences for this contig (`LABEL_UNVERIFIABLE`)."""
    UNVERIFIED = "unverified"
    """No stated length, and no assembly label on both sides that agrees."""


_READABLE = frozenset({ContigCheck.LENGTH, ContigCheck.LABEL})

_MISMATCHES = frozenset({ContigCheck.LENGTH_MISMATCH, ContigCheck.MD5_MISMATCH})
"""Checks whose warning names each contig with its own row count and what was stated against the reference."""


@dataclass(frozen=True)
class Contig:
    """One sequence of a reference collection."""

    name: str
    length: int
    md5: str
    digest: str
    """The refget sequence digest (`SQ.` prefix stripped)."""


def reference_dir() -> Path:
    """Where the reference store lives: `JUST_VCF_REFERENCE_DIR`, else `reference/` in the cache dir."""
    configured = os.environ.get("JUST_VCF_REFERENCE_DIR")
    return Path(configured) if configured else cache_dir() / "reference"


class ReferenceStore:
    """A gtars `RefgetStore` on disk holding one or more reference collections (assemblies)."""

    def __init__(self, store: RefgetStore, path: Path | None) -> None:
        store.set_quiet(True)
        self.store = store
        self.path = path
        self._uppercase: set[str] | None = None
        self._intact: dict[str, SequenceCheck] = {}
        """Matches `check_intact` found on sequences it could not key a kept verdict by (no file of their own)."""
        self._checked: set[str] = set()
        """Digests this object found intact (`check_intact`), so `fetch` reads them without asking again."""
        self._token = os.urandom(8).hex()
        """Names this object in `read_key` for a sequence on disk with no file of its own."""

    @classmethod
    def open(cls, path: Path | str | None = None) -> "ReferenceStore":
        """The store at `path` (default `reference_dir()`), created empty when there is none yet."""
        where = Path(path) if path is not None else reference_dir()
        if RefgetStore.store_exists(str(where)):
            return cls(RefgetStore.open_local(str(where)), where)
        where.mkdir(parents=True, exist_ok=True)
        return cls(RefgetStore.on_disk(str(where)), where)

    @classmethod
    def in_memory(cls) -> "ReferenceStore":
        """A store held in memory only, for a FASTA read once."""
        return cls(RefgetStore.in_memory(), None)

    def add_fasta(self, fasta: Path | str, assembly_label: str | None = None) -> str:
        """Add a FASTA (plain or gzipped) as a collection and return its seqcol digest.

        `assembly_label` names the assembly when the sequence's own lengths cannot (a reference
        without contig 1). A label that the lengths contradict is refused: any sequence whose canonical
        name is `1` at a length `CHR1_LENGTHS` gives to another assembly refuses it, also where the
        collection serves contig 1 twice and its lengths name no assembly. A label already asserted for
        another collection is refused too: a store keeps one collection per asserted label, as
        `collection_for` reads it (gtars 0.10 would move the label off the first collection silently,
        0.12 refuses with its own `alias conflict`). A FASTA added before, same path, size and
        modification time, is not read again.
        """
        fasta = Path(fasta).resolve()
        stat = fasta.stat()
        fingerprint = hashlib.sha256(f"{fasta}\0{stat.st_size}\0{stat.st_mtime_ns}".encode()).hexdigest()[:32]
        known = _FASTA_NAMESPACE in self._namespaces() and fingerprint in self.store.list_collection_aliases(_FASTA_NAMESPACE)
        digest = self.store.get_collection_metadata_by_alias(_FASTA_NAMESPACE, fingerprint).digest if known else None
        if digest is None:
            meta, _ = self.store.add_sequence_collection_from_fasta(str(fasta))
            digest = meta.digest
            self.store.add_collection_alias(_FASTA_NAMESPACE, fingerprint, digest)
            self._uppercase = None
        if assembly_label is not None:
            measured = sorted({CHR1_LENGTHS[length] for length in self._contig_1_lengths(digest) if length in CHR1_LENGTHS} - {assembly_label})
            if measured:
                raise ReferenceMismatchError(
                    f"{fasta.name}: its contig 1 is {' and '.join(measured)}'s length, not {assembly_label}'s"
                )
            if assembly_label not in self.asserted_labels(digest):
                holder = self._asserted_for(assembly_label)
                if holder is not None:
                    raise ReferenceMismatchError(
                        f"{fasta.name}: {assembly_label} is already asserted for collection {holder}; a store keeps one collection per asserted label"
                    )
                self.store.add_collection_alias(ASSEMBLY_NAMESPACE, assembly_label, digest)
        return digest

    def collections(self) -> list[str]:
        """The seqcol digests of the collections in the store, sorted."""
        digests: list[str] = []
        page = 0
        while True:
            listing = self.store.list_collections(page=page, page_size=100)
            digests += [meta.digest for meta in listing["results"]]
            if len(digests) >= listing["pagination"]["total"] or not listing["results"]:
                return sorted(digests)
            page += 1

    def contigs(self, digest: str) -> list[Contig]:
        """The collection's sequences, in the collection's order."""
        level2 = self.store.get_collection_level2(digest)
        found = []
        for name, length, sequence in zip(level2["names"], level2["lengths"], level2["sequences"]):
            bare = sequence.removeprefix("SQ.")
            meta = self.store.get_sequence_metadata(bare)
            found.append(Contig(name=name, length=int(length), md5=meta.md5 if meta else "", digest=bare))
        return found

    def contigs_by_chrom(self, digest: str) -> dict[str, list[Contig]]:
        """The collection's sequences under the canonical `chrom` each serves, in collection order.

        A canonical name served by more than one sequence (`1` and `chr1`) lists them all; a caller
        reads none of them. `XY` (array code 25) is served by X (`_REF_SPAN_FOR`).

        A GRCh37 or GRCh38 scaffold is also listed under the other names NCBI's assembly reports give
        it (F19, `contig_names.scaffold_names`): Ensembl's `KI270706.1` under UCSC's
        `chr1_KI270706v1_random` and RefSeq's `NT_187361.1`, and the other way round. Only where the
        sequence's length is the report's for that name, and only under a name the collection does not
        hold a sequence of its own by: a name is never taken from a pattern, and never over a contig the
        collection itself calls so.
        """
        by_canonical: dict[str, list[Contig]] = {}
        contigs = self.contigs(digest)
        for contig in contigs:
            by_canonical.setdefault(canonical_chrom(contig.name), []).append(contig)
        aliased: dict[str, list[Contig]] = {}
        for contig in contigs:
            for name in sorted(scaffold_names(contig.name, contig.length) - set(by_canonical)):
                aliased.setdefault(name, []).append(contig)
        by_canonical.update(aliased)
        for chrom, served_by in _REF_SPAN_FOR.items():
            by_canonical[chrom] = by_canonical.get(served_by, [])
        return by_canonical

    def masked_contigs(self, digest: str) -> dict[str, Contig]:
        """The collection's sequences that are a hard-masked GRCh38 chromosome, by canonical `chrom` (RM343):
        those whose md5 is a masked sequence's of that chromosome (`masked.masked_sequences`: NCBI's `M5:` for the
        analysis sets' six, and Ensembl 76 to 78's chrY, RM377), so `N` covers its masked spans. Read-only, from the store's metadata, never its bases; empty for a
        collection that holds none (an unmasked edition, another assembly). A chromosome the collection
        serves twice is listed where one of its sequences is the masked one.

        It says which sequences are masked, never which edition or release a collection is: the store
        records neither, and `masked.masking` does not read it (a facet's mask is what its header states)."""
        known = masked.masked_sequences()
        found: dict[str, Contig] = {}
        for contig in self.contigs(digest):
            chrom = canonical_chrom(contig.name)
            sequence = known.get(contig.md5.lower())
            if sequence is not None and sequence.chrom == chrom:
                found.setdefault(chrom, contig)
        return found

    def assembly_label(self, digest: str) -> str | None:
        """The collection's assembly: from contig 1's length, else the one label asserted for it."""
        measured = self._label_from_lengths(digest)
        if measured is not None:
            return measured
        asserted = self.asserted_labels(digest)
        return asserted[0] if len(asserted) == 1 else None

    def asserted_labels(self, digest: str) -> list[str]:
        """Labels a caller asserted for the collection with `add_fasta(…, assembly_label=…)`."""
        return sorted(alias for namespace, alias in self.store.get_aliases_for_collection(digest) if namespace == ASSEMBLY_NAMESPACE)

    def collection_for(self, assembly: str) -> str:
        """The digest of the one collection in the store whose assembly is `assembly`; none or two
        are refused, since which one to read would be a guess."""
        found = [digest for digest in self.collections() if self.assembly_label(digest) == assembly]
        if len(found) != 1:
            raise ValueError(f"the store at {self.path} holds {len(found)} collections of {assembly}; need exactly one")
        return found[0]

    def fetch(self, contig: Contig, ranges: list[tuple[int, int]]) -> list[str]:
        """The bases over 0-based half-open `ranges` of `contig`, in order. Uppercase.

        Only from a sequence shown intact (RM375): the first read of a sequence through this object checks it
        (`require_intact`, a match kept for the same file taken), and a damaged one raises
        `DamagedReferenceError`, whichever reader asked. A reader that knows which contigs it reads checks them
        all before it starts, so the refusal names every damaged one and comes before any work; this is the
        backstop for the reads it did not foresee.

        The case is settled where a sequence enters the store, not here. A collection `add_fasta`
        added came in through gtars' FASTA import, which uppercases every sequence line as it reads it
        (gtars 0.10.0, `gtars_refget::fasta::FastaReader::next_record`, reached from
        `add_sequence_collection_from_fasta` in `store/import.rs`), so its bases are returned as gtars
        gives them, never scanned: a whole chromosome is one text. That is checked by the suite on
        a soft-masked FASTA, so a gtars that stopped uppercasing fails it.

        Any other sequence keeps the guard: gtars does not uppercase every path in. A
        `SequenceRecord` whose `sequence` was set by hand goes into a raw store as given, and a store
        another tool built is not known to have come from a FASTA. Its texts are uppercased when they
        are not already."""
        if not ranges:
            return []
        if contig.digest not in self._checked:
            self.require_intact({contig.name: contig}, "a read from the reference store")
        return self._bases(contig, ranges)

    def _bases(self, contig: Contig, ranges: list[tuple[int, int]]) -> list[str]:
        """`fetch` without the check: what `verify` reads a sequence back through."""
        texts = self.store.get_substrings(contig.digest, ranges)
        if contig.digest in self._uppercase_sequences():
            return texts
        return [text if text.isupper() else text.upper() for text in texts]

    def _uppercase_sequences(self) -> set[str]:
        """The digests of the sequences whose case the store records: those of every collection
        `add_fasta` added (`_FASTA_NAMESPACE`). Read once from the store's metadata, never its bases,
        and read again after `add_fasta` adds a collection."""
        if self._uppercase is None:
            found: set[str] = set()
            if _FASTA_NAMESPACE in self._namespaces():
                for fingerprint in self.store.list_collection_aliases(_FASTA_NAMESPACE):
                    digest = self.store.get_collection_metadata_by_alias(_FASTA_NAMESPACE, fingerprint).digest
                    found.update(sequence.removeprefix("SQ.") for sequence in self.store.get_collection_level2(digest)["sequences"])
            self._uppercase = found
        return self._uppercase

    def verify(self, collection: str | None = None) -> StoreVerification:
        """Read every sequence back and check it against what the store recorded when it wrote it (RM374).

        Each sequence of the store, or of `collection` only, is read through `fetch`'s path to the bases (without
        its check, which is this), in windows of `_VERIFY_WINDOW` bases, so no chromosome is held whole. Its md5 and sha512t24u
        are computed from the bases returned and compared with the md5 the store recorded and the digest it
        keeps the sequence under, and every letter other than A, C, G, T and N is counted. A sequence read
        whole whose length or digests differ is a `mismatch`; one the store could not return is
        `unreadable` (gtars raises `KeyError` for a file missing or cut short, and panics on a byte that is not
        UTF-8 in a store that keeps bases as bytes). A sequence the store recorded
        no md5 for is judged by its sha512t24u alone, with `md5_matches` None.

        Always reads: a verdict `check_intact` kept is never taken, so this is the check to run on a store
        that may have changed under its files' unchanged metadata. Writes nothing, and removes one thing: the
        match `check_intact` kept for a sequence this finds damaged (RM375), which would otherwise go on vouching
        for a file whose bytes decayed in place, its metadata unchanged. The next check of it then reads it again
        and refuses, until the store is repaired.
        """
        if collection is not None:
            contigs = self.contigs(collection)
            holders = {contig.digest: (collection,) for contig in contigs}
        else:
            contigs = sorted(
                (
                    Contig(name=meta.name, length=int(meta.length), md5=meta.md5 or "", digest=meta.sha512t24u.removeprefix("SQ."))
                    for meta in self.store.list_sequences()
                ),
                key=lambda contig: (contig.name, contig.digest),
            )
            holders = self._holders()
        found = []
        for contig in _unique(contigs):
            check = self._read_back(contig, holders.get(contig.digest, ()))
            if check.outcome is not SequenceOutcome.MATCH:
                self._drop_verdict(contig)
            found.append(check)
        return StoreVerification(sequences=tuple(found))

    def check_intact(self, contigs: Iterable[Contig]) -> StoreVerification:
        """`verify` over `contigs` only, taking a match kept from an earlier read of the same file.

        The verdict is kept under `cache_dir()/reference_checks/`, keyed by the sequence's file identity
        (its resolved path, device, inode, size, modification and status-change times) together with the
        digest, md5 and length the store recorded and `VERIFY_VERSION`. A file rewritten, replaced or copied
        back, even with its size and modification time kept, changes its inode or status-change time, and is
        read again. A change of the bytes that leaves all of that alone (a disk that decays in place) is not
        seen until `verify` reads them. Only matches are kept: a mismatch or an unreadable sequence is read
        again on every call, so a repaired store is believed as soon as it is repaired. A sequence with no file
        of its own (an in-memory store, a packed layout) is read once per `ReferenceStore` object.
        """
        holders = self._holders()
        found = []
        for contig in _unique(list(contigs)):
            kept = self._kept_verdict(contig, holders.get(contig.digest, ()))
            if kept is not None:
                found.append(kept)
                continue
            check = self._read_back(contig, holders.get(contig.digest, ()))
            if check.outcome is SequenceOutcome.MATCH:
                self._keep_verdict(contig, check)
            found.append(check)
        self._checked.update(check.digest for check in found if check.outcome is SequenceOutcome.MATCH)
        return StoreVerification(sequences=tuple(found))

    def require_intact(self, contigs: Mapping[str, Contig], subject: str) -> StoreVerification:
        """`check_intact` over `contigs`, refusing with `DamagedReferenceError` when one is damaged (RM374, RM375).

        `contigs` maps the names a reader reads them under (a facet's canonical `chrom`) to the store's sequences;
        the refusal names each damaged one by them, with its length, both md5s and its letters outside ACGTN and
        outside the IUPAC codes, after `subject` (`facet <id>`, say). Every reader that takes bases from the store
        calls it before it reads, and before it reuses a result it kept: a store that returns bases it never
        recorded is to be repaired, not read around."""
        checked = self.check_intact(contigs.values())
        if checked.intact is not False:
            return checked
        names: dict[str, list[str]] = {}
        for name, contig in contigs.items():
            names.setdefault(contig.digest, []).append(name)
        parts = []
        for check in (*checked.mismatches, *checked.unreadable):
            what = (
                f"could not be read after {check.bases_read} of {check.length} bases"
                if check.outcome is SequenceOutcome.UNREADABLE
                else f"{check.bases_read} of {check.length} bases read, md5 recorded {check.recorded_md5 or 'none'} and read {check.computed_md5}, "
                f"{check.non_acgtn} letter(s) outside ACGTN, {check.non_iupac} of them no IUPAC code"
            )
            parts.append(f"contig {' and '.join(names[check.digest])} (the reference's {check.name}: {what})")
        raise DamagedReferenceError(
            f"{subject}: the reference's bases for {'; '.join(parts)} are damaged: they no longer hash to the digests the store "
            "recorded when it wrote them, so nothing is read from it. ReferenceStore.verify reports every sequence; rebuild the store "
            "from its FASTA",
            checked,
        )

    def read_key(self, contigs: Iterable[Contig]) -> str:
        """What a result read from `contigs` is kept under beside its input (RM375): one digest of where each
        sequence's bytes are now, so a store repaired under the same collection digest never finds a result its
        damaged state wrote.

        A sequence with a file of its own is named by that file's identity, the one `check_intact` keys a kept
        match by (resolved path, device, inode, size, modification and status-change times, with the digest, md5
        and length recorded): a rebuild, a copy back or a move changes it. An in-memory store's sequence by its
        recorded digest, md5 and length: its bytes are this process's, read in from a FASTA whose own content
        gave the digest, and every new store object reads them back before its first read. A sequence on disk
        with no file of its own (another layout) by this object, so no other object finds the result.
        Reads no bases."""
        named = []
        for contig in _unique(list(contigs)):
            where = self._verdict_path(contig)
            if where is not None:
                named.append(where[1])
            elif self.path is None:
                named.append({"digest": contig.digest, "md5": contig.md5, "length": contig.length, "in_memory": True})
            else:
                named.append({"digest": contig.digest, "object": self._token})
        named.sort(key=lambda item: str(item["digest"]))
        return hashlib.sha256(json.dumps(named, sort_keys=True).encode()).hexdigest()[:32]

    def _read_back(self, contig: Contig, collections: tuple[str, ...]) -> SequenceCheck:
        """One sequence read through `fetch` in bounded windows and checked (`verify`)."""
        md5, sha, letters, read = hashlib.md5(), hashlib.sha512(), Counter(), 0
        common = {"name": contig.name, "digest": contig.digest, "length": contig.length, "recorded_md5": contig.md5, "collections": collections}
        try:
            for start in range(0, contig.length, _VERIFY_WINDOW):
                (text,) = self._bases(contig, [(start, min(start + _VERIFY_WINDOW, contig.length))])
                data = text.encode()
                md5.update(data)
                sha.update(data)
                read += len(data)
                foreign = data.translate(None, b"ACGTN")
                if foreign:
                    letters.update(foreign.decode())
        except BaseException as err:
            # gtars raises KeyError for a file missing or cut short, and for a byte that is not UTF-8 in a store
            # that keeps bases as bytes it panics (pyo3's PanicException, a BaseException; gtars 0.12.1). Both
            # mean the store cannot return these bases. Anything else is no answer about the store.
            if not isinstance(err, (KeyError, OSError, UnicodeDecodeError)) and not _gtars_panic(err):
                raise
            return SequenceCheck(
                **common, outcome=SequenceOutcome.UNREADABLE, bases_read=read, computed_md5=None, md5_matches=None,
                digest_matches=None, letters=dict(letters), non_acgtn=sum(letters.values()),
                non_iupac=sum(n for letter, n in letters.items() if letter not in _IUPAC_LETTERS), error=f"{type(err).__name__}: {err}",
            )  # fmt: skip
        computed = md5.hexdigest()
        md5_matches = computed == contig.md5.lower() if contig.md5 else None
        digest_matches = base64.urlsafe_b64encode(sha.digest()[:24]).decode() == contig.digest
        whole = read == contig.length and digest_matches and md5_matches is not False
        return SequenceCheck(
            **common, outcome=SequenceOutcome.MATCH if whole else SequenceOutcome.MISMATCH, bases_read=read,
            computed_md5=computed, md5_matches=md5_matches, digest_matches=digest_matches, letters=dict(sorted(letters.items())),
            non_acgtn=sum(letters.values()), non_iupac=sum(n for letter, n in letters.items() if letter not in _IUPAC_LETTERS),
        )  # fmt: skip

    def _holders(self) -> dict[str, tuple[str, ...]]:
        """Each sequence digest with the collections that hold it, from the collections' metadata."""
        found: dict[str, list[str]] = {}
        for digest in self.collections():
            for sequence in self.store.get_collection_level2(digest)["sequences"]:
                found.setdefault(sequence.removeprefix("SQ."), []).append(digest)
        return {sequence: tuple(holders) for sequence, holders in found.items()}

    def _sequence_file(self, digest: str) -> Path | None:
        """The file a standalone on-disk store keeps the sequence's bytes in, by the path template its
        `rgstore.json` names; None for an in-memory store, another layout, or no such file."""
        if self.path is None:
            return None
        manifest = self.path / "rgstore.json"
        if not manifest.is_file():
            return None
        meta = json.loads(manifest.read_text())
        template = meta.get("seqdata_path_template")
        # A store gtars wrote before it recorded a layout is standalone: one file per sequence.
        if meta.get("layout", "standalone") != "standalone" or not isinstance(template, str):
            return None
        path = self.path / template.replace("%s2", digest[:2]).replace("%s", digest)
        return path if path.is_file() else None

    def _verdict_path(self, contig: Contig) -> tuple[Path, dict[str, object]] | None:
        """Where a kept verdict for the contig's current file lives, and the identity it is keyed by."""
        file = self._sequence_file(contig.digest)
        if file is None:
            return None
        stat = file.stat()
        identity: dict[str, object] = {
            "verify_version": VERIFY_VERSION, "file": str(file.resolve()), "device": stat.st_dev, "inode": stat.st_ino,
            "size": stat.st_size, "mtime_ns": stat.st_mtime_ns, "ctime_ns": stat.st_ctime_ns,
            "digest": contig.digest, "md5": contig.md5, "length": contig.length,
        }  # fmt: skip
        key = hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()[:32]
        return cache_dir() / _CHECKS_DIR / f"{key}.json", identity

    def _kept_verdict(self, contig: Contig, collections: tuple[str, ...]) -> SequenceCheck | None:
        """The match kept for this very file, or for a fileless sequence the one this object found, under
        the name and collections the caller reads it by."""
        where = self._verdict_path(contig)
        if where is None:
            return self._intact.get(contig.digest)
        path, identity = where
        if not path.is_file():
            return None
        kept = _read_verdict(path)
        if kept is None or kept.get("identity") != identity:
            return None
        found = kept.get("check")
        if not isinstance(found, dict) or found.get("outcome") != SequenceOutcome.MATCH.value:
            return None
        try:
            return SequenceCheck.model_validate({**found, "name": contig.name, "collections": collections, "from_verdict": True})
        except ValidationError:
            # A verdict cut short or rewritten is no verdict: the contig is read again.
            return None

    def _drop_verdict(self, contig: Contig) -> None:
        """Forget that the contig's current file was found intact (`verify`, RM375): its kept match, and this
        object's own."""
        self._intact.pop(contig.digest, None)
        self._checked.discard(contig.digest)
        where = self._verdict_path(contig)
        if where is not None:
            where[0].unlink(missing_ok=True)

    def _keep_verdict(self, contig: Contig, check: SequenceCheck) -> None:
        """Keep a match for `check_intact`, atomically: a reader sees the whole file or none."""
        where = self._verdict_path(contig)
        if where is None:
            self._intact[contig.digest] = check
            return
        path, identity = where
        path.parent.mkdir(parents=True, exist_ok=True)
        staged = path.with_suffix(f".{os.getpid()}.tmp")
        checked = datetime.now(timezone.utc).isoformat()
        staged.write_text(json.dumps({"identity": identity, "checked": checked, "check": check.model_dump(mode="json")}, sort_keys=True))
        os.replace(staged, path)

    def _label_from_lengths(self, digest: str) -> str | None:
        """The assembly contig 1's length names (`CHR1_LENGTHS`); None where the collection has no
        contig 1, or more than one sequence whose canonical name is `1` (`chr1` and `1`), since which
        length is contig 1's is then unknown (`contigs_by_chrom` lists both, and no caller reads one)."""
        ones = self._contig_1_lengths(digest)
        return CHR1_LENGTHS.get(ones[0]) if len(ones) == 1 else None

    def _contig_1_lengths(self, digest: str) -> list[int]:
        """The lengths of the collection's sequences whose canonical name is `1`, in collection order."""
        level2 = self.store.get_collection_level2(digest)
        return [int(length) for name, length in zip(level2["names"], level2["lengths"]) if canonical_chrom(name) == "1"]

    def _namespaces(self) -> list[str]:
        return list(self.store.list_collection_alias_namespaces())

    def _asserted_for(self, assembly_label: str) -> str | None:
        """The collection `assembly_label` is asserted for, or None."""
        if ASSEMBLY_NAMESPACE not in self._namespaces() or assembly_label not in self.store.list_collection_aliases(ASSEMBLY_NAMESPACE):
            return None
        return self.store.get_collection_metadata_by_alias(ASSEMBLY_NAMESPACE, assembly_label).digest


def _gtars_panic(err: BaseException) -> bool:
    """Whether `err` is a Rust panic gtars surfaced through pyo3 (`pyo3_runtime.PanicException`), which
    pyo3 makes a `BaseException` and does not export under a stable import path."""
    return type(err).__module__ == "pyo3_runtime" and type(err).__name__ == "PanicException"


def _read_verdict(path: Path) -> dict | None:
    """A kept verdict file as a mapping; None where it is not one (cut short, rewritten, unreadable)."""
    try:
        found = json.loads(path.read_text())
    except (OSError, UnicodeDecodeError, json.JSONDecodeError):
        return None
    return found if isinstance(found, dict) else None


def _unique(contigs: list[Contig]) -> list[Contig]:
    """The contigs with each sequence once, by digest, in their order: `XY` is read from X's sequence, and a
    sequence two collections share is one file."""
    seen: set[str] = set()
    return [contig for contig in contigs if not (contig.digest in seen or seen.add(contig.digest))]


@dataclass(frozen=True)
class _Plan:
    """What one collection can do for one facet."""

    digest: str
    label: str | None
    checks: dict[str, ContigCheck]
    contigs: dict[str, Contig]
    detail: dict[str, str]
    refusal: str | None
    readable_rows: int


def resolve_ref(
    loaded: Loaded,
    reference: "ReferenceStore | Path | str | None" = None,
    *,
    collection: str | None = None,
) -> Loaded:
    """The facet with `ref` read from its assembly sequence, `ref_check` compared, and array alleles derived.

    `reference` is a `ReferenceStore`, a store directory, or a FASTA file (added to the store at
    `reference_dir()` on first use, and then the only collection considered). Without one, the store
    at `reference_dir()` is used. The store's collection that matches the facet is chosen by the
    contig checks; `collection` names one instead.

    The result is the same facet (same `facet_id`) with the slots SCHEMA.md leaves open until the
    sequence is read now filled, `facets.ref_seqcol_digest` naming the collection that was read,
    `facets.resolve_version` the `RESOLVE_VERSION` that read it, and `facets.resolve_inputs` a digest of the
    chip manifests it read an array's `I`/`D` codes or a mixed strand's allele pairs with (null where it
    read none).
    A facet whose `variant_classes` load could not count (a genotype table, which has no REF and so no
    ALT until now) gets them counted from the rows read, as the VCF loader counts a VCF's: ALT alleles per
    class, so the table and its VCF export of the same calls give the same classes. A row left unread
    carries none, and where no row was read they stay null (RM301). Its `content_filter` stays null: an
    array's few indels are the chip's design, not rows cut to one class. A facet load counted keeps its
    count.
    The input `Loaded` is not changed. Rows that could not be read keep `ref` null (and `ref_check`
    `not_run`), each reason counted once in the warnings.

    Raises `ReferenceMismatchError` when no collection can be shown to be the facet's assembly, when
    an autosome's stated length or md5 disagrees with the reference, or when more than one collection
    fits equally and `collection` does not choose. A stated X, Y or MT that disagrees leaves its rows
    unread, counted per contig in the warnings (F20). Raises `DamagedReferenceError`, a
    `ReferenceMismatchError`, when a contig the rows are read from returns bases that no longer hash to
    the digests the store recorded, or cannot be read (RM374, `ReferenceStore.require_intact`): checked before
    any base is read and before a spill an earlier run wrote is reused, and every collection an array's build
    inference scores is checked over the contigs it samples (RM375). The first run on a store reads each such
    contig whole once; `ReferenceStore.check_intact` keeps the match for that file. The spill is kept under
    where those contigs' bytes are now (`ReferenceStore.read_key`) as well as the collection, so a store
    repaired under the same digest never finds a result its damaged state wrote (RM375).
    """
    versions = {"SCHEMA_VERSION": SCHEMA_VERSION, "RESOLVE_VERSION": RESOLVE_VERSION, "SPILL_LAYOUT": cache.SPILL_LAYOUT, "RESOLVE_LAYOUT": RESOLVE_LAYOUT}
    cache.sweep_stale(cache.RESOLVE_SPILL, versions)
    facets = loaded.facets.collect()
    if facets.height != 1:
        raise ValueError(f"resolve_ref takes one facet; this Loaded has {facets.height}")
    facet = facets.row(0, named=True)
    if facet["ref_seqcol_digest"] is not None:
        raise ValueError(f"facet {facet['facet_id']}: REF was already read (from {facet['ref_seqcol_digest']}); resolve the facet as loaded")
    # The contigs REF is read from were checked intact in `_fit`, before any base is read and before a spill an
    # earlier run wrote is reused (RM374); `files` names where their bytes are now, which keys the spill (RM375).
    store, facet, inferred, plan, rows_per_chrom, readable, files = _fit(loaded, facet, reference, collection)

    warnings = [f"assembly inferred from the rows as {inferred.label}: {inferred.summary()}"] if inferred is not None else []
    warnings += _contig_warnings(plan, rows_per_chrom)
    strand = _check_strand(store, loaded, facet, plan.digest)
    if strand is not None:
        warnings.append(strand.summary())
    withhold = strand is not None and strand.check is StrandCheck.MIXED
    concatenated = facet["format_id"] in CONCATENATED_ALLELES
    spanned = facet["format_id"] in SPANNED_GENOTYPES
    codes = _code_catalog(loaded, facet, plan.label)
    pairs = _pair_catalog() if withhold else None
    entry = cache_dir() / "frames" / f"{facet['facet_id']}-{SCHEMA_VERSION}-ref-{plan.digest}-{RESOLVE_VERSION}"
    with cache.spilling(entry, cache.RESOLVE_SPILL, versions, cache.derived_origin(facet, facet["facet_id"]), ("calls",)) as spill:
        # The input is streamed to parquet once, in its canonical (contig-grouped) order, so each group
        # of contigs below is a cheap filtered scan rather than a replay of whatever plan built the
        # input. Its bytes also key the result: a run on the same input reuses what an earlier one wrote.
        staged = spill.stage / "input.parquet"
        loaded.calls.sink_parquet(staged, row_group_size=SPILL_ROW_GROUP)
        key = spill.key([staged], {**facet, "probe_catalog": codes.digest, "pair_catalog": pairs.digest if pairs else None, "_reference_files": files})
        done = spill.find(key)
        if done is None:
            counts: Counter[str] = Counter()
            source = pl.scan_parquet(staged)
            parts: list[Path] = []
            # A part per group of whole contigs (`canonical_batches`), read in one scan and written as
            # one file. Rows on a contig that cannot be read pass through as they are, all of a group's
            # at once; each readable contig is read on its own, as REF comes from its one sequence (F24).
            for index, batch in enumerate(canonical_batches({chrom: n for chrom, n in rows_per_chrom.items() if chrom is not None})):
                rows = source.filter(pl.col("chrom").is_in(batch)).collect()
                pieces = [rows.filter(~pl.col("chrom").is_in(readable))]
                for chrom in batch:
                    if chrom in readable:
                        pieces.append(_resolve_rows(rows.filter(pl.col("chrom") == chrom), store, plan.contigs[chrom], counts, withhold, concatenated, codes, pairs, spanned))
                del rows
                part = spill.stage / f"calls-{index:05d}.parquet"
                canonical_order(pl.concat(pieces, how="vertical").lazy()).collect().write_parquet(part, row_group_size=SPILL_ROW_GROUP)
                parts.append(part)
            staged.unlink()
            done = spill.commit(key, {"calls": parts}, _row_warnings(counts, plan.digest, codes, pairs))
    warnings += done.warnings
    parts = done.files("calls")
    for warning in warnings:
        logger.warning("%s: %s", facet["facet_id"], warning)

    labelled = (
        [pl.lit(facet["assembly_label"]).alias("assembly_label"), pl.lit(facet["assembly_label_basis"]).cast(FACETS["assembly_label_basis"]).alias("assembly_label_basis")]
        if inferred is not None
        else []
    )
    calls = pl.scan_parquet(parts) if parts else empty(calls_schema(loaded.calls.collect_schema()))
    # A facet load could not count (a genotype table: no REF, so no ALT) has its classes counted now.
    counted = (
        [pl.lit(pl.Series("variant_classes", [_read_classes(calls)], dtype=FACETS["variant_classes"])).alias("variant_classes")]
        if facet["variant_classes"] is None
        else []
    )
    return Loaded(
        facets=loaded.facets.with_columns(
            pl.lit(plan.digest).alias("ref_seqcol_digest"),
            # The rule that read the rows, since the facet keeps its id: a store tells two REF states apart by it.
            pl.lit(RESOLVE_VERSION, dtype=FACETS["resolve_version"]).alias("resolve_version"),
            # What else the rows were read with: the same facet resolved without the manifests keeps its
            # I/D rows unread, so a store must tell that state from this one.
            pl.lit(resolve_inputs(codes.digest, pairs.digest if pairs else None), dtype=FACETS["resolve_inputs"]).alias("resolve_inputs"),
            pl.lit(strand.check.value if strand is not None and strand.check is not None else None)
            .cast(FACETS["strand_check"])
            .alias("strand_check"),
            *labelled,
            *counted,
        ),
        calls=calls,
        blocks=loaded.blocks,
        links=loaded.links,
        warnings=loaded.warnings + tuple(warnings),
        schema_version=loaded.schema_version,
        extra_declarations=loaded.extra_declarations,
    )



def _read_classes(calls: pl.LazyFrame) -> list[dict[str, object]] | None:
    """`facets.variant_classes` of a facet load left uncounted, from its rows as `resolve_ref` read them
    (RM301): ALT alleles per class, as the VCF loader counts a VCF's (`callset.variant_class_counts`), each
    ALT classed against its row's `source_ref` where it has one, as load would, else the REF read for it. A
    row whose ALTs are unknown (a no-call, an `I`/`D` code no manifest resolved, a contig not read, a row a
    mixed strand withheld) carries no class, and a hom-ref row none. Null
    where no row's ALTs are known, which `[]` would misstate as rows that carry REF and ALT and no
    variant allele."""
    if not calls.select(pl.col("alts").is_not_null().any()).collect().item():
        return None
    return callset.counted_classes(callset.variant_class_counts(calls, ref=pl.coalesce("source_ref", "ref")))


def _fit(
    loaded: Loaded, facet: dict, reference: "ReferenceStore | Path | str | None", collection: str | None
) -> tuple["ReferenceStore", dict, RowsInference | None, "_Plan", dict[str, int], list[str], str]:
    """The store, the facet (its label inferred from the rows where it stated none), the inference, the
    collection chosen by the contig checks, the facet's rows per contig, the contigs REF is read from (each one
    sequence, F24) and the `ReferenceStore.read_key` of every contig of the collection the facet has rows on.

    The contigs REF is read from are checked intact (`ReferenceStore.require_intact`) before this returns, so a
    damaged one refuses before anything is read from it: the whole facet is refused, rather than the contig's
    rows left unread, since rows left unread would be kept in a spill and reused after the repair. Contigs no
    row is read from are not checked here; the strand check's and the build inference's reads check their own
    (`_bases_at`). Raises as `resolve_ref` does."""
    store, given = _store_for(reference)
    collection = collection if collection is not None else given
    rows_per_chrom = dict(loaded.calls.group_by("chrom").agg(pl.len()).collect().iter_rows())
    candidates = [collection] if collection is not None else store.collections()
    if not candidates:
        raise ReferenceMismatchError("the reference store holds no collection; add a FASTA with ReferenceStore.add_fasta")
    inferred = _infer_from_rows(store, loaded, facet, candidates)
    if inferred is not None:
        facet = {**facet, "assembly_label": inferred.label, "assembly_label_basis": AssemblyLabelBasis.INFERRED.value}
    plans = [_plan(store, digest, facet, rows_per_chrom) for digest in candidates]
    plan = _choose(plans, facet["facet_id"], explicit=collection is not None)
    readable = sorted(chrom for chrom in rows_per_chrom if chrom is not None and plan.checks.get(chrom) in _READABLE and chrom in plan.contigs)
    store.require_intact({chrom: plan.contigs[chrom] for chrom in readable}, f"facet {facet['facet_id']}")
    files = store.read_key(plan.contigs[chrom] for chrom in sorted(chrom for chrom in rows_per_chrom if chrom in plan.contigs))
    return store, facet, inferred, plan, rows_per_chrom, readable, files


def resolve_inputs(probe_catalog: str | None, pair_catalog: str | None) -> str | None:
    """`facets.resolve_inputs`: one digest of the manifests `resolve_ref` read rows with, the indel probes
    (`probe_catalog`) and the SNV allele pairs (`pair_catalog`), each `probes.catalog_digest` or None
    where none applied. None when neither did: the rows then depend on the collection and the
    `RESOLVE_VERSION` alone."""
    if probe_catalog is None and pair_catalog is None:
        return None
    text = json.dumps({"pair_catalog": pair_catalog, "probe_catalog": probe_catalog}, sort_keys=True)
    return hashlib.sha256(text.encode()).hexdigest()[:16]


def _infer_from_rows(store: ReferenceStore, loaded: Loaded, facet: dict, candidates: list[str]) -> RowsInference | None:
    """The facet's assembly from its own rows (F9), for a facet that states neither a label nor contig lengths.

    None when the facet needs no inference (it states one or the other). Raises `ReferenceMismatchError`
    when it needs one and its rows do not settle it, with the scores, rather than reading an unchecked
    reference. Only array rows are scored (`sample_snv_rows`: no `source_ref`, which on a facet as
    loaded is `schema.array_row`): for a row whose source stated its REF, `ref_check` would then confirm
    the very comparison that chose its build. So no facet whose rows state their REF is inferred
    (`_states_ref`): a VCF, a VCF with no meta lines too, which states no version (RM314), and any other
    format whose every row states it. `_plan` then refuses one that states neither lengths nor an
    assembly for that, rather than inference for scoring none of its rows.
    """
    stated_lengths = any(entry["length"] is not None for entry in facet["header_contigs"] or [])
    if facet["assembly_label"] is not None or stated_lengths or _states_ref(loaded, facet):
        return None
    sample = sample_snv_rows(loaded.calls)
    bases = {digest: _bases_at(store, digest, sample, f"facet {facet['facet_id']}") for digest in candidates}
    inference = infer_assembly_from_rows(sample, bases, {digest: store.assembly_label(digest) for digest in candidates})
    if not inference:
        scores = f": {inference.summary()}" if inference.shares else ""
        raise ReferenceMismatchError(
            f"facet {facet['facet_id']}: the facet states neither contig lengths nor an assembly, and its rows do not "
            f"settle one ({inference.reason}){scores}"
        )
    return inference


def _states_ref(loaded: Loaded, facet: dict) -> bool:
    """Whether the facet's source states the REF of its rows: a facet the VCF loader read (every record
    has a REF, and a VCF of blocks alone has no row to tell by), or one with rows, every one stating
    it (no `schema.array_row`). `resolve_ref` reads a facet as loaded, whose `source_ref` no step has
    cleared, so the marker's fallback, where a migrated row has none, is exact here."""
    if facet["format_id"] in VCF_FORMATS:
        return True
    rows, arrays = loaded.calls.select(pl.len(), array_row().sum()).collect().row(0)
    return rows > 0 and arrays == 0


def _check_strand(store: ReferenceStore, loaded: Loaded, facet: dict, digest: str) -> StrandResult | None:
    """The strand an array facet's genotypes are on (F13), from the same row sample F9 scores, against
    the collection REF is read from. None for a facet whose source states its REF (`_states_ref`)."""
    if _states_ref(loaded, facet):
        return None
    sample = sample_snv_rows(loaded.calls)
    if sample.is_empty():
        return None
    return check_strand(sample, _bases_at(store, digest, sample, f"facet {facet['facet_id']}"))


def _bases_at(store: ReferenceStore, digest: str, sample: pl.DataFrame, subject: str) -> pl.Series:
    """The collection's base at each sampled row: null on a contig it lacks or names twice, `""` past its end.

    Every contig it reads is checked intact first (RM375): the build inference scores the sample against each
    candidate collection, and a damaged one moves the scores whether or not it is chosen, so it refuses
    (`DamagedReferenceError`, after `subject`) rather than being scored or left out."""
    by_canonical: dict[str, list[Contig]] = {}
    for contig in store.contigs(digest):
        by_canonical.setdefault(canonical_chrom(contig.name), []).append(contig)
    keyed = sample.select("chrom", "pos").with_row_index("_row")
    sampled = sorted(chrom for chrom in keyed["chrom"].unique().to_list() if len(by_canonical.get(chrom, [])) == 1)
    store.require_intact({chrom: by_canonical[chrom][0] for chrom in sampled}, f"{subject}: collection {digest}")
    parts = []
    for chrom in sorted(keyed["chrom"].unique().to_list()):
        matches = by_canonical.get(chrom, [])
        if len(matches) != 1:
            continue
        rows = keyed.filter(pl.col("chrom") == chrom)
        start, end = _span(pl.col("pos"), pl.lit(1))
        spans = rows.with_columns(start.alias("_start"), end.alias("_end"))
        read = _read(spans, store, matches[0]).fill_null("")
        parts.append(rows.select("_row").with_columns(read.alias("_base")))
    found = pl.concat(parts) if parts else pl.DataFrame(schema={"_row": pl.UInt32, "_base": pl.String})
    return keyed.select("_row").join(found, on="_row", how="left", maintain_order="left")["_base"]


def _store_for(reference: "ReferenceStore | Path | str | None") -> tuple[ReferenceStore, str | None]:
    """The store to read, and the collection to use when `reference` was one FASTA file."""
    if isinstance(reference, ReferenceStore):
        return reference, None
    if reference is None:
        return ReferenceStore.open(), None
    path = Path(reference)
    if RefgetStore.store_exists(str(path)):
        return ReferenceStore.open(path), None
    if path.is_file():
        store = ReferenceStore.open()
        return store, store.add_fasta(path)
    raise FileNotFoundError(f"{path}: neither a reference store nor a FASTA file")


def _plan(store: ReferenceStore, digest: str, facet: dict, rows_per_chrom: dict[str, int]) -> _Plan:
    """Check every contig the facet's calls use against one collection."""
    label = store.assembly_label(digest)
    by_canonical = store.contigs_by_chrom(digest)
    stated: dict[str, list[dict]] = {}
    for entry in facet["header_contigs"] or []:
        if entry["length"] is not None:
            stated.setdefault(header_chrom(entry["name"], facet["contig_map"]), []).append(entry)

    facet_label = facet["assembly_label"]
    checks: dict[str, ContigCheck] = {}
    chosen: dict[str, Contig] = {}
    detail: dict[str, str] = {}
    refusal = None
    for chrom in rows_per_chrom:
        matches = by_canonical.get(chrom, [])
        if not matches:
            checks[chrom] = ContigCheck.NOT_IN_REFERENCE
            continue
        if len(matches) > 1:
            checks[chrom] = ContigCheck.AMBIGUOUS
            detail[chrom] = " and ".join(sorted(contig.name for contig in matches))
            continue
        contig = matches[0]
        chosen[chrom] = contig
        if chrom in stated:
            lengths = {entry["length"] for entry in stated[chrom]}
            md5s = {entry["md5"].lower() for entry in stated[chrom] if entry["md5"]}
            if lengths != {contig.length}:
                checks[chrom] = ContigCheck.LENGTH_MISMATCH
                detail[chrom] = f"length stated {', '.join(map(str, sorted(lengths)))}, reference {contig.length}"
            elif md5s and md5s != {contig.md5}:
                checks[chrom] = ContigCheck.MD5_MISMATCH
                detail[chrom] = f"md5 stated {', '.join(sorted(md5s))}, reference {contig.md5}"
            else:
                checks[chrom] = ContigCheck.LENGTH
            if checks[chrom] is not ContigCheck.LENGTH and chrom in AUTOSOMES and refusal is None:
                refusal = f"contig {chrom}: {checks[chrom].value} ({detail[chrom]}), so the reference is another assembly"
        elif facet_label is not None and label is not None and facet_label == label:
            unverifiable = chrom in LABEL_UNVERIFIABLE.get(label, frozenset())
            checks[chrom] = ContigCheck.LABEL_UNVERIFIABLE if unverifiable else ContigCheck.LABEL
        else:
            checks[chrom] = ContigCheck.UNVERIFIED
    readable = sum(rows_per_chrom[chrom] for chrom, check in checks.items() if check in _READABLE)
    if refusal is None and rows_per_chrom and readable == 0:
        if facet_label is not None and label is not None and facet_label != label:
            refusal = f"the facet's assembly is {facet_label} and the reference is {label}"
        elif not stated and facet_label is None:
            refusal = "the facet states neither contig lengths nor an assembly, so no reference can be shown to be its own"
        elif not stated and label is None:
            refusal = "the facet states no contig lengths and the reference's assembly is unknown (add_fasta(…, assembly_label=…))"
        else:
            refusal = "no contig of the facet's calls could be matched with the reference"
    return _Plan(digest, label, checks, chosen, detail, refusal, readable)


def _choose(plans: list[_Plan], facet_id: str, explicit: bool) -> _Plan:
    usable = [plan for plan in plans if plan.refusal is None]
    if not usable:
        reasons = "; ".join(f"{plan.digest}: {plan.refusal}" for plan in plans)
        raise ReferenceMismatchError(f"facet {facet_id}: no reference collection fits ({reasons})")
    if explicit:
        return usable[0]
    best = max(plan.readable_rows for plan in usable)
    top = [plan for plan in usable if plan.readable_rows == best]
    if len(top) > 1:
        raise ReferenceMismatchError(
            f"facet {facet_id}: {len(top)} collections fit equally ({', '.join(plan.digest for plan in top)}); pass collection= to choose"
        )
    return top[0]


def _contig_warnings(plan: _Plan, rows_per_chrom: dict[str, int]) -> list[str]:
    """One line per kind of contig that will not be read, with its rows and contig names, and one for the
    scaffolds read under the reference's other name for them (F19)."""
    grouped: dict[ContigCheck, list[str]] = {}
    for chrom, check in plan.checks.items():
        if check not in _READABLE:
            grouped.setdefault(check, []).append(chrom)
    explain = {
        ContigCheck.NOT_IN_REFERENCE: "contig(s) the reference does not have",
        ContigCheck.AMBIGUOUS: "contig(s) the reference names twice",
        ContigCheck.LENGTH_MISMATCH: "contig(s) whose stated length differs from the reference",
        ContigCheck.MD5_MISMATCH: "contig(s) whose stated md5 differs from the reference",
        ContigCheck.LABEL_UNVERIFIABLE: f"contig(s) the {plan.label} label cannot vouch for without a stated length",
        ContigCheck.UNVERIFIED: "contig(s) with no stated length and no agreeing assembly label",
    }
    lines = []
    for check in ContigCheck:
        names = sorted(grouped.get(check, []), key=lambda name: (CONTIG_RANK.get(name, len(CONTIG_RANK)), name))
        if not names:
            continue
        rows = sum(rows_per_chrom[name] for name in names)
        per_contig = check in _MISMATCHES
        shown = ", ".join(
            f"{name} ({rows_per_chrom[name]} rows; {plan.detail[name]})" if per_contig else f"{name} ({plan.detail[name]})" if name in plan.detail else name
            for name in names[:10]
        )
        more = f" and {len(names) - 10} more" if len(names) > 10 else ""
        lines.append(f"{rows} row(s) left with REF unread, on {explain[check]}: {shown}{more}")
    aliased = sorted(
        (chrom, contig.name)
        for chrom, contig in plan.contigs.items()
        if plan.checks.get(chrom) in _READABLE and chrom not in _REF_SPAN_FOR and canonical_chrom(contig.name) != chrom
    )
    if aliased:
        rows = sum(rows_per_chrom[chrom] for chrom, _ in aliased)
        shown = ", ".join(f"{chrom} as {name}" for chrom, name in aliased[:10])
        more = f" and {len(aliased) - 10} more" if len(aliased) > 10 else ""
        lines.append(f"{rows} row(s) read on scaffold(s) the reference names otherwise, as NCBI's assembly report pairs them: {shown}{more}")
    return lines


def _span(pos: pl.Expr, length: pl.Expr) -> tuple[pl.Expr, pl.Expr]:
    """1-based `pos` and a REF length as the store's 0-based half-open `[start, end)`."""
    start = pos.cast(pl.Int64) - 1
    return start, start + length.cast(pl.Int64)


def _read(rows: pl.DataFrame, store: ReferenceStore, contig: Contig) -> pl.Series:
    """The reference bases over each row's `_start`/`_end`, null where the span leaves the contig."""
    inside = (pl.col("_start") >= 0) & (pl.col("_end") <= contig.length) & (pl.col("_end") > pl.col("_start"))
    spans = rows.filter(inside).select("_start", "_end").unique().sort("_start", "_end")
    bases = store.fetch(contig, list(zip(spans["_start"].to_list(), spans["_end"].to_list())))
    table = spans.with_columns(pl.Series("_bases", bases, dtype=pl.String))
    return rows.select("_start", "_end").join(table, on=["_start", "_end"], how="left", maintain_order="left")["_bases"]


def _resolve_rows(
    rows: pl.DataFrame,
    store: ReferenceStore,
    contig: Contig,
    counts: Counter[str],
    withhold: bool = False,
    concatenated: bool = False,
    codes: "_Codes | None" = None,
    pairs: "_Codes | None" = None,
    spanned: bool = False,
) -> pl.DataFrame:
    """One contig's rows with REF read; `counts` gathers the outcome per reason. `withhold`: the facet's
    strand is mixed (F13), so array rows whose genotype is not strand-safe get no `alts` or `gt`.
    `concatenated`: the format writes an indel genotype as its two allele sequences back to back (F4).
    `codes`: the manifests' indel probes an `I`/`D` row is resolved against (RM281). `pairs`: the
    manifests' SNV allele pairs a mixed facet's withheld rows are read against (RM281). `spanned`: the
    format states each row's REF span and spells its alleles as sequences (`SPANNED_GENOTYPES`)."""
    if rows.is_empty():
        return rows
    rows = _anchor_points(rows, store, contig, counts, spanned)
    # An empty source REF is an insertion point (`_anchor_points` read its anchor): no REF bases to compare.
    is_vcf = pl.col("source_ref").is_not_null() & (pl.col("source_ref") != EMPTY_ALLELE)
    called = pl.col("gt_alleles").list.drop_nulls()
    single_bases = pl.col("gt_alleles").list.eval(pl.element().is_null() | pl.element().is_in(_BASES)).list.all()
    # A spanned row (Genos) is read over the span it states, its alleles any sequence; an insertion site
    # has its span by now, the anchor base.
    stated_span = pl.lit(spanned) & pl.col("end_pos").is_not_null()
    sequences = pl.col("gt_alleles").list.eval(pl.element().is_null() | pl.element().str.contains(_SEQUENCE_ALLELE)).list.all()
    alleles_ok = pl.when(stated_span).then(sequences).otherwise(single_bases)
    array_ok = pl.col("source_ref").is_null() & pl.col("gt_alleles").is_not_null() & (called.list.len() > 0) & alleles_ok
    array_length = pl.when(stated_span).then(pl.col("end_pos").cast(pl.Int64) - pl.col("pos").cast(pl.Int64) + 1).otherwise(pl.lit(1))
    length = pl.when(is_vcf).then(pl.col("source_ref").str.len_chars()).when(array_ok).then(array_length).otherwise(None)
    start, end = _span(pl.col("pos"), length)
    work = rows.with_row_index("_row").with_columns(start.alias("_start"), end.alias("_end"), is_vcf.alias("_vcf"), array_ok.alias("_array"))
    work = work.with_columns(pl.when(pl.col("_start").is_not_null()).then(_read(work, store, contig)).otherwise(None).alias("_bases"))
    work = _split_concatenated(work, store, contig, counts, withhold) if concatenated else work.with_columns(
        *[pl.lit(None, dtype=CALLS[name]).alias(f"_split_{name}") for name in ("ref", "alts", "gt", "end_pos")]
    )
    work = _resolve_codes(work, store, contig, counts, codes)

    vcf = work.filter(pl.col("_vcf"))
    if vcf.height:
        _count_vcf(vcf, counts)
    # A spanned insertion site left unanchored (nothing called, no insertion, past the contig) was
    # counted by `_anchor_points`, under its own reason.
    unanchored_point = pl.lit(spanned) & pl.col("end_pos").is_null()
    array_rows = work.filter(~pl.col("_vcf") & pl.col("source_ref").is_null() & ~unanchored_point)
    if array_rows.height:
        _count_array_unreadable(array_rows, counts)

    agree = pl.col("source_ref").str.to_uppercase() == pl.col("_bases")
    work = work.with_columns(
        # `ref` is null on input (a facet already read is refused) but on an anchored insertion point.
        pl.coalesce("_bases", "_split_ref", "ref").alias("ref"),
        pl.when(pl.col("_vcf") & pl.col("_bases").is_not_null())
        .then(
            pl.when(agree)
            .then(pl.lit(RefCheck.MATCH.value))
            .when(_states_no_base(pl.col("source_ref")))
            .then(pl.lit(RefCheck.UNSTATED.value))
            .otherwise(pl.lit(RefCheck.MISMATCH.value))
        )
        .otherwise(pl.col("ref_check").cast(pl.String))
        .cast(CALLS["ref_check"])
        .alias("ref_check"),
    )
    work = _derive_array_alleles(work, counts, withhold, pairs)
    split = pl.col("_split_ref").is_not_null()
    work = work.with_columns(
        *[pl.when(split).then(pl.col(f"_split_{name}")).otherwise(pl.col(name)).alias(name) for name in ("alts", "gt", "end_pos")],
        # A row a concatenated genotype split takes alleles no file wrote: a kept list has nothing to follow.
        # Only an array's row is so split, and an array has no INFO or FORMAT, so no load keeps one there.
        *extra_lists_withheld(work.schema, split),
    )
    return work.select(calls_columns(work))


_ANCHORED = ("pos", "end_pos", "ref", "ref_check", "alts", "gt_alleles", "source_alleles")
"""The columns `_anchor_points` rewrites on an insertion point it anchors."""


def _anchor_points(rows: pl.DataFrame, store: ReferenceStore, contig: Contig, counts: Counter[str], spanned: bool) -> pl.DataFrame:
    """Insertion points given VCF's anchor base, read from the reference.

    An insertion point is a row over no reference base: `source_ref` empty (CGI's native files, a
    CASAVA indel table), or, in a spanned format (`SPANNED_GENOTYPES`: Genos), a row with no `end_pos`.
    Every loader places it at the base before the point (1-based `pos = begin` of a zero-length 0-based
    locus), where VCF puts the anchor, so the anchor is the reference base at `pos`, prefixed onto every
    allele. A point before a contig's first base (`pos` 0) has no base before: VCF's rule takes the base
    after, appended to every allele, at `pos` 1. The row gets `end_pos` (the anchor's position) and its
    alleles in `gt_alleles`, `alts` and `source_alleles` anchored in place, so `gt` and the vectors stay
    indexed; a partly called allele (`?A`) gets the anchor too and stays one. A row with a source REF
    gets `ref` (the anchor) and `ref_check` null: the source wrote no base to compare. A Genos row gets
    REF from the span like any spanned row, after this. A point where no haplotype was called (`gt_alleles`
    all null: CGI's zero-length no-calls) has no allele to anchor, and REF with no ALT would state a
    no-call at the anchor base; it is left as loaded, counted. A point whose every called haplotype is
    the empty allele (CGI `""/""` and `""/?`, Genos `-/-`) says nothing is inserted there: evidence about
    the gap between two bases, not about the base before it. Anchored it would read `REF=X`, no ALT,
    `0/0`, a hom-ref call at that base the source never made, beside whatever the source did call
    there. No frame carries a statement about a gap without a genotype at a base (a `calls` row at `pos`
    is one, and a block spans bases), so it is left as loaded, counted apart. A point with an inserted
    allele on any haplotype is anchored: there the `0` is the haplotype without the insertion.
    """
    point = (pl.col("source_ref") == EMPTY_ALLELE).fill_null(False)
    if spanned:
        point = point | (pl.col("source_ref").is_null() & pl.col("end_pos").is_null() & pl.col("gt_alleles").is_not_null())
    indexed = rows.with_row_index("_p")
    targets = indexed.filter(point)
    if targets.is_empty():
        return rows
    called = pl.col("gt_alleles").list.drop_nulls()
    any_called = (called.list.len() > 0).fill_null(False)
    # Every called haplotype the empty allele: "no insertion here", which says nothing about the base before.
    no_insertion = any_called & called.list.eval(pl.element() == EMPTY_ALLELE).list.all().fill_null(False)
    counts["point_no_call"] += targets.filter(~any_called).height
    counts["point_no_insertion"] += targets.filter(no_insertion).height
    targets = targets.filter(any_called & ~no_insertion)
    inside = targets.filter(pl.col("pos").cast(pl.Int64) <= contig.length)
    counts["point_outside"] += targets.height - inside.height
    if inside.is_empty():
        return rows
    # The anchor: the base at 1-based `pos`, 0-based [pos - 1, pos); before the first base, base 1.
    starts = [max(pos, 1) - 1 for pos in inside["pos"].to_list()]
    spans = sorted(set(starts))
    bases = dict(zip(spans, store.fetch(contig, [(start, start + 1) for start in spans])))
    found: dict[str, list] = {"_p": [], **{f"_a_{name}": [] for name in _ANCHORED}}
    for (index, pos, source_ref, alts, gt_alleles, source_alleles), start in zip(
        inside.select("_p", "pos", "source_ref", "alts", "gt_alleles", "source_alleles").iter_rows(), starts
    ):
        anchor = bases[start]
        before = pos >= 1
        at = max(pos, 1)
        counts["point_anchored"] += 1
        counts["point_at_start"] += not before
        values = (
            index, at, at, anchor if source_ref is not None else None, None,
            _with_anchor(alts, anchor, before), _with_anchor(gt_alleles, anchor, before), _with_anchor(source_alleles, anchor, before),
        )  # fmt: skip
        for name, value in zip(found, values):
            found[name].append(value)
    fixed = pl.DataFrame(found, schema={"_p": pl.UInt32, **{f"_a_{name}": CALLS[name] for name in _ANCHORED}})
    hit = pl.col("_hit")
    joined = indexed.join(fixed.with_columns(pl.lit(True).alias("_hit")), on="_p", how="left", maintain_order="left")
    return joined.with_columns(
        *[pl.when(hit.fill_null(False)).then(pl.col(f"_a_{name}")).otherwise(pl.col(name)).alias(name) for name in _ANCHORED]
    ).select(rows.columns)


def _with_anchor(alleles: list[str | None] | None, anchor: str, before: bool) -> list[str | None] | None:
    """Each allele with the anchor base written before it (after it, at a contig's start); null stays null."""
    if alleles is None:
        return None
    return [None if allele is None else (anchor + allele if before else allele + anchor) for allele in alleles]


def _split_concatenated(work: pl.DataFrame, store: ReferenceStore, contig: Contig, counts: Counter[str], withhold: bool) -> pl.DataFrame:
    """Living DNA's indel genotypes (F4) split against the reference.

    The text is two allele sequences back to back (`CCA`), split nowhere by the source. A split is
    taken when it is the only one, of all the points where both pieces start with the same base (VCF's
    padding base), at which one piece equals the reference over its own span from `pos`. Several such
    splits (a repeat: `AAAA` over `AAA…` fits `A/AAA`, `AA/AA` and `AAA/A`) or none leave the row as
    loaded, counted. A split row gets `gt_alleles`, in the order written. It gets `ref`, `alts`, `gt`
    and `end_pos` only when exactly one of its two alleles equals the reference over its own span: a
    biallelic site's REF is one of its alleles, so the other is ALT. Where both do (`C/CA` over
    `CA…`: an insertion of A and a deletion of A fit alike), or the call is homozygous (`CA/CA` shows
    one of the site's two alleles, so REF's span, and whether the call is reference, is unknown), REF
    stays unread. In a facet of mixed strand (F13) nothing is split. Returns `work` with `gt_alleles`
    filled where split, and `_split_ref`, `_split_alts`, `_split_gt`, `_split_end_pos` set where REF is known.
    """
    target = (
        pl.col("source_ref").is_null() & pl.col("gt_alleles").is_null() & pl.col("source_gt").str.contains(_CONCATENATED)
    ).fill_null(False)
    rows = work.filter(target).select("_row", "pos", "source_gt")
    split_columns: dict[str, list] = {"_row": [], "_gt_alleles": [], "_split_ref": [], "_split_alts": [], "_split_gt": [], "_split_end_pos": []}
    if rows.height and withhold:
        counts["concat_mixed_strand"] += rows.height
    elif rows.height:
        texts = rows["source_gt"].to_list()
        starts = [pos - 1 for pos in rows["pos"].to_list()]
        spans = [(start, min(start + len(text), contig.length)) for start, text in zip(starts, texts)]
        inside = [index for index, (start, stop) in enumerate(spans) if stop > start]
        windows = [""] * len(texts)
        for index, bases in zip(inside, store.fetch(contig, [spans[index] for index in inside])):
            windows[index] = bases
        for row, pos, text, window in zip(rows["_row"].to_list(), rows["pos"].to_list(), texts, windows):
            fits = [
                (text[:k], text[k:])
                for k in range(1, len(text))
                if text[0] == text[k] and window.startswith((text[:k], text[k:]))
            ]
            if len(fits) != 1:
                counts["concat_several" if fits else "concat_no_fit"] += 1
                continue
            first, second = fits[0]
            matches = [allele for allele in (first, second) if window.startswith(allele)]
            ref = None
            if first == second:
                counts["concat_homozygous"] += 1
            elif len(matches) == 2:
                counts["concat_repeat"] += 1
            else:
                counts["concat_resolved"] += 1
                ref = matches[0]
            alt = next((allele for allele in (first, second) if allele != ref), None)
            for name, value in zip(
                split_columns,
                (row, [first, second], ref, None if ref is None else [alt], None if ref is None else [int(a != ref) for a in (first, second)], None if ref is None else pos + len(ref) - 1),
            ):
                split_columns[name].append(value)
    found = pl.DataFrame(
        split_columns,
        schema={
            "_row": pl.UInt32,
            "_gt_alleles": CALLS["gt_alleles"],
            "_split_ref": CALLS["ref"],
            "_split_alts": CALLS["alts"],
            "_split_gt": CALLS["gt"],
            "_split_end_pos": CALLS["end_pos"],
        },
    )
    return work.join(found, on="_row", how="left", maintain_order="left").with_columns(
        pl.coalesce("gt_alleles", "_gt_alleles").alias("gt_alleles")
    ).drop("_gt_alleles")


CODES = ["I", "D"]
"""An array's indel genotype letters: `I` the allele with the inserted bases, `D` the one without."""

_CODE_NAMES = ("ref", "alts", "gt", "end_pos", "gt_alleles")


@dataclass(frozen=True)
class _Codes:
    """The indel probes a facet's `I`/`D` rows are resolved against, or why there are none."""

    catalog: pl.DataFrame | None
    manifests: tuple[Manifest, ...]
    absent: str | None
    """Why `catalog` is None, for the warning; None also when the facet has no code rows at all."""
    unverified: str | None = None
    """Why the facet's chip has every code row withheld (`ID_CALIBRATION`): its I/D orientation is not
    verified, or its per-probe table lists no probe yet. None when rows may resolve, or there are none."""
    orientation: Mapping[str, IdOrientation] | None = None
    """The chip's per-probe orientation table (`probes.id_orientation`) where `ID_CALIBRATION` resolves
    it per probe; None for a chip resolved chip-wide."""
    unlisted: str | None = None
    """Why a code row whose rsid the per-probe table does not list is withheld."""

    @property
    def digest(self) -> str | None:
        if not self.manifests:
            return None
        return catalog_digest(list(self.manifests), orientation_digest(self.orientation) if self.orientation is not None else None)


def _code_catalog(loaded: Loaded, facet: dict, label: str | None) -> _Codes:
    """The configured manifests' indel probes on the facet's assembly, read only when it has `I`/`D` rows
    its chip may resolve: chip-wide, or per probe where its orientation table lists any probe."""
    if facet["vcf_version"] is not None:
        return _Codes(None, (), None)
    code = pl.col("source_ref").is_null() & pl.col("gt_alleles").list.eval(pl.element().is_in(CODES)).list.any()
    if not loaded.calls.select(code.fill_null(False).any()).collect().item():
        return _Codes(None, (), None)
    chip = facet["chip"]
    calibration = id_calibration(chip)
    if calibration.mode is IdGate.WITHHELD:
        return _Codes(None, (), None, unverified=calibration.evidence if chip is None else f"{chip}: {calibration.evidence}")
    orientation, unlisted = None, None
    if calibration.mode is IdGate.PER_PROBE:
        orientation = id_orientation(chip)
        unlisted = f"{chip} is read per probe, and no WGS evidence of this probe's orientation is in its table (id_orientation.json"
        if not orientation:
            # Nothing listed: every row is withheld, and no manifest is read, as for a withheld chip.
            return _Codes(None, (), None, unverified=f"{unlisted}, which lists no probe of {chip} yet); {calibration.evidence}")
        unlisted += f", {len(orientation)} probe(s) of {chip} listed)"
    if label is None:
        return _Codes(None, (), "the reference's assembly is unknown, so no manifest's build can be matched with it", orientation=orientation, unlisted=unlisted)
    catalog, manifests = indel_catalog(label)
    if not manifests:
        return _Codes(None, (), f"no manifest with indel probes on {label} is configured (JUST_VCF_MANIFESTS_DIR)", orientation=orientation, unlisted=unlisted)
    return _Codes(catalog, tuple(manifests), None, orientation=orientation, unlisted=unlisted)


def _pair_catalog() -> _Codes:
    """The configured manifests' SNV allele pairs on the plus strand, for a mixed-strand facet (RM281)."""
    catalog, manifests = snv_catalog()
    if not manifests:
        return _Codes(None, (), "no manifest is configured (JUST_VCF_MANIFESTS_DIR)")
    return _Codes(catalog, tuple(manifests), None)


_PALINDROMIC = [["A", "T"], ["C", "G"]]


def _read_by_pair(work: pl.DataFrame, catalog: pl.DataFrame, counts: Counter[str]) -> pl.DataFrame:
    """A mixed facet's withheld rows read by their probe's two alleles on the plus strand (RM281).

    A row is matched with a manifest SNV probe by an rsid among its `ids`, on the same contig, and read
    only when the probe's pair holds the row's reference base (so the pair is on the facet's own plus
    strand) and is not its own complement (`A/T`, `C/G`, which read alike on both strands). Called
    alleles all in the pair: the row is on the forward strand, and its alleles are derived as written.
    All in the pair's complement: it is on the minus strand, and `gt_alleles` is complemented before
    they are derived; `source_gt` keeps what the export wrote. Anything else stays withheld, counted.
    Returns `work` with `_withheld` cleared on the rows read.
    """
    rows = work.filter(pl.col("_withheld").is_not_null()).select("_row", "chrom", "ids", "gt_alleles", "ref")
    if rows.is_empty():
        return work
    pairs = catalog.filter(pl.col("chrom") == rows["chrom"][0]).select("rsid", "plus")
    matched = (
        rows.select("_row", pl.col("ids").list.unique().alias("rsid")).explode("rsid", empty_as_null=False)
        .join(pairs, on="rsid", how="inner")
        .group_by("_row").agg(pl.col("plus").unique())
        .filter(pl.col("plus").list.len() == 1)
        .with_columns(pl.col("plus").list.first())
    )  # fmt: skip
    called = pl.col("gt_alleles").list.drop_nulls()
    complement = pl.col("plus").list.eval(pl.element().replace_strict(COMPLEMENT, default=None))
    decision = (
        pl.when(pl.col("plus").is_null()).then(pl.lit("no_probe"))
        .when(pl.col("plus").is_in(_PALINDROMIC)).then(pl.lit("palindromic"))
        .when(~pl.col("plus").list.contains(pl.col("ref"))).then(pl.lit("ref_outside"))
        .when(called.list.set_difference(pl.col("plus")).list.len() == 0).then(pl.lit("forward"))
        .when(called.list.set_difference(complement).list.len() == 0).then(pl.lit("minus"))
        .otherwise(pl.lit("neither"))
    )  # fmt: skip
    decided = rows.join(matched, on="_row", how="left").select("_row", decision.alias("_pair"))
    for name, count in decided.group_by("_pair").len().iter_rows():
        counts[f"pair_{name}"] += count
    flipped = pl.col("gt_alleles").list.eval(pl.element().replace_strict(COMPLEMENT, default=None))
    work = work.join(decided, on="_row", how="left", maintain_order="left")
    return work.with_columns(
        pl.when(pl.col("_pair") == "minus").then(flipped).otherwise(pl.col("gt_alleles")).alias("gt_alleles"),
        pl.when(pl.col("_pair").is_in(["forward", "minus"])).then(None).otherwise(pl.col("_withheld")).alias("_withheld"),
    ).drop("_pair")


def _pair_warnings(counts: Counter[str], pairs: _Codes | None) -> list[str]:
    """What the manifests' allele pairs read of a mixed facet's withheld rows."""
    if pairs is None:
        return []
    asked = sum(counts[f"pair_{name}"] for name in ("forward", "minus", "palindromic", "ref_outside", "neither", "no_probe"))
    if not pairs.manifests:
        return [f"strand of withheld rows not read by probe: {pairs.absent}"]
    if not asked:
        return []
    used = ", ".join(manifest.descriptor for manifest in pairs.manifests)
    return [
        f"of {asked} array row(s) withheld for the facet's mixed strand, {counts['pair_forward'] + counts['pair_minus']} read by their "
        f"probe's two alleles on the plus strand ({used}, matched by rsid): {counts['pair_forward']} on the forward strand, "
        f"{counts['pair_minus']} on the minus strand and complemented; still withheld: {counts['pair_palindromic']} on A/T or C/G "
        f"probes, {counts['pair_ref_outside']} whose reference base is not one of the probe's alleles, {counts['pair_neither']} "
        f"carrying neither the pair nor its complement, {counts['pair_no_probe']} with no probe (or an rsid with two pairs)"
    ]


def _resolve_codes(work: pl.DataFrame, store: ReferenceStore, contig: Contig, counts: Counter[str], codes: _Codes | None) -> pl.DataFrame:
    """Array rows whose genotype is `I`/`D` codes, resolved against a manifest's indel probe (RM281).

    A row is matched with a probe by an rsid among its `ids`, on the same contig. The probe's site is
    located in the reference by its flanks (`locate_indel`) and spelled with REF starting at the row's
    `pos` (`place_indel`), REF read from the reference: `I` is the longer of the site's two alleles and
    `D` the shorter. The row gets `ref`, `alts` (the called alleles other than REF, as for any array
    row), `gt`, `end_pos`, and `gt_alleles` spelled as the sequences; `source_gt` keeps the codes. A row
    whose rsids name no probe or more than one site, or whose site is not located or cannot be spelled
    at its position, is left as loaded, each reason counted.

    The chip's gate (`probes.ID_CALIBRATION`) comes first. A chip resolved chip-wide reads every row as
    written. A chip resolved per probe reads a row only when its rsid is in the chip's orientation table
    (`probes.id_orientation`): `same` as written, `flipped` with `I` and `D` swapped before the probe
    reads them (counted), and only through the probes of the rsids the table lists; a row the table does
    not list is left as loaded, counted `id_orientation_unverified`, and one whose rsids the table lists
    both ways likewise, under its own reason. A chip withheld, or read per probe with nothing listed, has every code row left as loaded,
    counted `id_orientation_unverified`. Returns `work` with the `_split_*` slots filled for the rows
    resolved here, and their `gt_alleles` replaced.
    """
    is_code = pl.col("source_ref").is_null() & pl.col("gt_alleles").list.eval(pl.element().is_in(CODES)).list.any().fill_null(False)
    only_codes = pl.col("gt_alleles").list.eval(pl.element().is_null() | pl.element().is_in(CODES)).list.all()
    rows = work.filter(is_code).select("_row", "chrom", "pos", "ids", "gt_alleles", only_codes.alias("_only"))
    found = _code_slots()
    if rows.height:
        counts["code_rows"] += rows.height
        counts["code_mixed"] += rows.filter(~pl.col("_only")).height
        rows = rows.filter(pl.col("_only"))
        flipped: set[int] = set()
        if codes is not None and codes.unverified is None and codes.orientation is not None:
            rows, flipped = _orient_code_rows(rows, codes.orientation, counts)
        if codes is not None and codes.unverified is not None:
            counts["code_id_orientation_unverified"] += rows.height
        elif codes is None or codes.catalog is None:
            counts["code_no_manifest"] += rows.height
        elif rows.height:
            probes = codes.catalog.filter(pl.col("chrom") == rows["chrom"][0])
            _resolve_code_rows(rows, probes, store, contig, counts, found)
            counts["code_resolved_flipped"] += len(flipped & set(found["_row"]))
    resolved = pl.DataFrame(found, schema=_CODE_SLOTS)
    work = work.join(resolved.drop("_code_rsid"), on="_row", how="left", maintain_order="left")
    return work.with_columns(
        *[pl.coalesce(f"_split_{name}", f"_code_{name}").alias(f"_split_{name}") for name in ("ref", "alts", "gt", "end_pos")],
        pl.when(pl.col("_code_gt_alleles").is_not_null()).then(pl.col("_code_gt_alleles")).otherwise(pl.col("gt_alleles")).alias("gt_alleles"),
    ).drop([f"_code_{name}" for name in _CODE_NAMES])


_CODE_SLOTS = {"_row": pl.UInt32, **{f"_code_{name}": CALLS[name] for name in _CODE_NAMES}, "_code_rsid": pl.String}
"""What `_resolve_code_rows` writes per row it resolves, in order: the row, its slots, and the rsid of
the probe that read it."""

_SWAP = {"I": "D", "D": "I"}


def _code_slots() -> dict[str, list]:
    return {name: [] for name in _CODE_SLOTS}


def _orient_code_rows(rows: pl.DataFrame, orientation: Mapping[str, IdOrientation], counts: Counter[str]) -> tuple[pl.DataFrame, set[int]]:
    """A per-probe chip's code rows by its orientation table: the rows to resolve, the codes of a
    `flipped` probe's rows swapped (`I` ↔ `D`), and which rows were swapped. A row the table does not
    list, by any rsid among its `ids`, is counted `id_orientation_unverified`; one whose rsids it lists
    both ways, `orientation_ambiguous`. Neither is returned.

    A returned row's `ids` keep only the rsids the table lists, so `_resolve_code_rows` reads it through
    their probes alone: the orientation used is the one the table holds for the probe that reads the row,
    never one rsid's orientation applied through another rsid's probe the table does not vouch for. A row
    whose listed rsids name no probe is counted `no_probe` there."""
    table = pl.DataFrame(
        {"rsid": list(orientation), "_orientation": [entry.orientation.value for entry in orientation.values()]},
        schema={"rsid": pl.String, "_orientation": pl.String},
    )
    listed = (
        rows.select("_row", pl.col("ids").list.unique().alias("rsid")).explode("rsid", empty_as_null=False)
        .join(table, on="rsid", how="inner")
        .group_by("_row").agg(pl.col("_orientation").unique(), pl.col("rsid").unique().sort().alias("_listed"))
    )  # fmt: skip
    rows = rows.join(listed, on="_row", how="left", maintain_order="left")
    length = pl.col("_orientation").list.len().fill_null(0)
    counts["code_id_orientation_unverified"] += rows.filter(length == 0).height
    counts["code_orientation_ambiguous"] += rows.filter(length > 1).height
    rows = rows.filter(length == 1).with_columns(pl.col("_orientation").list.first(), pl.col("_listed").alias("ids"))
    swap = pl.col("_orientation") == Orientation.FLIPPED.value
    flipped = set(rows.filter(swap)["_row"].to_list())
    swapped = pl.col("gt_alleles").list.eval(pl.element().replace_strict(_SWAP, default=None))
    oriented = rows.with_columns(pl.when(swap).then(swapped).otherwise(pl.col("gt_alleles")).alias("gt_alleles"))
    return oriented.drop("_orientation", "_listed"), flipped


def _resolve_code_rows(
    rows: pl.DataFrame, probes: pl.DataFrame, store: ReferenceStore, contig: Contig, counts: Counter[str], found: dict[str, list]
) -> None:
    """One contig's code rows (`_row`, `pos`, `ids`, `gt_alleles`) resolved against that contig's probes,
    the codes read as given, with no gate: appends to `found` (`_code_slots`). Shared by `_resolve_codes`,
    behind the chip's gate, and `_ungated_code_rows`, which the orientation table is learned with."""
    matched = (
        rows.select("_row", pl.col("ids").list.unique().alias("rsid")).explode("rsid", empty_as_null=False)
        .join(probes, on="rsid", how="inner")
        .group_by("_row", maintain_order=True)
        .agg(pl.struct("map_info", "left_flank", "indel_seq", "right_flank", "source_strand", "rsid").unique(maintain_order=True).alias("probes"))
    )  # fmt: skip
    by_row = dict(zip(matched["_row"].to_list(), matched["probes"].to_list()))
    located: dict[tuple, IndelSite | str] = {}
    wanted = {tuple(probe.values()) for probe_list in by_row.values() for probe in probe_list}
    spans = {key: window_for(key[0], key[1], key[2], key[3], contig.length) for key in wanted}
    keys = sorted(spans)
    windows = dict(zip(keys, store.fetch(contig, [spans[key] for key in keys]))) if keys else {}
    for key in keys:
        located[key] = locate_indel(windows[key], spans[key][0], key[1], key[2], key[3], key[4])
    for row, pos, alleles in rows.select("_row", "pos", "gt_alleles").iter_rows():
        probe_list = by_row.get(row)
        if not probe_list:
            counts["code_no_probe"] += 1
            continue
        sites = {(key, located[key]) for key in (tuple(probe.values()) for probe in probe_list)}
        good = {site for _, site in sites if isinstance(site, IndelSite)}
        if len(good) > 1:
            counts["code_ambiguous"] += 1
            continue
        if not good:
            counts[f"code_{sorted(str(site) for _, site in sites)[0]}"] += 1
            continue
        site = good.pop()
        key = min(key for key, candidate in sites if candidate == site)  # deterministic among probes of one site
        placed = place_indel(windows[key], spans[key][0], site, pos)
        if isinstance(placed, str):
            counts[f"code_{placed}"] += 1
            continue
        ref, alt = placed
        longer, shorter = (ref, alt) if site.reference_carries else (alt, ref)
        spelled = [None if code is None else (longer if code == "I" else shorter) for code in alleles]
        called = {allele for allele in spelled if allele is not None}
        counts["code_resolved"] += 1
        for name, value in zip(
            found,
            (row, ref, sorted(called - {ref}), [None if a is None else int(a != ref) for a in spelled], pos + len(ref) - 1, spelled, key[5]),
        ):
            found[name].append(value)


def _ungated_code_rows(loaded: Loaded, reference: "ReferenceStore | Path | str | None" = None) -> tuple[pl.DataFrame, Counter[str]]:
    """An array facet's `I`/`D` code rows resolved by rsid against the configured manifests' indel probes
    with the codes read as the export wrote them, whatever its chip's gate says: what
    `scripts/id_orientation.py` learns each probe's orientation from, against the same person's whole
    genome (RM281). Not a step: its rows are not a facet's.

    The reference is chosen and checked as `resolve_ref` chooses it, and the rows are read by the same
    resolution (`_resolve_code_rows`). Returns the rows resolved, one per row (`chrom`, `pos`, `end_pos`,
    `rsid` the probe's, `gt` into `[ref] + alts` with `I` read as Illumina's `I`), sorted by contig,
    position and rsid, and the counts per outcome. Raises `ValueError` for a load of several facets, or one whose assembly
    no configured manifest maps its indel probes to; `ReferenceMismatchError` as `resolve_ref` does.
    """
    facets = loaded.facets.collect()
    if facets.height != 1:
        raise ValueError(f"_ungated_code_rows takes one facet; this Loaded has {facets.height}")
    store, _, _, plan, rows_per_chrom, _, _ = _fit(loaded, facets.row(0, named=True), reference, None)
    if plan.label is None:
        raise ValueError("the reference's assembly is unknown, so no manifest's build can be matched with it")
    catalog, manifests = indel_catalog(plan.label)
    if not manifests:
        raise ValueError(f"no manifest with indel probes on {plan.label} is configured (JUST_VCF_MANIFESTS_DIR)")
    is_code = pl.col("source_ref").is_null() & pl.col("gt_alleles").list.eval(pl.element().is_in(CODES)).list.any().fill_null(False)
    only_codes = pl.col("gt_alleles").list.eval(pl.element().is_null() | pl.element().is_in(CODES)).list.all()
    rows = loaded.calls.filter(is_code & only_codes).select("chrom", "pos", "ids", "gt_alleles").collect().with_row_index("_row")
    counts: Counter[str] = Counter({"code_rows": rows.height})
    found = _code_slots()
    for chrom in sorted(chrom for chrom in rows_per_chrom if chrom is not None):
        on_contig = rows.filter(pl.col("chrom") == chrom)
        if on_contig.is_empty():
            continue
        if plan.checks.get(chrom) not in _READABLE or chrom not in plan.contigs:
            counts["code_contig_unread"] += on_contig.height
            continue
        _resolve_code_rows(on_contig, catalog.filter(pl.col("chrom") == chrom), store, plan.contigs[chrom], counts, found)
    resolved = pl.DataFrame(found, schema=_CODE_SLOTS)
    out = rows.join(resolved, on="_row", how="inner").select(
        "chrom", "pos", pl.col("_code_end_pos").alias("end_pos"), pl.col("_code_rsid").alias("rsid"), pl.col("_code_gt").alias("gt")
    )
    return out.sort("chrom", "pos", "end_pos", "rsid", maintain_order=True), counts


_NO_BASE = r"^[Nn]+$"
"""A source REF made only of `N`, any case: it states no base (F23)."""


def _states_no_base(source_ref: pl.Expr) -> pl.Expr:
    """A source REF made only of `N`: the source stated no base. `AN` states one, and is compared."""
    return source_ref.str.contains(_NO_BASE)


def _count_vcf(vcf: pl.DataFrame, counts: Counter[str]) -> None:
    read = vcf.filter(pl.col("_bases").is_not_null())
    counts["vcf_rows"] += vcf.height
    counts["vcf_outside"] += vcf.height - read.height
    same = pl.col("source_ref").str.to_uppercase() == pl.col("_bases")
    agree = read.filter(same)
    counts["vcf_match"] += agree.height
    counts["vcf_unstated"] += read.filter(~same & _states_no_base(pl.col("source_ref"))).height
    mismatched = read.filter(~same & ~_states_no_base(pl.col("source_ref")))
    counts["vcf_mismatch"] += mismatched.height
    for source, ref in mismatched.select("source_ref", "_bases").iter_rows():
        if _iupac_explains(source.upper(), ref):
            counts["vcf_mismatch_iupac"] += 1


def _iupac_explains(source: str, ref: str) -> bool:
    """Whether every base where `source` differs from `ref` is an ambiguity code covering the source base."""
    if len(source) != len(ref):
        return False
    differing = [(s, r) for s, r in zip(source, ref) if s != r]
    return bool(differing) and all(s in _IUPAC.get(r, frozenset()) for s, r in differing)


def _count_array_unreadable(rows: pl.DataFrame, counts: Counter[str]) -> None:
    counts["array_rows"] += rows.height
    if rows.filter(pl.col("_array")).height:
        counts["array_outside"] += rows.filter(pl.col("_array") & pl.col("_bases").is_null()).height
    rest = rows.filter(~pl.col("_array"))
    if not rest.height:
        return
    codes = rest["gt_alleles"].list.eval(pl.element().is_in(CODES)).list.any().fill_null(False)
    no_call = rest["gt_alleles"].is_not_null() & (rest["gt_alleles"].list.drop_nulls().list.len() == 0)
    # Rows with an I/D code are counted by `_resolve_codes`, by outcome.
    counts["array_no_call"] += int((no_call & ~codes).sum())
    counts["array_unreadable"] += int(rest["gt_alleles"].is_null().sum())


def _derive_array_alleles(work: pl.DataFrame, counts: Counter[str], withhold: bool = False, pairs: "_Codes | None" = None) -> pl.DataFrame:
    """For array rows whose base was read: `alts` the observed non-REF alleles, sorted; `gt` into `[ref] + alts`.

    With `withhold` (a mixed-strand facet, F13) a row whose genotype is not strand-safe keeps `ref` and
    gets neither, each reason counted, unless a manifest's allele pair for its probe decides its strand
    (`pairs`, `_read_by_pair`).
    """
    target = pl.col("_array") & pl.col("ref").is_not_null()
    if withhold:
        reason = withheld_reason(pl.col("gt_alleles"), pl.col("ref"))
        work = work.with_columns(pl.when(target).then(reason).otherwise(None).alias("_withheld"))
        if pairs is not None and pairs.catalog is not None:
            work = _read_by_pair(work, pairs.catalog, counts)
        for name, count in work.filter(pl.col("_withheld").is_not_null()).group_by("_withheld").len().iter_rows():
            counts[f"strand_{name}"] += count
        target = target & pl.col("_withheld").is_null()
    if not work.select(target.any()).item():
        return work
    alleles = pl.col("gt_alleles")
    work = work.with_columns(
        pl.when(target)
        .then(alleles.list.drop_nulls().list.set_difference(pl.concat_list("ref")).list.unique().list.sort())
        .otherwise(pl.col("alts"))
        .alias("alts")
    )
    # Vectorised over haplotype slots and alt positions: a slot's index is 0 when its allele is REF and
    # j + 1 when it is the j-th sorted alt (a single base, or a spanned row's sequence).
    widths = work.filter(target).select(alleles.list.len().max().alias("slots"), pl.col("alts").list.len().max().alias("alts")).row(0)
    indexes = []
    for slot in range(widths[0]):
        allele = alleles.list.get(slot, null_on_oob=True)
        index = pl.when(allele.is_null()).then(None).when(allele == pl.col("ref")).then(0)
        for position in range(widths[1]):
            index = index.when(allele == pl.col("alts").list.get(position, null_on_oob=True)).then(position + 1)
        indexes.append(index.otherwise(None).cast(pl.UInt8))
    gt = pl.concat_list(indexes).list.head(alleles.list.len())
    work = work.with_columns(pl.when(target).then(gt).otherwise(pl.col("gt")).alias("gt"))
    derived = work.filter(target)
    counts["array_read"] += derived.height
    counts["array_ref_not_acgt"] += derived.filter(pl.col("ref").str.contains("[^ACGT]")).height
    counts["array_no_ref_allele"] += derived.filter(~pl.col("gt").list.contains(0)).height
    return work


_CODE_REASONS = {
    "code_mixed": "an I/D code beside a base letter",
    "code_orientation_ambiguous": "their rsids are listed both ways in the chip's per-probe orientation table",
    "code_no_probe": "no indel probe of the manifests carries one of their rsids on their contig",
    "code_ambiguous": "their rsids name more than one indel site",
    "code_not_found": "their probe's flanks are not found in the reference near its position",
    "code_several": "their probe's flanks are found at more than one place",
    "code_strand": "their probe's flanks are found only on the strand its manifest does not give its source sequence on",
    "code_before_pos": "the site lies before their position, and no shift along a repeat brings it there",
    "code_far": "the site lies too far after their position",
    "code_window": "the site reaches past the reference read for it",
}


def _code_warnings(counts: Counter[str], codes: _Codes | None) -> list[str]:
    """One line for the I/D rows resolved, one per reason the others were left unread."""
    if not counts["code_rows"]:
        return []
    lines = []
    if codes is not None and codes.manifests:
        used = ", ".join(f"{manifest.descriptor} (sha256 {manifest.sha256[:12]}…)" for manifest in codes.manifests)
        line = (
            f"{counts['code_resolved']} of {counts['code_rows']} array row(s) with an I/D indel code resolved against the indel "
            f"probes of {used}: matched by rsid, the site located by the probe's flanks in the reference, REF read from it"
        )
        if codes.orientation is not None:
            line += (
                f"; {counts['code_resolved_flipped']} of them with I and D swapped first, their probe read the other way round "
                "in the chip's per-probe orientation table (id_orientation.json, learned from whole genomes)"
            )
        lines.append(line)
    if counts["code_id_orientation_unverified"]:
        prefix = f"{counts['code_id_orientation_unverified']} array row(s) with an I/D indel code left unread (id_orientation_unverified)"
        if codes is not None and codes.unverified is None and codes.unlisted is not None:
            lines.append(f"{prefix}: {codes.unlisted}")
        else:
            unverified = codes.unverified if codes is not None else None
            lines.append(f"{prefix}: the chip's I/D orientation against the manifests' probes is not verified; {unverified}")
    if counts["code_no_manifest"]:
        absent = codes.absent if codes is not None and codes.absent else "no manifest was given"
        lines.append(f"{counts['code_no_manifest']} array row(s) with an I/D indel code left unread: {absent}")
    for key, reason in _CODE_REASONS.items():
        if counts[key]:
            lines.append(f"{counts[key]} array row(s) with an I/D indel code left unread: {reason}")
    return lines


def _row_warnings(counts: Counter[str], digest: str, codes: _Codes | None = None, pairs: _Codes | None = None) -> list[str]:
    lines = []
    if counts["vcf_rows"]:
        line = (
            f"REF read from collection {digest} for {counts['vcf_match'] + counts['vcf_mismatch'] + counts['vcf_unstated']} of "
            f"{counts['vcf_rows']} row(s) with a source REF on readable contigs: {counts['vcf_match']} match, "
            f"{counts['vcf_mismatch']} mismatch"
        )
        if counts["vcf_mismatch_iupac"]:
            line += f" ({counts['vcf_mismatch_iupac']} of them against an IUPAC ambiguity code, which VCF writes as a concrete base)"
        if counts["vcf_unstated"]:
            line += (
                f", {counts['vcf_unstated']} with a source REF of only N, which states no base to compare "
                "(ref_check unstated, as a copy-number caller writes REF)"
            )
        lines.append(line)
    if counts["vcf_outside"]:
        lines.append(f"{counts['vcf_outside']} row(s) with a source REF reaching past their contig, or at POS 0: REF left unread")
    if counts["point_anchored"]:
        at_start = counts["point_at_start"]
        start = f" ({at_start} at a contig's start, anchored on the base after)" if at_start else ""
        lines.append(
            f"{counts['point_anchored']} insertion point(s) given their anchor base from the reference{start}: REF is that "
            "base and every allele carries it, as VCF writes an insertion; the source wrote no REF base to compare it with"
        )
    if counts["point_no_call"]:
        lines.append(f"{counts['point_no_call']} insertion point(s) with no haplotype called: REF left unread (no allele to anchor)")
    if counts["point_no_insertion"]:
        lines.append(
            f"{counts['point_no_insertion']} insertion point(s) where every called haplotype is the empty allele: REF left "
            "unread. They say nothing is inserted there, which is not a reference call at the base before; anchored, "
            "they would read as one"
        )
    if counts["point_outside"]:
        lines.append(f"{counts['point_outside']} insertion point(s) past the end of their contig: REF left unread")
    if counts["array_rows"]:
        lines.append(
            f"REF read from collection {digest} for {counts['array_read']} of {counts['array_rows']} array row(s) "
            "on readable contigs; ALT derived from the genotype against it"
        )
    reasons = {
        "array_no_call": "with no allele called (the probe's REF span is unknown)",
        "array_unreadable": "whose genotype could not be split into alleles",
        "array_outside": "past the end of their contig, or at position 0",
    }
    for key, reason in reasons.items():
        if counts[key]:
            lines.append(f"{counts[key]} array row(s) {reason}: REF left unread")
    lines += _code_warnings(counts, codes)
    lines += _pair_warnings(counts, pairs)
    split =counts["concat_resolved"] + counts["concat_homozygous"] + counts["concat_repeat"]
    if split:
        lines.append(
            f"{split} genotype(s) written as two allele sequences back to back split where exactly one split fits the "
            f"reference (both alleles start with the same base, one equals the reference over its own span): "
            f"{counts['concat_resolved']} with REF and ALT read; REF left unread on {counts['concat_homozygous']} "
            f"homozygous call(s) (one of the site's two alleles shown, so REF's span is unknown) and on "
            f"{counts['concat_repeat']} where both alleles equal the reference over their own spans (an insertion and a "
            "deletion fit alike)"
        )
    concat = {
        "concat_several": "fit the reference at more than one split (a repeat)",
        "concat_no_fit": "fit the reference at no split",
        "concat_mixed_strand": "were not split, the facet's strand being mixed",
    }
    for key, reason in concat.items():
        if counts[key]:
            lines.append(f"{counts[key]} genotype(s) written as two allele sequences back to back {reason}: left unsplit")
    if counts["array_ref_not_acgt"]:
        lines.append(f"{counts['array_ref_not_acgt']} array row(s) where the reference base is not A, C, G or T")
    withheld = {
        "strand_minus": "heterozygous rows carrying the reference base's complement and not the base (minus-strand probes)",
        "strand_neither": "heterozygous rows carrying neither the reference base nor its complement",
        "strand_undecidable": "homozygous rows and half-calls, which read differently on the two strands",
    }
    for key, reason in withheld.items():
        if counts[key]:
            lines.append(f"{counts[key]} array row(s) with alts and gt withheld, the facet's strand being mixed: {reason}")
    if counts["array_no_ref_allele"]:
        share = counts["array_no_ref_allele"] / counts["array_read"]
        lines.append(
            f"{counts['array_no_ref_allele']} array row(s) ({share:.1%} of those read) carry no REF allele in their "
            "genotype: homozygous non-reference, or reported on the other strand or another build"
        )
    return lines

