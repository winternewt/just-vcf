"""GRCh38's hard-masked analysis sets: the spans their callers saw as `N`, read as no-calls (RM332, internal).

NCBI's analysis sets of GRCh38 (GCA_000001405.15: the no-alt and the full set, each with or without the
hs38d1 decoys) replace with `N` the two PARs of chromosome Y and the duplicate copies of centromeric
arrays and WGS contigs on chromosomes 5, 14, 19, 21 and 22, "although the coordinates are preserved"
(NCBI's README_analysis_sets.txt). A caller run on one of them saw no base there and wrote nothing. A
plain whole-genome VCF's silence is read as reference (`absence_means = weak_reference`), so without
this module every masked base read as reference: 49 spans, 14,245,431 bases.

The package carries NCBI's own list of the spans (`grch38_analysis_set_masks.txt`, NCBI's
`unmasked_cognates_of_masked_CEN_PAR.txt` as published) and the six masked chromosomes' definition
lines from the no-alt set's FASTA (`grch38_analysis_set_deflines.txt`: length, md5, and the `hm:` spans
where NCBI lists them), both recorded in docs/PROVENANCE.md. `masked_contigs` reads them and checks one
against the other.

A facet is read as called on a masked edition only on what its header states (`masking`), never by
assumption:

- **its reference's name** (`facets.reference`, from `##reference=`, the caller's command line or the
  `##contig` lines' `assembly=`) is one of the editions built from those sets (`names_masked_edition`):
  NCBI's own names, UCSC's `hg38.analysisSet`, GIAB's `human_GRCh38_no_alt_analysis_set`, ENCODE's
  `GRCh38_no_alt_analysis_set_GCA_000001405.15`, the 1000 Genomes' `GRCh38_full_analysis_set_plus_decoy_hla`,
  bwakit's `hs38`, `hs38a` and `hs38DH`, and the GATK bundle's `Homo_sapiens_assembly38`;
- **or a `##contig` line's md5** equals the masked chromosome's (NCBI's `M5:`), whatever the name says.
  A stated md5 is the sequence's identity: one that differs leaves that contig unmasked, and a stated
  length that differs does too, each with a warning.

One more masked chrY is known by its md5 alone (RM377): Ensembl's releases 76 to 78 write chrY's two PARs and 78
runs inside its centromere model as `N` (`grch38_ensembl_76_78_chrY_masks.txt`, measured, docs/PROVENANCE.md), where
releases 79 to 109 write NCBI's masked chrY. A `##contig` md5 names the sequence, so a stated md5 that is Ensembl 76 to
78's masks chrY with its spans, whatever the name says; a name never states it (Ensembl's file names carry no release).

A reference the header does not name, or names as `<file>`, `hg38.fa` or Ensembl's release-less
`Homo_sapiens.GRCh38.dna.primary_assembly.fa`, says nothing here and nothing changes. The store's
collection is not a third source: `ref_seqcol_digest` is the collection REF was read from, matched to
the facet by length unless the header states md5s, and where it does those md5s already answer.
"""

import re
from collections.abc import Mapping
from dataclasses import dataclass, field
from functools import cache
from importlib import resources

import polars as pl

from just_vcf.schema import BLOCKS, CONTIG_RANK, BlockKind, canonical_chrom, conform

MASKS_FILE = "grch38_analysis_set_masks.txt"
"""NCBI's `unmasked_cognates_of_masked_CEN_PAR.txt`, as published: one row per masked span, 1-based."""

DEFLINES_FILE = "grch38_analysis_set_deflines.txt"
"""The definition lines of the six masked chromosomes in NCBI's `GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz`."""

EDITION = "GRCh38 analysis set (GCA_000001405.15)"
"""How warnings name the masked edition."""

ENSEMBL_Y_FILE = "grch38_ensembl_76_78_chrY_masks.txt"
"""Ensembl 76 to 78's chrY: its length, md5 and hard-masked spans, 1-based, measured (docs/PROVENANCE.md, RM377)."""

ENSEMBL_Y_EDITION = "Ensembl GRCh38 releases 76 to 78"
"""How warnings name the edition of `ENSEMBL_Y_FILE`'s chrY."""


@dataclass(frozen=True)
class MaskedContig:
    """One chromosome of the analysis sets with hard-masked spans."""

    chrom: str
    """The canonical `chrom` (`5`, `Y`)."""
    name: str
    """NCBI's name for it in the analysis sets (`chr5`)."""
    length: int
    md5: str
    """NCBI's `M5:`: the md5 of the masked sequence, uppercase, as samtools and refget compute it."""
    spans: tuple[tuple[int, int], ...]
    """The masked spans, 1-based and inclusive, in order."""
    edition: str = EDITION
    """The edition whose sequence this is, as warnings name it."""


def _deflines() -> dict[str, dict[str, str]]:
    found: dict[str, dict[str, str]] = {}
    for line in resources.files("just_vcf").joinpath(DEFLINES_FILE).read_text().splitlines():
        name, *pairs = line.removeprefix(">").split()
        found[name] = dict(pair.split(":", 1) for pair in pairs)
    return found


@cache
def masked_contigs() -> dict[str, MaskedContig]:
    """The masked chromosomes by canonical `chrom`, from the two packaged files.

    Each chromosome must have spans in the list and a definition line, and where the definition line
    lists its spans (`hm:` holds one span or two; NCBI writes `multiple` past two) they must be the
    list's: a mismatch raises, since one of the files would then not be NCBI's."""
    spans: dict[str, list[tuple[int, int]]] = {}
    for line in resources.files("just_vcf").joinpath(MASKS_FILE).read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        fields = line.split("\t")
        spans.setdefault(fields[1], []).append((int(fields[2]), int(fields[3])))
    deflines = _deflines()
    if set(spans) != set(deflines):
        raise ValueError(f"{MASKS_FILE} masks {sorted(spans)}, {DEFLINES_FILE} describes {sorted(deflines)}")
    found: dict[str, MaskedContig] = {}
    for name, pairs in sorted(spans.items(), key=lambda item: CONTIG_RANK.get(canonical_chrom(item[0]), len(CONTIG_RANK))):
        meta = deflines[name]
        listed = tuple(sorted(pairs))
        if meta["hm"] != "multiple":
            stated = tuple(tuple(int(end) for end in span.split("-")) for span in meta["hm"].split(","))
            if stated != listed:
                raise ValueError(f"{name}: {DEFLINES_FILE} masks {stated}, {MASKS_FILE} lists {listed}")
        chrom = canonical_chrom(name)
        found[chrom] = MaskedContig(chrom=chrom, name=name, length=int(meta["LN"]), md5=meta["M5"].lower(), spans=listed)
    return found


@cache
def masked_sequences() -> dict[str, MaskedContig]:
    """Every masked sequence known, by its md5: the analysis sets' six chromosomes (`masked_contigs`) and Ensembl 76 to
    78's chrY (`ENSEMBL_Y_FILE`, RM377). A `##contig` md5 found here masks that contig with this sequence's spans.

    `ENSEMBL_Y_FILE` must state one sequence, at the analysis sets' chrY length, holding both PARs as the sets mask
    them; anything else raises, since the file would then not be the one PROVENANCE records."""
    found = {contig.md5: contig for contig in masked_contigs().values()}
    rows = [
        line.split("\t")
        for line in resources.files("just_vcf").joinpath(ENSEMBL_Y_FILE).read_text().splitlines()
        if line.strip() and not line.startswith("#")
    ]
    if len({(name, length, md5) for name, length, md5, _, _ in rows}) != 1:
        raise ValueError(f"{ENSEMBL_Y_FILE} states more than one sequence")
    name, length, md5 = rows[0][:3]
    ncbi = masked_contigs()["Y"]
    contig = MaskedContig(
        chrom=canonical_chrom(name), name=name, length=int(length), md5=md5.lower(),
        spans=tuple(sorted((int(start), int(end)) for *_, start, end in rows)), edition=ENSEMBL_Y_EDITION,
    )  # fmt: skip
    if contig.chrom != "Y" or contig.length != ncbi.length or not set(ncbi.spans) <= set(contig.spans) or contig.md5 in found:
        raise ValueError(f"{ENSEMBL_Y_FILE}: not a masked chrY of the analysis sets' length holding both PARs")
    found[contig.md5] = contig
    return found


def editions(masks: Mapping[str, MaskedContig]) -> str:
    """The editions of `masks`, as warnings name them: the analysis sets first, then any other, joined by `and`."""
    named = sorted({mask.edition for mask in masks.values()}, key=lambda edition: (edition != EDITION, edition))
    return " and ".join(named)


_WORD = re.compile(r"[._+\-]+")
_EXTENSIONS = frozenset({"fa", "fasta", "fna", "gz", "bgz", "bz2"})
_BWAKIT = frozenset({"hs38", "hs38a", "hs38dh"})
"""bwakit's GRCh38 references: `run-gen-ref` builds all three from NCBI's full analysis set."""
_GATK_BUNDLE = ("homo", "sapiens", "assembly38")
"""The GATK bundle's `Homo_sapiens_assembly38`: its six masked chromosomes' dictionary md5s are NCBI's (docs/PROVENANCE.md).
DRAGEN-GATK's `Homo_sapiens_assembly38_masked` is that FASTA with its alt and HLA contigs masked further: its
dictionary states the same six md5s (RM343)."""
_MASKED_FURTHER = frozenset({"masked", "maskedgrc", "grc", "exclusions"})
"""Words that say an edition is masked beyond the analysis sets: GIAB's `maskedGRC` sets (the GRC's exclusions
on chr9, chr13, chr16, chr21 and chrX, RM343; the first 2021 set on chr21 alone, RM370), DRAGEN-GATK's `_masked` (its
alt and HLA contigs)."""


def names_masked_edition(reference: str | None) -> bool:
    """Whether `reference` (a facet's `reference`, a base name) names an edition of GRCh38 built from
    NCBI's analysis sets. A name with `analysis` `set` (or UCSC's `analysisSet`) and a GRCh38 word
    (`GRCh38`, `hg38`, or the accession `GCA_000001405.15`), one of bwakit's names, or the GATK bundle's
    `Homo_sapiens_assembly38` with nothing but extensions after it. Anything else, `<file>` included, is
    not known to be masked: `False` here means "not stated", never "unmasked". Names joined by `/` (kept
    whole by `source._joined_names`, `GRCh38/hs38DH`) are each read so, and one masked edition among them
    states the mask."""
    if not reference:
        return False
    if "/" in reference:
        return any(names_masked_edition(part) for part in reference.split("/") if part)
    words = [word for word in _WORD.split(reference.lower()) if word]
    if any(word in _BWAKIT for word in words):
        return True
    if tuple(words[:3]) == _GATK_BUNDLE and set(words[3:]) <= _EXTENSIONS | {"masked"}:
        return True
    analysis_set = bool({"analysisset", "fullanalysisset"} & set(words)) or any(
        (a, b) == ("analysis", "set") for a, b in zip(words, words[1:])
    )
    accession = any(tuple(words[i : i + 3]) == ("gca", "000001405", "15") for i in range(len(words)))
    return analysis_set and (accession or bool({"grch38", "hg38"} & set(words)))


@dataclass
class Masking:
    """What `masking` found: the contigs whose masked spans the facet's caller saw as `N`, and how."""

    contigs: tuple[str, ...] = ()
    """Canonical `chrom`s, in canonical order; empty where nothing is masked or nothing is known."""
    masks: dict[str, MaskedContig] = field(default_factory=dict)
    """The masked sequence of each of `contigs`: the one a stated md5 names, else the analysis sets' (RM377)."""
    basis: str | None = None
    """`name` (the facet's reference names a masked edition), `md5` (a `##contig` md5 is a masked
    chromosome's) or `name and md5`; None where `contigs` is empty."""
    warnings: list[str] = field(default_factory=list)

    @property
    def spans(self) -> int:
        return sum(len(self.masks[chrom].spans) for chrom in self.contigs)

    @property
    def bases(self) -> int:
        return sum(end - start + 1 for chrom in self.contigs for start, end in self.masks[chrom].spans)

    @property
    def edition(self) -> str:
        """The editions whose spans are masked, as warnings name them (`editions`)."""
        return editions(self.masks)


def masking(
    reference: str | None,
    header_contigs: list[dict],
    assembly_label: str | None,
    *,
    lifted: bool = False,
    disputed: bool = False,
) -> Masking:
    """The masked contigs of a facet whose header states a masked edition (module docstring).

    `header_contigs` are the `##contig` lines (`name`, `length`, `md5`). Where the header declares
    contigs, only the declared masked ones are read; where it declares none, all six. A contig whose stated
    md5 is a masked sequence's (`masked_sequences`) takes that sequence's spans, whatever the name says: the md5
    is the sequence's identity (RM377, Ensembl 76 to 78's chrY). Nothing is masked,
    with a warning, where the header records a liftover (`lifted`: the rows were moved from another
    reference, so the mask's coordinates are not where the caller saw `N`), where `##reference=` and the
    caller name two references (`disputed`), or where the facet's assembly is known and is not GRCh38."""
    table = masked_contigs()
    stated: dict[str, list[dict]] = {}
    for contig in header_contigs:
        stated.setdefault(canonical_chrom(contig["name"]), []).append(contig)
    named = names_masked_edition(reference)
    known = masked_sequences()
    by_md5: dict[str, MaskedContig] = {}
    for chrom, lines in stated.items():
        for line in lines:
            sequence = known.get((line.get("md5") or "").lower())
            if sequence is not None and sequence.chrom == chrom:
                by_md5.setdefault(chrom, sequence)
    if not named and not by_md5:
        return Masking()
    basis = "name and md5" if named and by_md5 else "name" if named else "md5"
    found = Masking(basis=basis)
    why = f"the header states the hard-masked {editions({**(table if named else {}), **by_md5})} (by {basis})"
    if lifted:
        found.warnings.append(f"{why}, but records a liftover: the rows were moved from another reference, so its masked spans are not applied")
        return Masking(warnings=found.warnings)
    if disputed:
        found.warnings.append(f"{why}, but ##reference and the caller name different references: its masked spans are not applied")
        return Masking(warnings=found.warnings)
    if assembly_label is not None and assembly_label != "GRCh38":
        found.warnings.append(f"{why}, but the facet's assembly is {assembly_label}: its masked spans are not applied")
        return Masking(warnings=found.warnings)
    chosen = set(table) | set(by_md5) if named else set(by_md5)
    if header_contigs:
        chosen &= set(stated)
    masks = {chrom: by_md5.get(chrom, table[chrom]) for chrom in chosen}
    contradicted: dict[str, list[str]] = {"length": [], "md5": []}
    for chrom in sorted(chosen, key=lambda chrom: CONTIG_RANK[chrom]):
        lines = stated.get(chrom, [])
        if len(lines) > 1:
            # Two ##contig lines for one chromosome (`chr5` and `5`): which one the rows are on is open.
            contradicted.setdefault("declared twice", []).append(chrom)
        elif lines and lines[0].get("length") is not None and lines[0]["length"] != masks[chrom].length:
            contradicted["length"].append(chrom)
        elif lines and lines[0].get("md5") and lines[0]["md5"].lower() != masks[chrom].md5:
            contradicted["md5"].append(chrom)
    for what, chroms in contradicted.items():
        if chroms:
            chosen -= set(chroms)
            states = "declares it twice" if what == "declared twice" else f"states another {what}"
            found.warnings.append(f"{why}, but the ##contig line of {', '.join(chroms)} {states}: those contigs are not masked here")
    found.contigs = tuple(sorted(chosen, key=lambda chrom: CONTIG_RANK[chrom]))
    found.masks = {chrom: masks[chrom] for chrom in found.contigs}
    if not found.contigs:
        found.basis = None
    elif named and names_masked_further(reference):
        found.warnings.append(
            f"{why}, masked further than those sets (GIAB's maskedGRC, DRAGEN-GATK's _masked): only the sets' own spans are "
            "read as no-call; its other masked spans are not known here, and the silence there reads as before"
        )
    return found


def names_masked_further(reference: str | None) -> bool:
    """Whether `reference` names an edition built from the analysis sets and masked beyond them (RM343):
    GIAB's `maskedGRC` sets, which add the GRC's exclusions (on chr9, chr13, chr16, chr21 and chrX; the first 2021 set
    on chr21 alone, RM370), and
    DRAGEN-GATK's `Homo_sapiens_assembly38_masked`, which masks its alt and HLA contigs. Such an edition
    holds the 49 spans, since masking further only adds `N`; what else it masks is not in the package."""
    if not names_masked_edition(reference) or reference is None:
        return False
    words = {word for part in reference.split("/") for word in _WORD.split(part.lower()) if word}
    return bool(_MASKED_FURTHER & words)


def span_block(masks: Mapping[str, MaskedContig] | None = None) -> pl.Expr:
    """True on a block as `masked_blocks` makes it: `no_call`, no GQ, depth or likelihoods, and exactly one
    masked span of its contig, in `masks` (every masked sequence's spans where None). Used where the frames are
    written out (`span_blocks`), never to read evidence."""
    pairs = {(contig.chrom, span) for contig in (masks.values() if masks is not None else masked_sequences().values()) for span in contig.spans}
    on_span = pl.any_horizontal(
        [pl.lit(False)] + [(pl.col("chrom") == chrom) & (pl.col("pos") == first) & (pl.col("end_pos") == last) for chrom, (first, last) in sorted(pairs)]
    )
    bare = pl.col("gq").is_null() & pl.col("dp_min").is_null() & (pl.col("gl").is_null() | (pl.col("gl").list.len() == 0))
    return (pl.col("kind") == BlockKind.NO_CALL.value) & bare & on_span


@dataclass(frozen=True)
class Held:
    """A masked sequence whose every span a facet's blocks hold as span blocks (`span_blocks`)."""

    mask: MaskedContig
    blocks: int
    """How many span blocks lie on its spans: one per span, more where a span's block is repeated."""


def span_blocks(blocks: pl.LazyFrame) -> dict[str, Held]:
    """The masked contigs whose every span of one masked sequence `blocks` holds as a `span_block`, each with that
    sequence and how many of its span blocks there are. Where one span is missing, the sequence is not a mask the facet
    holds. Where two sequences of a contig are held whole (Ensembl 76 to 78's chrY holds the analysis sets' two PARs
    among its 80 spans, RM377), the one with more spans is, so the blocks a load made from it are all named; the
    blocks of a sequence not held are left as any other block."""
    counted = blocks.filter(span_block()).group_by("chrom", "pos", "end_pos").agg(pl.len().alias("n")).collect()
    seen: dict[str, dict[tuple[int, int], int]] = {}
    for row in counted.iter_rows(named=True):
        seen.setdefault(row["chrom"], {})[(row["pos"], row["end_pos"])] = row["n"]
    found: dict[str, Held] = {}
    for contig in sorted(masked_sequences().values(), key=lambda contig: len(contig.spans), reverse=True):
        held = seen.get(contig.chrom, {})
        if contig.chrom not in found and all(span in held for span in contig.spans):
            found[contig.chrom] = Held(mask=contig, blocks=sum(held[span] for span in contig.spans))
    return {chrom: found[chrom] for chrom in sorted(found, key=lambda chrom: CONTIG_RANK[chrom])}


@dataclass
class Restated:
    """What a writer restates of a facet's masked spans in the header it writes (RM342)."""

    reference: str | None
    """The `##reference=` value to write: the facet's `reference`, or None where none is written."""
    restated: tuple[str, ...] = ()
    """The contigs whose spans a load of the written header derives again (`masking`): their span blocks
    are not written as records, and are not lost."""
    blocks: int = 0
    """How many span blocks of `restated` contigs are left out so."""
    warnings: list[str] = field(default_factory=list)


def restate(facet: dict, held: Mapping[str, Held], contigs: list[dict], *, other_blocks: bool) -> Restated:
    """What to write so that a load of the written file reads the facet's masked spans as the facet does.

    A contig is restated only where the load of the written header masks the same sequence the facet holds: a
    store that keeps no md5 masks Ensembl 76 to 78's chrY by no name, or as the analysis sets' chrY beside their
    name, so its spans are not restated (RM377).

    `held` is `span_blocks` of the facet's blocks, `contigs` the `##contig` lines the writer declares
    (`name`, `length`, `md5`, as written), `other_blocks` whether the file holds blocks of any other kind,
    in which case `load` reads it as a gVCF and derives no spans, so none is restated. The written header
    carries no caller line and no liftover, so a load of it decides by the reference's name and the md5s
    alone. Where the facet holds no span blocks and that decision would mask contigs whose silence the facet
    reads as reference (it was not masked at load: a recorded liftover, two references named), `##reference=`
    is left out, with a warning. An md5 that alone would mask is written all the same, being the sequence's
    identity, and so is the name beside span blocks the facet does hold (a contig declared twice at load);
    each with a warning that a load of the file reads those spans as no-call."""
    reference = facet["reference"]
    label = facet["assembly_label"]
    reads_reference = facet["absence_means"] in ("weak_reference", "reference")
    if other_blocks:
        return Restated(reference=reference)
    found = Restated(reference=reference)
    reload = masking(reference, contigs, label)

    def beyond(reloaded: Masking) -> list[str]:
        # Contigs where the reload masks a span the facet reads as its silence.
        return [
            chrom for chrom in reloaded.contigs
            if chrom not in held or not set(reloaded.masks[chrom].spans) <= set(held[chrom].mask.spans)
        ]  # fmt: skip

    extra = beyond(reload)
    if extra and reads_reference:
        if not held and set(extra) - set(masking(None, contigs, label).contigs):
            found.reference = None
            found.warnings.append(
                f"##reference not written: it names the hard-masked {EDITION}, whose spans on {', '.join(extra)} this facet "
                "reads as its silence (they were not masked at load); a load of the written file would read them as no-call"
            )
            reload = masking(None, contigs, label)
            extra = beyond(reload)
        if extra:
            found.warnings.append(
                f"the written header states the hard-masked {editions({chrom: reload.masks[chrom] for chrom in extra})} on "
                f"{', '.join(extra)}, whose spans this facet reads as its silence (they were not masked at load); a load of "
                "the written file reads them as no-call"
            )
    found.restated = tuple(chrom for chrom in reload.contigs if chrom in held and reload.masks[chrom] == held[chrom].mask)
    found.blocks = sum(held[chrom].blocks for chrom in found.restated)
    return found


def masked_blocks(masks: Mapping[str, MaskedContig], facet_id: str) -> pl.LazyFrame:
    """`no_call` blocks over the spans of each contig's masked sequence (`Masking.masks`), for `facet_id`, in the
    `blocks` schema: no GQ, depth or likelihoods, since the caller wrote none (SCHEMA.md Decision 4)."""
    rows = [(chrom, start, end) for chrom, mask in masks.items() for start, end in mask.spans]
    frame = pl.LazyFrame(
        {
            "facet_id": [facet_id] * len(rows),
            "chrom": [chrom for chrom, _, _ in rows],
            "pos": [start for _, start, _ in rows],
            "end_pos": [end for _, _, end in rows],
            "kind": [BlockKind.NO_CALL.value] * len(rows),
        },
        schema={"facet_id": pl.String, "chrom": pl.String, "pos": pl.UInt32, "end_pos": pl.UInt32, "kind": BLOCKS["kind"]},
    )
    return conform(frame, BLOCKS)


def rows_inside(calls: pl.LazyFrame, masks: Mapping[str, MaskedContig]) -> int:
    """How many `calls` rows reach into a span of a contig's masked sequence in `masks` (a row's span is `pos` to
    `end_pos`, or `pos` alone where `end_pos` is null). Such a row is the caller's own statement, and every reader
    answers from a row before a block, so it stands; it is only counted."""
    end = pl.coalesce(pl.col("end_pos"), pl.col("pos"))
    inside = pl.any_horizontal(
        [(pl.col("chrom") == chrom) & (pl.col("pos") <= last) & (end >= first) for chrom, mask in masks.items() for first, last in mask.spans]
    )
    return calls.filter(pl.col("chrom").is_in(list(masks))).filter(inside).select(pl.len()).collect().item()
