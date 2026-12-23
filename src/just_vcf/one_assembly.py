"""Whether facets whose REF was read from different collections are on one assembly (RM277, RM326, RM330).

`concordance` and `consensus` both read facets against each other only on one assembly. Where every
facet's REF was read (`resolve_ref`), equal `ref_seqcol_digest`s settle it, and different collections
are compared contig by contig here, once for both: the contigs whose refget sequence is the same in
every collection (Ensembl `1` and UCSC `chr1` of GRCh38 are one sequence) are read, and the rest are
not. A primary contig (1-22, X, Y) whose sequence differs, or no primary contig shared, refuses the
facets: lift first, or, where every such contig has one length in every collection (two editions of
one assembly, masked or not), read their REF against one collection. Each caller keeps its own rule
for facets whose REF was not read.
"""

from collections.abc import Mapping, Sequence
from pathlib import Path

from just_vcf.reference import PRIMARY, ReferenceMismatchError, ReferenceStore, _store_for


def facet_ids(facets: Sequence[Mapping]) -> str:
    """`facets a and b`, `facets a, b and c`: the facets a message is about, in the order given."""
    ids = [str(facet["facet_id"]) for facet in facets]
    return f"facets {_listed(ids)}"


def _listed(items: Sequence[str]) -> str:
    return items[0] if len(items) == 1 else f"{', '.join(items[:-1])} and {items[-1]}"


def shared_contigs(facets: Sequence[Mapping], reference: "ReferenceStore | Path | str | None", warnings: list[str]) -> set[str] | None:
    """The canonical contigs on which `facets` (each with `ref_seqcol_digest` set) can be read against
    each other; None for all of them, where they share one collection. Raises `ReferenceMismatchError`
    when they are not on one assembly, or are on one with REF read from several of its editions.
    `reference` is the store holding every collection, opened only when the collections differ
    (default: `reference_dir()`). A line on what is read goes to `warnings`."""
    digests = list(dict.fromkeys(facet["ref_seqcol_digest"] for facet in facets))
    if None in digests:
        raise ValueError("shared_contigs compares facets whose REF was read; one has no ref_seqcol_digest")
    if len(digests) == 1:
        return None
    ids = facet_ids(facets)
    store, _ = _store_for(reference)
    held = set(store.collections())
    missing = sorted(set(digests) - held)
    if missing:
        raise ReferenceMismatchError(f"{ids}: the reference store does not hold collection(s) {', '.join(missing)}, which REF was read from")
    seqs = [{chrom: found[0] for chrom, found in store.contigs_by_chrom(digest).items() if len(found) == 1} for digest in digests]
    every = set.intersection(*(set(seq) for seq in seqs))
    differ = sorted(chrom for chrom in every & PRIMARY if len({seq[chrom].digest for seq in seqs}) > 1)
    shared = {chrom for chrom in every if len({seq[chrom].digest for seq in seqs}) == 1}
    pair = len(facets) == 2
    if differ and all(len({seq[chrom].length for seq in seqs}) == 1 for chrom in differ):
        # Same coordinates, other bases: one assembly from several editions (masks, IUPAC codes written
        # as N; RM326). A lift would move nothing; REF read against one collection compares them.
        editions = "two editions" if len(digests) == 2 else f"{len(digests)} editions"
        whose = "both facets'" if pair else "every facet's"
        raise ReferenceMismatchError(
            f"{ids}: REF read from {editions} of one assembly (primary contig(s) {', '.join(differ)} differ in sequence "
            f"at equal lengths); read {whose} REF against one collection first (resolve_ref on each facet as loaded, "
            f"collection={' or '.join(digests)})"
        )
    if differ or not shared & PRIMARY:
        everywhere = "in both" if len(digests) == 2 else "in every collection"
        reason = f"primary contig(s) {', '.join(differ)} differ in sequence" if differ else f"no primary contig has one sequence {everywhere}"
        way_out = "lift one onto the other's assembly first" if pair else "lift them onto one assembly first"
        raise ReferenceMismatchError(f"{ids}: not on one assembly ({reason}); {way_out}")
    warnings.append(f"collections {_listed(digests)} differ; {len(shared)} contigs share one sequence and are compared, the rest are not")
    return shared
