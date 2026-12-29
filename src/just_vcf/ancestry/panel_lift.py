"""Carry a counts panel to another assembly with this repository's own liftover (RM402).

A panel states the assembly its positions are on, and a facet is matched to it on that alone: a GRCh38 genome
put to a GRCh37 panel gets `assembly_mismatch` and no answer. `lift_counts_panel` makes the other panel, from
the one already built, so that both exist and each says which it is.

What it does, in order, counting what each rule drops (`LiftReport.dropped`):

1. every site's position goes through `just_vcf.lift_positions` with the caller's chain, which is this
   repository's own reading of a UCSC chain file and reads no reference;
2. a site that did not lift, that lands on another chromosome, that lands on the minus strand, or that lands
   where another site of the panel lands is dropped. **A minus-strand lift is dropped, not complemented**: the
   counts belong to a named base, and flipping both the base and the strand is a second chance to be wrong
   for a handful of sites;
3. the target assembly's base at the new position is read from a refget store. Where it is the panel's `ref`
   the row stands; where it is the panel's `alt` the two swap, and every group's `ac` becomes `an - ac`, since
   the counts are of `alt`; where it is neither, the site is dropped.

So no count is invented and no allele is guessed at. What is lost is the sites rules 2 and 3 drop, and the
report names how many went for each reason; the new panel's `parameters` carry the same, with the chain's name,
so a panel never looks as if it had been built on the target assembly.
"""

import logging
from dataclasses import dataclass
from pathlib import Path

import polars as pl

from just_vcf.ancestry.panels import AncestryPanel, GroupData, write_panel
from just_vcf.positions import lift_positions
from just_vcf.reference import ReferenceStore

logger = logging.getLogger(__name__)

LIFT_DROPS: tuple[str, ...] = (
    "did not lift",
    "lifts to another chromosome",
    "lifts to the minus strand",
    "two sites lift to one position",
    "contig not in the reference",
    "neither allele is the reference base there",
)


@dataclass(frozen=True)
class LiftReport:
    """The lifted panel and what the lift lost."""

    panel: AncestryPanel
    dropped: dict[str, int]
    swapped: int
    """Sites whose alleles changed places because the target's base is the old `alt`."""


def lift_counts_panel(
    panel: AncestryPanel,
    chain: Path,
    assembly: str,
    panel_dir: Path,
    *,
    reference: ReferenceStore | Path,
    version: str | None = None,
) -> LiftReport:
    """Write `panel` on `assembly`, carried there by `chain`, and say what the lift lost (module docstring)."""
    if not panel.carries_counts():
        raise ValueError(f"{panel.carries_counts().reason}: only a counts panel is lifted here")
    if panel.metadata.axes:
        raise ValueError(
            f"panel {panel.metadata.panel} has {len(panel.metadata.axes)} PCA axes beside its counts; only the counts "
            f"are lifted here, and dropping the axes unsaid would leave another panel under its name"
        )
    store = reference if isinstance(reference, ReferenceStore) else ReferenceStore.open(reference)
    digest = store.collection_for(assembly)
    dropped = dict.fromkeys(LIFT_DROPS, 0)

    lifted = lift_positions(panel.table, chain).positions
    dropped["did not lift"] = int(lifted.filter(pl.col("lift_pos").is_null()).height)
    rows = lifted.filter(pl.col("lift_pos").is_not_null())
    other = rows.filter(pl.col("lift_chrom") != pl.col("chrom"))
    dropped["lifts to another chromosome"] = other.height
    rows = rows.filter(pl.col("lift_chrom") == pl.col("chrom"))
    dropped["lifts to the minus strand"] = int(rows.filter(pl.col("lift_strand") == "-").height)
    rows = rows.filter(pl.col("lift_strand") == "+")
    once = rows.unique(["lift_chrom", "lift_pos"], keep="none", maintain_order=True)
    dropped["two sites lift to one position"] = rows.height - once.height
    rows = once.drop("pos", "lift_strand", "lift_check", "lift_reason").rename({"lift_pos": "pos"}).drop("chrom").rename({"lift_chrom": "chrom"})

    contigs = store.contigs_by_chrom(digest)
    serving = {chrom: found[0] for chrom, found in contigs.items() if len(found) == 1}
    store.require_intact({chrom: serving[chrom] for chrom in sorted(set(rows["chrom"].to_list()) & set(serving))}, f"the lifted panel on collection {digest}")
    parts = []
    for chrom in sorted(set(rows["chrom"].to_list())):
        part = rows.filter(pl.col("chrom") == chrom)
        if chrom not in serving:
            dropped["contig not in the reference"] += part.height
            continue
        bases = store.fetch(serving[chrom], [(int(pos) - 1, int(pos)) for pos in part["pos"].to_list()])
        parts.append(part.with_columns(pl.Series("base", bases, dtype=pl.String)))
    found = pl.concat(parts) if parts else rows.with_columns(pl.lit(None, dtype=pl.String).alias("base"))
    matches = (pl.col("base") == pl.col("ref")) | (pl.col("base") == pl.col("alt"))
    dropped["neither allele is the reference base there"] = int(found.filter(~matches).height)
    found = found.filter(matches)
    swap = pl.col("base") == pl.col("alt")
    swapped = int(found.filter(swap).height)
    groups = tuple(panel.groups)
    sites = found.with_columns(
        [pl.col("base").alias("ref"), pl.when(swap).then(pl.col("ref")).otherwise(pl.col("alt")).alias("alt")]
        + [pl.when(swap).then(pl.col(f"an_{group}") - pl.col(f"ac_{group}")).otherwise(pl.col(f"ac_{group}")).cast(pl.Int32).alias(f"ac_{group}") for group in groups]
    ).drop("base")

    metadata = panel.metadata
    parameters = {
        **metadata.parameters,
        "lifted_from": metadata.assembly,
        "lift_chain": chain.name,
        "lift_dropped": {reason: number for reason, number in dropped.items() if number},
        "lift_swapped": swapped,
    }
    logger.info("lifted %s to %s: %d of %d sites, %d swapped", metadata.panel, assembly, sites.height, panel.table.height, swapped)
    built = write_panel(
        panel_dir,
        sites,
        panel=metadata.panel,
        version=version or metadata.version,
        assembly=assembly,
        method=metadata.method,
        method_version=metadata.method_version,
        parameters=parameters,
        sources=metadata.sources,
        group_data=GroupData.COUNTS,
        groups=metadata.groups,
        fitted=metadata.fitted,
        reference=store,
    )
    return LiftReport(panel=built, dropped=dropped, swapped=swapped)


__all__ = ["LIFT_DROPS", "LiftReport", "lift_counts_panel"]
