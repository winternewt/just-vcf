"""What the ancient mixture and the f4 ratio share (RM395): the gates before either answers, the facet's genotypes at
a counts panel's sites, and the stretches of genome their errors are taken over.

Private to `ancestry.ancient` and `ancestry.f4`, but for `setting`, which `ancestry.frequency` reads its numbers by too. The genotypes come from `sites.site_dosages` and from nowhere else.
"""

import logging
import math
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import polars as pl
from pydantic import BaseModel, ConfigDict

from just_vcf.ancestry._projection import DEFAULT_MISSING
from just_vcf.ancestry.panels import AncestryPanel
from just_vcf.ancestry.sites import facet_of, panel_sites, site_dosages
from just_vcf.loading import Loaded
from just_vcf.schema import CONTIG_RANK

logger = logging.getLogger(__name__)

BLOCK_BP = 5_000_000
"""The length of a stretch: longer than linkage reaches in nearly all of the genome. ADMIXTOOLS' default is 5 cM, about
the same."""

MIN_BLOCKS = 20
"""The fewest stretches with a site read that an error is taken over. Over g blocks a standard error is itself unsure
by about 1 / sqrt(2 (g - 1)): 0.16 at 20. A whole genome has about 550. A choice, not a calibration."""

MIN_REFERENCE_SHARE = 0.75
"""The fewest homozygous-reference sites read, over how many the panel's frequencies predict, where some sites could not
be read (`carriers_only`). A complete reading gives about 1 and a list of variants 0. A choice, not a calibration."""

READING_REASONS: frozenset[str] = frozenset(
    {
        "assembly_unknown",
        "assembly_mismatch",
        "frequencies_only",
        "no_group_data",
        "group_missing",
        "too_few_sites",
        "too_few_blocks",
        "carriers_only",
    }
)


class CountsPanelAnswer(BaseModel):
    """What both answers say of the panel, the facet and the sites they rest on."""

    model_config = ConfigDict(frozen=True)

    panel: str
    panel_version: str
    panel_content_sha256: str
    """The panel's `content_sha256`."""
    panel_assembly: str
    facet_id: str
    facet_assembly: str | None = None
    reason: str | None = None
    """Null exactly when the question was answered."""
    detail: str | None = None
    """The reason in words, with the numbers behind it."""

    n_sites_panel: int | None = None
    n_sites_usable: int | None = None
    """The panel's sites this method can use, before the facet is read: not A/T or C/G, enough alleles in each group."""
    n_sites_used: int | None = None
    """The usable sites the facet has a genotype at: observed plus absent-as-reference."""
    n_sites_observed: int | None = None
    n_sites_absent_as_reference: int | None = None
    n_sites_unusable: int | None = None
    n_sites_ref_unstated: int | None = None
    n_sites_panel_ref_mismatch: int | None = None
    n_sites_class_not_carried: int | None = None
    n_sites_excluded_region: int | None = None
    """These seven as `ancestry.sites.SiteDosages` counts them, over the usable sites."""
    filtered_absence_facets: tuple[str, ...] = ()
    """`facet_id` where it is a genome cut to its SNVs whose silence was read as reference at a usable site
    (`AncestryEstimate.filtered_absence_facets`, RM400); empty otherwise."""
    n_blocks: int | None = None
    """The 5 Mb stretches of the genome with a site used."""


@dataclass(frozen=True)
class CountsReading:
    """The facet at the panel's usable sites, in genome order, or the reason there is no reading."""

    measured: dict[str, object]
    """The fields of `CountsPanelAnswer` known so far, `reason` and `detail` among them when it stopped."""
    ac: np.ndarray
    an: np.ndarray
    """Sites used by groups asked for, in the order asked."""
    copies: np.ndarray
    """The facet's copies of `alt` per site used: 0, 1 or 2."""
    block: np.ndarray
    """Each site's stretch, numbered from 0 in genome order without a gap."""

    @property
    def stopped(self) -> bool:
        return "reason" in self.measured


def setting(panel: AncestryPanel, method: str, name: str, given: float | None, default: float) -> tuple[float, str]:
    """A number that belongs to a panel and a method together, and where it came from: the caller, the panel's own
    `fitted` numbers for the method, or this module's default. Each is one finite number, so that a panel can be stored
    as a row a number (just-dna-compiler's tables); a limit that is no number would refuse nobody."""
    if given is not None:
        if not math.isfinite(given):
            raise ValueError(f"{name} is {given}, not a finite number")
        return given, "caller"
    fitted = panel.fitted_for(method)
    if fitted is None or name not in fitted.parameters:
        return default, "default"
    value = fitted.parameters[name]
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ValueError(f"panel {panel.metadata.panel} states {name} for {method} as {value!r}, not a finite number")
    return value, "panel"


def carriers_only(n_silent: int, copies: np.ndarray, frequency: np.ndarray, n_used: int) -> str | None:
    """Why a file read almost only where the person carries `alt` cannot be compared with a panel's frequencies, or
    None where it can. Shared by every estimator that reads a panel; it is no second rule for absent sites.

    `n_silent` is the usable sites with no row whose silence the facet does not explain, `copies` the person's copies of
    `alt` at the sites read, and `frequency` the panel's mean frequency of `alt` at those same sites. The panel predicts
    about `sum (1 - f)^2` homozygous-reference sites among them; a file listing variants alone has next to none, and
    every frequency read off it leans towards `alt`. A complete reading gives about 1 of what is predicted and a list of
    variants 0, so the floor sits at `MIN_REFERENCE_SHARE` of it.
    """
    expected = float(((1 - frequency) ** 2).sum())
    reference = int((copies == 0).sum())
    if not n_silent or reference >= MIN_REFERENCE_SHARE * expected:
        return None
    return (
        f"{n_silent} usable sites have no row and the file does not say what that means; of the {n_used} read {reference} are "
        f"homozygous reference where about {expected:.0f} are expected, so the file lists mostly variants"
    )


def genome_blocks(sites: pl.DataFrame, block_bp: int = BLOCK_BP) -> np.ndarray:
    """Each site's stretch of `block_bp` bases, numbered from 0 without a gap. `sites` is in genome order; a stretch
    never spans two chromosomes."""
    stretch = pl.struct(pl.col("chrom"), (pl.col("pos").cast(pl.Int64) - 1) // block_bp)
    return sites.select(stretch.rle_id()).to_series().to_numpy().astype(np.int64)


def _usable(panel: AncestryPanel, min_alleles: Mapping[str, float], keep: pl.Expr | None) -> pl.DataFrame:
    """The panel's sites with enough alleles in each group, sorted here because a panel's row order carries no meaning.

    A site whose two bases are each other's complement (A/T, C/G) is left out: read from the other strand it looks like
    the opposite genotype, and nothing in the file shows it.
    """
    ambiguous = pl.concat_str("ref", "alt").is_in(["AT", "TA", "CG", "GC"])
    enough = [pl.col(f"an_{group}").fill_null(0) >= least for group, least in min_alleles.items()]
    kept = panel.table.filter(~ambiguous, *enough, *([] if keep is None else [keep]))
    return kept.sort(pl.col("chrom").replace_strict(CONTIG_RANK, return_dtype=pl.UInt16), "pos")


def read_counts_panel(
    loaded: Loaded,
    panel: AncestryPanel,
    min_alleles: Mapping[str, float],
    *,
    min_sites: float,
    keep: pl.Expr | None = None,
    facet_id: str | None = None,
    exclude_regions: Path | None = None,
) -> CountsReading:
    """The facet against the groups `min_alleles` names, each with the fewest alleles a site needs in it.

    `carriers_only` is no second rule for absent sites: it looks at what `site_dosages` gave. Where absence is unknown
    (an exome, a lifted or imputed file) a file that lists variants alone is read at the sites where the person carries
    `alt` and at no other, and any comparison of frequencies over those is biased towards `alt`. An array or a file that
    writes its `0/0` rows is read at both and passes.
    """
    facet = facet_of(loaded, facet_id)
    metadata = panel.metadata
    measured: dict[str, object] = {
        "panel": metadata.panel,
        "panel_version": metadata.version,
        "panel_content_sha256": metadata.content_sha256,
        "panel_assembly": metadata.assembly,
        "facet_id": facet.facet_id,
        "facet_assembly": facet.assembly_label,
        "n_sites_panel": panel.table.height,
    }

    def stop(reason: str, detail: str) -> CountsReading:
        nothing = np.empty((0, len(min_alleles)))
        return CountsReading({**measured, "reason": reason, "detail": detail}, nothing, nothing, np.empty(0), np.empty(0, dtype=np.int64))

    carried = panel.carries_counts()
    if not carried:
        return stop(str(carried.reason), carried.detail)
    missing = [group for group in min_alleles if group not in panel.groups]
    if missing:
        return stop("group_missing", f"panel {metadata.panel} has no group {', '.join(missing)}")
    if facet.assembly_label is None:
        return stop("assembly_unknown", f"the facet states no assembly; the panel is on {metadata.assembly}")
    if facet.assembly_label != metadata.assembly:
        return stop("assembly_mismatch", f"the facet is on {facet.assembly_label}, the panel on {metadata.assembly}")

    sites = _usable(panel, min_alleles, keep)
    measured["n_sites_usable"] = sites.height
    if sites.is_empty():
        return stop("too_few_sites", f"none of the panel's {panel.table.height} sites can be used with these groups")
    read = site_dosages(
        loaded,
        facet,
        panel_sites(sites.select("chrom", "pos", pl.col("ref").alias("ref_allele"), pl.col("alt").alias("effect_allele"))),
        exclude_regions=exclude_regions,
    )
    measured |= {
        "n_sites_used": read.n_used,
        "n_sites_observed": read.n_observed,
        "n_sites_absent_as_reference": read.n_absent_as_reference,
        "n_sites_unusable": read.n_unusable,
        "n_sites_ref_unstated": read.n_ref_unstated,
        "n_sites_panel_ref_mismatch": read.n_panel_ref_mismatch,
        "n_sites_class_not_carried": read.n_class_not_carried,
        "n_sites_excluded_region": read.n_excluded_region,
        "filtered_absence_facets": read.filtered_absence_facets,
    }
    logger.info("%s on %s: %d of %d usable sites read, %d of them absent rows", facet.facet_id, metadata.panel, read.n_used, sites.height, read.n_absent_as_reference)
    if read.n_used < max(min_sites, 1):
        return stop("too_few_sites", f"{read.n_used} of {sites.height} usable sites read, under the floor of {min_sites}{read.left_out}")

    used = read.dosage != DEFAULT_MISSING
    kept, copies = sites.filter(pl.Series(used)), read.dosage[used]
    ac, an = (kept.select(pl.col(f"{kind}_{group}").cast(pl.Float64) for group in min_alleles).to_numpy() for kind in ("ac", "an"))
    block = genome_blocks(kept)
    n_blocks = int(block[-1]) + 1
    measured["n_blocks"] = n_blocks
    if n_blocks < MIN_BLOCKS:
        return stop("too_few_blocks", f"the sites read lie in {n_blocks} stretches of 5 Mb, under the {MIN_BLOCKS} an error needs")
    silent = (
        sites.height - read.n_used - read.n_unusable - read.n_ref_unstated - read.n_panel_ref_mismatch
        - read.n_class_not_carried - read.n_excluded_region
    )
    carriers = carriers_only(silent, copies, (ac / an).mean(axis=1), read.n_used)
    if carriers is not None:
        return stop("carriers_only", carriers)
    return CountsReading(measured, ac, an, copies, block)
