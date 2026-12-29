"""A facet's genotypes at an ancestry panel's sites, as the numpy arrays the projections read.

The reading itself, with its rules for rows, no-calls and absences, is the core's
`just_vcf.site_genotypes`, shared with relatedness (RM274). This module turns its per-site counts into
one effect-allele dosage per site, `DEFAULT_MISSING` where unknown.
"""

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import polars as pl

from just_vcf.ancestry._projection import DEFAULT_MISSING
from just_vcf.loading import Loaded
from just_vcf.site_genotypes import AUTOSOMES, PANEL_SITE_COLUMNS, Facet, SiteBasis, facet_of, panel_sites, read_site_genotypes

__all__ = ["AUTOSOMES", "MIN_REFERENCE_SHARE", "PANEL_SITE_COLUMNS", "Facet", "SiteDosages", "carriers_only", "facet_of", "panel_carriers_only", "panel_sites", "site_dosages"]

MIN_REFERENCE_SHARE = 0.75
"""The fewest homozygous-reference sites read, over how many the panel's frequencies predict, where some sites could not
be read (`carriers_only`). Chosen before it was measured, and kept: on real files (2026-12-29, RM404) lists of variants
gave 0.000 to 0.037 and every complete reading 0.96 or more, and no file met lies between. What a file between would
do to an answer is in docs/ANCESTRY_PANELS.md, "Files that list only variants"."""


@dataclass(frozen=True)
class SiteDosages:
    """Effect-allele dosage per panel site, `DEFAULT_MISSING` where unknown, in the panel's order."""

    dosage: np.ndarray
    n_observed: int
    n_absent_as_reference: int
    n_unusable: int
    n_ref_unstated: int
    """Sites whose every row spells a sequence ALT against a source REF that states no base (F23)."""
    n_class_not_carried: int
    """Sites with rows of a facet that carries no SNV, whose rows are not read (RM302)."""
    n_excluded_region: int = 0
    """Sites inside a region the caller asked to leave out (`exclude_regions`, RM392), whatever the facet
    shows there; 0 when no region file was given."""
    n_panel_ref_mismatch: int = 0
    """Sites whose every row states a REF of its own that is not the panel's reference allele (RM405):
    the row and the site disagree about the reference, so the row's alleles are not the panel's."""
    filtered_absence_facets: tuple[str, ...] = ()
    """The facet's id where it is a genome cut to its SNVs (`Facet.silence_forced`) and at least one absent site
    of it was read as reference; empty otherwise. An estimate made from these dosages carries it (RM400)."""

    @property
    def n_used(self) -> int:
        return self.n_observed + self.n_absent_as_reference

    @property
    def n_silent(self) -> int:
        """Sites with no row whose silence the facet does not explain: unknown (`SiteBasis.ABSENT`)."""
        told = (
            self.n_used + self.n_unusable + self.n_ref_unstated + self.n_class_not_carried
            + self.n_excluded_region + self.n_panel_ref_mismatch
        )
        return int(self.dosage.size) - told

    @property
    def left_out(self) -> str:
        """How many sites the region file took, to end a sentence saying too few were read; empty for none."""
        return f"; {self.n_excluded_region} more lie in regions left out" if self.n_excluded_region else ""


def site_dosages(loaded: Loaded, facet: Facet, sites: pl.DataFrame, *, exclude_regions: Path | None = None) -> SiteDosages:
    """The facet's effect-allele dosage at each panel site (`just_vcf.site_genotypes` has the rules).

    `exclude_regions` is a BED file of regions to leave out (docs/ANCESTRY_PANELS.md, "Absent sites"): a
    site inside one is unknown whatever the facet shows there. None, the default, leaves out nothing."""
    read = read_site_genotypes(loaded, facet, sites, exclude_regions=exclude_regions)
    dosage = read["count"].cast(pl.Float64).fill_null(DEFAULT_MISSING).to_numpy().copy()
    basis = read["basis"]
    n_absent_as_reference = int((basis == SiteBasis.ABSENT_AS_REFERENCE.value).sum())
    return SiteDosages(
        dosage=dosage,
        n_observed=int((basis == SiteBasis.OBSERVED.value).sum()),
        n_absent_as_reference=n_absent_as_reference,
        n_unusable=int((basis == SiteBasis.UNUSABLE.value).sum()),
        n_ref_unstated=int((basis == SiteBasis.REF_UNSTATED.value).sum()),
        n_class_not_carried=int((basis == SiteBasis.CLASS_NOT_CARRIED.value).sum()),
        n_excluded_region=int((basis == SiteBasis.EXCLUDED_REGION.value).sum()),
        n_panel_ref_mismatch=int((basis == SiteBasis.PANEL_REF_MISMATCH.value).sum()),
        filtered_absence_facets=(facet.facet_id,) if facet.silence_forced and n_absent_as_reference else (),
    )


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


def panel_carriers_only(counts: SiteDosages, frequency: np.ndarray) -> str | None:
    """`carriers_only` of a panel read whole: `frequency` is the panel's mean frequency of the effect allele per site,
    in the panel's order, as `counts.dosage` is. A site whose frequency the panel does not state (NaN) is passed over."""
    known = (counts.dosage != DEFAULT_MISSING) & ~np.isnan(frequency)
    return carriers_only(counts.n_silent, counts.dosage[known], frequency[known], counts.n_used)
