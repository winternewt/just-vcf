"""A facet's genotypes at an ancestry panel's sites, as the numpy arrays the projections read.

The reading itself, with its rules for rows, no-calls and absences, is the core's
`just_vcf.site_genotypes`, shared with relatedness (RM274). This module turns its per-site counts into
one effect-allele dosage per site, `DEFAULT_MISSING` where unknown.
"""

from dataclasses import dataclass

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

    @property
    def n_used(self) -> int:
        return self.n_observed + self.n_absent_as_reference

    @property
    def n_silent(self) -> int:
        """Sites with no row whose silence the facet does not explain: unknown (`SiteBasis.ABSENT`)."""
        return int(self.dosage.size) - self.n_used - self.n_unusable - self.n_ref_unstated - self.n_class_not_carried


def site_dosages(loaded: Loaded, facet: Facet, sites: pl.DataFrame) -> SiteDosages:
    """The facet's effect-allele dosage at each panel site (`just_vcf.site_genotypes` has the rules)."""
    read = read_site_genotypes(loaded, facet, sites)
    dosage = read["count"].cast(pl.Float64).fill_null(DEFAULT_MISSING).to_numpy().copy()
    basis = read["basis"]
    return SiteDosages(
        dosage=dosage,
        n_observed=int((basis == SiteBasis.OBSERVED.value).sum()),
        n_absent_as_reference=int((basis == SiteBasis.ABSENT_AS_REFERENCE.value).sum()),
        n_unusable=int((basis == SiteBasis.UNUSABLE.value).sum()),
        n_ref_unstated=int((basis == SiteBasis.REF_UNSTATED.value).sum()),
        n_class_not_carried=int((basis == SiteBasis.CLASS_NOT_CARRIED.value).sum()),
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
