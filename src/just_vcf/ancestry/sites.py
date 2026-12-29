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

__all__ = ["AUTOSOMES", "PANEL_SITE_COLUMNS", "Facet", "SiteDosages", "facet_of", "panel_sites", "site_dosages"]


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
