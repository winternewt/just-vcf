"""How much of a genome is like one reference group rather than another, by an f4 ratio, with its error (RM395).

The ratio of Patterson et al. 2012 (Genetics 192). Four groups of a counts panel take part: a `source`, its `sister`, an
`outgroup` and a `baseline`. Over the sites where sister and outgroup differ,

    share = sum (sister - outgroup)(person - baseline) / sum (sister - outgroup)(source - baseline)

each letter being the frequency of the site's `alt`. A genome no closer to the sister than the baseline people are scores
0; one of the source group scores 1. For the Neanderthal share the four are the Vindija and the Altai Neanderthal, the
chimpanzee, and African people with next to no Neanderthal ancestry (Prüfer et al. 2017).

The error is a delete-one jackknife over 5 Mb stretches of the genome, each weighted by its sites
(`just_vcf.jackknife`). It is one person's: two people whose intervals overlap are not told apart by this number.

**Whom it answers for.** People about as near the baseline as the living are. Where some sites have no row and the file does
not say why, the reference sites read are counted against those the baseline's frequencies predict (`carriers_only`). A
person with a large share of the source's ancestry has fewer of them, so a complete file of theirs can get
`carriers_only` too, on a made-up panel of sites rare among the living from a share of about 0.12 on. Predicting from the share
found would answer them, and would also answer files that lack half of the reference sites, with 0.10 where 0.02 is true.
A file that writes every site, or whose silence reads as reference, is never refused so.

**What the number rests on.** The baseline is set to 0 and is not quite 0, so a share is a little low; a person with
ancestry from a relative of the source and the sister (a Denisovan's, for a Neanderthal ratio) scores too high; and
the choice of sites moves the number, so it compares only with others from the same panel. A share says how much of the
genome is **like this reference group**, nothing about which genes, about health or about a recent ancestor.

No group enters both sides of a product, so no sampling noise has to be taken off. The panel still has to hold counts
(`frequencies_only` otherwise): the fewest alleles a site needs in the baseline cannot be checked without them.

Ported from just-dna-lite's `ancestry/neanderthal.py` (docs/PROVENANCE.md; docs/ANCESTRY_PANELS.md has what differs).
"""

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import polars as pl
from pydantic import field_validator, model_validator

from just_vcf.ancestry._counts_reading import READING_REASONS, CountsPanelAnswer, read_counts_panel, setting
from just_vcf.ancestry.panels import AncestryPanel
from just_vcf.jackknife import weighted_block_jackknife
from just_vcf.loading import Loaded

METHOD = "f4_ratio"
"""The name its numbers go under in a panel's `fitted`, each a single number: `min_sites` and `min_baseline_alleles`."""

F4_RATIO_REASONS: frozenset[str] = READING_REASONS | {"source_not_separated"}
"""Why there is no share (`F4Ratio.reason`). Grows additively. All but the last mean what they do in
`ANCIENT_MIXTURE_REASONS`.

- `source_not_separated`: over the sites read, the source is not clearly nearer the sister than the baseline is
  (`MIN_SEPARATION`), so the ratio would divide by about 0.
"""

DEFAULT_MIN_BASELINE_ALLELES = 50
DEFAULT_MIN_SITES = 90_000
"""just-dna-lite's floor, chosen and not measured, on a panel of 185,779 sites."""
MIN_SEPARATION = 3.0
"""How many of its own standard errors the ratio's denominator must lie above 0. A choice, not a calibration."""


class F4Ratio(CountsPanelAnswer):
    """The share with its error, or the reason there is none. True as a bool when answered."""

    source: str
    sister: str
    outgroup: str
    baseline: str
    share: float | None = None
    """As the ratio came out. Chance puts it below 0 for a genome with none and above 1 for one of the source group; what
    a page shows for such a number is the page's to decide."""
    error: float | None = None
    low: float | None = None
    high: float | None = None
    """`share` less and plus 1.96 errors, not cut at 0 or 1."""
    separation: float | None = None
    """The denominator over its own standard error. Given with `source_not_separated` too."""

    @field_validator("reason")
    @classmethod
    def _known_reason(cls, value: str | None) -> str | None:
        if value is not None and value not in F4_RATIO_REASONS:
            raise ValueError(f"unknown reason {value!r}; known: {sorted(F4_RATIO_REASONS)}")
        return value

    @model_validator(mode="after")
    def _answer_or_reason(self) -> "F4Ratio":
        given = {value is not None for value in (self.share, self.error, self.low, self.high)}
        if given != {self.reason is None}:
            raise ValueError("an answer has a share, an error and an interval, and no reason; no answer has a reason and none of them")
        return self

    def __bool__(self) -> bool:
        return self.share is not None


@dataclass(frozen=True)
class RatioFit:
    """The ratio as numbers. `share` and `error` are None where the denominator is too near 0."""

    share: float | None
    error: float | None
    separation: float


def f4_ratio(
    loaded: Loaded,
    panel: AncestryPanel,
    *,
    source: str,
    sister: str,
    outgroup: str,
    baseline: str,
    facet_id: str | None = None,
    exclude_regions: Path | None = None,
    min_baseline_alleles: int | None = None,
    min_sites: int | None = None,
) -> F4Ratio:
    """The share of a facet's genome that is like `source`, against `baseline` (module docstring).

    The four are groups of a counts panel; `source`, `sister` and `outgroup` may be single genomes, one read a site
    included. The facet is read through `site_dosages`, with `exclude_regions` as it takes it. `min_sites` and
    `min_baseline_alleles` come from the caller, else from the panel's `fitted` numbers for `f4_ratio`, else from the
    defaults here. The person must not be
    among the panel's people.
    """
    roles = {"source": source, "sister": sister, "outgroup": outgroup, "baseline": baseline}
    if len(set(roles.values())) != len(roles):
        raise ValueError(f"the four groups must be four different ones, got {roles}")
    least_baseline, _ = setting(panel, METHOD, "min_baseline_alleles", min_baseline_alleles, DEFAULT_MIN_BASELINE_ALLELES)
    if least_baseline < 1:
        raise ValueError("min_baseline_alleles is at least 1")
    floor, _ = setting(panel, METHOD, "min_sites", min_sites, DEFAULT_MIN_SITES)

    # Where sister and outgroup agree a site adds nothing to either sum, and would only be counted.
    differ = pl.col(f"ac_{sister}").cast(pl.Int64) * pl.col(f"an_{outgroup}") != pl.col(f"ac_{outgroup}").cast(pl.Int64) * pl.col(f"an_{sister}")
    least = {source: 1, sister: 1, outgroup: 1, baseline: least_baseline}
    reading = read_counts_panel(
        loaded, panel, least, min_sites=floor, keep=differ, resembled=baseline, facet_id=facet_id, exclude_regions=exclude_regions
    )
    if reading.stopped:
        return F4Ratio(**reading.measured, **roles)
    fit = ratio_fit(reading.copies, *(reading.ac / reading.an).T, reading.block)
    if fit.share is None or fit.error is None:
        return F4Ratio(
            **reading.measured,
            **roles,
            separation=fit.separation,
            reason="source_not_separated",
            detail=f"{source} lies {fit.separation:.1f} standard errors nearer {sister} than {baseline} does, under {MIN_SEPARATION}",
        )
    return F4Ratio(
        **reading.measured,
        **roles,
        share=fit.share,
        error=fit.error,
        low=fit.share - 1.96 * fit.error,
        high=fit.share + 1.96 * fit.error,
        separation=fit.separation,
    )


def ratio_fit(copies: np.ndarray, source: np.ndarray, sister: np.ndarray, outgroup: np.ndarray, baseline: np.ndarray, block: np.ndarray) -> RatioFit:
    """The ratio and its jackknife over the blocks, from a diploid person's copies of `alt` and the groups' frequencies."""
    lean = sister - outgroup
    tops, bottoms = np.bincount(block, lean * (copies / 2 - baseline)), np.bincount(block, lean * (source - baseline))
    sizes = np.bincount(block)
    top, bottom, n = float(tops.sum()), float(bottoms.sum()), int(sizes.sum())
    left = bottom - bottoms
    _, bottom_error = weighted_block_jackknife(bottom / n, (left / (n - sizes)).tolist(), sizes.tolist())
    separation = bottom / n / bottom_error if bottom_error > 0 else 0.0
    if separation < MIN_SEPARATION or bool((left <= 0).any()):
        return RatioFit(None, None, separation)
    share = top / bottom
    _, error = weighted_block_jackknife(share, ((top - tops) / left).tolist(), sizes.tolist())
    return RatioFit(share, error, separation)
