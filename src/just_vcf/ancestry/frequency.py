"""Two estimators that read a facet against a panel's allele frequencies (RM394, D21 step 2).

Both work on a panel of the layout `ancestry.panels` describes (`load_panel`, layout version 0), read the facet at
that panel's sites through `ancestry.sites.site_dosages` — the one absent-site rule of this library, never a second
one of their own — and answer with an estimate that carries its reason when it is unknown (charter invariant 9):

- `classify_frequency`: the likelihood of the facet's genotypes under each group's allele frequencies, a small
  group's counts shrunk toward the mean of all the groups by a prior worth so many alleles, the summed
  log-likelihoods divided by one temperature and turned into probabilities over the groups. It reads the groups'
  sample sizes, so it refuses a panel of bare frequencies with `AncestryPanel.carries_counts()`'s own reason
  (`frequencies_only`): no n is ever assumed.
- `group_mixture`: maximum-likelihood shares over the panel's fixed group frequencies (supervised ADMIXTURE's
  model with the frequencies held), with a block bootstrap over stretches of the genome for the errors, and the
  shares summed over the broad groups the panel folds its groups onto (`panels.broad_groups`).

Neither is clinical and neither says where anyone comes from: a share is "like this reference group", and a
probability says how sure the estimator is among the groups of one panel, not what fraction of a genome came from
where. A panel's groups are what they are; a person from a population it lacks is fitted as a mixture of the
nearest ones, or classified as the nearest one.

Ported from just-dna-lite under MIT (D22), with the changes `docs/PROVENANCE.md` lists:
`ancestry/european.py` (the beta-binomial tables, the scores, the temperature) and `ancestry/mixture.py` (the EM
with SQUAREM and the block bootstrap). Its three ways of reading an absent marker, its restoration gates, its
hard-region mask and its model files stay behind: the facet's own `absence_means` decides here, and
`exclude_regions` leaves regions out (`docs/ANCESTRY_PANELS.md`, "Absent sites").

Below `pca.DEFAULT_COVERAGE_FLOOR` of a panel's sites read, or below `FREQUENCY_MIN_SITES` of them, both answer
`too_few_sites`: that floor is shared with the PCA placement and is chosen, not measured for these two.

The fitted numbers (the prior's alleles, the temperature) belong to a panel and a method together, so they are
read from the panel's own `fitted` entry for the method where it has one. Each is one finite number, as
just-dna-compiler stores a fitted row (method, parameter, value, basis): a panel giving one as anything else is
refused with a `ValueError` naming it; a caller may pass them, and the module's
defaults are the last resort. Every result says which panel, which numbers and where they came from.
"""

import logging
from collections.abc import Sequence
from pathlib import Path

import numpy as np
import polars as pl
from pydantic import ConfigDict
from threadpoolctl import threadpool_limits

from just_vcf.ancestry._counts_reading import BLOCK_BP, MIN_BLOCKS, genome_blocks, setting
from just_vcf.ancestry.panels import AncestryPanel, broad_groups
from just_vcf.ancestry.pca import DEFAULT_COVERAGE_FLOOR
from just_vcf.ancestry.result import AncestryEstimate
from just_vcf.ancestry.sites import SiteDosages, carriers_only, facet_of, site_dosages
from just_vcf.loading import Loaded
from just_vcf.schema import CONTIG_RANK

logger = logging.getLogger(__name__)

__all__ = [
    "AF_FLOOR",
    "FREQUENCY_MIN_SITES",
    "DEFAULT_PRIOR_ALLELES",
    "DEFAULT_TEMPERATURE",
    "FITTED_SOURCES",
    "FREQUENCY_METHOD",
    "MIXTURE_BLOCK_BP",
    "MIXTURE_BOOTSTRAP",
    "MIXTURE_ERROR_REASONS",
    "MIXTURE_METHOD",
    "UNASSIGNED_BROAD_GROUP",
    "FrequencyClassification",
    "GroupMixture",
    "classify_frequency",
    "genotype_log_tables",
    "group_log_likelihoods",
    "group_mixture",
]

FREQUENCY_METHOD = "frequency_likelihood"
"""`classify_frequency`'s name, in `AncestryEstimate.method` and as the key of the panel's fitted numbers."""

MIXTURE_METHOD = "group_mixture"
"""`group_mixture`'s name, the same two places, and its `proportion_method`."""

DEFAULT_PRIOR_ALLELES = 60.0
"""The prior's weight in alleles where neither the panel nor the caller states one. just-dna-lite measured 60 on its
own European panel by the log loss of five folds; on another panel it is a starting point, not a measured value, and
the result says the number came from here (`fitted_from = default`)."""

DEFAULT_TEMPERATURE = 1.0
"""The temperature where neither the panel nor the caller states one: 1, which is no scaling at all. People of one
group are not independent draws from one frequency vector, so an unscaled posterior reads as far more certain than it
is (just-dna-lite fitted 158.5 on its European panel). A panel that carries no calibrated temperature therefore gives
probabilities that only order the groups; `temperature_fitted` is False in that result."""

FREQUENCY_MIN_SITES = 1_000
"""The fewest sites either estimator answers on, whatever the share, where neither the caller nor the panel states one
(`setting`, as the two RM395 methods read theirs). Chosen, not measured: just-dna-lite's mixture refused under 5,000 of
its 250,292 markers, itself a chosen floor, and its classifier used a share alone."""

AF_FLOOR = 1e-3
"""Frequencies are kept this far from 0 and 1 in the mixture: a group's sample showing no copy of an allele does not
prove the group has none, and a 0 would make one genotype impossible."""

MIXTURE_BLOCK_BP = BLOCK_BP
"""The bootstrap's block, in base pairs, `_counts_reading`'s own: whole stretches of a chromosome are drawn, so linked
sites travel together."""

MIXTURE_BOOTSTRAP = 0
"""Bootstrap replicates by default: none. Each replicate is a fresh fit, so the errors are asked for explicitly."""

MIXTURE_ERROR_REASONS: frozenset[str] = frozenset({"not_requested", "too_few_blocks"})
"""Why an answered mixture carries no errors (`GroupMixture.error_reason`). Grows additively.

- `not_requested`: `n_bootstrap` was 0.
- `too_few_blocks`: the sites fitted lie in fewer than `MIN_BLOCKS` stretches of the genome (`_counts_reading`'s floor,
  shared with the two RM395 methods). Every draw then takes from the same few stretches, and the spread of the draws
  says nothing about how far the shares would move on another reading: unknown, never a 0 (charter invariant 9). The
  shares themselves still answer.
"""

UNASSIGNED_BROAD_GROUP = "unassigned"
"""The key `broad_shares` sums under for the panel's groups that fold onto no broad group (a `null` `ancestry` in the
panel's own table). It is never one of `CANONICAL_SUPERPOPS`, and it is not a guess at a group."""

FITTED_SOURCES: frozenset[str] = frozenset({"panel", "caller", "default"})
"""Where a result's fitted numbers came from: the panel's own entry for the method, the caller, or this
module's default. A mixture of sources is reported per number, so `fitted_from` is the strongest claim that holds for
every number used: `panel` only where every one came from the panel."""


class FrequencyClassification(AncestryEstimate):
    """`classify_frequency`'s answer: `probabilities` over the groups asked for, `estimate` the leading one.

    The panel's identity and the fitted numbers are here because the same genotypes give other probabilities on
    another panel, or with another temperature, and a stored answer has to say which produced it.
    """

    model_config = ConfigDict(frozen=True)

    panel_version: str | None = None
    panel_content_sha256: str | None = None
    panel_method: str | None = None
    groups_read: tuple[str, ...] = ()
    """The panel groups this answer is over, in the order of `log_likelihoods`."""
    log_likelihoods: dict[str, float] = {}
    """The summed log-likelihood of the genotypes read, per group, before the temperature. Their differences are what
    the probabilities are made of; the values themselves also scale with the sites read."""
    prior_alleles: float | None = None
    temperature: float | None = None
    temperature_fitted: bool | None = None
    """Whether the temperature was fitted for this panel and method (it came from the panel's `fitted` entry). False
    means the probabilities order the groups and are not calibrated."""
    fitted_from: str | None = None
    """`panel`, `caller` or `default` (`FITTED_SOURCES`)."""
    fitted_basis: str | None = None
    """What the panel says its fitted numbers were measured on; None where none came from the panel."""


class GroupMixture(AncestryEstimate):
    """`group_mixture`'s answer: `proportions` over the groups, and the same shares summed over broad groups.

    A share is how much of the genome's allele frequencies are best explained by that reference group, not a
    statement of descent: "like this reference group". A person from a population the panel lacks is fitted as a
    mixture of the nearest ones.
    """

    model_config = ConfigDict(frozen=True)

    panel_version: str | None = None
    panel_content_sha256: str | None = None
    panel_method: str | None = None
    groups_read: tuple[str, ...] = ()
    proportion_low: dict[str, float] | None = None
    """The 2.5th percentile of the bootstrap's draws per group; None where no bootstrap ran."""
    proportion_high: dict[str, float] | None = None
    broad_shares: dict[str, float] = {}
    """The same fit summed over the broad groups the panel folds its groups onto, `UNASSIGNED_BROAD_GROUP` for those
    that fold onto none. Summed from the shares, so it sums to 1 with them."""
    broad_low: dict[str, float] | None = None
    """Each broad group's interval, taken from the draws **summed within each draw**, never from its members' ends
    added: within one broad group a draw that gives one member more gives another less."""
    broad_high: dict[str, float] | None = None
    broad_of_group: dict[str, str] = {}
    """Which broad group each group was summed under."""
    n_bootstrap: int | None = None
    error_reason: str | None = None
    """Why an answered mixture carries no errors (`MIXTURE_ERROR_REASONS`): null where they are there."""
    bootstrap_seed: int | None = None
    block_bp: int | None = None
    n_blocks: int | None = None
    """Blocks of `block_bp` the sites read fall into: the bootstrap draws that many with replacement."""
    af_floor: float | None = None
    log_likelihood: float | None = None
    iterations: int | None = None
    converged: bool | None = None
    n_sites_group_unknown: int | None = None
    """Sites read that no fit could use because a group asked for has no frequency there."""


# --- the shared reading ----------------------------------------------------------------------------------------


def _chosen_groups(panel: AncestryPanel, groups: Sequence[str] | None) -> tuple[tuple[str, ...], str | None]:
    """The panel groups to answer over, in the panel's own order, and the detail of a group it does not have.

    A group the panel lacks is an answer with `group_missing`, as the two RM395 methods answer it, never an exception:
    which groups a panel holds is read from the panel, not known by the caller beforehand.
    """
    known = panel.groups
    if groups is None:
        if len(known) == 1:
            raise ValueError(f"a classification or a mixture needs at least two groups; panel {panel.metadata.panel} has one")
        return known, None
    asked = tuple(groups)
    if len(set(asked)) != len(asked):
        raise ValueError(f"a group is asked for twice: {asked}")
    if len(asked) < 2:
        raise ValueError("a classification or a mixture needs at least two groups")
    unknown = [group for group in asked if group not in known]
    if unknown:
        return asked, f"panel {panel.metadata.panel} has no group {', '.join(unknown)}; it has {', '.join(known)}"
    return tuple(group for group in known if group in set(asked)), None


def _panel_fields(panel: AncestryPanel) -> dict[str, object]:
    return {
        "panel": panel.metadata.panel,
        "panel_assembly": panel.metadata.assembly,
        "panel_version": panel.metadata.version,
        "panel_content_sha256": panel.metadata.content_sha256,
        "panel_method": panel.metadata.method,
    }


def _site_counts(dosages: SiteDosages, n_panel: int) -> dict[str, object]:
    return {
        "n_sites_panel": n_panel,
        "n_sites_used": dosages.n_used,
        "n_sites_observed": dosages.n_observed,
        "n_sites_absent_as_reference": dosages.n_absent_as_reference,
        "n_sites_unusable": dosages.n_unusable,
        "n_sites_ref_unstated": dosages.n_ref_unstated,
        "n_sites_panel_ref_mismatch": dosages.n_panel_ref_mismatch,
        "n_sites_class_not_carried": dosages.n_class_not_carried,
        "n_sites_excluded_region": dosages.n_excluded_region,
        "filtered_absence_facets": dosages.filtered_absence_facets,
        "coverage": dosages.n_used / n_panel if n_panel else 0.0,
    }


def _too_few(dosages: SiteDosages, n_panel: int, coverage_floor: float, min_sites: int) -> str | None:
    """Why there are too few sites to answer on, or None."""
    coverage = dosages.n_used / n_panel if n_panel else 0.0
    if dosages.n_used < min_sites:
        return f"{dosages.n_used} of {n_panel} panel sites read, below the floor of {min_sites:.0f} sites{dosages.left_out}"
    if coverage < coverage_floor:
        return f"{dosages.n_used} of {n_panel} panel sites read ({coverage:.3f}), below the floor {coverage_floor}{dosages.left_out}"
    return None


def _carriers_only(dosages: SiteDosages, panel: AncestryPanel, chosen: Sequence[str]) -> str | None:
    """`sites.carriers_only` over the panel's sites: the person's copies where a genotype was read, against
    the mean frequency of `alt` there over the groups asked for (a group that states none at a site is passed over)."""
    read, copies = _read_genotypes(dosages)
    frequencies = panel.frequencies()[:, [panel.groups.index(group) for group in chosen]][read]
    known = ~np.isnan(frequencies).all(axis=1)
    return carriers_only(dosages.n_silent, copies[known], np.nanmean(frequencies[known], axis=1), dosages.n_used)


def _read(
    loaded: Loaded, panel: AncestryPanel, facet_id: str | None, exclude_regions: Path | None
) -> tuple[object, SiteDosages | None, dict[str, object], str | None]:
    """The facet, its dosages at the panel's sites, the fields every answer carries, and an assembly refusal."""
    facet = facet_of(loaded, facet_id)
    common: dict[str, object] = {
        **_panel_fields(panel),
        "facet_ids": (facet.facet_id,),
        "facet_assembly": facet.assembly_label,
    }
    if facet.assembly_label is None:
        return facet, None, common, "assembly_unknown"
    if facet.assembly_label != panel.metadata.assembly:
        return facet, None, common, "assembly_mismatch"
    dosages = site_dosages(loaded, facet, panel.sites, exclude_regions=exclude_regions)
    return facet, dosages, common, None


def _assembly_detail(facet, panel: AncestryPanel, reason: str) -> str:
    if reason == "assembly_unknown":
        return f"the facet states no assembly; panel {panel.metadata.panel} is on {panel.metadata.assembly}"
    return f"the facet is on {facet.assembly_label}; panel {panel.metadata.panel} is on {panel.metadata.assembly}"


def _read_genotypes(dosages: SiteDosages) -> tuple[np.ndarray, np.ndarray]:
    """The sites with a genotype (a boolean over the panel's sites) and their copies of `alt` as `int8`."""
    read = (dosages.dosage >= 0) & (dosages.dosage <= 2)
    return read, dosages.dosage[read].astype(np.int8)


# --- the frequency classifier ----------------------------------------------------------------------------------


def _prior_mean(ac: np.ndarray, an: np.ndarray) -> np.ndarray:
    """Per site, the frequency every group is shrunk toward: the mean over groups of each group's own frequency,
    with half an allele of each kind added, so a group nothing was read of at a site counts as one half."""
    return ((ac + 0.5) / (an + 1.0)).mean(axis=1)


def _log_tables(ac: np.ndarray, an: np.ndarray, prior_mean: np.ndarray, prior_alleles: float) -> np.ndarray:
    """`log P(genotype | group)` per site for 0, 1 and 2 copies of `alt`: (3, sites, groups).

    The posterior predictive of two alleles under a Beta(m p, m (1 - p)) prior on the group's frequency, m being
    `prior_alleles` and p the site's `prior_mean`. A group of few alleles is pulled further toward p than a large
    one, which is what the prior is for.
    """
    a = ac + prior_alleles * prior_mean[:, None]
    b = (an - ac) + prior_alleles * (1.0 - prior_mean[:, None])
    s = a + b
    den = np.log(s) + np.log(s + 1.0)
    return np.stack(
        [
            np.log(b) + np.log(b + 1.0) - den,
            np.log(2.0) + np.log(a) + np.log(b) - den,
            np.log(a) + np.log(a + 1.0) - den,
        ]
    )


def _scores(copies: np.ndarray, tables: np.ndarray) -> np.ndarray:
    """One person's summed log-likelihood per group, over the sites read (`tables` already cut to them)."""
    total = np.zeros(tables.shape[2], dtype=np.float64)
    for genotype in (0, 1, 2):
        total += tables[genotype][copies == genotype].sum(axis=0, dtype=np.float64)
    return total


def genotype_log_tables(
    panel: AncestryPanel, groups: Sequence[str], prior_alleles: float, *, keep: np.ndarray | None = None
) -> np.ndarray:
    """`log P(genotype | group)` for 0, 1 and 2 copies of `alt`: (3, sites, groups), `groups` in the order given.

    The prior each group is shrunk toward is the mean over *these* groups of their own frequencies, taken over
    the panel's whole site table before `keep` cuts it: a site a person did not read still says what the groups
    look like at the sites they did. `keep` is a boolean over the panel's sites, the sites a reading kept.

    `classify_frequency` calls this for one person; a calibration run (`scripts/ancestry_calibrate.py`) calls it
    once per candidate `prior_alleles` and cuts the tables per person, so the numbers it fits on are the
    library's own.
    """
    counts = panel.counts()
    index = [panel.groups.index(group) for group in groups]
    ac = counts.ac[:, index].astype(np.float64)
    an = counts.an[:, index].astype(np.float64)
    prior_mean = _prior_mean(ac, an)
    if keep is None:
        return _log_tables(ac, an, prior_mean, prior_alleles)
    return _log_tables(ac[keep], an[keep], prior_mean[keep], prior_alleles)


def group_log_likelihoods(tables: np.ndarray, copies: np.ndarray) -> np.ndarray:
    """One person's summed log-likelihood under each group, `tables` already cut to the sites `copies` covers.

    `copies` is that person's copies of `alt` at those sites, 0, 1 or 2. Their differences order the groups;
    the probabilities a reader reports come of dividing them by a temperature (`_posterior`).
    """
    if copies.shape[0] != tables.shape[1]:
        raise ValueError(f"{copies.shape[0]} genotypes against {tables.shape[1]} sites of the tables")
    return _scores(copies, tables)


def _posterior(scores: np.ndarray, temperature: float) -> np.ndarray:
    """Probabilities over the groups from log-likelihoods divided by the temperature."""
    scaled = (scores - scores.max()) / temperature
    weights = np.exp(scaled)
    return weights / weights.sum()


def _fitted_numbers(
    panel: AncestryPanel, method: str, asked: dict[str, float | None], defaults: dict[str, float]
) -> tuple[dict[str, float], str, str | None]:
    """Each number, where they came from together, and the panel's basis where it supplied one of them. Each is read as
    `_counts_reading.setting` reads it, and must be above 0: a prior or a temperature of 0 or less gives no probabilities."""
    used: dict[str, float] = {}
    sources: dict[str, str] = {}
    for name, given in asked.items():
        used[name], sources[name] = setting(panel, method, name, given, defaults[name])
        if used[name] <= 0:
            raise ValueError(f"{name} is {used[name]}, not a number above 0")
    kinds = set(sources.values())
    together = kinds.pop() if len(kinds) == 1 else "caller" if "caller" in kinds else "default"
    stored = panel.fitted_for(method)
    return used, together, stored.basis if stored is not None and "panel" in sources.values() else None


def classify_frequency(
    loaded: Loaded,
    panel: AncestryPanel,
    *,
    facet_id: str | None = None,
    groups: Sequence[str] | None = None,
    prior_alleles: float | None = None,
    temperature: float | None = None,
    coverage_floor: float = DEFAULT_COVERAGE_FLOOR,
    min_sites: int | None = None,
    exclude_regions: Path | None = None,
) -> FrequencyClassification:
    """Which of the panel's groups the facet's genotypes are likeliest under, with a probability for each.

    The panel must carry the groups' allele counts (`AncestryPanel.carries_counts()`): the prior shrinks a group by
    the alleles behind its frequencies, and a panel of bare frequencies has none. Such a panel is refused with
    `frequencies_only`, and one holding no group data at all with `no_group_data`; no sample size is
    ever assumed for either.

    `groups` answers over a subset of the panel's groups (every one of them by default), which is how a panel of
    many groups is read as the few a caller means. `prior_alleles` and `temperature` override the panel's own
    fitted numbers for this method; where neither the caller nor the panel states one, the module's default is used
    and the result says so (`fitted_from`, `temperature_fitted`).

    Unknown, with its reason: the facet states no assembly or another one (`assembly_unknown`, `assembly_mismatch`),
    the panel does not fit (`frequencies_only`, `no_group_data`), or too few of the panel's sites were
    read (`too_few_sites`, by `min_sites` and `coverage_floor`).

    The answer is a probability among this panel's groups. It is not a statement of where anyone comes from, and a
    person whose own group the panel lacks still gets the nearest one.
    """
    chosen, missing = _chosen_groups(panel, groups)
    floor, _ = setting(panel, FREQUENCY_METHOD, "min_sites", min_sites, FREQUENCY_MIN_SITES)
    facet, dosages, common, refusal = _read(loaded, panel, facet_id, exclude_regions)
    common = {**common, "method": FREQUENCY_METHOD, "groups_read": chosen}
    if missing is not None:
        return FrequencyClassification(**common, reason="group_missing", detail=missing)
    if refusal is not None:
        return FrequencyClassification(**common, reason=refusal, detail=_assembly_detail(facet, panel, refusal))
    carried = panel.carries_counts()
    if not carried:
        return FrequencyClassification(**common, reason=carried.reason, detail=carried.detail)

    n_panel = panel.table.height
    measured = {**common, **_site_counts(dosages, n_panel)}
    too_few = _too_few(dosages, n_panel, coverage_floor, floor)
    if too_few is not None:
        return FrequencyClassification(**measured, reason="too_few_sites", detail=too_few)
    carriers = _carriers_only(dosages, panel, chosen)
    if carriers is not None:
        return FrequencyClassification(**measured, reason="carriers_only", detail=carriers)

    numbers, fitted_from, basis = _fitted_numbers(
        panel,
        FREQUENCY_METHOD,
        {"prior_alleles": prior_alleles, "temperature": temperature},
        {"prior_alleles": DEFAULT_PRIOR_ALLELES, "temperature": DEFAULT_TEMPERATURE},
    )
    stored = panel.fitted_for(FREQUENCY_METHOD)
    temperature_fitted = stored is not None and temperature is None and "temperature" in stored.parameters
    read, copies = _read_genotypes(dosages)
    tables = genotype_log_tables(panel, chosen, numbers["prior_alleles"], keep=read)
    scores = group_log_likelihoods(tables, copies)
    probabilities = _posterior(scores, numbers["temperature"])
    order = sorted(range(len(chosen)), key=lambda k: (-probabilities[k], chosen[k]))
    leader, runner_up = order[0], order[1]
    logger.info(
        "%s on panel %s (%s): %d of %d sites read, %s leads at %.3f",
        facet.facet_id, panel.metadata.panel, panel.metadata.assembly, dosages.n_used, n_panel,
        chosen[leader], probabilities[leader],
    )
    return FrequencyClassification(
        **measured,
        estimate=chosen[leader],
        probabilities={group: float(probabilities[k]) for k, group in enumerate(chosen)},
        margin=float(probabilities[leader] - probabilities[runner_up]),
        log_likelihoods={group: float(scores[k]) for k, group in enumerate(chosen)},
        group_to_continental={group: broad_groups(panel)[group] for group in chosen},
        prior_alleles=numbers["prior_alleles"],
        temperature=numbers["temperature"],
        temperature_fitted=temperature_fitted,
        fitted_from=fitted_from,
        fitted_basis=basis,
    )


# --- the mixture -----------------------------------------------------------------------------------------------


class _Mixture:
    """One person's copies of `alt` and the groups' frequencies at the sites read, with what every round of the fit needs
    of them worked out once (RM403): the frequencies of the other allele, each site's weighted alleles, and the arrays a
    round writes into. The arithmetic and its order are those of the formulas, so the shares keep every bit.

    `p` is always `probability(q)`, each site's probability that one allele of a person with shares `q` carries `alt`;
    the likelihood and the update both start from it, so a round works it out once per `q`.
    """

    def __init__(self, copies: np.ndarray, freqs: np.ndarray, weights: np.ndarray) -> None:
        self.freqs = freqs
        self.others = 1.0 - freqs
        self.weights = weights
        self.copies = copies
        self.ref_copies = 2.0 - copies
        self.weighted_alt = weights * copies
        self.weighted_ref = weights * self.ref_copies
        self._one, self._other = np.empty_like(copies), np.empty_like(copies)

    def probability(self, q: np.ndarray) -> np.ndarray:
        return self.freqs @ q

    def log_likelihood(self, p: np.ndarray) -> float:
        """Weighted log-likelihood, the binomial coefficient left out (it does not depend on the shares)."""
        alt = np.multiply(self.copies, np.log(p, out=self._one), out=self._one)
        ref = np.log1p(np.negative(p, out=self._other), out=self._other)
        np.add(alt, np.multiply(self.ref_copies, ref, out=ref), out=alt)
        return float(np.sum(np.multiply(self.weights, alt, out=alt)))

    def em_step(self, q: np.ndarray, p: np.ndarray) -> np.ndarray:
        """One EM update of `q`: each allele's source group is the hidden variable."""
        alt_share = np.divide(self.weighted_alt, p, out=self._one)
        ref_share = np.subtract(1.0, p, out=self._other)
        np.divide(self.weighted_ref, ref_share, out=ref_share)
        counts = q * (self.freqs.T @ alt_share + self.others.T @ ref_share)
        return counts / counts.sum()


def _fit(
    copies: np.ndarray,
    freqs: np.ndarray,
    weights: np.ndarray | None = None,
    start: np.ndarray | None = None,
    tolerance: float = 1e-7,
    max_iterations: int = 2000,
    likelihood_tolerance: float = 1e-6,
) -> tuple[np.ndarray, float, int, bool]:
    """Maximum-likelihood shares over the columns of `freqs`: the shares, the log-likelihood, rounds, convergence.

    EM with SQUAREM extrapolation (Varadhan and Roland 2008). An extrapolated point that leaves the simplex is
    shortened toward the plain EM point, and one that does worse than it is replaced by it, so a round never lowers
    the likelihood. It stops when no share moves by `tolerance` or a round gains less than `likelihood_tolerance`,
    and only once no group near zero is still being held back: EM moves such a group slowly, so it is lifted and
    the search goes on.

    It runs at one BLAS thread (RM403), as the bootstrap's replicates do (RM307): a round is a dozen products of a few
    hundred microseconds each, and between them a second thread only spins until the next, which on a machine with other
    work stretched one fit over a genome to eight minutes. Several threads also split a product's sums, so the last digits
    moved with the machine's thread count; at one they do not.
    """
    with threadpool_limits(limits=1, user_api="blas"):
        return _fit_at_this_thread_count(copies, freqs, weights, start, tolerance, max_iterations, likelihood_tolerance)


def _fit_at_this_thread_count(
    copies: np.ndarray, freqs: np.ndarray, weights: np.ndarray | None, start: np.ndarray | None,
    tolerance: float, max_iterations: int, likelihood_tolerance: float,
) -> tuple[np.ndarray, float, int, bool]:
    n_groups = freqs.shape[1]
    copies = copies.astype(np.float64)
    weights = np.ones(len(copies)) if weights is None else weights
    q = np.full(n_groups, 1.0 / n_groups) if start is None else start / start.sum()
    model = _Mixture(copies, freqs, weights)
    p = model.probability(q)
    current = model.log_likelihood(p)
    for iteration in range(1, max_iterations + 1):
        q1 = model.em_step(q, p)
        q2 = model.em_step(q1, model.probability(q1))
        r = q1 - q
        v = (q2 - q1) - r
        candidate, candidate_p = q2, model.probability(q2)
        value = model.log_likelihood(candidate_p)
        if np.any(v != 0):
            alpha = min(-1.0, -np.sqrt(r @ r) / np.sqrt(v @ v))
            extrapolated = q - 2 * alpha * r + alpha * alpha * v
            for _ in range(8):
                if np.all(extrapolated > 0):
                    break
                alpha = (alpha - 1.0) / 2.0
                extrapolated = q - 2 * alpha * r + alpha * alpha * v
            if np.all(extrapolated > 0):
                extrapolated = extrapolated / extrapolated.sum()
                extrapolated = model.em_step(extrapolated, model.probability(extrapolated))
                extrapolated_p = model.probability(extrapolated)
                extrapolated_value = model.log_likelihood(extrapolated_p)
                if extrapolated_value >= value:
                    candidate, candidate_p, value = extrapolated, extrapolated_p, extrapolated_value
        moved = float(np.max(np.abs(candidate - q)))
        gained = value - current
        q, p, current = candidate, candidate_p, value
        if moved < tolerance or gained < likelihood_tolerance:
            held_back = (model.em_step(q, p) / q) > 1 + 1e-3
            if not held_back.any():
                return q, current, iteration, True
            q = np.where(held_back, np.maximum(q, 1e-2), q)
            q = q / q.sum()
            p = model.probability(q)
            current = model.log_likelihood(p)
    return q, current, max_iterations, False


def _bootstrap(
    copies: np.ndarray, freqs: np.ndarray, blocks: np.ndarray, start: np.ndarray, replicates: int, seed: int
) -> np.ndarray:
    """`replicates` refits, each on blocks of the genome drawn with replacement: draws by groups.

    The replicates run at one BLAS thread (RM307, as the PCA jackknife does): each fit is small, and at the default
    thread count they wait on one another.
    """
    rng = np.random.default_rng(seed)
    n_blocks = int(blocks.max()) + 1 if blocks.size else 0
    drawn = np.empty((replicates, freqs.shape[1]))
    with threadpool_limits(limits=1, user_api="blas"):
        for i in range(replicates):
            counts = np.bincount(rng.integers(0, n_blocks, n_blocks), minlength=n_blocks)
            weights = counts[blocks].astype(np.float64)
            used = weights > 0
            drawn[i] = _fit(copies[used], freqs[used], weights[used], start, tolerance=1e-6, max_iterations=500)[0]
    return drawn


def group_mixture(
    loaded: Loaded,
    panel: AncestryPanel,
    *,
    facet_id: str | None = None,
    groups: Sequence[str] | None = None,
    n_bootstrap: int = MIXTURE_BOOTSTRAP,
    block_bp: int = MIXTURE_BLOCK_BP,
    seed: int = 0,
    af_floor: float = AF_FLOOR,
    coverage_floor: float = DEFAULT_COVERAGE_FLOOR,
    min_sites: int | None = None,
    exclude_regions: Path | None = None,
) -> GroupMixture:
    """Fit the facet as a mixture of the panel's groups, holding their frequencies: the shares and their errors.

    The model is supervised ADMIXTURE's (Alexander and others 2009; iAdmix, Bansal and Libiger 2015): with shares
    `q` and a site's frequency `f_k` of `alt` in group `k`, each of the person's two alleles carries `alt` with
    probability `sum_k q_k f_k` (Hardy-Weinberg within each group), so the copies read are Binomial(2, p). It runs
    on whatever the panel states per group, counts or bare frequencies alike, since only the frequencies are read.

    With `n_bootstrap` replicates (none by default, else at least 2), blocks of `block_bp` base pairs are drawn with replacement for each: the standard
    deviation of the draws per group is `proportion_errors`, and `proportion_low` and `proportion_high` are their
    2.5th and 97.5th percentiles. `seed` fixes them, so two runs of one call give one answer.

    Where the sites fitted lie in fewer than `MIN_BLOCKS` stretches of the genome, no bootstrap runs and there are no
    errors: `error_reason` is `too_few_blocks` and the shares still answer (`MIXTURE_ERROR_REASONS`).

    `broad_shares` is the same fit summed over the broad groups the panel folds its groups onto; its interval comes
    from the draws summed within each draw, never from its members' ends added.

    Unknown, with its reason: `assembly_unknown`, `assembly_mismatch`, `no_group_data` (a panel of loadings
    alone), or `too_few_sites`. A site where a group asked for states no frequency is left out of the fit and
    counted in `n_sites_group_unknown`.

    A share says which reference groups' allele frequencies explain the genome best — "like this reference group" —
    never that an ancestor belonged to one. A person from a population the panel lacks is fitted as a mixture of
    the nearest groups it has.
    """
    if n_bootstrap < 0 or n_bootstrap == 1:
        raise ValueError("n_bootstrap is 0 for no errors, or at least 2: one draw has no spread")
    chosen, missing = _chosen_groups(panel, groups)
    floor, _ = setting(panel, MIXTURE_METHOD, "min_sites", min_sites, FREQUENCY_MIN_SITES)
    facet, dosages, common, refusal = _read(loaded, panel, facet_id, exclude_regions)
    common = {**common, "method": MIXTURE_METHOD, "groups_read": chosen}
    if missing is not None:
        return GroupMixture(**common, reason="group_missing", detail=missing)
    if refusal is not None:
        return GroupMixture(**common, reason=refusal, detail=_assembly_detail(facet, panel, refusal))
    if panel.metadata.group_data is None:
        return GroupMixture(**common, reason="no_group_data", detail=panel.carries_counts().detail)

    n_panel = panel.table.height
    measured = {**common, **_site_counts(dosages, n_panel)}
    too_few = _too_few(dosages, n_panel, coverage_floor, floor)
    if too_few is not None:
        return GroupMixture(**measured, reason="too_few_sites", detail=too_few)
    carriers = _carriers_only(dosages, panel, chosen)
    if carriers is not None:
        return GroupMixture(**measured, reason="carriers_only", detail=carriers)

    index = [panel.groups.index(group) for group in chosen]
    frequencies = panel.frequencies()[:, index]
    read, _ = _read_genotypes(dosages)
    known = np.isfinite(frequencies).all(axis=1)
    usable = read & known
    n_group_unknown = int(np.count_nonzero(read & ~known))
    measured = {**measured, "n_sites_group_unknown": n_group_unknown}
    if int(np.count_nonzero(usable)) < floor:
        return GroupMixture(
            **measured,
            reason="too_few_sites",
            detail=(
                f"{int(np.count_nonzero(usable))} of {n_panel} panel sites can be fitted "
                f"({n_group_unknown} read sites have no frequency for a group asked for), below the floor of {floor:.0f}{dosages.left_out}"
            ),
        )

    freqs = np.clip(frequencies[usable], af_floor, 1.0 - af_floor)
    fitted = dosages.dosage[usable].astype(np.float64)
    q, likelihood, iterations, converged = _fit(fitted, freqs)
    # The sites are sorted into genome order before the blocks are drawn, by `_counts_reading.genome_blocks` as the
    # two RM395 methods draw theirs: a panel's file order carries no meaning, so a block, and with it every draw, must
    # not move with how the panel happened to be written. `sorted_index` carries the copies and frequencies along.
    sorted_sites = panel.table.filter(pl.Series(usable)).with_row_index("row").sort(pl.col("chrom").replace_strict(CONTIG_RANK, return_dtype=pl.UInt16), "pos")
    sorted_index = sorted_sites["row"].to_numpy()
    blocks = genome_blocks(sorted_sites, block_bp)
    n_blocks = int(blocks.max()) + 1 if blocks.size else 0
    draws, error_reason = None, "not_requested" if n_bootstrap == 0 else None
    if n_bootstrap > 0 and n_blocks < MIN_BLOCKS:
        error_reason = "too_few_blocks"
    elif n_bootstrap > 0:
        start = 0.9 * q + 0.1 / len(chosen)  # EM cannot leave an exact zero
        draws = _bootstrap(fitted[sorted_index], freqs[sorted_index], blocks, start, n_bootstrap, seed)
    folds = broad_groups(panel)
    broad_of = {group: folds[group] or UNASSIGNED_BROAD_GROUP for group in chosen}
    broad_names = sorted(set(broad_of.values()))
    members = {name: [k for k, group in enumerate(chosen) if broad_of[group] == name] for name in broad_names}
    logger.info(
        "%s on panel %s (%s): %d of %d sites fitted over %d groups, largest share %s %.3f",
        facet.facet_id, panel.metadata.panel, panel.metadata.assembly, int(np.count_nonzero(usable)), n_panel,
        len(chosen), chosen[int(np.argmax(q))], float(q.max()),
    )
    leader = int(np.argmax(q))
    runner_up = int(np.argsort(q)[-2])
    return GroupMixture(
        **measured,
        estimate=chosen[leader],
        margin=float(q[leader] - q[runner_up]),
        proportions={group: float(q[k]) for k, group in enumerate(chosen)},
        proportion_method=MIXTURE_METHOD,
        proportion_errors=None if draws is None else {group: float(draws[:, k].std(ddof=1)) for k, group in enumerate(chosen)},
        error_method=None if draws is None else "block_bootstrap",
        proportion_low=None if draws is None else {g: float(np.quantile(draws[:, k], 0.025)) for k, g in enumerate(chosen)},
        proportion_high=None if draws is None else {g: float(np.quantile(draws[:, k], 0.975)) for k, g in enumerate(chosen)},
        broad_shares={name: float(sum(q[k] for k in members[name])) for name in broad_names},
        broad_low=None if draws is None else {n: float(np.quantile(draws[:, members[n]].sum(axis=1), 0.025)) for n in broad_names},
        broad_high=None if draws is None else {n: float(np.quantile(draws[:, members[n]].sum(axis=1), 0.975)) for n in broad_names},
        broad_of_group=broad_of,
        group_to_continental={group: folds[group] for group in chosen},
        n_bootstrap=n_bootstrap,
        bootstrap_seed=seed,
        block_bp=block_bp,
        n_blocks=n_blocks,
        error_reason=error_reason,
        af_floor=af_floor,
        log_likelihood=likelihood,
        iterations=iterations,
        converged=converged,
    )
