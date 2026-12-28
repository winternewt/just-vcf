"""A genome as a mixture of a few ancient source groups, with a distance that says when no mixture fits (RM395).

A panel of allele counts (`load_panel`) holds, per site, each source's copies of `alt` (`x`) among the alleles read
there (`n`). `ancient_mixture` finds the shares of the sources whose mixed frequencies lie nearest a facet's genotypes.
A share says how much of the genome is **like this reference group**, never where anyone comes from.

**Each source's sampling noise is taken off.** An ancient source is a few dozen people, most of them read as one allele
a site, so its frequencies rest on tens of alleles. A fit that takes them as exact makes a source look less like its
own people than it is, the more so the fewer its alleles. Here the shares `q`, none below 0 and summing to 1, minimise

    sum_s (y_s - sum_k q_k f_ks)^2 - sum_k q_k^2 sum_s v_ks

where `y` is the person's share of `alt` at a site (0, 0.5 or 1), `f = x / n`, and `v = f (1 - f) / (n - 1)` is the
unbiased estimate of the sampling variance of `f`, the correction ADMIXTOOLS makes (Patterson et al. 2012, Genetics
192). It reads `n`, so a panel of bare frequencies is refused (`frequencies_only`) and no `n` is assumed. The minimum is
exact: every subset of the sources is solved.

**The distance from the model.** With `p = sum_k q_k f_k` and `h` 1 at a heterozygous site,

    sum_s [(y_s - p_s)^2 - h_s / 4 - sum_k q_k^2 v_ks] / sum_s p_s (1 - p_s)

estimates the squared difference between the frequencies of the person's own population and the fitted mixture's, over
heterozygosity. It is about 0 for a mixture of the sources and grows with ancestry they lack. Over the limit there are
no shares (`no_fit`).

**What the distance does not see.** It assumes that a person's two alleles at a site come from one population. For a
child of parents from two populations with frequencies `a` and `b`, `h / 4` takes `(a - b)^2 / 4` too much off, so the
distance can fall below 0. `heterozygosity_excess` is the number that shows such a person: well above 0. Whether to
answer for one is a gate, and gates are the caller's. The other way round, a sample called from one read a site has no
heterozygous sites and is far from every mixture: no answer, whoever it is.

Ported from just-dna-lite's `ancestry/ancient.py` (docs/PROVENANCE.md; docs/ANCESTRY_PANELS.md has what differs).
"""

from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from pydantic import field_validator, model_validator

from just_vcf.ancestry._counts_reading import READING_REASONS, CountsPanelAnswer, read_counts_panel, setting
from just_vcf.ancestry.panels import AncestryPanel
from just_vcf.loading import Loaded

METHOD = "ancient_mixture"
"""The name its numbers go under in a panel's `fitted`, each a single number: `distance_limit`,
`min_sites` and `min_alleles`."""

ANCIENT_MIXTURE_REASONS: frozenset[str] = READING_REASONS | {"no_fit"}
"""Why there are no shares (`AncientMixture.reason`). Grows additively.

- `frequencies_only`, `no_group_data`: the panel has no sample sizes, or nothing per group (`carries_counts`).
- `group_missing`: a source asked for is not in the panel.
- `assembly_unknown`, `assembly_mismatch`: the facet names no assembly, or not the panel's.
- `too_few_sites`: fewer sites read than `min_sites`.
- `too_few_blocks`: the sites read lie in too few stretches of the genome for an interval.
- `carriers_only`: the file lists variants, does not say what its silence means, and so was read almost only where the
  person carries `alt`.
- `no_fit`: every mixture of the sources is farther from the genome than `distance_limit`.
"""

MIXTURE_FITS: frozenset[str] = frozenset({"inside", "edge"})
"""How an answered mixture lies among its sources (`AncientMixture.fit`).

- `inside`: every source's share, and the low end of its interval, is at least `EDGE_SHARE` (0.01).
- `edge`: the fit is close, and a source is at 0 or its interval reaches it. A person with some ancestry the sources lack,
  too little for `no_fit`, ends up here too, so the shares are to be read with more care.
"""

DEFAULT_MIN_ALLELES = 20
"""A site is used where every source has at least this many alleles read there."""
DEFAULT_MIN_SITES = 50_000
"""just-dna-lite's floor, chosen and not measured, on a panel of 166,087 sites."""
DEFAULT_DISTANCE_LIMIT = 0.06
"""just-dna-lite's limit, just above the largest distance (0.054) among 254 present-day Europeans against three
sources, measured on its own panel from AADR v62.0. Another panel or other sources should state their own, in `fitted`."""
DEFAULT_BOOTSTRAP = 200
EDGE_SHARE = 0.01
MAX_SOURCES = 8
"""The solver tries every subset of the sources, 255 of them at eight, for each bootstrap draw."""


class AncientMixture(CountsPanelAnswer):
    """The shares of a genome over a panel's source groups, or the reason there are none. True as a bool when answered."""

    sources: tuple[str, ...]
    shares: dict[str, float] | None = None
    """How much of the genome is like each source, summing to 1."""
    errors: dict[str, float] | None = None
    """The standard error of each share: the spread of the bootstrap draws."""
    low: dict[str, float] | None = None
    high: dict[str, float] | None = None
    """The 2.5 and 97.5 % points of the bootstrap draws over 5 Mb stretches. They hold the chance in which sites were
    read, not whether these are the right sources."""
    fit: str | None = None
    """One of `MIXTURE_FITS`, null where there are no shares."""
    distance: float | None = None
    """The distance from the model (module docstring). Given with `no_fit` too."""
    distance_limit: float | None = None
    distance_limit_from: str | None = None
    """Who set the limit: `caller`, `panel` (its `fitted` numbers) or `default`."""
    heterozygosity_excess: float | None = None
    """Heterozygous sites beyond what the fitted mixture predicts, as a share of the prediction. About 0 for a person of
    one randomly mating population; well above 0 for a child of parents from two; below 0 where the parents are related
    or the file misses heterozygous sites. Given with `no_fit` too."""
    n_bootstrap: int | None = None

    @field_validator("reason")
    @classmethod
    def _known_reason(cls, value: str | None) -> str | None:
        if value is not None and value not in ANCIENT_MIXTURE_REASONS:
            raise ValueError(f"unknown reason {value!r}; known: {sorted(ANCIENT_MIXTURE_REASONS)}")
        return value

    @field_validator("fit")
    @classmethod
    def _known_fit(cls, value: str | None) -> str | None:
        if value is not None and value not in MIXTURE_FITS:
            raise ValueError(f"unknown fit {value!r}; known: {sorted(MIXTURE_FITS)}")
        return value

    @model_validator(mode="after")
    def _answer_or_reason(self) -> "AncientMixture":
        given = {value is not None for value in (self.shares, self.errors, self.low, self.high, self.fit)}
        if given != {self.reason is None}:
            raise ValueError("an answer has shares, errors, an interval and a fit, and no reason; no answer has a reason and none of them")
        return self

    def __bool__(self) -> bool:
        return self.shares is not None


@dataclass(frozen=True)
class MomentFit:
    """The fit as numbers, in the order of the sources."""

    q: np.ndarray
    draws: np.ndarray
    """The bootstrap's shares, draws by sources."""
    distance: float
    heterozygosity_excess: float


def ancient_mixture(
    loaded: Loaded,
    panel: AncestryPanel,
    *,
    sources: Sequence[str] | None = None,
    facet_id: str | None = None,
    exclude_regions: Path | None = None,
    min_alleles: int | None = None,
    min_sites: int | None = None,
    distance_limit: float | None = None,
    n_bootstrap: int = DEFAULT_BOOTSTRAP,
    seed: int = 0,
) -> AncientMixture:
    """The shares of a facet's genome over `sources`, groups of a counts panel (all of the panel's when None).

    The facet is read through `site_dosages`, with `exclude_regions` as it takes it. `min_sites`, `min_alleles`
    (the fewest alleles read in every source for a site to be used) and `distance_limit` come from the caller, else from
    the panel's `fitted` numbers for `ancient_mixture`, else from the defaults here. The
    same inputs and `seed` give the same answer, whatever the order of the panel's rows.
    """
    names = tuple(panel.groups if sources is None else sources)
    if len(set(names)) != len(names):
        raise ValueError(f"a source is named twice in {names}")
    if len(names) == 1 or sources is not None and not names:
        raise ValueError("a mixture needs at least two sources")
    if len(names) > MAX_SOURCES:
        raise ValueError(f"{len(names)} sources, at most {MAX_SOURCES}; name the ones to use with sources")
    least, _ = setting(panel, METHOD, "min_alleles", min_alleles, DEFAULT_MIN_ALLELES)
    if least < 2:
        raise ValueError("min_alleles is at least 2: one allele has no sampling variance to take off")
    if n_bootstrap < 2:
        raise ValueError("n_bootstrap is at least 2")
    floor, _ = setting(panel, METHOD, "min_sites", min_sites, DEFAULT_MIN_SITES)
    limit, limit_from = setting(panel, METHOD, "distance_limit", distance_limit, DEFAULT_DISTANCE_LIMIT)

    reading = read_counts_panel(
        loaded, panel, dict.fromkeys(names, least), min_sites=floor, facet_id=facet_id, exclude_regions=exclude_regions
    )
    if reading.stopped:
        return AncientMixture(**reading.measured, sources=names)
    fit = moment_fit(reading.copies, reading.ac, reading.an, reading.block, n_bootstrap, seed)
    measured = {
        **reading.measured,
        "sources": names,
        "distance": fit.distance,
        "distance_limit": limit,
        "distance_limit_from": limit_from,
        "heterozygosity_excess": fit.heterozygosity_excess,
        "n_bootstrap": n_bootstrap,
    }
    if fit.distance > limit:
        return AncientMixture(
            **measured, reason="no_fit", detail=f"the nearest mixture of {', '.join(names)} is {fit.distance:.4f} away, over the limit of {limit}"
        )

    def named(values: np.ndarray) -> dict[str, float]:
        return dict(zip(names, values.tolist(), strict=True))

    low, high = np.quantile(fit.draws, [0.025, 0.975], axis=0)
    return AncientMixture(
        **measured,
        shares=named(fit.q),
        errors=named(fit.draws.std(axis=0, ddof=1)),
        low=named(low),
        high=named(high),
        fit="edge" if min(float(low.min()), float(fit.q.min())) < EDGE_SHARE else "inside",
    )


def moment_fit(copies: np.ndarray, ac: np.ndarray, an: np.ndarray, block: np.ndarray, n_bootstrap: int, seed: int) -> MomentFit:
    """The fit of a diploid person's copies of `alt` to the sources' counts (sites by sources), with a bootstrap over the
    blocks. `einsum` and not a matrix product: a threaded BLAS may add in another order from run to run."""
    f = ac / an
    noise = f * (1 - f) / (an - 1)
    y = copies / 2.0
    n_blocks, k = int(block.max()) + 1, f.shape[1]
    squares, taken_off, products = np.zeros((n_blocks, k, k)), np.zeros((n_blocks, k)), np.zeros((n_blocks, k))
    np.add.at(squares, block, f[:, :, None] * f[:, None, :])
    np.add.at(taken_off, block, noise)
    np.add.at(products, block, f * y[:, None])

    def solve(weights: np.ndarray) -> np.ndarray:
        a = np.einsum("b,bij->ij", weights, squares) - np.diag(np.einsum("b,bi->i", weights, taken_off))
        return solve_on_simplex(a, np.einsum("b,bi->i", weights, products))

    q = solve(np.ones(n_blocks))
    rng = np.random.default_rng(seed)
    draws = np.array([solve(np.bincount(rng.integers(0, n_blocks, n_blocks), minlength=n_blocks).astype(np.float64)) for _ in range(n_bootstrap)])

    p = np.einsum("si,i->s", f, q)
    mixed_noise = np.einsum("si,i->s", noise, q**2)
    heterozygous = (copies == 1).astype(np.float64)
    distance = ((y - p) ** 2 - heterozygous / 4 - mixed_noise).sum() / (p * (1 - p)).sum()
    # 2 f (1 - f) of a noisy frequency falls short of 2 p (1 - p) by twice its variance.
    expected = 2 * p * (1 - p) + 2 * mixed_noise
    return MomentFit(q, draws, float(distance), float((heterozygous - expected).sum() / expected.sum()))


def solve_on_simplex(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """The `q`, none below 0 and summing to 1, that minimises `q'Aq - 2 b'q`: the best stationary point over every subset
    of the sources. A subset of one always has a solution, so there always is one."""
    k = len(b)
    best_value, best = np.inf, np.zeros(k)
    for subset in range(1, 2**k):
        active = [i for i in range(k) if subset >> i & 1]
        system = np.zeros((len(active) + 1, len(active) + 1))
        system[:-1, :-1] = 2 * a[np.ix_(active, active)]
        system[:-1, -1] = 1.0
        system[-1, :-1] = 1.0
        solution = np.linalg.lstsq(system, np.append(2 * b[active], 1.0), rcond=None)[0][:-1]
        if np.any(solution < -1e-9) or abs(solution.sum() - 1) > 1e-6:
            continue
        q = np.zeros(k)
        q[active] = np.clip(solution, 0.0, None)
        q /= q.sum()
        value = float(q @ a @ q - 2 * b @ q)
        if value < best_value:
            best_value, best = value, q
    return best
