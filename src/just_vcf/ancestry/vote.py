"""A distance-weighted vote of the nearest reference people on a reference-PCA panel (RM396, D24).

`infer_ancestry` (`just_vcf.ancestry.pca`) votes by counting the `k` nearest reference samples, each worth one
vote, on the panel's first `dim_ref` axes. This module adds a second reading of the same panel, and changes
nothing about the first: `vote_ancestry` reads more axes, weighs each neighbour by its distance, whitens the
coordinates by the pooled within-population covariance first, divides the vote's log shares by one temperature
that belongs to the panel, merges the populations a panel says it cannot tell apart, and says when a genome is
close to no population of the panel at all.

D24 keeps this as the way a group is named: the vote names it, a distance cut says "fits none", and the
frequency likelihood (`classify_frequency`) tells close groups apart. The vote and a Gaussian on group centres
were equally accurate on just-dna-lite's held-out people (0.868 and 0.866 on 30 axes) and the vote's
probabilities were nearer the truth (calibration error 0.024 against 0.095).

Ported from just-dna-lite `ancestry/fine.py` under MIT (D22, docs/PROVENANCE.md). What did not come over: its
model file (`save_fine_model`/`load_fine_model`) and its registry of reader-facing population names, its
download of the panel, and its own reading of a sample's parquet. The whitening is fitted from the panel when
the panel is read, so there is no second file to keep in step with it; the merges and the temperature are the
panel's own, not constants of the code.

Nothing here reads a facet's silence differently from the rest of the package: a file that lists variants and
does not say what its silence means is refused by the shared `carriers_only` check, with that reason.
"""

import logging
from pathlib import Path
from typing import Mapping, NamedTuple

import numpy as np

from just_vcf.ancestry._projection import DEFAULT_MISSING, ReferencePCA, standardize
from just_vcf.ancestry.consensus import continental_of
from just_vcf.ancestry.pca import (
    DEFAULT_COVERAGE_FLOOR,
    DEFAULT_KNN_K,
    PcaPanel,
    facet_panel,
    margin,
    project_restricted,
    spans_kept_sites,
)
from just_vcf.ancestry.result import AncestryEstimate
from just_vcf.ancestry.sites import carriers_only, facet_of, site_dosages
from just_vcf.loading import Loaded

logger = logging.getLogger(__name__)

__all__ = [
    "DEFAULT_CLOSE_DISTANCE",
    "DEFAULT_VOTE_DIM",
    "DEFAULT_VOTE_TEMPERATURE",
    "VOTE_METHOD",
    "VOTE_SMOOTHING",
    "WITHIN_SHRINKAGE",
    "VoteReading",
    "Whitening",
    "fit_whitening",
    "panel_coordinates",
    "vote_ancestry",
    "vote_reading",
    "weighted_votes",
]

VOTE_METHOD = "pca_weighted_vote"

DEFAULT_VOTE_DIM = 30
"""Axes read, where the panel stores at least that many. just-dna-lite measured 0.868 of its held-out people
named right at 30 axes against 0.803 at the 10 `infer_ancestry` reads (its `docs/ancestry/panel_classifier.md`,
round 2, 3,329 people of the `hgdp_1kg` panel). A panel that stores fewer is read at all it stores."""

WITHIN_SHRINKAGE = 0.1
"""Share of its own diagonal mixed into the pooled within-population covariance before it is inverted, so that
a population of a handful of people cannot make a direction look free of variance."""

VOTE_SMOOTHING = 0.01
"""Votes every population starts with, so that none reads as impossible and the log is finite. With 73
populations it leaves each about 0.001 of the probability."""

DEFAULT_VOTE_TEMPERATURE = 1.0
"""The temperature when neither the caller nor the panel states one: the vote's log shares unchanged. A
temperature belongs to a panel and this method together and is calibrated on people held out of that panel
(`scripts/ancestry_calibrate.py`), so it is stored in the panel's `fitted`, never here. just-dna-lite fitted
0.4467 for its `hgdp_1kg` panel; that number holds for that panel alone."""

DEFAULT_CLOSE_DISTANCE: float | None = None
"""No distance cut unless the caller or the panel states one: a cut is a quantile of the panel's own people's
distances and means nothing on another panel. `fits_a_group` is then None, reason `no_distance_limit`, and the
group is still named. just-dna-lite's 7.68 for `hgdp_1kg` is the 95th percentile over its 3,330 people."""


class Whitening:
    """`(coords - centre) @ transform` has the identity as its pooled within-population covariance."""

    __slots__ = ("centre", "transform")

    def __init__(self, centre: np.ndarray, transform: np.ndarray) -> None:
        self.centre = centre
        self.transform = transform

    def __call__(self, coords: np.ndarray) -> np.ndarray:
        return (np.asarray(coords, dtype=np.float64) - self.centre) @ self.transform


def fit_whitening(coords: np.ndarray, labels: np.ndarray, *, shrinkage: float = WITHIN_SHRINKAGE) -> Whitening:
    """The whitening of `coords` (people by axes) by the within-group scatter of `labels`, shrunk toward its
    own diagonal by `shrinkage`.

    A group of one person adds nothing: its scatter is not an estimate of anything.
    """
    coords = np.asarray(coords, dtype=np.float64)
    within = np.zeros((coords.shape[1], coords.shape[1]))
    groups = sorted({str(label) for label in labels.tolist()})
    for group in groups:
        rows = coords[labels == group]
        if rows.shape[0] > 1:
            centred = rows - rows.mean(axis=0)
            within += centred.T @ centred
    within /= max(coords.shape[0] - len(groups), 1)
    within = (1.0 - shrinkage) * within + shrinkage * np.diag(np.diag(within))
    values, vectors = np.linalg.eigh(within)
    return Whitening(coords.mean(axis=0), vectors / np.sqrt(np.maximum(values, 1e-12)))


def weighted_votes(
    query: np.ndarray, reference: np.ndarray, labels: np.ndarray, groups: list[str], k: int
) -> np.ndarray:
    """Log vote shares over `groups` of the `k` reference people nearest `query`, each weighing
    `1 / (1 + squared distance)`, with `VOTE_SMOOTHING` votes given to every group first.

    Distance ties keep the reference order (a stable sort), so the same inputs give the same answer (charter
    invariant 12).
    """
    index = {group: position for position, group in enumerate(groups)}
    distance = np.square(reference - query[None, :]).sum(axis=1)
    nearest = np.argsort(distance, kind="stable")[:k]
    votes = np.full(len(groups), VOTE_SMOOTHING)
    for row in nearest:
        votes[index[str(labels[row])]] += 1.0 / (1.0 + distance[row])
    return np.log(votes / votes.sum())


def _softmax(logits: np.ndarray, temperature: float) -> np.ndarray:
    scaled = logits / temperature
    shifted = scaled - scaled.max()
    exponentiated = np.exp(shifted)
    return exponentiated / exponentiated.sum()


def panel_coordinates(pca: ReferencePCA, dim: int) -> np.ndarray:
    """The reference people's stored coordinates on the first `dim` axes."""
    return (pca.V * np.asarray(pca.s, dtype=np.float64))[:, :dim]


def _pca_at(pca: ReferencePCA, dim: int) -> ReferencePCA:
    """The panel's PCA read at `dim` axes instead of its own `dim_ref`."""
    online = int(np.asarray(pca.s).shape[0])
    return ReferencePCA(pca.mean, pca.std, np.asarray(pca.s, dtype=np.float64), pca.V, pca.U, dim, min(2 * dim, online), online)


def _axes(panel: PcaPanel, dim: int | None) -> int:
    online = int(np.asarray(panel.pca.s).shape[0])
    asked = DEFAULT_VOTE_DIM if dim is None else dim
    if asked < 1:
        raise ValueError(f"dim is {asked}, not an axis count above 0")
    return min(asked, online)


def _merged(
    probabilities: np.ndarray, groups: list[str], merges: Mapping[str, str]
) -> dict[str, float]:
    """The vote over the panel's own populations, read under the labels `merges` gives them, the probabilities
    of populations that share a label added."""
    folded: dict[str, float] = {}
    for group, value in zip(groups, probabilities.tolist(), strict=True):
        label = merges.get(group, group)
        folded[label] = folded.get(label, 0.0) + value
    return {label: folded[label] for label in sorted(folded)}


def _continental(groups: list[str], merges: Mapping[str, str], rollup: Mapping[str, str]) -> dict[str, str | None]:
    """The continental group of each label, None where `merges` joins populations of different ones."""
    found: dict[str, set[str | None]] = {}
    for group in groups:
        found.setdefault(merges.get(group, group), set()).add(continental_of(rollup.get(group, group)))
    return {label: next(iter(of)) if len(of) == 1 else None for label, of in found.items()}


class VoteReading(NamedTuple):
    """What one genome's vote on a panel comes to, before any temperature is applied.

    `log_shares` are the log vote shares over `groups`, in that order; a reader turns them into
    probabilities at whatever temperature holds (`vote_ancestry` at the panel's, a calibration run at the one
    it is trying). `coords` are the panel's own axes, unwhitened, as a result reports them, and
    `centroid_distance` the whitened distance to the nearest group centre.
    """

    groups: list[str]
    log_shares: np.ndarray
    coords: np.ndarray
    centroid_distance: float
    n_axes: int


def vote_reading(
    model: PcaPanel,
    dosage: np.ndarray,
    read: np.ndarray,
    *,
    dim: int | None = None,
    knn_k: int | None = None,
    resolution: str = "population",
) -> VoteReading:
    """The vote one genome's dosages cast on `model`, with no temperature and no merge applied.

    `dosage` is the effect-allele dosage at the panel's sites in the panel's order, `DEFAULT_MISSING` where
    the genome says nothing, and `read` marks the sites it does say something at — what `sites.site_dosages`
    gives `vote_ancestry`. The whole of the vote's arithmetic is here, so that a calibration run
    (`scripts/ancestry_calibrate.py`) fits a temperature on the numbers the library itself produces rather
    than on a second implementation of them.

    The caller has already decided there are sites enough: nothing here refuses.
    """
    if resolution not in {"population", "superpop"}:
        raise ValueError(f"resolution {resolution!r}; known: ['population', 'superpop']")
    axes = _axes(model, dim)
    at_dim = _pca_at(model.pca, axes)
    target = np.asarray(dosage, dtype=np.float64).reshape((-1, 1)).copy()
    standardize(target, at_dim.mean, at_dim.std, miss=DEFAULT_MISSING)
    placed = project_restricted(at_dim, target, read)

    labels = model.populations if resolution == "population" else model.superpops
    groups = sorted({str(label) for label in labels.tolist()})
    reference = panel_coordinates(model.pca, axes)
    whiten = fit_whitening(reference, labels)
    whitened = whiten(reference)
    centroids = np.stack([whitened[labels == group].mean(axis=0) for group in groups])
    here = whiten(placed)
    k = model.knn_k if knn_k is None else knn_k
    return VoteReading(
        groups=groups,
        log_shares=weighted_votes(here, whitened, labels, groups, min(k, whitened.shape[0])),
        coords=placed,
        centroid_distance=float(np.sqrt(np.square(centroids - here[None, :]).sum(axis=1)).min()),
        n_axes=axes,
    )


def vote_ancestry(
    loaded: Loaded,
    panel_dir: Path,
    panel: str,
    *,
    facet_id: str | None = None,
    resolution: str = "population",
    dim: int | None = None,
    knn_k: int | None = None,
    temperature: float | None = None,
    distance_limit: float | None = None,
    merges: Mapping[str, str] | None = None,
    coverage_floor: float = DEFAULT_COVERAGE_FLOOR,
    exclude_regions: Path | None = None,
) -> AncestryEstimate:
    """Name a facet's group by a distance-weighted vote of the panel's nearest reference people (D24).

    An added reading, beside `infer_ancestry`, which is unchanged: a caller who wants the counted vote on 10
    axes keeps calling that one, and the two give different numbers by construction.

    The panel is the one under `panel_dir` named `panel` on the facet's own assembly, matched as
    `infer_ancestry` matches it: no liftover, no assumed build. The facet is projected on the panel sites it
    read and no others (`project_restricted`), so the sites it missed do not pull it toward the panel's
    centre.

    `dim` axes (30 by default, or all a smaller panel stores) are whitened by the pooled within-population
    covariance of the panel's own people. The `knn_k` nearest of them vote, each weighing one over one plus
    its squared distance; the log shares are divided by `temperature` and read as probabilities.

    `merges` renames the panel's populations, the probabilities of those sharing a name added: the panel's own
    `label_merges` by default, which is how a panel states that two of its populations cannot be told apart.
    `resolution="superpop"` votes over the panel's broad groups instead, and then no merge applies.

    `distance_limit` is the whitened distance to the nearest population centre beyond which the genome is
    close to no group of the panel: `fits_a_group` False, the group still named, as `within_panel` works for
    `infer_ancestry`. The panel's own limit is used when the caller gives none; with neither, `fits_a_group`
    is None and `fits_reason` says `no_distance_limit` (charter invariant 9).

    `temperature` and `distance_limit` come from the caller, else from the panel's `fitted` numbers for
    `pca_weighted_vote`, else from this module (`fitted_from` says which). Both belong to one panel, and to
    the reading they were measured on: the default axes, the panel's own `knn_k`, its populations. Asked for
    another `dim`, `knn_k` or `resolution`, the vote does not read the panel's numbers, since a distance on 10
    axes means nothing against a cut taken on 30: the temperature is then 1.0 and there is no cut.

    Unknown with a reason, never a guess: `panel_missing`, `assembly_unknown`, `assembly_mismatch`,
    `too_few_sites`, and `carriers_only` for a file that lists the person's variants and does not say what its
    silence means (the shared check of `_counts_reading`, RM395/RM404).
    """
    if resolution not in {"population", "superpop"}:
        raise ValueError(f"resolution {resolution!r}; known: ['population', 'superpop']")
    facet = facet_of(loaded, facet_id)
    unknown = {
        "method": VOTE_METHOD,
        "panel": panel,
        "facet_ids": (facet.facet_id,),
        "facet_assembly": facet.assembly_label,
    }
    matched = facet_panel(panel_dir, panel, facet, unknown)
    if isinstance(matched, AncestryEstimate):
        return matched
    model = matched

    counts = site_dosages(loaded, facet, model.sites, exclude_regions=exclude_regions)
    n_panel = model.sites.height
    coverage = counts.n_used / n_panel if n_panel else 0.0
    measured = {
        **unknown,
        "panel_assembly": model.assembly,
        "n_sites_panel": n_panel,
        "n_sites_used": counts.n_used,
        "n_sites_observed": counts.n_observed,
        "n_sites_absent_as_reference": counts.n_absent_as_reference,
        "n_sites_unusable": counts.n_unusable,
        "n_sites_ref_unstated": counts.n_ref_unstated,
        "n_sites_panel_ref_mismatch": counts.n_panel_ref_mismatch,
        "n_sites_class_not_carried": counts.n_class_not_carried,
        "n_sites_excluded_region": counts.n_excluded_region,
        "filtered_absence_facets": counts.filtered_absence_facets,
        "coverage": coverage,
    }
    axes = _axes(model, dim)
    if counts.n_used == 0 or coverage < coverage_floor:
        return AncestryEstimate(
            **measured,
            reason="too_few_sites",
            detail=f"{counts.n_used} of {n_panel} panel sites read ({coverage:.3f}), below the floor {coverage_floor}{counts.left_out}",
        )
    if spans_kept_sites(counts.n_used, model.pca):
        return AncestryEstimate(
            **measured,
            reason="too_few_sites",
            detail=(
                f"{counts.n_used} panel sites read, no more than the panel's {model.pca.dim_online} online loadings: "
                f"the projection has nothing to augment them with{counts.left_out}"
            ),
        )
    read = counts.dosage != DEFAULT_MISSING
    leaning = carriers_only(counts.n_silent, counts.dosage[read], (model.pca.mean.reshape(-1) / 2.0)[read], counts.n_used)
    if leaning is not None:
        return AncestryEstimate(**measured, reason="carriers_only", detail=leaning)

    cast = vote_reading(model, counts.dosage, read, dim=axes, knn_k=knn_k, resolution=resolution)
    groups = cast.groups

    used, source, basis = model.vote_settings(
        VOTE_METHOD,
        {"temperature": temperature, "distance_limit": distance_limit},
        {"temperature": DEFAULT_VOTE_TEMPERATURE, "distance_limit": DEFAULT_CLOSE_DISTANCE},
        as_fitted=(axes, resolution, model.knn_k if knn_k is None else knn_k)
        == (_axes(model, None), "population", model.knn_k),
    )
    if used["temperature"] <= 0:
        raise ValueError(f"temperature is {used['temperature']}, not a number above 0")
    probabilities = _softmax(cast.log_shares, used["temperature"])

    folds = (
        {}
        if resolution == "superpop"
        else (model.merges if merges is None else dict(merges))
    )
    distribution = _merged(probabilities, groups, folds)
    leader = max(sorted(distribution), key=lambda label: distribution[label])
    distance = cast.centroid_distance
    limit = used["distance_limit"]
    rollup = (
        {str(population): str(superpop) for population, superpop in zip(model.populations, model.superpops, strict=True)}
        if resolution == "population"
        else {}
    )
    logger.info(
        "%s on %s/%s: %s at %.4f whitened units from the nearest of %d groups, %d of %d sites on %d axes",
        facet.facet_id, panel, model.assembly, leader, distance, len(groups), counts.n_used, n_panel, axes,
    )
    return AncestryEstimate(
        **measured,
        estimate=leader,
        probabilities={label: round(value, 6) for label, value in distribution.items()},
        margin=margin(distribution),
        group_to_continental=_continental(groups, folds, rollup),
        pc_coords=tuple(float(x) for x in cast.coords),
        n_axes_read=axes,
        centroid_distance=distance,
        centroid_distance_limit=None if limit is None else float(limit),
        fits_a_group=None if limit is None else bool(distance <= limit),
        fits_reason=None if limit is not None else "no_distance_limit",
        temperature=float(used["temperature"]),
        fitted_from=source,
        fitted_basis=basis,
        jackknife_reason="not_requested",
        within_panel_reason="not_requested",
    )
