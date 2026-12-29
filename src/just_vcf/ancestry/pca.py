"""Reference-PCA panels: build one from a genotype matrix, read one, place a facet on it.

Ported from just-prs `ancestry/__init__.py` (docs/PROVENANCE.md). A panel is three files in one
directory, named as just-prs names them, so a panel just-prs built works here unchanged:

- `ancestry_model_<panel>_<assembly>.parquet`: the panel's sites, `chrom, pos, ref, alt,
  effect_allele, mean, std, u0..u{dim_online-1}` (the variant loadings). `ref` is the assembly's
  reference allele and the effect allele is `alt`.
- `ancestry_refpcs_<panel>_<assembly>.parquet`: the reference samples, `iid, superpop, population,
  v0..v{dim_online-1}` (the sample eigenvectors).
- `ancestry_model_<panel>_<assembly>_meta.json`: `build` (the assembly label), `s` (singular values),
  `dim_ref`, `dim_stu`, `dim_online`, `knn_k`, `loo_accuracy` and counts, plus whatever a builder
  adds (`build_aadr_panel` records its source files and selection rules); readers ignore extra keys.

Which panels exist: just-prs builds them offline, with plink2 for QC and LD pruning, from the PGS
Catalog's 1000 Genomes and HGDP+1kGP reference panels (`pgsc_1000G_v1`, `pgsc_HGDP+1kGP_v1`, GRCh38),
and from AADR Human Origins (GRCh37). That pipeline does not come along; `build_pca_panel` takes the
matrix it would produce.
"""

import json
import logging
import os
from pathlib import Path
from collections.abc import Sequence
from typing import NamedTuple

import numpy as np
import polars as pl
from pydantic import BaseModel, ConfigDict
from threadpoolctl import threadpool_limits

from just_vcf.ancestry._projection import (
    DEFAULT_MISSING,
    ReferencePCA,
    build_reference_pca,
    ref_aug_procrustes,
    standardize,
    svd_eigcov,
    svd_online_from_projection,
)
from just_vcf.ancestry.consensus import continental_of
from just_vcf.ancestry.fitted import FittedNumbers, one_entry_a_method, settings_together
from just_vcf.ancestry.result import AncestryEstimate
from just_vcf.ancestry.sites import AUTOSOMES, Facet, facet_of, panel_carriers_only, panel_sites, site_dosages
from just_vcf.jackknife import weighted_block_jackknife
from just_vcf.loading import Loaded
from just_vcf.schema import CONTIG_RANK

logger = logging.getLogger(__name__)

DEFAULT_KNN_K = 20
DEFAULT_DIM_REF = 10
DEFAULT_COVERAGE_FLOOR = 0.2
"""Below this fraction of panel sites read, the estimate is unknown (just-prs's value). A facet is projected on
the sites it read alone (`project_dosage`, RM346), so the sites it missed no longer pull it toward the panel's
centre; what thins with coverage is the signal. Read again on that projection's curve (2026-12-24, `hgdp_1kg`,
217 people drawn from the panel's own factors, three a population, voted with their own sample left out, sites
removed at random): fine-population accuracy 0.62 reading every site, 0.62 at 0.4 of them, 0.60 at 0.2, 0.54 at
0.1 and 0.52 at 0.05; broad group 0.98 throughout. The floor stays at 0.2, where the fine populations start to
slip. A choice, not a calibration: drawn people are not held-out genotypes."""

PANEL_META_KEYS: frozenset[str] = frozenset(
    {
        "panel",
        "build",
        "dim_ref",
        "dim_stu",
        "dim_online",
        "s",
        "knn_k",
        "loo_accuracy",
        "n_reference",
        "n_variants",
        "superpopulations",
    }
)
"""The keys `build_pca_panel` writes to a panel's meta file; a builder's `extra_meta` may not use them."""

MIN_JACKKNIFE_BLOCKS = 5
"""The fewest autosomes with a site read for which `infer_ancestry` reports a jackknife. A delete-one-block
jackknife over g blocks estimates its variance with about g - 1 degrees of freedom, so the standard
error is itself uncertain by a factor of about 1 / sqrt(2 (g - 1)): 0.35 at five blocks, 0.5 at three,
0.71 at two. Below five the error would be as unsure as the estimate it qualifies, and is withheld
(`too_few_blocks`). A genome or an array covers all 22 autosomes; a facet below five is a targeted
panel or a file cut to a few chromosomes. A choice, not a calibration."""

MIN_DISTANCE_REFERENCES = 10
"""The fewest reference samples a leading group needs for `infer_ancestry` to say whether a person lies within its
range (`within_panel`). The cut is a ratio to the median of the group's own people's neighbour distances; below
ten people that median moves by a fifth or more from one draw of them to the next. Fewer: `within_panel` is None
(`too_few_group_samples`). A choice, not a calibration."""

DISTANCE_SEED = 20261225
"""The seed of each comparison sample's draw, with the sample's row in the panel: the same sample is drawn the same
way whichever others are drawn beside it (charter invariant 12)."""

DEFAULT_DISTANCE_CUT = 1.3
"""`infer_ancestry`'s cut on `neighbour_distance_ratio`: above it a person lies beyond the range of the panel's own
people of the group named (`within_panel` False). Read off 50 real people held out of `1000g` (RM348, 2026-12-27;
docs/ANCESTRY_PANELS.md, "Held-out people"): 30 of populations it holds, 20 Middle Easterners, whose group it lacks.
With every site read, 29 of the 30 sit at 1.04 or less and the 20 at 1.67 or more, so any cut between flags the same
people; the 30th, an admixed ACB person, sits at 1.68 and is flagged by either. With sites removed, over five draws at
the levels above the coverage floor, 1.3 misses 5 of 420 Middle Eastern placements where 1.5 (the default until then)
misses 41, and flags 21 of 630 held-in ones where 1.5 flags 14, all 21 the ACB person's (each person's sites removed
drawn by their IID, RM390; RM348's draws, by roster place, gave 10, 40, 25 and 15). A false flag withholds
and a miss answers wrongly, so the lower cut. On 60 people held out of an `aadr_ho` rebuild none reaches 0.85. A caller wanting another rule passes
`distance_cut`."""

RESOLUTIONS: frozenset[str] = frozenset({"superpop", "population"})
"""`superpop`: the panel's broad groups. `population`: its fine populations, where it has them."""


class PanelBuild(BaseModel):
    """What `build_pca_panel` wrote."""

    model_config = ConfigDict(frozen=True)

    sites_path: Path
    refpcs_path: Path
    meta_path: Path
    loo_accuracy: float
    n_sites: int
    n_reference: int


class PcaPanel(BaseModel):
    """A reference-PCA panel read into memory."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    name: str
    assembly: str
    pca: ReferencePCA
    sites: pl.DataFrame
    """`chrom, pos, ref_allele, effect_allele` in the panel's order (`sites.panel_sites`)."""
    superpops: np.ndarray
    populations: np.ndarray
    knn_k: int
    merges: dict[str, str] = {}
    """The panel's own `label_merges`: populations it cannot tell apart, each mapped to the one label they
    are reported under (RM396). Empty where the panel states none; a reader never invents a merge."""
    fitted: tuple[FittedNumbers, ...] = ()
    """Numbers fitted for a method on this panel and no other, in the shape `ancestry.panels` gives them
    (`meta["fitted"]`, a list of `{method, parameters, basis}`). Empty where the panel states none."""

    def fitted_for(self, method: str) -> FittedNumbers | None:
        """The panel's fitted numbers for `method`, or None."""
        for numbers in self.fitted:
            if numbers.method == method:
                return numbers
        return None

    def vote_settings(
        self,
        method: str,
        asked: dict[str, float | None],
        defaults: dict[str, float | None],
        *,
        as_fitted: bool = True,
    ) -> tuple[dict[str, float | None], str, str | None]:
        """Each number for `method`, where they came from together, and the panel's basis where it gave one
        — the rule `ancestry.panels.settings_together` applies to a counts panel, over this panel's own
        `fitted`. With `as_fitted` False the panel's numbers are left out: the reading is made at other settings
        than they were measured at."""
        return settings_together(self.fitted_for(method) if as_fitted else None, self.name, asked, defaults)


def facet_panel(
    panel_dir: Path, panel: str, facet: Facet, unknown: dict
) -> "PcaPanel | AncestryEstimate":
    """The panel named `panel` on the facet's own assembly, or the unknown estimate that says why there is
    none: `panel_missing`, `assembly_unknown` or `assembly_mismatch`.

    Nothing is lifted and no build is assumed (charter invariants 3 and 9). `unknown` is the estimate's
    method, panel and facet fields, which every reading of a PCA panel fills the same way.
    """
    available = panel_assemblies(panel_dir, panel)
    if not available:
        return AncestryEstimate(**unknown, reason="panel_missing", detail=f"no panel {panel!r} under {panel_dir}")
    if facet.assembly_label is None:
        return AncestryEstimate(
            **unknown, reason="assembly_unknown", detail=f"the facet states no assembly; panel {panel!r} has {available}"
        )
    if facet.assembly_label not in available:
        return AncestryEstimate(
            **unknown,
            reason="assembly_mismatch",
            detail=f"the facet is on {facet.assembly_label}; panel {panel!r} has {available}",
        )
    return load_pca_panel(panel_dir, panel, facet.assembly_label)


def panel_paths(panel_dir: Path, panel: str, assembly: str) -> dict[str, Path]:
    """The three files of panel `panel` on `assembly` under `panel_dir`."""
    stem = f"ancestry_model_{panel}_{assembly}"
    return {
        "sites": panel_dir / f"{stem}.parquet",
        "refpcs": panel_dir / f"ancestry_refpcs_{panel}_{assembly}.parquet",
        "meta": panel_dir / f"{stem}_meta.json",
    }


def panel_assemblies(panel_dir: Path, panel: str) -> list[str]:
    """The assemblies panel `panel` has under `panel_dir`, read from its meta files, sorted."""
    if not panel_dir.is_dir():
        return []
    found = []
    for meta in sorted(panel_dir.glob(f"ancestry_model_{panel}_*_meta.json")):
        assembly = json.loads(meta.read_text())["build"]
        if meta == panel_paths(panel_dir, panel, assembly)["meta"]:
            found.append(assembly)
    return sorted(found)


def build_pca_panel(
    genotypes: np.ndarray,
    sites: pl.DataFrame,
    labels: pl.DataFrame,
    *,
    panel: str,
    assembly: str,
    panel_dir: Path,
    dim_ref: int = DEFAULT_DIM_REF,
    knn_k: int = DEFAULT_KNN_K,
    extra_meta: dict | None = None,
) -> PanelBuild:
    """Build a reference-PCA panel and write its three files under `panel_dir`.

    `genotypes` is a (sites x samples) matrix of ALT-allele counts, 0/1/2, -9 where missing; its rows
    follow `sites` (`chrom, pos, ref, alt`, `ref` the assembly's reference allele) and its columns
    follow `labels` (`iid, superpop, population`). `assembly` is the label of the assembly the
    positions are on (`GRCh37`, `GRCh38`, `T2T-CHM13`), the same vocabulary as `facets.assembly_label`.
    `extra_meta` adds keys to the meta file (a builder's record of its source and rules); it may not
    replace one this function writes, and must be JSON. Either is refused before anything is written.

    The three files are written under temporary names in `panel_dir` and then moved over the old ones,
    the meta file last, so a build that fails leaves the panel already there whole. The three moves
    are not one atomic step: a process killed between them leaves new parquet files beside old meta.
    """
    if genotypes.shape[0] != sites.height:
        raise ValueError(f"genotypes has {genotypes.shape[0]} rows, sites {sites.height}")
    if genotypes.shape[1] != labels.height:
        raise ValueError(f"genotypes has {genotypes.shape[1]} columns, labels {labels.height}")
    clash = sorted(PANEL_META_KEYS & set(extra_meta or {}))
    if clash:
        raise ValueError(f"extra_meta would replace {clash}")
    try:
        json.dumps(extra_meta or {})
    except TypeError as error:
        raise ValueError(f"extra_meta is not JSON: {error}") from error

    model = build_reference_pca(genotypes, dim_ref=dim_ref)
    superpops = labels["superpop"].cast(pl.String).to_numpy()
    loo = loo_accuracy(model.pcs_ref, superpops, knn_k)

    panel_dir.mkdir(parents=True, exist_ok=True)
    paths = panel_paths(panel_dir, panel, assembly)
    temporary = {name: path.with_name(f".{path.name}.tmp-{os.getpid()}") for name, path in paths.items()}
    try:
        _write_panel(model, sites, labels, temporary, knn_k, loo, panel=panel, assembly=assembly, extra_meta=extra_meta)
        for name in ("sites", "refpcs", "meta"):
            os.replace(temporary[name], paths[name])
    finally:
        for path in temporary.values():
            path.unlink(missing_ok=True)
    logger.info("panel %s on %s: %d sites, %d reference samples, LOO accuracy %.4f", panel, assembly, sites.height, labels.height, loo)
    return PanelBuild(
        sites_path=paths["sites"],
        refpcs_path=paths["refpcs"],
        meta_path=paths["meta"],
        loo_accuracy=loo,
        n_sites=sites.height,
        n_reference=labels.height,
    )


def _write_panel(
    model: ReferencePCA,
    sites: pl.DataFrame,
    labels: pl.DataFrame,
    paths: dict[str, Path],
    knn_k: int,
    loo: float,
    *,
    panel: str,
    assembly: str,
    extra_meta: dict | None,
) -> None:
    """The three files of a built panel, at `paths`."""
    superpops = labels["superpop"].cast(pl.String).to_numpy()
    sites.select(
        pl.col("chrom").cast(pl.String),
        pl.col("pos").cast(pl.Int64),
        pl.col("ref").cast(pl.String),
        pl.col("alt").cast(pl.String),
    ).with_columns(
        effect_allele=pl.col("alt"),
        mean=pl.Series(model.mean.flatten()),
        std=pl.Series(model.std.flatten()),
        **{f"u{j}": pl.Series(model.U[:, j]) for j in range(model.dim_online)},
    ).write_parquet(paths["sites"])
    labels.select(
        pl.col("iid").cast(pl.String),
        pl.col("superpop").cast(pl.String),
        pl.col("population").cast(pl.String),
    ).with_columns(**{f"v{j}": pl.Series(model.V[:, j]) for j in range(model.dim_online)}).write_parquet(
        paths["refpcs"]
    )
    meta = {
        "panel": panel,
        "build": assembly,
        "dim_ref": model.dim_ref,
        "dim_stu": model.dim_stu,
        "dim_online": model.dim_online,
        "s": model.s.tolist(),
        "knn_k": knn_k,
        "loo_accuracy": loo,
        "n_reference": labels.height,
        "n_variants": sites.height,
        "superpopulations": sorted({str(x) for x in superpops.tolist()}),
    }
    meta.update(extra_meta or {})
    paths["meta"].write_text(json.dumps(meta, indent=2))


def restate_fitted(panel_dir: Path, panel: str, assembly: str, fitted: Sequence[FittedNumbers]) -> PcaPanel:
    """Replace the numbers a reference-PCA panel's meta states as fitted, and change nothing else.

    The counterpart of `panels.restate_fitted` for this layout, and for the same reason: the vote's
    temperature and its distance cut are measured on people held out of the panel, so they are written after
    the panel is built (`scripts/ancestry_calibrate.py`). `fitted` replaces what is there rather than adding
    to it. The meta file is written under a temporary name and moved over the old one; the two parquet files
    are not touched.
    """
    paths = panel_paths(panel_dir, panel, assembly)
    if not paths["meta"].exists():
        raise FileNotFoundError(f"ancestry panel file missing: {paths['meta']}")
    meta = json.loads(paths["meta"].read_text())
    if meta["build"] != assembly:
        raise ValueError(f"{paths['meta']} says build {meta['build']!r}, its name says {assembly!r}")
    meta["fitted"] = [numbers.model_dump(mode="json") for numbers in sorted(one_entry_a_method(fitted), key=lambda f: f.method)]
    temporary = paths["meta"].with_name(f".{paths['meta'].name}.tmp-{os.getpid()}")
    try:
        temporary.write_text(json.dumps(meta, indent=2))
        os.replace(temporary, paths["meta"])
    finally:
        temporary.unlink(missing_ok=True)
    logger.info("panel %s on %s: %d fitted entries restated", panel, assembly, len(meta["fitted"]))
    return load_pca_panel(panel_dir, panel, assembly)


def load_pca_panel(panel_dir: Path, panel: str, assembly: str) -> PcaPanel:
    """Read panel `panel` on `assembly` from `panel_dir`. A missing file raises `FileNotFoundError`."""
    paths = panel_paths(panel_dir, panel, assembly)
    for path in paths.values():
        if not path.exists():
            raise FileNotFoundError(f"ancestry panel file missing: {path}")
    meta = json.loads(paths["meta"].read_text())
    if meta["build"] != assembly:
        raise ValueError(f"{paths['meta']} says build {meta['build']!r}, its name says {assembly!r}")
    dim_online = int(meta["dim_online"])
    sites = pl.read_parquet(paths["sites"])
    refpcs = pl.read_parquet(paths["refpcs"])
    pca = ReferencePCA(
        mean=sites["mean"].to_numpy().reshape((-1, 1)),
        std=sites["std"].to_numpy().reshape((-1, 1)),
        s=np.asarray(meta["s"], dtype=np.float64),
        V=refpcs.select([f"v{j}" for j in range(dim_online)]).to_numpy(),
        U=sites.select([f"u{j}" for j in range(dim_online)]).to_numpy(),
        dim_ref=int(meta["dim_ref"]),
        dim_stu=int(meta["dim_stu"]),
        dim_online=dim_online,
    )
    return PcaPanel(
        name=panel,
        assembly=assembly,
        pca=pca,
        sites=panel_sites(sites.select("chrom", "pos", pl.col("ref").alias("ref_allele"), "effect_allele")),
        superpops=refpcs["superpop"].to_numpy(),
        populations=refpcs["population"].to_numpy(),
        knn_k=int(meta.get("knn_k", DEFAULT_KNN_K)),
        merges={str(k): str(v) for k, v in dict(meta.get("label_merges") or {}).items()},
        fitted=one_entry_a_method([FittedNumbers.model_validate(entry) for entry in (meta.get("fitted") or ())]),
    )


def infer_ancestry(
    loaded: Loaded,
    panel_dir: Path,
    panel: str,
    *,
    facet_id: str | None = None,
    resolution: str = "superpop",
    coverage_floor: float = DEFAULT_COVERAGE_FLOOR,
    jackknife: bool = True,
    check_range: bool = True,
    distance_cut: float = DEFAULT_DISTANCE_CUT,
    exclude_regions: Path | None = None,
) -> AncestryEstimate:
    """Place a facet on a reference-PCA panel: the nearest group by a neighbour vote, and proportions.

    The panel is the one under `panel_dir` named `panel` on the facet's own assembly
    (`facets.assembly_label`). A facet with no assembly label, or one the panel does not have, gets an
    unknown estimate saying so; nothing is lifted or assumed. A facet whose sites cover less than
    `coverage_floor` of the panel gets `too_few_sites`, and so does one reading no more of its sites than the
    panel's `dim_online`, whatever the floor (`spans_kept_sites`, RM348): that bound is the projection's, not a
    measure of quality.

    The facet is projected on the panel sites it read alone (`project_dosage`, RM346): a site it did
    not read is left out of the projection, never filled with the panel's mean.

    A file that lists variants and does not say what its silence means (an exome, a lifted or imputed file, a
    callset of unknown type) was read almost only where the person carries the effect allele, and leans towards
    the group that carries it more often: it gets `carriers_only` (`sites.carriers_only`, RM404). A file that writes
    its `0/0` rows, a gVCF, an array and a whole genome whose silence reads as reference are placed.

    With `jackknife` (the default) an estimate that answered carries its uncertainty from a
    leave-one-chromosome-out jackknife (`chromosome_jackknife`): `pc_errors`, `vote_stability` and
    `proportion_errors`, or `jackknife_reason = too_few_blocks` below `MIN_JACKKNIFE_BLOCKS` autosomes,
    or `too_few_sites_per_block` where a replicate would keep no more sites read than `dim_online`.
    `jackknife=False` skips it (`jackknife_reason = not_requested`).

    With `check_range` (the default) it also says whether the person lies within the range of the panel's own
    people of the group it names (`panel_fit`, RM363): `neighbour_distance`, its ratio to the group's nearest
    members' own distances, projected as the facet is on the sites it read, and `within_panel`, True at or
    below `distance_cut`, False beyond it, None where the group is too small to say. The group is named either
    way; a caller who wants no answer for a person the panel's groups do not hold withholds on `within_panel`
    being False. `check_range=False` skips it (`within_panel_reason = not_requested`, the distance still
    given).

    `exclude_regions` is a BED file of regions to leave out, on the facet's assembly (`site_dosages` has the
    rules, docs/ANCESTRY_PANELS.md the layout): a panel site inside one is not read whatever the facet shows
    there, and is counted as `n_sites_excluded_region`. The floor still counts the whole panel, so a map that
    leaves too little of it gives `too_few_sites`. None, the default, leaves out nothing.
    """
    if resolution not in RESOLUTIONS:
        raise ValueError(f"resolution {resolution!r}; known: {sorted(RESOLUTIONS)}")
    facet = facet_of(loaded, facet_id)
    unknown = {"method": "pca_knn", "panel": panel, "facet_ids": (facet.facet_id,), "facet_assembly": facet.assembly_label}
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
    logger.info(
        "%s on %s/%s: %d of %d sites (%d observed, %d absent read as reference, %d unusable, %d with a REF that states no base, "
        "%d with a REF that is not the panel's, %d from a facet that carries no SNV, %d in regions left out)",
        facet.facet_id, panel, model.assembly, counts.n_used, n_panel,
        counts.n_observed, counts.n_absent_as_reference, counts.n_unusable, counts.n_ref_unstated,
        counts.n_panel_ref_mismatch, counts.n_class_not_carried, counts.n_excluded_region,
    )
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

    carriers = panel_carriers_only(counts, model.pca.mean.ravel() / 2)
    if carriers is not None:
        return AncestryEstimate(**measured, reason="carriers_only", detail=carriers)

    pcs = project_dosage(model.pca, counts.dosage)
    labels = model.populations if resolution == "population" else model.superpops
    leader, votes = knn_vote(model.pca.pcs_ref, labels, pcs, model.knn_k)
    proportions = centroid_proportions(model.pca.pcs_ref, labels, pcs)
    rollup = _population_rollup(model) if resolution == "population" else {}
    uncertainty = (
        chromosome_jackknife(model, counts.dosage, labels, pcs, leader)
        if jackknife
        else {"jackknife_reason": "not_requested"}
    )
    fit = (
        panel_fit(model, counts.dosage, labels, pcs, leader, cut=distance_cut)
        if check_range
        else {"neighbour_distance": neighbour_distance(model.pca.pcs_ref, pcs, model.knn_k), "within_panel_reason": "not_requested"}
    )
    return AncestryEstimate(
        **measured,
        estimate=leader,
        probabilities=votes,
        margin=margin(votes),
        proportions=proportions,
        proportion_method="pca_nnls",
        group_to_continental={group: continental_of(rollup.get(group, group)) for group in sorted(set(labels.tolist()))},
        pc_coords=tuple(float(x) for x in pcs),
        **uncertainty,
        **fit,
    )


def jackknife_blocks(chroms: np.ndarray, used: np.ndarray) -> list[tuple[str, int]]:
    """The jackknife's blocks: each autosome with at least one site read, and its count of sites read.

    `chroms` is the panel's canonical `chrom` per site and `used` whether the facet's dosage there was
    read. In the canonical contig order (`schema.CONTIG_RANK`), so the replicates' order, and the float
    sums over them, never depend on the panel's row order (charter invariant 12). A chromosome with panel
    sites but none read is no block: leaving it out would change nothing.
    """
    present = sorted({str(chrom) for chrom in chroms[used].tolist()} & AUTOSOMES, key=CONTIG_RANK.__getitem__)
    return [(chrom, int(np.count_nonzero(used & (chroms == chrom)))) for chrom in present]


def spans_kept_sites(n_kept: int, pca: ReferencePCA) -> bool:
    """Whether a projection on `n_kept` panel sites alone (`project_restricted`) has no room for OADP: True when
    `n_kept` is no more than the panel's `dim_online`.

    The kept sites' share of the panel's rank-`dim_online` factors has rank `n_kept` at most, so its loadings span
    every one of the kept sites' dimensions and any target lies wholly inside them: the residual OADP augments the
    reference with is zero by construction, whoever the person is, and the eigendecomposition `project_restricted`
    takes is rank-deficient. The placement then is a plain projection on a reference SVD that holds no more than the
    sites themselves. `infer_ancestry` withholds such a facet (`too_few_sites`) and `chromosome_jackknife` such a
    replicate (`too_few_sites_per_block`, audit 16). A bound of the mechanism, not of quality: on a synthetic panel of
    three groups and 220 sites (2026-12-26) people reading 39, 40 and 41 sites were placed in their own group alike
    (0.99, 0.96, 0.98 of 90), and the placement thins with the sites read on either side of it (RM348 item 2)."""
    return n_kept <= pca.dim_online


class RestrictedSums(NamedTuple):
    """The sums over a set of panel sites that a projection on fewer of them takes the rest's share from
    (`restricted_sums`): `gram = U[summed]^T U[summed]` (`dim_online` x `dim_online`),
    `cross = U[summed]^T w[summed]` and `norm_sq = |w[summed]|^2`, for the panel's loadings `U` and one
    standardised target `w`. `summed` is the sites' mask."""

    gram: np.ndarray
    cross: np.ndarray
    norm_sq: float
    summed: np.ndarray


def restricted_sums(pca: ReferencePCA, w: np.ndarray, keep: np.ndarray | None = None) -> RestrictedSums:
    """`RestrictedSums` of the standardised target `w` on `pca` over the sites `keep` (every site when
    `None`): one pass, shared by every replicate of a jackknife. It reads whichever is fewer, the sites
    kept or those left out (the panel's sums less theirs), so it never copies more than half of `U`."""
    target = w.reshape(-1)
    summed = np.ones(target.size, dtype=bool) if keep is None else np.asarray(keep, dtype=bool).copy()
    drop = np.flatnonzero(~summed)
    if drop.size <= target.size // 2:
        left_out, left_out_target = pca.U[drop], target[drop]
        gram = pca.U.T @ pca.U - left_out.T @ left_out
        cross = pca.U.T @ target - left_out.T @ left_out_target
        norm_sq = float(target @ target) - float(left_out_target @ left_out_target)
    else:
        kept = np.flatnonzero(summed)
        loadings, kept_target = pca.U[kept], target[kept]
        gram, cross, norm_sq = loadings.T @ loadings, loadings.T @ kept_target, float(kept_target @ kept_target)
    return RestrictedSums(gram=gram, cross=cross, norm_sq=norm_sq, summed=summed)


def standardised_target(pca: ReferencePCA, dosage: np.ndarray) -> np.ndarray:
    """A facet's effect-allele dosage per panel site, standardised by the panel's per-site `mean` and
    `std` (sites x 1); a site at `DEFAULT_MISSING` becomes 0. A copy: `dosage` is left as it was."""
    w = np.asarray(dosage, dtype=np.float64).reshape((-1, 1)).copy()
    standardize(w, pca.mean, pca.std, miss=DEFAULT_MISSING)
    return w


def project_dosage(pca: ReferencePCA, dosage: np.ndarray) -> np.ndarray:
    """A facet's PC coordinates from its effect-allele dosage per panel site (`DEFAULT_MISSING` where
    unread), projected on the sites it read alone (`project_restricted`): what `infer_ancestry` places.

    FRAPOSA's own projection (`_projection.project_samples`) sets an unread site to the panel's mean,
    which leaves the target's coordinates on the read sites' share of its signal while the reference's
    SVD keeps every site: the facet is pulled toward the panel's centre in proportion to the sites it
    missed. On `hgdp_1kg` with real people held out, just-dna-lite measured exact-population accuracy
    0.80, 0.53, 0.23 and 0.12 at 0, 20, 40 and 60 % of sites removed so, against 0.79, 0.78 and 0.77
    with the read sites alone (S11, RM346)."""
    return project_restricted(pca, standardised_target(pca, dosage), np.asarray(dosage) != DEFAULT_MISSING)


def project_restricted(
    pca: ReferencePCA, w: np.ndarray, keep: np.ndarray, sums: RestrictedSums | None = None
) -> np.ndarray:
    """OADP projection of a standardised target `w` (sites x 1) using only the sites `keep`, in the
    full panel's PC frame.

    Recomputed on the kept sites, as `project_samples` computes them on all of them:

    - the reference's SVD. The panel stores the rank-`dim_online` factors `U diag(s) V^T` of the
      standardised reference matrix, not the matrix, so the kept sites' SVD is that of
      `U[keep] diag(s) V^T`: the eigendecomposition `Q diag(s')^2 Q^T` of the small
      `diag(s) U[keep]^T U[keep] diag(s)` gives the singular values `s'`, loadings
      `L = U[keep] diag(s) Q / s'` (orthonormal again) and sample eigenvectors `V Q`. Handing OADP
      `U[keep]` with the full `s` instead would shrink every replicate toward the origin: `U[keep]`'s
      columns are no longer of unit norm while `s` is still on the full sites' scale;
    - OADP's online augmentation of that SVD with the target, and its Procrustes fit.

    Neither `U[keep]` nor `L` is formed (RM306). The augmentation reads the target only through its
    coordinates `L^T w[keep] = diag(1/s') Q^T diag(s) U[keep]^T w[keep]` and `|w[keep]|^2`
    (`_projection.svd_online_from_projection`), and every kept-site sum is a sum over more sites less
    the share of those not kept: `U[keep]^T U[keep] = U[summed]^T U[summed] - U[drop]^T U[drop]`, with
    `drop` the sites in `summed` and not in `keep`, the same for `U^T w` and `|w|^2`. `sums` holds the
    sums over `summed` for this same `w` (`restricted_sums`; over `keep` itself, computed here, when not
    given), and `keep` may hold no site `summed` leaves out. So a jackknife's replicate costs a pass over
    its left-out chromosome's sites, not over the kept ones.

    `infer_ancestry` projects a facet so, with `keep` its sites read (RM346): an unread site is left out
    of the reference's SVD as of the target, never set to the panel's mean.

    Not recomputed: each site's `mean` and `std` (a per-site quantity, the same on any subset of sites,
    so the caller standardises the target once), and the Procrustes target, which stays the full
    panel's reference PCs (`pca.pcs_ref`): every replicate lands in one frame with the full projection
    and is voted against the same reference coordinates. The fit has a scale, which takes up the kept
    sites' smaller singular values. With every site kept this is `project_samples`, up to rounding.
    """
    target = w.reshape(-1)
    keep = np.asarray(keep, dtype=bool)
    if sums is None:
        sums = restricted_sums(pca, target, keep)
    if np.any(keep & ~sums.summed):
        raise ValueError("keep holds panel sites the sums leave out")
    drop = np.flatnonzero(sums.summed & ~keep)
    left_out = pca.U[drop]
    left_out_target = target[drop]
    gram = sums.gram - left_out.T @ left_out
    cross = sums.cross - left_out.T @ left_out_target
    norm_sq = sums.norm_sq - float(left_out_target @ left_out_target)
    s = np.asarray(pca.s, dtype=np.float64).reshape(-1)
    s_kept, rotation = svd_eigcov((s[:, None] * gram) * s[None, :])
    s_safe = np.where(s_kept == 0, 1.0, s_kept)
    coordinates = (rotation.T @ (s * cross)) / s_safe
    s_aug, V_aug = svd_online_from_projection(s_kept, pca.V @ rotation, coordinates, norm_sq)
    pcs_aug = V_aug[:, : pca.dim_stu] * s_aug[: pca.dim_stu]
    return ref_aug_procrustes(pca.pcs_ref, pcs_aug)[: pca.dim_ref]


def chromosome_jackknife(
    model: PcaPanel,
    dosage: np.ndarray,
    labels: np.ndarray,
    pcs: np.ndarray,
    leader: str,
    *,
    min_blocks: int = MIN_JACKKNIFE_BLOCKS,
) -> dict:
    """The PCA path's uncertainty, a leave-one-chromosome-out jackknife, as `AncestryEstimate` fields.

    `dosage` is the facet's effect-allele dosage per panel site (`DEFAULT_MISSING` where unread), `pcs`
    its full projection and `leader` its full vote among `labels`. The blocks are the autosomes the
    facet and the panel share (`jackknife_blocks`), so linkage inside a chromosome is never taken for
    independent sites. Each replicate leaves one out, every panel site on it, and projects the facet
    again on the sites it read on the rest, as the full projection reads only those (`project_dosage`,
    RM346): a replicate is the facet placed as though it had never read that chromosome.
    `project_restricted` says what is recomputed, each replicate from the sums over the sites read
    less its chromosome's share (`restricted_sums`). Sites read off the autosomes (X, a panel's other
    contigs) stay in every replicate. From the replicates, in canonical chromosome order:

    - `pc_errors`: the standard error of each projected coordinate by the weighted delete-one-block
      jackknife, each block weighted by its count of sites read (Busing, Meijer and van der Leeden 1999,
      "Delete-m jackknife for unequal m", as ADMIXTOOLS uses it; `just_vcf.jackknife`);
    - `vote_stability`: the share of replicates whose neighbour vote, against the full reference PCs and
      `labels`, names `leader`;
    - `proportion_errors`: the same jackknife over the centroid proportions, unrounded per replicate.

    Fewer than `min_blocks` blocks: nothing is projected and `jackknife_reason = too_few_blocks`. A
    replicate that would keep no more sites read than the panel's `dim_online`: nothing is projected
    either, and `jackknife_reason = too_few_sites_per_block` (OADP cannot augment loadings that already
    span every kept site; `_projection.svd_online`).

    The replicates run at one BLAS thread (threadpoolctl's `threadpool_limits`), and the caller's own
    setting comes back when they are done. The cap is the BLAS library's, so for as long as it holds it
    is the whole process's: numpy's OpenBLAS keeps one thread pool for every thread, and while another
    thread holds its own threadpoolctl limit this one leaves it as it is. Where threadpoolctl finds no
    BLAS library it controls (Apple's Accelerate, which numpy's macOS arm64 wheels use), nothing is
    capped. The
    replicates measure how much the placement rests on any one chromosome's sites; they do not measure
    how well the panel's groups stand for the person's ancestry.
    """
    used = dosage != DEFAULT_MISSING
    chroms = model.sites["chrom"].cast(pl.String).to_numpy()
    blocks = jackknife_blocks(chroms, used)
    if len(blocks) < min_blocks:
        return {"n_jackknife_blocks": len(blocks), "jackknife_reason": "too_few_blocks"}
    # A replicate keeps the sites read off its chromosome (`project_restricted`). With no more of them
    # than the online loadings' columns, those loadings span all of the kept sites' space: OADP's
    # residual is zero and the replicate says nothing (audit 16). Decided before any replicate is
    # projected.
    if spans_kept_sites(int(np.count_nonzero(used)) - max(size for _, size in blocks), model.pca):
        return {"n_jackknife_blocks": len(blocks), "jackknife_reason": "too_few_sites_per_block"}
    w = standardised_target(model.pca, dosage)
    sums = restricted_sums(model.pca, w, used)
    groups, centroids = group_centroids(model.pca.pcs_ref, labels)
    full_weights = simplex_lstsq(centroids, pcs)
    replicate_pcs = []
    replicate_weights = []
    same_vote = 0
    # One BLAS thread while the replicates run (RM307): their SVDs and products are small, and at the
    # default threads they wait on each other, 2 to 9 s on aadr_ho against about 1 s at one.
    with threadpool_limits(limits=1, user_api="blas"):
        for chrom, _ in blocks:
            replicate = project_restricted(model.pca, w, used & (chroms != chrom), sums)
            replicate_pcs.append(replicate)
            replicate_weights.append(simplex_lstsq(centroids, replicate))
            same_vote += knn_vote(model.pca.pcs_ref, labels, replicate, model.knn_k)[0] == leader
    sizes = [size for _, size in blocks]
    pc_errors = tuple(
        weighted_block_jackknife(float(pcs[i]), [float(r[i]) for r in replicate_pcs], sizes)[1] for i in range(pcs.size)
    )
    proportion_errors = {
        group: round(weighted_block_jackknife(float(full_weights[i]), [float(r[i]) for r in replicate_weights], sizes)[1], 4)
        for i, group in enumerate(groups)
    }
    logger.info("jackknife over %d autosomes: the vote held in %d", len(blocks), same_vote)
    return {
        "pc_errors": pc_errors,
        "vote_stability": same_vote / len(blocks),
        "proportion_errors": proportion_errors,
        "error_method": "chromosome_jackknife",
        "n_jackknife_blocks": len(blocks),
    }


def neighbour_distance(ref_pcs: np.ndarray, query: np.ndarray, k: int, exclude: tuple[int, ...] = ()) -> float:
    """The mean distance from `query` to the `k` reference samples nearest it, the samples `knn_vote` counts,
    with the rows `exclude` left out of the reference."""
    distance = np.linalg.norm(ref_pcs - query, axis=1)
    if exclude:
        distance[list(exclude)] = np.inf
    nearest = np.argsort(distance, kind="stable")[:k]
    return float(distance[nearest].mean())


def drawn_dosage(pca: ReferencePCA, sample: int, seed: int = DISTANCE_SEED) -> np.ndarray:
    """A person drawn from reference sample `sample`'s stored factors: its expected effect-allele count per panel
    site, `U diag(s) v_sample` unstandardised and clipped to 0..2, and two alleles drawn at half of it. The panel
    keeps factors, not genotypes, so this is the nearest it holds to the sample's own genotypes: it carries the
    `dim_online` stored dimensions and binomial noise, nothing of the sample beyond them. Seeded by `seed` and the
    sample's row, so a sample is drawn alike whatever else is drawn."""
    expected = np.clip(pca.U @ (pca.s * pca.V[sample]) * pca.std.ravel() + pca.mean.ravel(), 0.0, 2.0)
    return np.random.default_rng([seed, sample]).binomial(2, expected / 2.0).astype(np.float64)


def project_people(pca: ReferencePCA, dosages: list[np.ndarray], keep: np.ndarray) -> list[np.ndarray]:
    """Each dosage projected on the sites `keep` alone, as `project_dosage` projects a facet that read just those:
    `project_restricted`, with the kept sites' loadings product taken once for all of them."""
    keep = np.asarray(keep, dtype=bool)
    kept = np.flatnonzero(keep)
    loadings = pca.U[kept]
    gram = loadings.T @ loadings
    placed = []
    for dosage in dosages:
        target = standardised_target(pca, np.where(keep, dosage, DEFAULT_MISSING)).reshape(-1)
        kept_target = target[kept]
        sums = RestrictedSums(gram=gram, cross=loadings.T @ kept_target, norm_sq=float(kept_target @ kept_target), summed=keep)
        placed.append(project_restricted(pca, target, keep, sums))
    return placed


def panel_fit(
    model: PcaPanel,
    dosage: np.ndarray,
    labels: np.ndarray,
    pcs: np.ndarray,
    leader: str,
    *,
    cut: float,
    min_references: int = MIN_DISTANCE_REFERENCES,
) -> dict:
    """Whether a placed facet lies within the range of the panel's own people of its leading group, as
    `AncestryEstimate` fields (RM363, D11).

    The facet's `neighbour_distance` is its mean distance to the k neighbours that voted. The group's own
    people are read the same way, like for like: the k reference samples labelled `leader` nearest the facet
    (all of them in a smaller group), each drawn from its stored factors (`drawn_dosage`), projected on the
    sites the facet read and no others (`project_people`, so at the facet's own coverage), and measured
    against the reference with its own sample left out. Their stored coordinates are not used: those were
    never projected, and the proposal found a cut taken from them flagged most people of groups a panel holds;
    projected on the facet's own sites, the comparison is made at the facet's coverage.
    The nearest of the group, not a draw through all of it: a group's density varies along it (a broad group
    holds tight populations and spread ones), and a person is judged against the part of the group they are
    placed beside. On `1000g` with people of `hgdp_1kg` drawn from that panel's factors (2026-12-25), the ratio
    to the whole group's median reached 1.6 to 2.4 at the 90th percentile of people `1000g` holds, against a
    Middle Eastern median of 2.3; to the leading group's members among the neighbours, at most 1.27 at that
    percentile, and no Middle Eastern person below 1.39.

    `neighbour_distance_ratio` is the facet's distance over the median of theirs, `neighbour_distance_rank` the
    share of them below it, and `within_panel` is the ratio at or below `cut`. A group of fewer than
    `min_references` reference samples gives the distance alone, `within_panel` None (`too_few_group_samples`).
    The cut itself is set on people held out of a panel (docs/ANCESTRY_PANELS.md): drawn people carry only the
    stored dimensions, and a real person's genotypes sit farther out than a drawn one's.
    """
    distance = neighbour_distance(model.pca.pcs_ref, pcs, model.knn_k)
    members = np.flatnonzero(labels == leader)
    if members.size < min_references:
        return {"neighbour_distance": distance, "within_panel_reason": "too_few_group_samples"}
    to_members = np.linalg.norm(model.pca.pcs_ref[members] - pcs, axis=1)
    chosen = np.sort(members[np.argsort(to_members, kind="stable")[: model.knn_k]])
    keep = dosage != DEFAULT_MISSING
    with threadpool_limits(limits=1, user_api="blas"):
        placed = project_people(model.pca, [drawn_dosage(model.pca, int(sample)) for sample in chosen], keep)
    own = np.array(
        [neighbour_distance(model.pca.pcs_ref, coords, model.knn_k, exclude=(int(sample),)) for sample, coords in zip(chosen, placed, strict=True)]
    )
    ratio = distance / float(np.median(own))
    return {
        "neighbour_distance": distance,
        "neighbour_distance_ratio": ratio,
        "neighbour_distance_rank": float(np.count_nonzero(own < distance)) / float(own.size),
        "n_distance_references": int(own.size),
        "within_panel": bool(ratio <= cut),
    }


def _population_rollup(model: PcaPanel) -> dict[str, str]:
    """Each fine population's broad group, as the panel's reference samples pair them."""
    return {str(population): str(superpop) for population, superpop in zip(model.populations, model.superpops, strict=True)}


def knn_vote(ref_pcs: np.ndarray, ref_labels: np.ndarray, query: np.ndarray, k: int) -> tuple[str, dict[str, float]]:
    """Majority vote of the `k` reference samples nearest `query`: (leader, fraction of `k` per group).

    Distance ties keep the reference order (a stable sort) and vote ties go to the group that sorts
    first, so the same inputs give the same answer (charter invariant 12).
    """
    distance = np.linalg.norm(ref_pcs - query, axis=1)
    nearest = np.argsort(distance, kind="stable")[:k]
    groups, counts = np.unique(ref_labels[nearest], return_counts=True)
    votes = {str(group): float(count) / float(len(nearest)) for group, count in zip(groups, counts, strict=True)}
    return str(groups[int(np.argmax(counts))]), votes


def margin(distribution: dict[str, float]) -> float:
    """The leading value minus the runner-up (the leading value when there is no runner-up)."""
    ranked = sorted(distribution.values(), reverse=True)
    return ranked[0] - (ranked[1] if len(ranked) > 1 else 0.0)


def project_simplex(v: np.ndarray) -> np.ndarray:
    """Euclidean projection of `v` onto the probability simplex (non-negative, summing to 1)."""
    u = np.sort(v)[::-1]
    css = np.cumsum(u) - 1.0
    ind = np.arange(1, len(v) + 1)
    cond = u - css / ind > 0
    rho = ind[cond][-1]
    theta = css[cond][-1] / rho
    return np.maximum(v - theta, 0.0)


def simplex_lstsq(M: np.ndarray, y: np.ndarray, iters: int = 800) -> np.ndarray:
    """argmin_w ||M w - y||^2 subject to w >= 0, sum(w) = 1, by projected gradient descent."""
    k = M.shape[1]
    MtM = M.T @ M
    Mty = M.T @ y
    L = float(np.linalg.norm(MtM, 2)) or 1.0
    eta = 1.0 / L
    w = np.full(k, 1.0 / k)
    for _ in range(iters):
        w = project_simplex(w - eta * 2.0 * (MtM @ w - Mty))
    return w


def centroid_proportions(ref_pcs: np.ndarray, ref_labels: np.ndarray, pcs: np.ndarray) -> dict[str, float]:
    """The sample's PC vector as a non-negative, sum-to-one mix of the groups' PC centroids.

    An admixed genome lies between clusters, so this approximates group fractions in PC space. It is
    not haplotype-level admixture.
    """
    groups, centroids = group_centroids(ref_pcs, ref_labels)
    weights = simplex_lstsq(centroids, pcs)
    return {group: round(float(w), 4) for group, w in zip(groups, weights, strict=True)}


def group_centroids(ref_pcs: np.ndarray, ref_labels: np.ndarray) -> tuple[list[str], np.ndarray]:
    """The groups in sorted order and their PC centroids, one column per group."""
    groups = sorted({str(x) for x in ref_labels.tolist()})
    return groups, np.column_stack([ref_pcs[ref_labels == group].mean(axis=0) for group in groups])


def loo_accuracy(ref_pcs: np.ndarray, ref_labels: np.ndarray, k: int) -> float:
    """Leave-one-out neighbour-vote accuracy on the reference samples: how well the panel separates."""
    n = ref_pcs.shape[0]
    if n <= k:
        return 0.0
    correct = 0
    for i in range(n):
        distance = np.linalg.norm(ref_pcs - ref_pcs[i], axis=1)
        distance[i] = np.inf
        nearest = np.argsort(distance, kind="stable")[:k]
        groups, counts = np.unique(ref_labels[nearest], return_counts=True)
        correct += groups[int(np.argmax(counts))] == ref_labels[i]
    return float(correct) / float(n)

