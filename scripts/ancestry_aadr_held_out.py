"""RM363's distance on `aadr_ho` with real held-out genotypes: a fold of the panel's own people left out of a rebuild,
and present-day people from outside its box (docs/ANCESTRY_PANELS.md).

`aadr_ho` is built from AADR's Human Origins genotypes (`build_aadr_panel`), so its people's genotypes can be read
again. The individuals `build_aadr_panel` chooses and the sites it keeps are taken with its own rules; every
`fold`-th of the chosen individuals (by `.ind` order, from `offset`) is left out, the panel is built from the rest
with `build_pca_panel` (20 components, as `aadr_ho`), and each person left out is projected on it as a facet is
(`project_dosage`), voted, and measured (`pca.panel_fit`). Beside them, present-day diploid individuals of the
same release who pass every rule but the West Eurasia box (East Asia, Africa south of the Sahara, the Americas,
Oceania) are placed the same way: a group the panel lacks. Printed: per region, the share flagged at each cut,
at every share of sites removed at random.

    uv run python scripts/ancestry_aadr_held_out.py AADR_DIR STORE OUT --fold 10
"""

from collections import Counter
from pathlib import Path

import numpy as np
import polars as pl
import typer
from threadpoolctl import threadpool_limits

from just_vcf.ancestry import aadr
from just_vcf.ancestry._projection import DEFAULT_MISSING
from just_vcf.ancestry.eigenstrat import MISSING, read_anno, read_genotypes, read_ind, read_snp
from just_vcf.ancestry.pca import build_pca_panel, knn_vote, load_pca_panel, panel_fit, project_dosage
from just_vcf.reference import ReferenceStore

PREFIX = "v66.p1_compatibility_HO.aadr.patch.PUB"
ANNO = "v66.p1_compatibility_HO.aadr.PUB.anno"
SEED = 20261225
OUTSIDE = 120
"""At most this many present-day people from outside the box, evenly through the `.ind` order."""


def main(
    aadr_dir: Path,
    store_dir: Path,
    out: Path,
    fold: int = 10,
    offset: int = 0,
    cap: int = 0,
    levels: str = "0,0.6",
    cuts: str = "1.2,1.3,1.4,1.5,1.6,1.8,2.0",
) -> None:
    """`cap` places at most that many held-out people and that many from outside the box, evenly through the
    `.ind` order (0: every one). A fold panel already under `out` is read again rather than rebuilt."""
    store = ReferenceStore.open(store_dir)
    digest = store.collection_for(aadr.AADR_ASSEMBLY)
    geno = aadr_dir / f"{PREFIX}.geno"
    ind = read_ind(aadr_dir / f"{PREFIX}.ind").with_row_index("row")
    anno = read_anno(aadr_dir / ANNO)
    chosen, _, _ = aadr._choose(ind, anno, aadr.WEST_EURASIA)
    anywhere, _, _ = aadr._choose(ind, anno, (-90.0, 90.0, -180.0, 180.0))
    outside = anywhere.filter(~pl.col("row").is_in(chosen["row"].implode()))
    outside = outside[np.unique(np.linspace(0, outside.height - 1, min(OUTSIDE, outside.height)).astype(int)).tolist()]
    snp = read_snp(aadr_dir / f"{PREFIX}.snp").with_row_index("row")
    sites, _ = aadr._sites(snp, store, digest)

    def dosage_of(rows: np.ndarray) -> np.ndarray:
        counts = read_genotypes(geno, ind.height, snp.height, rows)[sites["row"].to_numpy()]
        swapped = sites["swapped"].to_numpy()[:, None]
        return np.where(counts == MISSING, MISSING, np.where(swapped, counts, 2 - counts)).astype(np.int8)

    held_mask = (np.arange(chosen.height) % fold) == offset
    held, kept = chosen.filter(pl.Series(held_mask)), chosen.filter(pl.Series(~held_mask))
    kept_dosage = dosage_of(kept["row"].to_numpy())
    called = kept_dosage != MISSING
    frequency = np.where(called, kept_dosage, 0).sum(axis=1) / np.maximum(2.0 * called.sum(axis=1), 1.0)
    common = np.minimum(frequency, 1.0 - frequency) >= aadr.DEFAULT_MIN_MAF
    labels = kept.select(pl.col("genetic_id").alias("iid"), pl.col("region").alias("superpop"), pl.col("group").alias("population"))
    panel_sites = sites.filter(pl.Series(common)).select("chrom", "pos", "ref", "alt")
    if not (out / f"ancestry_model_aadr_fold_{aadr.AADR_ASSEMBLY}_meta.json").exists():
        build_pca_panel(kept_dosage[common], panel_sites, labels, panel="aadr_fold", assembly=aadr.AADR_ASSEMBLY, panel_dir=out, dim_ref=aadr.DEFAULT_AADR_DIM_REF)
    del kept_dosage
    model = load_pca_panel(out, "aadr_fold", aadr.AADR_ASSEMBLY)
    regions = model.superpops.astype(str)
    print(f"fold panel: {kept.height} people ({dict(sorted(Counter(regions.tolist()).items()))}), {panel_sites.height} sites; "
          f"held out {held.height}, outside the box {outside.height}", flush=True)

    def thin(frame: pl.DataFrame) -> pl.DataFrame:
        if not cap or frame.height <= cap:
            return frame
        return frame[np.unique(np.linspace(0, frame.height - 1, cap).astype(int)).tolist()]

    people = [(row, "held", region, group) for row, region, group in thin(held).select("row", "region", "group").iter_rows()]
    people += [(row, "outside", "outside", group) for row, group in thin(outside).select("row", "group").iter_rows()]
    print(f"placing {len(people)} people", flush=True)
    matrix = dosage_of(np.array([p[0] for p in people]))[common].astype(np.float64)
    matrix[matrix == MISSING] = DEFAULT_MISSING
    rng = np.random.default_rng(SEED)
    draws = rng.random(matrix.shape)
    rows = []
    for level in (float(x) for x in levels.split(",")):
        for n, (row, kind, region, group) in enumerate(people):
            dosage = np.where(draws[:, n] < level, DEFAULT_MISSING, matrix[:, n])
            with threadpool_limits(limits=1, user_api="blas"):
                coords = project_dosage(model.pca, dosage)
            leader, votes = knn_vote(model.pca.pcs_ref, regions, coords, model.knn_k)
            fit = panel_fit(model, dosage, regions, coords, leader, cut=float("inf"))
            rows.append({"row": row, "kind": kind, "region": region, "group": group, "removed": level, "leader": leader,
                         "vote": votes[leader], "ratio": fit.get("neighbour_distance_ratio"),
                         "sites_read": int(np.count_nonzero(dosage != DEFAULT_MISSING))})
        frame = pl.DataFrame(rows)
        frame.write_csv(out / "aadr_held_out.tsv", separator="\t")
        print(f"{level:.2f} done", flush=True)
    flagged = [pl.col("ratio").gt(float(cut)).mean().round(2).alias(f">{cut}") for cut in cuts.split(",")]
    with pl.Config(tbl_rows=100, tbl_cols=30, tbl_width_chars=250):
        print(frame.group_by("kind", "region", "removed").agg(pl.len().alias("n"), pl.col("ratio").median().round(2).alias("median"), *flagged).sort("kind", "region", "removed"))
        print(frame.group_by("kind", "removed").agg(pl.len().alias("n"), *flagged).sort("kind", "removed"))


if __name__ == "__main__":
    typer.run(main)
