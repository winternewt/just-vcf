"""How a reference-PCA panel places people as their sites go missing: mean at unread sites against the sites read.

The curve docs/ANCESTRY_PANELS.md and `DEFAULT_COVERAGE_FLOOR` cite (RM346, S11). People are drawn from the
panel's own factors (each reference sample's expected ALT counts, two alleles drawn at half the count, as
`tests/test_ancestry_panels.py` draws them), a few a fine population, each drawn once. At every share of sites
removed the same person loses the same sites and more (one uniform number per site, a site gone where it is below
the share), and is projected two ways: with an unread site at the panel's mean (FRAPOSA's `project_samples`, what
`infer_ancestry` did until RM346) and on the sites read alone (`pca.project_dosage`, what it does now). Each
projection is voted with the sample the person was drawn from left out, at the fine population and the broad
group. Printed per share: label accuracy, and the share placed as with every site.

Drawn people are not held-out genotypes: they carry the structure of the panel's stored factors and little else,
and the panel's SVD still holds the sample each was drawn from.

    uv run python scripts/ancestry_missing_sites.py PANEL_DIR hgdp_1kg --assembly GRCh38 --per-population 3 \\
        --levels 0,0.2,0.4,0.6,0.7,0.8,0.9,0.95
"""

from pathlib import Path

import numpy as np
import typer

from just_vcf.ancestry._projection import DEFAULT_MISSING, project_samples
from just_vcf.ancestry.pca import knn_vote, load_pca_panel, project_dosage

SEED = 20261224


def main(
    panel_dir: Path,
    panel: str,
    assembly: str = "GRCh38",
    per_population: int = 3,
    levels: str = "0,0.2,0.4,0.6,0.7,0.8,0.9,0.95",
    seed: int = SEED,
) -> None:
    model = load_pca_panel(panel_dir, panel, assembly)
    pca = model.pca
    pops, sups = model.populations.astype(str), model.superpops.astype(str)
    rng = np.random.default_rng(seed)
    picked = []
    for population in sorted(set(pops.tolist())):
        index = np.flatnonzero(pops == population)
        picked += index[np.linspace(0, len(index) - 1, min(per_population, len(index))).astype(int)].tolist()
    n_sites = pca.U.shape[0]
    people = []
    for i in picked:
        expected = np.clip(pca.U @ (pca.s * pca.V[i]) * pca.std.ravel() + pca.mean.ravel(), 0, 2)
        people.append((i, rng.binomial(2, expected / 2).astype(np.float64), rng.random(n_sites)))
    print(f"{panel}: {len(people)} people from {len(set(pops.tolist()))} populations, {n_sites} sites")
    print("removed | method | population accuracy | broad accuracy | same population | same broad group")
    full: dict[int, tuple[str, str]] = {}
    for level in (float(x) for x in levels.split(",")):
        tally = {"mean": np.zeros(4), "read": np.zeros(4)}
        for i, dosage, draw in people:
            others = np.arange(len(pops)) != i
            reference = model.pca.pcs_ref[others]

            def votes(coords: np.ndarray) -> tuple[str, str]:
                return (
                    knn_vote(reference, pops[others], coords, model.knn_k)[0],
                    knn_vote(reference, sups[others], coords, model.knn_k)[0],
                )

            if i not in full:
                full[i] = votes(project_dosage(pca, dosage))
            masked = np.where(draw < level, DEFAULT_MISSING, dosage)
            for method, coords in (
                ("mean", project_samples(pca, masked.reshape(-1, 1).copy())[0]),
                ("read", project_dosage(pca, masked)),
            ):
                placed = votes(coords)
                tally[method] += [placed[0] == pops[i], placed[1] == sups[i], placed[0] == full[i][0], placed[1] == full[i][1]]
        for method, counts in tally.items():
            shares = " | ".join(f"{x:.3f}" for x in counts / len(people))
            print(f"{level:.2f} | {method} | {shares}", flush=True)


if __name__ == "__main__":
    typer.run(main)
