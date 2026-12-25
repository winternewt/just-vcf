"""How much of a reference-PCA panel's principal components sits in long-range LD regions (RM363's check on `aadr_ho`).

A region of long-range linkage disequilibrium (the HLA, inversions on 8p23 and 17q21) can carry a component of
its own when a panel is built without LD pruning, as `aadr_ho` is, and a person is then placed by their haplotype
there rather than by their ancestry. Printed: the share of the panel's sites in the regions, the share of each of
the first `dim_ref` components' weight there (the sum of its squared loadings, each column of unit norm), and the
largest share any component puts in one window of `window` bases anywhere in the genome.

`regions` is a whitespace-separated file of `chrom start end [name]` on the panel's assembly (`chr` prefixes
allowed), e.g. the high-LD list of Anderson et al. 2010 (Nature Protocols 5, 1564) in GRCh37 coordinates, as
plinkQC ships it (`high-LD-regions-hg19-GRCh37.txt`). docs/ANCESTRY_PANELS.md records the run.

    uv run python scripts/ancestry_ld_regions.py PANEL_DIR aadr_ho high-LD-regions-hg19-GRCh37.txt --assembly GRCh37
"""

import json
from pathlib import Path

import numpy as np
import polars as pl
import typer

from just_vcf.ancestry.pca import load_pca_panel, panel_paths
from just_vcf.schema import canonical_chrom


def main(panel_dir: Path, panel: str, regions: Path, assembly: str = "GRCh37", window: int = 5_000_000) -> None:
    model = load_pca_panel(panel_dir, panel, assembly)
    meta = json.loads(panel_paths(panel_dir, panel, assembly)["meta"].read_text())
    dim_ref = int(meta["dim_ref"])
    chroms = model.sites["chrom"].cast(pl.String).to_numpy()
    positions = model.sites["pos"].to_numpy()
    inside = np.zeros(chroms.size, dtype=bool)
    rows = [line.split() for line in regions.read_text().splitlines() if line.strip() and not line.startswith("#")]
    for chrom, start, end, *_ in rows:
        inside |= (chroms == canonical_chrom(chrom)) & (positions >= int(start)) & (positions <= int(end))
    weights = np.square(model.pca.U[:, :dim_ref])
    weights /= weights.sum(axis=0, keepdims=True)
    print(f"{panel} ({assembly}): {chroms.size} sites, {len(rows)} regions, dim_ref {dim_ref}")
    print(f"sites in the regions: {int(inside.sum())} ({inside.mean():.4f})")
    in_regions = weights[inside].sum(axis=0)
    print("PC weight in the regions: " + " ".join(f"PC{j + 1} {share:.4f}" for j, share in enumerate(in_regions)))
    print(f"largest: PC{int(np.argmax(in_regions)) + 1} {in_regions.max():.4f}")
    bins = pl.DataFrame({"chrom": chroms, "bin": positions // window}).with_row_index("row")
    best = (0.0, "", 0, 0)
    for (chrom, start_bin), group in bins.group_by(["chrom", "bin"], maintain_order=True):
        shares = weights[group["row"].to_numpy()].sum(axis=0)
        j = int(np.argmax(shares))
        if shares[j] > best[0]:
            best = (float(shares[j]), str(chrom), int(start_bin) * window, j + 1)
    print(f"largest share of one PC in one {window:,}-base window: PC{best[3]} {best[0]:.4f} at {best[1]}:{best[2]:,}")


if __name__ == "__main__":
    typer.run(main)
