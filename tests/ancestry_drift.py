"""Made-up populations whose shares are known, for the ancient mixture's and the f4 ratio's tests (RM395).

Populations drift from an ancestor (Balding and Nichols' model). A person's genotypes are drawn from the populations'
true frequencies; the panel holds counts of a few of the populations' people. So the truth an estimate is compared
with is the parameter the person was drawn by, and never comes from the panel or from the code under test.
"""

from pathlib import Path

import numpy as np
import polars as pl

from just_vcf import Loaded, load_rows
from just_vcf.ancestry import AncestryPanel, GroupData, PanelGroup, PanelSource, write_panel

ASSEMBLY = "GRCh38"
MADE_UP = PanelSource(name="made up for this test", version=None, url=None, sha256=None, licence=None, licence_reviewed=False)
CHROMS = ("1", "2", "3", "4", "5", "6", "7", "10")
"""`10` sorts before `2` as text and after it in genome order."""


def drift(rng: np.random.Generator, parent: np.ndarray, fst: float) -> np.ndarray:
    """The frequencies of a population drifted from `parent` by `fst`."""
    scale = (1 - fst) / fst
    parent = np.clip(parent, 0.001, 0.999)
    return rng.beta(parent * scale, (1 - parent) * scale)


def made_sites(n: int, spacing: int) -> pl.DataFrame:
    """`n` sites over `CHROMS`, in genome order, A to C."""
    each = n // len(CHROMS)
    return pl.DataFrame(
        {"chrom": np.repeat(CHROMS, each), "pos": np.tile(np.arange(1, each + 1) * spacing, len(CHROMS)), "ref": ["A"] * n, "alt": ["C"] * n}
    )


def group(index: int, token: str) -> PanelGroup:
    return PanelGroup(population_index=index, population=token, source_label=token, ancestry=None)


def counts_panel(panel_dir: Path, sites: pl.DataFrame, counts: dict[str, tuple[np.ndarray, np.ndarray]], **given: object) -> AncestryPanel:
    """A counts panel of `{group: (copies of alt, alleles read)}`."""
    columns = {f"{kind}_{token}": pair[i] for token, pair in counts.items() for i, kind in enumerate(("ac", "an"))}
    return write_panel(
        panel_dir,
        sites.with_columns(pl.Series(name, values.astype(np.int32)) for name, values in columns.items()),
        **({"panel": "made", "version": "1", "assembly": ASSEMBLY, "method": "made up", "method_version": "1", "parameters": {}, "sources": [MADE_UP]}
           | {"group_data": GroupData.COUNTS, "groups": [group(i, token) for i, token in enumerate(counts, start=1)]} | given),
    )


def mixed_person(rng: np.random.Generator, truth: np.ndarray, shares: list[float]) -> np.ndarray:
    """Copies of alt of a person each of whose alleles comes from population k with probability `shares[k]`."""
    return rng.binomial(2, truth @ np.array(shares))


def facet(sites: pl.DataFrame, copies: np.ndarray, *, absence: str = "weak_reference", write_reference: bool = False, **given: object) -> Loaded:
    """A person's genotypes as a loaded file: a variant-only genome unless told otherwise. -1 is written as a no-call."""
    # One row off the panel makes it a file of SNVs and indels, not one cut to SNVs.
    rows = (
        sites.with_columns(copies=pl.Series(copies.astype(np.int64)))
        .filter(pl.lit(write_reference) | (pl.col("copies") != 0))
        .select(
            "chrom",
            pl.col("pos").cast(pl.UInt32),
            pl.col("ref").alias("source_ref"),
            pl.concat_list("alt").alias("alts"),
            pl.when(pl.col("copies") < 0)
            .then(pl.lit([None, None], dtype=pl.List(pl.String)))
            .otherwise(pl.concat_list(pl.when(pl.col("copies") > i).then("alt").otherwise("ref") for i in range(2)))
            .alias("gt_alleles"),
        )
    )
    indel = pl.DataFrame(
        {"chrom": ["22"], "pos": [20_000_000], "source_ref": ["A"], "alts": [["AT"]], "gt_alleles": [["A", "AT"]]}, schema=rows.schema
    )
    stated = {"assembly": ASSEMBLY, "absence_means": absence, "variant_classes": ["snv", "indel"]} | given
    return load_rows(pl.concat([rows, indel]), **stated)
