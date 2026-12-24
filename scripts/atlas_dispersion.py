"""Do a method-error atlas's discordances cluster by chromosome? (RM327, step 1)

    uv run python scripts/atlas_dispersion.py count PLAN.json [--out data/output/atlas_dispersion]
    uv run python scripts/atlas_dispersion.py spread [--out data/output/atlas_dispersion]
    uv run python scripts/atlas_dispersion.py between data/output/method_atlas_cgi_drift.pairs

`count` takes a plan in `scripts/method_atlas.py`'s shape (reference, giab, pairs) and builds each pair
as that script does (load, REF read, VRS ids minted, `same_person` once on the whole pair), then runs
`atlas.pair_counts` once per contig, so each contig's counts follow the atlas's own rules. The counts
go to `<out>/<n>.parquet` with a `contig` column, one file per pair. A rerun reuses a pair's file by
its place in the plan, so a changed plan needs a fresh `--out`. They are
aggregates only: no path, sample name or position.

`spread` reads those files and, per pair and cell (variant class, region class, scope `carried_pass`,
both bands `all`), compares the spread of the per-chromosome discordance rates (mismatch over called
both, as `pool_counts` reads it) with the spread a binomial gives at the same counts:

    phi = sum_i (x_i - n_i p)^2 / (n_i p (1 - p)) / (m - 1)      over the m chromosomes, p pooled

the quasi-binomial dispersion (Pearson's chi-square over its degrees of freedom). phi near 1 means the
chromosomes differ no more than chance; phi above 1 means the alleles are not independent at that
scale, and an interval on the pooled rate is as wide as one with n / phi alleles (about sqrt(phi)
times the plain Wilson half-width). Beside it, the same question asked of the jackknife the library
ships (`weighted_block_jackknife`, each chromosome a block): the effective number of independent
alleles is p (1 - p) over its squared standard error, and the Wilson interval at that size is printed
too. The headline is the 22 autosomes: X outside the PARs is haploid on
one side of a male's pairs, a known difference of kind, so it is shown apart. Each cell also carries a
control: binomial draws at the same n_i and pooled p (seeded), whose phi must come out near 1.
"""

import json
import logging
import math
import random
from pathlib import Path
from typing import Annotated

import polars as pl
import typer

from just_vcf import Loaded, ReferenceStore, load, mint_vrs_ids, resolve_ref, same_person
from just_vcf.atlas import ALL, ALL_BANDS, CI_Z, giab_stratifications, pair_counts, wilson_interval
from just_vcf.jackknife import weighted_block_jackknife

logger = logging.getLogger("atlas_dispersion")
app = typer.Typer(add_completion=False)

AUTOSOMES = [str(n) for n in range(1, 23)]
CLASSES = ["easy", "difficult"]
CELLS = [("snv", ALL), ("snv", "easy"), ("snv", "difficult"), ("indel", ALL)]


def _by_caller(loaded: Loaded, caller: str) -> Loaded:
    facets = loaded.facets.filter(pl.col("caller") == caller)
    ids = facets.select("facet_id").collect()["facet_id"].to_list()
    if len(ids) != 1:
        raise ValueError(f"{len(ids)} facets with caller {caller}")
    return Loaded(facets=facets, calls=loaded.calls.filter(pl.col("facet_id") == ids[0]), blocks=loaded.blocks.filter(pl.col("facet_id") == ids[0]))


def _facet(path: str, caller: str | None, store: ReferenceStore) -> Loaded:
    whole = load(Path(path))
    facet = whole if caller is None else _by_caller(whole, caller)
    return mint_vrs_ids(resolve_ref(facet, store), store)


def _on(loaded: Loaded, chrom: str) -> Loaded:
    return Loaded(facets=loaded.facets, calls=loaded.calls.filter(pl.col("chrom") == chrom), blocks=loaded.blocks.filter(pl.col("chrom") == chrom))


def _contigs(loaded: Loaded) -> set[str]:
    return set(loaded.calls.select(pl.col("chrom").unique()).collect()["chrom"].to_list())


@app.command()
def count(
    plan: Annotated[Path, typer.Argument(help="The plan JSON (reference, giab, pairs)")],
    out: Annotated[Path, typer.Option(help="Directory for the per-contig counts")] = Path("data/output/atlas_dispersion"),
) -> None:
    """Per-contig atlas counts for every pair of the plan."""
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(name)s %(levelname)s %(message)s", force=True)
    spec = json.loads(plan.read_text())
    store = ReferenceStore.open(Path(spec["reference"]))
    out.mkdir(parents=True, exist_ok=True)
    regions: dict[str, object] = {}
    for index, entry in enumerate(spec["pairs"]):
        done = out / f"{index:03d}.parquet"
        if done.exists():
            continue
        a = _facet(entry["a"], entry.get("a_caller"), store)
        b = _facet(entry["b"], entry.get("b_caller"), store)
        verdict = same_person(a, b)
        if verdict is not True:
            logger.warning("pair %d: same_person answered %s; skipped", index, verdict)
            continue
        label = a.facets.collect()["assembly_label"].item()
        if label not in regions:
            regions[label] = giab_stratifications(Path(spec["giab"]), label, CLASSES)
        frames = []
        for chrom in sorted(_contigs(a) | _contigs(b)):
            frames.append(pair_counts(_on(a, chrom), _on(b, chrom), regions[label], reference=store).with_columns(pl.lit(chrom).alias("contig")))
            logger.info("pair %d: contig %s counted", index, chrom)
        pl.concat(frames).with_columns(pl.lit(index, dtype=pl.UInt32).alias("pair")).write_parquet(done)


def phi(x: list[int], n: list[int]) -> float | None:
    """Pearson's chi-square of the rates x_i / n_i about the pooled rate, over its degrees of freedom."""
    groups = [(xi, ni) for xi, ni in zip(x, n) if ni > 0]
    if len(groups) < 2:
        return None
    p = sum(xi for xi, _ in groups) / sum(ni for _, ni in groups)
    if p in (0.0, 1.0):
        return None
    return sum((xi - ni * p) ** 2 / (ni * p * (1 - p)) for xi, ni in groups) / (len(groups) - 1)


def phi_interval(value: float, df: int) -> tuple[float, float]:
    """A 95% interval on phi from its chi-square with `df` degrees of freedom (Wilson-Hilferty)."""

    def quantile(z: float) -> float:
        c = 2 / (9 * df)
        return df * (1 - c + z * math.sqrt(c)) ** 3

    return value * df / quantile(CI_Z), value * df / quantile(-CI_Z)


def jackknife_size(x: list[int], n: list[int]) -> float:
    """The effective number of independent alleles behind the pooled rate: the binomial variance
    `p (1 - p)` over the delete-one-chromosome jackknife's squared standard error
    (`weighted_block_jackknife`, each chromosome a block weighted by its alleles)."""
    xs, ns = sum(x), sum(n)
    p = xs / ns
    replicates = [(xs - xi) / (ns - ni) for xi, ni in zip(x, n)]
    _, se = weighted_block_jackknife(p, replicates, n)
    return p * (1 - p) / (se * se)


def control_phi(n: list[int], p: float, seed: int) -> float | None:
    """phi of binomial draws at the same n_i and rate p: what independence gives."""
    rng = random.Random(seed)
    return phi([rng.binomialvariate(ni, p) for ni in n], n)


@app.command()
def spread(
    out: Annotated[Path, typer.Option(help="Directory `count` wrote")] = Path("data/output/atlas_dispersion"),
) -> None:
    """The per-chromosome table and phi for every pair and cell."""
    counts = pl.concat([pl.read_parquet(path) for path in sorted(out.glob("*.parquet"))], how="diagonal_relaxed")
    pooled = counts.filter(
        (pl.col("scope") == "carried_pass") & (pl.col("a_band") == ALL_BANDS) & (pl.col("b_band") == ALL_BANDS)
    ).with_columns(pl.col("variant_class").cast(pl.String), (pl.col("match") + pl.col("mismatch")).alias("called_both"))
    pl.Config.set_tbl_rows(100)
    pl.Config.set_tbl_cols(20)
    for (index,), rows in sorted(pooled.group_by("pair"), key=lambda item: item[0]):
        methods = rows.select("a_caller", "a_caller_version", "b_caller", "b_caller_version").row(0)
        print(f"\n## pair {index}: {methods[0]} {methods[1]} / {methods[2]} {methods[3]}")
        for variant_class, region in CELLS:
            cell = rows.filter((pl.col("variant_class") == variant_class) & (pl.col("region_class") == region))
            every = cell.select(pl.col("called_both").sum(), pl.col("mismatch").sum()).row(0)
            auto = cell.filter(pl.col("contig").is_in(AUTOSOMES)).sort(pl.col("contig").cast(pl.Int32))
            x, n = auto["mismatch"].to_list(), auto["called_both"].to_list()
            value = phi(x, n)
            print(f"\n{variant_class} / {region}: every contig {every[0]:,} called both, {every[1]:,} discordant")
            if value is None:
                print("  no phi (fewer than two autosomes with calls)")
                continue
            if region == ALL and variant_class == "snv":
                table = cell.filter(pl.col("contig").is_in([*AUTOSOMES, "X"])).select(
                    "contig", "called_both", "mismatch", (pl.col("mismatch") / pl.col("called_both") * 100).round(3).alias("discordance_pct")
                )
                print(table.sort(pl.col("contig").replace({"X": "23"}).cast(pl.Int32)))
            xs, ns = sum(x), sum(n)
            low, high = phi_interval(value, len(n) - 1)
            plain = wilson_interval(xs, ns)
            wide = _wilson_float(xs / value, ns / value)
            controls = [control_phi(n, xs / ns, seed) for seed in range(20)]
            rates = [xi / ni for xi, ni in zip(x, n)]
            effective = jackknife_size(x, n)
            jack = _wilson_float(xs * effective / ns, effective)
            print(
                f"  autosomes: {ns:,} called both, {xs:,} discordant, {xs / ns:.4%}; per-chromosome {min(rates):.4%} to {max(rates):.4%}\n"
                f"  phi = {value:.2f} (95% {low:.2f} to {high:.2f}, {len(n) - 1} df); control phi over 20 draws {min(controls):.2f} to {max(controls):.2f}\n"
                f"  Wilson {plain[0]:.4%} to {plain[1]:.4%}; at n/phi = {ns / value:,.0f}: {wide[0]:.4%} to {wide[1]:.4%} (x{math.sqrt(value):.2f})\n"
                f"  jackknife effective size {effective:,.0f} (n / {ns / effective:.2f}): {jack[0]:.4%} to {jack[1]:.4%}"
            )
            with_x = cell.filter(pl.col("contig").is_in([*AUTOSOMES, "X"]))
            value_x = phi(with_x["mismatch"].to_list(), with_x["called_both"].to_list())
            if value_x is not None:
                print(f"  phi with X: {value_x:.2f}")


@app.command()
def between(
    pairs: Annotated[Path, typer.Argument(help="A `.pairs/` folder `scripts/method_atlas.py` wrote (one COUNTS parquet per pair)")],
) -> None:
    """phi between pairs of one method key: the same statistic, each pair one group, SNVs `carried_pass`.
    Per-contig counts (since RM327) are summed over the autosomes first; older ones are taken as they are."""
    rows = []
    for path in sorted(pairs.glob("*.parquet")):
        counts = pl.read_parquet(path).filter(
            (pl.col("scope") == "carried_pass")
            & (pl.col("a_band") == ALL_BANDS)
            & (pl.col("b_band") == ALL_BANDS)
            & (pl.col("variant_class").cast(pl.String) == "snv")
            & pl.col("region_class").is_in([ALL, "easy"])
        )
        if "contigs" in counts.columns:  # counts made per contig since RM327: the autosomes, summed over them
            counts = counts.filter(pl.col("contigs") == "autosomes")
        rows.append(
            counts.group_by("a_caller_version", "b_caller_version", "region_class").agg(
                (pl.col("match") + pl.col("mismatch")).sum().alias("n"), pl.col("mismatch").sum().alias("x")
            ).select(pl.concat_str("a_caller_version", pl.lit("/"), "b_caller_version").alias("key"), "region_class", "n", "x")
        )  # fmt: skip
    table = pl.concat(rows)
    for (key, region), group in sorted(table.group_by("key", "region_class"), key=lambda item: item[0]):
        value = phi(group["x"].to_list(), group["n"].to_list())
        if group.height < 3 or value is None:
            continue
        low, high = phi_interval(value, group.height - 1)
        print(f"{key} snv/{region}: {group.height} pairs, phi = {value:,.0f} (95% {low:,.0f} to {high:,.0f})")


def _wilson_float(successes: float, trials: float) -> tuple[float, float]:
    """`wilson_interval` at fractional counts (an effective sample size n / phi)."""
    p = successes / trials
    z2 = CI_Z * CI_Z
    centre = (p + z2 / (2 * trials)) / (1 + z2 / trials)
    half = CI_Z * math.sqrt(p * (1 - p) / trials + z2 / (4 * trials * trials)) / (1 + z2 / trials)
    return max(0.0, centre - half), min(1.0, centre + half)


if __name__ == "__main__":
    app()
