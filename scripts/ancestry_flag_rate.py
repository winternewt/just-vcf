"""How often a person of a population a panel holds is flagged as outside it, population by population (RM401).

RM390 read held-out people one at a time, about 20 minutes of CPU each, and had 13 admixed ones: too few for a rate. The
many-people reader (`just_vcf.loaders.pgen_records`, RM402) reads everyone of the HGDP+1kGP release at a panel's
sites in minutes, so the panel's own people can be held out for real: the panel rebuilt without them, from the same
genotypes (those of its people the release holds), and each placed on it as a facet is. Three steps:

- `genotypes`: everyone's copies of ALT at every `.pvar` row on a panel position (OUT/rows.parquet, copies.npy,
  people.parquet).
- `check`: the dosages those give, site for site, against the ones `ancestry_held_out.py read` kept for the same people
  through the library's own load.
- `rates`: OUT/<panel>/: `agreement.tsv` (people in no panel: their distance ratio against the panel, and the
  leave-one-out ratio they have once the panel is rebuilt with them in it), `strict.tsv` (people of the panel drawn by a
  seeded rule, each placed on the panel rebuilt without that one person), `folds.*.tsv` (everyone in the panel, each
  placed on the panel rebuilt without their fold) and `outside.tsv` (everyone the release's KING cut left out of the
  panel, on the panel as it is, with their closest kinship to anyone in it). `summary` prints the shares.

A person's ratio is `panel_fit`'s, at the broad groups, the cut `infer_ancestry` applies (docs/ANCESTRY_PANELS.md,
"Held-out people").

    uv run python scripts/ancestry_flag_rate.py genotypes PGEN PANEL_DIR OUT
    uv run python scripts/ancestry_flag_rate.py check PANEL_DIR OUT READ_DIR
    uv run python scripts/ancestry_flag_rate.py rates PANEL_DIR OUT --readable people.txt
    uv run python scripts/ancestry_flag_rate.py summary OUT
"""

from ancestry_aadr_held_out import place  # before numpy: it caps the thread pools, through ancestry_held_out

import math
import time
from pathlib import Path

import numpy as np
import polars as pl
import typer

from just_vcf.ancestry._projection import DEFAULT_MISSING, build_reference_pca
from just_vcf.ancestry.pca import DEFAULT_DISTANCE_CUT, PcaPanel, load_pca_panel, panel_paths
from just_vcf.loaders.pgen_records import read_alt_copies, read_index
from just_vcf.loaders.text import scan_text_lines

ASSEMBLY = "GRCh38"
SEED = 401
FOLDS = 20
CHOSEN = 5
"""People drawn for `strict.tsv` from each of the flagged and the unflagged of each population asked for."""
ADMIXED = "ACB,ASW"
RELATED = 0.0884
"""KING's lower bound of a second-degree relative."""
UNREAD = int(DEFAULT_MISSING)
MIN_READ = 0.9
"""Share of the panel's people a site must be read in to be in the rebuilds. The released panels hold sites the
fileset does not (about a tenth of `1000g`'s), which nobody's facet reads either."""

app = typer.Typer(add_completion=False)


def pvar_rows(pvar: Path, positions: pl.DataFrame) -> pl.DataFrame:
    """The `.pvar`'s rows at `positions` (`chrom, pos`), with each row's index in the `.pgen` (`variant`)."""
    lines = scan_text_lines(pvar, "line")
    header = lines.filter(pl.col("line").str.starts_with("##")).select(pl.len()).collect(engine="streaming").item()
    fields = pl.col("line").str.splitn("\t", 6).struct.rename_fields(["chrom", "pos", "id", "ref", "alt", "rest"])
    rows = lines.slice(header + 1, None).with_row_index("variant").with_columns(f=fields)
    rows = rows.select("variant", *(pl.col("f").struct.field(name) for name in ("chrom", "pos", "ref", "alt")))
    return rows.with_columns(pl.col("pos").cast(pl.Int64)).join(positions.lazy(), on=["chrom", "pos"], how="semi").collect(engine="streaming").sort("variant")


def site_copies(rows: pl.DataFrame, copies: np.ndarray, sites: pl.DataFrame, *, compare_ref: bool = True) -> np.ndarray:
    """Copies of each panel site's effect allele, sites by people, `UNREAD` where unknown: `site_genotypes`'s rule for a
    facet that writes every row it read. A row counts for a person where both its alleles are the site's two and its REF
    is the panel's (or all are single bases, which an `N` is not); a site is known where exactly one row counts. `compare_ref=False` leaves the
    REF out of it, which was the rule until RM405: files read before it are compared with that one."""
    pairs = (
        sites.with_row_index("site")
        .join(rows.with_row_index("at"), on=["chrom", "pos"], how="inner")
        .with_columns(
            ref_in=(pl.col("ref") == pl.col("ref_allele")) | (pl.col("ref") == pl.col("effect_allele")),
            alt_in=(pl.col("alt") == pl.col("ref_allele")) | (pl.col("alt") == pl.col("effect_allele")),
            ref_ok=(pl.col("ref") == pl.col("ref_allele")) | (pl.col("ref").is_in(["A", "C", "G", "T"]) & pl.all_horizontal(pl.col("ref_allele", "effect_allele").str.len_chars() == 1)),
        )
        .sort("site", "at")
    )
    out = np.full((sites.height, copies.shape[1]), UNREAD, dtype=np.int8)
    counted = np.zeros(out.shape, dtype=np.int8)
    for site, at, ref_in, alt_in, ref_ok, ref_effect, alt_effect in pairs.select(
        "site", "at", "ref_in", "alt_in", "ref_ok", pl.col("ref") == pl.col("effect_allele"), (pl.col("alt") == pl.col("effect_allele")).alias("e")
    ).iter_rows():
        if compare_ref and not ref_ok:
            continue
        row = copies[at]
        usable = ((row == 0) & ref_in) | ((row == 1) & ref_in & alt_in) | ((row == 2) & alt_in)
        effect = (2 - row) * ref_effect + row * alt_effect
        out[site] = np.where(usable, effect, out[site])
        counted[site] += usable
    out[counted != 1] = UNREAD
    return out


def rebuilt(model: PcaPanel, dosages: np.ndarray, superpops: np.ndarray, populations: np.ndarray) -> PcaPanel:
    """A panel of `model`'s sizes from `dosages` (sites by people), in memory: `build_pca_panel` without its files."""
    pca = build_reference_pca(dosages, dim_ref=model.pca.dim_ref, missing=UNREAD)
    return PcaPanel(name=model.name, assembly=model.assembly, pca=pca, sites=model.sites, superpops=superpops, populations=populations, knn_k=model.knn_k)


def leave_one_out_ratios(pcs: np.ndarray, groups: np.ndarray, k: int) -> np.ndarray:
    """RM390's leave-one-out analogue of the distance ratio, from stored coordinates: within a person's own group, their
    mean distance to the `k` nearest others over the median of those others' own such distance."""
    out = np.full(len(pcs), np.nan)
    for group in sorted(set(groups.tolist())):
        members = np.flatnonzero(groups == group)
        distance = np.linalg.norm(pcs[members][:, None, :] - pcs[members][None, :, :], axis=2)
        np.fill_diagonal(distance, np.inf)
        nearest = np.argsort(distance, axis=1, kind="stable")[:, :k]
        own = np.take_along_axis(distance, nearest, axis=1).mean(axis=1)
        out[members] = own / np.median(own[nearest], axis=1)
    return out


def assign_folds(populations: np.ndarray, iids: np.ndarray, folds: int, seed: int) -> np.ndarray:
    """A fold per person, each population spread over the folds as evenly as it goes. By IID and seed, not by place."""
    rng = np.random.default_rng(seed)
    fold = np.empty(len(iids), dtype=np.int64)
    start = 0
    for population in sorted(set(populations.tolist())):
        members = np.flatnonzero(populations == population)
        members = rng.permutation(members[np.argsort(iids[members], kind="stable")])
        fold[members] = (start + np.arange(members.size)) % folds
        start += members.size
    return fold


def clopper_pearson(hits: int, n: int, level: float = 0.95) -> tuple[float, float]:
    """The exact binomial interval of `hits` of `n`, by bisection on the tails."""

    def at_most(k: int, p: float) -> float:
        return sum(math.comb(n, i) * p**i * (1 - p) ** (n - i) for i in range(k + 1))

    def solve(inside) -> float:
        low, high = 0.0, 1.0
        for _ in range(60):
            mid = (low + high) / 2
            low, high = (mid, high) if inside(mid) else (low, mid)
        return low

    tail = (1 - level) / 2
    lower = 0.0 if hits == 0 else solve(lambda p: 1 - at_most(hits - 1, p) < tail)
    upper = 1.0 if hits == n else solve(lambda p: at_most(hits, p) > tail)
    return lower, upper


def kinships(people: np.ndarray, others: np.ndarray, block: int = 500) -> np.ndarray:
    """KING-robust kinship of each column of `people` with each of `others`, people by others, at the sites both read
    (`just_vcf.relatedness`'s formula). Counted by matrix products, `block` of the others at a time."""
    is_ = lambda copies, value: (copies == value).astype(np.float32)  # noqa: E731
    het, read, ref, alt = is_(people, 1), (people >= 0).astype(np.float32), is_(people, 0), is_(people, 2)
    out = np.empty((people.shape[1], others.shape[1]))
    for start in range(0, others.shape[1], block):
        theirs = others[:, start : start + block]
        their_het = is_(theirs, 1)
        shared = het.T @ their_het
        opposite = ref.T @ is_(theirs, 2) + alt.T @ is_(theirs, 0)
        own, other = het.T @ (theirs >= 0).astype(np.float32), read.T @ their_het
        fewer = np.maximum(np.minimum(own, other), 1.0)
        out[:, start : start + block] = 0.5 - (own + other) / (4 * fewer) + (shared - 2 * opposite) / (2 * fewer)
    return out


@app.command()
def genotypes(pgen: Path, panel_dir: Path, out: Path, panels: str = "1000g,hgdp_1kg") -> None:
    """Everyone's copies at every `.pvar` row on a position of `panels`, kept in OUT."""
    out.mkdir(parents=True, exist_ok=True)
    sites = pl.concat([load_pca_panel(panel_dir, name, ASSEMBLY).sites.select("chrom", "pos") for name in panels.split(",")]).unique()
    started = time.monotonic()
    if not (out / "rows.parquet").exists():
        pvar_rows(pgen.with_suffix(".pvar.zst"), sites).write_parquet(out / "rows.parquet")
    rows = pl.read_parquet(out / "rows.parquet")
    print(f"{rows.height} rows on {sites.height} positions, {time.monotonic() - started:.0f} s", flush=True)
    index = read_index(pgen)
    wanted = rows["variant"].to_numpy()
    print(f"index after {time.monotonic() - started:.0f} s; {int(np.isin(index.types[wanted] & 7, (2, 3)).sum())} of the rows are LD-compressed", flush=True)
    np.save(out / "copies.npy", read_alt_copies(index, wanted, follow_ld=True))
    people = pl.read_csv(pgen.with_suffix(".psam"), separator="\t", infer_schema=False, quote_char=None)
    people.select(pl.col("#IID").alias("iid"), pl.col("SuperPop").alias("superpop"), pl.col("Population").alias("population"), pl.col("Project").alias("project")).write_parquet(out / "people.parquet")
    print(f"{index.samples} people read, {time.monotonic() - started:.0f} s", flush=True)


def _dosages(panel_dir: Path, out: Path, panel: str) -> tuple[PcaPanel, pl.DataFrame, np.ndarray, np.ndarray]:
    """The panel, the fileset's people, everyone's copies at its sites, and the panel's own IIDs."""
    model = load_pca_panel(panel_dir, panel, ASSEMBLY)
    kept = out / f"sites_{panel}.npy"
    if not kept.exists():
        np.save(kept, site_copies(pl.read_parquet(out / "rows.parquet"), np.load(out / "copies.npy", mmap_mode="r"), model.sites))
    own = pl.read_parquet(panel_paths(panel_dir, panel, ASSEMBLY)["refpcs"], columns=["iid"])["iid"].cast(pl.String).to_numpy()
    return model, pl.read_parquet(out / "people.parquet"), np.load(kept), own


@app.command()
def check(panel_dir: Path, out: Path, read_dir: Path, panels: str = "1000g,hgdp_1kg") -> None:
    """Site for site against every READ_DIR/<panel>/<IID>.npy `ancestry_held_out.py read` kept, by today's rule and by
    the one before RM405, under which RM363's to RM390's files were read."""
    for panel in panels.split(","):
        model, people, dosages, _ = _dosages(panel_dir, out, panel)
        before = site_copies(pl.read_parquet(out / "rows.parquet"), np.load(out / "copies.npy", mmap_mode="r"), model.sites, compare_ref=False)
        column = {iid: n for n, iid in enumerate(people["iid"])}
        files = sorted((read_dir / panel).glob("*.npy"))
        for rule, ours in (("today's rule", dosages), ("the rule before RM405", before)):
            differ = [int((ours[:, column[path.stem]] != np.load(path)).sum()) for path in files]
            print(f"{panel}, {rule}: {differ.count(0)} of {len(files)} people equal at every one of {len(ours)} sites, at most {max(differ)} sites differ", flush=True)


@app.command()
def rates(
    panel_dir: Path,
    out: Path,
    readable: Path,
    panel: str = "1000g",
    folds: int = FOLDS,
    seed: int = SEED,
    chosen: int = CHOSEN,
    admixed: str = ADMIXED,
    steps: str = "agreement,strict,folds,outside",
    shard: int = 0,
    shards: int = 1,
) -> None:
    """The four tables (module docstring). `readable` lists the IIDs, one a line, read both ways for `agreement.tsv`.
    With `shards`, this process reads every `shards`-th fold from `shard` on, into its own `folds.<shard>.tsv`."""
    model, people, dosages, own = _dosages(panel_dir, out, panel)
    target = out / panel
    target.mkdir(exist_ok=True)
    column = {iid: n for n, iid in enumerate(people["iid"])}
    stored = leave_one_out_ratios(model.pca.pcs_ref, model.superpops.astype(str), model.knn_k)
    held_by_both = np.array([iid in column for iid in own])  # 71 of `1000g`'s 2,575 are not in the release
    own, stored = own[held_by_both], stored[held_by_both]
    superpops, populations = model.superpops.astype(str)[held_by_both], model.populations.astype(str)[held_by_both]
    inside = np.array([column[iid] for iid in own])
    use = (dosages[:, inside] != UNREAD).mean(axis=1) >= MIN_READ
    print(f"{panel}: {len(own)} of its {held_by_both.size} people in the release, {int(use.sum())} of {use.size} sites in the rebuilds", flush=True)
    panel_dosages = dosages[np.ix_(use, inside)]

    def placed(on: PcaPanel, iids: list[str], at: np.ndarray) -> pl.DataFrame:
        who = people[[column[iid] for iid in iids]].select("iid", "population")
        return place(on, who, dosages[np.ix_(at, [column[iid] for iid in iids])].astype(np.float64), [0.0], seed).drop("removed")

    everywhere = np.ones(use.size, dtype=bool)
    if "agreement" in steps:
        whole = rebuilt(model, panel_dosages, superpops, populations)
        again = leave_one_out_ratios(whole.pca.pcs_ref, superpops, model.knn_k)
        pl.DataFrame({"iid": own, "population": populations, "superpop": superpops, "stored_loo": stored, "rebuilt_loo": again}).write_csv(target / "loo.tsv", separator="\t")
        both = sorted(readable.read_text().split())
        extra = [column[iid] for iid in both]
        broad = people["superpop"].to_numpy()[extra]
        fine = people["population"].to_numpy()[extra]
        kin = kinships(dosages[np.ix_(use, extra)], panel_dosages)

        def joined_loo(keep: np.ndarray) -> pl.Series:
            """The leave-one-out ratios of `both`, stored in a panel of the people `keep` and themselves."""
            on = rebuilt(model, dosages[np.ix_(use, [*inside[keep], *extra])], np.concatenate([superpops[keep], broad]), np.concatenate([populations[keep], fine]))
            return pl.Series(leave_one_out_ratios(on.pca.pcs_ref, on.superpops.astype(str), model.knn_k)[int(keep.sum()) :])

        # A relative in the panel stands beside the person and bends its axes, so both are read without them too.
        unrelated = (kin < RELATED).all(axis=0)
        without = rebuilt(model, panel_dosages[:, unrelated], superpops[unrelated], populations[unrelated])
        frame = placed(model, both, everywhere).with_columns(
            closest_kinship=pl.Series(kin.max(axis=1)),
            rebuilt_ratio=placed(whole, both, use)["ratio"],
            loo=joined_loo(np.ones(len(own), dtype=bool)),
            unrelated_ratio=placed(without, both, use)["ratio"],
            unrelated_loo=joined_loo(unrelated),
        )
        print(f"{int((~unrelated).sum())} of the panel's people are relatives of the {len(both)}", flush=True)
        frame.write_csv(target / "agreement.tsv", separator="\t")
    if "strict" in steps:
        rng = np.random.default_rng(seed)
        drawn = []
        for flagged in (True, False):
            for population in admixed.split(","):
                pool = sorted(own[(populations == population) & ((stored > DEFAULT_DISTANCE_CUT) == flagged)].tolist())
                drawn += [(iid, flagged) for iid in rng.choice(pool, size=min(chosen, len(pool)), replace=False).tolist()]
        frames = []
        for iid, flagged in drawn:
            keep = own != iid
            on = rebuilt(model, panel_dosages[:, keep], superpops[keep], populations[keep])
            frames.append(placed(on, [iid], use).with_columns(loo_flagged=pl.lit(flagged), stored_loo=pl.lit(float(stored[own == iid][0]))))
            pl.concat(frames).write_csv(target / "strict.tsv", separator="\t")
    if "folds" in steps:
        fold = assign_folds(populations, own, folds, seed)
        frames = []
        for number in range(shard, folds, shards):
            started = time.monotonic()
            keep = fold != number
            on = rebuilt(model, panel_dosages[:, keep], superpops[keep], populations[keep])
            frames.append(placed(on, own[~keep].tolist(), use).with_columns(fold=pl.lit(number)))
            pl.concat(frames).write_csv(target / f"folds.{shard}.tsv", separator="\t")
            print(f"fold {number}: {int((~keep).sum())} people, {time.monotonic() - started:.0f} s", flush=True)
    if "outside" in steps:
        held = people.filter(~pl.col("iid").is_in(own.tolist()) & pl.col("population").is_in(sorted(set(populations.tolist()))))["iid"].to_list()
        kin = kinships(dosages[np.ix_(use, [column[iid] for iid in held])], panel_dosages).max(axis=1)
        placed(model, held, everywhere).with_columns(closest_kinship=pl.Series(kin)).write_csv(target / "outside.tsv", separator="\t")


@app.command()
def summary(out: Path, panel: str = "1000g", cut: float = DEFAULT_DISTANCE_CUT) -> None:
    """The share past `cut` per population, with its exact 95 % interval, from `folds.*.tsv` and `outside.tsv`."""
    for name in ("folds", "outside"):
        frame = pl.concat([pl.read_csv(path, separator="\t") for path in sorted((out / panel).glob(f"{name}*.tsv"))])
        assert frame["iid"].is_unique().all(), "a person counted twice: shards of two runs"
        table = frame.group_by("population").agg(pl.len().alias("n"), pl.col("ratio").median().alias("median"), (pl.col("ratio") > cut).sum().alias("flagged")).sort("population")
        print(name)
        for population, n, median, flagged in table.iter_rows():
            low, high = clopper_pearson(flagged, n)
            print(f"| {population} | {n} | {median:.2f} | {flagged} | {flagged / n:.3f} | {low:.3f} to {high:.3f} |")


if __name__ == "__main__":
    app()
