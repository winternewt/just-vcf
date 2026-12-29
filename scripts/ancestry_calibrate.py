#!/usr/bin/env python
"""Fit the numbers the HGDP+1kGP panels state, on people they have never seen (RM396 item 2).

The panels of RM402 (`scripts/ancestry_hgdp_panels.py`) hold back a tenth of each region — 329 people, named
in each panel's `parameters.held_out` — and count the other 3,001. This script scores those 329 under the
vote and under the frequency classifier, **fits on one half of them and reports on the other**, and writes the
fitted numbers back into the panels' `fitted` with a basis saying what they were measured on.

Three stages, each writing what the next reads, so a run cut short goes on from where it stopped:

    uv run python scripts/ancestry_calibrate.py genotypes --fileset DIR --work DIR --out DIR
    uv run python scripts/ancestry_calibrate.py pca       --work DIR --out DIR --panels DIR --counts-panels DIR
    uv run python scripts/ancestry_calibrate.py fit       --work DIR --out DIR --panels DIR --counts-panels DIR

`--work` is RM402's own work directory, read and never written: its `sites.parquet` names the 265,272 sites
chosen before any genotype was read, `people.parquet` says who is related, held out or counted, and
`copies.npy` holds the 3,001 counted people's genotypes at those sites.

**Why a new reference-PCA panel.** The installed `hgdp_1kg` panel holds all 3,330 people, the 329 among them,
so a temperature fitted on it would be fitted on people who shaped its axes. The `pca` stage builds
`hgdp_1kgp_pca` from the 3,001 counted people alone, at every fifth site the world counts panel kept, and the
`fit` stage projects the 329 onto that.

**The split.** The 329 are sorted by IID and every other one taken: the even places fit, the odd places
report. Stated here before the run, used by all three readings, and written into every basis string. A number
measured on the half it was fitted on is reported too, and labelled as such.

No panel this script touches is committed or shipped: the fileset's terms are unreviewed.
"""

import argparse
import json
import logging
import resource
import sys
import time
from pathlib import Path

import numpy as np
import polars as pl

from just_vcf.ancestry.calibration import accuracy, calibration_error, fit_temperature, mean_log_loss
from just_vcf.ancestry.fitted import FittedNumbers
from just_vcf.ancestry.frequency import (
    DEFAULT_PRIOR_ALLELES,
    DEFAULT_TEMPERATURE,
    FREQUENCY_METHOD,
    genotype_log_tables,
    group_log_likelihoods,
)
from just_vcf.ancestry.hgdp import EUROPEAN_PANEL, HGDP_ASSEMBLY, MERGED, WORLD_PANEL
from just_vcf.ancestry.panels import load_panel, population_token
from just_vcf.ancestry.panels import restate_fitted as restate_counts_fitted
from just_vcf.ancestry.pca import build_pca_panel, load_pca_panel
from just_vcf.ancestry.pca import restate_fitted as restate_pca_fitted
from just_vcf.ancestry.vote import DEFAULT_VOTE_DIM, DEFAULT_VOTE_TEMPERATURE, VOTE_METHOD, vote_reading
from just_vcf.ancestry._projection import DEFAULT_MISSING
from just_vcf.loaders.pgen_records import read_alt_copies, read_index

FILESET = "GRCh38_HGDP+1kGP_ALL.pgen"

PCA_PANEL = "hgdp_1kgp_pca"
"""The reference-PCA panel this script builds: the 3,001 counted people, and no held-out one."""

TARGET_PCA_SITES = 50_000
"""About as many sites as the installed `hgdp_1kg` panel carries (51,802). The world counts panel's kept
sites are thinned to the nearest whole step of this, so the panel is one a laptop can hold and the comparison
with lite's figures is at a like number of sites."""

PRIOR_GRID: tuple[float, ...] = (2.0, 5.0, 10.0, 20.0, 40.0, 60.0, 100.0, 200.0, 400.0, 800.0, 1600.0)
"""The prior weights tried for `classify_frequency`, log-spaced around just-dna-lite's 60. A grid, not a
search: the loss in the prior is not smooth in the way `fit_temperature` needs, and eleven points over three
decades say where the minimum lies well enough for a number that is read to three digits."""

DISTANCE_QUANTILE = 0.95
"""The share of the fitting half that a fitted `distance_limit` admits, as lite took its 7.68 for `hgdp_1kg`
as the 95th percentile of its own people's distances."""

VOTE_RANGE = (0.02, 20.0)
"""The temperatures tried for the vote: `fit_temperature`'s own bracket. A vote's log shares span a few
units, so the number that reads them as probabilities is of order one."""

FREQUENCY_RANGE = (0.02, 1_000_000.0)
"""The temperatures tried for `classify_frequency`, far wider. Its scores are summed over a quarter of a
million sites and differ between groups by thousands, so the number that reads them as probabilities is of
that order too — just-dna-lite fitted 158.5 on its own European panel. Measured here first with the vote's
bracket, where every panel's answer came back at its ceiling of 20: a fit at the edge of a search is not a
fit, which is what `_fitted_temperature` now refuses."""


def _fitted_temperature(scores: np.ndarray, truth: np.ndarray, bracket: tuple[float, float]) -> float:
    """`fit_temperature` over `bracket`, refusing an answer that sits on either end of it.

    A golden-section search always returns a number; at an endpoint that number is the bracket talking, not
    the loss. Rather than write a ceiling into a panel as if it had been measured, this stops."""
    low, high = bracket
    temperature = fit_temperature(scores, truth, low=low, high=high)
    if temperature <= low * 1.01 or temperature >= high * 0.99:
        raise ValueError(f"the temperature came back at {temperature:.4g}, an end of the bracket {bracket}: widen it")
    return temperature

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger("rm396")


def _say(out: Path, name: str, payload: dict) -> None:
    payload = {**payload, "peak_rss_gb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6, 2)}
    (out / f"{name}.json").write_text(json.dumps(payload, indent=1, default=str) + "\n", encoding="utf-8")
    logger.info("%s: %s", name, json.dumps(payload, default=str)[:600])


def _held_out(work: Path) -> pl.DataFrame:
    """The held-out people, in the `.psam`'s own order, with the row each takes in the fileset."""
    return pl.read_parquet(work / "people.parquet").filter(pl.col("held_out"))


def _split(iids: list[str]) -> tuple[list[str], list[str]]:
    """The halves: sorted by IID, the even places fit and the odd places report."""
    ordered = sorted(iids)
    return ordered[0::2], ordered[1::2]


# --- stage 1: the held-out people's genotypes ------------------------------------------------------------------


def stage_genotypes(fileset: Path, work: Path, out: Path) -> None:
    index = read_index(fileset)
    sites = pl.read_parquet(work / "sites.parquet")
    people = _held_out(work)
    people.write_parquet(out / "held_out_people.parquet")
    started = time.time()
    copies = np.ascontiguousarray(
        np.vstack([_block(index, sites, people, start) for start in range(0, sites.height, 50_000)])
    )
    np.save(out / "held_out_copies.npy", copies)
    _say(
        out,
        "held_out_genotypes",
        {
            "sites": sites.height,
            "people": people.height,
            "unread_genotypes": int((copies < 0).sum()),
            "seconds": round(time.time() - started, 1),
        },
    )


def _block(index, sites: pl.DataFrame, people: pl.DataFrame, start: int) -> np.ndarray:
    part = sites.slice(start, 50_000)
    logger.info("reading sites %d to %d", start, start + part.height)
    return read_alt_copies(index, part["variant"].to_numpy(), samples=people["row"].to_numpy())


# --- stage 2: a reference-PCA panel of the counted people alone ------------------------------------------------


def _kept_rows(work_sites: pl.DataFrame, panel_sites: pl.DataFrame) -> np.ndarray:
    """Which rows of the work sites a counts panel kept, as rising indices into the work sites.

    A semi-join on the position alone: both frames came of one `choose_sites` run, so a position they share is
    one site. The count is checked against the panel's own, so a panel of other sites is refused rather than
    quietly read at the few that happen to match.
    """
    key = (pl.col("chrom").cast(pl.String), pl.col("pos").cast(pl.Int64))
    left = work_sites.with_row_index("work_row").with_columns(*key)
    right = panel_sites.select(*key).unique()
    rows = np.sort(left.join(right, on=("chrom", "pos"), how="semi")["work_row"].to_numpy().astype(np.int64))
    if rows.size != panel_sites.height:
        raise ValueError(f"{rows.size} of the panel's {panel_sites.height} sites found among the work sites")
    return rows


def stage_pca(work: Path, out: Path, panel_dir: Path, counts_dir: Path, version: str) -> None:
    sites = pl.read_parquet(work / "sites.parquet")
    people = pl.read_parquet(work / "people.parquet")
    counted = people.filter(~pl.col("related") & ~pl.col("held_out"))
    world = load_panel(counts_dir, WORLD_PANEL, HGDP_ASSEMBLY)
    kept = _kept_rows(sites, world.table)
    step = max(1, round(kept.size / TARGET_PCA_SITES))
    rows = kept[::step]
    np.save(out / "pca_rows.npy", rows)

    started = time.time()
    copies = np.load(work / "copies.npy", mmap_mode="r")
    if copies.shape != (sites.height, counted.height):
        raise ValueError(f"copies.npy is {copies.shape}, not {(sites.height, counted.height)}")
    genotypes = np.asarray(copies[rows, :])
    # The reader marks a genotype nobody read -1; the projection's own sentinel is -9.
    genotypes = np.where(genotypes < 0, np.int8(DEFAULT_MISSING), genotypes)
    chosen = np.zeros(sites.height, dtype=bool)
    chosen[rows] = True
    labels = pl.DataFrame(
        {
            "iid": counted["iid"],
            "superpop": counted["region"],
            "population": counted["population"].replace(MERGED),
        }
    )
    built = build_pca_panel(
        genotypes,
        sites.filter(pl.Series(chosen)).select("chrom", "pos", "ref", "alt"),
        labels,
        panel=PCA_PANEL,
        assembly=HGDP_ASSEMBLY,
        panel_dir=panel_dir,
        extra_meta={
            "built_by": "scripts/ancestry_calibrate.py (RM396)",
            "panel_version": version,
            "source_fileset": "pgsc_HGDP+1kGP_v1",
            "relatedness": "the release's own GRCh38_HGDP+1kGP.king.cutoff.out.id",
            "held_out": sorted(people.filter(pl.col("held_out"))["iid"].to_list()),
            "sites_rule": (
                f"every {step}th site the {WORLD_PANEL} counts panel kept, in genome order, of the "
                f"{sites.height} chosen one to a 10 kb stretch"
            ),
            "population_merges": MERGED,
            "label_merges": {},
            "fitted": [],
        },
    )
    _say(
        out,
        "pca",
        {
            "panel": PCA_PANEL,
            "sites_kept_by_world_panel": int(kept.size),
            "step": step,
            "sites": built.n_sites,
            "people": built.n_reference,
            "populations": int(labels["population"].n_unique()),
            "loo_accuracy_superpop": built.loo_accuracy,
            "seconds": round(time.time() - started, 1),
        },
    )


# --- stage 3: score, split, fit, report, write back ------------------------------------------------------------


def _vote_scores(model, copies: np.ndarray, rows: np.ndarray) -> tuple[list[str], np.ndarray, np.ndarray]:
    """Each held-out person's log vote shares on the PCA panel, and their whitened centroid distance."""
    shares: list[np.ndarray] = []
    distances: list[float] = []
    groups: list[str] = []
    for column in range(copies.shape[1]):
        dosage = copies[rows, column].astype(np.float64)
        dosage[dosage < 0] = DEFAULT_MISSING
        cast = vote_reading(model, dosage, dosage != DEFAULT_MISSING, dim=DEFAULT_VOTE_DIM)
        groups = cast.groups
        shares.append(cast.log_shares)
        distances.append(cast.centroid_distance)
        if column % 50 == 0:
            logger.info("voted %d of %d held-out people", column + 1, copies.shape[1])
    return groups, np.vstack(shares), np.asarray(distances)


def _frequency_scores(panel, copies: np.ndarray, rows: np.ndarray, prior: float) -> np.ndarray:
    """Each person's summed log-likelihood under each of the panel's groups, at one prior weight."""
    tables = genotype_log_tables(panel, list(panel.groups), prior)
    out = np.empty((copies.shape[1], len(panel.groups)))
    for column in range(copies.shape[1]):
        here = copies[rows, column]
        read = here >= 0
        out[column] = group_log_likelihoods(tables[:, read, :], here[read].astype(np.int8))
    return out


def _measures(scores: np.ndarray, truth: np.ndarray, temperature: float, broad: np.ndarray | None) -> dict:
    """What a reading comes to on one set of people: top-1, the broad group, the loss and the calibration."""
    named = scores.argmax(axis=1)
    measured = {
        "n": int(scores.shape[0]),
        "top1": round(accuracy(scores, truth), 4),
        "mean_log_loss": round(mean_log_loss(scores, truth, temperature), 4),
        "calibration_error": round(calibration_error(scores, truth, temperature), 4),
    }
    if broad is not None:
        measured["broad_group"] = round(float((broad[named] == broad[truth]).mean()), 4)
    return measured


def _fit_reading(
    name: str,
    scores: np.ndarray,
    truth: np.ndarray,
    fitting: np.ndarray,
    reporting: np.ndarray,
    before: float,
    broad: np.ndarray | None,
) -> dict:
    """Fit a temperature on one half and report both halves, before the fit and after it."""
    temperature = _fitted_temperature(scores[fitting], truth[fitting], VOTE_RANGE)
    report = {
        "reading": name,
        "temperature_before": before,
        "temperature": round(temperature, 4),
        "report_half_before": _measures(scores[reporting], truth[reporting], before, broad),
        "report_half_after": _measures(scores[reporting], truth[reporting], temperature, broad),
        "fit_half_after": _measures(scores[fitting], truth[fitting], temperature, broad),
    }
    logger.info("%s: %s", name, json.dumps(report))
    return report


def _truth_index(labels: list[str], groups: list[str], what: str) -> np.ndarray:
    unknown = sorted(set(labels) - set(groups))
    if unknown:
        raise ValueError(f"{what}: the panel has no group for {unknown}")
    return np.asarray([groups.index(label) for label in labels], dtype=np.int64)


def stage_fit(work: Path, out: Path, panel_dir: Path, counts_dir: Path) -> None:
    people = pl.read_parquet(out / "held_out_people.parquet")
    copies = np.load(out / "held_out_copies.npy")
    sites = pl.read_parquet(work / "sites.parquet")
    if copies.shape != (sites.height, people.height):
        raise ValueError(f"the held-out genotypes are {copies.shape}, not {(sites.height, people.height)}")
    iids = people["iid"].to_list()
    fitting_ids, reporting_ids = _split(iids)
    place = {iid: index for index, iid in enumerate(iids)}
    report: dict[str, object] = {
        "split": "the 329 sorted by IID, the even places fit and the odd places report",
        "n_fit": len(fitting_ids),
        "n_report": len(reporting_ids),
        "readings": [],
    }

    # --- the vote on the PCA panel built here
    model = load_pca_panel(panel_dir, PCA_PANEL, HGDP_ASSEMBLY)
    rows = np.load(out / "pca_rows.npy")
    started = time.time()
    cached = out / "vote_scores.npz"
    if cached.is_file():
        held = np.load(cached, allow_pickle=False)
        groups, shares, distances = [str(g) for g in held["groups"]], held["shares"], held["distances"]
        logger.info("the vote's scores read back from %s", cached.name)
        from_cache = True
    else:
        from_cache = False
        groups, shares, distances = _vote_scores(model, copies, rows)
        np.savez(cached, groups=np.asarray(groups), shares=shares, distances=distances)
    truth = _truth_index([MERGED.get(p, p) for p in people["population"].to_list()], groups, "the vote")
    rollup = dict(zip(model.populations.tolist(), model.superpops.tolist(), strict=True))
    broad = np.asarray([rollup[group] for group in groups])
    fitting = np.asarray([place[iid] for iid in fitting_ids])
    reporting = np.asarray([place[iid] for iid in reporting_ids])
    vote = _fit_reading(
        f"{VOTE_METHOD} on {PCA_PANEL}", shares, truth, fitting, reporting, DEFAULT_VOTE_TEMPERATURE, broad
    )
    vote["n_groups"] = len(groups)
    vote["axes"] = DEFAULT_VOTE_DIM
    vote["seconds"] = round(time.time() - started, 1)
    vote["scores_read_back"] = from_cache
    limit = float(np.quantile(distances[fitting], DISTANCE_QUANTILE))
    vote["distance_limit"] = round(limit, 4)
    vote["report_half_beyond_the_limit"] = round(float((distances[reporting] > limit).mean()), 4)
    report["readings"].append(vote)
    restate_pca_fitted(
        panel_dir,
        PCA_PANEL,
        HGDP_ASSEMBLY,
        [
            FittedNumbers(
                method=VOTE_METHOD,
                parameters={"temperature": vote["temperature"], "distance_limit": vote["distance_limit"]},
                basis=(
                    f"the log loss of {len(fitting_ids)} people held out of this panel (every other one of the "
                    f"{len(iids)} by sorted IID), at {DEFAULT_VOTE_DIM} axes; the distance limit is the "
                    f"{DISTANCE_QUANTILE:.0%} quantile of the same people's whitened centroid distances"
                ),
            )
        ],
    )

    # --- the frequency classifier on each counts panel
    for panel_name, label_of in (
        (WORLD_PANEL, lambda row: population_token(row["region"])),
        (EUROPEAN_PANEL, lambda row: population_token(MERGED.get(row["population"], row["population"]))),
    ):
        panel = load_panel(counts_dir, panel_name, HGDP_ASSEMBLY)
        rows_named = list(people.iter_rows(named=True))
        wanted = [index for index, row in enumerate(rows_named) if label_of(row) in panel.groups]
        here_ids = [iids[index] for index in wanted]
        at = {iid: index for index, iid in enumerate(here_ids)}
        here_fit = np.asarray([at[iid] for iid in fitting_ids if iid in at])
        here_report = np.asarray([at[iid] for iid in reporting_ids if iid in at])
        truth = _truth_index([label_of(rows_named[index]) for index in wanted], list(panel.groups), panel_name)
        panel_rows = _kept_rows(sites, panel.table)
        started = time.time()
        tried = []
        for prior in PRIOR_GRID:
            scored = _frequency_scores(panel, copies[:, wanted], panel_rows, prior)
            temperature = _fitted_temperature(scored[here_fit], truth[here_fit], FREQUENCY_RANGE)
            tried.append((mean_log_loss(scored[here_fit], truth[here_fit], temperature), prior, temperature, scored))
            logger.info("%s: prior %.0f, temperature %.4f, fit-half loss %.4f", panel_name, prior, temperature, tried[-1][0])
        loss, prior, temperature, scored = min(tried, key=lambda row: (row[0], row[1]))
        losses = [round(row[0], 4) for row in tried]
        at_an_end = prior in (PRIOR_GRID[0], PRIOR_GRID[-1])
        default = _frequency_scores(panel, copies[:, wanted], panel_rows, DEFAULT_PRIOR_ALLELES)
        # Neither panel has a broad group apart from its own: the world panel's groups are the broad ones, and
        # every European class folds onto EUR. A "broad group" column here would repeat top-1.
        broad = None
        reading = {
            "reading": f"{FREQUENCY_METHOD} on {panel_name}",
            "n_groups": len(panel.groups),
            "prior_alleles_before": DEFAULT_PRIOR_ALLELES,
            "prior_alleles": prior,
            "temperature_before": DEFAULT_TEMPERATURE,
            "temperature": round(temperature, 4),
            "prior_grid": list(PRIOR_GRID),
            "prior_grid_fit_half_loss": losses,
            "prior_at_an_end_of_the_grid": at_an_end,
            "report_half_before": _measures(default[here_report], truth[here_report], DEFAULT_TEMPERATURE, broad),
            "report_half_after": _measures(scored[here_report], truth[here_report], temperature, broad),
            "fit_half_after": _measures(scored[here_fit], truth[here_fit], temperature, broad),
            "seconds": round(time.time() - started, 1),
        }
        logger.info("%s: %s", panel_name, json.dumps(reading))
        report["readings"].append(reading)
        keep = [numbers for numbers in panel.metadata.fitted if numbers.method != FREQUENCY_METHOD]
        restate_counts_fitted(
            counts_dir,
            panel_name,
            HGDP_ASSEMBLY,
            [
                *keep,
                FittedNumbers(
                    method=FREQUENCY_METHOD,
                    parameters={"temperature": reading["temperature"], "prior_alleles": prior},
                    basis=(
                        f"the log loss of {len(here_fit)} people held out of this panel (every other one of the "
                        f"{len(here_ids)} it has a group for, by sorted IID); the prior weight is the least of "
                        f"{len(PRIOR_GRID)} values from {PRIOR_GRID[0]:.0f} to {PRIOR_GRID[-1]:.0f} by that loss, "
                        f"which ran from {min(losses):.4f} to {max(losses):.4f} over them"
                        + (", the least at an end of the grid, so the data barely chooses it" if at_an_end else "")
                    ),
                ),
            ],
        )
    _say(out, "calibration", report)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["genotypes", "pca", "fit"])
    parser.add_argument("--fileset", type=Path, help="the folder holding the .pgen fileset")
    parser.add_argument("--work", type=Path, required=True, help="RM402's work directory, read only")
    parser.add_argument("--out", type=Path, required=True, help="where this script's own files go")
    parser.add_argument("--panels", type=Path, help="where the reference-PCA panel goes")
    parser.add_argument("--counts-panels", type=Path, help="where RM402's counts panels are")
    parser.add_argument("--version", default="0.1.0")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    if args.stage == "genotypes":
        if args.fileset is None:
            parser.error("--fileset is needed to read the held-out people")
        stage_genotypes(args.fileset / FILESET, args.work, args.out)
    elif args.stage == "pca":
        if args.panels is None or args.counts_panels is None:
            parser.error("--panels and --counts-panels are both needed")
        args.panels.mkdir(parents=True, exist_ok=True)
        stage_pca(args.work, args.out, args.panels, args.counts_panels, args.version)
    else:
        if args.panels is None or args.counts_panels is None:
            parser.error("--panels and --counts-panels are both needed")
        stage_fit(args.work, args.out, args.panels, args.counts_panels)
    return 0


if __name__ == "__main__":
    sys.exit(main())
