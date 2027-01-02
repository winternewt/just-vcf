"""Read the corpus run's shares and say what a cut on them would do (RM412, D26).

`scripts/exome_share.py corpus` writes one row per file: the participant, the file's digest, the class its
uploader's own words give it, the self-reported kind, the build, what `callset.classify` answers today, and
the share of its variant sites that sit within the window of an exon. This script reads that table and
reports what the share separates and what it does not. It sets no cut and writes nothing into the roadmap:
D26's numbers are the person's, and RM412 says they are chosen on evidence, not on a guess.

What it answers, in this order:

1. How the share is spread within each self-reported class, and whether any gap between the exomes and the
   rest is empty. The pm's trial found none between 15 and 63% on 17 exomes from few laboratories; the point
   of widening the corpus was to see whether that gap survives more laboratories.
2. For every cut from 0 to 1, how many exomes fall below it and how many non-exomes above: the errors each
   way, read rather than chosen, so a cut's cost is a number and not an impression.
3. Which rows sit on the wrong side of the cuts D26 proposes, named by participant and digest, so each can
   be looked at rather than averaged away.

**The control that bites.** A separation computed from the same rows it is judged on agrees with itself. So
the labels are shuffled under a fixed seed and the whole reading is run again: if a shuffled corpus
separates as well as the real one, the reading is measuring nothing, and this script says so and exits 1.
Break the input on purpose - give every row the same label, or shuffle for real - and watch it fail.

A PGP-HMS upload's file name can carry a real person's name, so nothing here prints a path: a row is keyed
by the participant id and the file's digest, as the corpus table keys it.

    uv run python scripts/exome_cuts.py SHARES.tsv
    uv run python scripts/exome_cuts.py SHARES.tsv --cut 0.5 --cut 0.2
"""

import logging
import random
from pathlib import Path
from typing import Annotated

import polars as pl
import typer

log = logging.getLogger("exome_cuts")

app = typer.Typer(add_completion=False)

EXOME = "exome"
"""The class whose files a cut is meant to catch."""

GENOME = "wgs"
"""The class a cut must not catch. D26's question is exome against genome among *sequenced* callsets, and
that is the only pair the error count is computed over."""

ARRAY = "array"
"""Neither side of that question. An array is told from a sequenced callset by its format, before the share
is consulted, so counting it as a non-exome would score the share on a question it is never asked. It is
reported on its own because the proposal's two arrays (6 to 15% near an exon) are not the whole of them:
an exome-enriched chip reads far higher, and the share rule would meet one wherever format detection did
not already class the file."""

SHUFFLE_SEED = 20270102
"""Fixed, so the control reads the same on every run and a change in its verdict is a change in the data."""

SHUFFLES = 200
"""Shufflings of the labels. The real separation has to beat every one of them, not merely their average:
with 6 exomes among 50 labelled files a lucky shuffle separates perfectly often enough to matter."""


def measured(table: Path) -> pl.DataFrame:
    """The rows whose share was measured, with the unmeasured ones said and dropped."""
    frame = pl.read_csv(table, separator="\t", infer_schema_length=None)
    unmeasured = frame.filter(pl.col("share").is_null() | (pl.col("why").fill_null("") != ""))
    if unmeasured.height:
        log.info("%d rows carry no share and are left out:", unmeasured.height)
        for reason, count in unmeasured.group_by("why").len().sort("why").rows():
            log.info("    %-40s %d", reason or "(no reason given)", count)
    return frame.filter(pl.col("share").is_not_null() & (pl.col("why").fill_null("") == ""))


def spread(frame: pl.DataFrame) -> None:
    """The share's spread within each self-reported class."""
    log.info("")
    log.info("The share, by the class the uploader's own words give the file:")
    log.info("    %-12s %5s  %7s %7s %7s %7s", "class", "files", "min", "median", "max", "mean")
    rows = (
        frame.group_by("label")
        .agg(
            pl.len().alias("files"),
            pl.col("share").min().alias("min"),
            pl.col("share").median().alias("median"),
            pl.col("share").max().alias("max"),
            pl.col("share").mean().alias("mean"),
        )
        .sort("label")
    )
    for label, files, low, mid, high, mean in rows.rows():
        log.info("    %-12s %5d  %7.4f %7.4f %7.4f %7.4f", label, files, low, mid, high, mean)


def sequenced(frame: pl.DataFrame) -> pl.DataFrame:
    """The two classes D26's cut decides between: self-reported exomes and self-reported whole genomes.

    Arrays and unlabelled files are left out of every error count here. That is not a convenience: a cut
    scored against arrays answers a question the rule is never asked, since format detection has already
    classed an array by the time the share is read.
    """
    return frame.filter(pl.col("label").is_in([EXOME, GENOME]))


def gap(frame: pl.DataFrame) -> tuple[float, float] | None:
    """(the highest non-exome share, the lowest exome share) when no labelled file sits between them.

    None where they overlap: then no cut on the share alone separates the labelled corpus, whatever its
    value, and that is the answer RM412 needs rather than a cut chosen anyway.
    """
    pair = sequenced(frame)
    exomes = pair.filter(pl.col("label") == EXOME)["share"]
    others = pair.filter(pl.col("label") == GENOME)["share"]
    if not exomes.len() or not others.len():
        return None
    low, high = exomes.min(), others.max()
    return (float(high), float(low)) if float(high) < float(low) else None


def errors(frame: pl.DataFrame, cut: float) -> tuple[int, int, int, int]:
    """(exomes below the cut, exomes in all, non-exomes at or above it, non-exomes in all)."""
    pair = sequenced(frame)
    exomes = pair.filter(pl.col("label") == EXOME)
    others = pair.filter(pl.col("label") == GENOME)
    return (
        exomes.filter(pl.col("share") < cut).height,
        exomes.height,
        others.filter(pl.col("share") >= cut).height,
        others.height,
    )


def best_cut(frame: pl.DataFrame) -> tuple[float, int]:
    """The cut with the fewest errors either way, and that count. Ties go to the lower cut, so the answer
    is the same whatever order the candidates come in."""
    pair = sequenced(frame)
    candidates = sorted({round(float(value), 4) for value in pair["share"]} | {0.0, 1.0})
    scored = []
    for cut in candidates:
        missed, _, false, _ = errors(frame, cut)
        scored.append((missed + false, cut))
    scored.sort()
    return scored[0][1], scored[0][0]


def shuffled_floor(frame: pl.DataFrame) -> int:
    """The fewest errors any shuffling of the labels reaches. The real corpus has to beat it.

    This is the control: the separation is computed from the same rows it is judged on, so a reading that
    measures nothing still fits them. Shuffling breaks the tie between a file and its class and leaves
    everything else as it was - the same shares, the same class sizes.
    """
    pair = sequenced(frame)
    labels = list(pair["label"])
    rng = random.Random(SHUFFLE_SEED)
    floor = len(labels) + 1
    for _ in range(SHUFFLES):
        rng.shuffle(labels)
        _, count = best_cut(pair.with_columns(pl.Series("label", labels)))
        floor = min(floor, count)
    return floor


def disagreeing(frame: pl.DataFrame, cut: float) -> pl.DataFrame:
    """The labelled rows a cut reads against their own class."""
    pair = sequenced(frame)
    wrong = (pl.col("label") == EXOME) & (pl.col("share") < cut)
    false = (pl.col("label") == GENOME) & (pl.col("share") >= cut)
    return pair.filter(wrong | false).sort("share")


@app.command()
def main(
    table: Annotated[Path, typer.Argument(help="the shares.tsv scripts/exome_share.py corpus wrote")],
    cut: Annotated[list[float], typer.Option(help="a cut to report on; repeatable")] = None,
) -> None:
    """What the corpus run's shares separate, and what a cut on them would cost."""
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    cuts = cut or [0.50, 0.20]
    frame = measured(table)
    log.info("%d files with a measured share.", frame.height)
    spread(frame)

    empty = gap(frame)
    log.info("")
    if empty is None:
        log.info("The labelled classes OVERLAP: no cut on the share alone separates them.")
    else:
        high, low = empty
        log.info("An empty gap runs from %.4f (the highest non-exome) to %.4f (the lowest exome): %.4f wide.",
                 high, low, low - high)

    chosen, fewest = best_cut(frame)
    floor = shuffled_floor(frame)
    log.info("")
    log.info("Best cut on this corpus: %.4f, with %d labelled files read wrongly.", chosen, fewest)
    log.info("Control: the luckiest of %d shufflings of the same labels reaches %d.", SHUFFLES, floor)
    if fewest >= floor:
        log.error("CONTROL FAILED: shuffled labels separate as well as the real ones (%d vs %d). "
                  "The share is measuring nothing here; no cut on it is supported.", fewest, floor)
        raise typer.Exit(1)
    log.info("Control holds: the real labels separate better than any shuffling of them.")

    for value in cuts:
        missed, exomes, false, others = errors(frame, value)
        log.info("")
        log.info("At a cut of %.2f: %d of %d exomes fall below it, %d of %d non-exomes sit at or above it.",
                 value, missed, exomes, false, others)
        rows = disagreeing(frame, value)
        for participant, path_digest, label, kind, share in rows.select(
            "participant", "path_digest", "label", "kind", "share"
        ).rows():
            log.info("    %-10s %-12s %-10s %-34s %.4f", participant, path_digest, label, str(kind)[:34], share)

    arrays = frame.filter(pl.col("label") == ARRAY)
    if arrays.height:
        log.info("")
        log.info("%d self-reported arrays, outside the error count. The proposal measured two of them at 6 to 15%%; "
                 "where this corpus puts them, by the answer `classify` gives each file today:", arrays.height)
        rows = (
            arrays.group_by("callset_type")
            .agg(pl.len().alias("files"), pl.col("share").min().alias("min"), pl.col("share").max().alias("max"),
                 pl.col("sites").median().alias("sites"))
            .sort("callset_type")
        )
        for kind, files, low, high, sites in rows.rows():
            log.info("    %-10s %3d files  %.4f to %.4f  median %d sites", str(kind), files, low, high, int(sites))
        for value in cuts:
            above = arrays.filter(pl.col("share") >= value).height
            log.info("    cut %.2f would read %d of them as exome, were the share consulted at all.", value, above)

    unlabelled = frame.filter(pl.col("label") == "unlabelled")
    if unlabelled.height:
        log.info("")
        log.info("%d unlabelled files, no class to check against; where each cut would put them:", unlabelled.height)
        for value in cuts:
            above = unlabelled.filter(pl.col("share") >= value).height
            log.info("    cut %.2f: %d read as exome, %d not.", value, above, unlabelled.height - above)


if __name__ == "__main__":
    app()
