"""Measure the share of a callset's variant sites that sit near an exon (RM412, D26).

`callset.classify` reads an exome from how its sites spread, and the pm's trial showed that reading to be the
falser of the two: genomes thinned at random to 20,000 and 100,000 sites read as `wes` in four cases of four.
Counting sites near an exon separated every plain file the trial tried, with none between 15 and 63%. The cuts
D26 proposes (50% and 20%) sit in an empty gap and are chosen, not measured, on 17 exomes from few
laboratories, so RM412 says the file set must be widened before they land. This script is how it is widened.

The table comes from `scripts/exon_table.py` and is stored unpadded; the window is applied here, by padding
every interval and merging again, so that the reading's parameter stays the reading's. The merged intervals
are disjoint and sorted, so a site's containment is one `join_asof` backward on the interval's start followed
by a comparison against its end - not a range join, which would hold every pair on a contig at once.

A PGP-HMS upload's file name can carry a real person's name, so nothing here prints a path: a row is keyed by
the participant id and the file's digest.

    uv run python scripts/exome_share.py one FILE TABLE_DIR
    uv run python scripts/exome_share.py corpus CORPUS.tsv TABLE_DIR OUT.tsv
"""

import hashlib
import logging
import random
from pathlib import Path
from typing import Annotated

import polars as pl
import typer

import just_vcf

log = logging.getLogger("exome_share")

app = typer.Typer(add_completion=False)


@app.callback()
def main() -> None:
    """The exon share RM412's exome reading is to rest on."""
    logging.basicConfig(level=logging.INFO, format="%(message)s")


WINDOW = 500
"""Bases either side of an exon a site is counted within, as D26 proposes. It is the reading's parameter, not
the table's, so it is applied to the table here rather than baked into the file."""

TABLES = {"GRCh38": "exons_grch38.parquet", "GRCh37": "exons_grch37.parquet"}
"""The table per build label. A build the tables do not cover leaves the share unmeasured rather than
measured against the wrong coordinates."""


def padded(table: Path, window: int) -> pl.DataFrame:
    """The exon table widened by `window` either side and merged again, so the intervals stay disjoint."""
    frame = pl.read_parquet(table).sort("contig", "start")
    widened = frame.with_columns(
        (pl.col("start") - window).clip(lower_bound=0).alias("start"),
        (pl.col("end") + window).alias("end"),
    )
    # a row opens a new interval when it starts past the furthest end seen on its contig so far
    runs = widened.with_columns(
        pl.col("end").cum_max().shift(1).over("contig").alias("reach")
    ).with_columns(
        ((pl.col("reach").is_null()) | (pl.col("start") > pl.col("reach"))).cum_sum().over("contig").alias("run")
    )
    return (
        runs.group_by("contig", "run")
        .agg(pl.col("start").min().alias("start"), pl.col("end").max().alias("end"))
        .drop("run")
        .sort("contig", "start")
    )


def share(sites: pl.DataFrame, intervals: pl.DataFrame) -> tuple[int, int]:
    """(sites near an exon, sites read), by one backward `join_asof` per contig.

    The intervals are disjoint and sorted, so the interval that could hold a position is the last one
    starting at or before it; the position is inside when it also falls before that interval's end.
    """
    if sites.is_empty():
        return 0, 0
    left = sites.sort("contig", "pos")
    joined = left.join_asof(
        intervals.sort("contig", "start"),
        left_on="pos",
        right_on="start",
        by="contig",
        strategy="backward",
    )
    near = joined.filter(pl.col("end").is_not_null() & (pl.col("pos") < pl.col("end"))).height
    return near, left.height


def digest(path: Path) -> str:
    """A short digest of the file's first and last megabyte and its size: enough to key a row by."""
    hasher = hashlib.sha256()
    size = path.stat().st_size
    with path.open("rb") as handle:
        hasher.update(handle.read(1 << 20))
        if size > (1 << 21):
            handle.seek(-(1 << 20), 2)
            hasher.update(handle.read())
    hasher.update(str(size).encode())
    return hasher.hexdigest()[:12]


def measure(path: Path, tables: Path, window: int) -> dict[str, object]:
    """One file's exon share, its build and the answer `classify` gives today."""
    row: dict[str, object] = {"digest": digest(path), "bytes": path.stat().st_size}
    sniffed = just_vcf.sniff(path)
    row["format"] = getattr(sniffed, "format", None) or getattr(sniffed, "kind", None)
    loaded = just_vcf.load(path)
    facets = loaded.facets
    frame = facets.collect() if isinstance(facets, pl.LazyFrame) else facets
    for column in ("assembly_label", "assembly_label_basis", "callset_type"):
        if column in frame.columns and frame.height:
            row[column] = frame[column][0]
    calls = loaded.calls
    sites = (calls.lazy() if isinstance(calls, pl.DataFrame) else calls).select(
        pl.col("chrom").alias("contig"), pl.col("pos")
    ).unique().collect()
    build = str(row.get("assembly_label") or "")
    name = TABLES.get(build)
    if name is None:
        row["share"] = None
        row["why"] = f"no exon table for build {build!r}"
        return row
    near, total = share(sites, padded(tables / name, window))
    row["near"] = near
    row["sites"] = total
    row["share"] = round(near / total, 4) if total else None
    return row


@app.command()
def one(
    path: Annotated[Path, typer.Argument(help="a callset")],
    tables: Annotated[Path, typer.Argument(help="where exon_table.py wrote its parquet tables")],
    window: Annotated[int, typer.Option(help="bases either side of an exon")] = WINDOW,
) -> None:
    """Measure one file and print its row."""
    for key, value in measure(path, tables, window).items():
        log.info("  %-14s %s", key, value)


def sweep(target: Path) -> int:
    """Drop `target`'s own cache entries, returning how many went; -1 if the sweep itself failed.

    A corpus run measures every file once and never returns to it, so each genome's rewritten copy and
    its parquet spills are dead weight the moment its row is written. Kept, they fill the disk: the
    first run died after 85 of 195 files with "No space left on device" on a 60 GB cache (2027-01-02).
    A cache that cannot be swept is reported and is not a reason to stop measuring.
    """
    try:
        return len(just_vcf.clear_cache(source=target).removed)
    except Exception as error:
        log.warning("could not sweep the cache after %s: %s", target.name, error)
        return -1


@app.command()
def corpus(
    listing: Annotated[Path, typer.Argument(help="TSV: participant, label, kind, size, path")],
    tables: Annotated[Path, typer.Argument(help="where exon_table.py wrote its parquet tables")],
    out: Annotated[Path, typer.Argument(help="TSV to append each measured row to")],
    window: Annotated[int, typer.Option(help="bases either side of an exon")] = WINDOW,
) -> None:
    """Measure every file of a corpus listing, one at a time, appending as it goes.

    Appending rather than collecting lets a run that is stopped be resumed, and keeps nothing in memory
    between files: a whole genome's sites are tens of millions of rows and two of them at once is swap.
    """
    done: set[str] = set()
    if out.exists():
        done = {line.split("\t", 2)[1] for line in out.read_text().splitlines()[1:] if "\t" in line}
    else:
        out.write_text("participant\tpath_digest\tlabel\tkind\tbuild\tcallset_type\tsites\tnear\tshare\twhy\n")
    for line in listing.read_text().splitlines():
        participant, label, kind, _size, path = line.split("\t", 4)
        target = Path(path)
        if not target.exists():
            continue
        key = digest(target)
        if key in done:
            continue
        try:
            row = measure(target, tables, window)
        except Exception as error:  # a corpus run reports a file it could not read and goes on
            row = {"digest": key, "why": f"{type(error).__name__}: {error}"[:200]}
        with out.open("a") as handle:
            handle.write(
                f"{participant}\t{row.get('digest', key)}\t{label}\t{kind}\t"
                f"{row.get('assembly_label') or ''}\t{row.get('callset_type') or ''}\t"
                f"{row.get('sites') or ''}\t{row.get('near') or ''}\t"
                f"{row.get('share') if row.get('share') is not None else ''}\t{row.get('why') or ''}\n"
            )
        log.info("%s %-9s share=%s sites=%s %s", participant, label,
                 row.get("share"), row.get("sites"), row.get("why") or "")
        log.info("  swept %d cache entr(ies) of %s", sweep(target), key)


@app.command()
def control(
    tables: Annotated[Path, typer.Argument(help="where exon_table.py wrote its parquet tables")],
    build_name: Annotated[str, typer.Option(help="GRCh38 or GRCh37")] = "GRCh38",
    draws: Annotated[int, typer.Option(help="sites drawn at random")] = 200_000,
    seed: Annotated[int, typer.Option(help="the draw's seed")] = 412,
    window: Annotated[int, typer.Option(help="bases either side of an exon")] = WINDOW,
) -> None:
    """The share a file scattered at random reaches, which every real reading must be told apart from.

    A high share on an exome proves nothing on its own: it would look the same if `share` counted every site
    as near. So the same code is given sites drawn uniformly across the contigs the table covers, and must
    come back near the padded table's own fraction of those contigs - about a tenth - not near an exome's.
    """
    intervals = padded(tables / TABLES[build_name], window)
    spans = intervals.group_by("contig").agg(pl.col("end").max().alias("reach"))
    covered = int((intervals["end"] - intervals["start"]).cast(pl.Int64).sum())
    total_span = int(spans["reach"].cast(pl.Int64).sum())
    weights = (spans["reach"].cast(pl.Float64) / total_span).to_list()
    contigs = spans["contig"].to_list()
    rng = random.Random(seed)
    picked = rng.choices(contigs, weights=weights, k=draws)
    reach = dict(zip(spans["contig"].to_list(), spans["reach"].to_list(), strict=True))
    sites = pl.DataFrame(
        {"contig": picked, "pos": [rng.randrange(reach[c]) for c in picked]},
        schema={"contig": pl.String, "pos": pl.Int32},
    )
    near, total = share(sites, intervals)
    drawn = near / total
    expected = covered / total_span
    log.info("%s, %d sites drawn at random over the table's contigs", build_name, total)
    log.info("  near an exon      : %.4f", drawn)
    log.info("  the table's own   : %.4f of %d bases", expected, total_span)
    log.info("  the two agree     : %s", abs(drawn - expected) < 0.01)
    if abs(drawn - expected) >= 0.01:
        log.error("  a random file does not reach the table's own share: the measure is wrong")
        raise typer.Exit(1)
    log.info("  control: a random file sits at the table's share, nowhere near an exome's")


if __name__ == "__main__":
    app()
