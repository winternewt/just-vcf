"""Fetch, build, cut or scramble a reference panel for the imputation extra (RM365, RM366). Prints counts only.

    uv run python scripts/imputation_panel.py fetch --out panel/source --chrom 22
    uv run python scripts/imputation_panel.py build --source 22=FILE --population-file FILE --pedigree-file FILE \\
        --out panel/built --name 1000G-30x --release 2022-04-22
    uv run python scripts/imputation_panel.py subset panel/built --out panel/cut --exclude SAMPLE
    uv run python scripts/imputation_panel.py scramble panel/built --out panel/scrambled --seed 1

`fetch` is the only command that uses the network: about 0.45 GB for chromosome 22 and several times that for a large one.
"""

import logging
import time
from pathlib import Path

import polars as pl
import typer

from just_vcf.imputation.contract import SUPER_POPULATIONS, Panel
from just_vcf.imputation.panel import (
    MIN_AC, build_panel, fetch_contig, fetch_people, open_panel, people_disagreements, read_people, relatives_of, scramble_panel, subset_panel,
)

app = typer.Typer(add_completion=False, no_args_is_help=True, help=__doc__)

OUT = typer.Option(..., "--out", help="the folder to write; it must not hold anything yet")
THREADS = typer.Option(1, help="threads for reading and writing BGZF")


def _say(panel: Panel, started: float) -> None:
    people = pl.scan_parquet(panel.people).select(pl.len()).collect().item()
    typer.echo(f"{panel.name} {panel.release} ({panel.assembly_label}): {people} people, {len(panel.excluded)} left out")
    for contig in panel.contigs.values():
        typer.echo(f"  chromosome {contig.chrom}: {contig.records} records; dropped {contig.dropped or 'none'}")
    typer.echo(f"  digest {panel.digest}; {time.perf_counter() - started:.0f} s")


def _names(given: list[str], file: Path | None) -> list[str]:
    return [*given, *(file.read_text().split() if file else [])]


@app.command()
def fetch(
    out: Path = typer.Option(..., "--out", help="the folder the files go to; an interrupted fetch goes on there"),
    chrom: list[str] = typer.Option([], help="a chromosome, 1 to 22 or X; repeat for more"),
) -> None:
    """The publisher's phased files for the chromosomes named, and the two tables of people, each checked against its digest."""
    fetch_people(out)
    for one in chrom:
        typer.echo(fetch_contig(one, out).name)


@app.command()
def build(
    source: list[str] = typer.Option(..., help="CHROM=PATH of a phased VCF, once per chromosome"),
    population_file: Path = typer.Option(...),
    pedigree_file: Path = typer.Option(...),
    out: Path = OUT,
    name: str = typer.Option(...),
    release: str = typer.Option(...),
    exclude: list[str] = typer.Option([], help="a person to leave out, relatives too"),
    min_ac: int = typer.Option(MIN_AC, help="how often the rarer allele must be seen"),
    threads: int = THREADS,
) -> None:
    """An engine-ready panel from the publisher's files."""
    started = time.perf_counter()
    typer.echo(f"where the two tables disagree: {people_disagreements(population_file, pedigree_file)}")
    sources = {chrom: Path(path) for chrom, _, path in (item.partition("=") for item in source)}
    people = read_people(population_file, pedigree_file)
    _say(build_panel(sources, people, out, name=name, release=release, exclude=exclude, min_ac=min_ac, threads=threads), started)


@app.command()
def subset(
    panel: Path = typer.Argument(..., help="a built panel's folder"),
    out: Path = OUT,
    exclude: list[str] = typer.Option([], help="a person to leave out"),
    exclude_file: Path | None = typer.Option(None, help="people to leave out, one name a line"),
    exclude_super_population: str | None = typer.Option(None, help=f"leave out everyone of one of {', '.join(SUPER_POPULATIONS)}"),
    keep_file: Path | None = typer.Option(None, help="keep exactly these people instead, one name a line"),
    relatives: bool = typer.Option(True, help="leave out the relatives of those left out as well"),
    threads: int = THREADS,
) -> None:
    """The panel without some of its people, its places chosen and counted again."""
    started = time.perf_counter()
    opened = open_panel(panel)
    people = pl.read_parquet(opened.people)
    leave = _names(exclude, exclude_file)
    if exclude_super_population is not None:
        leave += people.filter(pl.col("super_population") == exclude_super_population)["sample"].to_list()
    if keep_file is not None:
        if leave:
            raise typer.BadParameter("give people to keep or people to leave out, not both")
        _say(subset_panel(opened, out, keep=_names([], keep_file), threads=threads), started)
        return
    if not leave:
        raise typer.BadParameter("nobody is named")
    if relatives:
        typer.echo(f"{len(set(leave))} named, {len(relatives_of(people, leave))} with their relatives")
    _say(subset_panel(opened, out, exclude=leave, relatives=relatives, threads=threads), started)


@app.command()
def scramble(
    panel: Path = typer.Argument(..., help="a built panel's folder"),
    out: Path = OUT,
    seed: int = typer.Option(...),
    threads: int = THREADS,
) -> None:
    """The control panel: every place's alleles dealt out again among the people."""
    started = time.perf_counter()
    _say(scramble_panel(open_panel(panel), out, seed=seed, threads=threads), started)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    app()
