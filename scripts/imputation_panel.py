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
    MIN_AC, build_panel, fetch_contig, fetch_people, open_panel, panel_manifest, pedigree_of, people_disagreements, read_people, relatives_of,
    scramble_panel, subset_panel, upgrade_panel,
)

app = typer.Typer(add_completion=False, no_args_is_help=True, help=__doc__)

OUT = typer.Option(..., "--out", help="the folder to write; it must not hold anything yet")
CONTIG = typer.Option([], "--contig", help="only this chromosome; repeat for more")
THREADS = typer.Option(1, help="threads for reading and writing BGZF")


def _say(panel: Panel, started: float) -> None:
    people = pl.scan_parquet(panel.people).select(pl.len()).collect().item()
    typer.echo(f"{panel.name} {panel.release} ({panel.assembly_label}): {people} people, {len(panel.excluded)} left out")
    for chrom, contig in panel_manifest(panel.folder).contigs.items():
        typer.echo(
            f"  chromosome {chrom}: {contig.records} records; dropped {contig.dropped or 'none'}; the source's FILTER {contig.filter}; "
            f"indels not leftmost {contig.not_leftmost}; lost over people left out {'unknown' if contig.lost is None else contig.lost}"
        )
    typer.echo(f"  digest {panel.digest}; {time.perf_counter() - started:.0f} s")


def _names(given: list[str], file: Path | None) -> list[str]:
    return [*given, *(file.read_text().split() if file else [])]


def _sources(given: list[str]) -> dict[str, Path]:
    return {chrom: Path(path) for chrom, _, path in (item.partition("=") for item in given)}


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
    people = read_people(population_file, pedigree_file)
    _say(build_panel(_sources(source), people, out, name=name, release=release, exclude=exclude, min_ac=min_ac, threads=threads), started)


@app.command()
def upgrade(
    panel: Path = typer.Argument(..., help="the folder of a panel built in layout 1; it is left as it is"),
    source: list[str] = typer.Option(..., help="CHROM=PATH of each VCF it was built from; only the header is read"),
    population_file: Path = typer.Option(...),
    pedigree_file: Path = typer.Option(...),
    out: Path = OUT,
) -> None:
    """A layout 1 panel in layout 2 without a rebuild: its files are checked and linked, the pedigree is added."""
    started = time.perf_counter()
    _say(upgrade_panel(panel, out, _sources(source), read_people(population_file, pedigree_file)), started)


@app.command()
def subset(
    panel: Path = typer.Argument(..., help="a built panel's folder"),
    out: Path = OUT,
    exclude: list[str] = typer.Option([], help="a person to leave out"),
    exclude_file: Path | None = typer.Option(None, help="people to leave out, one name a line"),
    exclude_super_population: str | None = typer.Option(None, help=f"leave out everyone of one of {', '.join(SUPER_POPULATIONS)}"),
    keep_file: Path | None = typer.Option(None, help="keep exactly these people instead, one name a line"),
    relatives: bool = typer.Option(True, help="leave out the relatives of those left out as well"),
    contig: list[str] = CONTIG,
    allow_lost: bool = typer.Option(False, help="go on without records the build left out only over people left out here"),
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
        _say(subset_panel(opened, out, keep=_names([], keep_file), contigs=contig or None, allow_lost=allow_lost, threads=threads), started)
        return
    if not leave:
        raise typer.BadParameter("nobody is named")
    if relatives:
        typer.echo(f"{len(set(leave))} named, {len(relatives_of(pedigree_of(opened), leave))} with their relatives, held or not")
    _say(subset_panel(opened, out, exclude=leave, relatives=relatives, contigs=contig or None, allow_lost=allow_lost, threads=threads), started)


@app.command()
def scramble(
    panel: Path = typer.Argument(..., help="a built panel's folder"),
    out: Path = OUT,
    seed: int = typer.Option(...),
    contig: list[str] = CONTIG,
    threads: int = THREADS,
) -> None:
    """The control panel: every place's alleles dealt out again among the people."""
    started = time.perf_counter()
    _say(scramble_panel(open_panel(panel), out, seed=seed, contigs=contig or None, threads=threads), started)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    app()
