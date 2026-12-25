"""Fetch and cut a public non-human VCF for the opt-in test of contigs numbered past 22 (RM357, S13, S15).

just-dna-lite named five public non-human genomes (docs/FEEDBACK_HISTORY.md S15). One is enough to show a
VCF's contigs 23 and on kept as written, and the cow's is the one whose contigs are bare numbers (1 to 29 and
X, as `CONTIGS` checks): the dog's records say `chr23`, which no table ever mapped, and the mouse has 19
autosomes. `SOURCE`: one animal (VGAP001), SNPs called by bcftools on ARS-UCD1.2 by the archive's metadata,
from the European Variation Archive (PRJEB113781, EMBL-EBI's terms; no study licence stated). Its `##contig`
lines carry no lengths, so no build is inferred from them.

`fetch` reads the file (168 MB) once, in ranges (`RANGE`), keeps its header whole and the first `--per-contig` records of each
contig in `CONTIGS`, writes them to `ROOT/CUT` as plain text, and keeps nothing else: the download is not
written to disk. Point `JUST_VCF_NONHUMAN_DIR` at ROOT for `tests/test_nonhuman_public.py`.

    uv run python scripts/nonhuman_vcfs.py fetch ROOT
"""

import logging
import zlib
from collections.abc import Iterator
from pathlib import Path
from typing import Annotated

import httpx
import typer

log = logging.getLogger("nonhuman_vcfs")

SOURCE = "https://ftp.ebi.ac.uk/pub/databases/eva/PRJEB113781/VGAP001.filter.snp.vcf.gz"
CUT = "cow_ARS-UCD1.2_VGAP001.cut.vcf"
"""The cut's name under ROOT, which the opt-in test reads."""

CONTIGS = frozenset({"21", "22", "23", "24", "25", "26", "27", "28", "29", "X"})
"""The contigs kept: the last two a human genome numbers too, the seven past them, and X beside 23."""

app = typer.Typer(add_completion=False)


@app.callback()
def main() -> None:
    """Public non-human VCFs for the opt-in test of contigs numbered past 22."""


RANGE = 4 * 1024 * 1024
"""Bytes asked for per request. A long transfer from the archive was cut off after a few hundred kB
(measured 2026-12-24, curl alike), so the file is read in ranges, each resumed where a cut left it."""

RETRIES = 20
"""Requests in a row that may fail to bring a byte before the fetch gives up."""


def _bytes(url: str) -> Iterator[bytes]:
    """The file at `url`, read in `RANGE` requests, each resumed from the last byte that arrived."""
    with httpx.Client(timeout=120.0, follow_redirects=True) as client:
        total = int(client.head(url).raise_for_status().headers["content-length"])
        offset, failures = 0, 0
        while offset < total:
            before = offset
            try:
                with client.stream("GET", url, headers={"Range": f"bytes={offset}-{min(offset + RANGE, total) - 1}"}) as response:
                    if response.status_code != 206:
                        raise typer.BadParameter(f"the archive answered a range request with {response.status_code}")
                    for chunk in response.iter_bytes():
                        offset += len(chunk)
                        yield chunk
            except httpx.TransportError as error:
                log.info("cut off at byte %d (%s); resuming", offset, error)
            failures = 0 if offset > before else failures + 1
            if failures >= RETRIES:
                raise typer.BadParameter(f"{RETRIES} requests in a row brought nothing at byte {offset}")


def _lines(url: str) -> Iterator[str]:
    """The decompressed text of a gzip or BGZF file at `url`, line by line, read as it arrives."""
    inflate = zlib.decompressobj(zlib.MAX_WBITS | 16)
    tail = b""
    for chunk in _bytes(url):
        data = chunk
        while data:
            tail += inflate.decompress(data)
            # BGZF is many gzip members back to back: start a new one where the last ended.
            data = inflate.unused_data if inflate.eof else b""
            if inflate.eof:
                inflate = zlib.decompressobj(zlib.MAX_WBITS | 16)
        *done, tail = tail.split(b"\n")
        yield from (line.decode() for line in done)
    if tail:
        yield tail.decode()


@app.command()
def fetch(root: Path, per_contig: Annotated[int, typer.Option(help="records kept per contig")] = 500) -> None:
    """Stream `SOURCE` and write its header and the first records of each of `CONTIGS` to `ROOT/CUT`."""
    root.mkdir(parents=True, exist_ok=True)
    kept: dict[str, int] = {}
    header_contigs: list[str] = []
    out = root / CUT
    partial = out.with_suffix(".partial")
    with partial.open("w") as handle:
        for line in _lines(SOURCE):
            if line.startswith("#"):
                if line.startswith("##contig=<ID="):
                    header_contigs.append(line[len("##contig=<ID=") :].split(",")[0].rstrip(">"))
                handle.write(line + "\n")
                continue
            chrom = line.split("\t", 1)[0]
            if chrom in CONTIGS and kept.get(chrom, 0) < per_contig:
                kept[chrom] = kept.get(chrom, 0) + 1
                handle.write(line + "\n")
    missing = sorted(CONTIGS - set(kept))
    if missing:
        raise typer.BadParameter(f"the file has no records on {', '.join(missing)}: not the cut the test expects")
    numbered = sorted((c for c in header_contigs if c.isdigit()), key=int)
    log.info("header declares %d contigs, numbered %s to %s; kept %s", len(header_contigs), numbered[0], numbered[-1], dict(sorted(kept.items())))
    partial.rename(out)
    typer.echo(f"{out}: {sum(kept.values())} records on {len(kept)} contigs")


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    app()
