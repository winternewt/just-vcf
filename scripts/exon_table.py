"""Build the exon table RM412 reads: merged RefSeq exon intervals per build, versioned and hashed.

`callset.classify` is to read an exome from the share of its variant sites that sit near an exon (D26), and
that share needs a table of exons we may ship. The source is NCBI RefSeq, whose terms were read on
2027-01-01 (docs/ROADMAP.md, RM412): NCBI "places no restrictions on the use or distribution" of its
molecular data and refuses data whose submitter asked for restrictions, while naming no licence and
disclaiming any comment on third-party rights. UCSC's `refGene` is the easier route and the worse one, since
its licence adds a citation request and points at per-assembly provider restrictions.

**Gnomon rows are excluded, and that is not a detail.** NCBI's GRCh38 annotation carries about 1.1 million
model-predicted (Gnomon) exon rows; its GRCh37 annotation, cut three releases earlier, carries none. Taken
whole the two builds differ by 57% in exonic bases, which is annotation and not biology, and would move every
share computed on one build against the other. With Gnomon dropped they agree within 1.7%, so the table holds
the curated sources alone and `EXCLUDED_SOURCES` says which are dropped.

The table is the primitive: merged exon intervals, unpadded, 0-based half-open, on the 25 primary contigs.
The window D26 counts within (500 bp as proposed) is a parameter of the reading, not of the table, so it is
applied when the table is used rather than baked in here.

    uv run python scripts/exon_table.py build GFF.gz OUT.parquet
    uv run python scripts/exon_table.py fetch grch38 ROOT     # download, then build
    uv run python scripts/exon_table.py selftest GFF.gz       # the merge against an independent bitmask

Each build writes a `.json` beside the parquet naming the assembly, the annotation release, the source file's
sha256 and what was excluded, for docs/PROVENANCE.md.
"""

import gzip
import hashlib
import json
import logging
from collections.abc import Iterator
from pathlib import Path
from typing import Annotated

import polars as pl
import typer

log = logging.getLogger("exon_table")

app = typer.Typer(add_completion=False)


@app.callback()
def main() -> None:
    """The merged RefSeq exon table RM412's exome reading rests on."""
    logging.basicConfig(level=logging.INFO, format="%(message)s")


SOURCES: dict[str, str] = {
    "grch38": (
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/"
        "GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.gff.gz"
    ),
    "grch37": (
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/"
        "GCF_000001405.25_GRCh37.p13/GCF_000001405.25_GRCh37.p13_genomic.gff.gz"
    ),
}
"""NCBI's annotation of each build, under its latest assembly version. NCBI replaces these in place at each
annotation release, so the release name and the file's hash are read from the file, never assumed."""

EXCLUDED_SOURCES = frozenset({"Gnomon"})
"""Annotation sources dropped from the table: Gnomon is NCBI's model predictor, present on GRCh38's current
release and absent from GRCh37's, so keeping it would make the two builds incomparable."""

MT_ACCESSION = "NC_012920"
"""The mitochondrion, which is numbered outside the NC_0000nn run the autosomes and X and Y share."""


def contig_of(accession: str) -> str | None:
    """The contig name for a RefSeq accession, or None for anything off the primary assembly.

    Scaffolds, patches and alt loci are left out: a callset's sites sit on the primary contigs, and an
    unplaced scaffold's exons would be counted against a denominator that never reaches them.
    """
    stem = accession.split(".", 1)[0]
    if stem == MT_ACCESSION:
        return "MT"
    if not stem.startswith("NC_0000") or len(stem) != 9:
        return None
    number = int(stem[7:])
    if number == 23:
        return "X"
    if number == 24:
        return "Y"
    if 1 <= number <= 22:
        return str(number)
    return None


def exons(gff: Path) -> Iterator[tuple[str, int, int]]:
    """Every primary-contig exon of a RefSeq GFF, as (contig, start, end), 0-based half-open.

    Rows whose annotation source is in `EXCLUDED_SOURCES` are skipped; see the module docstring for why.
    """
    with gzip.open(gff, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8 or fields[2] != "exon" or fields[1] in EXCLUDED_SOURCES:
                continue
            contig = contig_of(fields[0])
            if contig is None:
                continue
            yield contig, int(fields[3]) - 1, int(fields[4])


def merge(intervals: dict[str, list[tuple[int, int]]]) -> list[tuple[str, int, int]]:
    """Overlapping and touching intervals joined, per contig, in a stable contig order.

    Touching intervals are joined too (`start <= end`): a base between two exons that abut is in neither gap
    and splitting there would only make the table longer.
    """
    out: list[tuple[str, int, int]] = []
    for contig in sorted(intervals, key=contig_key):
        rows = sorted(intervals[contig])
        start, end = rows[0]
        for next_start, next_end in rows[1:]:
            if next_start <= end:
                end = max(end, next_end)
                continue
            out.append((contig, start, end))
            start, end = next_start, next_end
        out.append((contig, start, end))
    return out


def contig_key(contig: str) -> tuple[int, str]:
    """Autosomes in number order, then X, Y, MT: the order a VCF header usually carries."""
    if contig.isdigit():
        return (0, f"{int(contig):02d}")
    return (1, {"X": "a", "Y": "b", "MT": "c"}[contig])


def annotation_release(gff: Path) -> tuple[str, str]:
    """The assembly and the annotation release a RefSeq GFF names in its own header."""
    assembly, release = "", ""
    with gzip.open(gff, "rt") as handle:
        for line in handle:
            if not line.startswith("#"):
                break
            if line.startswith("#!genome-build-accession"):
                assembly = line.split(":", 1)[1].strip()
            elif line.startswith("#!annotation-source"):
                release = line.split(None, 1)[1].strip()
    return assembly, release


def digest(path: Path) -> str:
    """The file's sha256, read in blocks so a 78 MB download is never held whole."""
    hasher = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            hasher.update(block)
    return hasher.hexdigest()


@app.command()
def build(
    gff: Annotated[Path, typer.Argument(help="an NCBI RefSeq *_genomic.gff.gz")],
    out: Annotated[Path, typer.Argument(help="the parquet to write; a .json is written beside it")],
) -> None:
    """Write the merged exon table of one build, with its provenance sidecar."""
    by_contig: dict[str, list[tuple[int, int]]] = {}
    raw = 0
    for contig, start, end in exons(gff):
        by_contig.setdefault(contig, []).append((start, end))
        raw += 1
    if not by_contig:
        raise typer.BadParameter(f"{gff} holds no exon row on a primary contig")
    rows = merge(by_contig)
    frame = pl.DataFrame(
        {
            "contig": [r[0] for r in rows],
            "start": [r[1] for r in rows],
            "end": [r[2] for r in rows],
        },
        schema={"contig": pl.String, "start": pl.Int32, "end": pl.Int32},
    )
    out.parent.mkdir(parents=True, exist_ok=True)
    frame.write_parquet(out, compression="zstd", compression_level=22)
    assembly, release = annotation_release(gff)
    sidecar = {
        "source": "NCBI RefSeq",
        "assembly": assembly,
        "annotation_release": release,
        "gff_file": gff.name,
        "gff_sha256": digest(gff),
        "excluded_sources": sorted(EXCLUDED_SOURCES),
        "feature": "exon",
        "coordinates": "0-based half-open",
        "contigs": sorted(by_contig, key=contig_key),
        "raw_rows": raw,
        "merged_rows": frame.height,
        "merged_bases": int((frame["end"] - frame["start"]).cast(pl.Int64).sum()),
    }
    out.with_suffix(".json").write_text(json.dumps(sidecar, indent=2) + "\n")
    log.info(
        "%s: %d exon rows -> %d merged intervals over %d bases, %d bytes",
        release or gff.name,
        raw,
        frame.height,
        sidecar["merged_bases"],
        out.stat().st_size,
    )


@app.command()
def fetch(
    build_name: Annotated[str, typer.Argument(help=f"one of {', '.join(SOURCES)}")],
    root: Annotated[Path, typer.Argument(help="where the GFF and the table are written")],
) -> None:
    """Download one build's annotation, then build its table. The download is kept, since it is large."""
    if build_name not in SOURCES:
        raise typer.BadParameter(f"{build_name} is not one of {', '.join(SOURCES)}")
    root.mkdir(parents=True, exist_ok=True)
    gff = root / f"{build_name}.gff.gz"
    if not gff.exists():
        raise typer.BadParameter(
            f"{gff} is missing. Download it first, so this script never fetches silently:\n"
            f"  curl -L -o {gff} {SOURCES[build_name]}"
        )
    build(gff, root / f"exons_{build_name}.parquet")


@app.command()
def selftest(
    gff: Annotated[Path, typer.Argument(help="an NCBI RefSeq *_genomic.gff.gz")],
    contig: Annotated[str, typer.Option(help="the contig to check")] = "22",
) -> None:
    """Check the merge on one contig against a per-base bitmask, with a control that must fail.

    The bitmask shares no code with `merge`: it marks every raw exon's bases in a bytearray and counts them.
    A single exon dropped from it moves nothing, because transcripts cover each other, so the control takes
    out every raw exon under the longest merged interval instead; the count must then fall by exactly that
    interval's length, or the comparison would pass whatever `merge` did.
    """
    raw = [(s, e) for c, s, e in exons(gff) if c == contig]
    if not raw:
        raise typer.BadParameter(f"{gff} holds no exon row on contig {contig}")
    merged = [(s, e) for _, s, e in merge({contig: raw})]

    def covered(rows: list[tuple[int, int]]) -> int:
        length = max(e for _, e in rows)
        mask = bytearray(length)
        for start, end in rows:
            mask[start:end] = b"\x01" * (end - start)
        return sum(mask)

    from_mask = covered(raw)
    from_merge = sum(e - s for s, e in merged)
    gaps_kept = all(merged[i][1] < merged[i + 1][0] for i in range(len(merged) - 1))
    victim = max(merged, key=lambda row: row[1] - row[0])
    without = [(s, e) for s, e in raw if e <= victim[0] or s >= victim[1]]
    control = covered(without)
    wanted = from_merge - (victim[1] - victim[0])

    log.info("contig %s: %d raw exon rows -> %d merged intervals", contig, len(raw), len(merged))
    log.info("  bases, bitmask %d; merge %d; equal %s", from_mask, from_merge, from_mask == from_merge)
    log.info("  merged intervals leave a gap between each pair: %s", gaps_kept)
    log.info("  control, the longest interval's support removed: %d, wanted %d", control, wanted)
    if from_mask != from_merge or not gaps_kept:
        raise typer.Exit(1)
    if control != wanted:
        log.error("  the control did not bite: the check proves nothing")
        raise typer.Exit(1)
    log.info("  selftest: the merge agrees, and the control fails as it must")


if __name__ == "__main__":
    app()
