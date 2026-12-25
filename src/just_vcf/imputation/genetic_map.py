"""The genetic map (R5): distances in centimorgans, the parts of X, and the test chromosomes drawn by length.

A map is read from PLINK `.map` rows (chromosome, id, centimorgans, 1-based position) as the publisher of
Beagle's maps offers them for GRCh38, or from GLIMPSE's layout, under the same checks, and written back in the format each
engine reads. The file states no build: the caller passes a map of the panel's assembly. Nothing here fetches one.

In the publisher's GRCh38 archive X is one series through both pseudo-autosomal regions, under the one name
`X` (looked at on 2026-12-25), so a pseudo-autosomal position is asked for on `X` like any other.
"""

import gzip
import hashlib
import logging
import random
import zipfile
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path, PurePosixPath

import polars as pl

from just_vcf.loaders.text import lines
from just_vcf.schema import CONTIG_RANK, canonical_chrom

try:
    import numpy as np
except ImportError as error:
    raise ImportError(
        "just_vcf.imputation.genetic_map needs numpy, which comes with the `imputation` extra: "
        "`uv add 'just-vcf[imputation]'` or `pip install 'just-vcf[imputation]'`"
    ) from error

logger = logging.getLogger(__name__)

MAP_FORMATS = frozenset({"plink", "glimpse"})
"""`plink`: chromosome, id, cM, position, no header (Beagle). `glimpse`: tab-separated under a header `pos chr cM`."""

AUTOSOMES = tuple(str(number) for number in range(1, 23))

_GZIP_MAGIC = b"\x1f\x8b"
_LAYOUTS = {"plink": ("chrom", "id", "cm", "pos"), "glimpse": ("pos", "chrom", "cm")}


@dataclass(frozen=True, eq=False)
class GeneticMap:
    """Markers per canonical chromosome, positions strictly increasing and distances never decreasing.

    `digest` is the sha256 of the file read; for a folder, of its maps' relative names and digests in name order."""

    markers: dict[str, tuple[np.ndarray, np.ndarray]]
    """Per chromosome: positions (int64) and centimorgans (float64)."""
    digest: str

    @classmethod
    def from_plink(cls, path: Path) -> "GeneticMap":
        """Read a PLINK `.map` file (plain or gzip), a folder of them, or a zip archive holding them.

        The chromosome is read from the rows, never from a file's name. PLINK's numbers are read (`23` is `X`,
        `25` is `XY`, kept as a chromosome of its own). The publisher's archive holds every chromosome twice,
        with and without `chr`: equal copies are one, and copies that differ are refused. Refused too
        (`ValueError`, naming the file and line): a row without four fields, a position or distance that is no
        finite number, a position not above the one before it, a distance below the one before it, a chromosome with
        a single marker (it tells no distance), and no map at all.
        """
        markers: dict[str, tuple[np.ndarray, np.ndarray]] = {}
        digests: list[tuple[str, str]] = []
        for name, data in _members(path):
            digests.append((name, hashlib.sha256(data).hexdigest()))
            for chrom, found in _read(name, data, "plink").items():
                known = markers.setdefault(chrom, found)
                if not all(np.array_equal(a, b) for a, b in zip(known, found, strict=True)):
                    raise ValueError(f"{path.name} holds two different maps of chromosome {chrom}; the second is {name}")
        if not markers:
            raise ValueError(f"{path.name} holds no genetic map (.map)")
        if path.is_dir():
            digest = hashlib.sha256("".join(f"{one}  {name}\n" for name, one in digests).encode()).hexdigest()
        else:
            digest = hashlib.sha256(path.read_bytes()).hexdigest()
        order = sorted(markers, key=lambda chrom: (CONTIG_RANK.get(chrom, len(CONTIG_RANK)), chrom))
        return cls(markers={chrom: markers[chrom] for chrom in order}, digest=digest)

    @classmethod
    def from_glimpse(cls, path: Path) -> "GeneticMap":
        """Read one file (plain or gzip) in GLIMPSE's layout: a header line, then position, chromosome, centimorgans.
        The rows are held to `from_plink`'s rules, and a file whose first line is already a marker is refused."""
        data = path.read_bytes()
        digest = hashlib.sha256(data).hexdigest()
        markers = _read(path.name, gzip.decompress(data) if data.startswith(_GZIP_MAGIC) else data, "glimpse")
        return cls(markers=markers, digest=digest)

    @property
    def chroms(self) -> tuple[str, ...]:
        """The chromosomes the map covers, in canonical order."""
        return tuple(self.markers)

    def cm(self, chrom: str, positions: pl.Series) -> pl.Series:
        """Each position's distance in centimorgans, linear between the markers on either side (Float64).

        A position before the first marker or after the last takes that marker's distance: the map says nothing
        there, so two places beyond one end are 0 apart, which can only make them look closer than they are.
        Null in, null out. An unknown chromosome is refused (`KeyError`)."""
        known, distance = self._of(chrom)
        at = positions.cast(pl.Float64)
        answer = pl.Series(positions.name, np.interp(at.fill_null(0.0).to_numpy(), known, distance), dtype=pl.Float64)
        return pl.select(pl.when(at.is_not_null()).then(answer).alias(positions.name)).to_series()

    def length_cm(self, chrom: str) -> float:
        """Centimorgans from the chromosome's first marker to its last: the span `cm` can tell apart. Some maps
        start above 0 (chr21 and chr22 of the publisher's); what lies before the first marker is not counted."""
        _, distance = self._of(chrom)
        return float(distance[-1] - distance[0])

    def write(self, path: Path, chrom: str, map_format: str, contig_name: str) -> Path:
        """Write one chromosome for an engine, `contig_name` in the chromosome column. Compressed where `path`
        ends in `.gz`. Distances are written so that they read back as the same number."""
        if map_format not in MAP_FORMATS:
            raise ValueError(f"unknown genetic map format {map_format!r}; one of {', '.join(sorted(MAP_FORMATS))}")
        known, distance = self._of(chrom)
        frame = pl.DataFrame({"pos": known, "cM": distance}).with_columns(chr=pl.lit(contig_name), id=pl.lit("."))
        if map_format == "plink":
            text = frame.select("chr", "id", "cM", "pos").write_csv(include_header=False, separator=" ", float_scientific=False)
        else:
            text = frame.select("pos", "chr", "cM").write_csv(separator="\t", float_scientific=False)
        path.write_bytes(gzip.compress(text.encode(), mtime=0) if path.suffix == ".gz" else text.encode())
        return path

    def _of(self, chrom: str) -> tuple[np.ndarray, np.ndarray]:
        if chrom not in self.markers:
            raise KeyError(f"the genetic map has no chromosome {chrom!r}; it covers {', '.join(self.markers)}")
        return self.markers[chrom]


X_PAR_BOUNDS = ((10_001, 2_781_479), (155_701_383, 156_030_895))
"""PAR1 and PAR2 on GRCh38's X, 1-based closed, as NCBI's assembly regions file for GRCh38.p14 gives them (R5).
`karyotype.PAR_BOUNDS` keeps GIAB's, whose PAR2 starts one base later (docs/PROVENANCE.md)."""


def x_region(pos: pl.Expr) -> pl.Expr:
    """`par1`, `non_par` or `par2` for a 1-based position on GRCh38's X, by `X_PAR_BOUNDS`. Null for a null
    position and for one outside both regions' outer ends, in the telomere gaps, where there is no sequence."""
    (par1_start, par1_end), (par2_start, par2_end) = X_PAR_BOUNDS
    return (
        pl.when(pos.is_between(par1_start, par1_end))
        .then(pl.lit("par1"))
        .when(pos.is_between(par2_start, par2_end))
        .then(pl.lit("par2"))
        .when((pos > par1_end) & (pos < par2_start))
        .then(pl.lit("non_par"))
    )


def test_chromosomes(map: GeneticMap, *, seed: int, share: float = 0.25) -> tuple[str, ...]:
    """A seeded random pick of autosomes whose lengths (`length_cm`) add up to `share` of all autosomes' or more, given
    in numeric order (test protocol, section 1). The same map, seed and share always give the same answer.

    A map lacking some autosomes is drawn from as it is, with a warning: the share is then of what it covers."""
    if not 0 < share <= 1:
        raise ValueError(f"share is {share}; it must be above 0 and at most 1")
    lengths = {chrom: map.length_cm(chrom) for chrom in AUTOSOMES if chrom in map.markers}
    if not sum(lengths.values()) > 0:
        raise ValueError("the genetic map covers no length on any autosome")
    if len(lengths) < len(AUTOSOMES):
        logger.warning("the genetic map covers %d of %d autosomes; the share is of those", len(lengths), len(AUTOSOMES))
    # One `random()` per autosome, the one draw Python promises to keep the same in every version. All 22 are
    # drawn for whatever the map covers, so a chromosome's rank does not depend on which others are there.
    draw = random.Random(seed)
    rank = {chrom: draw.random() for chrom in AUTOSOMES}
    chosen: set[str] = set()
    for chrom in sorted(lengths, key=rank.__getitem__):
        # Summed in one order on both sides, so that a share of 1 is reached exactly.
        if sum(length for name, length in lengths.items() if name in chosen) >= share * sum(lengths.values()):
            break
        chosen.add(chrom)
    return tuple(chrom for chrom in lengths if chrom in chosen)


test_chromosomes.__test__ = False  # not a test, whatever its name says to pytest where a test file imports it


def _members(path: Path) -> Iterator[tuple[str, bytes]]:
    """Every map at `path` as its name and bytes, in name order."""
    if path.is_dir():
        found = {one.relative_to(path).as_posix(): one for one in path.rglob("*.map") if one.is_file()}
        for name in sorted(found):
            if not PurePosixPath(name).name.startswith("."):
                yield name, found[name].read_bytes()
    elif zipfile.is_zipfile(path):
        with zipfile.ZipFile(path) as archive:
            for name in sorted(archive.namelist()):
                if name.endswith(".map") and not PurePosixPath(name).name.startswith("."):
                    yield name, archive.read(name)
    else:
        data = path.read_bytes()
        yield path.name, gzip.decompress(data) if data.startswith(_GZIP_MAGIC) else data


def _read(name: str, data: bytes, layout: str) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """One file's markers per canonical chromosome, checked in the file's own order: sorting would hide a fault."""
    names_of_fields = _LAYOUTS[layout]
    rows = (
        lines(data)
        .with_row_index("line_number", offset=1)
        .with_columns(pl.col("line").str.extract_all(r"\S+").alias("fields"))
        .filter(pl.col("fields").list.len() > 0)
    )
    if layout == "glimpse":
        first = rows.head(1)
        _refuse(first.filter(pl.col("fields").list.get(0).cast(pl.Int64, strict=False).is_not_null()), name, "is a marker: the file has no header")
        rows = rows.slice(1)
    if rows.is_empty():
        raise ValueError(f"{name} is empty")
    fault = "does not have the four fields of a PLINK map" if layout == "plink" else "does not have the three fields of a GLIMPSE map"
    _refuse(rows.filter(pl.col("fields").list.len() != len(names_of_fields)), name, fault)
    rows = rows.select("line_number", *(pl.col("fields").list.get(i).alias(field) for i, field in enumerate(names_of_fields))).with_columns(
        pl.col("cm").cast(pl.Float64, strict=False), pl.col("pos").cast(pl.Int64, strict=False)
    )
    _refuse(rows.filter(pl.col("cm").is_null() | ~pl.col("cm").is_finite()), name, "has a distance that is no number")
    _refuse(rows.filter(pl.col("pos").is_null() | (pl.col("pos") < 1)), name, "has no position of 1 or more")
    names = {source: canonical_chrom(source, plink_codes=True) for source in rows["chrom"].unique().sort()}
    markers: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for chrom in sorted(set(names.values())):
        own = rows.filter(pl.col("chrom").is_in([source for source, canonical in names.items() if canonical == chrom]))
        _refuse(own.filter(pl.col("pos").diff() <= 0), name, f"has a position on chromosome {chrom} not above the one before it")
        _refuse(own.filter(pl.col("cm").diff() < 0), name, f"has a distance on chromosome {chrom} below the one before it")
        _refuse(own if own.height == 1 else own.clear(), name, f"is the only marker of chromosome {chrom}, which tells no distance")
        markers[chrom] = (own["pos"].to_numpy(), own["cm"].to_numpy())
    return markers


def _refuse(faulty: pl.DataFrame, name: str, what: str) -> None:
    if faulty.height:
        raise ValueError(f"{name}: line {faulty['line_number'][0]} {what} ({faulty.height} such line(s))")
