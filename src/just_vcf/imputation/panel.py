"""The reference panel (R1, R2): fetched when asked, built into engine-ready files, cut to fewer people, scrambled.

A panel is a folder: per contig a BGZF VCF with its `.tbi` (the one form both Beagle and GLIMPSE2 read), the site
table, the people table, and `panel.json`, by which `open_panel` reopens it and refuses a changed file. Building,
cutting and scrambling are one pass over the source's text (`_write_contig`): genotypes are read, checked, counted and
written as numpy blocks. The source's own counts are never read; every AC and AN is counted from the genotypes kept.

On X outside the pseudo-autosomal regions a man has one copy. Beagle takes no one-copy genotype in a panel, so his
allele is written twice, but in the site table he counts once: `an` there is the number of copies people carry, and the
INFO of the file is the number of alleles written in it. The two differ on those places alone.

Only the names of files, counts and digests go into a log or an exception, never a genotype.
"""

import gzip
import hashlib
import json
import logging
import os
import re
import tempfile
import zlib
from collections import Counter, deque
from collections.abc import Iterable, Iterator, Mapping
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from itertools import chain
from pathlib import Path
from typing import BinaryIO
from urllib.error import HTTPError
from urllib.request import Request, urlopen

import polars as pl
from pydantic import BaseModel, ConfigDict

from just_vcf.assembly import ASSEMBLY_LENGTHS
from just_vcf.bgzf import BgzfWriter
from just_vcf.cache import file_sha256
from just_vcf.imputation.genetic_map import X_PAR_BOUNDS
from just_vcf.imputation.contract import PANEL_PEOPLE, PANEL_SITES, SUPER_POPULATIONS, AlleleKind, Panel, PanelContig
from just_vcf.schema import CONTIG_RANK, canonical_chrom
from just_vcf.tabix import TabixIndexer

try:
    import numpy as np
except ImportError as error:
    raise ImportError(
        "just_vcf.imputation.panel needs numpy, which comes with the `imputation` extra: "
        "`uv add 'just-vcf[imputation]'` or `pip install 'just-vcf[imputation]'`"
    ) from error

log = logging.getLogger(__name__)

ASSEMBLY = "GRCh38"
CONTIGS = (*(str(n) for n in range(1, 23)), "X")
"""The contigs a panel can hold."""

MIN_AC = 2
"""How often the rarer allele must be seen among the people kept (R1)."""
INDEL_BELOW = 50
"""An insertion or deletion of this many bases or more counts as a structural variant, by the usual convention, and is left out.
The panel's paper (Byrska-Bishop et al. 2022, PMC9439720) uses 50 for structural variants and gives no upper bound for its indels."""

PANEL_URL = (
    "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV"
)
MANIFEST = "20220804_manifest.txt"
MANIFEST_SHA256 = "71366add1f73a5a3283b8d89d5253f0b5b6e963032eb4a7e1862c19228c4579d"
"""The publisher's list of files with their MD5s, retrieved 2026-12-25. Pinning it pins every file it lists."""
PEOPLE_FILES = {
    "20130606_g1k_3202_samples_ped_population.txt": (
        "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/20130606_g1k_3202_samples_ped_population.txt",
        "4e164b717433fc9bfc16e29b20e5b4659b4216185b3275322d421fe3d323c132",
    ),
    "1kGP.3202_samples.pedigree_info.txt": (
        "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/1kGP.3202_samples.pedigree_info.txt",
        "0f9cfcbadf85fc10a39af88a969c1ae46c8c8efa15f7d5288ef59be82a7a20f9",
    ),
}
"""The population file and the pedigree file `read_people` joins: address and sha256, retrieved 2026-12-25."""

SITES_FILE, PEOPLE_FILE, PANEL_FILE = "sites.parquet", "people.parquet", "panel.json"
_LAYOUT = 1

_ATTEMPTS = 5
_TIMEOUT_S = 60
_CHUNK = 1 << 20


# --- fetching ---------------------------------------------------------------------------------------


def fetch_contig(chrom: str, folder: Path, *, base_url: str = PANEL_URL, manifest_sha256: str = MANIFEST_SHA256) -> Path:
    """The publisher's phased file for `chrom`, with its index beside it, in `folder` under the publisher's names.

    Each file is checked against the MD5 the publisher's own list gives. It is written as `<name>.part` and renamed once
    it matches; an interrupted fetch goes on where it stopped, in this call or the next. A file already there is
    checked, not fetched. Nothing else in the package calls this.
    """
    chrom = _panel_chrom(chrom)
    folder.mkdir(parents=True, exist_ok=True)
    listing = folder / MANIFEST
    _fetch(f"{base_url}/{MANIFEST}", listing, "sha256", manifest_sha256)
    listed = dict(line.split() for line in listing.read_text().splitlines() if line.strip())
    names = [name for name in listed if re.search(rf"\.chr{chrom}\..*\.vcf\.gz$", name)]
    if len(names) != 1:
        raise ValueError(f"{MANIFEST} lists {len(names)} files for chromosome {chrom}, not one")
    for name in (names[0], f"{names[0]}.tbi"):
        _fetch(f"{base_url}/{name}", folder / name, "md5", listed[name])
    return folder / names[0]


def fetch_people(folder: Path) -> tuple[Path, Path]:
    """The population file and the pedigree file, in `read_people`'s order, checked against the pinned digests."""
    folder.mkdir(parents=True, exist_ok=True)
    for name, (url, sha256) in PEOPLE_FILES.items():
        _fetch(url, folder / name, "sha256", sha256)
    population, pedigree = (folder / name for name in PEOPLE_FILES)
    return population, pedigree


def _fetch(url: str, path: Path, algorithm: str, expected: str) -> None:
    if path.exists():
        if _digest(path, algorithm) != expected:
            raise ValueError(f"{path.name} is there but does not have the {algorithm} it should; move it away to fetch it again")
        return
    part = path.with_name(f"{path.name}.part")
    for attempt in range(1, _ATTEMPTS + 1):
        try:
            whole = _fetch_rest(url, part)
        except HTTPError:
            raise
        except OSError as error:
            log.warning("fetching %s: attempt %d of %d stopped (%s)", path.name, attempt, _ATTEMPTS, type(error).__name__)
            whole = False
        if whole:
            break
    else:
        raise ConnectionError(f"{path.name} did not arrive whole in {_ATTEMPTS} attempts; the next call goes on where this one stopped")
    if _digest(part, algorithm) != expected:
        part.unlink()
        raise ValueError(f"{path.name} as fetched does not have the {algorithm} it should; it was removed")
    os.replace(part, path)


def _fetch_rest(url: str, part: Path) -> bool:
    """Append what `part` lacks. True when the server's stated length is reached."""
    have = part.stat().st_size if part.exists() else 0
    request = Request(url, headers={"Range": f"bytes={have}-"} if have else {})
    try:
        response = urlopen(request, timeout=_TIMEOUT_S)
    except HTTPError as error:
        if error.code == 416 and have:
            return True  # nothing is left to send: the digest decides
        raise
    with response:
        if response.status != 206:
            have = 0  # the server sends the file from its start
        length = response.headers.get("Content-Length")
        with part.open("ab" if have else "wb") as out:
            while chunk := response.read(_CHUNK):
                out.write(chunk)
    return length is None or part.stat().st_size == have + int(length)


def _digest(path: Path, algorithm: str) -> str:
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, algorithm).hexdigest()


# --- people -----------------------------------------------------------------------------------------


def read_people(population_file: Path, pedigree_file: Path) -> pl.DataFrame:
    """The people of the source, `PANEL_PEOPLE`, in the population file's order.

    The two files disagree on some parents and sexes. A parent either of them names is a parent here; where they name
    different ones the pedigree file's stands and the other's family is given the same `family`, so `relatives_of` still
    joins them. The pedigree file's sex stands: it is the one the X file's one-copy genotypes agree with. What
    disagreed is counted in the log and by `people_disagreements`.
    """
    joined = _joined_people(population_file, pedigree_file)
    counts = _disagreements(joined)
    if any(counts.values()):
        log.warning("the population and pedigree files disagree: %s", {name: n for name, n in counts.items() if n})
    people = joined.select(
        "sample",
        "population",
        "super_population",
        "family",
        pl.coalesce("ped_father", "father").alias("father"),
        pl.coalesce("ped_mother", "mother").alias("mother"),
        pl.coalesce("ped_sex", "sex").cast(pl.UInt8).alias("sex"),
    )
    twice = joined.filter(
        (pl.col("father") != pl.col("ped_father")).fill_null(False) | (pl.col("mother") != pl.col("ped_mother")).fill_null(False)
    )
    if twice.height:
        links = _links(people) + [(row["sample"], row[parent]) for row in twice.iter_rows(named=True) for parent in ("father", "mother") if row[parent]]
        groups = _groups(links)
        family = {groups[row["sample"]]: row["family"] or row["sample"] for row in reversed(twice.to_dicts())}
        label = [family.get(groups.get(row["sample"], ""), row["family"]) for row in people.iter_rows(named=True)]
        people = people.with_columns(pl.Series("family", label, dtype=pl.String))
    return people.cast(dict(PANEL_PEOPLE))


def people_disagreements(population_file: Path, pedigree_file: Path) -> dict[str, int]:
    """How many people the two files disagree on, by what: a parent or sex they state differently, a parent only one
    of them names, a person only one of them lists."""
    return _disagreements(_joined_people(population_file, pedigree_file))


def _joined_people(population_file: Path, pedigree_file: Path) -> pl.DataFrame:
    population = _table(
        population_file,
        {
            "SampleID": "sample", "Population": "population", "Superpopulation": "super_population", "FamilyID": "family",
            "FatherID": "father", "MotherID": "mother", "Sex": "sex",
        },
    )
    pedigree = _table(pedigree_file, {"sampleID": "sample", "fatherID": "ped_father", "motherID": "ped_mother", "sex": "ped_sex"})
    order = pl.concat([population["sample"], pedigree["sample"]]).unique(maintain_order=True).to_frame()
    flags = (pl.lit(True).alias("in_population"), pl.lit(True).alias("in_pedigree"))
    return order.join(population.with_columns(flags[0]), on="sample", how="left", maintain_order="left").join(
        pedigree.with_columns(flags[1]), on="sample", how="left", maintain_order="left"
    )


def _table(path: Path, columns: dict[str, str]) -> pl.DataFrame:
    frame = pl.read_csv(path, separator=" ", infer_schema_length=0)
    if missing := [name for name in columns if name not in frame.columns]:
        raise ValueError(f"{path.name} lacks the columns {missing}")
    frame = frame.select(pl.col(source).alias(name) for source, name in columns.items())
    if frame["sample"].null_count() or frame["sample"].n_unique() != frame.height:
        raise ValueError(f"{path.name} does not list each person once")
    return frame.with_columns(pl.when(pl.col(name) != "0").then(pl.col(name)).alias(name) for name in frame.columns if name != "sample")


def _disagreements(joined: pl.DataFrame) -> dict[str, int]:
    both = pl.col("in_population") & pl.col("in_pedigree")
    checks = {"in_one_file_only": ~both.fill_null(False)}
    for name in ("father", "mother", "sex"):
        ours, theirs = pl.col(name), pl.col(f"ped_{name}")
        checks[f"{name}_differs"] = both & ours.is_not_null() & theirs.is_not_null() & (ours != theirs)
        checks[f"{name}_in_one_file_only"] = both & (ours.is_null() != theirs.is_null())
    return joined.select(check.fill_null(False).sum().alias(name) for name, check in checks.items()).row(0, named=True)


def relatives_of(people: pl.DataFrame, samples: Iterable[str]) -> frozenset[str]:
    """Everyone in `people` related to one of `samples`, **the samples themselves included**: joined, over any number of
    steps, by a parent, a child, a shared parent or a shared family id. A parent who is not in the table still joins
    their children. A name the table does not know at all is refused, since nobody could be left out for it."""
    groups = _groups(_links(people))
    wanted = set(samples)
    if unknown := wanted - groups.keys():
        raise ValueError(f"{len(unknown)} of {len(wanted)} people are not in the panel's people table")
    roots = {groups[name] for name in wanted}
    return frozenset(name for name in people["sample"].to_list() if groups[name] in roots)


def _links(people: pl.DataFrame) -> list[tuple[str, str]]:
    links = []
    for sample, family, father, mother in people.select("sample", "family", "father", "mother").iter_rows():
        links.append((sample, sample))
        # A family id can be a person's own name: the tab, which no name holds, keeps the two apart.
        links += [(sample, other) for other in (father, mother, f"family\t{family}" if family else None) if other]
    return links


def _groups(links: list[tuple[str, str]]) -> dict[str, str]:
    """Each name's group: one name standing for everyone it is linked to over any number of links."""
    parent: dict[str, str] = {}

    def root(name: str) -> str:
        parent.setdefault(name, name)
        while parent[name] != name:
            parent[name] = parent[parent[name]]
            name = parent[name]
        return name

    for one, other in links:
        parent[root(one)] = root(other)
    return {name: root(name) for name in list(parent)}


# --- building, cutting, scrambling --------------------------------------------------------------------


def build_panel(
    sources: Mapping[str, Path],
    people: pl.DataFrame,
    folder: Path,
    *,
    name: str,
    release: str,
    exclude: Iterable[str] = (),
    min_ac: int = MIN_AC,
    threads: int = 1,
) -> Panel:
    """Build an engine-ready panel in `folder` from one phased VCF per chromosome (R1), GRCh38.

    `exclude`: people left out, **with everyone related to them** (`relatives_of`). Kept: base changes and insertions or
    deletions below `INDEL_BELOW` bases, one record per alternate, from records whose FILTER is `PASS` or `.` (a file
    filtered before it was written states no verdict: those are counted in the log), whose every genotype among the
    people kept is phased and present, and whose rarer allele is seen `min_ac` times among them. The rest is counted
    by reason, one count per alternate, in `PanelContig.dropped`. Alleles are taken as the source spells them, less
    bases shared at their right end: no reference sequence is read here.
    """
    people = _checked_people(people)
    wanted = {_panel_chrom(chrom): Path(path) for chrom, path in sources.items()}
    if len(wanted) != len(sources):
        raise ValueError("two sources are given for one chromosome")
    excluded = relatives_of(people, exclude)
    made = {"kind": "built", "sources": {chrom: file_sha256(path) for chrom, path in wanted.items()}}
    return _make(wanted, people, folder, name=name, release=release, excluded=excluded, earlier=(), min_ac=min_ac, threads=threads, made=made, seed=None)


def subset_panel(
    panel: Panel,
    folder: Path,
    *,
    exclude: Iterable[str] | None = None,
    keep: Iterable[str] | None = None,
    relatives: bool = True,
    threads: int = 1,
) -> Panel:
    """The panel without some of its people (R2), in a folder of its own: the places are chosen again and every count is
    made again from the people left.

    Give one of `exclude` (those people go, and with `relatives` everyone related to them) and `keep` (exactly those
    people stay; `relatives` changes nothing). `excluded` of the result names everyone left out, here and before.
    """
    if (exclude is None) == (keep is None):
        raise ValueError("give either the people to exclude or the people to keep")
    people = pl.read_parquet(panel.people)
    held = set(people["sample"].to_list())
    named = frozenset(exclude if exclude is not None else keep or ())
    if unknown := named - held:
        raise ValueError(f"{len(unknown)} of {len(named)} people are not in the panel")
    if keep is not None:
        out = frozenset(held - named)
    else:
        out = relatives_of(people, named) if relatives else named
    if not out:
        raise ValueError("nobody would be left out")
    return _remake(panel, people, folder, name=panel.name, excluded=out, min_ac=_min_ac(panel), threads=threads, made={"kind": "subset"}, seed=None)


def scramble_panel(panel: Panel, folder: Path, *, seed: int, threads: int = 1) -> Panel:
    """The control (TP2): at every position the haplotypes' alleles are dealt out again among all the people, so nothing
    is left of who carries what beside what. `ac` and `an` of every place stay; the counts by super-population are those
    of the new genotypes. Records at one position are dealt together, so two alternates never land on one copy that did not hold
    both. On X outside the pseudo-autosomal regions a man's one copy is dealt as one. The same seed gives the same file."""
    made = {"kind": "scrambled", "seed": seed}
    people = pl.read_parquet(panel.people)
    return _remake(panel, people, folder, name=f"{panel.name}-scrambled", excluded=frozenset(), min_ac=0, threads=threads, made=made, seed=seed)


def open_panel(folder: Path) -> Panel:
    """Reopen a panel this module made. Every file is read and compared with its digest in `panel.json`; a missing or
    changed one is refused (about a second per gigabyte on a warm disk)."""
    manifest = _read_manifest(folder)
    if manifest is None:
        raise FileNotFoundError(f"{folder.name} holds no {PANEL_FILE}: it is not a finished panel")
    for name, sha256 in manifest.files.items():
        path = folder / name
        if not path.is_file():
            raise FileNotFoundError(f"the panel's {name} is missing")
        if file_sha256(path) != sha256:
            raise ValueError(f"the panel's {name} is not the file it was built with")
    panel = manifest.panel(folder)
    if manifest.computed_digest() != manifest.digest:
        raise ValueError(f"the panel's {PANEL_FILE} was changed after it was built")
    return panel


class _Contig(BaseModel):
    contig_name: str
    records: int
    dropped: dict[str, int]


class _Manifest(BaseModel):
    """`panel.json`: everything of a `Panel` but where it lies, so the folder can be moved."""

    model_config = ConfigDict(extra="forbid")

    layout: int
    name: str
    release: str
    assembly_label: str
    min_ac: int
    excluded: tuple[str, ...]
    contigs: dict[str, _Contig]
    made: dict[str, object]
    files: dict[str, str]
    digest: str = ""

    def computed_digest(self) -> str:
        return hashlib.sha256(json.dumps(self.model_dump(mode="json", exclude={"digest"}), sort_keys=True).encode()).hexdigest()

    def panel(self, folder: Path) -> Panel:
        contigs = {
            chrom: PanelContig(
                chrom=chrom,
                path=folder / _contig_file(chrom),
                index=folder / f"{_contig_file(chrom)}.tbi",
                sha256=self.files[_contig_file(chrom)],
                contig_name=one.contig_name,
                records=one.records,
                dropped=one.dropped,
            )
            for chrom, one in self.contigs.items()
        }
        return Panel(
            name=self.name, release=self.release, assembly_label=self.assembly_label, folder=folder, sites=folder / SITES_FILE,
            people=folder / PEOPLE_FILE, contigs=contigs, excluded=self.excluded, digest=self.digest,
        )


def _contig_file(chrom: str) -> str:
    return f"chr{chrom}.vcf.gz"


def _read_manifest(folder: Path) -> _Manifest | None:
    path = folder / PANEL_FILE
    if not path.is_file():
        return None
    manifest = _Manifest.model_validate_json(path.read_text())
    if manifest.layout != _LAYOUT:
        raise ValueError(f"the panel has layout {manifest.layout}; this version reads {_LAYOUT}: build it again")
    return manifest


def _min_ac(panel: Panel) -> int:
    """The rule the panel was built with. `Panel` itself does not carry it."""
    manifest = _read_manifest(panel.folder)
    return MIN_AC if manifest is None else manifest.min_ac


def _panel_chrom(name: str) -> str:
    chrom = canonical_chrom(name)
    if chrom not in CONTIGS:
        raise ValueError(f"a panel holds chromosomes 1 to 22 and X, not {name}")
    return chrom


def _checked_people(people: pl.DataFrame) -> pl.DataFrame:
    people = people.select(list(PANEL_PEOPLE)).cast(dict(PANEL_PEOPLE))
    if people["sample"].n_unique() != people.height:
        raise ValueError("the people table does not list each person once")
    return people


def _remake(
    panel: Panel, people: pl.DataFrame, folder: Path, *, name: str, excluded: frozenset[str], min_ac: int, threads: int, made: dict[str, object], seed: int | None
) -> Panel:
    for contig in panel.contigs.values():
        if file_sha256(contig.path) != contig.sha256:
            raise ValueError(f"the panel's file for chromosome {contig.chrom} is not the one it was built with")
    sources = {chrom: contig.path for chrom, contig in panel.contigs.items()}
    made = {**made, "from": panel.digest}
    return _make(
        sources, _checked_people(people), folder, name=name, release=panel.release, excluded=excluded, earlier=panel.excluded, min_ac=min_ac,
        threads=threads, made=made, seed=seed, rule=_min_ac(panel),
    )


def _make(
    sources: Mapping[str, Path],
    people: pl.DataFrame,
    folder: Path,
    *,
    name: str,
    release: str,
    excluded: frozenset[str],
    earlier: tuple[str, ...],
    min_ac: int,
    threads: int,
    made: dict[str, object],
    seed: int | None,
    rule: int | None = None,
) -> Panel:
    """Write every contig, the tables and the manifest beside `folder`, then rename the whole to it. `rule` is the
    `min_ac` to record where it is not the one applied (a scrambled panel drops nothing, and is cut by its source's rule)."""
    if not sources:
        raise ValueError("no source file was given")
    if folder.exists() and any(folder.iterdir()):
        raise FileExistsError(f"{folder.name} is there and not empty")
    folder.parent.mkdir(parents=True, exist_ok=True)
    chroms = sorted(sources, key=CONTIG_RANK.__getitem__)
    headers = {chrom: _read_header(sources[chrom]) for chrom in chroms}
    samples = headers[chroms[0]].samples
    if any(header.samples != samples for header in headers.values()):
        raise ValueError("the sources do not hold the same people in the same order")
    crew = _Crew.of(samples, people, excluded)
    if absent := people.height - len(samples):
        log.warning("%d of the people table's %d people are not in the source files", absent, people.height)

    with tempfile.TemporaryDirectory(dir=folder.parent, prefix=f".{folder.name}-") as scratch:
        work = Path(scratch) / "panel"
        work.mkdir()
        contigs, tables = {}, []
        for chrom in chroms:
            deal = None if seed is None else _Deal(crew, np.random.default_rng([seed, CONTIG_RANK[chrom]]))
            contigs[chrom], sites = _write_contig(sources[chrom], chrom, headers[chrom], work / _contig_file(chrom), crew, min_ac=min_ac, threads=threads, deal=deal)
            tables.append(sites)
        pl.concat(tables).write_parquet(work / SITES_FILE)
        crew.people.write_parquet(work / PEOPLE_FILE)
        manifest = _Manifest(
            layout=_LAYOUT, name=name, release=release, assembly_label=ASSEMBLY, min_ac=min_ac if rule is None else rule,
            excluded=tuple(sorted({*earlier, *excluded})), contigs=contigs, made=made,
            files={path.name: file_sha256(path) for path in sorted(work.iterdir())},
        )
        manifest = manifest.model_copy(update={"digest": manifest.computed_digest()})
        (work / PANEL_FILE).write_text(manifest.model_dump_json(indent=1) + "\n")
        os.replace(work, folder)
    return manifest.panel(folder)


# --- one contig ---------------------------------------------------------------------------------------

_BLOCKS = 16
"""BGZF blocks read at a time: about 1 MB of text, so that a batch's arrays stay in the processor's cache."""
_REF = 0x09307C30
"""`0|0` and a tab, read as one little-endian number: the alleles are its lowest bit and bit 16."""
_ALLELE_BITS = 0x00010001


@dataclass(frozen=True)
class _Header:
    samples: list[str]
    contigs: dict[str, tuple[str, int | None]]
    """By canonical name: the name as written and its stated length."""


@dataclass(frozen=True)
class _Crew:
    """The people kept, in the source's order, as the arrays the pass counts with."""

    people: pl.DataFrame
    total: int
    """People in the source."""
    columns: np.ndarray
    """The kept people's columns of the source."""
    men: np.ndarray
    source_men: np.ndarray
    """The same for every column of the source."""
    groups: tuple[np.ndarray, ...]
    """The kept people of each super-population, by their place among the kept."""

    @classmethod
    def of(cls, samples: list[str], people: pl.DataFrame, excluded: frozenset[str]) -> "_Crew":
        listed = pl.DataFrame({"sample": samples}).join(people, on="sample", how="left", maintain_order="left").select(list(PANEL_PEOPLE))
        if len(set(samples)) != len(samples):
            raise ValueError("a source names one person twice")
        unplaced = listed.filter(~pl.col("super_population").is_in(list(SUPER_POPULATIONS)).fill_null(False)).height
        if unplaced:
            raise ValueError(f"{unplaced} of the source's {len(samples)} people have no known super-population in the people table")
        kept = listed.with_row_index("column").filter(~pl.col("sample").is_in(list(excluded)))
        if kept.is_empty():
            raise ValueError("nobody is left in the panel")
        groups = tuple(np.flatnonzero((kept["super_population"] == group).to_numpy()) for group in SUPER_POPULATIONS)
        return cls(
            people=kept.drop("column"), total=len(samples), columns=kept["column"].to_numpy(),
            men=(kept["sex"] == 1).fill_null(False).to_numpy(), source_men=(listed["sex"] == 1).fill_null(False).to_numpy(), groups=groups,
        )


class _Deal:
    """Deals a place's alleles out among the haplotypes; the records of one position share the deal."""

    def __init__(self, crew: _Crew, random: np.random.Generator) -> None:
        everyone = np.arange(2 * crew.people.height)
        self._second = 2 * np.flatnonzero(crew.men) + 1
        self._copies = {False: everyone, True: np.setdiff1d(everyone, self._second)}
        self._random = random
        self._pos = -1
        self._order = everyone

    def __call__(self, first: np.ndarray, second: np.ndarray, positions: list[int], one_copy: np.ndarray) -> None:
        alleles = np.stack([first, second], axis=2).reshape(len(positions), -1)
        for row, (pos, single) in enumerate(zip(positions, one_copy.tolist(), strict=True)):
            copies = self._copies[single]
            if pos != self._pos:
                self._pos, self._order = pos, self._random.permutation(copies)
            alleles[row, copies] = alleles[row, self._order]
            if single:
                alleles[row, self._second] = alleles[row, self._second - 1]
        first[:], second[:] = alleles[:, 0::2], alleles[:, 1::2]


@dataclass(frozen=True)
class _Row:
    """One alternate of one source record, its alleles judged and its genotypes not yet read."""

    pos: int
    ref: str
    alt: str
    index: int
    alternates: int
    plain: bool
    """The genotype text can be read as a block: one alternate, `GT` alone."""
    genotypes: bytes


def _write_contig(
    source: Path, chrom: str, header: _Header, out: Path, crew: _Crew, *, min_ac: int, threads: int, deal: _Deal | None
) -> tuple[_Contig, pl.DataFrame]:
    """Read `source` once and write its qualifying records to `out` with an index; return the counts and the site table."""
    if chrom == "X" and crew.people["sex"].null_count():
        raise ValueError(f"{crew.people['sex'].null_count()} people have no stated sex, so their copies of X cannot be counted")
    written_name, length = header.contigs.get(chrom, (f"chr{chrom}", None))
    if length is not None and length not in ASSEMBLY_LENGTHS[ASSEMBLY][chrom]:
        raise ValueError(f"the source states another length for chromosome {chrom} than {ASSEMBLY}'s")
    (length,) = ASSEMBLY_LENGTHS[ASSEMBLY][chrom]
    (_, par1_end), (par2_start, _) = X_PAR_BOUNDS
    reader = _Genotypes(crew)
    dropped: Counter[str] = Counter()
    alleles: list[tuple[int, str, str]] = []
    counted: list[np.ndarray] = []
    head = _header_text(written_name, length, crew.people["sample"].to_list())
    seen_pos, last_pos, at_last = 0, 0, set()

    with out.open("wb") as raw, BgzfWriter(raw, threads=threads) as sink:
        sink.write(head)
        for lines in _record_lines(source, threads):
            rows = _judged(lines, chrom, dropped)
            if not rows:
                continue
            positions = np.array([row.pos for row in rows], dtype=np.int64)
            if positions[0] < seen_pos or (np.diff(positions) < 0).any():
                raise ValueError(f"the source's records for chromosome {chrom} are not in order of position")
            seen_pos = int(positions[-1])
            one_copy = (positions > par1_end) & (positions < par2_start) if chrom == "X" else np.zeros(len(rows), dtype=bool)
            first, second, good = reader.read(rows, one_copy, dropped)
            rows, one_copy, first, second = [rows[i] for i in good], one_copy[good], first[good], second[good]
            if deal is not None and rows:
                deal(first, second, [row.pos for row in rows], one_copy)
            ac, an = _counts(first, second, one_copy, crew)
            keep = []
            for i, rarer in enumerate(np.minimum(ac[:, 0], an[:, 0] - ac[:, 0]).tolist()):
                row = rows[i]
                if rarer < min_ac:
                    dropped["rarer_allele_too_few"] += 1
                    continue
                if row.pos != last_pos:
                    last_pos, at_last = row.pos, set()
                if (row.ref, row.alt) in at_last:
                    dropped["same_position_and_alleles"] += 1
                    continue
                at_last.add((row.ref, row.alt))
                keep.append(i)
            if not keep:
                continue
            rows, first, second, ac, an = [rows[i] for i in keep], first[keep], second[keep], ac[keep], an[keep]
            data, sizes = _lines(written_name, rows, first, second)
            sink.write(data)
            alleles += [(row.pos, row.ref, row.alt) for row in rows]
            counted.append(np.concatenate([ac, an, sizes[:, None]], axis=1))
    if not alleles:
        raise ValueError(f"the source for chromosome {chrom} gave no record; left out: {dict(sorted(dropped.items()))}")
    counts = np.concatenate(counted)
    table = _site_table(chrom, alleles, counts)
    ends = len(head) + np.cumsum(counts[:, -1])
    beg = table["pos"].cast(pl.Int64) - 1
    span = {"beg": beg, "end": beg + table["ref"].str.len_bytes().cast(pl.Int64), "u_start": ends - counts[:, -1], "u_end": ends}
    indexer = TabixIndexer()
    indexer.add(pl.DataFrame(span).with_columns(pl.lit(written_name).alias("name")))
    with out.with_name(f"{out.name}.tbi").open("wb") as raw, BgzfWriter(raw, level=6, threads=1) as index:
        index.write(indexer.build(sink.virtual_offset))
    if unstated := dropped.pop(_UNSTATED, 0):
        log.info("chromosome %s: %d records state no filter verdict (`.`); taken as filtered by the publisher", chrom, unstated)
    log.info("chromosome %s: %d records, left out %s", chrom, table.height, dict(sorted(dropped.items())))
    return _Contig(contig_name=written_name, records=table.height, dropped=dict(sorted(dropped.items()))), table


def _site_table(chrom: str, alleles: list[tuple[int, str, str]], counts: np.ndarray) -> pl.DataFrame:
    """`PANEL_SITES` of one contig. `counts`: `ac` and then `an`, each for everybody and by super-population."""
    groups = ["", *(f"_{group}" for group in SUPER_POPULATIONS)]
    columns = {f"{count}{group}": counts[:, i * len(groups) + j] for i, count in enumerate(("ac", "an")) for j, group in enumerate(groups)}
    snv = (pl.col("ref").str.len_bytes() == 1) & (pl.col("alt").str.len_bytes() == 1)
    return (
        pl.DataFrame(alleles, schema={"pos": pl.UInt32, "ref": pl.String, "alt": pl.String}, orient="row")
        .with_columns(pl.lit(chrom).alias("chrom"), pl.when(snv).then(pl.lit(AlleleKind.SNV.value)).otherwise(pl.lit(AlleleKind.INDEL.value)).alias("kind"))
        .with_columns(pl.Series(name, values) for name, values in columns.items())
        .select(list(PANEL_SITES))
        .cast(dict(PANEL_SITES))
    )


_UNSTATED = "."


def _judged(lines: list[bytes], chrom: str, dropped: Counter[str]) -> list[_Row]:
    """The alternates of `lines` whose filter and alleles qualify. What does not is counted."""
    rows = []
    for line in lines:
        fields = line.split(b"\t", 9)
        if len(fields) != 10:
            raise ValueError("a line of the source is no VCF record with genotypes")
        name, pos, _, ref_text, alt_text, _, verdict, _, form, genotypes = fields
        alts = alt_text.decode().upper().split(",")
        if canonical_chrom(name.decode()) != chrom:
            dropped["other_contig"] += len(alts)
            continue
        if verdict not in (b"PASS", b"."):
            dropped["filter_not_passed"] += len(alts)
            continue
        dropped[_UNSTATED] += verdict == b"."
        if form != b"GT" and not form.startswith(b"GT:"):
            dropped["genotype_missing"] += len(alts)
            continue
        source_ref = ref_text.decode().upper()
        for index, source_alt in enumerate(alts, start=1):
            ref, alt, reason = _alleles(source_ref, source_alt)
            if reason is not None:
                dropped[reason] += 1
            else:
                rows.append(_Row(int(pos), ref, alt, index, len(alts), form == b"GT" and len(alts) == 1, genotypes))
    return rows


def _alleles(ref: str, alt: str) -> tuple[str, str, str | None]:
    """The pair without the bases both share at the right end, and why it cannot be in a panel, if so."""
    if alt.startswith("<"):
        return ref, alt, "symbolic_allele"
    if not ref or not alt or ref.strip("ACGT") or alt.strip("ACGT"):
        return ref, alt, "no_sequence_allele"
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    if len(ref) == len(alt) == 1 and ref != alt:
        return ref, alt, None
    if len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        return ref, alt, "alleles_not_shortest"
    if min(len(ref), len(alt)) > 1 or ref[0] != alt[0] or ref == alt:
        return ref, alt, "neither_base_change_nor_indel"
    if abs(len(ref) - len(alt)) >= INDEL_BELOW:
        return ref, alt, "indel_too_long"
    return ref, alt, None


class _Genotypes:
    """Reads genotype text into two arrays of alleles (1: this alternate; 0: anything else), a row per record and a
    column per person kept. Text of the two regular forms is read as a block; any other goes field by field."""

    def __init__(self, crew: _Crew) -> None:
        self._crew = crew
        self._whole = crew.people.height == crew.total
        self._size = 4 * crew.total
        # On X outside the PAR a man's field is one allele and a tab, a woman's three characters and a tab.
        widths = np.where(crew.source_men, 2, 4)
        self._one_copy_size = int(widths.sum())
        self._starts = (np.cumsum(widths) - widths)[crew.columns]

    def read(self, rows: list[_Row], one_copy: np.ndarray, dropped: Counter[str]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """The alleles, and the indexes of the rows that qualify; the others are counted and their alleles are void."""
        shape = (len(rows), self._crew.people.height)
        first, second = np.zeros(shape, dtype=np.uint8), np.zeros(shape, dtype=np.uint8)
        done = np.zeros(len(rows), dtype=bool)
        sizes = np.array([len(row.genotypes) + 1 if row.plain else 0 for row in rows])
        for chosen, size, block in (
            (np.flatnonzero(sizes == self._size), self._size, self._two_copies),
            (np.flatnonzero((sizes == self._one_copy_size) & one_copy & (self._one_copy_size != self._size)), self._one_copy_size, self._mixed),
        ):
            if chosen.size:
                text = np.frombuffer(b"\t".join([rows[i].genotypes for i in chosen]) + b"\t", dtype=np.uint8).reshape(chosen.size, size)
                first[chosen], second[chosen], done[chosen] = block(text)
        good = np.ones(len(rows), dtype=bool)
        for i in np.flatnonzero(~done):
            first[i], second[i], reason = self._field_by_field(rows[i], bool(one_copy[i]))
            if reason is not None:
                dropped[reason] += 1
                good[i] = False
        if one_copy.any() and self._crew.men.any():
            two = good & one_copy & (first[:, self._crew.men] != second[:, self._crew.men]).any(axis=1)
            if two.any():
                dropped["two_alleles_on_one_copy"] += int(two.sum())
                good &= ~two
        return first, second, np.flatnonzero(good)

    def _two_copies(self, text: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        words = text.view("<u4")
        if not self._whole:
            words = words[:, self._crew.columns]
        regular = ((words & ~np.uint32(_ALLELE_BITS)) == _REF).all(axis=1)
        return (words & 1).astype(np.uint8), ((words >> 16) & 1).astype(np.uint8), regular

    def _mixed(self, text: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        men, starts = self._crew.men, self._starts
        first = text[:, starts]
        one, two = starts[men], starts[~men]
        second = first.copy()
        second[:, ~men] = text[:, two + 2]
        regular = (
            ((first & 0xFE) == 0x30).all(axis=1)
            & ((second & 0xFE) == 0x30).all(axis=1)
            & (text[:, one + 1] == 0x09).all(axis=1)
            & (text[:, two + 1] == 0x7C).all(axis=1)
            & (text[:, two + 3] == 0x09).all(axis=1)
        )
        return first & 1, second & 1, regular

    def _field_by_field(self, row: _Row, one_copy: bool) -> tuple[np.ndarray, np.ndarray, str | None]:
        """Each distinct genotype text is read once, so the cost is a sort of the record's fields, not a loop over people."""
        fields = np.array(row.genotypes.split(b"\t"))
        if fields.size != self._crew.total:
            raise ValueError(f"a record of the source has {fields.size} genotypes for {self._crew.total} people")
        texts, which = np.unique(fields[self._crew.columns], return_inverse=True)
        read = [_genotype(text, row.index, row.alternates) for text in texts.tolist()]
        reasons = np.array([one[2] or "" for one in read])[which]
        if one_copy:
            reasons[(reasons == "one_copy_unexpected") & self._crew.men] = ""
        first, second = (np.array([one[side] for one in read], dtype=np.uint8)[which] for side in (0, 1))
        for reason in ("genotype_missing", "genotype_not_phased", "one_copy_unexpected", "more_than_two_copies"):
            if (reasons == reason).any():
                return first, second, reason
        return first, second, None


def _genotype(text: bytes, index: int, alternates: int) -> tuple[int, int, str | None]:
    genotype = text.split(b":", 1)[0]
    alleles = re.split(rb"[|/]", genotype)
    if any(not allele.isdigit() for allele in alleles):
        return 0, 0, "genotype_missing"
    if any(int(allele) > alternates for allele in alleles):
        raise ValueError("a genotype of the source names an allele its record does not have")
    held = [int(int(allele) == index) for allele in alleles]
    if len(held) == 1:
        return held[0], held[0], "one_copy_unexpected"
    if len(held) > 2:
        return 0, 0, "more_than_two_copies"
    return held[0], held[1], "genotype_not_phased" if b"/" in genotype else None


def _counts(first: np.ndarray, second: np.ndarray, one_copy: np.ndarray, crew: _Crew) -> tuple[np.ndarray, np.ndarray]:
    """Copies of the alternate and copies in all, a column for everybody and one per super-population. Summed as whole
    numbers group by group: a matrix product would hand the work to BLAS threads, which wait on a busy machine."""
    ac, an = (np.zeros((len(first), 1 + len(crew.groups)), dtype=np.int64) for _ in range(2))
    copies, once = first + second, np.flatnonzero(one_copy)
    for column, members in enumerate(crew.groups, start=1):
        ac[:, column] = np.take(copies, members, axis=1).sum(axis=1, dtype=np.int64)
        an[:, column] = 2 * members.size
        if once.size:
            men = members[crew.men[members]]
            ac[once, column] -= second[np.ix_(once, men)].sum(axis=1, dtype=np.int64)
            an[once, column] -= men.size
    ac[:, 0], an[:, 0] = ac[:, 1:].sum(axis=1), an[:, 1:].sum(axis=1)
    return ac, an


def _lines(contig_name: str, rows: list[_Row], first: np.ndarray, second: np.ndarray) -> tuple[bytes, np.ndarray]:
    """The records as text, and each one's size. AC and AN are those of the genotypes as written."""
    words = np.full(first.shape, _REF, dtype="<u4")
    words += first
    words += second.astype("<u4") << 16
    text = words.view(np.uint8)
    text[:, -1] = 0x0A
    body, width = text.tobytes(), text.shape[1]
    ac = (first.sum(axis=1, dtype=np.int64) + second.sum(axis=1, dtype=np.int64)).tolist()
    an = 2 * first.shape[1]
    heads = [f"{contig_name}\t{row.pos}\t.\t{row.ref}\t{row.alt}\t.\tPASS\tAC={n};AN={an}\tGT\t".encode() for row, n in zip(rows, ac, strict=True)]
    data = b"".join(chain.from_iterable((head, body[i * width : (i + 1) * width]) for i, head in enumerate(heads)))
    return data, np.array([len(head) + width for head in heads], dtype=np.int64)


def _header_text(contig_name: str, length: int, samples: list[str]) -> bytes:
    return (
        "##fileformat=VCFv4.2\n"
        '##FILTER=<ID=PASS,Description="All filters passed">\n'
        f"##contig=<ID={contig_name},length={length}>\n"
        '##INFO=<ID=AC,Number=A,Type=Integer,Description="Alternate alleles in the genotypes as written">\n'
        '##INFO=<ID=AN,Number=1,Type=Integer,Description="Alleles in the genotypes as written">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Phased genotype">\n'
        + "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *samples])
        + "\n"
    ).encode()


# --- reading the source's text ----------------------------------------------------------------------------


def _read_header(path: Path) -> _Header:
    contigs: dict[str, tuple[str, int | None]] = {}
    for line in chain.from_iterable(_line_batches(path, 1)):
        if line.startswith(b"##contig=<"):
            name = re.search(rb"[<,]ID=([^,>]+)", line)
            length = re.search(rb"[<,]length=(\d+)", line)
            if name:
                contigs[canonical_chrom(name[1].decode())] = (name[1].decode(), int(length[1]) if length else None)
        elif line.startswith(b"#CHROM\t"):
            samples = line.decode().split("\t")[9:]
            if not samples:
                raise ValueError(f"{path.name} holds no people")
            return _Header(samples, contigs)
        elif not line.startswith(b"##"):
            break
    raise ValueError(f"{path.name} is not a VCF with a header (a BCF is not read here: write it as VCF first)")


def _record_lines(path: Path, threads: int) -> Iterator[list[bytes]]:
    for lines in _line_batches(path, threads):
        records = [line for line in lines if line and not line.startswith(b"#")]
        if records:
            yield records


def _line_batches(path: Path, threads: int) -> Iterator[list[bytes]]:
    rest = b""
    with path.open("rb") as handle:
        for chunk in _text(handle, path.name, threads):
            whole, newline, tail = chunk.rpartition(b"\n")
            if newline:
                yield (rest + whole).split(b"\n")
                rest = tail
            else:
                rest += chunk
    if rest:
        yield rest.split(b"\n")


def _text(handle: BinaryIO, name: str, threads: int) -> Iterator[bytes]:
    """The file's text by pieces: BGZF inflated on `threads` threads, plain gzip and plain text as they come. The magic
    bytes decide, never the name."""
    magic = handle.read(16)
    handle.seek(0)
    if magic[:4] == b"\x1f\x8b\x08\x04" and magic[12:16] == b"BC\x02\x00":
        with ThreadPoolExecutor(threads) as pool:
            ahead: deque[Iterator[bytes]] = deque()
            for blocks in _blocks(handle, name):
                ahead.append(pool.map(_inflate, blocks))
                if len(ahead) > 4 * threads:
                    yield b"".join(ahead.popleft())
            while ahead:
                yield b"".join(ahead.popleft())
        return
    if magic[:2] == b"\x1f\x8b":
        handle = gzip.open(handle)
    while chunk := handle.read(8 * _CHUNK):
        yield chunk


def _inflate(block: bytes) -> bytes:
    return zlib.decompress(block, 31)  # 31: a gzip member, its checksum checked


def _blocks(handle: BinaryIO, name: str) -> Iterator[list[bytes]]:
    """Whole BGZF blocks, `_BLOCKS` at a time. Refuses a file that ends inside one or without the closing empty block."""
    blocks: list[bytes] = []
    last = b""
    while head := handle.read(18):
        if len(head) < 18 or head[:4] != b"\x1f\x8b\x08\x04" or head[12:16] != b"BC\x02\x00":
            raise ValueError(f"{name} is damaged: no BGZF block where one must start")
        size = int.from_bytes(head[16:18], "little") + 1
        last = head + handle.read(size - 18)
        if len(last) != size:
            raise ValueError(f"{name} is cut short inside a BGZF block")
        blocks.append(last)
        if len(blocks) == _BLOCKS:
            yield blocks
            blocks = []
    if _inflate(last):
        raise ValueError(f"{name} is cut short: its closing block is missing")
    if blocks:
        yield blocks
