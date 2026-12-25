"""Gate C2 of the imputation extra (RM365): is a join's stated confidence true, on people whose phase is known?

`just_vcf.imputation.phase` states a quality for each join between two phased heterozygous places, read from a
measured table (P3). This script measures that table on some people and checks it on another, per engine, and applies a
decision rule fixed before any run (the constants below; docs/IMPUTATION_GATES.md says it in words). It reads public
data only: three GIAB v4.2.1 people on GRCh38.

1. `prepare` writes each person's genotypes with the phase taken out (`people/<person>/`, the only files about the person `run`
   opens) and, apart from them, the phase each key states (`truth/<person>.parquet`), both read, resolved and
   normalised by just-vcf the same way, so a place is spelled alike on both sides.
2. `run` phases them: per person and engine one main run and its repeats, plus the control on a scrambled panel. A run's
   joins are written once and reused while inputs, settings, engine and the package's own behaviour are the same.
3. `score` compares the joins with the key and applies the rule. Only this step reads `truth/`.
4. `report` writes one page with the decision, then the tables. Counts and rates only.

    uv run python scripts/imputation_phasing_gate.py prepare OUT --truth TRUTH --reference STORE
    uv run python scripts/imputation_phasing_gate.py run OUT --panel PANEL --map MAP --bin BIN --max-parallel 4
    uv run python scripts/imputation_phasing_gate.py score OUT --map MAP
    uv run python scripts/imputation_phasing_gate.py report OUT

The registered plan is the default of every option. Other people, engines or contigs may be asked for: `score` then writes to a
folder of its own, marks the result exploratory, and never offers a quality from it.

TRUTH holds the keys under the names in `PEOPLE`; PANEL is a folder `just_vcf.imputation.panel.build_panel` wrote; MAP is what
`GeneticMap.from_plink` reads; BIN holds `beagle.jar` and GLIMPSE2's static programs; STORE is the refget store holding GRCh38
(`JUST_VCF_REFERENCE_DIR` where it is left out); where several of its collections fit, name one with `--collection`. OUT takes
everything written, halves of the panel included.
"""

import ast
import gzip
import hashlib
import json
import logging
import math
import multiprocessing
import os
import shutil
import time
from collections.abc import Callable, Iterable, Iterator, Sequence
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import contextmanager
from dataclasses import dataclass
from enum import Enum
from functools import lru_cache
from itertools import combinations
from pathlib import Path
from typing import Annotated

import polars as pl
import typer

from just_vcf import load, normalize, resolve_ref
from just_vcf.bgzf import EOF_BLOCK, BgzfWriter
from just_vcf.cache import file_sha256
from just_vcf.callset import absence_support
from just_vcf.imputation.beagle import Beagle
from just_vcf.imputation.contract import JOIN_CALIBRATION, JOINS, SAMPLE, ContigState, Engine, EngineError, FrequencyBand, Panel
from just_vcf.imputation.genetic_map import GeneticMap
from just_vcf.imputation.glimpse import Glimpse2
from just_vcf.imputation.panel import open_panel, panel_manifest, pedigree_of, relatives_of, scramble_panel, subset_panel
from just_vcf.imputation.phase import DISTANCE_BANDS, MAF_BANDS, PHASE_VERSION, SHARE_BANDS, fit_join_calibration, join_cells, panel_label, phase_from_panel
from just_vcf.loading import Loaded
from just_vcf.normalize import NORMALIZE_VERSION
from just_vcf.reference import RESOLVE_VERSION
from just_vcf.schema import SCHEMA_VERSION, VariantClass

log = logging.getLogger("imputation_phasing_gate")
app = typer.Typer(add_completion=False, help=__doc__.split("\n\n")[0])

# --- the decision rule, fixed on 2026-12-25 before any run; changed the same day after an audit, still before any run ---

DECIDING_SILENCE = False
"""Whether a panel place the person's file is silent about is sent as reference in the runs that decide. The other setting is
run on one person with one engine and is exploratory."""
LIMIT_FACTOR = 2.0
"""A level is met while its share of wrong joins, on a person, is at most this many times the share it promises."""
MAX_QUALITY = 30
"""The highest quality stated: one person's joins on one chromosome cannot confirm more."""
LEVELS = (MAX_QUALITY, 25, 20, 15, 10)
"""The qualities that may be stated. A measured one is lowered to the nearest of these, so that it promises less and its group is
large enough to judge; one below the last is not stated."""
BLOCK_CM = 1.0
"""Joins are not independent: the uncertainty is taken over blocks of this many centimorgans."""
MIN_BLOCKS = 20
"""A group whose joins are worth fewer blocks than this (`effective_blocks`) gets no interval, and no verdict but `open`."""
MIN_WRONG = 10
"""Below this many wrong joins in all, how a person's errors cluster is not known, and none of their groups gets an interval."""
CONFIDENCE = 0.95
SAME_PERSON = 0.8
"""Two people's files that agree on this share of the genotypes either of them holds are one person's. Files of two people share under half."""
CONTROL_RANGE = (0.45, 0.55)
"""The share of wrong joins the scrambled panel must give, for every person: a coin toss, else the scoring is at fault."""


class Verdict(str, Enum):
    MET = "met"
    MISSED = "missed"
    OPEN = "open"
    """The interval holds the limit, or there is none. It counts as missed."""


# --- what is measured ---------------------------------------------------------------------------------


@dataclass(frozen=True)
class Assembly:
    """Where REF is read from. A store may hold several GRCh38 collections that fit a file equally; one is then named."""

    store: Path | None = None
    collection: str | None = None


@dataclass(frozen=True)
class Person:
    keys: tuple[tuple[str, str], ...]
    """(name, file) of each phased key. The first one scores, and gives the genotypes; a join on which a second key
    phases both places and answers otherwise is left out."""
    names: tuple[str, ...]
    """Every name a panel may hold the person under."""
    parents: tuple[str, ...] = ()
    """Parents a panel is known to hold: left out with their kin, whatever its people table says of them."""


PEOPLE = {
    "HG001": Person(keys=(("assembly", "HG001.hifi.vcf.gz"),), names=("HG001", "NA12878"), parents=("NA12891", "NA12892")),
    "HG002": Person(keys=(("family", "trio.vcf.gz"), ("assembly", "hifi.vcf.gz")), names=("HG002", "NA24385")),
    "HG005": Person(keys=(("assembly", "HG005.hifi.vcf.gz"),), names=("HG005", "NA24631")),
}
ENGINES = ("glimpse2", "beagle")
CONTIGS = ("22",)
CONTROL_CONTIG = "22"
EXPLORATORY = (("HG002", "glimpse2"),)
"""The runs made with the other silence setting too: reported, never decided on."""
SETTINGS = {False: "stated", True: "silence_as_reference"}
"""What the engine is told about a panel place the person's file does not hold: nothing, or that it is reference."""
REPEATS = 12
SEED = 1
CURVE = (3, 6, 9, 12)

TRUTH = pl.Schema(
    {"key": pl.String, "chrom": pl.String, "pos": pl.UInt32, "ref": pl.String, "alt": pl.String, "first_is_alt": pl.Boolean, "phase_set": pl.String}
)
"""One row per key and heterozygous place with one alternate that the key phases, the phase set named."""
_ALLELE = ["chrom", "pos", "ref", "alt"]

TRUE_IN_CIS = "truth_in_cis"
AUTOSOMES = frozenset(f"chr{n}" for n in range(1, 23))
UNPHASED_FORMAT = "GT:DP:GQ"


# --- prepare ------------------------------------------------------------------------------------------


def without_phase(genotype: str) -> str:
    """A GT with its phase taken out: alleles in ascending order, a missing one last, joined by `/`."""
    alleles = genotype.replace("|", "/").split("/")
    return "/".join(sorted(alleles, key=lambda a: (a == ".", int(a) if a != "." else 0)))


def keyed_genotype(sample: dict[str, str], sets: dict[str, int]) -> str:
    """GT and PS of one record as the key's own copy is written: phased only where the key says so in a named phase set.

    The GIAB keys name a set wherever they phase, as text (`PATMAT` along the chromosome, else a place) where VCF has a number,
    so `sets` numbers them. A set not named is not read as VCF's implicit one: the phase is then taken out."""
    genotype, phase_set = sample.get("GT", "."), sample.get("PS", ".")
    if "|" not in genotype or "/" in genotype or phase_set in (".", ""):
        return f"{without_phase(genotype)}:."
    return f"{genotype}:{sets.setdefault(phase_set, len(sets) + 1)}"


def read_key(path: Path, contigs: Sequence[str], *, genotypes: bool = True) -> tuple[list[str], list[str], list[str]]:
    """One key's contig lines, its passing records with the phase taken out, and the same records with it.

    The first are every autosome's, with depth and genotype quality: only of a whole genome with read evidence does just-vcf take
    silence for reference (`callset.absence_support`), which `silence_as_reference` needs. The second are `contigs` alone."""
    with path.open("rb") as raw:
        raw.seek(max(0, path.stat().st_size - len(EOF_BLOCK)))
        if raw.read() != EOF_BLOCK:
            raise ValueError(f"{path.name} does not end as a BGZF file does: is it still being downloaded?")
    header, unphased, phased = [], [], []
    wanted = {f"chr{contig}" for contig in contigs}
    seen: set[str] = set()
    sets: dict[str, int] = {}
    with gzip.open(path, "rt") as lines:
        for line in lines:
            if line.startswith("#"):
                if line.startswith("##contig="):
                    header.append(line.rstrip("\n"))
                continue
            chrom = line[: line.index("\t")]
            if chrom not in wanted:
                if not genotypes and wanted <= seen:
                    break
                if not genotypes or chrom not in AUTOSOMES:
                    continue
            seen.add(chrom)
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 10:
                raise ValueError(f"{path.name}: a record of {chrom} has {len(fields)} columns; a one-person VCF has 10")
            _, pos, _, ref, alts, _, filters, _, names, values = fields
            if filters not in ("PASS", "."):
                continue
            sample = dict(zip(names.split(":"), values.split(":")))
            place = "\t".join([chrom, pos, ".", ref, alts, ".", "PASS", "."])
            if genotypes:
                unphased.append(f"{place}\t{UNPHASED_FORMAT}\t{without_phase(sample.get('GT', '.'))}:{sample.get('DP') or '.'}:{sample.get('GQ') or '.'}")
            if chrom in wanted:
                phased.append(f"{place}\tGT:PS\t{keyed_genotype(sample, sets)}")
    if not wanted <= seen:
        raise ValueError(f"{path.name} has no records on {', '.join(sorted(wanted - seen))}")
    return header, unphased, phased


def write_vcf(path: Path, header: Sequence[str], records: Sequence[str]) -> Path:
    formats = ['##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">']
    if any("\tGT:PS\t" in record for record in records[:1]):
        formats += ['##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">']
    else:
        formats += ['##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">', '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">']
    columns = "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", SAMPLE])
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(path.name + ".partial")
    with partial.open("wb") as raw:
        writer = BgzfWriter(raw)
        writer.write("\n".join(["##fileformat=VCFv4.2", *header, *formats, columns, *records, ""]).encode())
        writer.close()
    return partial.replace(path)


def read_facet(path: Path, reference: Assembly) -> Loaded:
    """The facet `phase_from_panel` takes: REF read, one alternate a row, insertions and deletions left-aligned."""
    return normalize(resolve_ref(load(path), reference.store, collection=reference.collection), reference.store)


def key_places(facet: Loaded, key: str) -> pl.DataFrame:
    """`TRUTH`: the heterozygous places of one alternate that the key phases. A place with two alternates is split by
    `normalize`, its other copy unknown, and is not one of them."""
    first, second = pl.col("gt").list.get(0, null_on_oob=True), pl.col("gt").list.get(1, null_on_oob=True)
    sets = pl.col("phase_sets")
    one_alternate = (pl.col("gt").list.len() == 2) & (pl.col("alts").list.len() == 1) & (pl.min_horizontal(first, second) == 0) & (pl.max_horizontal(first, second) == 1)
    known = pl.col("phased").list.get(1, null_on_oob=True) & (sets.list.get(0, null_on_oob=True) == sets.list.get(1, null_on_oob=True))
    found = facet.calls.select("chrom", "pos", "ref", "alts", "gt", "phased", "phase_sets", "split_signal").collect()
    places = found.filter((one_alternate & known & first.is_not_null() & second.is_not_null() & pl.col("split_signal").is_null() & pl.col("ref").is_not_null()).fill_null(False)).select(
        pl.lit(key).alias("key"), "chrom", "pos", "ref", pl.col("alts").list.get(0, null_on_oob=True).alias("alt"), (first == 1).alias("first_is_alt"), sets.list.get(0, null_on_oob=True).alias("phase_set")
    )
    # Two records of one allele at one place: which of them the phase belongs to is not known.
    return places.cast(dict(TRUTH)).unique(["key", *_ALLELE], keep="none", maintain_order=True)


def prepare_person(name: str, truth_dir: Path, out: Path, contigs: Sequence[str], reference: Assembly) -> dict[str, int]:
    """Write `people/<name>/`, without phase, `truth/<name>.parquet`, and `prepared/<name>.json`, written last. Returns counts.

    The person's file is read whole once: what its silence means is a property of the genome. The facet kept is that one with
    the rows of `contigs` alone, so that a run reads no more than it phases."""
    counts, truth = {}, []
    record = out / "prepared" / f"{name}.json"
    record.unlink(missing_ok=True)
    for i, (key, file) in enumerate(PEOPLE[name].keys):
        header, unphased, phased = read_key(truth_dir / file, contigs, genotypes=i == 0)
        if i == 0:
            source = write_vcf(out / "prepared" / f"{name}.vcf.gz", header, unphased)
            counts["records"] = len(unphased)
            whole = read_facet(source, reference)
            facet = whole.facets.collect().row(0, named=True)
            counts["silence_reads_as_reference"] = int(absence_support(facet, VariantClass.SNV).reads_reference is True)
            counts["rows_kept"] = write_facet(whole, facet_path(out, name), contigs)
        places = key_places(read_facet(write_vcf(out / "truth" / f"{name}.{key}.vcf.gz", header, phased), reference), key)
        counts[f"places_the_{key}_key_phases"] = places.height
        truth.append(places)
    pl.concat(truth).write_parquet(truth_path(out, name))
    made = {
        "input_sha256": facet_digest(out, name),
        "truth_sha256": file_sha256(truth_path(out, name)),
        "contigs": sorted(contigs),
        "collection": reference.collection,
        "versions": {"schema": SCHEMA_VERSION, "resolve": RESOLVE_VERSION, "normalize": NORMALIZE_VERSION},
        "counts": counts,
    }
    record.write_text(json.dumps(made, indent=1))
    return counts


FRAMES = ("facets", "calls", "blocks", "links")


def write_facet(loaded: Loaded, folder: Path, contigs: Sequence[str]) -> int:
    """`loaded` with the rows of `contigs`, as one parquet file a frame. Returns the calls kept."""
    if folder.exists():
        shutil.rmtree(folder)
    folder.mkdir(parents=True)
    kept = 0
    for name in FRAMES:
        frame = getattr(loaded, name)
        frame = (frame.filter(pl.col("chrom").is_in(list(contigs))) if name in ("calls", "blocks") else frame).collect()
        frame.write_parquet(folder / f"{name}.parquet")
        kept = frame.height if name == "calls" else kept
    return kept


def open_facet(folder: Path) -> Loaded:
    return Loaded(**{name: pl.scan_parquet(folder / f"{name}.parquet") for name in FRAMES})


def facet_path(out: Path, person: str) -> Path:
    return out / "people" / person


def truth_path(out: Path, person: str) -> Path:
    return out / "truth" / f"{person}.parquet"


def facet_digest(out: Path, person: str) -> str:
    return hashlib.sha256("".join(file_sha256(facet_path(out, person) / f"{name}.parquet") for name in FRAMES).encode()).hexdigest()


def prepared(out: Path, person: str, contigs: Iterable[str]) -> dict:
    """What `prepare` recorded of a person, its files checked against it. Refused where they are not those, or lack a contig."""
    path = out / "prepared" / f"{person}.json"
    if not path.exists():
        raise ValueError(f"{person} is not prepared: run `prepare` first")
    made = json.loads(path.read_text())
    if made["input_sha256"] != facet_digest(out, person) or made["truth_sha256"] != file_sha256(truth_path(out, person)):
        raise ValueError(f"the files of {person} are not the ones `prepare` wrote")
    lacking = sorted(set(contigs) - set(made["contigs"]))
    if lacking:
        raise ValueError(f"{person} was prepared without {', '.join(lacking)}")
    return made


def agreement(one: pl.DataFrame, other: pl.DataFrame) -> float:
    """The share of the variant rows either file holds that both hold with the same genotype, order aside."""
    both = one.join(other, on=one.columns, how="inner").height
    return both / max(one.height + other.height - both, 1)


def check_different_people(out: Path, people: Sequence[str]) -> dict[str, float]:
    """Refuse two people who are one: the same key under two names, or files that agree as one person's do. The calibration would
    then be judged on somebody it was fitted on. Returns each pair's agreement."""
    truths = {person: file_sha256(truth_path(out, person)) for person in people}
    genotypes = {
        person: open_facet(facet_path(out, person)).calls.select("chrom", "pos", "ref", pl.col("alts").list.join(","), pl.col("gt").list.sort().cast(pl.List(pl.String)).list.join("/", ignore_nulls=True)).unique().collect()
        for person in people
    }
    found = {}
    for one, other in combinations(sorted(people), 2):
        found[f"{one} {other}"] = agreement(genotypes[one], genotypes[other])
        if truths[one] == truths[other] or found[f"{one} {other}"] >= SAME_PERSON:
            raise ValueError(f"{one} and {other} are one person by their files ({found[f'{one} {other}']:.0%} of their genotypes agree)")
    return found


# --- run ----------------------------------------------------------------------------------------------


@dataclass(frozen=True)
class Planned:
    """One call of `phase_from_panel`: a main run and its repeats, for one person, engine, contig and setting."""

    person: str
    engine: str
    contig: str
    silence: bool
    control: bool = False

    @property
    def folder(self) -> Path:
        return Path("control" if self.control else "runs") / self.person / self.engine / SETTINGS[self.silence] / f"chr{self.contig}"

    def __str__(self) -> str:
        return str(self.folder)


@dataclass(frozen=True)
class Plan:
    """What is run and scored. The default is the registered plan; every other is a departure from it."""

    people: tuple[str, ...] = tuple(PEOPLE)
    engines: tuple[str, ...] = ENGINES
    contigs: tuple[str, ...] = CONTIGS

    def departure(self) -> str | None:
        """What sets this plan apart from the registered one; None for the registered one."""
        registered = Plan()
        parts = [
            f"{what} {', '.join(sorted(mine))} and not {', '.join(sorted(theirs))}"
            for what, mine, theirs in (
                ("people", self.people, registered.people), ("engines", self.engines, registered.engines), ("contigs", self.contigs, registered.contigs)
            )
            if sorted(mine) != sorted(theirs)
        ]
        return "; ".join(parts) or None

    def deciding(self) -> list[Planned]:
        """The controls first: a scoring fault shows there before the long runs are paid for."""
        pairs = [(person, engine) for engine in self.engines for person in self.people]
        return [Planned(p, e, CONTROL_CONTIG, DECIDING_SILENCE, control=True) for p, e in pairs] + [Planned(p, e, c, DECIDING_SILENCE) for c in self.contigs for p, e in pairs]

    def exploratory(self) -> list[Planned]:
        return [Planned(p, e, c, not DECIDING_SILENCE) for c in self.contigs for p, e in EXPLORATORY if p in self.people and e in self.engines]

    def runs(self) -> list[Planned]:
        return [*self.deciding(), *self.exploratory()]


@dataclass(frozen=True)
class Task:
    planned: Planned
    out: Path
    panel: Path
    genetic_map: Path
    programs: Path
    key: dict[str, object]
    threads: int
    memory_gb: float


def make_engine(name: str, programs: Path) -> Engine:
    return Beagle(jar=programs / "beagle.jar") if name == "beagle" else Glimpse2(folder=programs)


PHASING_MODULES = ("beagle", "contract", "engine_io", "genetic_map", "glimpse", "panel", "phase", "runner")


def behaviour_digest(folder: Path | None = None) -> str:
    """Of the package's modules that phase, as they behave: their syntax trees, without documentation strings. Part of a run's key:
    a changed line of code makes a run again, a changed comment does not. `PHASE_VERSION` alone would miss a changed adapter."""
    folder = folder or Path(phase_from_panel.__code__.co_filename).parent
    digest = hashlib.sha256()
    for path in (folder / f"{name}.py" for name in PHASING_MODULES):
        tree = ast.parse(path.read_text())
        for node in ast.walk(tree):
            if isinstance(getattr(node, "body", None), list):
                # Strings standing alone: of a module, a class, a function, or beneath a constant.
                node.body = [one for one in node.body if not (isinstance(one, ast.Expr) and isinstance(one.value, ast.Constant) and isinstance(one.value.value, str))]
        digest.update(f"{path.name}\n{ast.dump(tree)}\n".encode())
    return digest.hexdigest()


def map_digest(path: Path) -> str:
    return file_sha256(path) if path.is_file() else GeneticMap.from_plink(path).digest


def run_key(planned: Planned, *, made: dict, base: Panel, clean: Panel, used: Panel, engine: Engine, maps: str, behaviour: str, threads: int, memory_gb: float) -> dict[str, object]:
    """Everything a run's answer depends on. A finished run is reused only while all of it is the same, and `one_experiment` holds the
    runs of a scoring to each other by it. `made` is the person's record of `prepare`."""
    return {
        "person": planned.person, "contig": planned.contig, "silence_as_reference": planned.silence, "control": planned.control,
        "seed": SEED, "repeats": 0 if planned.control else REPEATS, "threads": threads, "memory_gb": memory_gb,
        "input_sha256": made["input_sha256"], "collection": made["collection"], "versions": made["versions"],
        "phase_version": PHASE_VERSION, "behaviour": behaviour, "map_digest": maps,
        "base_panel": panel_label(base), "base_panel_digest": base.digest, "clean_panel_digest": clean.digest, "panel_digest": used.digest,
        "engine": engine.name, "engine_version": engine.version, "engine_sha256": engine.sha256,
    }


RUN_FILES = ("joins.parquet", "sites.parquet")


def finished(folder: Path, key: dict[str, object]) -> bool:
    """A run made from the same inputs, settings and engine, its files still the ones it wrote."""
    if not (folder / "run.json").exists():
        return False
    record = json.loads((folder / "run.json").read_text())
    return record["key"] == key and record.get("files") == run_files(folder)


def run_files(folder: Path) -> dict[str, str | None]:
    return {name: file_sha256(folder / name) if (folder / name).is_file() else None for name in RUN_FILES}


def complete(folder: Path, record: dict[str, object]) -> None:
    """Write `run.json`, last and at once, with the digests of the run's files: it stands for the whole."""
    partial = folder / "run.partial"
    partial.write_text(json.dumps({**record, "files": run_files(folder)}, indent=1, sort_keys=True))
    partial.replace(folder / "run.json")


@contextmanager
def own_cache(folder: Path) -> Iterator[None]:
    """just-vcf's cache in `folder` for one run, emptied after it. `phase_from_panel` keeps results by `PHASE_VERSION`: in a cache that is
    shared, one made by older code under the same version would come back as this run's."""
    before = os.environ.get("JUST_VCF_CACHE_DIR")
    os.environ["JUST_VCF_CACHE_DIR"] = str(folder)
    try:
        yield
    finally:
        if before is None:
            del os.environ["JUST_VCF_CACHE_DIR"]
        else:
            os.environ["JUST_VCF_CACHE_DIR"] = before
        shutil.rmtree(folder, ignore_errors=True)


def with_sets(sites: pl.DataFrame, calls: pl.LazyFrame) -> pl.DataFrame:
    """`sites` with `phase_set`, the set the phased facet gives each phased place: the joins are checked against it (`check_joins`)."""
    sets = pl.coalesce(pl.col("phase_sets").list.get(0, null_on_oob=True), pl.col("phase_sets").list.get(1, null_on_oob=True))
    named = calls.select(pl.col("pos").alias("_pos"), sets.alias("phase_set")).collect().with_row_index("row").cast({"row": sites.schema["row"]})
    out = sites.join(named, on="row", how="left", maintain_order="left")
    if not (out["pos"] == out["_pos"]).all():
        raise ValueError("the phased facet's rows are not the ones its places name")
    return out.drop("_pos").with_columns(pl.when(pl.col("phased").fill_null(False)).then("phase_set").alias("phase_set"))


def check_joins(joins: pl.DataFrame, sites: pl.DataFrame) -> None:
    """Refuse joins that are not exactly the neighbouring phased places of each set: one left out is an error, or a right join, that nobody counts."""
    pair = ["chrom", "phase_set", "row_a", "row_b"]
    phased = sites.filter(pl.col("phased").fill_null(False)).sort("chrom", "row")
    if phased["phase_set"].null_count():
        raise ValueError(f"{phased['phase_set'].null_count()} phased places are in no phase set")
    over = ["chrom", "phase_set"]
    wanted = phased.select(*over, pl.col("row").shift(1).over(over).alias("row_a"), pl.col("row").alias("row_b")).drop_nulls("row_a")
    lacking = wanted.join(joins, on=pair, how="anti").height
    beyond = joins.join(wanted, on=pair, how="anti").height
    if lacking or beyond or joins.height != wanted.height:
        raise ValueError(f"the joins are not the neighbouring places of their sets: {lacking} are missing and {beyond} join others, of {wanted.height}")


def execute(task: Task) -> tuple[str, str | None]:
    """Do one planned run and write its joins, its places and its record. Returns its name and, where it failed, why."""
    folder = task.out / task.planned.folder
    if folder.exists():
        shutil.rmtree(folder)
    folder.mkdir(parents=True)
    # Halves of the panel are kept here for the next run, so they too are the work of this code alone.
    jobs = task.out / "jobs" / str(task.key["behaviour"])[:16]
    jobs.mkdir(parents=True, exist_ok=True)
    started = time.monotonic()
    try:
        with own_cache(task.out / "cache" / str(task.key["behaviour"])[:16] / task.planned.folder):
            phased = phase_from_panel(
                open_facet(facet_path(task.out, task.planned.person)),
                open_panel(task.panel),
                make_engine(task.planned.engine, task.programs),
                genetic_map=GeneticMap.from_plink(task.genetic_map),
                seed=task.key["seed"],
                repeats=task.key["repeats"],
                contigs=(task.planned.contig,),
                silence_as_reference=task.planned.silence,
                threads=task.threads,
                memory_gb=task.memory_gb,
                folder=jobs,
            )
            sites = with_sets(phased.sites, phased.loaded.calls)
    except EngineError as error:
        return str(task.planned), error.reason.value
    except ValueError as error:
        # What `phase_from_panel` refuses, a facet whose silence says nothing among it: said, and the other runs go on.
        return str(task.planned), f"refused: {error}"
    contigs = [one for one in phased.record.contigs if one.chrom == task.planned.contig]
    if [one.state for one in contigs] != [ContigState.DONE]:
        return str(task.planned), next((one.reason.value for one in contigs if one.reason is not None), "contig_not_done")
    programs = contigs[0].runs
    if len(programs) != 1 + task.key["repeats"]:
        # A join counted over fewer repeats than its neighbours is no measurement of twelve.
        return str(task.planned), f"{len(programs)} of {1 + task.key['repeats']} engine runs gave an answer"
    joins, sites = (frame.filter(pl.col("chrom") == task.planned.contig) for frame in (phased.joins, sites))
    check_joins(joins, sites)
    joins.write_parquet(folder / "joins.parquet")
    sites.write_parquet(folder / "sites.parquet")
    peaks = [one.peak_memory_mb for one in programs if one.peak_memory_mb is not None]
    record = {
        "key": task.key,
        "engine_version": phased.record.engine_version,
        "seconds": round(time.monotonic() - started, 1),
        "program_runs": len(programs),
        "program_seconds": round(sum(one.seconds for one in programs), 1),
        "peak_memory_mb": max(peaks) if peaks else None,
        "sent": contigs[0].sent,
        "returned": contigs[0].returned,
        "window_cm": contigs[0].window_cm,
        "retries": contigs[0].retries,
        "settings": phased.record.settings,
        "warnings": list(phased.record.warnings),
    }
    complete(folder, record)
    return str(task.planned), None


def made_once(folder: Path, make: Callable[[Path], Panel]) -> Path:
    """A derived panel's folder, made if it is not there. The marker beside it is written last, so a stopped one is made again."""
    marker = folder.with_name(folder.name + ".done")
    if not marker.exists():
        if folder.exists():
            shutil.rmtree(folder)
        folder.parent.mkdir(parents=True, exist_ok=True)
        make(folder)
        marker.touch()
    return folder


def panel_people(panel: Panel) -> pl.DataFrame:
    return pl.read_parquet(panel.people)


def check_whole(panel: Panel, contigs: Iterable[str]) -> None:
    """Refuse a panel that lacks records of its source for a person who is not in it, or cannot say: its places are then not
    those of the source, and nobody would see it."""
    stated = panel_manifest(panel.folder).contigs
    lacking = [f"{contig} ({'not known' if stated[contig].lost is None else stated[contig].lost})" for contig in sorted(contigs) if stated[contig].lost != 0]
    if lacking:
        raise ValueError(f"the panel lost records when people were left out of it: {', '.join(lacking)}; build it from its source")


def kin_in_panel(panel: Panel, person: Person) -> frozenset[str]:
    """The people the panel holds who are the person, a parent known to be in one, or kin of either over any number of steps. The whole
    pedigree is asked (`pedigree_of`): somebody it names only as a parent has children in the panel all the same."""
    pedigree = pedigree_of(panel)
    listed = {*pedigree["sample"], *pedigree["father"].drop_nulls(), *pedigree["mother"].drop_nulls()}
    known = sorted(listed & {*person.names, *person.parents})
    return frozenset(relatives_of(pedigree, known)) & frozenset(panel_people(panel)["sample"]) if known else frozenset()


def panel_without(panel: Panel, person: str, contigs: Sequence[str], folder: Path, threads: int) -> Path:
    """The panel a person's runs use: the one given, or, where it holds the person or kin of theirs, one without them.
    Refused where any of them is still in it: a panel that knows the answer measures nothing."""
    kin = kin_in_panel(panel, PEOPLE[person])
    if not kin:
        return panel.folder
    left_out = hashlib.sha256(" ".join(sorted(kin)).encode()).hexdigest()[:8]
    made = made_once(
        folder / f"{panel.digest[:12]}-without-{person}-{left_out}-{'-'.join(sorted(contigs))}",
        lambda to: subset_panel(panel, to, exclude=sorted(kin), relatives=True, contigs=sorted(contigs), threads=threads),
    )
    left = kin & set(panel_people(open_panel(made))["sample"])
    if left:
        raise ValueError(f"the panel made for {person} still holds {len(left)} of the {len(kin)} people to leave out")
    return made


# --- score: joins against the key ---------------------------------------------------------------------


def with_truth(pairs: pl.DataFrame, places: pl.DataFrame, truth: pl.DataFrame, keys: Sequence[str]) -> pl.DataFrame:
    """`pairs` (`row_a`, `row_b`) with `truth_in_cis` and `judged`: `scored`, `key_silent` (the first key does not phase both
    places in one set), or `keys_disagree` (a further key does, and answers otherwise). `both_keys` says whether two keys answered.

    In cis is a statement about two places, so naming either haplotype first changes no answer (P6)."""
    out = pairs
    for i, key in enumerate(keys):
        known = places.join(truth.filter(pl.col("key") == key), on=_ALLELE, how="inner", validate="m:1").select("row", "first_is_alt", "phase_set")
        for end in ("a", "b"):
            named = known.rename({"row": f"row_{end}", "first_is_alt": f"_first_{end}", "phase_set": f"_set_{end}"})
            out = out.join(named, on=f"row_{end}", how="left", validate="m:1", maintain_order="left")
        same_set = (pl.col("_set_a") == pl.col("_set_b")).fill_null(False)
        out = out.with_columns(pl.when(same_set).then(pl.col("_first_a") == pl.col("_first_b")).alias(f"_key{i}")).drop(
            "_first_a", "_first_b", "_set_a", "_set_b"
        )
    others = [pl.col(f"_key{i}") for i in range(1, len(keys))]
    both = pl.any_horizontal([pl.lit(False), *(other.is_not_null() for other in others)]) & pl.col("_key0").is_not_null()
    disagree = pl.any_horizontal([pl.lit(False), *((other != pl.col("_key0")).fill_null(False) for other in others)])
    return out.with_columns(
        pl.col("_key0").alias(TRUE_IN_CIS),
        pl.when(pl.col("_key0").is_null()).then(pl.lit("key_silent")).when(disagree).then(pl.lit("keys_disagree")).otherwise(pl.lit("scored")).alias("judged"),
        both.alias("both_keys"),
    ).drop([f"_key{i}" for i in range(len(keys))])


def phased_places(sites: pl.DataFrame) -> pl.DataFrame:
    places = sites.filter(pl.col("phased").fill_null(False)).select("row", *_ALLELE)
    if places["row"].n_unique() != places.height:
        raise ValueError(f"{places.height - places['row'].n_unique()} rows are phased by more than one alternate; a row has one phase")
    return places


def score_joins(joins: pl.DataFrame, sites: pl.DataFrame, truth: pl.DataFrame, keys: Sequence[str]) -> pl.DataFrame:
    """Each join with the key's answer, and `wrong` where it is scored."""
    places = phased_places(sites)
    ends = pl.concat([joins["row_a"], joins["row_b"]]).unique()
    if not ends.is_in(places["row"].implode()).all():
        raise ValueError("a join names a row that is not a phased place")
    out = with_truth(joins, places, truth, keys)
    return out.with_columns(pl.when(pl.col("judged") == "scored").then(pl.col("in_cis") != pl.col(TRUE_IN_CIS)).alias("wrong"))


def unphased_pairs(joins: pl.DataFrame, sites: pl.DataFrame, truth: pl.DataFrame, keys: Sequence[str]) -> dict[str, int]:
    """Neighbouring heterozygous places that were sent, whose phase the key knows: how many there are, and how many came
    back unjoined, because an end was left unphased or because the two are in different phase sets."""
    hets = sites.filter(pl.col("sent") & (pl.col("phased").fill_null(False) | pl.col("reason").is_not_null())).unique("row", keep="none").sort("chrom", "pos", "row")
    pairs = hets.select(
        pl.col("row").shift(1).over("chrom").alias("row_a"),
        pl.col("row").alias("row_b"),
        (pl.col("phased").fill_null(False) & pl.col("phased").fill_null(False).shift(1).over("chrom")).alias("both_phased"),
    ).drop_nulls("row_a")
    known = with_truth(pairs, hets.select("row", *_ALLELE), truth, keys).filter(pl.col("judged") == "scored")
    # A join may be named from either end: the rows are the facet's canonical order, the pairs here the places'.
    named = pl.concat([joins.select("row_a", "row_b"), joins.select(pl.col("row_b").alias("row_a"), pl.col("row_a").alias("row_b"))])
    missing = known.join(named, on=["row_a", "row_b"], how="anti")
    return {
        "neighbours_the_key_phases": known.height,
        "end_left_unphased": missing.filter(~pl.col("both_phased")).height,
        "in_different_sets": missing.filter(pl.col("both_phased")).height,
    }


def distance_class() -> pl.Expr:
    distance = pl.col("distance")
    return pl.when(distance < 1_000).then(pl.lit("under 1 kb")).when(distance <= 10_000).then(pl.lit("1 to 10 kb")).otherwise(pl.lit("farther"))


def band() -> pl.Expr:
    """`JOINS` holds the frequency of the rarer place of the two, not its counts, so the band is read from it."""
    maf = pl.col("min_maf")
    return (
        pl.when(maf.is_null()).then(None)
        .when(maf >= pl.lit(0.05, pl.Float32)).then(pl.lit(FrequencyBand.COMMON.value))
        .when(maf >= pl.lit(0.01, pl.Float32)).then(pl.lit(FrequencyBand.LOW.value))
        .otherwise(pl.lit(FrequencyBand.RARE.value))
    )


# --- score: intervals, levels and the rule ----------------------------------------------------------------


def incomplete_beta(a: float, b: float, x: float) -> float:
    """The regularised incomplete beta function, by its continued fraction (Abramowitz and Stegun 26.5.8, Lentz's method)."""
    if x <= 0 or x >= 1:
        return float(x >= 1)
    if x > (a + 1) / (a + b + 2):
        return 1 - incomplete_beta(b, a, 1 - x)
    front = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log1p(-x)) / a
    c, d = 1.0, 1 / (1 - (a + b) * x / (a + 1))
    total = d
    for m in range(1, 1000):
        for term in (m * (b - m) * x / ((a + 2 * m - 1) * (a + 2 * m)), -(a + m) * (a + b + m) * x / ((a + 2 * m) * (a + 2 * m + 1))):
            d = 1 / ((1 + term * d) or 1e-300)
            c = (1 + term / c) or 1e-300
            total *= c * d
        if abs(c * d - 1) < 1e-13:
            break
    return front * total


def rising_root(rising: Callable[[float], float], wanted: float, low: float, high: float) -> float:
    """Where a rising function reaches `wanted`."""
    for _ in range(60):
        middle = (low + high) / 2
        low, high = (middle, high) if rising(middle) < wanted else (low, middle)
    return high


@lru_cache(maxsize=4096)
def t_quantile(degrees: float) -> float:
    """Student's t at the two-sided `CONFIDENCE`."""
    return rising_root(lambda t: 1 - incomplete_beta(degrees / 2, 0.5, degrees / (degrees + t * t)), CONFIDENCE, 0.0, 1e4)


@dataclass(frozen=True)
class Blocks:
    """Joins and wrong joins of one group, block by block."""

    joins: tuple[int, ...]
    wrong: tuple[int, ...]

    @property
    def share(self) -> float:
        return sum(self.wrong) / sum(self.joins)

    @property
    def effective(self) -> float:
        """How many blocks of equal size the group is worth: 19 blocks of one join beside one of 2,000 are worth one."""
        return sum(self.joins) ** 2 / sum(n * n for n in self.joins)

    def design_effect(self) -> float | None:
        """How many joins are worth one independent one: the variance between blocks over that of independent joins. None where
        it cannot be seen: one block, or a share of 0 or 1."""
        share, count, total = self.share, len(self.joins), sum(self.joins)
        if count < 2 or not 0 < share < 1:
            return None
        between = sum((w - share * n) ** 2 for n, w in zip(self.joins, self.wrong, strict=True))
        return count / (count - 1) * between / (total * share * (1 - share))


@dataclass(frozen=True)
class Clustering:
    """How a person's wrong joins gather, read from all of their joins."""

    design_effect: float
    largest: int
    """The most wrong joins of any one block."""


def interval(group: Blocks, clustering: Clustering | None) -> tuple[float, float] | None:
    """The 95% interval of a group's share of wrong joins, or None where its blocks cannot carry one.

    Clopper and Pearson's exact interval for the number of independent joins the group is worth (Korn and Graubard's form for
    clustered samples): its joins over the design effect, times the square of the normal quantile over Student's t for the
    effective blocks. The design effect is the largest of the group's own, `clustering`, and 1. `clustering` is that of all the person's joins:
    a group with few errors cannot show how they gather, and is never taken for independent joins. A group with none shows nothing at all,
    and its design effect is at least the most wrong joins the person has in any one block: as if one failure took that many joins with it.
    And as an error seen never makes a group look better than none, no upper end is below the one the group would have without its errors. Where
    the clustering is not known (`person_clustering`), or the group is worth fewer than `MIN_BLOCKS` blocks, there is no interval.

    Coverage, by simulation (2026-12-25, 400 draws a cell, `tests/test_imputation_phasing_gate.py` repeats a part): people whose blocks hold unequal
    numbers of joins, about 300 on average, and whose error rate is drawn for each block from a gamma distribution. The share of draws in which the upper end fell at or
    below a true rate of exactly the limit, so that a level breaking the rule would be called met (2.5% is what 95% promises):

    | blocks (worth) | shape, spread of a block's rate | Q30 | Q25 | Q20 | Q15 | Q10 |
    |---|---|---|---|---|---|---|
    | 40 (27) | 3, 0.6 of the mean | 0.0% | 0.5% | 1.8% | 2.2% | 3.5% |
    | 40 (27) | 1, 1.0 | 0.0% | 0.5% | 2.8% | 3.0% | 3.5% |
    | 40 (27) | 0.3, 1.8 | 0.0% | 1.5% | 3.8% | 10.1% | 7.8% |
    | 70 (47) | 3, 0.6 | 0.0% | 0.0% | 1.5% | 2.0% | 4.0% |
    | 70 (47) | 1, 1.0 | 0.0% | 0.0% | 1.2% | 0.8% | 3.0% |
    | 70 (47) | 0.3, 1.8 | 0.0% | 1.8% | 3.8% | 3.8% | 3.0% |

    So it holds, or errs on the strict side, for the high levels and for draws with no error, and is too narrow for low levels whose errors sit
    in few blocks (`design effect` is itself underestimated there). With 24 blocks (worth 16) no interval is given; at 10 the misses reached 10%.

    **What it cannot see.** It rests on one assumption: joins no repeat disputes do not fail in larger clusters than the person's joins do
    overall. Where that is false a group without an error may pass. The failure an audit built (1,200 draws): equal blocks of 110 undisputed joins that fall together in 1%
    of the blocks, five times what Q30 allows, beside disputed joins that are always wrong. Q30 is then called met

    | blocks | disputed wrong joins in a block | on one person | on three, as the rule asks |
    |---|---|---|---|
    | 20 | 1 | 82% | 56% |
    | 60 | 1 | 53% | 15% |
    | 20 or 60 | 10 | 0% | 0% |

    No interval mends this: in the draws that pass nothing had failed. A gate on more chromosomes would see more blocks.
    """
    if clustering is None or group.effective < MIN_BLOCKS:
        return None
    normal = t_quantile(1e7)
    joins = sum(group.joins) / max(group.design_effect() or 1.0, clustering.design_effect, 1.0) * (normal / t_quantile(round(group.effective - 1, 1))) ** 2
    spared = sum(group.joins) / max(clustering.design_effect, clustering.largest, 1.0) * (normal / t_quantile(round(group.effective - 1, 1))) ** 2
    wrong, tail = group.share * joins, (1 - CONFIDENCE) / 2
    low = 0.0 if wrong == 0 else rising_root(lambda p: incomplete_beta(wrong, joins - wrong + 1, p), tail, 0.0, 1.0)
    high = 1.0 if wrong == joins else rising_root(lambda p: incomplete_beta(wrong + 1, joins - wrong, p), 1 - tail, 0.0, 1.0)
    return low, max(high, 1 - tail ** (1 / spared))


def person_clustering(whole: Blocks) -> Clustering | None:
    """How a person's errors gather, where they have enough errors and blocks to show it."""
    effect = whole.design_effect()
    return Clustering(effect, max(whole.wrong)) if effect is not None and sum(whole.wrong) >= MIN_WRONG and whole.effective >= MIN_BLOCKS else None


def in_blocks(joins: pl.DataFrame, by: Sequence[str]) -> dict[tuple, Blocks]:
    """The joins of each group, in blocks (`person`, `chrom`, `block`)."""
    counted = joins.group_by([*dict.fromkeys([*by, "person", "chrom", "block"])]).agg(pl.len().alias("_n"), pl.col("wrong").sum().alias("_w")).sort("person", "chrom", "block")
    return {key: Blocks(tuple(part["_n"]), tuple(part["_w"])) for key, part in counted.partition_by(list(by), as_dict=True, maintain_order=True).items()}


def with_interval(joins: pl.DataFrame, by: Sequence[str]) -> pl.DataFrame:
    """Per group: joins, wrong ones, their share and its interval over blocks, null where there is none. `joins` holds all of
    the people's scored joins, for how they cluster is read from it; a group of several people takes the largest of theirs."""
    whole = [name for name in ("engine", "setting", "person") if name in joins.columns]
    clustering = {key: person_clustering(blocks) for key, blocks in in_blocks(joins, whole).items()}
    members = joins.select(list(dict.fromkeys([*by, *whole]))).unique()
    rows = []
    for key, group in in_blocks(joins, by).items():
        same = pl.all_horizontal([pl.col(name).eq_missing(pl.lit(value, dtype=joins.schema[name])) for name, value in zip(by, key, strict=True)])
        theirs = [clustering[row] for row in members.filter(same).select(whole).unique().rows()]
        found = interval(group, None if None in theirs else Clustering(max(one.design_effect for one in theirs), max(one.largest for one in theirs)))
        rows.append({
            **dict(zip(by, key, strict=True)), "joins": sum(group.joins), "wrong": sum(group.wrong), "effective_blocks": group.effective,
            "share": group.share, "low": found and found[0], "high": found and found[1],
        })
    schema = {name: joins.schema[name] for name in by} | {"joins": pl.UInt32, "wrong": pl.UInt32, "effective_blocks": pl.Float64, "share": pl.Float64, "low": pl.Float64, "high": pl.Float64}
    return pl.DataFrame(rows, schema=schema).sort(list(by), nulls_last=True)


def separation(joins: pl.DataFrame) -> pl.DataFrame:
    """Per engine, setting and person: does the rank tell right from wrong? `separation` is the chance that a wrong join was disputed by a larger
    share of the repeats than a right one, ties counted half; 0.5 says the rank tells nothing. `low` is the lower end of its 95%
    interval, blocks left out one at a time. Null where it cannot be known: no wrong join, no right one, or too few blocks."""
    rows = []
    for (engine, setting, person), part in sorted(joins.filter(pl.col("repeats") > 0).partition_by("engine", "setting", "person", as_dict=True).items()):
        counted = part.group_by("chrom", "block", (1 - pl.col("agree") / pl.col("repeats")).alias("disputed")).agg(pl.col("wrong").sum().alias("w"), (~pl.col("wrong")).sum().alias("r"))
        shares = {share: i for i, share in enumerate(sorted(set(counted["disputed"])))}
        blocks: dict[tuple, tuple[list[int], list[int]]] = {}
        for chrom, block, share, w, right in counted.iter_rows():
            held = blocks.setdefault((chrom, block), ([0] * len(shares), [0] * len(shares)))
            held[0][shares[share]] += w
            held[1][shares[share]] += right
        wrong, rights = ([sum(one[i][j] for one in blocks.values()) for j in range(len(shares))] for i in (0, 1))
        found = chance_above(wrong, rights)
        left_out = [chance_above([a - b for a, b in zip(wrong, one[0])], [a - b for a, b in zip(rights, one[1])]) for one in blocks.values()]
        effective = in_blocks(part, ["person"])[(person,)].effective
        low = None
        if found is not None and None not in left_out and effective >= MIN_BLOCKS:
            count = len(left_out)
            mean = sum(left_out) / count
            low = found - t_quantile(round(effective - 1, 1)) * math.sqrt((count - 1) / count * sum((one - mean) ** 2 for one in left_out))
        rows.append({"engine": engine, "setting": setting, "person": person, "joins": part.height, "wrong": sum(wrong), "separation": found, "low": low})
    return pl.DataFrame(rows, schema={"engine": pl.String, "setting": pl.String, "person": pl.String, "joins": pl.UInt32, "wrong": pl.UInt32, "separation": pl.Float64, "low": pl.Float64})


def chance_above(wrong: Sequence[int], right: Sequence[int]) -> float | None:
    """The chance that a wrong join's rank is above a right one's, ties half, from the counts at each rank in rising order."""
    if not sum(wrong) or not sum(right):
        return None
    below = total = 0.0
    for w, one in zip(wrong, right, strict=True):
        total += w * (below + one / 2)
        below += one
    return total / (sum(wrong) * sum(right))


# --- score: the calibration that would ship -----------------------------------------------------------------


def lowered(quality: int | None) -> int | None:
    """The nearest of `LEVELS` at or below a measured quality."""
    return None if quality is None else next((level for level in LEVELS if level <= quality), None)


def cells() -> pl.DataFrame:
    """Every cell a calibration can tell apart, as one join in it: `phase`'s bands of distance, frequency and agreement."""
    whole = 100
    return pl.DataFrame(
        [
            {"min_agree_share": share, "max_distance": distance, "min_maf": maf, "distance": distance, "repeats": whole, "agree": round(share * whole)}
            for distance in DISTANCE_BANDS for maf in MAF_BANDS for share in SHARE_BANDS
        ],
        schema={name: JOIN_CALIBRATION[name] for name in ("min_agree_share", "max_distance", "min_maf")} | {name: JOINS[name] for name in ("distance", "repeats", "agree")},
    )


Fit = Callable[..., pl.DataFrame]


def fold_levels(joins: pl.DataFrame, fit: Fit = fit_join_calibration) -> dict[str, list[int | None]]:
    """For each person, the level of every cell in the table fitted on all the others."""
    people = sorted(joins["person"].unique())
    if len(people) < 2:
        raise ValueError("the rotation needs at least two people")
    grid = cells()
    return {
        person: [lowered(quality) for quality in join_cells(grid, fit(joins.filter(pl.col("person") != person).select(*JOINS.names(), (~pl.col("wrong")).alias("right")), repeats=REPEATS))["quality"]]
        for person in people
    }


def shipped_levels(folds: dict[str, list[int | None]]) -> list[int | None]:
    """The level of every cell in the table that would ship: the lowest any fold states, none where one states none.

    So no cell is given more than the people other than any one of them support, and what a person's own joins can do is lower it.
    The table never changes again: what is judged is this table's groups, and what is offered is these groups."""
    return [None if None in levels else min(levels) for levels in zip(*folds.values(), strict=True)]


def calibration_table(levels: Sequence[int | None], joins: pl.DataFrame, protocol: dict[str, object]) -> pl.DataFrame:
    """`JOIN_CALIBRATION` with one row a cell, `levels` in it, and everybody's joins counted. `protocol` fills the columns that say what
    a run must have been made with to be given a quality from it."""
    table = cells().select("min_agree_share", "max_distance", "min_maf").with_columns(pl.Series("quality", levels, dtype=JOIN_CALIBRATION["quality"]))
    held = joins.select(join_cells(joins, as_calibration(table))["cell"], "wrong").drop_nulls("cell").group_by("cell").agg(pl.len().alias("joins"), pl.col("wrong").sum())
    counted = table.with_row_index("cell").join(held, on="cell", how="left", maintain_order="left").with_columns(pl.col("joins", "wrong").fill_null(0)).drop("cell")
    return as_calibration(counted, protocol)


def as_calibration(table: pl.DataFrame, protocol: dict[str, object] | None = None) -> pl.DataFrame:
    """`table` with every column of `JOIN_CALIBRATION`: those of `protocol` filled, the others it lacks null."""
    given = protocol or {}
    unknown = sorted(set(given) - set(JOIN_CALIBRATION.names()))
    if unknown:
        raise ValueError(f"a calibration has no {', '.join(unknown)}")
    return table.with_columns([pl.lit(given.get(name), dtype=dtype).alias(name) for name, dtype in JOIN_CALIBRATION.items() if name not in table.columns]).select(JOIN_CALIBRATION.names()).cast(dict(JOIN_CALIBRATION))


def verdicts(joins: pl.DataFrame, level: str) -> pl.DataFrame:
    """One row per person and level of the column `level`, with the verdict of the rule on the person's joins it holds. `joins` holds
    every scored join of each person, those without a level too: how their errors cluster is read from all."""
    promised = 10 ** (-pl.col("level").cast(pl.Float64) / 10)
    groups = with_interval(joins.with_columns(pl.col(level).alias("level")), ["person", "level"]).filter(pl.col("level").is_not_null())
    return groups.with_columns(promised.alias("promised"), (LIMIT_FACTOR * promised).alias("limit")).with_columns(
        pl.when(pl.col("high") <= pl.col("limit")).then(pl.lit(Verdict.MET.value))
        .when(pl.col("low") > pl.col("limit")).then(pl.lit(Verdict.MISSED.value))
        .otherwise(pl.lit(Verdict.OPEN.value))
        .alias("verdict")
    )


def offered_levels(joins: pl.DataFrame, shipped: pl.DataFrame, rotation: pl.DataFrame, people: Sequence[str]) -> pl.DataFrame:
    """Each level of the shipped table and whether it is offered: on every person, both must be met.

    - `shipped`: the person's joins at that level, which are the joins the level is stated for;
    - `rotation`: every level the table fitted on the others gave those same joins, over all the person's joins at that level. Here nothing of the person chose the
      groups. A person's joins may lower a cell of the shipped table, and so take their own errors out of a level: this is where that shows."""
    rows = []
    judged = {name: {(row["person"], row["level"]): row["verdict"] for row in table.iter_rows(named=True)} for name, table in (("shipped", shipped), ("rotation", rotation))}
    for level in sorted(joins["level"].drop_nulls().unique(), reverse=True):
        part = joins.filter(pl.col("level") == level)
        faults = []
        for person in people:
            verdict = judged["shipped"].get((person, level))
            if verdict != Verdict.MET.value:
                faults.append(f"{verdict or 'no joins'} on {person}")
            for before in sorted(part.filter(pl.col("person") == person)["rotated"].unique(), reverse=True):
                if (verdict := judged["rotation"][person, before]) != Verdict.MET.value:
                    faults.append(f"Q{before} fitted without {person} is {verdict} on them")
        rows.append({"level": level, "joins": part.height, "offered": not faults, "why_not": "; ".join(faults) or None})
    return pl.DataFrame(rows, schema={"level": pl.UInt16, "joins": pl.UInt32, "offered": pl.Boolean, "why_not": pl.String})


def decide(departure: str | None, missing: Sequence[str], control: pl.DataFrame, rank: pl.DataFrame, offered: pl.DataFrame, people: Sequence[str]) -> tuple[str, str]:
    """The decision for one engine, and the line of the rule that gave it. The lines are read in order."""
    if departure is not None:
        return "exploratory", f"line 0: not the registered plan ({departure})"
    if missing:
        return "not decided", f"line 1: {len(missing)} planned runs are missing"
    low, high = CONTROL_RANGE
    fair = {row["person"] for row in control.iter_rows(named=True) if low <= row["share"] <= high and row["effective_blocks"] >= MIN_BLOCKS}
    outside = [person for person in people if person not in fair]
    if outside:
        return "not offered", f"line 2: the scrambled control is not between {low:.0%} and {high:.0%} wrong, over enough blocks, on {', '.join(outside)}"
    telling = {row["person"] for row in rank.iter_rows(named=True) if row["low"] is not None and row["low"] > 0.5}
    blind = [person for person in people if person not in telling]
    if blind:
        return "not offered", f"line 3: the rank does not separate right joins from wrong ones, or that cannot be known, on {', '.join(blind)}"
    kept = offered.filter(pl.col("offered"))
    if kept.is_empty():
        return "not offered", f"line 4: none of the {offered.height} levels the calibration states is met on every person"
    return "offered", f"line 5: {kept.height} of {offered.height} levels are met on every person"


# --- score: reported only, never used for the decision ------------------------------------------------------


def rank_table(joins: pl.DataFrame) -> pl.DataFrame:
    """The share wrong by how many repeats disputed the join."""
    disputes = pl.col("repeats") - pl.col("agree")
    label = pl.when(pl.col("repeats") == 0).then(pl.lit("no repeat phased both")).when(disputes <= 2).then(disputes.cast(pl.String)).when(disputes <= 5).then(pl.lit("3 to 5")).otherwise(pl.lit("6 or more"))
    return with_interval(joins.with_columns(label.alias("disputed_by")), ["engine", "setting", "disputed_by"])


def error_shapes(joins: pl.DataFrame) -> pl.DataFrame:
    """Wrong joins by what they do to the phase after them. Two in a row turn it over and back, so one place sits on the wrong
    copy and its neighbours are right: `misplaced_places`. One alone turns over all that follows: `lasting_switches`. A run of wrong joins is read as pairs,
    an odd one left over. `beside_an_unscored_join`: the lasting ones at the end of a run whose next join the key does not judge, so that the
    second of a pair may be hidden. `joins` holds every join, judged or not."""
    pair = ["engine", "setting", "person"]
    contig = [*pair, "chrom", "phase_set"]
    wrong = pl.col("wrong").fill_null(False)
    follows = (pl.col("row_a") == pl.col("row_b").shift(1).over(contig)).fill_null(False)
    ordered = joins.sort(*contig, "row_b").with_columns(wrong.alias("_wrong"), (follows & (wrong == wrong.shift(1).over(contig)).fill_null(False)).alias("_goes_on"), follows.alias("_follows"))
    unscored = pl.col("wrong").is_null()
    before = (unscored.shift(1).over(contig) & pl.col("_follows")).fill_null(False)
    after = (unscored.shift(-1).over(contig) & pl.col("_follows").shift(-1).over(contig)).fill_null(False)
    ordered = ordered.with_columns((~pl.col("_goes_on")).cum_sum().alias("_run"), (before | after).alias("_beside"))
    runs = ordered.filter("_wrong").group_by(*pair, "_run").agg(pl.len().alias("_n"), pl.col("_beside").any())
    odd = pl.col("_n") % 2
    return runs.group_by(pair).agg(
        pl.col("_n").sum().alias("wrong"), (pl.col("_n") // 2).sum().alias("misplaced_places"), odd.sum().alias("lasting_switches"),
        (odd * pl.col("_beside").cast(pl.UInt32)).sum().alias("beside_an_unscored_join"),
    ).sort(pair)


def with_kind(joins: pl.DataFrame, sites: pl.DataFrame) -> pl.DataFrame:
    """`joins` with `kind`, whether either place is an insertion or deletion, and `rarest`, whether the rarer allele of either is seen
    in under 0.1% of the panel."""
    longer = ((pl.col("ref").str.len_chars() != 1) | (pl.col("alt").str.len_chars() != 1)).alias("_indel")
    places = phased_places(sites).select("row", longer)
    for end in ("a", "b"):
        joins = joins.join(places.rename({"row": f"row_{end}", "_indel": f"_indel_{end}"}), on=f"row_{end}", how="left", maintain_order="left")
    return joins.with_columns(
        pl.when(pl.col("_indel_a") | pl.col("_indel_b")).then(pl.lit("with an insertion or deletion")).otherwise(pl.lit("two base changes")).alias("kind"),
        pl.when(pl.col("min_maf") < pl.lit(0.001, pl.Float32)).then(pl.lit("under 0.1%")).when(pl.col("min_maf").is_not_null()).then(pl.lit("0.1% or more")).alias("rarest"),
    ).drop("_indel_a", "_indel_b")


def majority_table(joins: pl.DataFrame) -> pl.DataFrame:
    """Errors of the main run against those of the repeats' majority. A tie, or no repeat, keeps the main run's answer."""
    turned = pl.col("agree") * 2 < pl.col("repeats")
    return joins.group_by("engine", "setting", "person").agg(
        pl.len().alias("joins"),
        pl.col("wrong").sum().alias("main_run_wrong"),
        (pl.col("wrong") != turned).sum().alias("majority_wrong"),
        turned.sum().alias("majority_contradicts"),
        (turned & pl.col("wrong")).sum().alias("of_these_main_run_wrong"),
    ).sort("engine", "setting", "person")


def repeats_curve(joins: pl.DataFrame, repeats: int, sizes: Sequence[int] = CURVE) -> pl.DataFrame:
    """Joins no repeat disputes, and the errors left among them, had fewer repeats been made: the mean over every choice of that many
    out of those that ran, computed and not drawn. A repeat that phased only one end disputes nothing."""
    disputes = pl.col("repeats").cast(pl.Int64) - pl.col("agree").cast(pl.Int64)
    counted = joins.group_by("engine", "setting", disputes.alias("disputes")).agg(pl.len().alias("joins"), pl.col("wrong").sum().alias("wrong"))
    parts = []
    for size in (size for size in sizes if size <= repeats):
        kept = pl.DataFrame({"disputes": range(repeats + 1), "chance": [math.comb(repeats - d, size) / math.comb(repeats, size) for d in range(repeats + 1)]}, schema={"disputes": pl.Int64, "chance": pl.Float64})
        parts.append(
            counted.join(kept, on="disputes", how="left", validate="m:1").group_by("engine", "setting").agg(
                pl.lit(size).alias("repeats"), pl.col("joins").sum(), (pl.col("joins") * pl.col("chance")).sum().alias("undisputed"), (pl.col("wrong") * pl.col("chance")).sum().alias("undisputed_wrong")
            )
        )
    return pl.concat(parts).with_columns((pl.col("undisputed_wrong") / pl.col("undisputed")).alias("share")).sort("engine", "setting", "repeats")


# --- score: from the files -----------------------------------------------------------------------------------


@dataclass(frozen=True)
class Scored:
    joins: pl.DataFrame
    """Every join of the runs, judged or not."""
    pairs: pl.DataFrame
    reasons: pl.DataFrame
    cost: pl.DataFrame


def read_run(planned: Planned, out: Path, genetic_map: GeneticMap) -> tuple[pl.DataFrame, dict, pl.DataFrame, dict]:
    folder = out / planned.folder
    record = json.loads((folder / "run.json").read_text())
    if record.get("files") != run_files(folder):
        raise ValueError(f"{planned}: the run's files are not the ones it wrote")
    joins, sites = pl.read_parquet(folder / "joins.parquet"), pl.read_parquet(folder / "sites.parquet")
    check_joins(joins, sites)
    if sites.filter(pl.col("sent")).is_empty():
        raise ValueError(f"{planned}: no place was sent to the engine")
    truth = pl.read_parquet(truth_path(out, planned.person)).filter(pl.col("chrom") == planned.contig)
    keys = [name for name, _ in PEOPLE[planned.person].keys]
    first = truth.filter(pl.col("key") == keys[0])
    absent = first.join(sites, on=_ALLELE, how="anti").height
    if absent:
        raise ValueError(f"{planned}: {absent} of the key's {first.height} places are not among the run's; the two are spelled apart")
    labels = [pl.lit(planned.person).alias("person"), pl.lit(planned.engine).alias("engine"), pl.lit(SETTINGS[planned.silence]).alias("setting")]
    scored = with_kind(score_joins(joins, sites, truth, keys), sites).with_columns(*labels)
    block = (genetic_map.cm(planned.contig, scored["pos_b"]) / BLOCK_CM).floor().cast(pl.Int64)
    scored = scored.with_columns(block.alias("block"), distance_class().alias("distance_class"), band().alias("band"))
    reasons = sites.filter(pl.col("reason").is_not_null()).group_by(pl.col("reason").cast(pl.String)).agg(pl.len().alias("places")).with_columns(labels)
    named = {"person": planned.person, "engine": planned.engine, "setting": SETTINGS[planned.silence], "chrom": planned.contig}
    return scored, {**named, **unphased_pairs(joins, sites, truth, keys)}, reasons, {**named, "record": record}


def one_experiment(keys: dict[Planned, dict], inputs: dict[str, str], maps: str) -> None:
    """Refuse runs that were not made as one experiment, main runs and controls together (`run_key`), or not from the files and the map
    scoring reads now."""
    def same(names: Iterable[str], group: Callable[[Planned], str], what: str) -> None:
        for name in names:
            found: dict[str, set[str]] = {}
            for planned, key in keys.items():
                found.setdefault(group(planned), set()).add(json.dumps(key.get(name), sort_keys=True))
            for label, values in found.items():
                if len(values) > 1:
                    raise ValueError(f"the runs{what.format(label)} have {len(values)} different values of {name}; they cannot be scored together")

    same(("seed", "threads", "memory_gb", "collection", "versions", "phase_version", "behaviour", "map_digest", "base_panel", "base_panel_digest"), lambda one: "", "")
    same(("engine_version", "engine_sha256"), lambda one: one.engine, " of {}")
    same(("input_sha256", "clean_panel_digest"), lambda one: one.person, " of {}")
    for planned, key in keys.items():
        wanted = {
            "person": planned.person, "contig": planned.contig, "silence_as_reference": planned.silence, "control": planned.control,
            "seed": SEED, "repeats": 0 if planned.control else REPEATS, "input_sha256": inputs[planned.person], "map_digest": maps,
        }
        wrong = [name for name, value in wanted.items() if key.get(name) != value]
        if (key.get("panel_digest") == key.get("clean_panel_digest")) == planned.control:
            wrong.append("panel_digest")
        if wrong:
            raise ValueError(f"{planned} was not made as this scoring needs it: {', '.join(wrong)}")


def read_runs(planned: Sequence[Planned], out: Path, genetic_map: GeneticMap) -> Scored:
    parts = [read_run(one, out, genetic_map) for one in planned]
    records = [part[3] for part in parts]
    kept = ("program_runs", "program_seconds", "seconds", "peak_memory_mb", "sent", "retries")
    cost = [{**{name: one[name] for name in ("person", "engine", "setting", "chrom")}, **{name: one["record"][name] for name in kept}} for one in records]
    return Scored(
        joins=pl.concat([part[0] for part in parts]),
        pairs=pl.DataFrame([part[1] for part in parts]),
        reasons=pl.concat([part[2] for part in parts]).group_by("engine", "setting", "person", "reason").agg(pl.col("places").sum()).sort("engine", "setting", "person", "reason"),
        cost=pl.DataFrame(cost, infer_schema_length=None),
    )


def evaluate(
    joins: pl.DataFrame, control: pl.DataFrame, people: Sequence[str], missing: Sequence[str], *, departure: str | None = None, protocol: dict[str, object] | None = None,
    fit: Fit = fit_join_calibration,
) -> dict:
    """One engine: the decision, its line, and the tables it rests on. `joins` and `control` hold scored joins only."""
    control_share = with_interval(control, ["person"]) if control.height else pl.DataFrame(schema={"person": pl.String, "share": pl.Float64, "effective_blocks": pl.Float64})
    found = {"control": control_share}
    offered = pl.DataFrame(schema={"level": pl.UInt16, "joins": pl.UInt32, "offered": pl.Boolean, "why_not": pl.String})
    rank = separation(joins) if joins.height else pl.DataFrame(schema={"person": pl.String, "low": pl.Float64})
    if not missing and joins["person"].n_unique() > 1:
        folds = fold_levels(joins, fit)
        levels = shipped_levels(folds)
        judged = pl.concat([
            own.with_columns(join_cells(own, calibration_table(levels, own, {}))["quality"].alias("level"), join_cells(own, calibration_table(folds[person], own, {}))["quality"].alias("rotated"))
            for (person,), own in sorted(joins.partition_by("person", as_dict=True).items())
        ])
        shipped, rotation = verdicts(judged, "level"), verdicts(judged, "rotated")
        offered = offered_levels(judged, shipped, rotation, people)
        unstated = judged.group_by("person").agg(pl.len().alias("joins"), pl.col("level").is_null().sum().alias("no_level")).sort("person")
        found |= {"shipped": shipped, "rotation": rotation, "unstated": unstated}
    decision, line = decide(departure, missing, control_share, rank, offered, people)
    if decision != "offered":
        offered = offered.with_columns(pl.lit(False).alias("offered"))
    elif protocol is not None:
        kept = set(offered.filter("offered")["level"])
        found["calibration"] = calibration_table([level if level in kept else None for level in levels], joins, protocol)
    return {"decision": decision, "line": line, "levels": offered, **found}


# --- report --------------------------------------------------------------------------------------------------


def cell(value: object) -> str:
    if value is None:
        return "-"
    if isinstance(value, float):
        return f"{value:.0f}" if abs(value) >= 1000 else f"{value:.4g}"
    return str(value).replace("|", "/")


def markdown(frame: pl.DataFrame) -> str:
    if frame.is_empty():
        return "None."
    rows = [[name.replace("_", " ") for name in frame.columns], ["---"] * frame.width, *([cell(v) for v in row] for row in frame.iter_rows())]
    return "\n".join("| " + " | ".join(row) + " |" for row in rows)


SHARES = ("share", "low", "high", "promised", "limit")


def percent(frame: pl.DataFrame) -> pl.DataFrame:
    return frame.with_columns([(pl.col(name) * 100).round(4).alias(name) for name in SHARES if name in frame.columns]).rename(
        {name: f"{name}_%" for name in SHARES if name in frame.columns}
    )


# --- commands ------------------------------------------------------------------------------------------------

Out = Annotated[Path, typer.Argument(help="Folder everything is written to; on a data disk.")]
People = Annotated[list[str], typer.Option("--person", help="Repeat for several.")]
Engines = Annotated[list[str], typer.Option("--engine", help="Repeat for several.")]
Contigs = Annotated[list[str], typer.Option("--contig", help="Repeat for several, without `chr`.")]
Reference = Annotated[Path | None, typer.Option(help="The refget store holding GRCh38; `JUST_VCF_REFERENCE_DIR` by default.")]
Collection = Annotated[str | None, typer.Option(help="The digest of the store's collection to read, where several fit.")]


def asked(person: Sequence[str], engine: Sequence[str], contig: Sequence[str]) -> Plan:
    known(person, PEOPLE, "person")
    known(engine, ENGINES, "engine")
    return Plan(tuple(person), tuple(engine), tuple(contig))


def known(names: Iterable[str], among: Iterable[str], what: str) -> None:
    unknown = sorted(set(names) - set(among))
    if unknown:
        raise typer.BadParameter(f"unknown {what}: {', '.join(unknown)}; one of {', '.join(among)}")


@app.command()
def prepare(
    out: Out,
    truth: Annotated[Path, typer.Option(help="Folder of the phased keys.")],
    person: People = list(PEOPLE),
    contig: Contigs = list(CONTIGS),
    reference: Reference = None,
    collection: Collection = None,
) -> None:
    """Write each person's genotypes with the phase taken out, and apart from them the phase the key states."""
    known(person, PEOPLE, "person")
    for name in person:
        counts = prepare_person(name, truth, out, contig, Assembly(reference, collection))
        typer.echo(f"{name}: " + ", ".join(f"{what} {count}" for what, count in counts.items()))


@app.command()
def run(
    out: Out,
    panel: Annotated[Path, typer.Option(help="An engine-ready panel's folder.")],
    genetic_map: Annotated[Path, typer.Option("--map", help="The genetic map: a file, a folder or a zip.")],
    programs: Annotated[Path, typer.Option("--bin", help="Folder of the engines.")],
    person: People = list(PEOPLE),
    engine: Engines = list(ENGINES),
    contig: Contigs = list(CONTIGS),
    threads: Annotated[int, typer.Option(min=1, help="Per engine run.")] = 2,
    memory_gb: Annotated[float, typer.Option(help="Per engine run.")] = 8.0,
    max_parallel: Annotated[int, typer.Option(min=1, help="Runs at the same time; each takes its own threads and memory. Lowered to what the cores this process may use allow.")] = 1,
    dry_run: Annotated[bool, typer.Option("--dry-run", help="Say what would run, and stop.")] = False,
) -> None:
    """Phase each person with each engine; a finished run is not done again."""
    planned = asked(person, engine, contig).runs()
    side_by_side = at_once(max_parallel, threads, cores())
    if side_by_side < max_parallel:
        typer.echo(f"{side_by_side} at a time and not {max_parallel}: {threads} threads each on the {cores()} cores this process may use")
    base = open_panel(panel)
    absent = sorted({one.contig for one in planned} - set(base.contigs))
    if absent:
        raise typer.BadParameter(f"the panel lacks {', '.join(absent)}")
    if dry_run:
        done = sum((out / one.folder / "run.json").exists() for one in planned)
        typer.echo(f"{len(planned)} runs planned, {done} with a record already; {sum(1 if one.control else 1 + REPEATS for one in planned)} engine runs in all")
        return
    engines = {name: make_engine(name, programs) for name in engine}
    maps, behaviour = map_digest(genetic_map), behaviour_digest()
    made = {name: prepared(out, name, {one.contig for one in planned if one.person == name}) for name in person}
    check_different_people(out, person)
    check_whole(base, {one.contig for one in planned})
    panels = out / "panels" / behaviour[:16]
    clean = {name: open_panel(panel_without(base, name, sorted({one.contig for one in planned}), panels, threads)) for name in person}
    scrambled = {}
    for name in person:
        folder = made_once(panels / f"{clean[name].digest[:12]}-scrambled-{SEED}-{CONTROL_CONTIG}", lambda to, source=clean[name]: scramble_panel(source, to, seed=SEED, contigs=[CONTROL_CONTIG], threads=threads))
        scrambled[name] = open_panel(folder)
    tasks = []
    for one in planned:
        used = (scrambled if one.control else clean)[one.person]
        key = run_key(
            one, made=made[one.person], base=base, clean=clean[one.person], used=used, engine=engines[one.engine], maps=maps, behaviour=behaviour, threads=threads, memory_gb=memory_gb,
        )
        if not finished(out / one.folder, key):
            tasks.append(Task(one, out, used.folder, genetic_map, programs, key, threads, memory_gb))
    typer.echo(f"{len(planned)} runs planned, {len(planned) - len(tasks)} already done")
    failed = 0
    for i, (name, reason) in enumerate(completed(tasks, side_by_side), start=1):
        failed += reason is not None
        typer.echo(f"{i} of {len(tasks)}: {name}: {'done' if reason is None else 'failed, ' + reason}")
    if failed:
        typer.echo(f"{failed} runs failed; the same command tries them again", err=True)
        raise typer.Exit(1)


def cores() -> int:
    """The cores this process may use: what `taskset` or a container left it, which its children inherit, and not the machine's."""
    return len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count() or 1


def at_once(max_parallel: int, threads: int, available: int) -> int:
    """How many runs may go side by side: no more threads in all than there are cores. One run of more threads than that is refused, not
    lowered: `threads` is part of what a run is (`run_key`)."""
    if threads > available:
        raise typer.BadParameter(f"--threads {threads} is more than the {available} cores this process may use")
    return min(max_parallel, available // threads)


def completed(tasks: Sequence[Task], max_parallel: int) -> Iterable[tuple[str, str | None]]:
    """Each task's outcome as it ends. Processes, started fresh: polars does not survive a fork. They and the engines they start stay on the
    cores this process has; each keeps polars to the threads of its run, unless the caller set another number."""
    if max_parallel == 1:
        yield from map(execute, tasks)
        return
    os.environ.setdefault("POLARS_MAX_THREADS", str(tasks[0].threads if tasks else 1))
    with ProcessPoolExecutor(max_parallel, mp_context=multiprocessing.get_context("spawn")) as pool:
        for done in as_completed([pool.submit(execute, task) for task in tasks]):
            yield done.result()


@app.command()
def score(
    out: Out,
    genetic_map: Annotated[Path, typer.Option("--map", help="The genetic map the runs used.")],
    person: People = list(PEOPLE),
    engine: Engines = list(ENGINES),
    contig: Contigs = list(CONTIGS),
) -> None:
    """Compare the joins with the key, apply the rule, and write the tables to `score/` (`score-exploratory/` for another plan)."""
    plan = asked(person, engine, contig)
    departure = plan.departure()
    folder = score_folder(out, departure is not None)
    if folder.exists():
        shutil.rmtree(folder)
    folder.mkdir()
    keys = {one: json.loads((out / one.folder / "run.json").read_text())["key"] for one in plan.runs() if (out / one.folder / "run.json").exists()}
    missing = [one for one in plan.runs() if one not in keys]
    one_experiment(keys, {name: prepared(out, name, contig)["input_sha256"] for name in person}, map_digest(genetic_map))
    alike = check_different_people(out, person)
    cm = GeneticMap.from_plink(genetic_map)
    tables: dict[str, pl.DataFrame] = {}
    main = read_runs([one for one in keys if not one.control], out, cm) if any(not one.control for one in keys) else None
    control = read_runs([one for one in keys if one.control], out, cm) if any(one.control for one in keys) else None
    decisions, per_engine = [], {name: [] for name in ("control", "shipped", "rotation", "levels", "unstated", "calibration")}
    empty = pl.DataFrame(schema={"engine": pl.String, "setting": pl.String, "person": pl.String, "judged": pl.String})
    scored = (main.joins if main else empty).filter(pl.col("judged") == "scored")
    shuffled = (control.joins if control else empty).filter(pl.col("judged") == "scored")
    for name in engine:
        mine = (pl.col("engine") == name) & (pl.col("setting") == SETTINGS[DECIDING_SILENCE])
        lacking = [str(one) for one in missing if one.engine == name and one.silence == DECIDING_SILENCE]
        key = next((key for one, key in keys.items() if one.engine == name), None)
        protocol = key and {
            "engine": key["engine"], "engine_version": key["engine_version"], "engine_sha256": key["engine_sha256"], "panel": key["base_panel"],
            "silence_as_reference": DECIDING_SILENCE, "repeats": REPEATS,
        }
        result = evaluate(scored.filter(mine), shuffled.filter(mine), person, lacking, departure=departure, protocol=protocol)
        decisions.append({"engine": name, "decision": result["decision"], "line": result["line"]})
        for table, parts in per_engine.items():
            if table in result and result[table].height:
                label = [] if table == "calibration" else [pl.lit(name).alias("engine")]
                parts.append(result[table].select(*label, pl.all()))
        if "calibration" in result:
            result["calibration"].write_parquet(folder / f"calibration-{name}.parquet")
    tables |= {table: pl.concat(parts) for table, parts in per_engine.items() if parts}
    if main is not None:
        pair = ["engine", "setting"]
        tables |= {
            "by_person": with_interval(scored, [*pair, "person"]),
            "by_distance": with_interval(scored, [*pair, "distance_class"]),
            "by_band": with_interval(scored, [*pair, "band"]),
            "by_distance_and_band": with_interval(scored, [*pair, "distance_class", "band"]),
            "by_kind": with_interval(scored, [*pair, "kind"]),
            "by_rarest": with_interval(scored, [*pair, "rarest"]),
            "shapes": error_shapes(main.joins),
            "rank": rank_table(scored),
            "separation": separation(scored),
            "majority": majority_table(scored),
            "repeats": repeats_curve(scored, REPEATS),
            "unphased": main.pairs.group_by(*pair, "person").agg(pl.exclude("chrom").sum()).sort(*pair, "person"),
            "reasons": main.reasons,
            "judged": main.joins.group_by(*pair, "person").agg(
                pl.len().alias("joins"), *((pl.col("judged") == state).sum().alias(state) for state in ("scored", "key_silent", "keys_disagree")),
                pl.col("both_keys").sum().alias("two_keys_answer"),
            ).sort(*pair, "person"),
            "cost": main.cost.sort(*pair, "person", "chrom"),
        }
    for name, table in tables.items():
        table.write_parquet(folder / f"{name}.parquet")
    settings = {
        "people": person, "engines": engine, "contigs": contig, "control_contig": CONTROL_CONTIG, "deciding": SETTINGS[DECIDING_SILENCE], "limit_factor": LIMIT_FACTOR,
        "block_cm": BLOCK_CM, "min_blocks": MIN_BLOCKS, "min_wrong": MIN_WRONG, "control_range": CONTROL_RANGE, "levels": LEVELS, "repeats": REPEATS, "seed": SEED,
    }
    result = {"departure": departure, "decisions": decisions, "missing": [str(one) for one in missing], "settings": settings, "genotypes_two_people_share": alike, "runs": {str(one): key for one, key in keys.items()}}
    (folder / "decision.json").write_text(json.dumps(result, indent=1))
    for one in decisions:
        typer.echo(f"{one['engine']}: {one['decision']} ({one['line']})")


def score_folder(out: Path, exploratory: bool) -> Path:
    return out / ("score-exploratory" if exploratory else "score")


SECTIONS = (
    ("control", "Control: the scrambled panel", "The share of wrong joins, which must be a coin toss."),
    ("levels", "The levels of the table that would ship", "Offered where both tables below say `met` for every person."),
    ("shipped", "Each level on each person's joins that hold it", "The table that would ship: per cell the lowest level any rotation states. `limit` is twice the promised share; no interval, or one that holds the limit, is `open` and counts as missed."),
    ("rotation", "Each level of the table fitted without the person", "Nothing of the person chose these groups."),
    ("separation", "Does the rank separate right joins from wrong ones?", "The chance that a wrong join was disputed by more of the repeats than a right one, and the lower end of its interval, which must be above 0.5 on every person."),
    ("unstated", "Joins of no level", "Their cell held too few joins in one of the rotations, or a quality under the lowest level, or no repeat phased both places."),
    ("calibration", "The calibration as it may be used", "Only the cells whose level is offered; any other join has no quality. It holds for this engine, panel, silence setting and number of repeats alone."),
    ("by_person", "Wrong joins by person", "All scored joins, no quality asked."),
    ("by_distance", "Wrong joins by distance", ""),
    ("by_band", "Wrong joins by the frequency of the rarer place", ""),
    ("by_distance_and_band", "Wrong joins by distance and frequency", ""),
    ("by_kind", "Reported only: wrong joins with an insertion or deletion apart", "Not used for the decision."),
    ("by_rarest", "Reported only: wrong joins with a very rare allele apart", "By the rarer allele's frequency at the rarer place of the two. Not used for the decision."),
    ("shapes", "Reported only: single misplaced places and lasting switches", "Two wrong joins side by side put one place on the wrong copy and leave the rest right; one alone turns over all that follows. `beside an unscored join`: lasting ones whose neighbour the key does not judge, so they may be the first kind. Not used for the decision."),
    ("unphased", "Neighbours left unjoined", "Sent heterozygous neighbours whose phase the key knows, and those of them the engine did not join."),
    ("reasons", "Heterozygous places left unphased, by reason", ""),
    ("judged", "Which joins were scored", "`key silent`: the key does not phase both places in one set. `keys disagree`: left out. `two keys answer`: joins both keys phase."),
    ("rank", "Rank against error", "Joins by the number of repeats that disputed them."),
    ("majority", "Reported only: the repeats' majority against the main run", "Not used for the decision."),
    ("repeats", "Reported only: fewer repeats", "Joins that no repeat disputes, as the mean over every choice of that many repeats. Not used for the decision."),
    ("cost", "Time and memory", "`program seconds` adds the engine's runs up; `seconds` is the whole call."),
)


@app.command()
def report(out: Out, exploratory: Annotated[bool, typer.Option("--exploratory", help="Of the last scoring of another plan than the registered one.")] = False, to: Annotated[Path | None, typer.Option(help="Where to write it; `OUT/report.md` or `OUT/report-exploratory.md` by default.")] = None) -> None:
    """Write the decision and the tables as markdown."""
    folder = score_folder(out, exploratory)
    result = json.loads((folder / "decision.json").read_text())
    settings = result["settings"]
    low, high = settings["control_range"]
    lines = ["# Gate C2: is the stated confidence of a join true?", "", markdown(pl.DataFrame(result["decisions"])), ""]
    if result["departure"]:
        lines += [f"**Exploratory: this is not the registered plan** ({result['departure']}). Nothing is offered from it, whatever its tables say.", ""]
    for one in (one for one in result["decisions"] if one["decision"] == "offered"):
        mine = pl.read_parquet(folder / "levels.parquet").filter(pl.col("offered") & (pl.col("engine") == one["engine"]))
        lines += [f"- {one['engine']}: qualities that may be stated: {', '.join(f'Q{level}' for level in mine['level'])}; {mine['joins'].sum()} scored joins hold one.", ""]
    lines += [
        f"**The rule**, fixed before the runs. Line 1: every planned run is there. Line 2: the scrambled panel gives {low:.0%} to {high:.0%} wrong joins on every person. "
        "Line 3: on every person a wrong join was disputed by more of the repeats than a right one, by a 95% interval. "
        f"Line 4: a level is met on a person where the share wrong is at most {settings['limit_factor']:g} times the promised one, by a 95% interval over blocks of {settings['block_cm']:g} cM, "
        f"which needs joins worth {settings['min_blocks']} blocks and {settings['min_wrong']} errors of that person in all to know how errors gather. It must be met on the very joins that would carry it, and "
        "on the groups made by the table fitted without the person. An open level counts as missed; with none left phasing carries no confidence. Line 5: otherwise the levels met on everybody are offered.",
        "",
        f"People: {', '.join(settings['people'])}. Contigs: {', '.join(settings['contigs'])}; control on {settings['control_contig']}. The decision rests on the runs of setting `{settings['deciding']}`; "
        f"the other setting is exploratory. Levels: {', '.join(f'Q{level}' for level in settings['levels'])}. Public data only.",
        "",
        "**Read with care.** The calibration names the panel by name and release, not by digest, because HG001 ran on it without HG001's own family: it was measured on "
        "that panel and on a slightly smaller one, and a much reduced panel under the same label would carry it wrongly. A level without a wrong join rests on an assumption: undisputed joins do not "
        "fail in larger clusters than a person's joins do overall. " + ("The result rests on one chromosome. " if len(settings["contigs"]) == 1 else "") + "One key scores HG001 and HG005, so its own errors count as the engine's; HG002's two keys show "
        "how often keys differ. The keys leave their hard places unphased, and those are not judged. `silence_as_reference` tells the engine that every place a key does not hold is reference, which "
        "these keys do not claim outside their confident regions. A join is between neighbours: over many joins the errors add up.",
        "",
    ]
    if result["missing"]:
        lines += [f"**{len(result['missing'])} planned runs are missing:** " + ", ".join(f"`{name}`" for name in result["missing"]), ""]
    for name, title, note in SECTIONS:
        path = folder / f"{name}.parquet"
        if path.exists():
            table = pl.read_parquet(path)
            if name == "calibration":
                table = table.filter(pl.col("quality").is_not_null())
            lines += [f"## {title}", "", *([note, ""] if note else []), markdown(percent(table)), ""]
    target = to or out / ("report-exploratory.md" if exploratory else "report.md")
    target.write_text("\n".join(lines))
    typer.echo(f"wrote {target.name}")


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    app()
