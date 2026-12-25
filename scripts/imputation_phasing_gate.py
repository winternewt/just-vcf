"""Gate C2 of the imputation extra (RM365): is a join's stated confidence true, on people whose phase is known?

`just_vcf.imputation.phase` states a quality for each join between two phased heterozygous places, read from a
measured table (P3). This script measures that table on some people and checks it on another, per engine, and applies a
decision rule fixed before any run (the constants below). It reads public data only: three GIAB v4.2.1 people on GRCh38.

1. `prepare` writes each person's genotypes with the phase taken out (`people/<person>.vcf.gz`, the only file about the
   person `run` opens) and, apart from it, the phase each key states (`truth/<person>.parquet`), both read, resolved and
   normalised by just-vcf the same way, so a place is spelled alike on both sides.
2. `run` phases them: per person, engine, contig and setting of `silence_as_reference`, one main run and its repeats, plus the
   control on a scrambled panel. A run's joins are written once and reused while inputs, settings and engine are the same.
3. `score` compares the joins with the key and applies the rule. Only this step reads `truth/`.
4. `report` writes one page with the decision, then the tables. Counts and rates only.

    uv run python scripts/imputation_phasing_gate.py prepare OUT --truth TRUTH --reference STORE
    uv run python scripts/imputation_phasing_gate.py run OUT --panel PANEL --map MAP --bin BIN --reference STORE --max-parallel 4
    uv run python scripts/imputation_phasing_gate.py score OUT --map MAP
    uv run python scripts/imputation_phasing_gate.py report OUT

TRUTH holds the keys under the names in `PEOPLE`; PANEL is a folder `just_vcf.imputation.panel.build_panel` wrote; MAP is what
`GeneticMap.from_plink` reads; BIN holds `beagle.jar` and GLIMPSE2's static programs; STORE is the refget store holding GRCh38
(`JUST_VCF_REFERENCE_DIR` where it is left out); where several of its collections fit, name one with `--collection`. OUT takes everything written, halves of the panel included.
"""

import gzip
import hashlib
import json
import logging
import math
import multiprocessing
import shutil
import time
from collections.abc import Callable, Iterable, Sequence
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict, dataclass
from enum import Enum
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
from just_vcf.imputation.panel import open_panel, relatives_of, scramble_panel, subset_panel
from just_vcf.imputation.phase import fit_join_calibration, phase_from_panel
from just_vcf.loading import Loaded
from just_vcf.schema import VariantClass

log = logging.getLogger("imputation_phasing_gate")
app = typer.Typer(add_completion=False, help=__doc__.split("\n\n")[0])

# --- the decision rule, fixed on 2026-12-25 before any run ------------------------------------------

LIMIT_FACTOR = 2.0
"""A level is met while its share of wrong joins, on the person left out, is at most this many times the share it promises."""
BLOCK_CM = 1.0
"""Joins are not independent: the uncertainty is taken over blocks of this many centimorgans."""
MAX_QUALITY: int | None = 30
"""The highest quality stated; None sets no limit. As the rule stands, a level at which no join is wrong comes out `open` when
the people have about as many joins each: the calibration promises what twice one person's joins support, and one person's joins
cannot show twice that. A limit of 30 lets such a level be met, and only ever promises less. Set on 2026-12-25, before any run was
scored; it is part of the rule and is not changed after."""
Z95 = 1.959963984540054
CONTROL_RANGE = (0.45, 0.55)
"""The share of wrong joins the scrambled panel must give, for every person: a coin toss, else the scoring is at fault."""


class Verdict(str, Enum):
    MET = "met"
    MISSED = "missed"
    OPEN = "open"
    """The interval holds the limit. It counts as missed."""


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


PEOPLE = {
    "HG001": Person(keys=(("assembly", "HG001.hifi.vcf.gz"),), names=("HG001", "NA12878")),
    "HG002": Person(keys=(("family", "trio.vcf.gz"), ("assembly", "hifi.vcf.gz")), names=("HG002", "NA24385")),
    "HG005": Person(keys=(("assembly", "HG005.hifi.vcf.gz"),), names=("HG005", "NA24631")),
}
ENGINES = ("glimpse2", "beagle")
CONTIGS = ("20", "21", "22")
CONTROL_CONTIG = "22"
SETTINGS = {False: "stated", True: "silence_as_reference"}
"""What the engine is told about a panel place the person's file does not hold: nothing, or that it is reference."""
REPEATS = 12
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
    """Write `people/<name>.vcf.gz`, without phase, and `truth/<name>.parquet`. Returns counts."""
    counts, truth = {}, []
    for i, (key, file) in enumerate(PEOPLE[name].keys):
        header, unphased, phased = read_key(truth_dir / file, contigs, genotypes=i == 0)
        if i == 0:
            write_vcf(facet_path(out, name), header, unphased)
            counts["records"] = len(unphased)
            facet = read_facet(facet_path(out, name), reference).facets.collect().row(0, named=True)
            counts["silence_reads_as_reference"] = int(absence_support(facet, VariantClass.SNV).reads_reference is True)
        places = key_places(read_facet(write_vcf(out / "truth" / f"{name}.{key}.vcf.gz", header, phased), reference), key)
        counts[f"places_the_{key}_key_phases"] = places.height
        truth.append(places)
    pl.concat(truth).write_parquet(out / "truth" / f"{name}.parquet")
    return counts


def facet_path(out: Path, person: str) -> Path:
    return out / "people" / f"{person}.vcf.gz"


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


def planned_runs(people: Iterable[str], engines: Iterable[str], contigs: Iterable[str], control_contig: str) -> list[Planned]:
    """The control first: a scoring fault shows there before the long runs are paid for."""
    pairs = [(person, engine, silence) for engine in engines for silence in SETTINGS for person in people]
    contigs = list(contigs)
    return [Planned(p, e, control_contig, s, control=True) for p, e, s in pairs] + [Planned(p, e, c, s) for c in contigs for p, e, s in pairs]


@dataclass(frozen=True)
class Task:
    planned: Planned
    out: Path
    panel: Path
    genetic_map: Path
    programs: Path
    reference: Assembly
    key: dict[str, object]
    threads: int
    memory_gb: float


def make_engine(name: str, programs: Path) -> Engine:
    return Beagle(jar=programs / "beagle.jar") if name == "beagle" else Glimpse2(folder=programs)


def code_digest() -> str:
    """Of the package's modules, recorded and not part of a run's key: an edited comment must not throw away hours of runs."""
    folder = Path(phase_from_panel.__code__.co_filename).parent
    return hashlib.sha256(b"".join(path.read_bytes() for path in sorted(folder.glob("*.py")))).hexdigest()


def finished(folder: Path, key: dict[str, object]) -> bool:
    """A run made from the same inputs, settings and engine. `run.json` is written last, so it stands for the whole."""
    record = folder / "run.json"
    return record.exists() and json.loads(record.read_text())["key"] == key


def execute(task: Task) -> tuple[str, str | None]:
    """Do one planned run and write its joins, its places and its record. Returns its name and, where it failed, why."""
    folder = task.out / task.planned.folder
    if folder.exists():
        shutil.rmtree(folder)
    folder.mkdir(parents=True)
    jobs = task.out / "jobs"
    jobs.mkdir(exist_ok=True)
    started = time.monotonic()
    try:
        phased = phase_from_panel(
            read_facet(facet_path(task.out, task.planned.person), task.reference),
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
    phased.joins.filter(pl.col("chrom") == task.planned.contig).write_parquet(folder / "joins.parquet")
    phased.sites.filter(pl.col("chrom") == task.planned.contig).write_parquet(folder / "sites.parquet")
    peaks = [one.peak_memory_mb for one in programs if one.peak_memory_mb is not None]
    record = {
        "key": task.key,
        "engine_version": phased.record.engine_version,
        "code": code_digest(),
        "threads": task.threads,
        "seconds": round(time.monotonic() - started, 1),
        "program_runs": len(programs),
        "program_seconds": round(sum(one.seconds for one in programs), 1),
        "peak_memory_mb": max(peaks) if peaks else None,
        "sent": contigs[0].sent,
        "returned": contigs[0].returned,
        "settings": phased.record.settings,
        "warnings": list(phased.record.warnings),
    }
    partial = folder / "run.partial"
    partial.write_text(json.dumps(record, indent=1, sort_keys=True))
    partial.replace(folder / "run.json")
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


def panel_without(panel: Panel, person: str, out: Path, threads: int) -> Path:
    """The panel a person's runs use: the one given, or, where it holds the person, one without them and their relatives.
    Refused where any of them is still in it: a panel that knows the answer measures nothing."""
    people = panel_people(panel)
    held = set(PEOPLE[person].names) & set(people["sample"])
    if not held:
        return panel.folder
    kin = held | relatives_of(people, held)
    folder = made_once(
        out / "panels" / f"{panel.digest[:12]}-without-{person}",
        lambda to: subset_panel(panel, to, exclude=sorted(held), relatives=True, threads=threads),
    )
    left = kin & set(panel_people(open_panel(folder))["sample"])
    if left:
        raise ValueError(f"the panel made for {person} still holds {len(left)} of the {len(kin)} people to leave out")
    return folder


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


def with_interval(joins: pl.DataFrame, by: Sequence[str]) -> pl.DataFrame:
    """Per group: joins, wrong ones, their share and its 95% interval over blocks.

    The variance is taken between blocks (`person`, `chrom`, `block`), and the interval is Wilson's for the number of independent joins that
    variance is worth. A resampling of blocks would call a level with 5 joins and no error certain; this one widens as
    the joins get fewer. A group with no error, or one block, cannot show how its errors cluster, so no group is taken to cluster less than all
    the person's joins do, and none is ever worth more joins than it has."""
    keys = list(by)
    whole = [name for name in ("engine", "setting", "person") if name in joins.columns]
    n, wrong = pl.col("n"), pl.col("w")

    def clustering(groups: list[str], name: str) -> pl.DataFrame:
        blocks = joins.group_by([*dict.fromkeys([*groups, "person"]), "chrom", "block"]).agg(pl.len().cast(pl.Float64).alias("n"), pl.col("wrong").sum().cast(pl.Float64).alias("w"))
        share = wrong.sum() / n.sum()
        between = (wrong * wrong).sum() - 2 * share * (wrong * n).sum() + share * share * (n * n).sum()
        count = pl.len().cast(pl.Float64)
        ratio = count / (count - 1) * between / (n.sum() * share * (1 - share))
        measurable = (count > 1) & (share > 0) & (share < 1)
        return blocks.group_by(groups).agg(pl.when(measurable).then(ratio).alias(name))

    counted = joins.group_by(keys).agg(
        pl.len().alias("joins"), pl.col("wrong").sum().cast(pl.UInt32).alias("wrong"), pl.struct("person", "chrom", "block").n_unique().alias("blocks")
    )
    people = joins.select(list(dict.fromkeys([*keys, *whole]))).unique().join(clustering(whole, "_whole"), on=whole, how="left").group_by(keys).agg(pl.col("_whole").max())
    out = counted.join(clustering(keys, "_own"), on=keys, how="left").join(people, on=keys, how="left")
    share = pl.col("wrong") / pl.col("joins")
    worth = pl.col("joins") / pl.max_horizontal(pl.col("_own"), pl.col("_whole"), pl.lit(1.0))
    centre = (share + Z95**2 / (2 * worth)) / (1 + Z95**2 / worth)
    half = Z95 / (1 + Z95**2 / worth) * (share * (1 - share) / worth + Z95**2 / (4 * worth**2)).sqrt()
    return (
        out.with_columns(share.alias("share"), (centre - half).clip(0.0, 1.0).alias("low"), (centre + half).clip(0.0, 1.0).alias("high"))
        .drop("_own", "_whole")
        .sort(keys)
    )


def stated_quality(joins: pl.DataFrame, calibration: pl.DataFrame) -> pl.Series:
    """The quality a calibration states for each join: its cell's, by the rule of `contract.JOIN_CALIBRATION`, the smallest
    distance first, then the highest frequency, then the highest agreement, as `phase` reads it. Null where the cell has none, no
    cell holds the join, or no repeat phased both places. Written again here because `phase` offers no function for it."""
    cells = calibration.sort("max_distance", "min_maf", "min_agree_share", descending=[False, True, True])
    share = (pl.col("agree") / pl.col("repeats")).cast(pl.Float32)
    quality = pl.lit(None, pl.UInt16)
    for row in reversed(cells.rows(named=True)):
        inside = (
            (pl.col("repeats") > 0)
            & (pl.col("distance") <= row["max_distance"])
            & (pl.col("min_maf") >= pl.lit(row["min_maf"], pl.Float32))
            & (share >= pl.lit(row["min_agree_share"], pl.Float32))
        )
        quality = pl.when(inside.fill_null(False)).then(pl.lit(row["quality"], pl.UInt16)).otherwise(quality)
    return joins.select(quality.alias("quality"))["quality"]


Fit = Callable[..., pl.DataFrame]


def fitted(joins: pl.DataFrame, fit: Fit, max_quality: int | None = None) -> pl.DataFrame:
    """The calibration of scored joins of one engine: `JOINS` with `right`, as `fit_join_calibration` takes them. `max_quality`
    lowers every higher quality to it, so less is promised and never more."""
    engine, version, asked = joins.select("engine", "engine_version", "asked").unique().row(0)
    table = fit(joins.select(*JOINS.names(), (~pl.col("wrong")).alias("right")), engine=engine, engine_version=version, repeats=asked)
    missing = [name for name in JOIN_CALIBRATION.names() if name not in table.columns]
    if missing:
        raise ValueError(f"the calibration lacks {', '.join(missing)}")
    return table if max_quality is None else table.with_columns(pl.col("quality").clip(upper_bound=max_quality))


def held_out(joins: pl.DataFrame, fit: Fit = fit_join_calibration, max_quality: int | None = None) -> pl.DataFrame:
    """`joins` with `stated`: what the calibration fitted on every other person says of each person's joins."""
    people = sorted(joins["person"].unique())
    if len(people) < 2:
        raise ValueError("the rotation needs at least two people")
    parts = []
    for person in people:
        own = joins.filter(pl.col("person") == person)
        parts.append(own.with_columns(stated_quality(own, fitted(joins.filter(pl.col("person") != person), fit, max_quality)).alias("stated")))
    return pl.concat(parts)


def verdicts(joins: pl.DataFrame) -> pl.DataFrame:
    """One row per person left out and quality level stated for their joins, with the verdict of the rule."""
    promised = 10 ** (-pl.col("stated").cast(pl.Float64) / 10)
    levels = with_interval(joins.filter(pl.col("stated").is_not_null()), ["person", "stated"])
    return levels.with_columns(promised.alias("promised"), (LIMIT_FACTOR * promised).alias("limit")).with_columns(
        pl.when(pl.col("high") <= pl.col("limit")).then(pl.lit(Verdict.MET.value))
        .when(pl.col("low") > pl.col("limit")).then(pl.lit(Verdict.MISSED.value))
        .otherwise(pl.lit(Verdict.OPEN.value))
        .alias("verdict")
    )


def offered_levels(joins: pl.DataFrame, judged: pl.DataFrame, final: pl.DataFrame, people: Sequence[str]) -> pl.DataFrame:
    """The levels of the calibration fitted on everybody (`final`), and which of them may be offered.

    Each fold fits its own table, so the same joins get different numbers in each. A final level is judged by the levels the folds
    stated for its joins: it is offered only if, for every person, each of those was met. What is then stated is the lowest of them and
    of its own, so nothing is promised that no fold has tested. A join a fold gave no quality leaves the level unmeasured."""
    whole = joins.with_columns(stated_quality(joins, final).alias("level")).filter(pl.col("level").is_not_null())
    touched = whole.group_by("level", "person", "stated").agg(pl.len().alias("joins")).join(judged.select("person", "stated", "verdict"), on=["person", "stated"], how="left")
    rows = []
    for (level,), part in sorted(touched.group_by(["level"]), key=lambda item: -item[0][0]):
        faults = [f"no joins of {person}" for person in people if person not in set(part["person"])]
        for row in part.sort("person", "stated", nulls_last=True).iter_rows(named=True):
            if row["stated"] is None:
                faults.append(f"no quality stated for {row['joins']} joins of {row['person']}")
            elif row["verdict"] != Verdict.MET.value:
                faults.append(f"Q{row['stated']} {row['verdict']} on {row['person']}")
        rows.append({"level": level, "joins": part["joins"].sum(), "offered": not faults, "offered_as": None if faults else min(level, part["stated"].min()), "why_not": "; ".join(faults) or None})
    return pl.DataFrame(rows, schema={"level": pl.UInt16, "joins": pl.UInt32, "offered": pl.Boolean, "offered_as": pl.UInt16, "why_not": pl.String})


def shipped_calibration(final: pl.DataFrame, offered: pl.DataFrame) -> pl.DataFrame:
    """`final` with only the offered levels stated: any other cell's quality is null, as for a cell too few joins measured."""
    allowed = offered.filter(pl.col("offered")).select(pl.col("level").alias("quality"), "offered_as")
    return final.join(allowed, on="quality", how="left", maintain_order="left").with_columns(pl.col("offered_as").alias("quality")).drop("offered_as")


def decide(offered: pl.DataFrame, control: pl.DataFrame, people: Sequence[str], missing: Sequence[str]) -> tuple[str, str]:
    """The decision for one engine and setting, and the line of the rule that gave it. The lines are read in order."""
    if missing:
        return "not decided", f"line 1: {len(missing)} planned runs are missing"
    low, high = CONTROL_RANGE
    outside = [row["person"] for row in control.iter_rows(named=True) if not low <= row["share"] <= high]
    outside += [person for person in people if person not in set(control["person"])]
    if outside:
        return "not offered", f"line 2: the scrambled control is not between {low:.0%} and {high:.0%} wrong on {', '.join(outside)}"
    kept = offered.filter(pl.col("offered"))
    if kept.is_empty():
        return "not offered", f"line 3: none of the {offered.height} levels the calibration states is met on every person left out"
    return "offered", f"line 4: {kept.height} of {offered.height} levels are met on every person left out"


# --- score: reported only, never used for the decision ------------------------------------------------------


def rank_table(joins: pl.DataFrame) -> pl.DataFrame:
    """The share wrong by how many repeats disputed the join."""
    disputes = pl.col("repeats") - pl.col("agree")
    label = pl.when(pl.col("repeats") == 0).then(pl.lit("no repeat phased both")).when(disputes <= 2).then(disputes.cast(pl.String)).when(disputes <= 5).then(pl.lit("3 to 5")).otherwise(pl.lit("6 or more"))
    return with_interval(joins.with_columns(label.alias("disputed_by")), ["engine", "setting", "disputed_by"])


def separation(joins: pl.DataFrame) -> pl.DataFrame:
    """The chance that a wrong join was disputed by a larger share of the repeats than a right one, ties counted half: 0.5 says the rank tells nothing."""
    ranked = joins.filter(pl.col("repeats") > 0).with_columns((1 - pl.col("agree") / pl.col("repeats")).rank("average").over("engine", "setting", "person").alias("rank"))
    wrong, right = pl.col("wrong").sum().cast(pl.Float64), (~pl.col("wrong")).sum().cast(pl.Float64)
    above = (pl.col("rank").filter(pl.col("wrong")).sum() - wrong * (wrong + 1) / 2) / (wrong * right)
    return ranked.group_by("engine", "setting", "person").agg(pl.when((wrong > 0) & (right > 0)).then(above).alias("wrong_ranks_below_right")).sort("engine", "setting", "person")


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
    joins, sites = pl.read_parquet(folder / "joins.parquet"), pl.read_parquet(folder / "sites.parquet")
    if sites.filter(pl.col("sent")).is_empty():
        raise ValueError(f"{planned}: no place was sent to the engine")
    truth = pl.read_parquet(out / "truth" / f"{planned.person}.parquet").filter(pl.col("chrom") == planned.contig)
    keys = [name for name, _ in PEOPLE[planned.person].keys]
    first = truth.filter(pl.col("key") == keys[0])
    absent = first.join(sites, on=_ALLELE, how="anti").height
    if absent:
        raise ValueError(f"{planned}: {absent} of the key's {first.height} places are not among the run's; the two are spelled apart")
    labels = [pl.lit(planned.person).alias("person"), pl.lit(planned.engine).alias("engine"), pl.lit(SETTINGS[planned.silence]).alias("setting")]
    scored = score_joins(joins, sites, truth, keys).with_columns(*labels, pl.lit(record["engine_version"]).alias("engine_version"), pl.lit(record["key"]["repeats"]).alias("asked"))
    block = (genetic_map.cm(planned.contig, scored["pos_b"]) / BLOCK_CM).floor().cast(pl.Int64)
    scored = scored.with_columns(block.alias("block"), distance_class().alias("distance_class"), band().alias("band"))
    reasons = sites.filter(pl.col("reason").is_not_null()).group_by(pl.col("reason").cast(pl.String)).agg(pl.len().alias("places")).with_columns(labels)
    named = {"person": planned.person, "engine": planned.engine, "setting": SETTINGS[planned.silence], "chrom": planned.contig}
    return scored, {**named, **unphased_pairs(joins, sites, truth, keys)}, reasons, {**named, "record": record}


def read_runs(planned: Sequence[Planned], out: Path, genetic_map: GeneticMap) -> Scored:
    parts = [read_run(one, out, genetic_map) for one in planned]
    records = [part[3] for part in parts]
    for engine in sorted({one["engine"] for one in records}):
        for name in ("engine_version", "engine_sha256", "repeats", "base_panel_digest", "map_digest"):
            found = {str(one["record"]["key"][name]) for one in records if one["engine"] == engine}
            if len(found) > 1:
                raise ValueError(f"{engine}: the runs have {len(found)} different values of {name}; they cannot be scored together")
    if len({one["record"]["code"] for one in records}) > 1:
        log.warning("the runs were made with %d versions of the package's code", len({one["record"]["code"] for one in records}))
    kept = ("program_runs", "program_seconds", "seconds", "peak_memory_mb", "threads", "sent")
    cost = [{**{name: one[name] for name in ("person", "engine", "setting", "chrom")}, **{name: one["record"][name] for name in kept}} for one in records]
    return Scored(
        joins=pl.concat([part[0] for part in parts]),
        pairs=pl.DataFrame([part[1] for part in parts]),
        reasons=pl.concat([part[2] for part in parts]).group_by("engine", "setting", "person", "reason").agg(pl.col("places").sum()).sort("engine", "setting", "person", "reason"),
        cost=pl.DataFrame(cost, infer_schema_length=None),
    )


def evaluate(joins: pl.DataFrame, control: pl.DataFrame, people: Sequence[str], missing: Sequence[str], fit: Fit = fit_join_calibration, max_quality: int | None = None) -> dict:
    """One engine and setting: the decision, its line, and the tables it rests on. `joins` and `control` hold scored joins only."""
    control_share = with_interval(control, ["person"]) if control.height else pl.DataFrame(schema={"person": pl.String, "share": pl.Float64})
    if missing:
        decision, line = decide(pl.DataFrame(), control_share, people, missing)
        return {"decision": decision, "line": line, "control": control_share}
    rotated = held_out(joins, fit, max_quality)
    judged = verdicts(rotated)
    final = fitted(joins, fit, max_quality)
    offered = offered_levels(rotated, judged, final, people)
    decision, line = decide(offered, control_share, people, missing)
    calibration = shipped_calibration(final, offered if decision == "offered" else offered.with_columns(pl.lit(False).alias("offered")))
    unstated = rotated.group_by("person").agg(pl.len().alias("joins"), pl.col("stated").is_null().sum().alias("no_quality_stated")).sort("person")
    return {"decision": decision, "line": line, "control": control_share, "verdicts": judged, "levels": offered, "unstated": unstated, "calibration": calibration}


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
ControlContig = Annotated[str, typer.Option(help="The contig the scrambled panel is run on.")]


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
    control_contig: ControlContig = CONTROL_CONTIG,
    repeats: Annotated[int, typer.Option(min=1)] = REPEATS,
    control_repeats: Annotated[int, typer.Option(min=0, help="The control is judged on its main run alone.")] = 0,
    seed: int = 1,
    reference: Reference = None,
    collection: Collection = None,
    threads: Annotated[int, typer.Option(min=1, help="Per engine run.")] = 2,
    memory_gb: Annotated[float, typer.Option(help="Per engine run.")] = 8.0,
    max_parallel: Annotated[int, typer.Option(min=1, help="Runs at the same time; each takes its own threads and memory.")] = 1,
    dry_run: Annotated[bool, typer.Option("--dry-run", help="Say what would run, and stop.")] = False,
) -> None:
    """Phase each person with each engine; a finished run is not done again."""
    known(person, PEOPLE, "person")
    known(engine, ENGINES, "engine")
    base = open_panel(panel)
    engines = {name: make_engine(name, programs) for name in engine}
    map_digest = file_sha256(genetic_map) if genetic_map.is_file() else GeneticMap.from_plink(genetic_map).digest
    planned = planned_runs(person, engine, contig, control_contig)
    absent = sorted({one.contig for one in planned} - set(base.contigs))
    if absent:
        raise typer.BadParameter(f"the panel lacks {', '.join(absent)}")
    if dry_run:
        done = sum((out / one.folder / "run.json").exists() for one in planned)
        typer.echo(f"{len(planned)} runs planned, {done} with a record already; {sum(1 + (control_repeats if one.control else repeats) for one in planned)} engine runs in all")
        return
    inputs = {name: file_sha256(facet_path(out, name)) for name in person}
    tasks = []
    panels: dict[tuple[str, bool], Panel] = {}
    for one in planned:
        if (one.person, False) not in panels:
            panels[one.person, False] = open_panel(panel_without(base, one.person, out, threads))
        if one.control and (one.person, True) not in panels:
            clean = panels[one.person, False]
            folder = made_once(out / "panels" / f"{clean.digest[:12]}-scrambled-{seed}", lambda to, clean=clean: scramble_panel(clean, to, seed=seed))
            panels[one.person, True] = open_panel(folder)
        used = panels[one.person, one.control]
        program = engines[one.engine]
        key = {
            "input_sha256": inputs[one.person], "base_panel_digest": base.digest, "panel_digest": used.digest, "map_digest": map_digest, "collection": collection,
            "engine": program.name, "engine_version": program.version, "engine_sha256": program.sha256,
            "seed": seed, "repeats": control_repeats if one.control else repeats, "contig": one.contig, "silence_as_reference": one.silence,
        }
        if not finished(out / one.folder, key):
            tasks.append(Task(one, out, used.folder, genetic_map, programs, Assembly(reference, collection), key, threads, memory_gb))
    typer.echo(f"{len(planned)} runs planned, {len(planned) - len(tasks)} already done")
    failed = 0
    for i, (name, reason) in enumerate(completed(tasks, max_parallel), start=1):
        failed += reason is not None
        typer.echo(f"{i} of {len(tasks)}: {name}: {'done' if reason is None else 'failed, ' + reason}")
    if failed:
        typer.echo(f"{failed} runs failed; the same command tries them again", err=True)
        raise typer.Exit(1)


def completed(tasks: Sequence[Task], max_parallel: int) -> Iterable[tuple[str, str | None]]:
    """Each task's outcome as it ends. Processes, started fresh: polars does not survive a fork."""
    if max_parallel == 1:
        yield from map(execute, tasks)
        return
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
    control_contig: ControlContig = CONTROL_CONTIG,
) -> None:
    """Compare the joins with the key, apply the rule, and write the tables to `score/`."""
    known(person, PEOPLE, "person")
    known(engine, ENGINES, "engine")
    folder = out / "score"
    if folder.exists():
        shutil.rmtree(folder)
    folder.mkdir()
    planned = planned_runs(person, engine, contig, control_contig)
    missing = [one for one in planned if not (out / one.folder / "run.json").exists()]
    there = [one for one in planned if one not in missing]
    cm = GeneticMap.from_plink(genetic_map)
    tables: dict[str, pl.DataFrame] = {}
    main = read_runs([one for one in there if not one.control], out, cm) if any(not one.control for one in there) else None
    control = read_runs([one for one in there if one.control], out, cm) if any(one.control for one in there) else None
    decisions, calibrations, per_pair = [], [], {name: [] for name in ("control", "verdicts", "levels", "unstated")}
    empty = pl.DataFrame(schema={"engine": pl.String, "setting": pl.String, "judged": pl.String})
    scored = (main.joins if main else empty).filter(pl.col("judged") == "scored")
    shuffled = (control.joins if control else empty).filter(pl.col("judged") == "scored")
    for name in engine:
        for silence, setting in SETTINGS.items():
            mine = (pl.col("engine") == name) & (pl.col("setting") == setting)
            lacking = [str(one) for one in missing if one.engine == name and one.silence == silence]
            result = evaluate(scored.filter(mine), shuffled.filter(mine), person, lacking, max_quality=MAX_QUALITY)
            decisions.append({"engine": name, "setting": setting, "decision": result["decision"], "line": result["line"]})
            label = [pl.lit(name).alias("engine"), pl.lit(setting).alias("setting")]
            for table, parts in per_pair.items():
                if table in result and result[table].height:
                    parts.append(result[table].select(*label, pl.all()))
            if "calibration" in result:
                result["calibration"].write_parquet(folder / f"calibration-{name}-{setting}.parquet")
                calibrations.append(result["calibration"].select(pl.lit(setting).alias("setting"), pl.all()))
    tables |= {table: pl.concat(parts) for table, parts in per_pair.items() if parts}
    if calibrations:
        tables["calibration"] = pl.concat(calibrations)
    if main is not None:
        pair = ["engine", "setting"]
        repeats = max(one["repeats"] for one in (json.loads((out / p.folder / "run.json").read_text())["key"] for p in there if not p.control))
        tables |= {
            "by_person": with_interval(scored, [*pair, "person"]),
            "by_distance": with_interval(scored, [*pair, "distance_class"]),
            "by_band": with_interval(scored, [*pair, "band"]),
            "by_distance_and_band": with_interval(scored, [*pair, "distance_class", "band"]),
            "rank": rank_table(scored),
            "separation": separation(scored),
            "majority": majority_table(scored),
            "repeats": repeats_curve(scored, repeats),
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
    settings = {"people": person, "engines": engine, "contigs": contig, "control_contig": control_contig, "limit_factor": LIMIT_FACTOR, "block_cm": BLOCK_CM, "control_range": CONTROL_RANGE, "max_quality": MAX_QUALITY}
    keys = {str(one): json.loads((out / one.folder / "run.json").read_text())["key"] for one in there}
    (folder / "decision.json").write_text(json.dumps({"decisions": decisions, "missing": [str(one) for one in missing], "settings": settings, "runs": keys}, indent=1))
    for one in decisions:
        typer.echo(f"{one['engine']}, {one['setting']}: {one['decision']} ({one['line']})")


SECTIONS = (
    ("control", "Control: the scrambled panel", "The share of wrong joins, which must be a coin toss."),
    ("verdicts", "Each quality level, on the person left out", "The calibration was fitted on the other people. `limit` is twice the promised share; `open` counts as missed."),
    ("levels", "Levels of the calibration fitted on everybody", "Offered where every level the rotation stated for the same joins was met; `offered as` is the lowest of them."),
    ("unstated", "Joins the rotation gave no quality", "Their cell held too few joins, or no repeat phased both places."),
    ("calibration", "The calibration as it may be used", "Only the cells whose level is offered; any other join has no quality."),
    ("by_person", "Wrong joins by person", "All scored joins, no quality asked."),
    ("by_distance", "Wrong joins by distance", ""),
    ("by_band", "Wrong joins by the frequency of the rarer place", ""),
    ("by_distance_and_band", "Wrong joins by distance and frequency", ""),
    ("unphased", "Neighbours left unjoined", "Sent heterozygous neighbours whose phase the key knows, and those of them the engine did not join."),
    ("reasons", "Heterozygous places left unphased, by reason", ""),
    ("judged", "Which joins were scored", "`key silent`: the key does not phase both places in one set. `keys disagree`: left out. `two keys answer`: joins both keys phase."),
    ("rank", "Rank against error", "Joins by the number of repeats that disputed them."),
    ("separation", "Does the rank separate?", "The chance that a wrong join ranks below a right one; 0.5 says it does not."),
    ("majority", "Reported only: the repeats' majority against the main run", "Not used for the decision."),
    ("repeats", "Reported only: fewer repeats", "Joins that no repeat disputes, as the mean over every choice of that many repeats. Not used for the decision."),
    ("cost", "Time and memory", "`program seconds` adds the engine's runs up; `seconds` is the whole call."),
)


@app.command()
def report(out: Out, to: Annotated[Path | None, typer.Option(help="Where to write it; `OUT/report.md` by default.")] = None) -> None:
    """Write the decision and the tables as markdown."""
    folder = out / "score"
    result = json.loads((folder / "decision.json").read_text())
    settings = result["settings"]
    low, high = settings["control_range"]
    lines = ["# Gate C2: is the stated confidence of a join true?", "", markdown(pl.DataFrame(result["decisions"])), ""]
    levels = folder / "levels.parquet"
    if levels.exists():
        offered = pl.read_parquet(levels).filter(pl.col("offered"))
        for one in (one for one in result["decisions"] if one["decision"] == "offered"):
            mine = offered.filter((pl.col("engine") == one["engine"]) & (pl.col("setting") == one["setting"]))
            named = ", ".join(f"Q{quality}" for quality in sorted(set(mine["offered_as"]), reverse=True))
            lines += [f"- {one['engine']}, {one['setting']}: qualities that may be stated: {named}; {mine['joins'].sum()} scored joins hold one."]
        lines += [""]
    lines += [
        f"**The rule**, fixed before the runs. Line 1: every planned run is there. Line 2: the scrambled panel gives {low:.0%} to {high:.0%} wrong joins on every person. "
        f"Line 3: a level is met where the share wrong, on a person the calibration never saw, is at most {settings['limit_factor']:g} times the promised one, by a 95% interval over "
        f"blocks of {settings['block_cm']:g} cM; an open level counts as missed; with none left phasing is not offered. Line 4: otherwise the levels met on everybody are offered.",
        "",
        f"People: {', '.join(settings['people'])}. Contigs: {', '.join(settings['contigs'])}; control on {settings['control_contig']}. "
        + (f"No quality above Q{settings['max_quality']} is stated. " if settings["max_quality"] else "") + "Public data only.",
        "",
        "**Read with care.** One key scores HG001 and HG005, so its own errors count as the engine's; HG002's two keys show how often keys differ. The keys leave their hard places unphased, and "
        "those are not judged. `silence_as_reference` tells the engine that every place a key does not hold is reference, which these keys do not claim outside their confident regions. "
        "A join is between neighbours: over many joins the errors add up.",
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
    target = to or out / "report.md"
    target.write_text("\n".join(lines))
    typer.echo(f"wrote {target.name}")


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    app()
