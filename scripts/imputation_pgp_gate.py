"""The array go or no-go on real people: do imputed chances from a consumer chip hold against the same person's genome (RM366, D14).

The people are PGP-HMS participants (consented, CC0) who have a 23andMe export and were sequenced by PGP itself. Five steps,
each resumable, each reading what the one before it left under `--work`:

    uv run python scripts/imputation_pgp_gate.py pairs   --work W --participants P
    uv run python scripts/imputation_pgp_gate.py prepare --work W --reference STORE --chain GRCh37=hg19ToHg38.over.chain.gz
    uv run python scripts/imputation_pgp_gate.py run     --work W --panel PANEL --reference STORE --map plink.GRCh38.map --jar beagle.jar --max-parallel 2
    uv run python scripts/imputation_pgp_gate.py score   --work W --panel PANEL
    uv run python scripts/imputation_pgp_gate.py report  --work W

Set `JUST_VCF_CACHE_DIR` first, to a fast place with 2 GB to spare for each process: a Complete Genomics file's rows are spilled there while
its pair is looked at, and removed when that pair is settled. `--work` may lie in memory too: it holds megabytes a person. STORE is a refget store holding each
source build and GRCh38.

**Which truth can say no.** Complete Genomics' files state the places they called reference, so an allele they do not show was
looked for. PGP's merged freeBayes and VarScan2 VCFs hold variant rows alone: a silence there may be a place nobody could read.
From those people only the places where sequencing shows the allele are taken; places so chosen cannot measure honesty or information,
so they have a table of their own and never count towards the decision.

**What is scored:** the single-base changes `joined_view` calls imputed, on the test contigs. A second alternate at a position the chip
measured is measured, whatever the engine printed for it. Imputed insertions and deletions are counted and not scored: the two sources spell
and place them differently, and a miss could be either.

**What is kept is checked before it is used.** A prepared pair is made again when a rule, a chain or a source changed; a run when anything its
rows depend on changed (`RunIdentity`) or its files are not the ones it wrote. A decision needs every counted person on every test
chromosome, controls included: until then the report says "Incomplete".

**Where a genotype may go:** the files under `--work`, which hold participants' ids and genotypes and stay on the machine. The log,
`score.json` and the report hold counts and rates.
"""

import hashlib
import json
import logging
import os
import random
import shutil
import time
from collections import Counter
from collections.abc import Iterable, Iterator, Mapping, Sequence
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
from dataclasses import dataclass, replace
from enum import Enum
from functools import cache
from importlib import metadata, resources
from pathlib import Path

import numpy as np
import polars as pl
import pysam
import typer
from pydantic import BaseModel, ConfigDict

from just_vcf.cache import cache_dir, file_sha256
from just_vcf.imputation.beagle import Beagle
from just_vcf.imputation.contract import PANEL_SITES, SUPER_POPULATIONS, AlleleKind, ContigState, Engine, EngineError, FrequencyBand, Panel, PlaceState, RunRecord
from just_vcf.imputation.genetic_map import GeneticMap
from just_vcf.imputation.marks import Marks, Tally, Verdict, judge, tally, toward_rarer
from just_vcf.imputation.panel import open_panel
from just_vcf.imputation.quality import frequency_band
from just_vcf.imputation.view import impute_chip, joined_view
from just_vcf.liftover import LIFT_VERSION, Chain, liftover, read_chain
from just_vcf.loading import Loaded, load
from just_vcf.reference import RESOLVE_VERSION, ReferenceMismatchError, ReferenceStore, resolve_ref
from just_vcf.relatedness import DEFAULT_MIN_SITES, SECOND_DEGREE_FLOOR, Relatedness, king_robust, packaged_assemblies, packaged_panel, relatedness, same_person
from just_vcf.schema import SCHEMA_VERSION, AbsenceMeans, unstated_sequence_alt
from just_vcf.site_genotypes import SiteBasis, facet_of, read_site_genotypes
from just_vcf.sniff import Sniffed, SniffOutcome, sniff
from just_vcf.store import Store

logger = logging.getLogger("imputation_pgp_gate")
app = typer.Typer(add_completion=False, no_args_is_help=True)

# --- the rule, fixed before the first result --------------------------------------------------------

CHIPS = ("23andme_v1_v2", "23andme_v3", "23andme_v4", "23andme_v5")
DECIDING_CHIPS = ("23andme_v3", "23andme_v4")
"""The chips with enough people whose genome states reference; the others are reported only."""
PEOPLE_PER_CHIP = 12
"""Two more than a decision needs, against losses after admission."""
TAKE_EVERYONE = frozenset({"23andme_v5"})
MIN_PEOPLE_TO_DECIDE = 10
MIN_PLACES_PER_PERSON = 10_000
"""Scored places of the deciding band each person must bring, to the marks and to each control: a control that failed on a handful of
places would have shown nothing."""
MIN_PLACES_PER_CHROMOSOME = 2_000
"""Of these, at least so many on each test chromosome: a run that finished and left nothing to score there is no evidence for it."""
MIN_DEPTH = 30.0
MIN_AGREEMENT = 0.99
MIN_COMMON_PLACES = DEFAULT_MIN_SITES
TEST_CONTIGS = ("20", "21", "22")
SEED = 20261225
TARGET_BUILD = "GRCh38"
DECIDING_BAND = FrequencyBand.COMMON
"""The marks' limits (gap at most 5 points, information at least 0.5) are `just_vcf.imputation.marks`' defaults."""
KIN_SPACING = 20_000
"""Bases between the common places a chip and the panel's people are compared at."""
KIN_MIN_FREQUENCY = 0.05
MIN_KIN_PLACES = 2_000
"""Below this, chance alone brings the highest of 3,202 unrelated people's kinship to the second-degree limit (0.13 at 600 places, 0.065 at 3,000,
simulated), and a stranger would be turned away as kin."""

GENOME_BASES = 3.1e9
"""GRCh37's length, Ns included, so a depth from a mapping yield is not flattered."""

CHIP_FORMATS = frozenset({"23andme", "23andme_csv"})
TRUTH_FORMATS = ("cgi_var", "cgi_master_var", "vcf_cgi", "vcf_freebayes_varscan2")
"""PGP's own sequencing, in the order a person's files are preferred."""
BLOCK_FORMATS = frozenset(TRUTH_FORMATS[:2])
"""Those that write the spans they called reference as rows of their own."""
SEQUENCING_FOLDERS = ("arvados-", "evidence-")

RUN_RULE = 2
"""Raise it when what `run` sends to the engine or keeps of its answer changes: the runs kept are then made again."""
RUN_CODE = ("beagle.py", "engine_io.py", "genetic_map.py", "markers.py", "view.py")
"""The modules of `just_vcf.imputation` a run's rows come out of; a change in one makes the runs again."""

EQUAL_HEIGHTS: dict[str, bool] = {} if int(pl.__version__.partition(".")[0]) >= 2 else {"strict": True}
"""polars 1.x pads the shorter frame of a horizontal concat unless told not to; 2.x never does and deprecates the argument."""

PANEL, BEST_GROUP = "panel", "best_group"
_ALLELE = ["chrom", "pos", "ref", "alt"]
SHUFFLED = "shuffled"
UNKNOWN = 255


class Truth(str, Enum):
    REFERENCE_STATED = "reference_stated"
    VARIANTS_ONLY = "variants_only"


class PairState(str, Enum):
    ADMITTED = "admitted"
    BUILD_UNSUPPORTED = "build_unsupported"
    """The chip file or every sequencing file is on a build the relatedness panel lacks: GRCh36, in PGP's older files."""
    BUILD_UNKNOWN = "build_unknown"
    DEPTH_BELOW_LIMIT = "depth_below_limit"
    ANOTHER_PERSON = "another_person"
    SAME_PERSON_NOT_SHOWN = "same_person_not_shown"
    TOO_FEW_COMMON_PLACES = "too_few_common_places"
    AGREEMENT_BELOW_LIMIT = "agreement_below_limit"
    UNREADABLE = "unreadable"


class PanelTie(str, Enum):
    NONE_CLOSE = "none_close"
    """Nobody in the panel is second degree or closer on the test contigs. Farther relatives cannot be excluded from three contigs."""
    CLOSE = "close"
    UNKNOWN = "unknown"


class Pair(BaseModel):
    """One person's chip file and genome. Local only: it names the participant."""

    model_config = ConfigDict(frozen=True)

    person: str
    chip: str
    state: PairState
    chip_path: str
    chip_build: str | None = None
    truth_path: str | None = None
    truth_format: str | None = None
    truth_build: str | None = None
    truth: Truth | None = None
    depth: float | None = None
    """Null: the files state none."""
    kinship: float | None = None
    band: str | None = None
    common_places: int | None = None
    agreement: float | None = None
    seconds: float = 0.0

    @property
    def key(self) -> str:
        return f"{self.person}-{self.chip}"


# --- files under --work -----------------------------------------------------------------------------


def _write_json(path: Path, value: BaseModel | dict) -> None:
    """Whole or not at all: a file that exists was finished."""
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_name(f"{path.name}.{os.getpid()}.part")
    part.write_text(value.model_dump_json(indent=1) if isinstance(value, BaseModel) else json.dumps(value, indent=1, sort_keys=True))
    os.replace(part, path)


def _write_parquet(path: Path, frame: pl.DataFrame) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_name(f"{path.name}.{os.getpid()}.part")
    frame.write_parquet(part)
    os.replace(part, path)


def pair_path(work: Path, person: str, chip: str) -> Path:
    return work / "pairs" / f"{person}-{chip}.json"


def pair_digest(pair: Pair) -> str:
    """The pair as it was settled."""
    return _digest(pair.model_dump(mode="json"))


@contextmanager
def passing_cache() -> Iterator[Path]:
    """just-vcf's cache in a folder of its own for as long as one pair is looked at, removed whatever happens. Nothing lazy that was read
    inside may be used after. What a process that was killed left is removed too. For one thread: it sets the process's environment."""
    before, base = os.environ.get("JUST_VCF_CACHE_DIR"), cache_dir()
    for left in base.glob("pgp-gate-*"):
        if not Path("/proc", left.name.rpartition("-")[2]).is_dir():
            shutil.rmtree(left, ignore_errors=True)
    own = base / f"pgp-gate-{os.getpid()}"
    own.mkdir(parents=True)
    os.environ["JUST_VCF_CACHE_DIR"] = str(own)
    try:
        yield own
    finally:
        if before is None:
            del os.environ["JUST_VCF_CACHE_DIR"]
        else:
            os.environ["JUST_VCF_CACHE_DIR"] = before
        shutil.rmtree(own, ignore_errors=True)


def read_pairs(work: Path) -> list[Pair]:
    """Every pair looked at, in the order they were drawn per chip."""
    found = [Pair.model_validate_json(path.read_text()) for path in sorted((work / "pairs").glob("*.json"))]
    order = {(chip, person): at for chip in CHIPS for at, person in enumerate(draw_order({pair.person for pair in found if pair.chip == chip}, chip))}
    return sorted(found, key=lambda pair: (CHIPS.index(pair.chip), order[pair.chip, pair.person]))


class Prepared(BaseModel):
    """What `prepare` left of one pair, and what it was made from (`key`)."""

    model_config = ConfigDict(frozen=True)

    key: dict[str, str]
    folder: str
    """Beside this file; named by the key, so a pair prepared again never mixes with the one before."""
    rows: dict[str, int]
    chip_left_behind: dict[str, int]
    truth_left_behind: dict[str, int]
    seconds: float


def rule_versions() -> dict[str, str]:
    """The versions of just-vcf's rules a prepared facet's rows depend on."""
    return {"lift": str(LIFT_VERSION), "resolve": str(RESOLVE_VERSION), "schema": SCHEMA_VERSION}


def prepared(work: Path, pair: Pair) -> Prepared | None:
    """The pair as `prepare` left it, or None where it did not, or did under other rules than this just-vcf's or from another admission."""
    path = work / "prepared" / pair.key / "done.json"
    if not path.is_file() or "key" not in (kept := json.loads(path.read_text())):
        return None
    return Prepared.model_validate(kept) if {**rule_versions(), "pair": pair_digest(pair)}.items() <= kept["key"].items() else None


def prepared_pairs(work: Path) -> list[Pair]:
    return [pair for pair in read_pairs(work) if pair.state is PairState.ADMITTED and prepared(work, pair)]


def _prepared_folder(work: Path, pair: Pair, which: str) -> Path:
    kept = prepared(work, pair)
    if kept is None:
        raise ValueError("a pair was asked for that is not prepared")
    return work / "prepared" / pair.key / kept.folder / which


def _prepared(work: Path, pair: Pair, which: str) -> Loaded:
    return Store.open(_prepared_folder(work, pair, which)).loaded()


def prepared_digest(work: Path, pair: Pair, which: str) -> str:
    """What the prepared chip or genome holds now: over its frames' bytes, so a changed or damaged file is another one."""
    folder = _prepared_folder(work, pair, which)
    return _digest([[str(path.relative_to(folder)), file_sha256(path)] for path in sorted(folder.rglob("*.parquet"))])


def _digest(value: object) -> str:
    return hashlib.sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


# --- pairs --------------------------------------------------------------------------------------------


def draw_order(people: Iterable[str], chip: str, seed: int = SEED) -> list[str]:
    """People in an order fixed by the seed and the chip, whatever order they were found in."""
    drawn = sorted(people)
    random.Random(f"{seed}:{chip}").shuffle(drawn)
    return drawn


def stated_depth(summary: str) -> float | None:
    """Mean depth from a Complete Genomics summary: its gross mapping yield over the genome's length. None where it states none."""
    for line in summary.splitlines():
        cells = line.split("\t")
        if len(cells) >= 3 and cells[1].strip() == "Gross mapping yield (Gb)":
            try:
                return float(cells[2]) * 1e9 / GENOME_BASES
            except ValueError:
                return None
    return None


def _depth_beside(truth: Path) -> float | None:
    """The depth stated by the summary of the same Complete Genomics assembly, where it lies beside the file."""
    assembly = truth.name.partition("-")[2].partition(".")[0]
    summary = truth.with_name(f"summary-{assembly}.tsv")
    return stated_depth(summary.read_text(errors="replace")) if assembly and summary.is_file() else None


class SeenFile(BaseModel):
    """What one file was found to hold. Good for as long as its size and time are the same."""

    model_config = ConfigDict(frozen=True)

    size: int
    mtime_ns: int
    found: Sniffed
    chip: str | None = None
    """A chip file's version; `unreadable` where the file does not load, null where it was not asked."""


UNREADABLE_CHIP = "unreadable"


class Seen:
    """One person's files as an earlier survey found them, under `work/seen/`: 775 folders on a network share, and every chip file
    read whole for its version, are asked once. Another release of just-vcf asks again."""

    def __init__(self, work: Path, person: Path) -> None:
        self.person, self.path = person, work / "seen" / f"{person.name}.json"
        self.library = f"{metadata.version('just-vcf')} {SCHEMA_VERSION}"
        kept = json.loads(self.path.read_text()) if self.path.is_file() else {}
        same = kept.get("library") == self.library
        self.files = {name: SeenFile.model_validate(one) for name, one in kept["files"].items()} if same else {}
        self.changed = False

    def files_in(self, prefixes: tuple[str, ...]) -> list[Sniffed]:
        """What each data file in the person's folders of these kinds holds, told from its content; unrecognised ones left out."""
        folders = [folder for folder in sorted(self.person.iterdir()) if folder.name.startswith(prefixes) and folder.is_dir()]
        read = [self._file(path).found for folder in folders for path in sorted(folder.iterdir()) if path.is_file()]
        return [one for one in read if one]

    def chip(self, one: Sniffed) -> str | None:
        """The chip version of a file that `files_in` gave."""
        kept = self._file(one.path)
        if kept.chip is None:
            try:
                with passing_cache():
                    name = load(one).facets.select("chip").collect().item() or "unknown"
            except ValueError:
                name = UNREADABLE_CHIP
            self._keep(one.path, kept.model_copy(update={"chip": name}))
        return self._file(one.path).chip

    def save(self) -> None:
        if self.changed:
            _write_json(self.path, {"library": self.library, "files": {name: one.model_dump(mode="json") for name, one in self.files.items()}})
            self.changed = False

    def _file(self, path: Path) -> SeenFile:
        stat, kept = path.stat(), self.files.get(self._name(path))
        if kept is None or (kept.size, kept.mtime_ns) != (stat.st_size, stat.st_mtime_ns):
            kept = SeenFile(size=stat.st_size, mtime_ns=stat.st_mtime_ns, found=sniff(path))
            if kept.found.outcome is not SniffOutcome.UNREADABLE:
                self._keep(path, kept)
        return kept.model_copy(update={"found": kept.found.model_copy(update={"path": path})})

    def _keep(self, path: Path, one: SeenFile) -> None:
        self.files[self._name(path)], self.changed = one, True

    def _name(self, path: Path) -> str:
        return str(path.relative_to(self.person))


def ranked_truths(found: Sequence[Sniffed]) -> list[Sniffed]:
    """A person's sequencing files, best first: on a supported build, then by format, then the deepest."""
    usable = [one for one in found if one.format in TRUTH_FORMATS]
    supported = packaged_assemblies()
    return sorted(usable, key=lambda one: (one.build is not None and one.build not in supported, TRUTH_FORMATS.index(one.format), -(_depth_beside(one.path) or 0), str(one.path)))


def agreement(chip: Loaded, genome: Loaded, truth: Truth, sites: pl.DataFrame) -> tuple[int, float | None]:
    """Common places where both state a genotype, and the share where it is the same. A silence that states nothing is no genotype."""
    mine = read_site_genotypes(chip, facet_of(chip), sites)["count"]
    theirs = known_copies(genome, truth, sites)
    both = pl.DataFrame({"a": mine, "b": theirs}).drop_nulls()
    return both.height, both.select((pl.col("a") == pl.col("b")).mean()).item() if both.height else None


def facets_apart(loaded: Loaded) -> list[Loaded]:
    """One `Loaded` per facet, in facet order: PGP's merged VCFs hold freeBayes' calls and VarScan2's as two facets of one file."""
    names = loaded.facets.select("facet_id").collect()["facet_id"].to_list()
    if len(names) == 1:
        return [loaded]
    own = [pl.col("facet_id") == name for name in names]
    return [Loaded(facets=loaded.facets.filter(one), calls=loaded.calls.filter(one), blocks=loaded.blocks.filter(one), warnings=loaded.warnings) for one in own]


def known_copies(genome: Loaded, truth: Truth, sites: pl.DataFrame) -> pl.Series:
    """Copies of `effect_allele` in the person's genome at each site (`PANEL_SITE_COLUMNS`), null where it does not say."""
    return known_genotypes(genome, truth, sites)["copies"]


def known_genotypes(genome: Loaded, truth: Truth, sites: pl.DataFrame) -> pl.DataFrame:
    """At each site the `copies` of `effect_allele` and of the `reference` in the person's genome, both null where it does not say. They may
    add up to less than two: the rest is a third allele. Of two callers either one's answer is taken, and where they differ the genome does
    not say."""
    each = [_facet_copies(one, truth, sites).rename(lambda name, at=at: f"{name} {at}") for at, one in enumerate(facets_apart(genome))]
    names = {name: pl.col([f"{name} {at}" for at in range(len(each))]) for name in ("copies", "reference")}
    agree = pl.all_horizontal(pl.min_horizontal(one) == pl.max_horizontal(one) for one in names.values())
    return pl.concat(each, how="horizontal", **EQUAL_HEIGHTS).select(pl.when(agree).then(pl.min_horizontal(one)).alias(name) for name, one in names.items())


def truth_array(genome: Loaded, truth: Truth, sites: pl.DataFrame) -> np.ndarray:
    """`known_genotypes` at the panel's sites: a row per site, copies of the alternate and of the reference, `UNKNOWN` where it does not say."""
    return known_genotypes(genome, truth, as_places(sites)).fill_null(UNKNOWN).to_numpy()


def _facet_copies(genome: Loaded, truth: Truth, sites: pl.DataFrame) -> pl.DataFrame:
    """`known_genotypes` of one facet.

    just-vcf's own panel reading, with two changes. A place with no row is reference only inside a block the source called reference, whatever
    the facet says of silence: a lifted facet says nothing of it, since the chain has gaps, but its lifted blocks still state what they stated. A row holding
    an allele beyond the site's two still says how many copies of `effect_allele` it has: else a place with two alternates would be known only
    in people who lack the other one.
    """
    silence = AbsenceMeans.BLOCKS if truth is Truth.REFERENCE_STATED else AbsenceMeans.UNKNOWN
    read = read_site_genotypes(genome, replace(facet_of(genome), absence_means=silence.value), sites)
    beyond = read.filter(pl.col("basis") == SiteBasis.UNUSABLE.value).select("site").join(sites.with_row_index("site"), on="site", how="left")
    base = pl.element().is_in(["A", "C", "G", "T"])
    rows = (
        genome.calls.select("chrom", "pos", "ref", "gt_alleles", "split_signal", unstated_sequence_alt().alias("_unstated"))
        .join(beyond.lazy().select("chrom", "pos").unique(), on=["chrom", "pos"], how="semi")
        .collect()
        .filter(pl.len().over("chrom", "pos") == 1)
        .filter(
            pl.col("split_signal").is_null() & pl.col("ref").is_not_null() & ~pl.col("_unstated") & (pl.col("gt_alleles").list.len() == 2)
            & pl.col("gt_alleles").list.eval(base.fill_null(False)).list.all()
        )
    )
    counted = (
        beyond.join(rows, on=["chrom", "pos"], how="inner")
        .select("site", "ref_allele", "effect_allele", pl.col("gt_alleles").list.get(0).alias("_a"), pl.col("gt_alleles").list.get(1).alias("_b"))
        .select("site", *[
            (pl.col("_a") == pl.col(allele)).cast(pl.UInt8).add((pl.col("_b") == pl.col(allele)).cast(pl.UInt8)).alias(name)
            for name, allele in (("_beyond", "effect_allele"), ("_beyond_reference", "ref_allele"))
        ])
    )
    return (
        read.join(counted, on="site", how="left", maintain_order="left")
        .select(pl.coalesce("count", "_beyond").cast(pl.UInt8).alias("copies"), pl.coalesce(2 - pl.col("count"), "_beyond_reference").cast(pl.UInt8).alias("reference"))
    )


def truth_of(genome: Loaded) -> Truth:
    """Whether the source states the places it called reference, as blocks. Asked of the file as loaded, before any lift. A file that leaves
    out what it called reference does not count: once lifted, its silence and a gap of the chain look the same."""
    means = set(genome.facets.select(pl.col("absence_means").cast(pl.String)).collect()["absence_means"])
    return Truth.REFERENCE_STATED if means == {AbsenceMeans.BLOCKS.value} else Truth.VARIANTS_ONLY


def _build_of(loaded: Loaded) -> str | None:
    """The one build every facet is on, or None."""
    builds = set(loaded.facets.select("assembly_label").collect()["assembly_label"])
    return builds.pop() if len(builds) == 1 else None


def one_person(chip: Loaded, genome: Loaded) -> tuple[bool | None, Relatedness]:
    """Whether chip and genome are one person's, and the comparison shown for it. Each caller's facet is compared alone: one that says no
    outweighs one that says yes, and one that cannot tell says nothing. Shown: the comparison over the most places."""
    each = facets_apart(genome)
    answers = {same_person(chip, one) for one in each}
    shown = max((relatedness(chip, one) for one in each), key=lambda found: found.n_sites or 0)
    return (False if False in answers else True if True in answers else None), shown


def check_pair(person: str, chip_name: str, chip_file: Sniffed, truths: Sequence[Sniffed], keep: Path | None = None) -> Pair:
    """Whether the two files are one person's, agree, and are deep enough. Every answer short of yes has its own state.

    Reading a whole genome is most of the work, so an admitted one's test contigs are kept under `keep` for `prepare`.
    """
    begun, best = time.monotonic(), truths[0]
    known: dict[str, object] = {
        "person": person, "chip": chip_name, "chip_path": str(chip_file.path), "chip_build": chip_file.build, "truth_path": str(best.path),
        "truth_format": best.format, "truth_build": best.build, "depth": _depth_beside(best.path),
    }

    def answer(state: PairState) -> Pair:
        return Pair(**known, state=state, seconds=round(time.monotonic() - begun, 1))

    for build in (chip_file.build, best.build):
        if build is not None and build not in packaged_assemblies():
            return answer(PairState.BUILD_UNSUPPORTED)
    if known["depth"] is not None and known["depth"] < MIN_DEPTH:
        return answer(PairState.DEPTH_BELOW_LIMIT)
    try:
        chip, genome = load(chip_file, subject=person), load(best, subject=person)
    except (ValueError, OSError) as error:
        logger.warning("a file could not be read: %s", type(error).__name__)
        return answer(PairState.UNREADABLE)
    builds = [_build_of(one) for one in (chip, genome)]
    known |= {"chip_build": builds[0], "truth_build": builds[1], "truth": truth_of(genome)}
    if None in builds:
        return answer(PairState.BUILD_UNKNOWN)
    if builds[0] != builds[1] or builds[0] not in packaged_assemblies():
        return answer(PairState.BUILD_UNSUPPORTED)
    same, found = one_person(chip, genome)
    known |= {"kinship": found.kinship, "band": found.band.value}
    if same is None:
        return answer(PairState.SAME_PERSON_NOT_SHOWN)
    if not same:
        return answer(PairState.ANOTHER_PERSON)
    known["common_places"], known["agreement"] = agreement(chip, genome, known["truth"], packaged_panel(builds[0]).sites)
    if known["common_places"] < MIN_COMMON_PLACES:
        return answer(PairState.TOO_FEW_COMMON_PLACES)
    if known["agreement"] < MIN_AGREEMENT:
        return answer(PairState.AGREEMENT_BELOW_LIMIT)
    if keep is not None:
        Store.open(keep, subject=person).add(on_contigs(genome, TEST_CONTIGS))
    return answer(PairState.ADMITTED)


def survey(participants: Path, limit: int | None, work: Path) -> tuple[dict[str, dict[str, tuple[Sniffed, list[Sniffed]]]], Counter[str]]:
    """Per chip and person the chip file and the ranked sequencing files, and counts of what was found.

    Files are taken for what they hold, never for their label. A person with two versions of the chip counts in both. What each file
    holds is kept as it is learned (`Seen`), so a survey that was stopped goes on where it was.
    """
    counts: Counter[str] = Counter()
    found: dict[str, dict[str, tuple[Sniffed, list[Sniffed]]]] = {chip: {} for chip in CHIPS}
    people = [path for path in sorted(participants.iterdir()) if path.is_dir()]
    random.Random(SEED).shuffle(people)
    begun = time.monotonic()
    for at, person in enumerate(people, start=1):
        if at % 50 == 0:
            logger.info("survey: %d of %d folders, %d people with both files, %.0f s", at, len(people), counts["people_with_both"], time.monotonic() - begun)
        if not any(part.name.startswith(SEQUENCING_FOLDERS) for part in person.iterdir()):
            continue
        seen = Seen(work, person)
        chips = [one for one in seen.files_in(("upload-",)) if one.format in CHIP_FORMATS]
        if chips:
            if limit is not None and counts["people_with_both"] >= limit:
                break
            truths = ranked_truths(seen.files_in(SEQUENCING_FOLDERS))
            counts["people_with_both" if truths else "people_without_a_readable_genome"] += 1
            for one in sorted(chips, key=lambda one: (one.build is not None and one.build not in packaged_assemblies(), str(one.path))) if truths else ():
                name = seen.chip(one)
                if name == UNREADABLE_CHIP:
                    counts["chip_files_unreadable"] += 1
                elif name not in CHIPS:
                    counts["chip_files_of_no_known_version"] += 1
                else:
                    found[name].setdefault(person.name, (one, truths))
        seen.save()
    return found, counts


class Looked(BaseModel):
    """One person of a draw, as settled."""

    model_config = ConfigDict(frozen=True)

    person: str
    state: PairState
    pair: str
    """`pair_digest` of the pair file."""


def registered_order(pool: Mapping[str, bool], chip: str, seed: int = SEED) -> list[str]:
    """The order people are looked at in. `pool`: everybody with both files, and whether their genome states reference: those come first,
    since only they can decide."""
    order = draw_order(pool, chip, seed)
    return [name for name in order if pool[name]] + [name for name in order if not pool[name]]


def looked_at(work: Path, chip: str, people: Iterable[str]) -> tuple[Looked, ...]:
    """The people whose pair is settled, from their files."""
    found = [Pair.model_validate_json(pair_path(work, name, chip).read_text()) for name in people]
    return tuple(Looked(person=pair.person, state=pair.state, pair=pair_digest(pair)) for pair in found)


class Admission(BaseModel):
    """One chip's draw: from whom, by which rule, and everybody it looked at. Local only: it names participants."""

    model_config = ConfigDict(frozen=True)

    chip: str
    seed: int
    wanted: int
    limit: int | None
    """A trial's `--limit`: it saw a part of the participants."""
    pool: dict[str, bool]
    """Everybody with both files; true where the genome states reference."""
    looked_at: tuple[Looked, ...]

    @property
    def admitted(self) -> int:
        return sum(one.state is PairState.ADMITTED for one in self.looked_at)

    @property
    def registered(self) -> bool:
        """Whether this is the draw the rule names: everybody surveyed, the script's seed and number, people taken in that order. Any other
        is exploratory and decides nothing."""
        wanted = len(self.pool) if self.chip in TAKE_EVERYONE else PEOPLE_PER_CHIP
        in_order = [one.person for one in self.looked_at] == registered_order(self.pool, self.chip)[: len(self.looked_at)]
        return self.limit is None and self.seed == SEED and self.wanted == wanted and in_order

    @property
    def finished(self) -> bool:
        """Enough were admitted, or there is nobody left to look at."""
        return self.admitted >= self.wanted or len(self.looked_at) == len(self.pool)


def admission(work: Path, chip: str) -> Admission | None:
    """The chip's draw, or None where there is none, or one of a version that did not name its people."""
    path = work / "admission" / f"{chip}.json"
    if not path.is_file() or "pool" not in (kept := json.loads(path.read_text())):
        return None
    return Admission.model_validate(kept)


def cohort(work: Path, chip: str) -> tuple[list[Pair], Counter[str]]:
    """The admitted people of the chip's draw, and what is wrong with the draw or the files behind it: while anything is, the chip has no result."""
    wrong: Counter[str] = Counter()
    drawn = admission(work, chip)
    if drawn is None:
        wrong["no record of the draw of people"] += 1
        return [], wrong
    if not drawn.registered:
        wrong["the draw is exploratory, not the registered one"] += 1
    if not drawn.finished:
        wrong["the draw of people is not finished"] += 1
    files = {path.name for path in (work / "pairs").glob(f"*-{chip}.json")}
    named = {pair_path(work, one.person, chip).name for one in drawn.looked_at}
    if stray := len(files - named):
        wrong["a pair file of nobody the draw names"] += stray
    found = []
    for one in drawn.looked_at:
        path = pair_path(work, one.person, chip)
        if path.name not in files:
            wrong["the pair file of a person in the draw is missing"] += 1
            continue
        pair = Pair.model_validate_json(path.read_text())
        if (pair.person, pair.chip, pair.state, pair_digest(pair)) != (one.person, chip, one.state, one.pair):
            wrong["a pair file is not the one the draw recorded"] += 1
        elif pair.state is PairState.ADMITTED:
            found.append(pair)
    return found, wrong


@app.command()
def pairs(
    work: Path = typer.Option(..., help="where every step keeps its files; not the system disk"),
    participants: Path = typer.Option(..., help="PGP-HMS's participants folder"),
    per_chip: int = typer.Option(PEOPLE_PER_CHIP, help="admitted people wanted per chip"),
    limit: int | None = typer.Option(None, help="look at this many people at most (a trial)"),
    only_chip: list[str] = typer.Option(list(CHIPS), help="these chips only; one process per chip may share --work"),
) -> None:
    """Find and check the people who have both files, drawn by seed until enough are admitted per chip."""
    if set(only_chip) - set(CHIPS):
        raise typer.BadParameter(f"chips are {', '.join(CHIPS)}")
    found, counts = survey(participants, limit, work)
    for chip in only_chip:
        wanted = len(found[chip]) if chip in TAKE_EVERYONE else per_chip
        pool = {name: truths[0].format in BLOCK_FORMATS for name, (_, truths) in found[chip].items()}
        seen: list[str] = []
        admitted = 0
        for person in registered_order(pool, chip):
            if admitted >= wanted:
                break
            path = pair_path(work, person, chip)
            if path.is_file():
                pair = Pair.model_validate_json(path.read_text())
            else:
                logger.info("%s: reading a pair, %d admitted so far", chip, admitted)
                with passing_cache():
                    pair = check_pair(person, chip, *found[chip][person], keep=work / "read" / f"{person}-{chip}")
                _write_json(path, pair)
                logger.info("%s: %s, %s, %.0f s", chip, pair.state.value, pair.truth.value if pair.truth else "truth not read", pair.seconds)
            admitted += pair.state is PairState.ADMITTED
            seen.append(person)
        logger.info("%s: %d people with both files, %d admitted of %d wanted", chip, len(found[chip]), admitted, wanted)
        record = Admission(chip=chip, seed=SEED, wanted=wanted, limit=limit, pool=pool, looked_at=looked_at(work, chip, seen))
        _write_json(work / "admission" / f"{chip}.json", record)
    _write_json(work / "survey.json", {**counts, **{f"people_{chip}": len(found[chip]) for chip in CHIPS}})
    table = [pair.model_dump(mode="json") for pair in read_pairs(work)]
    if table:
        _write_parquet(work / "pairs.parquet", pl.DataFrame(table, infer_schema_length=None))


# --- prepare -----------------------------------------------------------------------------------------


def to_target(loaded: Loaded, store: ReferenceStore, chains: Mapping[str, Chain]) -> tuple[list[Loaded], dict[str, int]]:
    """Each facet with REF read and on GRCh38, and how many rows stayed behind, by reason. Raises `ReferenceMismatchError`
    where no chain leaves the facet's build."""
    there, left = [], Counter()
    for one in facets_apart(loaded):
        resolved = resolve_ref(one, store)
        build = _build_of(resolved)
        if build == TARGET_BUILD:
            there.append(resolved)
            continue
        if build not in chains:
            raise ReferenceMismatchError(f"no chain from {build} to {TARGET_BUILD} was given")
        lifted = liftover(resolved, chains[build], store, target=store.collection_for(TARGET_BUILD))
        there.append(lifted.loaded)
        left.update(lifted.reasons)
    return there, dict(left)


def manifests_digest() -> str:
    """What the chip manifests insertion and deletion codes are read with hold, by the files' bytes; `none` where none are configured."""
    configured = os.environ.get("JUST_VCF_MANIFESTS_DIR")
    if not configured:
        return "none"
    files = [path for path in sorted(Path(configured).iterdir()) if path.is_file()]
    return _digest([[path.name, _bytes_digest(path, path.stat().st_size, path.stat().st_mtime_ns)] for path in files])


@cache
def _bytes_digest(path: Path, size: int, mtime_ns: int) -> str:
    """A file's digest, read once while its size and time stay."""
    return file_sha256(path)


def preparation_key(pair: Pair, store: ReferenceStore, chains: Mapping[str, Chain]) -> dict[str, str]:
    """Everything a prepared pair's rows depend on: the source files, just-vcf's rules, the chains, the reference sequences and the chip
    manifests insertion and deletion codes are read with."""
    sources = {name: Path(path).stat() for name, path in (("chip_file", pair.chip_path), ("genome_file", pair.truth_path))}
    return {
        **rule_versions(),
        "pair": pair_digest(pair),
        **{name: f"{stat.st_size} {stat.st_mtime_ns}" for name, stat in sources.items()},
        **{f"chain {build}": chain.sha256 for build, chain in chains.items()},
        **{f"reference {build}": store.collection_for(build) for build in (*chains, TARGET_BUILD)},
        "manifests": manifests_digest(),
    }


def _read_genome(work: Path, pair: Pair) -> Loaded:
    """The genome's test contigs: those kept at admission, else read again from its file."""
    kept = work / "read" / pair.key
    whole = Store.open(kept).loaded() if (kept / "manifest.json").is_file() else load(Path(pair.truth_path), subject=pair.person)
    return on_contigs(whole, TEST_CONTIGS)


def contigs_read(loaded: Loaded) -> set[str]:
    """The contigs with at least one row whose REF was read."""
    return set(loaded.calls.filter(pl.col("ref").is_not_null()).select("chrom").unique().collect()["chrom"])


def on_contigs(loaded: Loaded, contigs: Sequence[str]) -> Loaded:
    keep = pl.col("chrom").is_in(list(contigs))
    return loaded.model_copy(update={"calls": loaded.calls.filter(keep), "blocks": loaded.blocks.filter(keep)})


@app.command()
def prepare(
    work: Path = typer.Option(...),
    reference: Path = typer.Option(..., help="a refget store holding the source builds and GRCh38"),
    chain: list[str] = typer.Option(..., help="BUILD=FILE, a chain from that build to GRCh38; once per build"),
    people: int | None = typer.Option(None, help="this many pairs at most"),
) -> None:
    """Bring each admitted pair to GRCh38: the whole chip file, and the genome's test contigs."""
    chains = {}
    for item in chain:
        build, _, path = item.partition("=")
        if not Path(path).is_file():
            raise typer.BadParameter("a chain is given as BUILD=FILE, and the file must exist")
        chains[build] = read_chain(Path(path))
    store = ReferenceStore.open(reference)
    for pair in [pair for pair in read_pairs(work) if pair.state is PairState.ADMITTED][:people]:
        with passing_cache():
            prepare_pair(work, pair, store, chains)


def prepare_pair(work: Path, pair: Pair, store: ReferenceStore, chains: Mapping[str, Chain]) -> None:
    """One pair, unless it is there already under the same key."""
    folder = work / "prepared" / pair.key
    begun = time.monotonic()
    try:
        key = preparation_key(pair, store, chains)
        if (kept := prepared(work, pair)) and kept.key == key:
            return
        chips, chip_left = to_target(load(Path(pair.chip_path), subject=pair.person), store, chains)
        genomes, genome_left = to_target(_read_genome(work, pair), store, chains)
    except (ValueError, OSError) as error:
        # One pair's trouble, not the step's: said in the report, and tried again on the next call.
        _write_json(folder / "failed.json", {"error": type(error).__name__})
        logger.warning("%s: a pair could not be prepared: %s", pair.chip, type(error).__name__)
        return
    missing = sorted(set().union(*(set(TEST_CONTIGS) - set().union(*map(contigs_read, one)) for one in (chips, genomes))))
    if missing:
        raise typer.BadParameter(f"no row on chromosome {', '.join(missing)} was read: the reference store or the chain lacks it")
    made = _digest(key)[:12]
    for name, facets in (("chip", chips), ("truth", genomes)):
        for one in facets:
            Store.open(folder / made / name, subject=pair.person).add(one)
    rows = {name: sum(one.calls.select(pl.len()).collect().item() for one in facets) for name, facets in (("chip", chips), ("truth", genomes))}
    done = Prepared(key=key, folder=made, rows=rows, chip_left_behind=chip_left, truth_left_behind=genome_left, seconds=round(time.monotonic() - begun, 1))
    _write_json(folder / "done.json", done)
    (folder / "failed.json").unlink(missing_ok=True)
    logger.info("%s prepared: %s rows, left behind %d and %d, %.0f s", pair.chip, rows, sum(chip_left.values()), sum(genome_left.values()), done.seconds)


def pair_outcome(work: Path, pair: Pair) -> str:
    """The pair's state for the report, an admitted one's preparation included."""
    folder = work / "prepared" / pair.key
    if pair.state is not PairState.ADMITTED or prepared(work, pair):
        return pair.state.value
    if (folder / "failed.json").is_file():
        return f"admitted, not prepared: {json.loads((folder / 'failed.json').read_text())['error']}"
    return "admitted, not prepared yet"


# --- run ---------------------------------------------------------------------------------------------


def _known_contigs(contigs: Sequence[str]) -> list[str]:
    """`prepare` brings the genomes' test contigs alone, so another would have no truth."""
    if not contigs or set(contigs) - set(TEST_CONTIGS):
        raise typer.BadParameter(f"the test chromosomes are {', '.join(TEST_CONTIGS)}")
    return [contig for contig in TEST_CONTIGS if contig in contigs]


def panel_records(panel: Panel, contigs: Sequence[str]) -> pl.DataFrame:
    """Every record the panel holds on `contigs`, in file order: what an engine's answer must cover, no more and no less."""
    return pl.scan_parquet(panel.sites).filter(pl.col("chrom").is_in(list(contigs))).select(PANEL_SITES.names()).collect()


def _one_base() -> pl.Expr:
    return (pl.col("ref").str.len_chars() == 1) & (pl.col("alt").str.len_chars() == 1)


_COUNTS = ("", *(f"_{group}" for group in SUPER_POPULATIONS))


def only_snvs(records: pl.DataFrame) -> pl.DataFrame:
    """The single-base records, told by their alleles, with `site` their number, `rc` the copies of the reference itself (in `rc_AFR` and so
    on by group: whoever holds none of the position's alternates) and the band of the rarer of alternate and reference."""
    other = records.filter(_one_base() != (pl.col("kind").cast(pl.String) == AlleleKind.SNV.value)).height
    if other:
        raise ValueError(f"the panel's site table calls {other} record(s) another kind than their alleles say")
    alternates = [pl.col(f"ac{of}").cast(pl.Int64).sum().over("chrom", "pos") for of in _COUNTS]
    counted = records.with_columns((pl.col(f"an{of}").cast(pl.Int64) - taken).clip(lower_bound=0).alias(f"rc{of}") for of, taken in zip(_COUNTS, alternates, strict=True))
    rarer = pl.when(_reference_is_rarer()).then(frequency_band(pl.col("rc"), pl.col("an"))).otherwise(frequency_band(pl.col("ac"), pl.col("an")))
    return counted.filter(_one_base()).with_columns(rarer.cast(pl.String).alias("band")).with_row_index("site")


def _reference_is_rarer() -> pl.Expr:
    return pl.col("ac").cast(pl.Float64) / pl.col("an") > 0.5


def snv_sites(panel: Panel, contigs: Sequence[str]) -> pl.DataFrame:
    return only_snvs(panel_records(panel, contigs))


def as_places(sites: pl.DataFrame) -> pl.DataFrame:
    """The panel's sites as `read_site_genotypes` asks for them."""
    return sites.select("chrom", "pos", pl.col("ref").alias("ref_allele"), pl.col("alt").alias("effect_allele"))


def shuffled_between_places(chip: Loaded, sites: pl.DataFrame, contigs: Sequence[str], *, seed: int) -> Loaded:
    """The control: the chip's genotypes dealt anew among its places on `contigs`, so each says nothing about its neighbours.

    Dealt only among places of one contig whose panel record has the same two bases, so every genotype stays one its place can hold and
    reaches the engine. A row on those contigs at no such place, or at one with two alternates, is left out: it would keep its true genotype.
    """
    two_bases = sites.filter(pl.len().over("chrom", "pos") == 1).select("chrom", "pos", pl.col("ref").alias("_ref"), pl.col("alt").alias("_alt"))
    calls = chip.calls.collect().with_row_index("_row")
    here = pl.col("chrom").is_in(list(contigs))
    dealt = calls.filter(here).join(two_bases, on=["chrom", "pos"], how="inner").filter(pl.col("ref") == pl.col("_ref"))
    fits = pl.col("gt_alleles").list.eval((pl.element().str.len_chars() == 1).fill_null(True)).list.all()
    # An insertion probe's homozygous reference reads as one base twice; its code says that it is none.
    dealt = dealt.filter(fits & ~pl.col("source_gt").str.contains("[ID]").fill_null(False))
    dealt = dealt.with_columns(pl.Series("_draw", np.random.default_rng(seed).random(dealt.height)))
    moved = [name for name in ("alts", "gt_alleles", "gt", "source_gt", "source_alleles") if name in dealt.columns]
    group = ["chrom", "_ref", "_alt"]
    into, out_of = dealt.sort([*group, "_row"]), dealt.sort([*group, "_draw"])
    dealt = into.with_columns([out_of[name] for name in moved]).select(calls.columns)
    rows = pl.concat([calls.filter(~here), dealt]).sort("_row").drop("_row")
    return chip.model_copy(update={"calls": rows.lazy()})


def spaced_places(places: pl.DataFrame, spacing: int = KIN_SPACING) -> pl.DataFrame:
    """The first place in each stretch of `spacing` bases: neighbours travel together and would be counted as if they did not."""
    return (
        places.sort("chrom", "pos").with_columns((pl.col("pos") // spacing).alias("_stretch"))
        .unique(subset=["chrom", "_stretch"], keep="first", maintain_order=True).drop("_stretch")
    )


def kin_places(chip: Loaded, sites: pl.DataFrame) -> pl.DataFrame:
    """Common places of the panel this chip file has a genotype at, spread out; none strand-ambiguous or with two alternates."""
    frequency = pl.col("ac") / pl.col("an")
    common = sites.filter(
        frequency.is_between(KIN_MIN_FREQUENCY, 1 - KIN_MIN_FREQUENCY) & (pl.len().over("chrom", "pos") == 1)
        & ~pl.concat_str("ref", "alt").is_in(["AT", "TA", "CG", "GC"])
    )
    known = read_site_genotypes(chip, facet_of(chip), as_places(common))["count"].is_not_null()
    return spaced_places(common.filter(known).select("chrom", "pos", "ref", "alt"))


def panel_copies(panel: Panel, places: pl.DataFrame) -> np.ndarray:
    """Copies of the alternate allele: a row per person of the panel, a column per place."""
    columns = []
    for (chrom,), part in places.group_by("chrom", maintain_order=True):
        contig = panel.contigs[chrom]
        with pysam.VariantFile(str(contig.path), index_filename=str(contig.index)) as source:
            for pos, ref, alt in part.select("pos", "ref", "alt").iter_rows():
                record = next(one for one in source.fetch(contig.contig_name, pos - 1, pos) if one.pos == pos and one.ref == ref and one.alts == (alt,))
                genotypes = np.frombuffer("".join(cell[:3] for cell in str(record).rstrip().split("\t")[9:]).encode(), dtype=np.uint8).reshape(-1, 3)
                columns.append((genotypes[:, 0] == ord("1")).astype(np.uint8) + (genotypes[:, 2] == ord("1")))
    return np.stack(columns, axis=1) if columns else np.empty((0, 0), dtype=np.uint8)


def closest_in_panel(mine: np.ndarray, panel: np.ndarray, min_places: int = MIN_KIN_PLACES) -> tuple[PanelTie, float | None, int]:
    """The highest KING-robust kinship between a person and anyone in the panel, and the places it rests on. `UNKNOWN` in `mine` is no genotype."""
    known = mine != UNKNOWN
    mine, panel = mine[known], panel[:, known]
    if known.sum() < min_places or not len(panel):
        return PanelTie.UNKNOWN, None, int(known.sum())
    het = mine == 1
    both, theirs = (panel[:, het] == 1).sum(axis=1), (panel == 1).sum(axis=1)
    opposite = ((panel == 0) & (mine == 2)).sum(axis=1) + ((panel == 2) & (mine == 0)).sum(axis=1)
    found = [king_robust(int(het.sum()), int(b), int(s), int(o)) for b, s, o in zip(theirs, both, opposite, strict=True)]
    if any(kinship is None for kinship in found):
        return PanelTie.UNKNOWN, None, int(known.sum())
    return (PanelTie.CLOSE if max(found) > SECOND_DEGREE_FLOOR else PanelTie.NONE_CLOSE), max(found), int(known.sum())


def kept_tie(work: Path, pair: Pair, panel_digest: str) -> PanelTie | None:
    """The kinship answer kept for this pair's chip as prepared now, with this panel and these limits, or None."""
    path = _tie_path(work, pair, panel_digest)
    if not path.is_file():
        return None
    kept = json.loads(path.read_text())
    return PanelTie(kept["tie"]) if kept.get("made_from") == _tie_basis(work, pair) else None


def _tie_path(work: Path, pair: Pair, panel_digest: str) -> Path:
    return work / "ties" / panel_digest[:16] / f"{pair.key}.json"


def _tie_basis(work: Path, pair: Pair) -> list[object]:
    return [prepared_digest(work, pair, "chip"), KIN_SPACING, KIN_MIN_FREQUENCY, MIN_KIN_PLACES, list(TEST_CONTIGS)]


def check_panel_ties(work: Path, panel: Panel, sites: pl.DataFrame, todo: Sequence[Pair]) -> dict[str, PanelTie]:
    """Whether each person is in the panel or close kin of someone who is. Asked once per pair and kept."""
    ties: dict[str, PanelTie] = {}
    for chip_name in dict.fromkeys(pair.chip for pair in todo):
        places: pl.DataFrame | None = None
        people = np.empty((0, 0), dtype=np.uint8)
        for pair in [pair for pair in todo if pair.chip == chip_name]:
            tie = kept_tie(work, pair, panel.digest)
            if tie is None:
                chip = _prepared(work, pair, "chip")
                if places is None:
                    places = kin_places(chip, sites)
                    people = panel_copies(panel, places)
                mine = read_site_genotypes(chip, facet_of(chip), as_places(places))["count"].fill_null(UNKNOWN).to_numpy()
                tie, kinship, compared = closest_in_panel(mine, people)
                _write_json(_tie_path(work, pair, panel.digest), {"tie": tie.value, "highest_kinship": kinship, "places": compared, "made_from": _tie_basis(work, pair)})
            ties[pair.key] = tie
    return ties


class RunIdentity(BaseModel):
    """Everything a run's rows depend on. A kept run stands for another only where all of it is the same."""

    model_config = ConfigDict(frozen=True)

    chip: str
    """`prepared_digest` of the chip file and of the genome, as they are on disk."""
    truth: str
    shuffled: bool
    contig: str
    panel: str
    reference: str
    """The digest of the GRCh38 sequences insertions and deletions are aligned by."""
    genetic_map: str
    engine: str
    engine_version: str
    engine_sha256: str
    seed: int
    threads: int
    memory_gb: float
    code: str
    """`run_code()`."""

    def protocol(self) -> dict[str, str]:
        """What every run of one result must share."""
        return {name: str(value) for name, value in self.model_dump(exclude={"chip", "truth", "shuffled", "contig"}).items()}


@cache
def run_code() -> str:
    """The rules a run's rows were made by, `RUN_CODE` by its bytes."""
    folder = resources.files("just_vcf.imputation")
    return _digest([RUN_RULE, *(hashlib.sha256(folder.joinpath(name).read_bytes()).hexdigest() for name in RUN_CODE)])


class RunState(BaseModel):
    """What one chip file's run on one contig left. Written last: rows without it are an unfinished run's."""

    model_config = ConfigDict(frozen=True)

    state: ContigState
    reason: str | None
    identity: RunIdentity
    files: dict[str, str]
    """The digest of each file the run left; empty where it failed."""
    seconds: float
    peak_memory_mb: float | None
    record: RunRecord | None

    def settings(self) -> dict[str, str]:
        return self.record.settings if self.record else {}


def _run_folder(work: Path, pair: Pair, shuffled: bool) -> Path:
    return work / "runs" / (f"{pair.key}.{SHUFFLED}" if shuffled else pair.key)


def kept_run(folder: Path, contig: str, **expected: object) -> RunState | None:
    """The kept run of `contig`, done or failed, or None where there is none, one of the `expected` parts of its identity is another, or
    a file it left is not the one it wrote."""
    path = folder / f"{contig}.json"
    if not path.is_file() or "identity" not in (found := json.loads(path.read_text())):
        return None
    kept = RunState.model_validate(found)
    if any(getattr(kept.identity, name) != value for name, value in {**expected, "contig": contig}.items()):
        return None
    if kept.state is ContigState.DONE and set(kept.files) != {"rows", "sent"}:
        return None
    whole = all((file := _run_file(folder, contig, name)).is_file() and file_sha256(file) == digest for name, digest in kept.files.items())
    return kept if whole else None


def _run_file(folder: Path, contig: str, name: str) -> Path:
    return folder / f"{contig}.{name}.parquet"


def with_states(view: pl.DataFrame, records: pl.DataFrame) -> pl.DataFrame:
    """The joined view's state and chances for every one of the panel's `records`, in their order, and whether it allows a chance of the
    reference itself there (`literal`). A record it does not answer is refused."""
    answers = view.select(*_ALLELE, pl.col("state").cast(pl.String), "p0", "p1", "p2", pl.col("chance_reference").is_not_null().alias("literal"))
    rows = records.select(_ALLELE).join(answers, on=_ALLELE, how="left", maintain_order="left")
    if rows.height != records.height or rows["state"].null_count():
        raise ValueError(f"the joined view answers {rows.height - rows['state'].null_count()} times for {records.height} panel records")
    return rows


def _files_run(pair: Pair) -> tuple[bool, ...]:
    """The chip as it is, and shuffled where the person's genome can decide."""
    return (False, True) if pair.truth is Truth.REFERENCE_STATED else (False,)


def run_contig(
    work: Path, pair: Pair, identity: RunIdentity, panel: Panel, records: pl.DataFrame, sites: pl.DataFrame, engine: Engine, genetic_map: GeneticMap, reference: Path
) -> ContigState:
    """One run, and what it leaves: `rows`, every panel record of the contig (`records`) with the state and the chances the joined view gives
    it, and `sent`, the markers the engine was given."""
    folder, chrom, begun = _run_folder(work, pair, identity.shuffled), identity.contig, time.monotonic()
    chip = _prepared(work, pair, "chip")
    if identity.shuffled:
        # Each person dealt anew: one deal for all would give everybody's control the same accidents.
        chip = shuffled_between_places(chip, sites, (chrom,), seed=int(_digest([SEED, pair.key])[:15], 16))
    scratch = folder / "scratch" / chrom
    scratch.mkdir(parents=True, exist_ok=True)
    (folder / f"{chrom}.json").unlink(missing_ok=True)

    def leave(state: ContigState, reason: str | None, files: dict[str, str] | None = None, record: RunRecord | None = None, peak: float | None = None) -> ContigState:
        seconds = round(time.monotonic() - begun, 1)
        _write_json(folder / f"{chrom}.json", RunState(state=state, reason=reason, identity=identity, files=files or {}, seconds=seconds, peak_memory_mb=peak, record=record))
        return state

    try:
        # A store of its own: runs go side by side, and nothing says one opened store may be read from several threads.
        sequences = ReferenceStore.open(reference)
        done = impute_chip(
            chip, panel, engine, reference=sequences, genetic_map=genetic_map, seed=identity.seed, contigs=(chrom,), threads=identity.threads,
            memory_gb=identity.memory_gb, folder=scratch,
        )
        of_contig = next(one for one in done.record.contigs if one.chrom == chrom)
        if of_contig.state is not ContigState.DONE:
            return leave(ContigState.FAILED, of_contig.reason.value if of_contig.reason else None, record=done.record)
        rows = with_states(joined_view(done, records, reference=sequences), records)
    except EngineError as error:
        return leave(ContigState.FAILED, error.reason.value)
    except ValueError as error:
        # Refused by just-vcf: the message holds counts, and stays in the run's own file.
        logger.warning("a run was refused")
        return leave(ContigState.FAILED, f"refused: {error}")
    kept = {"rows": rows, "sent": done.fit.target.filter(pl.col("chrom") == chrom).select(*_ALLELE, "copies")}
    for name, frame in kept.items():
        _write_parquet(_run_file(folder, chrom, name), frame)
    peak = max((one.peak_memory_mb for one in of_contig.runs if one.peak_memory_mb is not None), default=None)
    return leave(ContigState.DONE, None, {name: file_sha256(_run_file(folder, chrom, name)) for name in kept}, done.record, peak)


@app.command()
def run(
    work: Path = typer.Option(...),
    panel: Path = typer.Option(..., help="the panel's folder"),
    reference: Path = typer.Option(..., help="the refget store `prepare` was given"),
    genetic_map: Path = typer.Option(..., "--map", help="a PLINK genetic map on GRCh38"),
    jar: Path = typer.Option(..., help="Beagle's jar"),
    java: str = typer.Option("java"),
    contig: list[str] = typer.Option(list(TEST_CONTIGS)),
    max_parallel: int = typer.Option(1, help="engine runs at once"),
    threads: int = typer.Option(2, help="threads per run"),
    memory_gb: float = typer.Option(8.0, help="memory per run"),
    people: int | None = typer.Option(None, help="this many pairs at most; 1 times one person"),
) -> None:
    """Impute each prepared chip file, one contig at a time, and beside each person who can decide the same file shuffled, as a control.
    A finished contig is kept for as long as nothing it was made from changes; a failed one is tried again."""
    contig = _known_contigs(contig)
    people_panel, distances, engine = open_panel(panel), GeneticMap.from_plink(genetic_map), Beagle(jar=jar, java=java)
    records = panel_records(people_panel, contig)
    sites = only_snvs(records)
    todo = prepared_pairs(work)[:people]
    # Kinship is asked on every test contig the panel holds, also where one alone is run.
    ties = check_panel_ties(work, people_panel, snv_sites(people_panel, [one for one in TEST_CONTIGS if one in people_panel.contigs]), todo)
    logger.info("kinship with the panel's people: %s", dict(Counter(tie.value for tie in ties.values())))
    todo = [pair for pair in todo if ties[pair.key] is PanelTie.NONE_CLOSE]

    common = {
        "panel": people_panel.digest, "reference": ReferenceStore.open(reference).collection_for(TARGET_BUILD), "genetic_map": file_sha256(genetic_map),
        "engine": engine.name, "engine_version": engine.version, "engine_sha256": engine.sha256,
        "seed": SEED, "threads": threads, "memory_gb": memory_gb, "code": run_code(),
    }
    jobs: list[tuple[Pair, RunIdentity]] = []
    for pair in todo:
        own = {which: prepared_digest(work, pair, which) for which in ("chip", "truth")}
        for shuffled in _files_run(pair):
            for one in contig:
                kept = kept_run(_run_folder(work, pair, shuffled), one, shuffled=shuffled, **own, **common)
                if kept is None or kept.state is not ContigState.DONE:
                    jobs.append((pair, RunIdentity(shuffled=shuffled, contig=one, **own, **common)))
    logger.info("%d runs to do, %d at once", len(jobs), max_parallel)

    def one_run(job: tuple[Pair, RunIdentity]) -> ContigState:
        return run_contig(work, *job, people_panel, records.filter(pl.col("chrom") == job[1].contig), sites, engine, distances, reference)

    states: Counter[str] = Counter()
    with ThreadPoolExecutor(max_workers=max_parallel) as pool:
        for state in pool.map(one_run, jobs):
            states[state.value] += 1
            logger.info("%d of %d runs: %s", states.total(), len(jobs), dict(states))


# --- score -------------------------------------------------------------------------------------------


def best_matching_group(sent: pl.DataFrame, sites: pl.DataFrame) -> str:
    """The super-population whose allele frequencies make the person's own measured markers most likely. The truth is not looked at.

    Frequencies are held off 0 and 1 by half an allele, so one marker unseen in a group does not rule it out.
    """
    snvs = sent.filter(_one_base())
    at = snvs.join(sites, on=_ALLELE, how="inner")
    if at.height != snvs.height:
        raise ValueError(f"{snvs.height - at.height} measured marker(s) are not in the panel's site table")
    if at.is_empty():
        raise ValueError("no measured marker is in the panel's site table")
    carried = pl.col("copies").cast(pl.Float64)
    shares = at.select(
        [
            (carried * ((pl.col(f"ac_{group}") + 0.5) / (pl.col(f"an_{group}") + 1)).log() + (2 - carried) * (1 - (pl.col(f"ac_{group}") + 0.5) / (pl.col(f"an_{group}") + 1)).log())
            .sum().alias(group)
            for group in SUPER_POPULATIONS
        ]
    ).row(0, named=True)
    return max(SUPER_POPULATIONS, key=lambda group: shares[group])


class Filled(BaseModel):
    """One person's imputed single-base places on every test contig, as positions in the site table."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    site: np.ndarray
    chances: np.ndarray
    literal: np.ndarray
    """Where the joined view allows a chance of the reference itself: nowhere else does "no alternate" mean two copies of it."""
    alternate: dict[str, np.ndarray]
    """The alternate's frequency, in the panel and in the person's best-matching super-population."""
    reference: dict[str, np.ndarray]
    """The reference's own, which is less than what the alternate leaves where a position has several."""
    group: str
    snvs: dict[str, int]
    """The panel's single-base records by the state the joined view gives them."""
    indels: int
    """Imputed insertions and deletions, not scored."""


def read_filled(folder: Path, records: pl.DataFrame, sites: pl.DataFrame, contigs: Sequence[str]) -> Filled:
    """The places the joined view calls imputed, from the files of a run finished on every one of `contigs`.

    `records` is every record of the panel there: the files must hold exactly these, in this order, so that no row can be lost on the way.
    """
    rows = pl.concat([pl.read_parquet(_run_file(folder, contig, "rows")) for contig in contigs])
    sent = pl.concat([pl.read_parquet(_run_file(folder, contig, "sent")) for contig in contigs])
    expected = pl.concat([records.filter(pl.col("chrom") == contig).select(_ALLELE) for contig in contigs])
    if not rows.select(_ALLELE).equals(expected):
        raise ValueError(f"a run's file does not hold the panel's {expected.height} records in their order ({rows.height} rows)")
    states = {state.value for state in PlaceState}
    if other := rows.filter(~pl.col("state").is_in(sorted(states)).fill_null(False)).height:
        raise ValueError(f"{other} row(s) of a run's file have no known state")
    group = best_matching_group(sent, sites)
    imputed = rows.filter(pl.col("state") == PlaceState.IMPUTED.value)
    snvs = imputed.filter(_one_base())
    at = snvs.join(sites, on=_ALLELE, how="inner", maintain_order="left")
    if at.height != snvs.height:
        raise ValueError(f"{snvs.height} imputed single-base places gave {at.height} in the site table")
    return as_filled(at, group, dict(sorted(rows.filter(_one_base()).group_by("state").len().iter_rows())), imputed.height - snvs.height)


def as_filled(at: pl.DataFrame, group: str, snvs: dict[str, int], indels: int) -> Filled:
    """`Filled` from the imputed single-base rows `at`, each beside its site's columns."""
    shares = {
        name: {of: at.select((pl.col(f"{count}{own}").cast(pl.Float64) / pl.col(f"an{own}")).alias("q")).to_series().to_numpy() for of, own in ((PANEL, ""), (BEST_GROUP, f"_{group}"))}
        for name, count in (("alternate", "ac"), ("reference", "rc"))
    }
    return Filled(
        site=at["site"].to_numpy(), chances=at.select("p0", "p1", "p2").to_numpy(), literal=at["literal"].fill_null(False).to_numpy(), group=group, snvs=snvs, indels=indels, **shares
    )


@dataclass(frozen=True)
class Tallied:
    """One person's sums, and what they rest on in the deciding band."""

    bands: dict[FrequencyBand, Tally]
    withheld: int
    """Known places left out: the reference is the rarer allele, and the engine's answer says nothing about it alone."""
    places: dict[str, int]
    """Scored places by chromosome."""


def tallies(filled: Filled, truth: np.ndarray, sites: pl.DataFrame, decimals: int) -> Tallied:
    """One person's sums per band, over the filled places where `truth` (`truth_array`) is known. Where the reference is the rarer allele it
    is asked about, by its own copies and frequency, and only where the joined view allows a chance of it."""
    known, bands = truth[filled.site], sites["band"].to_numpy()[filled.site]
    turned = filled.alternate[PANEL] > 0.5
    usable, answered = known[:, 0] != UNKNOWN, ~turned | filled.literal
    found = {}
    for band in FrequencyBand:
        take = usable & answered & (bands == band.value)
        cut = [{name: values[take] for name, values in shares.items()} for shares in (filled.alternate, filled.reference)]
        found[band] = tally(*toward_rarer(filled.chances[take], known[take, 0], known[take, 1], *cut, panel=PANEL), decimals=decimals)
    deciding = usable & (bands == DECIDING_BAND.value)
    chroms = sites["chrom"].to_numpy()[filled.site[deciding & answered]]
    return Tallied(bands=found, withheld=int((deciding & ~answered).sum()), places={chrom: int((chroms == chrom).sum()) for chrom in sites["chrom"].unique().sort()})


def carried_places(filled: Filled, truth: np.ndarray, sites: pl.DataFrame) -> dict[FrequencyBand, tuple[int, float, int]]:
    """Of the filled places where sequencing shows a rarer alternate: how many, the sum of the chances stated for it, and how many got at
    least one half. The only thing a genome of variant rows can answer; with a rarer reference its silence hides the carriers."""
    copies, bands = truth[filled.site, 0], sites["band"].to_numpy()[filled.site]
    shown = (copies != UNKNOWN) & (copies >= 1) & (filled.alternate[PANEL] <= 0.5)
    stated = 1 - filled.chances[:, 0].astype(np.float64)
    takes = {band: shown & (bands == band.value) for band in FrequencyBand}
    return {band: (int(take.sum()), float(stated[take].sum()), int((stated[take] >= 0.5 - 1e-6).sum())) for band, take in takes.items()}


class Carried(BaseModel):
    model_config = ConfigDict(frozen=True)

    people: int
    places: int
    mean_chance: float | None
    share_at_least_half: float | None


class ChipScore(BaseModel):
    """One chip's result: counts and rates over people, nothing of any one person."""

    model_config = ConfigDict(frozen=True)

    chip: str
    people: int
    """People whose genome states the places it called reference, whole on every contig. They decide."""
    people_variants_only: int
    waiting: dict[str, int] = {}
    """People something is still to be done for, by what. While there is one, the chip has no result."""
    lost: dict[str, int] = {}
    """Admitted people who are not counted, by why."""
    depth_not_stated: int = 0
    """Of the people who decide."""
    lowest_depth: float | None = None
    fewest_places: int | None = None
    """The fewest scored places of the deciding band one person brings, to the marks or to a control."""
    fewest_on: dict[str, int] = {}
    """The same on each chromosome."""
    withheld: int = 0
    """Known places of that band left out: the rarer allele is the reference, and the engine's answer says nothing about it alone."""
    marks: dict[FrequencyBand, Marks] = {}
    another_genome: Marks | None = None
    """Control, common places: each person's chances against the next person's genome."""
    shuffled: Marks | None = None
    """Control, common places: everybody's chip file with its genotypes shuffled between places."""
    carried: dict[Truth, dict[FrequencyBand, Carried]] = {}
    groups: dict[str, int] = {}
    places_filled: int = 0
    places_known: int = 0
    snvs: dict[str, int] = {}
    indels_filled: int = 0
    seconds_per_person: float | None = None
    peak_memory_mb: float | None = None


class Score(BaseModel):
    model_config = ConfigDict(frozen=True)

    panel: str
    panel_release: str
    panel_digest: str
    protocol: dict[str, str]
    """What every run shared: engine, map, seed, threads, settings."""
    contigs: tuple[str, ...]
    seed: int
    chips: tuple[ChipScore, ...]


@app.command()
def score(work: Path = typer.Option(...), panel: Path = typer.Option(...), contig: list[str] = typer.Option(list(TEST_CONTIGS), help="fewer than all: a look, never a decision")) -> None:
    """Hold the finished runs against the genomes, per chip."""
    contig = _known_contigs(contig)
    reference = open_panel(panel)
    records = panel_records(reference, contig)
    each = [score_chip(work, chip, records, contig, reference.digest) for chip in CHIPS]
    protocols = {_digest(one): one for _, found in each for one in found}
    if len(protocols) > 1:
        raise typer.BadParameter("the kept runs were not all made alike (engine, map, seed, threads or settings): run again with one set")
    _write_json(
        work / "score.json",
        Score(
            panel=reference.name, panel_release=reference.release, panel_digest=reference.digest, protocol=next(iter(protocols.values()), {}), contigs=tuple(contig),
            seed=SEED, chips=tuple(one for one, _ in each),
        ),
    )
    logger.info("scored: %s", {one.chip: one.people for one, _ in each})


def person_runs(work: Path, pair: Pair, contigs: Sequence[str], panel_digest: str) -> tuple[list[RunState], str | None, str | None]:
    """The runs a person is counted by, or what is still to be done, or why the person is lost: exactly one of the three."""
    if prepared(work, pair) is None:
        failed = (work / "prepared" / pair.key / "failed.json").is_file()
        return [], None if failed else "not prepared", "could not be prepared" if failed else None
    tie = kept_tie(work, pair, panel_digest)
    if tie is not PanelTie.NONE_CLOSE:
        return [], None if tie else "not compared with the panel's people", f"kinship with the panel's people: {tie.value}" if tie else None
    own = {which: prepared_digest(work, pair, which) for which in ("chip", "truth")}
    kept = [
        kept_run(_run_folder(work, pair, shuffled), contig, shuffled=shuffled, panel=panel_digest, seed=SEED, code=run_code(), **own)
        for shuffled in _files_run(pair) for contig in contigs
    ]
    if None in kept:
        return [], "not run on every chromosome, controls included", None
    if any(one.state is not ContigState.DONE for one in kept):
        return [], None, "a run failed"
    return kept, None, None


def score_chip(work: Path, chip: str, records: pl.DataFrame, contigs: Sequence[str], panel_digest: str) -> tuple[ChipScore, list[dict[str, str]]]:
    """One chip's marks and controls over the people its draw names, and the protocol of every run they rest on. One person's rows are held
    at a time."""
    sites = only_snvs(records)
    lost: Counter[str] = Counter()
    group, waiting = cohort(work, chip)
    counted: list[tuple[Pair, list[RunState]]] = []
    for pair in group:
        kept, still, why = person_runs(work, pair, contigs, panel_digest)
        if kept:
            counted.append((pair, kept))
        else:
            (waiting if still else lost)[still or why] += 1
    state = {"chip": chip, "waiting": dict(sorted(waiting.items())), "lost": dict(sorted(lost.items()))}
    protocols = [{**one.identity.protocol(), **{f"setting {name}": value for name, value in sorted(one.settings().items())}} for _, kept in counted for one in kept]
    if not counted:
        return ChipScore(**state, people=0, people_variants_only=0), protocols

    printed = [one.record.decimals for _, kept in counted for one in kept]
    if None in printed:
        raise ValueError("a run does not say how many decimals its engine printed")
    decimals = max(printed)
    truths = [truth_array(_prepared(work, pair, "truth"), pair.truth, sites) for pair, _ in counted]
    deciding = [at for at, (pair, _) in enumerate(counted) if pair.truth is Truth.REFERENCE_STATED]
    after = dict(zip(deciding, deciding[1:] + deciding[:1], strict=True))
    own: list[Tallied] = []
    another: list[Tallied] = []
    shuffled: list[Tallied] = []
    shown: dict[Truth, list[dict[FrequencyBand, tuple[int, float, int]]]] = {}
    groups, snvs, totals = Counter(), Counter(), Counter()
    for at, (pair, _) in enumerate(counted):
        filled, truth = read_filled(_run_folder(work, pair, False), records, sites, contigs), truths[at]
        groups[filled.group] += 1
        shown.setdefault(pair.truth, []).append(carried_places(filled, truth, sites))
        if at not in after:
            continue
        own.append(tallies(filled, truth, sites, decimals))
        snvs.update(filled.snvs)
        totals.update(filled=len(filled.site), known=int((truth[filled.site, 0] != UNKNOWN).sum()), indels=filled.indels)
        if len(deciding) > 1:
            another.append(tallies(filled, truths[after[at]], sites, decimals))
        shuffled.append(tallies(read_filled(_run_folder(work, pair, True), records, sites, contigs), truth, sites, decimals))
    carried = {
        kind: {band: _carried([one[band] for one in people]) for band in FrequencyBand} for kind, people in sorted(shown.items(), key=lambda item: item[0].value)
    }
    every = [*own, *another, *shuffled]
    depths = [counted[at][0].depth for at in deciding]
    memory = [one.peak_memory_mb for _, kept in counted for one in kept if one.peak_memory_mb is not None]
    times = [sum(one.seconds for one in kept if not one.identity.shuffled) for _, kept in counted]
    scored = ChipScore(
        **state, people=len(deciding), people_variants_only=len(counted) - len(deciding), depth_not_stated=depths.count(None),
        lowest_depth=min((depth for depth in depths if depth is not None), default=None),
        fewest_places=min((sum(one.places.values()) for one in every), default=None), withheld=sum(one.withheld for one in own),
        fewest_on={contig: min(one.places.get(contig, 0) for one in every) for contig in contigs} if every else {},
        marks={band: judge([one.bands[band] for one in own], seed=SEED) for band in FrequencyBand} if own else {},
        another_genome=judge([one.bands[DECIDING_BAND] for one in another], seed=SEED) if another else None,
        shuffled=judge([one.bands[DECIDING_BAND] for one in shuffled], seed=SEED) if shuffled else None,
        carried=carried, groups=dict(sorted(groups.items())), places_filled=totals["filled"], places_known=totals["known"], snvs=dict(sorted(snvs.items())),
        indels_filled=totals["indels"], seconds_per_person=float(np.mean(times)), peak_memory_mb=max(memory, default=None),
    )
    return scored, protocols


def _carried(people: Sequence[tuple[int, float, int]]) -> Carried:
    places, stated, half = (sum(one[i] for one in people) for i in range(3))
    return Carried(people=len(people), places=places, mean_chance=stated / places if places else None, share_at_least_half=half / places if places else None)


# --- decision and report --------------------------------------------------------------------------------


class Decision(str, Enum):
    GO = "Go"
    NO_GO = "No go"
    INCOMPLETE = "Incomplete"
    """Something the rule needs has not been done: neither answer may be read from what is there."""


def why_not(one: ChipScore) -> list[str]:
    """What keeps this chip from passing; empty when it passes. An open mark is not a pass, nor is a control that was not run."""
    reasons = []
    if one.chip not in DECIDING_CHIPS:
        reasons.append("reported only")
    if one.people < MIN_PEOPLE_TO_DECIDE:
        reasons.append(f"{one.people} people with a genome that states reference, {MIN_PEOPLE_TO_DECIDE} needed")
    marks = one.marks.get(DECIDING_BAND)
    if marks is None:
        reasons.append("nothing scored")
    else:
        reasons += [f"{name} {verdict.value}" for name, verdict in (("honesty", marks.honesty_verdict), ("information", marks.information_verdict)) if verdict is not Verdict.MET]
    for name, control in (("another person's genome", one.another_genome), ("shuffled genotypes", one.shuffled)):
        if control is None or control.people < one.people:
            reasons.append(f"control with {name} not run on everybody")
        elif control.information_verdict is not Verdict.MISSED:
            reasons.append(f"control with {name} did not fail")
    if one.fewest_places is not None and one.fewest_places < MIN_PLACES_PER_PERSON:
        reasons.append(f"a person brings {one.fewest_places} scored places, {MIN_PLACES_PER_PERSON} needed")
    reasons += [f"a person brings {n} scored places on chromosome {contig}, {MIN_PLACES_PER_CHROMOSOME} needed" for contig, n in one.fewest_on.items() if n < MIN_PLACES_PER_CHROMOSOME]
    return reasons


def still_to_do(scored: Score, one: ChipScore) -> list[str]:
    missing = sorted(set(TEST_CONTIGS) - set(scored.contigs))
    return ([f"chromosome {', '.join(missing)} not scored"] if missing else []) + [f"{what} ({n})" for what, n in one.waiting.items()]


def decide(scored: Score) -> tuple[Decision, list[str]]:
    """The decision and the chips that passed. A chip passes only when nothing is left to do for it; "no go" needs both deciding chips done."""
    deciding = [one for one in scored.chips if one.chip in DECIDING_CHIPS]
    passing = [one.chip for one in deciding if not still_to_do(scored, one) and not why_not(one)]
    if passing:
        return Decision.GO, passing
    done = {one.chip for one in deciding if not still_to_do(scored, one)}
    return (Decision.NO_GO if done == set(DECIDING_CHIPS) else Decision.INCOMPLETE), []


def _cell(value: float | None, form: str = ".3f") -> str:
    return "-" if value is None else format(value, form)


def _table(head: Sequence[str], rows: Iterable[Sequence[object]]) -> list[str]:
    return ["", "| " + " | ".join(head) + " |", "|" + "---|" * len(head), *("| " + " | ".join(str(cell) for cell in row) + " |" for row in rows), ""]


def _interval(mark: object) -> str:
    low, high, reason = _cell(mark.low), _cell(mark.high), f" ({mark.open_reason.value})" if mark.open_reason else ""
    return f"{_cell(mark.value)} [{low}, {high}] {mark.verdict.value}{reason}"


BAND_WORDS = {FrequencyBand.COMMON: "rarer allele at least 5%", FrequencyBand.LOW: "1% to 5%", FrequencyBand.RARE: "below 1%"}


def report_text(scored: Score, states: Mapping[str, Mapping[str, int]], ties: Mapping[str, int]) -> str:
    """Markdown: the decision on one page, then every table."""
    decision, passing = decide(scored)
    results = {one.chip: "; ".join([f"incomplete: {', '.join(todo)}"] if (todo := still_to_do(scored, one)) else why_not(one)) or "pass" for one in scored.chips}
    ending = {
        Decision.GO: f"Passed by: {', '.join(passing)}.", Decision.NO_GO: "No chip passed.",
        Decision.INCOMPLETE: "Not everything the rule asks for has been run, so nothing below is a decision.",
    }
    lines = [
        "# Imputing consumer chips: go or no-go on real people", "",
        f"**{decision.value}.** {ending[decision]}", "",
        f"Chances imputed from a 23andMe file were held against the same person's own genome, on chromosomes {', '.join(scored.contigs)}, at single-base places the chip did not "
        f"measure. A chip passes with at least {MIN_PEOPLE_TO_DECIDE} people if, where the rarer allele has a frequency of 5% or more, every group of stated chances is at most 5 points off, "
        f"information is at least 0.5, both by their 95% interval over people, and both controls fail by theirs, each person bringing at least {MIN_PLACES_PER_PERSON} scored places and {MIN_PLACES_PER_CHROMOSOME} on every chromosome. "
        "An interval that crosses its limit counts as missed. Only "
        f"{' and '.join(DECIDING_CHIPS)} can decide.",
    ]
    rows = []
    for one in scored.chips:
        marks = one.marks.get(DECIDING_BAND)
        rows.append(
            [one.chip, one.people, _cell(marks and marks.widest_gap), marks.honesty_verdict.value if marks else "-", _cell(marks and marks.lowest_information), marks.information_verdict.value if marks else "-",
             _cell(one.another_genome and one.another_genome.lowest_information), _cell(one.shuffled and one.shuffled.lowest_information), results[one.chip]]
        )
    lines += _table(["Chip", "People", "Widest honesty gap", "Honesty mark", "Information", "Information mark", "Control: another genome", "Control: shuffled chips", "Result"], rows)
    lines += [
        "Information is measured against two guesses from frequency alone, the panel's and that of the super-population the person's own markers fit best; the lower value is shown and the stricter verdict counts.", "",
        f"Panel {scored.panel} {scored.panel_release}, digest {scored.panel_digest[:16]}; seed {scored.seed}. Every run: "
        + ("; ".join(f"{name} {value[:16]}" for name, value in scored.protocol.items() if name not in ("panel", "seed")) or "none") + ".",
        "", "## People", "",
        "Every pair looked at, by what became of it. Kinship with the panel's people: " + (", ".join(f"{name} {n}" for name, n in sorted(ties.items())) or "not asked") + ".",
    ]
    lines += _table(["Chip", "State", "Pairs"], [[chip, state, n] for chip, by_state in states.items() for state, n in sorted(by_state.items())])
    lines += _table(
        ["Chip", "Decide", "Variant rows only", "Lost after admission", "Depth not stated, of those who decide", "Lowest depth stated", "Best-matching super-populations"],
        [
            [one.chip, one.people, one.people_variants_only, ", ".join(f"{why} {n}" for why, n in one.lost.items()) or "-", one.depth_not_stated, _cell(one.lowest_depth, ".0f"),
             ", ".join(f"{name} {n}" for name, n in one.groups.items()) or "-"]
            for one in scored.chips
        ],
    )
    lines += _table(
        ["Chip", "Single-base records by state", "Imputed", "of them known in the genome", "Fewest scored for a person", "on each chromosome", "Left out: reference rarer, a third allele possible", "Insertions and deletions, not scored", "Seconds a person", "Peak memory, MB"],
        [
            [one.chip, ", ".join(f"{name} {n}" for name, n in one.snvs.items()) or "-", one.places_filled, one.places_known, "-" if one.fewest_places is None else one.fewest_places,
             ", ".join(f"{contig}: {n}" for contig, n in one.fewest_on.items()) or "-", one.withheld, one.indels_filled,
             _cell(one.seconds_per_person, ".0f"), _cell(one.peak_memory_mb, ".0f")]
            for one in scored.chips
        ],
    )
    for one in scored.chips:
        sets = [(BAND_WORDS[band], marks) for band, marks in one.marks.items()]
        sets += [(name, marks) for name, marks in (("control, another person's genome", one.another_genome), ("control, shuffled chips", one.shuffled)) if marks]
        for name, marks in sets:
            lines += [f"## {one.chip}: {name}", "", f"{marks.people} people, {marks.pairs} places, chances printed with {marks.decimals} decimals."]
            lines += _table(["Information against", "Value [95%]"], [[against, _interval(mark)] for against, mark in marks.information.items()])
            lines += _table(
                ["Question", "Stated chance", "Places", "People", "Mean stated", "Came true", "Gap [95%]"],
                [[question.value, f"{group.start:g} to {group.end:g}", group.pairs, group.people, _cell(group.stated), _cell(group.observed), _interval(group.mark)] for question, groups in marks.honesty.items() for group in groups],
            )
            lines += ["Best genotype, where it is stated as nearly sure (reported only):"]
            lines += _table(
                ["Stated chance", "Places", "Promised wrong", "Wrong", "Wrong over promised [95%]"],
                [[f"{group.start:g} to {group.end:g}", group.pairs, _cell(group.stated, ".4f"), _cell(group.observed, ".4f"), _interval(group.mark)] for group in marks.confidence],
            )
    lines += [
        "## Places where sequencing shows the rarer allele", "",
        "The one question a genome of variant rows alone can answer: what chance was stated where the allele is there. Such places say nothing about a chance stated where it is not, so they decide nothing.",
    ]
    lines += _table(
        ["Chip", "Genome", "Band", "People", "Places", "Mean stated chance", "Stated at least one half"],
        [[one.chip, kind.value, BAND_WORDS[band], got.people, got.places, _cell(got.mean_chance), _cell(got.share_at_least_half)] for one in scored.chips for kind, by_band in one.carried.items() for band, got in by_band.items()],
    )
    return "\n".join(lines) + "\n"


@app.command()
def report(work: Path = typer.Option(...), out: Path | None = typer.Option(None, help="default: report.md under --work")) -> None:
    """Write the page: counts and rates only."""
    scored = Score.model_validate_json((work / "score.json").read_text())
    states: dict[str, Counter[str]] = {chip: Counter() for chip in CHIPS}
    for pair in read_pairs(work):
        states[pair.chip][pair_outcome(work, pair)] += 1
    ties = Counter(json.loads(path.read_text())["tie"] for path in (work / "ties" / scored.panel_digest[:16]).glob("*.json"))
    where = out or work / "report.md"
    where.write_text(report_text(scored, states, ties))
    logger.info("written; %s", decide(scored)[0].value)


@app.callback()
def _start() -> None:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s", force=True)
    # Loaders name facets and count rows in their warnings, hundreds of lines over a run; the states here carry what matters.
    logging.getLogger("just_vcf").setLevel(logging.ERROR)


if __name__ == "__main__":
    app()
