"""The array go or no-go on real people: do imputed chances from a consumer chip hold against the same person's genome (RM366, D14).

The people are PGP-HMS participants (consented, CC0) who have a 23andMe export and were sequenced by PGP itself. Five steps,
each resumable, each reading what the one before it left under `--work`:

    uv run python scripts/imputation_pgp_gate.py pairs   --work W --participants P
    uv run python scripts/imputation_pgp_gate.py prepare --work W --reference STORE --chain GRCh37=hg19ToHg38.over.chain.gz
    uv run python scripts/imputation_pgp_gate.py run     --work W --panel PANEL --map plink.GRCh38.map --jar beagle.jar --max-parallel 2
    uv run python scripts/imputation_pgp_gate.py score   --work W --panel PANEL
    uv run python scripts/imputation_pgp_gate.py report  --work W

Set `JUST_VCF_CACHE_DIR` to a data disk first: a Complete Genomics file's rows are spilled there. STORE is a refget store holding each
source build and GRCh38.

**Which truth can say no.** Complete Genomics' files state the places they called reference, so an allele they do not show was
looked for. PGP's merged freeBayes and VarScan2 VCFs hold variant rows alone: a silence there may be a place nobody could read.
From those people only the places where sequencing shows the allele are taken; places so chosen cannot measure honesty or information,
so they have a table of their own and never count towards the decision.

**What is scored:** single-base changes the engine filled in, on the test contigs. Imputed insertions and deletions are counted and
not scored: the two sources spell and place them differently, and a miss could be either.

**Where a genotype may go:** the files under `--work`, which hold participants' ids and genotypes and stay on the machine. The log,
`score.json` and the report hold counts and rates.
"""

import json
import logging
import os
import random
import time
from collections import Counter
from collections.abc import Iterable, Mapping, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from enum import Enum
from pathlib import Path

import numpy as np
import polars as pl
import pysam
import typer
from pydantic import BaseModel, ConfigDict

from just_vcf.imputation.beagle import Beagle
from just_vcf.imputation.contract import SUPER_POPULATIONS, AlleleKind, ContigState, EngineError, FrequencyBand, Panel, RunRecord
from just_vcf.imputation.genetic_map import GeneticMap
from just_vcf.imputation.marks import Marks, Tally, Verdict, judge, tally, toward_rarer
from just_vcf.imputation.panel import open_panel
from just_vcf.imputation.quality import frequency_band
from just_vcf.imputation.view import impute_chip
from just_vcf.liftover import Chain, liftover, read_chain
from just_vcf.loading import Loaded, load
from just_vcf.reference import ReferenceMismatchError, ReferenceStore, resolve_ref
from just_vcf.relatedness import DEFAULT_MIN_SITES, SECOND_DEGREE_FLOOR, king_robust, packaged_assemblies, packaged_panel, relatedness, same_person
from just_vcf.schema import AbsenceMeans, unstated_sequence_alt
from just_vcf.site_genotypes import SiteBasis, facet_of, read_site_genotypes
from just_vcf.sniff import Sniffed, sniff
from just_vcf.store import Store

logger = logging.getLogger("imputation_pgp_gate")
app = typer.Typer(add_completion=False, no_args_is_help=True)

# --- the rule, fixed before the first result --------------------------------------------------------

CHIPS = ("23andme_v1_v2", "23andme_v3", "23andme_v4", "23andme_v5")
PEOPLE_PER_CHIP = 10
TAKE_EVERYONE = frozenset({"23andme_v5"})
MIN_PEOPLE_TO_DECIDE = 10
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

PANEL, BEST_GROUP = "panel", "best_group"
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


def read_pairs(work: Path) -> list[Pair]:
    """Every pair looked at, in the order they were drawn per chip."""
    found = [Pair.model_validate_json(path.read_text()) for path in sorted((work / "pairs").glob("*.json"))]
    order = {(chip, person): at for chip in CHIPS for at, person in enumerate(draw_order({pair.person for pair in found if pair.chip == chip}, chip))}
    return sorted(found, key=lambda pair: (CHIPS.index(pair.chip), order[pair.chip, pair.person]))


def prepared_pairs(work: Path) -> list[Pair]:
    return [pair for pair in read_pairs(work) if pair.state is PairState.ADMITTED and (work / "prepared" / pair.key / "done.json").is_file()]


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


def _files(person: Path, prefixes: tuple[str, ...]) -> list[Sniffed]:
    """What each data file in the person's folders of these kinds holds, told from its content; unrecognised ones left out."""
    folders = [folder for folder in sorted(person.iterdir()) if folder.is_dir() and folder.name.startswith(prefixes)]
    read = [sniff(path) for folder in folders for path in sorted(folder.iterdir()) if path.is_file()]
    return [one for one in read if one]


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


def known_copies(genome: Loaded, truth: Truth, sites: pl.DataFrame) -> pl.Series:
    """Copies of `effect_allele` in the person's genome at each site (`PANEL_SITE_COLUMNS`), null where it does not say.

    just-vcf's own panel reading, with two changes. A place with no row is reference only inside a block the source called reference, whatever
    the facet says of silence: a lifted facet says nothing of it, since the chain has gaps, but its lifted blocks still state what they stated. A row holding an allele beyond the site's two still says how many copies of `effect_allele` it has: else a place with two
    alternates would be known only in people who lack the other one.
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
        .select("site", "effect_allele", pl.col("gt_alleles").list.get(0).alias("_a"), pl.col("gt_alleles").list.get(1).alias("_b"))
        .select("site", (pl.col("_a") == pl.col("effect_allele")).cast(pl.UInt8).add((pl.col("_b") == pl.col("effect_allele")).cast(pl.UInt8)).alias("_beyond"))
    )
    return (
        read.join(counted, on="site", how="left", maintain_order="left")
        .select(pl.coalesce("count", "_beyond").cast(pl.UInt8).alias("copies"))
        .to_series()
    )


def truth_of(genome: Loaded) -> Truth:
    """Whether the source states the places it called reference, as blocks. Asked of the file as loaded, before any lift. A file that leaves
    out what it called reference does not count: once lifted, its silence and a gap of the chain look the same."""
    means = genome.facets.select(pl.col("absence_means").cast(pl.String)).collect().item()
    return Truth.REFERENCE_STATED if means == AbsenceMeans.BLOCKS.value else Truth.VARIANTS_ONLY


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
    builds = [one.facets.select("assembly_label").collect().item() for one in (chip, genome)]
    known |= {"chip_build": builds[0], "truth_build": builds[1], "truth": truth_of(genome)}
    if None in builds:
        return answer(PairState.BUILD_UNKNOWN)
    if builds[0] != builds[1] or builds[0] not in packaged_assemblies():
        return answer(PairState.BUILD_UNSUPPORTED)
    found, same = relatedness(chip, genome), same_person(chip, genome)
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


def survey(participants: Path, limit: int | None) -> tuple[dict[str, dict[str, tuple[Sniffed, list[Sniffed]]]], Counter[str]]:
    """Per chip and person the chip file and the ranked sequencing files, and counts of what was found.

    Files are taken for what they hold, never for their label. A person with two versions of the chip counts in both.
    """
    counts: Counter[str] = Counter()
    found: dict[str, dict[str, tuple[Sniffed, list[Sniffed]]]] = {chip: {} for chip in CHIPS}
    people = [path for path in sorted(participants.iterdir()) if path.is_dir() and any(part.name.startswith(SEQUENCING_FOLDERS) for part in path.iterdir())]
    random.Random(SEED).shuffle(people)
    for person in people:
        chips = [one for one in _files(person, ("upload-",)) if one.format in CHIP_FORMATS]
        if not chips:
            continue
        if limit is not None and counts["people_with_both"] >= limit:
            break
        truths = ranked_truths(_files(person, SEQUENCING_FOLDERS))
        if not truths:
            counts["people_without_a_readable_genome"] += 1
            continue
        counts["people_with_both"] += 1
        for one in sorted(chips, key=lambda one: (one.build is not None and one.build not in packaged_assemblies(), str(one.path))):
            try:
                name = load(one).facets.select("chip").collect().item()
            except (ValueError, OSError):
                counts["chip_files_unreadable"] += 1
                continue
            if name not in CHIPS:
                counts["chip_files_of_no_known_version"] += 1
            else:
                found[name].setdefault(person.name, (one, truths))
    return found, counts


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
    found, counts = survey(participants, limit)
    for chip in only_chip:
        wanted = len(found[chip]) if chip in TAKE_EVERYONE else per_chip
        drawn = draw_order(found[chip], chip)
        # People whose genome can say no come first: only they can decide.
        states = [name for name in drawn if found[chip][name][1][0].format in BLOCK_FORMATS]
        admitted = 0
        for person in states + [name for name in drawn if name not in set(states)]:
            if admitted >= wanted:
                break
            path = work / "pairs" / f"{person}-{chip}.json"
            if path.is_file():
                pair = Pair.model_validate_json(path.read_text())
            else:
                pair = check_pair(person, chip, *found[chip][person], keep=work / "read" / f"{person}-{chip}")
                _write_json(path, pair)
                logger.info("%s: %s, %s, %.0f s", chip, pair.state.value, pair.truth.value if pair.truth else "truth not read", pair.seconds)
            admitted += pair.state is PairState.ADMITTED
        logger.info("%s: %d people with both files, %d admitted of %d wanted", chip, len(found[chip]), admitted, wanted)
    _write_json(work / "survey.json", {**counts, **{f"people_{chip}": len(found[chip]) for chip in CHIPS}})
    table = [pair.model_dump(mode="json") for pair in read_pairs(work)]
    if table:
        _write_parquet(work / "pairs.parquet", pl.DataFrame(table, infer_schema_length=None))


# --- prepare -----------------------------------------------------------------------------------------


def to_target(loaded: Loaded, store: ReferenceStore, chains: Mapping[str, Chain]) -> tuple[Loaded, dict[str, int]]:
    """The facet with REF read and on GRCh38, and how many rows stayed behind, by reason. Raises `ReferenceMismatchError`
    where no chain leaves the facet's build."""
    resolved = resolve_ref(loaded, store)
    build = resolved.facets.select("assembly_label").collect().item()
    if build == TARGET_BUILD:
        return resolved, {}
    if build not in chains:
        raise ReferenceMismatchError(f"no chain from {build} to {TARGET_BUILD} was given")
    lifted = liftover(resolved, chains[build], store, target=store.collection_for(TARGET_BUILD))
    return lifted.loaded, lifted.reasons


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
        folder = work / "prepared" / pair.key
        if (folder / "done.json").is_file():
            continue
        begun = time.monotonic()
        try:
            chip, chip_left = to_target(load(Path(pair.chip_path), subject=pair.person), store, chains)
            genome, genome_left = to_target(Store.open(work / "read" / pair.key).loaded(), store, chains)
        except (ValueError, OSError) as error:
            # One pair's trouble, not the step's: said in the report, and tried again on the next call.
            _write_json(folder / "failed.json", {"error": type(error).__name__})
            logger.warning("%s: a pair could not be prepared: %s", pair.chip, type(error).__name__)
            continue
        missing = sorted(set(TEST_CONTIGS) - contigs_read(chip) | set(TEST_CONTIGS) - contigs_read(genome))
        if missing:
            raise typer.BadParameter(f"no row on chromosome {', '.join(missing)} was read: the reference store or the chain lacks it")
        Store.open(folder / "chip", subject=pair.person).add(chip)
        Store.open(folder / "truth", subject=pair.person).add(genome)
        rows = {name: one.calls.select(pl.len()).collect().item() for name, one in (("chip", chip), ("truth", genome))}
        _write_json(folder / "done.json", {"rows": rows, "chip_left_behind": chip_left, "truth_left_behind": genome_left, "seconds": round(time.monotonic() - begun, 1)})
        logger.info("%s prepared: %s rows, left behind %d and %d, %.0f s", pair.chip, rows, sum(chip_left.values()), sum(genome_left.values()), time.monotonic() - begun)


def pair_outcome(work: Path, pair: Pair) -> str:
    """The pair's state for the report, an admitted one's preparation included."""
    folder = work / "prepared" / pair.key
    if pair.state is not PairState.ADMITTED or (folder / "done.json").is_file():
        return pair.state.value
    if (folder / "failed.json").is_file():
        return f"admitted, not prepared: {json.loads((folder / 'failed.json').read_text())['error']}"
    return "admitted, not prepared yet"


def _prepared(work: Path, pair: Pair, which: str) -> Loaded:
    return Store.open(work / "prepared" / pair.key / which).loaded()


# --- run ---------------------------------------------------------------------------------------------


def _known_contigs(contigs: Sequence[str]) -> list[str]:
    """`prepare` brings the genomes' test contigs alone, so another would have no truth."""
    if not contigs or set(contigs) - set(TEST_CONTIGS):
        raise typer.BadParameter(f"the test chromosomes are {', '.join(TEST_CONTIGS)}")
    return [contig for contig in TEST_CONTIGS if contig in contigs]


def snv_sites(panel: Panel, contigs: Sequence[str]) -> pl.DataFrame:
    """The panel's single-base records on `contigs`, in file order, with the band of each."""
    return (
        pl.scan_parquet(panel.sites)
        .filter(pl.col("chrom").is_in(list(contigs)) & (pl.col("kind").cast(pl.String) == AlleleKind.SNV.value))
        .with_columns(frequency_band(pl.col("ac"), pl.col("an")).cast(pl.String).alias("band"))
        .collect()
        .with_row_index("site")
    )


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
    dealt = dealt.filter(fits).with_columns(pl.Series("_draw", np.random.default_rng(seed).random(dealt.filter(fits).height)))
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


def check_panel_ties(work: Path, panel: Panel, sites: pl.DataFrame, todo: Sequence[Pair]) -> dict[str, PanelTie]:
    """Whether each person is in the panel or close kin of someone who is. Asked once per pair and kept."""
    ties: dict[str, PanelTie] = {}
    for chip_name in dict.fromkeys(pair.chip for pair in todo):
        places: pl.DataFrame | None = None
        people = np.empty((0, 0), dtype=np.uint8)
        for pair in [pair for pair in todo if pair.chip == chip_name]:
            path = work / "ties" / panel.digest[:16] / f"{pair.key}.json"
            if not path.is_file():
                chip = _prepared(work, pair, "chip")
                if places is None:
                    places = kin_places(chip, sites)
                    people = panel_copies(panel, places)
                mine = read_site_genotypes(chip, facet_of(chip), as_places(places))["count"].fill_null(UNKNOWN).to_numpy()
                tie, kinship, compared = closest_in_panel(mine, people)
                _write_json(path, {"tie": tie.value, "highest_kinship": kinship, "places": compared})
            ties[pair.key] = PanelTie(json.loads(path.read_text())["tie"])
    return ties


class RunState(BaseModel):
    """What one chip file's run on one contig left. Written last: rows without it are an unfinished run's."""

    model_config = ConfigDict(frozen=True)

    state: ContigState
    reason: str | None
    panel_digest: str
    seconds: float
    peak_memory_mb: float | None
    record: RunRecord | None


def _run_folder(work: Path, pair: Pair, shuffled: bool) -> Path:
    return work / "runs" / (f"{pair.key}.{SHUFFLED}" if shuffled else pair.key)


def finished(folder: Path, contig: str, panel_digest: str) -> RunState | None:
    """The kept run of `contig`, or None where there is none, it failed, or it used another panel."""
    path = folder / f"{contig}.json"
    if not path.is_file():
        return None
    kept = RunState.model_validate_json(path.read_text())
    return kept if kept.state is ContigState.DONE and kept.panel_digest == panel_digest else None


@app.command()
def run(
    work: Path = typer.Option(...),
    panel: Path = typer.Option(..., help="the panel's folder"),
    genetic_map: Path = typer.Option(..., "--map", help="a PLINK genetic map on GRCh38"),
    jar: Path = typer.Option(..., help="Beagle's jar"),
    java: str = typer.Option("java"),
    contig: list[str] = typer.Option(list(TEST_CONTIGS)),
    max_parallel: int = typer.Option(1, help="engine runs at once"),
    threads: int = typer.Option(2, help="threads per run"),
    memory_gb: float = typer.Option(8.0, help="memory per run"),
    people: int | None = typer.Option(None, help="this many pairs at most; 1 times one person"),
) -> None:
    """Impute each prepared chip file, one contig at a time, and one shuffled file per chip as a control. Finished contigs are kept."""
    contig = _known_contigs(contig)
    reference, distances, engine = open_panel(panel), GeneticMap.from_plink(genetic_map), Beagle(jar=jar, java=java)
    sites = snv_sites(reference, contig)
    todo = prepared_pairs(work)[:people]
    # Kinship is asked on every test contig the panel holds, also where one alone is run.
    ties = check_panel_ties(work, reference, snv_sites(reference, [one for one in TEST_CONTIGS if one in reference.contigs]), todo)
    logger.info("kinship with the panel's people: %s", dict(Counter(tie.value for tie in ties.values())))
    todo = [pair for pair in todo if ties[pair.key] is PanelTie.NONE_CLOSE]

    controls: dict[str, Pair] = {}
    for pair in todo:
        if pair.truth is Truth.REFERENCE_STATED:
            controls.setdefault(pair.chip, pair)
    jobs = [(pair, shuffled, one) for pair in todo for shuffled in ((False, True) if controls.get(pair.chip) == pair else (False,)) for one in contig]
    jobs = [job for job in jobs if finished(_run_folder(work, job[0], job[1]), job[2], reference.digest) is None]
    logger.info("%d runs to do, %d at once", len(jobs), max_parallel)

    def one_run(job: tuple[Pair, bool, str]) -> ContigState:
        pair, shuffled, chrom = job
        folder, begun = _run_folder(work, pair, shuffled), time.monotonic()
        chip = _prepared(work, pair, "chip")
        if shuffled:
            chip = shuffled_between_places(chip, sites, (chrom,), seed=SEED)
        scratch = folder / "scratch" / chrom
        scratch.mkdir(parents=True, exist_ok=True)
        try:
            done = impute_chip(chip, reference, engine, genetic_map=distances, seed=SEED, contigs=(chrom,), threads=threads, memory_gb=memory_gb, folder=scratch)
        except EngineError as error:
            seconds = round(time.monotonic() - begun, 1)
            _write_json(folder / f"{chrom}.json", RunState(state=ContigState.FAILED, reason=error.reason.value, panel_digest=reference.digest, seconds=seconds, peak_memory_mb=None, record=None))
            return ContigState.FAILED
        state = next((one for one in done.record.contigs if one.chrom == chrom), None)
        programs = state.runs if state else ()
        kept = RunState(
            state=state.state if state else ContigState.FAILED, reason=state.reason.value if state and state.reason else None, panel_digest=reference.digest,
            seconds=round(time.monotonic() - begun, 1), peak_memory_mb=max((one.peak_memory_mb for one in programs if one.peak_memory_mb is not None), default=None), record=done.record,
        )
        if kept.state is ContigState.DONE:
            filled = done.rows.lazy().filter((pl.col("chrom") == chrom) & pl.col("imputed") & ~pl.col("sent"))
            _write_parquet(folder / f"{chrom}.rows.parquet", filled.select("chrom", "pos", "ref", "alt", "gp0", "gp1", "gp2").collect())
            _write_parquet(folder / f"{chrom}.sent.parquet", done.fit.target.lazy().filter(pl.col("chrom") == chrom).select("chrom", "pos", "ref", "alt", "copies").collect())
        _write_json(folder / f"{chrom}.json", kept)
        return kept.state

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
    at = sent.join(sites, on=["chrom", "pos", "ref", "alt"], how="inner")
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
    frequencies: dict[str, np.ndarray]
    group: str
    decimals: int
    indels: int
    """Imputed insertions and deletions, not scored."""


def read_filled(folder: Path, sites: pl.DataFrame, contigs: Sequence[str], panel_digest: str) -> tuple[Filled | None, list[RunState]]:
    """The kept rows, or None unless every contig is done: a person counts whole or not at all."""
    kept = [finished(folder, contig, panel_digest) for contig in contigs]
    if None in kept:
        return None, [one for one in kept if one]
    decimals = [one.record.decimals for one in kept]
    if None in decimals:
        raise ValueError("a run does not say how many decimals its engine printed")
    rows = pl.concat([pl.read_parquet(folder / f"{contig}.rows.parquet") for contig in contigs])
    sent = pl.concat([pl.read_parquet(folder / f"{contig}.sent.parquet") for contig in contigs])
    group = best_matching_group(sent, sites)
    at = rows.join(sites, on=["chrom", "pos", "ref", "alt"], how="inner")
    frequency = {PANEL: pl.col("ac") / pl.col("an"), BEST_GROUP: pl.col(f"ac_{group}") / pl.col(f"an_{group}")}
    filled = Filled(
        site=at["site"].to_numpy(), chances=at.select("gp0", "gp1", "gp2").to_numpy(), group=group, decimals=max(decimals),
        frequencies={name: at.select(expr.alias("q")).to_series().to_numpy() for name, expr in frequency.items()}, indels=rows.height - at.height,
    )
    return filled, kept


def tallies(filled: Filled, truth: np.ndarray, bands: np.ndarray, decimals: int) -> dict[FrequencyBand, Tally]:
    """One person's sums per band, over the filled places where `truth` (copies per site, `UNKNOWN` where the genome does not say) is known."""
    copies = truth[filled.site]
    found = {}
    for band in FrequencyBand:
        take = (copies != UNKNOWN) & (bands[filled.site] == band.value)
        chances, rarer, frequencies = toward_rarer(filled.chances[take], copies[take], {name: values[take] for name, values in filled.frequencies.items()}, panel=PANEL)
        found[band] = tally(chances, rarer, frequencies, decimals=decimals)
    return found


def carried_places(filled: Filled, truth: np.ndarray, bands: np.ndarray) -> dict[FrequencyBand, tuple[int, float, int]]:
    """Of the filled places where sequencing shows a rarer alternate: how many, the sum of the chances stated for it, and how many got at
    least one half. The only thing a genome of variant rows can answer; with a rarer reference its silence hides the carriers."""
    copies = truth[filled.site]
    shown = (copies != UNKNOWN) & (copies >= 1) & (filled.frequencies[PANEL] <= 0.5)
    stated = 1 - filled.chances[:, 0].astype(np.float64)
    takes = {band: shown & (bands[filled.site] == band.value) for band in FrequencyBand}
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
    not_finished: int
    marks: dict[FrequencyBand, Marks] = {}
    another_genome: Marks | None = None
    """Control, common places: each person's chances against the next person's genome."""
    shuffled: Marks | None = None
    """Control, common places: one chip file whose genotypes were shuffled between places."""
    carried: dict[Truth, dict[FrequencyBand, Carried]] = {}
    groups: dict[str, int] = {}
    places_filled: int = 0
    places_known: int = 0
    indels_filled: int = 0
    seconds_per_person: float | None = None
    peak_memory_mb: float | None = None


class Score(BaseModel):
    model_config = ConfigDict(frozen=True)

    panel: str
    panel_release: str
    panel_digest: str
    engine: str | None
    contigs: tuple[str, ...]
    seed: int
    chips: tuple[ChipScore, ...]


@app.command()
def score(work: Path = typer.Option(...), panel: Path = typer.Option(...), contig: list[str] = typer.Option(list(TEST_CONTIGS))) -> None:
    """Hold the finished runs against the genomes, per chip."""
    contig = _known_contigs(contig)
    reference = open_panel(panel)
    sites = snv_sites(reference, contig)
    found, engines = [], set()
    everyone = prepared_pairs(work)
    for chip in CHIPS:
        one, engine = score_chip(work, chip, [pair for pair in everyone if pair.chip == chip], sites, contig, reference.digest)
        found.append(one)
        engines |= engine
    if len(engines) > 1:
        raise typer.BadParameter("the kept runs come from different engines or settings; score one at a time")
    _write_json(
        work / "score.json",
        Score(panel=reference.name, panel_release=reference.release, panel_digest=reference.digest, engine=next(iter(engines), None), contigs=tuple(contig), seed=SEED, chips=tuple(found)),
    )
    logger.info("scored: %s", {one.chip: one.people for one in found})


def score_chip(work: Path, chip: str, group: Sequence[Pair], sites: pl.DataFrame, contigs: Sequence[str], panel_digest: str) -> tuple[ChipScore, set[str]]:
    bands = sites["band"].to_numpy()
    read: list[tuple[Pair, Filled, np.ndarray]] = []
    states: list[list[RunState]] = []
    for pair in group:
        filled, kept = read_filled(_run_folder(work, pair, False), sites, contigs, panel_digest)
        if filled is not None:
            truth = known_copies(_prepared(work, pair, "truth"), pair.truth, as_places(sites)).fill_null(UNKNOWN).to_numpy()
            read.append((pair, filled, truth))
            states.append(kept)
    engines = {f"{one.record.engine} {one.record.engine_version} {one.record.engine_sha256[:12]}" for kept in states for one in kept}
    if not read:
        return ChipScore(chip=chip, people=0, people_variants_only=0, not_finished=len(group)), engines

    deciding = [(pair, filled, truth) for pair, filled, truth in read if pair.truth is Truth.REFERENCE_STATED]
    decimals = max(filled.decimals for _, filled, _ in read)
    marks: dict[FrequencyBand, Marks] = {}
    another = shuffled = None
    if deciding:
        each = [tallies(filled, truth, bands, decimals) for _, filled, truth in deciding]
        marks = {band: judge([one[band] for one in each], seed=SEED) for band in FrequencyBand}
        if len(deciding) > 1:
            theirs = [truth for _, _, truth in deciding[1:] + deciding[:1]]
            another = judge([tallies(filled, truth, bands, decimals)[DECIDING_BAND] for (_, filled, _), truth in zip(deciding, theirs, strict=True)], seed=SEED)
        for pair, _, truth in deciding:
            dealt, _ = read_filled(_run_folder(work, pair, True), sites, contigs, panel_digest)
            if dealt is not None:
                shuffled = judge([tallies(dealt, truth, bands, max(decimals, dealt.decimals))[DECIDING_BAND]], seed=SEED)
                break
    carried: dict[Truth, dict[FrequencyBand, Carried]] = {}
    for kind in Truth:
        mine = [carried_places(filled, truth, bands) for pair, filled, truth in read if pair.truth is kind]
        for band in FrequencyBand if mine else ():
            places, stated, half = (sum(one[band][i] for one in mine) for i in range(3))
            carried.setdefault(kind, {})[band] = Carried(
                people=len(mine), places=places, mean_chance=stated / places if places else None, share_at_least_half=half / places if places else None
            )
    memory = [one.peak_memory_mb for kept in states for one in kept if one.peak_memory_mb is not None]
    scored = ChipScore(
        chip=chip, people=len(deciding), people_variants_only=len(read) - len(deciding), not_finished=len(group) - len(read), marks=marks, another_genome=another, shuffled=shuffled,
        carried=carried, groups=dict(sorted(Counter(filled.group for _, filled, _ in read).items())), places_filled=sum(len(filled.site) for _, filled, _ in deciding),
        places_known=sum(int((truth[filled.site] != UNKNOWN).sum()) for _, filled, truth in deciding), indels_filled=sum(filled.indels for _, filled, _ in deciding),
        seconds_per_person=float(np.mean([sum(one.seconds for one in kept) for kept in states])), peak_memory_mb=max(memory, default=None),
    )
    return scored, engines


# --- decision and report --------------------------------------------------------------------------------


def why_not(one: ChipScore) -> list[str]:
    """What keeps this chip from passing; empty when it passes. An open mark is not a pass, nor is a control that was not run."""
    reasons = []
    if one.people < MIN_PEOPLE_TO_DECIDE:
        reasons.append(f"{one.people} people with a genome that states reference, {MIN_PEOPLE_TO_DECIDE} needed")
    marks = one.marks.get(DECIDING_BAND)
    if marks is None:
        reasons.append("nothing scored")
    else:
        reasons += [f"{name} {verdict.value}" for name, verdict in (("honesty", marks.honesty_verdict), ("information", marks.information_verdict)) if verdict is not Verdict.MET]
    if one.another_genome is None:
        reasons.append("control with another person's genome not run")
    elif one.another_genome.information_verdict is not Verdict.MISSED:
        reasons.append("control with another person's genome did not fail")
    # One file, so no interval: its information is read as it stands.
    if one.shuffled is None or one.shuffled.lowest_information is None:
        reasons.append("control with shuffled genotypes not run")
    elif one.shuffled.lowest_information >= next(iter(one.shuffled.information.values())).limit:
        reasons.append("control with shuffled genotypes did not fail")
    return reasons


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
    verdicts = {one.chip: why_not(one) for one in scored.chips}
    passing = [chip for chip, reasons in verdicts.items() if not reasons]
    lines = [
        "# Imputing consumer chips: go or no-go on real people", "",
        f"**{'Go' if passing else 'No go'}.** " + (f"Passed by: {', '.join(passing)}." if passing else "No chip passed."), "",
        f"Chances imputed from a 23andMe file were held against the same person's own genome, on chromosomes {', '.join(scored.contigs)}, at single-base places the chip did not "
        f"measure. A chip passes with at least {MIN_PEOPLE_TO_DECIDE} people if, where the rarer allele has a frequency of 5% or more, every group of stated chances is at most 5 points off, "
        "information is at least 0.5, both by their 95% interval over people, and both controls fail. An interval that crosses its limit counts as missed.",
    ]
    rows = []
    for one in scored.chips:
        marks = one.marks.get(DECIDING_BAND)
        rows.append(
            [one.chip, one.people, _cell(marks and marks.widest_gap), marks.honesty_verdict.value if marks else "-", _cell(marks and marks.lowest_information), marks.information_verdict.value if marks else "-",
             _cell(one.another_genome and one.another_genome.lowest_information), _cell(one.shuffled and one.shuffled.lowest_information), "pass" if not verdicts[one.chip] else "; ".join(verdicts[one.chip])]
        )
    lines += _table(["Chip", "People", "Widest honesty gap", "Honesty mark", "Information", "Information mark", "Control: another genome", "Control: shuffled chip", "Result"], rows)
    lines += [
        "Information is measured against two guesses from frequency alone, the panel's and that of the super-population the person's own markers fit best; the lower value is shown and the stricter verdict counts.", "",
        f"Engine {scored.engine or 'not run'}; panel {scored.panel} {scored.panel_release}, digest {scored.panel_digest[:16]}; seed {scored.seed}.", "", "## People", "",
        "Every pair looked at, by what became of it. Kinship with the panel's people: " + (", ".join(f"{name} {n}" for name, n in sorted(ties.items())) or "not asked") + ".",
    ]
    lines += _table(["Chip", "State", "Pairs"], [[chip, state, n] for chip, by_state in states.items() for state, n in sorted(by_state.items())])
    lines += _table(
        ["Chip", "Decide", "Variant rows only", "Not finished", "Best-matching super-populations", "Places filled", "of them known in the genome", "Insertions and deletions, not scored", "Seconds a person", "Peak memory, MB"],
        [
            [one.chip, one.people, one.people_variants_only, one.not_finished, ", ".join(f"{name} {n}" for name, n in one.groups.items()) or "-", one.places_filled, one.places_known, one.indels_filled,
             _cell(one.seconds_per_person, ".0f"), _cell(one.peak_memory_mb, ".0f")]
            for one in scored.chips
        ],
    )
    for one in scored.chips:
        sets = [(BAND_WORDS[band], marks) for band, marks in one.marks.items()]
        sets += [(name, marks) for name, marks in (("control, another person's genome", one.another_genome), ("control, shuffled chip", one.shuffled)) if marks]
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
    logger.info("written; %s", "go" if any(not why_not(one) for one in scored.chips) else "no go")


@app.callback()
def _start() -> None:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s", force=True)
    # Loaders name facets and count rows in their warnings, hundreds of lines over a run; the states here carry what matters.
    logging.getLogger("just_vcf").setLevel(logging.ERROR)


if __name__ == "__main__":
    app()
