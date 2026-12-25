"""The array go or no-go script (RM366, D14) on synthetic files: which pairs count, how a truth is read, what decides.

No engine runs here and no real person is read: runs are written down as the `run` step leaves them. One test takes a synthetic
chip through the real fit, a stub engine and the real joined view. The controls are a genome of variant rows whose silence must not be read, a relative hidden in a panel, and chances that must not pass.
"""

import json
from pathlib import Path

import numpy as np
import polars as pl
import pytest

import imputation_pgp_gate as gate
from imputation_fixtures import CONTIG, StubEngine, make_panel
from just_vcf import load_rows
from just_vcf.imputation.contract import PANEL_SITES, SUPER_POPULATIONS, ContigRun, ContigState, FrequencyBand, Panel, PlaceState, RunRecord
from just_vcf.imputation.genetic_map import GeneticMap
from just_vcf.imputation.marks import Verdict
from just_vcf.loading import Loaded, load
from just_vcf.reference import ReferenceStore
from just_vcf.site_genotypes import facet_of, read_site_genotypes
from just_vcf.sniff import Sniffed, SniffOutcome
from just_vcf.store import Store

CHIP, DIGEST = "23andme_v4", "d" * 64
BASES = ("A", "C", "G", "T")


# --- synthetic files ---------------------------------------------------------------------------------


def write_genome(path: Path, records: list[tuple[int, str, str, str]], *, blocks: list[tuple[int, int]] | None, on: dict[int, str] | None = None) -> Loaded:
    """A one-sample GRCh38 VCF on chr22 from `(pos, ref, alt, gt)`; with `blocks` a gVCF that states reference over those spans.
    `on` puts a position on another contig."""
    on = on or {}
    lines = [
        "##fileformat=VCFv4.2", "##contig=<ID=chr1,length=248956422>", "##contig=<ID=chr20,length=64444167>", "##contig=<ID=chr21,length=46709983>", "##contig=<ID=chr22,length=50818468>",
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">', '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##ALT=<ID=NON_REF,Description="Any other allele">', "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tone",
    ]
    rows = [(pos, f"chr{on.get(pos, CONTIG)}\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT\t{gt}") for pos, ref, alt, gt in records]
    rows += [(start, f"chr{on.get(start, CONTIG)}\t{start}\t.\tN\t<NON_REF>\t.\t.\tEND={end}\tGT\t0/0") for start, end in blocks or ()]
    path.write_text("\n".join(lines + [line for _, line in sorted(rows, key=lambda row: (on.get(row[0], CONTIG), row[0]))]) + "\n")
    return load(path, subject="one")


def with_ref_read(genome: Loaded) -> Loaded:
    """As a lift leaves a row: REF read, and no `ref_check` or source REF. The sequence itself is not needed here."""
    schema = genome.calls.collect_schema()
    gone = [pl.lit(None, dtype=schema[name]).alias(name) for name in ("ref_check", "source_ref")]
    return genome.model_copy(update={"calls": genome.calls.with_columns(pl.col("source_ref").alias("ref"), *gone)})


def as_whole_genome(genome: Loaded, silence: str = "weak_reference") -> Loaded:
    """The facet facts a genome-wide file gets, which these few rows are too small to earn; `silence` is `unknown` after a lift."""
    schema = genome.facets.collect_schema()
    said = {"callset_type": "wgs", "absence_means": silence}
    return genome.model_copy(update={"facets": genome.facets.with_columns([pl.lit(value).cast(schema[name]).alias(name) for name, value in said.items()])})


def places(rows: list[tuple[int, str, str]]) -> pl.DataFrame:
    return pl.DataFrame(
        {"chrom": [CONTIG] * len(rows), "pos": [row[0] for row in rows], "ref_allele": [row[1] for row in rows], "effect_allele": [row[2] for row in rows]},
        schema_overrides={"pos": pl.UInt32},
    )


def record_table(count: int, seed: int = 3) -> pl.DataFrame:
    """Panel records 1,000 bases apart (`PANEL_SITES`), a third on each test chromosome; every fifth is rare, every tenth from the sixth on
    is an insertion, the groups' frequencies differ."""
    rng = np.random.default_rng(seed)
    ref = rng.integers(0, 4, count)
    frequency = np.where(np.arange(count) % 5 == 0, 0.004, rng.uniform(0.06, 0.94, count))
    inserted = np.arange(count) % 10 == 6
    columns: dict[str, object] = {
        "chrom": [gate.TEST_CONTIGS[3 * i // count] for i in range(count)], "pos": 20_000_000 + 1_000 * np.arange(count),
        "ref": [BASES[i] for i in ref], "alt": [BASES[i] + "TT" if more else BASES[(i + 1) % 4] for i, more in zip(ref, inserted, strict=True)],
        "kind": np.where(inserted, "indel", "snv"), "an": np.full(count, 5_000),
    }
    ac = np.zeros(count, dtype=np.int64)
    for group in SUPER_POPULATIONS:
        columns[f"ac_{group}"] = rng.binomial(1_000, np.clip(frequency + rng.normal(0, 0.08, count) * (frequency > 0.05), 0.001, 0.999))
        columns[f"an_{group}"] = np.full(count, 1_000)
        ac += columns[f"ac_{group}"]
    return pl.DataFrame({**columns, "ac": ac}).select(PANEL_SITES.names()).cast(dict(PANEL_SITES))


def as_prepared(work: Path, pair: gate.Pair, chip: Loaded, genome: Loaded, *, key: dict[str, str] | None = None) -> None:
    """The files `prepare` leaves of a pair, and the answer on kinship `run` gets first."""
    folder = work / "prepared" / pair.key
    for name, one in (("chip", chip), ("truth", genome)):
        Store.open(folder / "made" / name, subject=pair.person).add(one.model_copy(update={"facets": one.facets.with_columns(pl.lit(pair.person).alias("subject"))}))
    done = gate.Prepared(key=key or {**gate.rule_versions(), "pair": gate.pair_digest(pair)}, folder="made", rows={}, chip_left_behind={}, truth_left_behind={}, seconds=1.0)
    gate._write_json(folder / "done.json", done)
    gate._write_json(gate.pair_path(work, pair.person, pair.chip), pair)
    gate._write_json(gate._tie_path(work, pair, DIGEST), {"tie": "none_close", "made_from": gate._tie_basis(work, pair)})


def drawn(work: Path, people: list[str], *, chip: str = CHIP, **more: object) -> gate.Admission:
    """The record `pairs` leaves of a draw that looked at everybody in `people`; `more` changes it."""
    order = gate.registered_order(dict.fromkeys(people, True), chip)
    record = gate.Admission(**{"chip": chip, "seed": gate.SEED, "wanted": gate.PEOPLE_PER_CHIP, "limit": None, "pool": dict.fromkeys(people, True), "looked_at": gate.looked_at(work, chip, order), **more})
    gate._write_json(work / "admission" / f"{chip}.json", record)
    return record


def a_pair(name: str = "p", truth: gate.Truth = gate.Truth.REFERENCE_STATED, **more: object) -> gate.Pair:
    return gate.Pair(person=name, chip=CHIP, state=gate.PairState.ADMITTED, chip_path="", truth=truth, **more)


# --- the pair ------------------------------------------------------------------------------------------


def test_the_draw_depends_on_the_seed_and_the_chip_and_not_on_the_order_found() -> None:
    people = [f"p{i}" for i in range(30)]
    assert gate.draw_order(people, CHIP) == gate.draw_order(reversed(people), CHIP)
    assert sorted(gate.draw_order(people, CHIP)) == sorted(people)
    assert gate.draw_order(people, CHIP) != gate.draw_order(people, "23andme_v3")
    assert gate.draw_order(people, CHIP) != gate.draw_order(people, CHIP, seed=1)


def test_depth_is_what_the_summary_states_and_unknown_where_it_states_none() -> None:
    """R6: unknown is not zero, so a file that states no depth is not a shallow one."""
    assert gate.stated_depth("Genome coverage\tGross mapping yield (Gb)\t155\tNA\n") == pytest.approx(50.0)
    assert gate.stated_depth("Genome coverage\tFully called genome fraction\t0.97\tHIGH\n") is None
    assert gate.stated_depth("Genome coverage\tGross mapping yield (Gb)\t\tNA\n") is None
    assert gate.stated_depth("") is None


def test_a_persons_best_genome_is_on_a_supported_build_and_states_reference_first(tmp_path: Path) -> None:
    def file(name: str, kind: str, build: str | None) -> Sniffed:
        return Sniffed(path=tmp_path / name, outcome=SniffOutcome.DETECTED, format=kind, build=build)

    old, plain, stated = file("var-OLD.tsv", "cgi_var", "GRCh36"), file("a.vcf", "vcf_freebayes_varscan2", "GRCh37"), file("var-NEW.tsv", "cgi_var", "GRCh37")
    assert gate.ranked_truths([old, plain, stated, file("x", "23andme", "GRCh37")]) == [stated, plain, old]


def test_a_shallow_or_old_build_genome_is_turned_away_unread(tmp_path: Path) -> None:
    """The files named do not exist: the state is told from what is known before either is opened."""
    chip = Sniffed(path=tmp_path / "chip.txt", outcome=SniffOutcome.DETECTED, format="23andme", build="GRCh37")
    genome = Sniffed(path=tmp_path / "var-GS1-ASM.tsv", outcome=SniffOutcome.DETECTED, format="cgi_var", build="GRCh36")
    assert gate.check_pair("p", CHIP, chip, [genome]).state is gate.PairState.BUILD_UNSUPPORTED
    (tmp_path / "summary-GS1-ASM.tsv").write_text("Genome coverage\tGross mapping yield (Gb)\t62\tNA\n")
    shallow = gate.check_pair("p", CHIP, chip, [genome.model_copy(update={"build": "GRCh37"})])
    assert shallow.state is gate.PairState.DEPTH_BELOW_LIMIT and shallow.depth == pytest.approx(20.0)


# --- the truth -------------------------------------------------------------------------------------------


def test_silence_is_reference_only_where_the_source_states_reference(tmp_path: Path) -> None:
    """The same calls with and without reference blocks: a genome of variant rows says nothing where it has no row."""
    calls = [(1_100, "A", "G", "0/1"), (1_200, "C", "T", "1/1")]
    asked = places([(1_100, "A", "G"), (1_200, "C", "T"), (1_300, "G", "A"), (9_000, "T", "C")])
    stated = with_ref_read(write_genome(tmp_path / "g.vcf", calls, blocks=[(1_201, 2_000)]))
    variants = as_whole_genome(with_ref_read(write_genome(tmp_path / "v.vcf", calls, blocks=None)))
    read = read_site_genotypes(variants, facet_of(variants), asked)
    assert read["count"].to_list() == [1, 2, 0, 0], "just-vcf's own reading takes a whole genome's silence as weak reference"
    assert gate.truth_of(stated) is gate.Truth.REFERENCE_STATED
    assert gate.known_copies(stated, gate.Truth.REFERENCE_STATED, asked).to_list() == [1, 2, 0, None]
    assert gate.truth_of(variants) is gate.Truth.VARIANTS_ONLY
    assert gate.known_copies(variants, gate.Truth.VARIANTS_ONLY, asked).to_list() == [1, 2, None, None]


def test_a_lifted_genomes_blocks_still_state_reference(tmp_path: Path) -> None:
    """A lift makes the facet's silence unknown and keeps its blocks: read by the silence alone, no place would be known as reference
    and every scored place one where the person carries something."""
    lifted = as_whole_genome(with_ref_read(write_genome(tmp_path / "g.vcf", [(1_100, "A", "G", "0/1")], blocks=[(1_200, 1_300)])), "unknown")
    asked = places([(1_100, "A", "G"), (1_250, "C", "T"), (1_350, "C", "T")])
    assert read_site_genotypes(lifted, facet_of(lifted), asked)["count"].to_list() == [1, None, None]
    assert gate.known_copies(lifted, gate.Truth.REFERENCE_STATED, asked).to_list() == [1, 0, None]


def test_a_place_with_two_alternates_is_known_for_each_of_them(tmp_path: Path) -> None:
    """Else such a place would be scored only in people who lack the other alternate: a choice made by the outcome."""
    genome = with_ref_read(write_genome(tmp_path / "g.vcf", [(1_100, "A", "G,T", "1/2"), (1_200, "C", "T", "1/1"), (1_300, "G", "A", "./1")], blocks=[(1_400, 1_500)]))
    asked = places([(1_100, "A", "G"), (1_100, "A", "T"), (1_100, "A", "C"), (1_200, "C", "G"), (1_300, "G", "A"), (1_300, "G", "T")])
    assert gate.known_copies(genome, gate.Truth.REFERENCE_STATED, asked).to_list() == [1, 1, 0, 0, None, None]


# --- the panel's people -----------------------------------------------------------------------------------


def test_a_person_of_the_panel_or_their_kin_is_found_and_a_stranger_is_not() -> None:
    rng = np.random.default_rng(4)
    frequency = rng.uniform(0.1, 0.9, 4_000)
    haplotypes = (rng.random((30, 2, 4_000)) < frequency).astype(np.uint8)
    panel = haplotypes.sum(axis=1).astype(np.uint8)
    child = haplotypes[3, 0] + (rng.random(4_000) < frequency).astype(np.uint8)
    stranger = (rng.random((2, 4_000)) < frequency).sum(axis=0).astype(np.uint8)
    assert gate.closest_in_panel(panel[7], panel)[:2] == (gate.PanelTie.CLOSE, pytest.approx(0.5))
    assert gate.closest_in_panel(child, panel)[0] is gate.PanelTie.CLOSE
    assert gate.closest_in_panel(stranger, panel)[0] is gate.PanelTie.NONE_CLOSE


def test_too_few_common_places_leave_kinship_unknown() -> None:
    """Unknown is not "no relative": the person is not run."""
    mine = np.full(4_000, gate.UNKNOWN, dtype=np.uint8)
    mine[:100] = 1
    assert gate.closest_in_panel(mine, np.ones((5, 4_000), dtype=np.uint8)) == (gate.PanelTie.UNKNOWN, None, 100)


def test_a_stranger_is_not_taken_for_kin_of_a_whole_panel_at_the_fewest_places_accepted() -> None:
    """The highest of 3,202 chance kinships stays under the limit at `MIN_KIN_PLACES`, and passes it at a few hundred places."""
    rng, people = np.random.default_rng(12), 3_202
    frequency = rng.uniform(0.1, 0.9, gate.MIN_KIN_PLACES)

    def drawn(count: int) -> np.ndarray:
        return (rng.random((count, frequency.size)) < frequency).astype(np.uint8) + (rng.random((count, frequency.size)) < frequency)

    panel, strangers = drawn(people), drawn(10)
    assert {gate.closest_in_panel(one, panel)[0] for one in strangers} == {gate.PanelTie.NONE_CLOSE}
    assert gate.PanelTie.CLOSE in {gate.closest_in_panel(one[:400], panel[:, :400], min_places=400)[0] for one in strangers}


def test_an_admitted_pair_that_could_not_be_prepared_is_said_so(tmp_path: Path) -> None:
    pair = gate.Pair(person="p", chip=CHIP, state=gate.PairState.ADMITTED, chip_path="")
    assert gate.pair_outcome(tmp_path, pair) == "admitted, not prepared yet"
    gate._write_json(tmp_path / "prepared" / pair.key / "failed.json", {"error": "ReferenceMismatchError"})
    assert gate.pair_outcome(tmp_path, pair) == "admitted, not prepared: ReferenceMismatchError"
    a_genome = write_genome(tmp_path / "g.vcf", [(1_100, "A", "G", "0/1")], blocks=None)
    as_prepared(tmp_path, pair, a_genome, a_genome)
    assert gate.pair_outcome(tmp_path, pair) == "admitted"


def test_the_panels_genotypes_are_read_as_its_people_hold_them(tmp_path: Path) -> None:
    panel, haplotypes = make_panel(tmp_path / "panel")
    table = pl.read_parquet(panel.sites).with_row_index("at")
    asked = gate.snv_sites(panel, (CONTIG,)).filter(pl.len().over("chrom", "pos") == 1)
    at = asked.join(table.select("at", "pos", "ref", "alt"), on=["pos", "ref", "alt"], maintain_order="left")["at"].to_list()
    expected = np.array([[pair[0][i] + pair[1][i] for i in at] for pair in haplotypes.values()])
    assert (gate.panel_copies(panel, asked) == expected).all()


def test_spaced_places_keep_one_per_stretch() -> None:
    kept = gate.spaced_places(places([(5, "A", "C"), (9, "A", "C"), (25_000, "A", "C"), (45_000, "A", "C")]))
    assert kept["pos"].to_list() == [5, 25_000, 45_000]


# --- the shuffled control ----------------------------------------------------------------------------------


def chip_facet(folder: Path, panel: Panel, genotypes: np.ndarray) -> Loaded:
    """A chip file as `prepare` leaves it: letters at the panel's single-alternate places, REF read."""
    at = gate.snv_sites(panel, (CONTIG,)).filter(pl.len().over("chrom", "pos") == 1)
    records = [(pos, ref, alt, f"{int(n == 2)}/{int(n >= 1)}") for (pos, ref, alt), n in zip(at.select("pos", "ref", "alt").iter_rows(), genotypes, strict=False)]
    return with_ref_read(write_genome(folder / "chip.vcf", records, blocks=None))


def test_shuffling_moves_genotypes_only_between_places_that_can_hold_them(tmp_path: Path) -> None:
    """The same places, REFs and allele counts, every genotype possible at its place, and most of them at another one."""
    panel, haplotypes = make_panel(tmp_path / "panel", places=2_000)
    sites = gate.snv_sites(panel, (CONTIG,))
    chip = chip_facet(tmp_path, panel, np.random.default_rng(2).integers(0, 3, sites.height))
    dealt = gate.shuffled_between_places(chip, sites, (CONTIG,), seed=9).calls.collect()
    before = chip.calls.collect()
    assert dealt.select("pos", "ref").equals(before.select("pos", "ref"))
    assert dealt.height and dealt["gt_alleles"].list.sort().value_counts(sort=True).sort("gt_alleles").equals(before["gt_alleles"].list.sort().value_counts(sort=True).sort("gt_alleles"))
    allowed = dealt.join(sites.select("pos", pl.col("ref").alias("r"), pl.col("alt").alias("a")), on="pos").filter(pl.len().over("pos") == 1)
    assert allowed.select((pl.col("gt_alleles").list.set_difference(pl.concat_list("r", "a")).list.len() == 0).all()).item()
    assert (dealt["source_gt"] != before["source_gt"]).mean() > 0.4
    assert dealt.equals(gate.shuffled_between_places(chip, sites, (CONTIG,), seed=9).calls.collect())


# --- the score ----------------------------------------------------------------------------------------------


def test_the_best_matching_group_is_the_one_the_markers_were_drawn_from() -> None:
    sites, rng = gate.only_snvs(record_table(1_500)), np.random.default_rng(8)
    for group in SUPER_POPULATIONS:
        copies = rng.binomial(2, sites[f"ac_{group}"].to_numpy() / 1_000)
        sent = sites.select("chrom", "pos", "ref", "alt").with_columns(pl.Series("copies", copies, dtype=pl.UInt8))
        assert gate.best_matching_group(sent, sites) == group
    with pytest.raises(ValueError):
        gate.best_matching_group(sent.head(0), sites)
    with pytest.raises(ValueError, match="1 measured marker"):
        gate.best_matching_group(sent.with_columns(pl.when(pl.int_range(pl.len()) == 3).then(1).otherwise("pos").cast(pl.UInt32).alias("pos")), sites)


def run_record() -> RunRecord:
    return RunRecord(
        purpose="impute", facet_id="f", facet_sha256=None, engine="stub", engine_version="1", engine_sha256="0" * 64, settings={}, seed=1, threads=1, panel="synthetic",
        panel_release="1", panel_digest=DIGEST, datasets={}, markers={}, contigs=(ContigRun(chrom=CONTIG, state=ContigState.DONE),), decimals=2,
    )


def identity(work: Path, pair: gate.Pair, contig: str, shuffled: bool, **more: object) -> gate.RunIdentity:
    whole = {
        "chip": gate.prepared_digest(work, pair, "chip"), "truth": gate.prepared_digest(work, pair, "truth"), "shuffled": shuffled, "contig": contig, "panel": DIGEST, "reference": "r",
        "genetic_map": "m", "engine": "stub", "engine_version": "1", "engine_sha256": "0" * 64, "seed": gate.SEED, "threads": 1, "memory_gb": 1.0, "code": gate.run_code(),
    }
    return gate.RunIdentity(**{**whole, **more})


def left_by_run(work: Path, pair: gate.Pair, records: pl.DataFrame, chances: np.ndarray, copies: np.ndarray, *, shuffled: bool = False) -> None:
    """The files `run` leaves: every tenth place measured, the others imputed with `chances`."""
    folder, measured = gate._run_folder(work, pair, shuffled), np.arange(records.height) % 10 == 0
    rows = records.select(gate._ALLELE).with_columns(
        pl.Series("state", np.where(measured, PlaceState.MEASURED.value, PlaceState.IMPUTED.value)), pl.Series("copies", copies, dtype=pl.UInt8),
        *[pl.when(~pl.Series(measured)).then(pl.Series(chances[:, i], dtype=pl.Float32)).alias(name) for i, name in enumerate(("p0", "p1", "p2"))],
        literal=pl.Series(~measured),
    )
    for (contig,), part in rows.group_by("chrom", maintain_order=True):
        gate._write_parquet(gate._run_file(folder, contig, "rows"), part.drop("copies"))
        gate._write_parquet(gate._run_file(folder, contig, "sent"), part.filter(pl.col("state") == "measured").select(*gate._ALLELE, "copies"))
        rewrite_state(work, pair, contig, shuffled=shuffled)


def rewrite_state(work: Path, pair: gate.Pair, contig: str, *, shuffled: bool = False, state: ContigState = ContigState.DONE, **more: object) -> None:
    folder = gate._run_folder(work, pair, shuffled)
    files = {name: gate.file_sha256(gate._run_file(folder, contig, name)) for name in ("rows", "sent")} if state is ContigState.DONE else {}
    kept = gate.RunState(
        state=state, reason=None, identity=identity(work, pair, contig, shuffled, **more), files=files, seconds=2.0, peak_memory_mb=100.0, record=run_record(),
    )
    gate._write_json(folder / f"{contig}.json", kept)


Crowd = tuple[Path, list[gate.Pair], pl.DataFrame]


def make_crowd(work: Path, people: int = 10, *, truth: gate.Truth = gate.Truth.REFERENCE_STATED) -> Crowd:
    """`people` whose genotypes were drawn from the chances written for them, as `pairs`, `prepare` and `run` leave them."""
    records, rng, pairs = record_table(1_200), np.random.default_rng(6), []
    on = dict(records.select("pos", "chrom").iter_rows())
    for number in range(people):
        frequency = (records["ac"] / records["an"]).to_numpy()
        likely = rng.binomial(2, frequency)
        chances = np.full((records.height, 3), 0.02)
        chances[np.arange(records.height), likely] = 0.96
        copies = np.where(rng.random(records.height) < 0.96, likely, rng.integers(0, 3, records.height))
        pair = a_pair(f"p{number}", truth, depth=None if number % 3 else 40.0 + number)
        calls = [(pos, ref, alt, f"{int(n == 2)}/1") for (pos, ref, alt), n in zip(records.select("pos", "ref", "alt").iter_rows(), copies, strict=True) if n]
        silent = [(pos, pos) for pos, n in zip(records["pos"], copies, strict=True) if not n]
        work.mkdir(parents=True, exist_ok=True)
        genome = with_ref_read(write_genome(work / f"{number}.vcf", calls, blocks=silent if truth is gate.Truth.REFERENCE_STATED else None, on=on))
        as_prepared(work, pair, genome, genome)
        left_by_run(work, pair, records, chances, copies)
        if truth is gate.Truth.REFERENCE_STATED:
            left_by_run(work, pair, records, chances[rng.permutation(records.height)], copies, shuffled=True)
        pairs.append(pair)
    drawn(work, [pair.person for pair in pairs])
    return work, pairs, records


@pytest.fixture(scope="module")
def crowd(tmp_path_factory: pytest.TempPathFactory) -> Crowd:
    return make_crowd(tmp_path_factory.mktemp("crowd"))


@pytest.fixture(autouse=True)
def few_places(monkeypatch: pytest.MonkeyPatch) -> None:
    """A synthetic person brings hundreds of places, not a real one's hundreds of thousands."""
    monkeypatch.setattr(gate, "MIN_PLACES_PER_PERSON", 500)
    monkeypatch.setattr(gate, "MIN_PLACES_PER_CHROMOSOME", 100)


def score(crowd: Crowd, people: int = 10, contigs: tuple[str, ...] = gate.TEST_CONTIGS) -> gate.ChipScore:
    work, pairs, records = crowd
    for at, pair in enumerate(pairs):
        path = gate.pair_path(work, pair.person, pair.chip)
        if at < people:
            gate._write_json(path, pair)
        else:
            path.unlink(missing_ok=True)
    drawn(work, [pair.person for pair in pairs[:people]])
    return gate.score_chip(work, CHIP, records.filter(pl.col("chrom").is_in(contigs)), contigs, DIGEST)[0]


def whole_score(*chips: gate.ChipScore, contigs: tuple[str, ...] = gate.TEST_CONTIGS) -> gate.Score:
    return gate.Score(panel="synthetic", panel_release="1", panel_digest=DIGEST, protocol={"engine": "stub"}, contigs=contigs, seed=1, chips=chips)


OTHER = "23andme_v3"


def nobody(chip: str = OTHER) -> gate.ChipScore:
    """A chip that was gone through to the end and has nobody to decide."""
    return gate.ChipScore(chip=chip, people=0, people_variants_only=0)


def test_ten_people_with_true_chances_pass_and_both_controls_fail(crowd: Crowd) -> None:
    """D14's rule end to end on the files the steps leave: a pass, and each control missed by its interval over all ten."""
    scored, records = score(crowd), crowd[2]
    imputed = records.with_row_index("at").filter(pl.col("at") % 10 != 0)
    assert scored.people == 10 and scored.waiting == {} and scored.lost == {}
    assert scored.places_filled == 10 * imputed.filter(pl.col("kind") == "snv").height == scored.places_known
    assert scored.indels_filled == 10 * imputed.filter(pl.col("kind") == "indel").height > 0
    assert scored.snvs == {"imputed": scored.places_filled, "measured": 10 * (records.height - imputed.height)}
    assert scored.marks[FrequencyBand.COMMON].met
    for control in (scored.another_genome, scored.shuffled):
        assert control.people == 10 and control.information_verdict is Verdict.MISSED
    assert gate.why_not(scored) == []
    assert gate.decide(whole_score(nobody(), scored)) == (gate.Decision.GO, [CHIP])


def test_chances_that_state_the_opposite_do_not_pass(crowd: Crowd, monkeypatch: pytest.MonkeyPatch) -> None:
    read = gate.read_filled

    def turned(*given: object) -> gate.Filled:
        filled = read(*given)
        return filled.model_copy(update={"chances": filled.chances[:, ::-1]})

    monkeypatch.setattr(gate, "read_filled", turned)
    scored = score(crowd)
    assert {"honesty missed", "information missed"} <= set(gate.why_not(scored))
    assert gate.decide(whole_score(nobody(), scored)) == (gate.Decision.NO_GO, [])


def test_nine_people_decide_nothing(crowd: Crowd) -> None:
    scored = score(crowd, 9)
    assert any("9 people" in reason for reason in gate.why_not(scored))
    assert {"honesty open", "information open"} <= set(gate.why_not(scored))


def test_one_chromosome_is_never_a_decision(crowd: Crowd) -> None:
    """Audit B, D14: the same ten people pass every mark on chromosome 22 alone, and the answer is still "Incomplete"."""
    alone = score(crowd, contigs=(CONTIG,))
    assert alone.marks[FrequencyBand.COMMON].information_verdict is Verdict.MET
    decision, passed = gate.decide(whole_score(nobody(), alone, contigs=(CONTIG,)))
    assert decision is gate.Decision.INCOMPLETE and passed == []


def test_a_chip_with_work_left_neither_passes_nor_stops(crowd: Crowd) -> None:
    """A "no go" needs both deciding chips gone through to the end, and a "go" the passing one."""
    scored = score(crowd)
    waits = scored.model_copy(update={"waiting": {"not prepared": 1}})
    assert gate.decide(whole_score(nobody(), waits))[0] is gate.Decision.INCOMPLETE
    assert gate.decide(whole_score(nobody()))[0] is gate.Decision.INCOMPLETE, "the other chip was never scored"
    assert gate.decide(whole_score(nobody(), nobody(CHIP)))[0] is gate.Decision.NO_GO
    reported = scored.model_copy(update={"chip": "23andme_v5"})
    assert gate.decide(whole_score(nobody(), nobody(CHIP), reported))[0] is gate.Decision.NO_GO, "a chip that is reported only cannot pass"


def test_a_control_on_a_handful_of_places_or_not_on_everybody_is_no_control(crowd: Crowd, monkeypatch: pytest.MonkeyPatch) -> None:
    scored = score(crowd)
    fewer = scored.model_copy(update={"shuffled": scored.shuffled.model_copy(update={"people": 9})})
    assert gate.why_not(fewer) == ["control with shuffled genotypes not run on everybody"]
    monkeypatch.setattr(gate, "MIN_PLACES_PER_PERSON", scored.fewest_places + 1)
    assert any("scored places" in reason for reason in gate.why_not(scored))


def test_genomes_of_variant_rows_are_reported_apart_and_decide_nothing(tmp_path: Path) -> None:
    """D14 and proposal section 5: such people give a table of what was stated where the allele is, and no mark."""
    scored = score(make_crowd(tmp_path, 3, truth=gate.Truth.VARIANTS_ONLY))
    assert scored.people == 0 and scored.people_variants_only == 3 and scored.marks == {}
    assert set(scored.carried) == {gate.Truth.VARIANTS_ONLY}
    assert scored.carried[gate.Truth.VARIANTS_ONLY][FrequencyBand.COMMON].mean_chance > 0.8
    assert "nothing scored" in gate.why_not(scored)


# --- what is kept -----------------------------------------------------------------------------------------------


@pytest.fixture
def one_person(tmp_path: Path) -> Crowd:
    return make_crowd(tmp_path, 1)


def test_a_person_counts_only_with_every_run_done_controls_included(one_person: Crowd) -> None:
    work, [pair], _ = one_person
    assert score(one_person).people == 1
    folder = gate._run_folder(work, pair, True)
    (folder / "21.json").rename(folder / "kept")
    waiting = score(one_person)
    assert waiting.people == 0 and list(waiting.waiting) == ["not run on every chromosome, controls included"]
    rewrite_state(work, pair, "21", shuffled=True, state=ContigState.FAILED)
    lost = score(one_person)
    assert lost.people == 0 and lost.waiting == {} and lost.lost == {"a run failed": 1}


@pytest.mark.parametrize(
    "changed",
    [{"reference": "x"}, {"genetic_map": "x"}, {"engine_sha256": "1" * 64}, {"seed": 7}, {"threads": 2}, {"memory_gb": 2.0}, {"panel": "e" * 64}, {"chip": "x"}, {"truth": "x"}, {"code": "x"}, {"shuffled": True}],
    ids=lambda changed: next(iter(changed)),
)
def test_a_run_made_otherwise_is_not_taken_for_this_one(one_person: Crowd, changed: dict[str, object]) -> None:
    """Audit B (B7, C8): the panel alone does not identify a run."""
    work, [pair], _ = one_person
    folder, wanted = gate._run_folder(work, pair, False), identity(work, pair, CONTIG, False).model_dump(exclude={"contig"})
    assert gate.kept_run(folder, CONTIG, **wanted) is not None
    assert gate.kept_run(folder, CONTIG, **{**wanted, **changed}) is None


def test_a_changed_output_or_a_chip_prepared_again_makes_the_run_again(one_person: Crowd) -> None:
    work, [pair], _ = one_person
    folder = gate._run_folder(work, pair, False)
    file = gate._run_file(folder, CONTIG, "rows")
    whole = file.read_bytes()
    pl.read_parquet(file).with_columns(pl.lit(0.5, dtype=pl.Float32).alias("p1")).write_parquet(file)
    assert score(one_person).people == 0
    file.write_bytes(whole)
    assert score(one_person).people == 1
    chip = next((work / "prepared" / pair.key / "made" / "chip").rglob("calls.parquet"))
    pl.read_parquet(chip).with_columns(pl.lit("AA").alias("source_gt")).write_parquet(chip)
    assert score(one_person).people == 0, "and the kinship answer is asked again too"


def test_runs_made_with_two_settings_are_not_scored_together(one_person: Crowd) -> None:
    work, [pair], records = one_person
    rewrite_state(work, pair, CONTIG, threads=8)
    protocols = gate.score_chip(work, CHIP, records, gate.TEST_CONTIGS, DIGEST)[1]
    assert {one["threads"] for one in protocols} == {"1", "8"}


@pytest.mark.parametrize("damage", ["lost", "moved", "allele", "twice", "state"])
def test_a_row_that_is_not_the_panels_is_refused_and_never_dropped(one_person: Crowd, damage: str) -> None:
    """Audit B (D14): a base change with a damaged key fell out of an inner join and was counted as an insertion."""
    work, [pair], records = one_person
    folder = gate._run_folder(work, pair, False)
    file, at = gate._run_file(folder, CONTIG, "rows"), pl.int_range(pl.len()) == 5
    rows = pl.read_parquet(file)
    pl_damaged = {
        "lost": rows.filter(~at), "twice": pl.concat([rows, rows.tail(1)]), "moved": rows.with_columns(pl.when(at).then(pl.col("pos") + 1).otherwise("pos").alias("pos")),
        "allele": rows.with_columns(pl.when(at).then(pl.lit("N")).otherwise("alt").alias("alt")), "state": rows.with_columns(pl.when(at).then(pl.lit("other")).otherwise("state").alias("state")),
    }[damage]
    pl_damaged.write_parquet(file)
    rewrite_state(work, pair, CONTIG)
    with pytest.raises(ValueError):
        score(one_person)


def test_saved_chances_of_zero_are_refused_when_scored(one_person: Crowd) -> None:
    """Audit B: rows damaged after the engine's own check, their digests in order, still do not reach a mark."""
    work, [pair], _ = one_person
    file = gate._run_file(gate._run_folder(work, pair, False), CONTIG, "rows")
    likely = pl.col("p1") > 0.5
    pl.read_parquet(file).with_columns([pl.when(likely).then(pl.lit(0.0, dtype=pl.Float32)).otherwise(name).alias(name) for name in ("p0", "p1", "p2")]).write_parquet(file)
    rewrite_state(work, pair, CONTIG)
    with pytest.raises(ValueError, match="sum"):
        score(one_person)


# --- one run, for real but for the engine -------------------------------------------------------------------------


def test_a_second_alternate_at_a_measured_place_is_measured_and_not_scored(tmp_path: Path) -> None:
    """Audit B (C3, C4): the chip's call at a place counts the other alternate too, so the engine's chance for it is no imputed one."""
    panel, haplotypes = make_panel(tmp_path / "panel")
    records, both = gate.panel_records(panel, (CONTIG,)), next(iter(haplotypes.values()))
    copies = [first + second for first, second in zip(*both, strict=True)]
    here = records.with_columns(pl.Series("copies", copies)).with_row_index("at").filter((pl.col("kind") == "snv") & (pl.len().over("pos") == 2))
    # Places with two alternates where this person holds the first one only: the marker is sent on the first.
    first = here.filter((pl.col("copies").first().over("pos") > 0) & (pl.col("copies").last().over("pos") == 0))
    sent, second = first.filter(pl.int_range(pl.len()).over("pos") == 0), first.filter(pl.int_range(pl.len()).over("pos") == 1)
    assert sent.height > 2
    letters = [[ref if n == 1 else alt, alt] for ref, alt, n in sent.select("ref", "alt", "copies").iter_rows()]
    chip = load_rows(pl.DataFrame({"chrom": CONTIG, "pos": sent["pos"].cast(pl.Int64), "gt_alleles": letters}), assembly="GRCh38", callset_type="array", subject="p")
    copies_sent = pl.col("copies").replace_strict({1: [0, 1], 2: [1, 1]}, return_dtype=pl.List(pl.UInt8))
    read = sent.select("pos", pl.col("ref").alias("_ref"), pl.concat_list("alt").alias("_alts"), copies_sent.alias("_gt"))
    chip = chip.model_copy(update={"calls": chip.calls.collect().join(read, on="pos", how="left", maintain_order="left").with_columns(ref="_ref", alts="_alts", gt="_gt").drop("_ref", "_alts", "_gt").lazy()})
    store, fasta = tmp_path / "store", tmp_path / "small.fa"
    fasta.write_text(">1\nACGTACGT\n")
    ReferenceStore.open(store).add_fasta(fasta)
    said = {"chip": CHIP, "family": "genotype_table", "ref_seqcol_digest": ReferenceStore.open(store).collections()[0], "strand_check": "forward"}
    chip = chip.model_copy(update={"facets": chip.facets.with_columns(pl.lit(value).cast(chip.facets.collect_schema()[name]).alias(name) for name, value in said.items())})
    pair = a_pair()
    as_prepared(tmp_path, pair, chip, write_genome(tmp_path / "g.vcf", [(1_100, "A", "G", "0/1")], blocks=None))
    plink = tmp_path / "plink.map"
    plink.write_text(f"{CONTIG} . 0.0 1\n{CONTIG} . 50.0 50000000\n")
    engine = StubEngine(records, haplotypes[next(iter(haplotypes))])
    state = gate.run_contig(tmp_path, pair, identity(tmp_path, pair, CONTIG, False), panel, records, gate.only_snvs(records), engine, GeneticMap.from_plink(plink), store)
    folder = gate._run_folder(tmp_path, pair, False)
    kept = gate.kept_run(folder, CONTIG)
    assert state is ContigState.DONE and kept is not None, json.loads((folder / f"{CONTIG}.json").read_text())["reason"]
    rows = pl.read_parquet(gate._run_file(folder, CONTIG, "rows"))
    assert rows.select(gate._ALLELE).equals(records.select(gate._ALLELE))
    measured = rows.filter(pl.col("state") == PlaceState.MEASURED.value)
    assert set(measured["pos"]) == set(sent["pos"]) and measured.height == 2 * sent.height
    filled = gate.read_filled(folder, records, gate.only_snvs(records), (CONTIG,))
    scored = gate.only_snvs(records)[filled.site.tolist()].select(gate._ALLELE)
    assert scored.join(second, on=gate._ALLELE, how="semi").is_empty()
    assert set(scored.iter_rows()) == set(records.filter(pl.col("kind") == "snv").join(measured, on=gate._ALLELE, how="anti").select(gate._ALLELE).iter_rows())


# --- the rarer allele is the reference ---------------------------------------------------------------------------


def multi_allelic(chance_g: float, literal: bool) -> tuple[gate.Filled, pl.DataFrame]:
    """A>C at 60% and A>G at 10%, so the reference, at 30%, is rarer than C. The engine is sure that C is absent."""
    share = {"an": 1_000, **{f"an_{group}": 200 for group in SUPER_POPULATIONS}}
    rows = [{"chrom": CONTIG, "pos": 1_100, "ref": "A", "alt": alt, "kind": "snv", "ac": 10 * n, **{f"ac_{group}": 2 * n for group in SUPER_POPULATIONS}, **share} for alt, n in (("C", 60), ("G", 10))]
    sites = gate.only_snvs(pl.DataFrame(rows).select(PANEL_SITES.names()).cast(dict(PANEL_SITES)))
    at = sites.with_columns(pl.Series("p0", [1.0, 1 - chance_g]), pl.lit(0.0).alias("p1"), pl.Series("p2", [0.0, chance_g]), pl.Series("literal", [literal, False]))
    return gate.as_filled(at, "EUR", {}, 0), sites


def test_no_copy_of_one_alternate_is_not_two_copies_of_the_reference(tmp_path: Path) -> None:
    """Audit C (C2 to C4): the person is G/G. Asked about the rarer reference, "C is absent" was scored as certain and right."""
    genome = with_ref_read(write_genome(tmp_path / "g.vcf", [(1_100, "A", "C,G", "2/2")], blocks=None))
    filled, sites = multi_allelic(1.0, literal=False)
    truth = gate.truth_array(genome, gate.Truth.REFERENCE_STATED, sites)
    withheld = gate.tallies(filled, truth, sites, 2)
    assert withheld.withheld == 1 and withheld.bands[FrequencyBand.COMMON].pairs == 1, "G itself, the rarer allele of its record, is still scored"
    # Where the view does allow a reference chance, because the engine is sure that G is absent too, both answers are wrong and count so.
    filled, sites = multi_allelic(0.0, literal=True)
    wrong = gate.tallies(filled, truth, sites, 2)
    assert wrong.withheld == 0 and wrong.bands[FrequencyBand.COMMON].pairs == 2 and wrong.bands[FrequencyBand.COMMON].error == pytest.approx(2.0)
    assert filled.reference["panel"][0] == pytest.approx(0.3), "the reference's own frequency, not all that is not C"


def test_the_references_copies_are_read_from_the_genome(tmp_path: Path) -> None:
    genome = with_ref_read(write_genome(tmp_path / "g.vcf", [(1_100, "A", "C,G", "2/2"), (1_200, "A", "G", "0/1"), (1_300, "A", "C", "1/1")], blocks=[(1_400, 1_500)]))
    asked = places([(pos, "A", "C") for pos in (1_100, 1_200, 1_300, 1_400, 1_600)])
    read = gate.known_genotypes(genome, gate.Truth.REFERENCE_STATED, asked)
    assert read["copies"].to_list() == [0, 0, 2, 0, None] and read["reference"].to_list() == [0, 1, 0, 2, None]


def test_a_chromosome_without_scored_places_is_no_evidence(crowd: Crowd, monkeypatch: pytest.MonkeyPatch) -> None:
    """Audit C (D15): runs finished on all three chromosomes, everything scored on one of them."""
    read = gate.read_filled

    def one_only(*given: object) -> gate.Filled:
        filled, chroms = read(*given), gate.only_snvs(crowd[2])["chrom"].to_numpy()
        kept = chroms[filled.site] == CONTIG
        cut = {name: {key: values[kept] for key, values in getattr(filled, name).items()} for name in ("alternate", "reference")}
        return filled.model_copy(update={"site": filled.site[kept], "chances": filled.chances[kept], "literal": filled.literal[kept], **cut})

    whole = score(crowd)
    assert set(whole.fewest_on) == set(gate.TEST_CONTIGS) and gate.why_not(whole) == []
    monkeypatch.setattr(gate, "MIN_PLACES_PER_PERSON", 100)
    monkeypatch.setattr(gate, "read_filled", one_only)
    scored = score(crowd)
    assert scored.fewest_on == {"20": 0, "21": 0, CONTIG: whole.fewest_on[CONTIG]}
    assert len([reason for reason in gate.why_not(scored) if "chromosome" in reason]) == 2
    assert gate.decide(whole_score(nobody(), scored))[0] is gate.Decision.NO_GO


# --- two callers, and what is prepared again ----------------------------------------------------------------------------


def two_callers(path: Path, records: list[str]) -> Loaded:
    """PGP's own layout: freeBayes' calls and VarScan2's merged into one file, INFO/SF naming the caller."""
    meta = [
        "##fileformat=VCFv4.2", "##reference=hg19.fa", '##INFO=<ID=SF,Number=.,Type=String,Description="Source File">', '##INFO=<ID=AC,Number=A,Type=Integer,Description="n">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', '##source=freeBayes v0.9.21', "##source=VarScan2", "##contig=<ID=chr1,length=249250621>",
        "##source_20160919.1=vcf-merge(r840) one.chr1.FB.vcf.gz one.chr1.VS.vcf.gz", "##sourceFiles_20160919.1=0:one.chr1.FB.vcf.gz,1:one.chr1.VS.vcf.gz",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tunknown\tSample1",
    ]
    path.write_text("\n".join(meta + records) + "\n")
    return load(path, subject="one")


def test_a_genome_of_two_callers_is_read_from_both(tmp_path: Path) -> None:
    """Audit B (R6): such a file is two facets. Either caller's call is taken; where they differ the genome does not say."""
    line = "chr1\t{}\t.\tA\tG\t50\tPASS\tAC=1;SF={}\tGT\t{}\t{}"
    genome = two_callers(tmp_path / "m.vcf", [line.format(1_100, "0", "0/1", "."), line.format(1_200, "1", ".", "1/1"), line.format(1_300, "0,1", "0/1", "1/1"), line.format(1_400, "0,1", "0/1", "0/1")])
    assert [one.facets.collect().height for one in gate.facets_apart(genome)] == [1, 1]
    asked = places([(pos, "A", "G") for pos in (1_100, 1_200, 1_300, 1_400, 1_500)]).with_columns(pl.lit("1").alias("chrom"))
    assert gate.truth_of(genome) is gate.Truth.VARIANTS_ONLY and gate._build_of(genome) == "GRCh37"
    assert gate.known_copies(genome, gate.Truth.VARIANTS_ONLY, asked).to_list() == [1, 2, None, 1, None]


def test_one_caller_that_says_another_person_outweighs_the_other(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    line = "chr1\t{}\t.\tA\tG\t50\tPASS\tAC=1;SF={}\tGT\t{}\t{}"
    genome = two_callers(tmp_path / "m.vcf", [line.format(1_100, "0", "0/1", "."), line.format(1_200, "1", ".", "1/1")])
    for answers, expected in (((True, False), False), ((True, None), True), ((None, None), None), ((True, True), True)):
        given = iter(answers)
        monkeypatch.setattr(gate, "same_person", lambda chip, one: next(given))
        assert gate.one_person(genome.model_copy(update={"facets": genome.facets.head(1)}), genome)[0] is expected


def test_a_chip_lifted_under_another_rule_is_prepared_again(one_person: Crowd) -> None:
    """An insertion probe's code is kept by a later lift: a chip file lifted before must not be run."""
    work, [pair], _ = one_person
    assert gate.prepared(work, pair) is not None
    path = work / "prepared" / pair.key / "done.json"
    kept = json.loads(path.read_text())
    for name in ("lift", "resolve", "schema"):
        path.write_text(json.dumps({**kept, "key": {**kept["key"], name: "0"}}))
        assert gate.prepared(work, pair) is None
    assert list(score(one_person).waiting) == ["not prepared"]


def test_manifests_are_known_by_what_they_hold(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Audit C (B7): the directory's path stays while a manifest in it is replaced."""
    (tmp_path / "one.zip").write_bytes(b"one")
    monkeypatch.setenv("JUST_VCF_MANIFESTS_DIR", str(tmp_path))
    first = gate.manifests_digest()
    (tmp_path / "one.zip").write_bytes(b"two")
    assert gate.manifests_digest() != first
    (tmp_path / "one.zip").write_bytes(b"one")
    assert gate.manifests_digest() == first
    monkeypatch.setenv("JUST_VCF_MANIFESTS_DIR", "")
    assert gate.manifests_digest() == "none"


# --- the survey ---------------------------------------------------------------------------------------------------------


def test_a_survey_asks_each_file_once_and_again_when_it_changed(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    person = tmp_path / "participants" / "p0"
    for name, text in (("upload-1/chip.txt", "a"), ("arvados-1/genome.txt", "b"), ("other/x", "c")):
        (person / name).parent.mkdir(parents=True, exist_ok=True)
        (person / name).write_text(text)
    asked: list[str] = []

    def told(path: Path) -> Sniffed:
        asked.append(path.name)
        return Sniffed(path=path, outcome=SniffOutcome.DETECTED, format="23andme" if path.name == "chip.txt" else "cgi_var", build="GRCh37")

    def loaded(one: Sniffed) -> Loaded:
        asked.append("load")
        return load_rows(pl.DataFrame({"chrom": ["1"], "pos": [5], "gt_alleles": [["A", "A"]]})).model_copy(update={"facets": pl.LazyFrame({"chip": [CHIP]})})

    monkeypatch.setattr(gate, "sniff", told)
    monkeypatch.setattr(gate, "load", loaded)
    first, counts = gate.survey(tmp_path / "participants", None, tmp_path)
    assert asked == ["chip.txt", "genome.txt", "load"] and counts["people_with_both"] == 1 and list(first[CHIP]) == ["p0"]
    assert gate.survey(tmp_path / "participants", None, tmp_path) == (first, counts) and len(asked) == 3
    (person / "upload-1/chip.txt").write_text("another file")
    assert gate.survey(tmp_path / "participants", None, tmp_path)[1] == counts
    assert asked[3:] == ["chip.txt", "load"]


def test_a_pairs_cache_is_gone_when_the_pair_is_settled(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """One process holds one genome at most, also after a failure, and clears what a killed one left. Another live process's stays."""
    monkeypatch.setenv("JUST_VCF_CACHE_DIR", str(tmp_path))
    dead, alive = tmp_path / "pgp-gate-999999999", tmp_path / "pgp-gate-1"
    dead.mkdir()
    alive.mkdir()
    with gate.passing_cache() as own:
        genome = write_genome(tmp_path / "g.vcf", [(1_100, "A", "G", "0/1")], blocks=None)
        assert genome.calls.collect().height == 1 and any(own.rglob("*.parquet")) and not dead.exists()
    with pytest.raises(KeyError), gate.passing_cache() as failed:
        raise KeyError
    assert not own.exists() and not failed.exists() and alive.exists()
    assert gate.cache_dir() == tmp_path and not any(tmp_path.rglob("*.parquet"))


def settled(work: Path, admitted: int, refused: int = 0) -> list[str]:
    """Pair files of so many people, admitted and turned away."""
    names = [f"p{n}" for n in range(admitted + refused)]
    for n, name in enumerate(names):
        state = gate.PairState.ADMITTED if n < admitted else gate.PairState.ANOTHER_PERSON
        gate._write_json(gate.pair_path(work, name, CHIP), a_pair(name).model_copy(update={"state": state}))
    return names


def test_a_draw_is_finished_when_enough_are_admitted_or_nobody_is_left(tmp_path: Path) -> None:
    assert gate.PEOPLE_PER_CHIP == 12
    names = settled(tmp_path, 11, 2)
    whole = drawn(tmp_path, names)
    assert whole.registered and whole.finished, "everybody was looked at"
    assert not drawn(tmp_path, names, looked_at=whole.looked_at[:-1]).finished
    enough = drawn(tmp_path, settled(tmp_path, 12))
    assert enough.registered and enough.finished


def test_a_trial_or_another_draw_never_decides(crowd: Crowd) -> None:
    """Audit C (D15): a trial with `--limit` that admits enough people drew them from a part of the pool."""
    work, pairs, records = crowd
    names = [pair.person for pair in pairs]
    good = score(crowd)
    assert good.waiting == {}
    whole = drawn(work, names)
    others: list[dict[str, object]] = [
        {"limit": 40}, {"seed": 7}, {"wanted": 10}, {"looked_at": whole.looked_at[::-1]}, {"looked_at": whole.looked_at[1:]}, {"pool": {**whole.pool, "p99": True, "p98": True, "p97": True}},
    ]
    for other in others:
        drawn(work, names, **other)
        scored = gate.score_chip(work, CHIP, records, gate.TEST_CONTIGS, DIGEST)[0]
        assert scored.waiting, other
        assert gate.decide(whole_score(nobody(), scored)) == (gate.Decision.INCOMPLETE, []), other


@pytest.mark.parametrize("harm", ["missing", "another", "changed", "not prepared", "not run", "no record"])
def test_a_person_the_draw_admitted_cannot_go_missing(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, harm: str) -> None:
    """Audit C: one admitted person's pair file removed from a finished draw of eleven left ten who passed, and a "go"."""
    monkeypatch.setattr(gate, "MIN_PEOPLE_TO_DECIDE", 1)
    work, pairs, records = make_crowd(tmp_path, 2)
    path = gate.pair_path(work, pairs[0].person, CHIP)
    if harm == "missing":
        path.unlink()
    elif harm == "another":
        gate._write_json(gate.pair_path(work, "p9", CHIP), a_pair("p9"))
    elif harm == "changed":
        gate._write_json(path, pairs[0].model_copy(update={"state": gate.PairState.ANOTHER_PERSON}))
    elif harm == "not prepared":
        (work / "prepared" / pairs[0].key / "done.json").unlink()
    elif harm == "not run":
        (gate._run_folder(work, pairs[0], True) / "20.json").unlink()
    else:
        (work / "admission" / f"{CHIP}.json").unlink()
    scored = gate.score_chip(work, CHIP, records, gate.TEST_CONTIGS, DIGEST)[0]
    assert sum(scored.waiting.values()) == 1 and scored.lost == {}
    assert gate.decide(whole_score(nobody(), scored))[0] is gate.Decision.INCOMPLETE


def test_a_draws_record_is_written_from_the_pair_files_that_are_there(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Pairs admitted by an earlier version stand: no file is read again for the record."""
    names = settled(tmp_path, 12, 3)
    chip = Sniffed(path=tmp_path / "chip.txt", outcome=SniffOutcome.DETECTED, format="23andme", build="GRCh37")
    genome = Sniffed(path=tmp_path / "var-GS1-ASM.tsv", outcome=SniffOutcome.DETECTED, format="cgi_var", build="GRCh37")
    found = {one: {} for one in gate.CHIPS} | {CHIP: {name: (chip, [genome]) for name in names}}
    monkeypatch.setattr(gate, "survey", lambda *given: (found, gate.Counter()))
    monkeypatch.setattr(gate, "check_pair", lambda *given, **more: pytest.fail("a settled pair was read again"))
    gate.pairs(work=tmp_path, participants=tmp_path, per_chip=gate.PEOPLE_PER_CHIP, limit=None, only_chip=[CHIP])
    record = gate.admission(tmp_path, CHIP)
    assert record.registered and record.finished and record.admitted == 12
    gate.pairs(work=tmp_path, participants=tmp_path, per_chip=gate.PEOPLE_PER_CHIP, limit=30, only_chip=[CHIP])
    assert not gate.admission(tmp_path, CHIP).registered


# --- the report -----------------------------------------------------------------------------------------------


def test_the_report_opens_with_the_decision_and_names_nobody(crowd: Crowd) -> None:
    scored = score(crowd)

    def page(one: gate.ChipScore, **more: object) -> str:
        whole = whole_score(nobody(), one, **more)
        return gate.report_text(gate.Score.model_validate_json(whole.model_dump_json()), {CHIP: {"admitted": 10}}, {"none_close": 10})

    go = page(scored)
    assert go.splitlines()[2].startswith("**Go.**") and CHIP in go.splitlines()[2]
    assert not any(f"p{number}-" in go for number in range(10)) and str(crowd[0]) not in go
    stop = page(scored.model_copy(update={"shuffled": None}))
    assert stop.splitlines()[2].startswith("**No go.**") and "shuffled genotypes not run on everybody" in stop
    assert page(scored, contigs=(CONTIG,)).splitlines()[2].startswith("**Incomplete.**")


def test_the_report_says_for_how_many_people_no_depth_is_stated(crowd: Crowd) -> None:
    """R6: unknown is reported, not taken for enough."""
    scored = score(crowd)
    assert scored.depth_not_stated == sum(pair.depth is None for pair in crowd[1]) > 0
    page = gate.report_text(whole_score(scored), {}, {}).splitlines()
    head = next(line for line in page if "Depth not stated" in line).split("|")
    row = page[page.index("|".join(head)) + 2].split("|")
    assert row[head.index(" Depth not stated, of those who decide ")].strip() == str(scored.depth_not_stated)
