"""The array go or no-go script (RM366, D14) on synthetic files: which pairs count, how a truth is read, what decides.

No engine runs here and no real person is read: runs are written down as the `run` step leaves them. The controls are a genome
of variant rows whose silence must not be read, a relative hidden in a panel, and chances that must not pass.
"""

from pathlib import Path

import numpy as np
import polars as pl
import pytest

import imputation_pgp_gate as gate
from imputation_fixtures import CONTIG, make_panel
from just_vcf.imputation.contract import SUPER_POPULATIONS, ContigRun, ContigState, FrequencyBand, Panel, RunRecord
from just_vcf.imputation.marks import Verdict
from just_vcf.loading import Loaded, load
from just_vcf.site_genotypes import facet_of, read_site_genotypes
from just_vcf.sniff import Sniffed, SniffOutcome
from just_vcf.store import Store

CHIP, DIGEST = "23andme_v4", "d" * 64
BASES = ("A", "C", "G", "T")


# --- synthetic files ---------------------------------------------------------------------------------


def write_genome(path: Path, records: list[tuple[int, str, str, str]], *, blocks: list[tuple[int, int]] | None) -> Loaded:
    """A one-sample GRCh38 VCF on chr22 from `(pos, ref, alt, gt)`; with `blocks` a gVCF that states reference over those spans."""
    lines = [
        "##fileformat=VCFv4.2", "##contig=<ID=chr1,length=248956422>", "##contig=<ID=chr22,length=50818468>",
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">', '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##ALT=<ID=NON_REF,Description="Any other allele">', "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tone",
    ]
    rows = [(pos, f"chr22\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT\t{gt}") for pos, ref, alt, gt in records]
    rows += [(start, f"chr22\t{start}\t.\tN\t<NON_REF>\t.\t.\tEND={end}\tGT\t0/0") for start, end in blocks or ()]
    path.write_text("\n".join(lines + [line for _, line in sorted(rows)]) + "\n")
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


def site_table(count: int, seed: int = 3) -> pl.DataFrame:
    """Single-base panel records 1,000 bases apart, as `snv_sites` gives them; every fifth is rare, the groups' frequencies differ."""
    rng = np.random.default_rng(seed)
    ref = rng.integers(0, 4, count)
    frequency = np.where(np.arange(count) % 5 == 0, 0.004, rng.uniform(0.06, 0.94, count))
    columns: dict[str, object] = {
        "site": np.arange(count, dtype=np.uint32), "chrom": [CONTIG] * count, "pos": 20_000_000 + 1_000 * np.arange(count),
        "ref": [BASES[i] for i in ref], "alt": [BASES[(i + 1) % 4] for i in ref],
    }
    ac = np.zeros(count, dtype=np.int64)
    for group in SUPER_POPULATIONS:
        columns[f"ac_{group}"] = rng.binomial(1_000, np.clip(frequency + rng.normal(0, 0.08, count) * (frequency > 0.05), 0.001, 0.999))
        columns[f"an_{group}"] = np.full(count, 1_000)
        ac += columns[f"ac_{group}"]
    share = np.minimum(ac / 5_000, 1 - ac / 5_000)
    band = np.where(share >= 0.05, FrequencyBand.COMMON.value, np.where(share >= 0.01, FrequencyBand.LOW.value, FrequencyBand.RARE.value))
    return pl.DataFrame({**columns, "ac": ac, "an": np.full(count, 5_000), "band": band}).with_columns(pl.col("pos").cast(pl.UInt32))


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
    gate._write_json(tmp_path / "prepared" / pair.key / "done.json", {})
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
    sites, rng = site_table(1_500), np.random.default_rng(8)
    for group in SUPER_POPULATIONS:
        copies = rng.binomial(2, sites[f"ac_{group}"].to_numpy() / 1_000)
        sent = sites.select("chrom", "pos", "ref", "alt").with_columns(pl.Series("copies", copies, dtype=pl.UInt8))
        assert gate.best_matching_group(sent, sites) == group
    with pytest.raises(ValueError):
        gate.best_matching_group(sent.head(0), sites)


def run_record() -> RunRecord:
    return RunRecord(
        purpose="impute", facet_id="f", facet_sha256=None, engine="stub", engine_version="1", engine_sha256="0" * 64, settings={}, seed=1, threads=1, panel="synthetic",
        panel_release="1", panel_digest=DIGEST, datasets={}, markers={}, contigs=(ContigRun(chrom=CONTIG, state=ContigState.DONE),), decimals=2,
    )


def left_by_run(work: Path, pair: gate.Pair, sites: pl.DataFrame, chances: np.ndarray, copies: np.ndarray, *, shuffled: bool = False) -> None:
    """The files `run` leaves for one contig: every tenth place measured, the others filled in with `chances`."""
    folder, alleles = work / "runs" / (f"{pair.key}.shuffled" if shuffled else pair.key), sites.select("chrom", "pos", "ref", "alt")
    measured = np.arange(sites.height) % 10 == 0
    filled = alleles.with_columns([pl.Series(name, chances[:, i], dtype=pl.Float32) for i, name in enumerate(("gp0", "gp1", "gp2"))])
    gate._write_parquet(folder / f"{CONTIG}.rows.parquet", filled.filter(~measured))
    gate._write_parquet(folder / f"{CONTIG}.sent.parquet", alleles.with_columns(pl.Series("copies", copies, dtype=pl.UInt8)).filter(measured))
    state = gate.RunState(state=ContigState.DONE, reason=None, panel_digest=DIGEST, seconds=2.0, peak_memory_mb=100.0, record=run_record())
    gate._write_json(folder / f"{CONTIG}.json", state)


def make_crowd(work: Path, people: int = 10, *, truth: gate.Truth = gate.Truth.REFERENCE_STATED) -> tuple[Path, list[gate.Pair], pl.DataFrame]:
    """`people` whose genotypes were drawn from the chances written for them, as `prepare` and `run` leave them."""
    sites, rng, pairs = site_table(1_200), np.random.default_rng(6), []
    for number in range(people):
        frequency = (sites["ac"] / sites["an"]).to_numpy()
        likely = rng.binomial(2, frequency)
        chances = np.full((sites.height, 3), 0.02)
        chances[np.arange(sites.height), likely] = 0.96
        copies = np.where(rng.random(sites.height) < 0.96, likely, rng.integers(0, 3, sites.height))
        pair = gate.Pair(person=f"p{number}", chip=CHIP, state=gate.PairState.ADMITTED, chip_path="", truth=truth)
        records = [(pos, ref, alt, f"{int(n == 2)}/1") for (pos, ref, alt), n in zip(sites.select("pos", "ref", "alt").iter_rows(), copies, strict=True) if n]
        silent = [(pos, pos) for pos, n in zip(sites["pos"], copies, strict=True) if not n]
        work.mkdir(parents=True, exist_ok=True)
        genome = with_ref_read(write_genome(work / f"{number}.vcf", records, blocks=silent if truth is gate.Truth.REFERENCE_STATED else None))
        genome = genome.model_copy(update={"facets": genome.facets.with_columns(pl.lit("one").alias("subject"))})
        Store.open(work / "prepared" / pair.key / "truth", subject="one").add(genome)
        left_by_run(work, pair, sites, chances, copies)
        if number == 0:
            left_by_run(work, pair, sites, chances[rng.permutation(sites.height)], copies, shuffled=True)
        pairs.append(pair)
    return work, pairs, sites


@pytest.fixture(scope="module")
def crowd(tmp_path_factory: pytest.TempPathFactory) -> tuple[Path, list[gate.Pair], pl.DataFrame]:
    return make_crowd(tmp_path_factory.mktemp("crowd"))


def score(crowd: tuple[Path, list[gate.Pair], pl.DataFrame], people: int = 10) -> gate.ChipScore:
    work, pairs, sites = crowd
    return gate.score_chip(work, CHIP, pairs[:people], sites, (CONTIG,), DIGEST)[0]


def test_ten_people_with_true_chances_pass_and_both_controls_fail(crowd: tuple[Path, list[gate.Pair], pl.DataFrame]) -> None:
    """D14's rule end to end on the files the steps leave."""
    scored, sites = score(crowd), crowd[2]
    assert scored.people == 10 and scored.not_finished == 0
    assert scored.places_filled == 10 * (sites.height - len(range(0, sites.height, 10))) == scored.places_known
    assert scored.marks[FrequencyBand.COMMON].met
    assert scored.another_genome.information_verdict is Verdict.MISSED
    assert scored.shuffled.lowest_information < 0.5
    assert gate.why_not(scored) == []


def test_chances_that_state_the_opposite_do_not_pass(crowd: tuple[Path, list[gate.Pair], pl.DataFrame], monkeypatch: pytest.MonkeyPatch) -> None:
    read = gate.read_filled

    def turned(*given: object) -> tuple[gate.Filled | None, list[gate.RunState]]:
        filled, kept = read(*given)
        return filled.model_copy(update={"chances": filled.chances[:, ::-1]}) if filled else None, kept

    monkeypatch.setattr(gate, "read_filled", turned)
    assert {"honesty missed", "information missed"} <= set(gate.why_not(score(crowd)))


def test_nine_people_decide_nothing(crowd: tuple[Path, list[gate.Pair], pl.DataFrame]) -> None:
    scored = score(crowd, 9)
    assert any("9 people" in reason for reason in gate.why_not(scored))
    assert {"honesty open", "information open"} <= set(gate.why_not(scored))


def test_genomes_of_variant_rows_are_reported_apart_and_decide_nothing(tmp_path: Path) -> None:
    """D14 and proposal section 5: such people give a table of what was stated where the allele is, and no mark."""
    scored = score(make_crowd(tmp_path, 3, truth=gate.Truth.VARIANTS_ONLY))
    assert scored.people == 0 and scored.people_variants_only == 3 and scored.marks == {}
    assert set(scored.carried) == {gate.Truth.VARIANTS_ONLY}
    assert scored.carried[gate.Truth.VARIANTS_ONLY][FrequencyBand.COMMON].mean_chance > 0.8
    assert "nothing scored" in gate.why_not(scored)


def test_an_unfinished_or_failed_contig_or_another_panel_leaves_the_person_out(tmp_path: Path) -> None:
    sites = site_table(100)
    pair = gate.Pair(person="p", chip=CHIP, state=gate.PairState.ADMITTED, chip_path="", truth=gate.Truth.REFERENCE_STATED)
    chances = np.tile([0.5, 0.3, 0.2], (sites.height, 1))
    left_by_run(tmp_path, pair, sites, chances, np.zeros(sites.height))
    folder = tmp_path / "runs" / pair.key
    assert gate.finished(folder, CONTIG, DIGEST) is not None
    assert gate.finished(folder, CONTIG, "e" * 64) is None
    assert gate.read_filled(folder, sites, (CONTIG, "21"), DIGEST)[0] is None
    kept = gate.finished(folder, CONTIG, DIGEST)
    gate._write_json(folder / f"{CONTIG}.json", kept.model_copy(update={"state": ContigState.FAILED}))
    assert gate.finished(folder, CONTIG, DIGEST) is None
    scored, _ = gate.score_chip(tmp_path, CHIP, [pair], sites, (CONTIG,), DIGEST)
    assert scored.people == 0 and scored.not_finished == 1


# --- the report -----------------------------------------------------------------------------------------------


def test_the_report_opens_with_the_decision_and_names_nobody(crowd: tuple[Path, list[gate.Pair], pl.DataFrame]) -> None:
    scored = score(crowd)

    def page(one: gate.ChipScore) -> str:
        whole = gate.Score(panel="synthetic", panel_release="1", panel_digest=DIGEST, engine="stub 1", contigs=(CONTIG,), seed=1, chips=(one,))
        return gate.report_text(gate.Score.model_validate_json(whole.model_dump_json()), {CHIP: {"admitted": 10}}, {"none_close": 10})

    go = page(scored)
    assert go.splitlines()[2].startswith("**Go.**") and CHIP in go.splitlines()[2]
    assert not any(f"p{number}-" in go for number in range(10)) and str(crowd[0]) not in go
    stop = page(scored.model_copy(update={"shuffled": None}))
    assert stop.splitlines()[2].startswith("**No go.**") and "shuffled genotypes not run" in stop
