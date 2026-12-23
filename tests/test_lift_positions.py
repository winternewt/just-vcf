"""RM318: `lift_positions` lifts bare positions through a chain, with no reference and no alleles.

The chain is synthetic: `CHAINS` names each chain's ungapped runs, and both the chain file and the
expected place of every base are written from it, the second one base at a time. pyliftover (the
`conversions` extra) is an independent reading of the same file.
"""

from collections import defaultdict
from pathlib import Path

import polars as pl
import pytest

from just_vcf import LiftedPositions, lift_positions, read_chain
from just_vcf.positions import POSITION_COLUMNS, UNLIFTED_POSITION_REASONS
from just_vcf.schema import canonical_chrom

SOURCE_SIZES = {"chr1": 1_000, "chr2": 400, "chrM": 16_571, "chr6_alt": 200}
TARGET_SIZES = {"chr1": 1_100, "chr2": 900, "chrX": 600, "chrM": 16_569, "chr9_fix": 300}
# source contig, target contig, target strand, then runs (source start, target start, size), 0-based; on
# `-` the target starts count on the reverse strand, as the chain format has them.
CHAINS = [
    ("chr1", "chr1", "+", [(100, 150, 50), (160, 200, 40), (200, 250, 30)]),  # a gap of 10 source bases, then one of target bases alone
    ("chr1", "chr2", "-", [(300, 100, 60), (365, 160, 35)]),  # minus strand, a 5-base gap
    ("chr1", "chrX", "+", [(380, 10, 100)]),  # overlaps the last 20 bases of the chain before
    ("chr1", "chr1", "+", [(600, 700, 50)]),
    ("chr1", "chr1", "+", [(620, 720, 60)]),  # repeats the mapping of the chain before and runs on (F14)
    ("chr1", "chr9_fix", "+", [(900, 0, 100)]),  # to the source contig's last base
    ("chr2", "chr1", "+", [(0, 500, 100), (250, 800, 50)]),  # from the first base, to another contig
    ("chr2", "chrX", "+", [(150, 300, 10)]),  # inside the gap of the chain before: the bases after it are still in that gap
    ("chrM", "chrM", "+", [(0, 0, 300)]),
    ("chr6_alt", "chr1", "+", [(10, 30, 20)]),
]


def write_chain(path: Path, chains: list = CHAINS, sources: dict[str, int] = SOURCE_SIZES, targets: dict[str, int] = TARGET_SIZES) -> Path:
    lines = []
    for index, (source, target, strand, runs) in enumerate(chains, start=1):
        (first_s, first_t, _), (last_s, last_t, last) = runs[0], runs[-1]
        lines.append(f"chain 1 {source} {sources[source]} + {first_s} {last_s + last} {target} {targets[target]} {strand} {first_t} {last_t + last} {index}")
        for (s, t, size), (next_s, next_t, _) in zip(runs, runs[1:]):
            lines.append(f"{size}\t{next_s - s - size}\t{next_t - t - size}")
        lines += [str(last), ""]
    path.write_text("\n".join(lines) + "\n")
    return path


@pytest.fixture
def chain_file(tmp_path: Path) -> Path:
    return write_chain(tmp_path / "made.over.chain")


def places() -> dict[tuple[str, int], set[tuple[str, int, str]]]:
    """Every 1-based source base a run covers → the distinct (contig, 1-based forward position, strand) it maps to."""
    found = defaultdict(set)
    for source, target, strand, runs in CHAINS:
        for s, t, size in runs:
            for i in range(size):
                forward = t + i if strand == "+" else TARGET_SIZES[target] - 1 - (t + i)
                found[(source, s + i + 1)].add((target, forward + 1, strand))
    return found


def every_base() -> pl.DataFrame:
    rows = [(contig, pos) for contig, size in SOURCE_SIZES.items() for pos in range(1, min(size, 1_000) + 1)]
    return pl.DataFrame(rows, schema={"chrom": pl.String, "pos": pl.Int64}, orient="row")


def spanned(contig: str, pos: int) -> bool:
    return any(source == contig and runs[0][0] < pos <= runs[-1][0] + runs[-1][2] for source, _, _, runs in CHAINS)


def test_every_base_lands_where_the_chain_sends_it_or_says_why_not(chain_file: Path) -> None:
    asked = every_base()
    result = lift_positions(asked, chain_file)
    expected = places()
    assert isinstance(result, LiftedPositions)
    assert result.positions.select(asked.columns).equals(asked)
    assert result.positions.schema == pl.Schema({**asked.schema, **POSITION_COLUMNS})
    for contig, pos, chrom, lift_pos, strand, check, reason in result.positions.iter_rows():
        targets = expected.get((contig, pos), set())
        if len(targets) == 1:
            assert {(chrom, lift_pos, strand)} == targets and reason is None and check == "not_run", (contig, pos)
            continue
        assert (chrom, lift_pos, strand, check) == (None,) * 4, (contig, pos)
        assert reason == ("multiple_targets" if targets else "chain_gap" if spanned(contig, pos) else "outside_chains"), (contig, pos)
    unlifted = result.positions["lift_reason"].drop_nulls().to_list()
    assert result.reasons == {reason: unlifted.count(reason) for reason in sorted(set(unlifted))}
    assert set(result.reasons) == {"multiple_targets", "chain_gap", "outside_chains"}


def test_pyliftover_reads_the_chain_alike(chain_file: Path) -> None:
    """The oracle lists a place once per block, so a mapping two chains repeat is one place given twice."""
    pyliftover = pytest.importorskip("pyliftover")
    lifter = pyliftover.LiftOver(str(chain_file))
    repeated = 0
    for contig, pos, chrom, lift_pos, strand, _, reason in lift_positions(every_base(), chain_file).positions.iter_rows():
        hits = [(name, zero + 1, sign) for name, zero, sign, _ in lifter.convert_coordinate(contig, pos - 1) or []]
        repeated += len(hits) > len(set(hits))
        if reason is None:
            assert set(hits) == {(chrom, lift_pos, strand)}, (contig, pos)
        else:
            assert (len(set(hits)) > 1) == (reason == "multiple_targets"), (contig, pos)
            assert bool(hits) == (reason == "multiple_targets"), (contig, pos)
    assert repeated == 30, "bases 621 to 650 of chr1, which two chains send to one place"


def test_a_block_s_first_and_last_base_and_the_bases_beside_them(chain_file: Path) -> None:
    asked = pl.DataFrame({"chrom": ["chr1"] * 8, "pos": [100, 101, 150, 151, 300, 301, 360, 361]})
    got = lift_positions(asked, chain_file).positions
    # On the minus strand the source's first base is the target's highest.
    assert got["lift_pos"].to_list() == [None, 151, 200, None, None, 900 - 100, 900 - 159, None]
    assert got["lift_strand"].to_list() == [None, "+", "+", None, None, "-", "-", None]
    assert got["lift_reason"].to_list() == ["outside_chains", None, None, "chain_gap", "outside_chains", None, None, "chain_gap"]


def test_a_minus_strand_position_is_counted_and_never_plain(chain_file: Path) -> None:
    result = lift_positions(pl.DataFrame({"chrom": ["1", "1"], "pos": [101, 301]}), chain_file)
    assert result.positions["lift_strand"].to_list() == ["+", "-"]
    assert any(w.startswith("1 position(s) lifted to the minus strand") for w in result.warnings)


def test_rows_the_chain_cannot_answer_for_each_have_their_own_reason(chain_file: Path) -> None:
    asked = pl.DataFrame({"chrom": ["chr1", None, "chr1", "chr1", "chr7", "chr1", "chr1"], "pos": [None, 5, 0, -3, 5, 1_001, 1_000]})
    result = lift_positions(asked, chain_file)
    assert result.positions["lift_reason"].to_list() == [
        "position_missing", "position_missing", "position_invalid", "position_invalid", "contig_not_in_chain", "past_contig_end", None,
    ]  # fmt: skip
    assert set(result.reasons) <= set(UNLIFTED_POSITION_REASONS)


def test_order_duplicates_and_the_caller_s_columns_are_kept(chain_file: Path) -> None:
    asked = pl.LazyFrame({"probe": ["c", "a", "b", "a2"], "contig": ["2", "1", "9", "1"], "at": [1, 110, 1, 110]}, schema_overrides={"at": pl.UInt32})
    got = lift_positions(asked, read_chain(chain_file), chrom="contig", pos="at").positions
    assert got.select("probe", "contig", "at").equals(asked.collect())
    assert got["lift_chrom"].to_list() == ["1", "1", None, "1"]
    assert got["lift_pos"].to_list() == [501, 160, None, 160]


def test_contigs_come_back_as_the_caller_spells_them(chain_file: Path) -> None:
    """(the caller's name, position) → the target's name. `chrM`, `M` and `MT` are one contig, and no
    spelling of it falls out; an accession is GRCh37's own sequence, so it is not given for the target."""
    cases = {
        ("chrM", 5): "chrM", ("M", 5): "M", ("MT", 5): "MT", ("chrMT", 5): "chrMT",
        ("1", 101): "1", ("chr1", 101): "chr1", ("Chr1", 101): "Chr1", ("CHR1", 301): "CHR2",
        ("1", 301): "2", ("chr2", 1): "chr1", ("2", 1): "1", ("1", 450): "X", ("chr1", 450): "chrX",
        ("NC_000001.10", 101): "1", ("1", 901): "chr9_fix", ("chr1", 901): "chr9_fix", ("chr6_alt", 11): "chr1",
    }  # fmt: skip
    asked = pl.DataFrame(list(cases), schema=["chrom", "pos"], orient="row")
    got = lift_positions(asked, chain_file).positions
    assert dict(zip(cases, got["lift_chrom"].to_list())) == cases
    assert got["chrom"].to_list() == asked["chrom"].to_list()


def test_the_result_says_nothing_checked_it(chain_file: Path) -> None:
    result = lift_positions(pl.DataFrame({"chrom": ["1", "1"], "pos": [101, 1]}), chain_file)
    assert result.positions["lift_check"].to_list() == ["not_run", None]
    assert result.warnings[0].startswith("1 position(s) lifted by the chain alone and checked against neither assembly")


def test_a_mitochondrion_that_is_not_rcrs_is_told(tmp_path: Path) -> None:
    """UCSC's hg19 chain starts from a chrM of 16,571 bases; GRCh37 calls are written on rCRS."""
    asked = pl.DataFrame({"chrom": ["MT", "1"], "pos": [5, 101]})
    assert any("rCRS" in w for w in lift_positions(asked, write_chain(tmp_path / "hg19.chain")).warnings)
    rcrs = write_chain(tmp_path / "rcrs.chain", sources={**SOURCE_SIZES, "chrM": 16_569})
    assert not any("rCRS" in w for w in lift_positions(asked, rcrs).warnings)
    assert not any("rCRS" in w for w in lift_positions(asked.tail(1), write_chain(tmp_path / "hg19.chain")).warnings)


def test_a_contig_given_two_sizes_lifts_nothing(tmp_path: Path) -> None:
    sources = {**SOURCE_SIZES, "MT": 16_569}
    path = write_chain(tmp_path / "two.chain", chains=[*CHAINS, ("MT", "chrM", "+", [(400, 400, 50)])], sources=sources)
    result = lift_positions(pl.DataFrame({"chrom": ["M", "1"], "pos": [5, 101]}), path)
    assert result.positions["lift_reason"].to_list() == ["chain_sizes_disagree", None]
    assert canonical_chrom("M") == canonical_chrom("chrM") == "MT"


def test_a_target_contig_given_two_sizes_lifts_nothing(tmp_path: Path) -> None:
    """`liftover` keeps a target contig only where the chain gives it one size (`_target_contigs`). On a minus
    strand the size places the base, so two chains that give `chr2` two sizes at one offset are one mapping
    read with either size (audit 21); and `X` beside `chrX` is one contig, given two sizes."""
    # CHAINS has chr1 -> chr2 `-` at (300, 100, 60) with chr2 of 900 bases; this repeats it with 950.
    resized = write_chain(tmp_path / "a.chain", chains=[("chr1", "chr2", "-", [(300, 100, 60)])], targets={**TARGET_SIZES, "chr2": 950})
    added = write_chain(tmp_path / "b.chain", chains=[*CHAINS, ("chr2", "X", "+", [(350, 20, 10)])], targets={**TARGET_SIZES, "X": 650})
    path = tmp_path / "two.chain"
    path.write_text(added.read_text() + resized.read_text())
    asked = pl.DataFrame({"chrom": ["chr1", "chr1", "chr2", "chr2"], "pos": [301, 101, 351, 151]})
    result = lift_positions(asked, path)
    assert result.positions["lift_reason"].to_list() == ["target_sizes_disagree", None, "target_sizes_disagree", "target_sizes_disagree"]
    assert result.positions.filter(pl.col("lift_reason").is_not_null()).select("lift_chrom", "lift_pos", "lift_strand", "lift_check").null_count().row(0) == (3, 3, 3, 3)
    assert result.reasons == {"target_sizes_disagree": 3} and set(result.reasons) <= set(UNLIFTED_POSITION_REASONS)


@pytest.mark.parametrize("schema", [{"chrom": pl.String, "pos": pl.Int64}, {"chrom": pl.Null, "pos": pl.Null}], ids=["typed", "null"])
def test_no_rows_give_no_rows(chain_file: Path, schema: dict) -> None:
    result = lift_positions(pl.DataFrame(schema=schema), chain_file)
    assert result.positions.schema == pl.Schema({**schema, **POSITION_COLUMNS}) and result.positions.is_empty()
    assert result.reasons == {} and result.warnings == ()


def test_an_empty_chain_covers_no_contig(tmp_path: Path) -> None:
    (tmp_path / "empty.chain").write_text("\n")
    assert lift_positions(pl.DataFrame({"chrom": ["1"], "pos": [5]}), tmp_path / "empty.chain").reasons == {"contig_not_in_chain": 1}


def test_a_frame_that_cannot_be_read_as_positions_is_refused(chain_file: Path) -> None:
    with pytest.raises(ValueError, match="no column pos"):
        lift_positions(pl.DataFrame({"chrom": ["1"]}), chain_file)
    with pytest.raises(ValueError, match="Float64"):
        lift_positions(pl.DataFrame({"chrom": ["1"], "pos": [1.5]}), chain_file)
    with pytest.raises(ValueError, match="already have column.*lift_pos"):
        lift_positions(pl.DataFrame({"chrom": ["1"], "pos": [1], "lift_pos": [2]}), chain_file)
