"""RM328: `just_vcf.conversions`, liftover whose positions come from pyliftover (the `conversions` extra).

Its test is agreement with the core's `liftover` and `lift_positions`, row by row and reason by reason, on
the synthetic assemblies and chains their own suites build (`test_liftover`, `test_liftover_bnd`,
`test_lift_positions`), and, opt-in, on UCSC's public chains (`JUST_VCF_TEST_CHAIN_DIR`). Where the two
differ by design (a span across a chain gap, the `blocks` frame, a chain giving a contig two sizes), the
test names the rows and says which way each goes, so a disagreement nobody chose fails it.
"""

import gzip
import random
import subprocess
import sys
from pathlib import Path

import polars as pl
import pytest

pytest.importorskip("pyliftover")

from just_vcf import Lifted, LiftedPositions, ReferenceStore, lift_positions, liftover, load, resolve_ref  # noqa: E402
from just_vcf.conversions import (  # noqa: E402
    CONVERSION_REASONS,
    PyliftoverChain,
    lift_positions_pyliftover,
    liftover_pyliftover,
    read_pyliftover_chain,
)
from just_vcf.liftover import UNLIFTED_REASONS  # noqa: E402
from just_vcf.schema import CALLS  # noqa: E402

import test_liftover as lift  # noqa: E402
import test_liftover_bnd as bnd  # noqa: E402
import test_lift_positions as bare  # noqa: E402
from test_liftover import setup  # noqa: E402,F401  (a fixture)

FATE = ["lift_reason", "lift_chrom", "lift_pos", "lift_strand", "lift_swapped"]
GAP_ONLY = {"split_across_chains", "gap_in_change", "gap_too_large"}
"""Reasons `liftover` gives only in its step 2b, which carries a span across a gap of one chain."""


def disagreements(shipped: Lifted, new: Lifted) -> dict[str, tuple[tuple, tuple]]:
    """Per row (its first ID, which names the case) where the two reports differ: (shipped's fate, the
    new one's). The parent rows must be the same rows in the same order in both."""
    a, b = shipped.report.collect(), new.report.collect()
    assert a.select(CALLS.names()).equals(b.select(CALLS.names()))
    return {
        ids[0]: (x, y)
        for ids, x, y in zip(a["ids"], a.select(FATE).iter_rows(), b.select(FATE).iter_rows(), strict=True)
        if x != y
    }


def assert_lifted_rows_agree(shipped: Lifted, new: Lifted, apart: set[str] = frozenset(), *, some: bool = True) -> None:
    """The lifted `calls` rows are the same rows, column by column, but for `facet_id` and the rows `apart`."""
    keep = ~pl.col("ids").list.first().is_in(list(apart))
    a = shipped.loaded.calls.drop("facet_id").filter(keep).collect()
    b = new.loaded.calls.drop("facet_id").filter(keep).collect()
    assert a.equals(b)
    assert a.height > 0 or not some


def both(resolved, chain: Path, store: ReferenceStore) -> tuple[Lifted, Lifted]:
    return liftover(resolved, chain, store), liftover_pyliftover(resolved, chain, store)


def test_the_core_imports_without_pyliftover_and_the_extra_names_itself() -> None:
    script = (
        "import sys\n"
        "sys.modules['pyliftover'] = None\n"  # an import of it now raises ImportError, as if not installed
        "import just_vcf\n"
        "assert 'just_vcf.conversions' not in sys.modules\n"
        "try:\n"
        "    import just_vcf.conversions\n"
        "except ImportError as error:\n"
        "    print(error)\n"
        "else:\n"
        "    raise SystemExit('just_vcf.conversions imported without pyliftover')\n"
    )
    done = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, check=False)
    assert done.returncode == 0, done.stderr
    assert "pip install 'just-vcf[conversions]'" in done.stdout


def test_every_case_lifts_alike(tmp_path: Path, setup) -> None:
    store, _, _, chain = setup
    resolved, shipped = lift.lifted_from_cases(tmp_path, store, chain)
    new = liftover_pyliftover(resolved, chain, store)
    assert disagreements(shipped, new) == {}
    assert new.reasons == shipped.reasons
    assert set(new.reasons) == {reason for reason in lift.EXPECTED_REASON.values() if reason}
    assert_lifted_rows_agree(shipped, new)


def test_the_derived_facet_is_its_own_and_says_where_its_positions_came_from(tmp_path: Path, setup) -> None:
    store, _, target, chain = setup
    resolved, shipped = lift.lifted_from_cases(tmp_path, store, chain)
    new = liftover_pyliftover(resolved, read_pyliftover_chain(chain), store)
    ours, theirs = new.loaded.facets.collect().row(0, named=True), shipped.loaded.facets.collect().row(0, named=True)
    assert ours["facet_id"] != theirs["facet_id"]
    assert {name: value for name, value in ours.items() if name != "facet_id"} == {name: value for name, value in theirs.items() if name != "facet_id"}
    assert ours["ref_seqcol_digest"] == target
    link = new.loaded.links.collect().filter(pl.col("to_facet_id") == ours["facet_id"]).row(0, named=True)
    assert (link["provenance"]["step"], link["from_facet_id"]) == ("liftover_pyliftover", theirs["derived_from"])
    assert "positions from pyliftover" in new.loaded.warnings[len(resolved.warnings)]
    # Run again: the spill is found under its own key, never the core's.
    again = liftover_pyliftover(resolved, chain, store)
    assert again.loaded.facets.collect()["facet_id"].item() == ours["facet_id"]
    assert disagreements(shipped, again) == {}


def test_symbolic_svs_and_segments_lift_alike_by_both_ends(tmp_path: Path, setup) -> None:
    store, _, _, chain = setup
    resolved, shipped = lift.sv_lifted(tmp_path, store, chain)
    new = liftover_pyliftover(resolved, chain, store)
    assert disagreements(shipped, new) == {}
    assert_lifted_rows_agree(shipped, new)


@pytest.mark.parametrize("direction", ["forward", "back"])
def test_breakends_and_their_mates_lift_alike(tmp_path: Path, direction: str) -> None:
    store = ReferenceStore.open(tmp_path / "store")
    source = store.add_fasta(bnd.write_fasta(tmp_path / "source.fa", bnd.SOURCE), assembly_label="GRCh37")
    target = store.add_fasta(bnd.write_fasta(tmp_path / "target.fa", bnd.TARGET), assembly_label="GRCh38")
    chain = tmp_path / f"{direction}.chain"
    if direction == "forward":
        chain.write_text(bnd.chain_text())
        resolved, shipped = bnd.lift_cases(tmp_path, store, source, chain)
    else:
        # Lift forward first, then back through the inverse chain, as the round trip in test_liftover_bnd does.
        forward = tmp_path / "forward.chain"
        forward.write_text(bnd.chain_text())
        resolved = liftover(bnd.lift_cases(tmp_path, store, source, forward)[0], forward, store).loaded
        chain.write_text(bnd.chain_text(inverse=True))
        shipped = liftover(resolved, chain, store, target=source)
    new = liftover_pyliftover(resolved, chain, store, target=target if direction == "forward" else source)
    assert disagreements(shipped, new) == {}
    assert_lifted_rows_agree(shipped, new)
    assert new.loaded.facets.collect()["contig_map"].to_list() == shipped.loaded.facets.collect()["contig_map"].to_list()


EXPECTED_ACROSS_GAP = {
    "anchor", "swap", "mismatch", "insert", "roll", "dt_change", "dt_flank", "both", "too_large", "under",
    "other_chain", "strand_switch", "minus_anchor", "minus_mnv",
}  # fmt: skip
"""The gap cases (`test_liftover.GAP_CASES`) whose REF span has both ends in blocks and crosses a gap or
block edge between them: `liftover` judges them by its step 2b, which reads the chain's blocks."""


def test_a_span_across_a_chain_gap_stays_behind_where_liftover_carries_it_across(tmp_path: Path, setup) -> None:
    store, _, _, chain = setup
    resolved, shipped = lift.gap_lifted(tmp_path, store, chain)
    new = liftover_pyliftover(resolved, chain, store)
    differ = disagreements(shipped, new)
    assert set(differ) == EXPECTED_ACROSS_GAP
    for case, (theirs, ours) in differ.items():
        assert ours == ("across_chain_gap", None, None, None, None), case
        assert theirs[0] in GAP_ONLY | {None, "ref_mismatch_after_lift"}, case
        assert theirs[0] == lift.GAP_CASES[case][1], case
    # Every case 2b decides is among them, and the rest (one block, an end off a block, two targets) agree.
    assert {case for case, (_, reason) in lift.GAP_CASES.items() if reason in GAP_ONLY} <= set(differ)
    assert new.reasons["across_chain_gap"] == len(EXPECTED_ACROSS_GAP)
    assert set(new.reasons) <= UNLIFTED_REASONS | set(CONVERSION_REASONS)
    assert any("[across_chain_gap]" in warning for warning in new.loaded.warnings)
    assert_lifted_rows_agree(shipped, new, apart=EXPECTED_ACROSS_GAP)


def test_blocks_stay_behind_where_liftover_cuts_them_at_the_chain(tmp_path: Path, setup) -> None:
    store, _, _, chain = setup
    resolved, shipped = lift.gvcf_lifted(tmp_path, store, chain)
    new = liftover_pyliftover(resolved, chain, store)
    assert disagreements(shipped, new) == {}
    assert_lifted_rows_agree(shipped, new, some=False)  # its one call's `<NON_REF>` is no allele the lift reads
    assert new.loaded.blocks.collect().is_empty() and not shipped.loaded.blocks.collect().is_empty()
    source = resolved.blocks.collect().with_columns((pl.col("end_pos").cast(pl.Int64) - pl.col("pos").cast(pl.Int64) + 1).alias("bases"))
    on_contig_1 = int(source.filter(pl.col("chrom") == "1")["bases"].sum())
    # Contig 2 has no chain: both say so alike. Every base of contig 1's blocks is held back here.
    assert new.block_reasons == {"blocks_not_lifted": on_contig_1, "contig_not_in_chain": shipped.block_reasons["contig_not_in_chain"]}
    assert any("[blocks_not_lifted]" in warning for warning in new.loaded.warnings)


def test_a_chain_read_by_magic_bytes_and_without_its_bom_lifts_alike(tmp_path: Path, setup) -> None:
    """pyliftover alone goes by a `.gz` name and skips a first chain led by a BOM; the file is opened here."""
    store, _, _, _ = setup
    named_plain = tmp_path / "gzipped_but_named.chain"
    named_plain.write_bytes(gzip.compress(b"\xef\xbb\xbf" + lift.chain_text().encode()))
    resolved, shipped = lift.lifted_from_cases(tmp_path, store, named_plain)
    new = liftover_pyliftover(resolved, named_plain, store)
    assert disagreements(shipped, new) == {}
    assert read_pyliftover_chain(named_plain).chain.sha256 == shipped.loaded.facets.collect()["derivation_inputs"].item()[0]["sha256"]


def assert_positions_agree(shipped: LiftedPositions, new: LiftedPositions) -> None:
    assert new.positions.equals(shipped.positions)
    assert new.reasons == shipped.reasons
    assert new.warnings == shipped.warnings


def test_every_base_lifts_as_lift_positions_lifts_it(tmp_path: Path) -> None:
    chain = bare.write_chain(tmp_path / "made.over.chain")
    asked = bare.every_base()
    shipped, new = lift_positions(asked, chain), lift_positions_pyliftover(asked, chain)
    assert_positions_agree(shipped, new)
    assert set(new.reasons) == {"multiple_targets", "chain_gap", "outside_chains"}


def test_positions_the_chain_cannot_answer_for_and_spellings_agree(tmp_path: Path) -> None:
    chain = read_pyliftover_chain(bare.write_chain(tmp_path / "made.over.chain"))
    assert isinstance(chain, PyliftoverChain)
    asked = pl.DataFrame(
        {
            "chrom": ["chr1", None, "chr1", "chr1", "chr7", "chr1", "chr1", "chrM", "M", "MT", "Chr1", "CHR1", "NC_000001.10", "chr6_alt", "2"],
            "pos": [None, 5, 0, -3, 5, 1_001, 1_000, 5, 5, 5, 101, 301, 101, 11, 1],
        }
    )
    assert_positions_agree(lift_positions(asked, tmp_path / "made.over.chain"), lift_positions_pyliftover(asked, chain))
    empty = pl.DataFrame(schema={"chrom": pl.String, "pos": pl.Int64})
    assert_positions_agree(lift_positions(empty, tmp_path / "made.over.chain"), lift_positions_pyliftover(empty, chain))


def test_a_contig_two_spellings_give_two_sizes_lifts_alike(tmp_path: Path) -> None:
    """`MT` beside `chrM`, and `X` beside `chrX`, are two names to pyliftover, which reads them; the sizes
    are compared by canonical name here, as the core does, so their rows stay behind alike."""
    sources = {**bare.SOURCE_SIZES, "MT": 16_569}
    path = bare.write_chain(tmp_path / "two.chain", chains=[*bare.CHAINS, ("MT", "chrM", "+", [(400, 400, 50)])], sources=sources)
    added = bare.write_chain(tmp_path / "x.chain", chains=[*bare.CHAINS, ("chr2", "X", "+", [(350, 20, 10)])], targets={**bare.TARGET_SIZES, "X": 650})
    asked = pl.DataFrame({"chrom": ["M", "1", "chr2", "chr2", "chr1"], "pos": [5, 101, 351, 151, 450]})
    for chain in (path, added):
        assert_positions_agree(lift_positions(asked, chain), lift_positions_pyliftover(asked, chain))
    assert "target_sizes_disagree" in lift_positions_pyliftover(asked, added).reasons
    assert "chain_sizes_disagree" in lift_positions_pyliftover(asked, path).reasons


def test_a_chain_giving_one_contig_name_two_sizes_is_refused_where_lift_positions_leaves_its_rows_behind(tmp_path: Path) -> None:
    """A disagreement, recorded: pyliftover refuses such a file whole; the core reads it and leaves behind
    the rows on that contig (`target_sizes_disagree`), lifting the rest."""
    resized = bare.write_chain(tmp_path / "a.chain", chains=[("chr1", "chr2", "-", [(300, 100, 60)])], targets={**bare.TARGET_SIZES, "chr2": 950})
    path = tmp_path / "two.chain"
    path.write_text(bare.write_chain(tmp_path / "b.chain").read_text() + resized.read_text())
    asked = pl.DataFrame({"chrom": ["chr1", "chr1"], "pos": [301, 101]})
    assert lift_positions(asked, path).positions["lift_reason"].to_list() == ["target_sizes_disagree", None]
    with pytest.raises(Exception, match="inconsistent specification of target chromosome size for chr2"):
        lift_positions_pyliftover(asked, path)


# Opt-in: UCSC's public chains (`JUST_VCF_TEST_CHAIN_DIR`), bare positions only, so no reference is read.
PUBLIC_CHAINS = ["hg19ToHg38.over.chain.gz", "hg38ToHg19.over.chain.gz", "hg38ToHs1.over.chain.gz", "hs1ToHg38.over.chain.gz"]
SIZES = {"chr1": 248_956_422, "chr2": 242_193_529, "chr7": 159_345_973, "chrX": 156_040_895, "chr19": 58_617_616}
"""GRCh38's sizes of a few contigs; every source here is at least as long on the contigs drawn, bar a few bases."""


@pytest.mark.parametrize("name", PUBLIC_CHAINS)
def test_public_chains_lift_random_positions_alike(test_chain_dir: Path, name: str) -> None:
    path = test_chain_dir / name
    if not path.is_file():
        pytest.skip(f"{path} is absent")
    draw = random.Random(328)
    contigs = sorted(SIZES)
    rows = [(contig, draw.randint(1, SIZES[contig] - 5_000_000)) for contig in (draw.choice(contigs) for _ in range(20_000))]
    asked = pl.DataFrame(rows, schema={"chrom": pl.String, "pos": pl.Int64}, orient="row")
    shipped, new = lift_positions(asked, path), lift_positions_pyliftover(asked, path)
    assert_positions_agree(shipped, new)
    assert new.positions["lift_reason"].null_count() > 0


# Opt-in: a store holding GRCh37 and GRCh38 (`JUST_VCF_TEST_REFERENCE_DIR`) and UCSC's hg19ToHg38 chain. The
# rows are synthetic, drawn at seeded positions on the real GRCh37 autosomes with REF read from the store; no
# genome is read.
ACROSS_GAP_SHIPPED = GAP_ONLY | {None, "ref_mismatch_after_lift", "indel_minus_strand", "target_contig_unmatched"}
"""What `liftover`'s step 2b may answer for a span `liftover_pyliftover` leaves behind as `across_chain_gap`."""


def test_synthetic_rows_on_grch37_lift_alike_through_hg19_to_hg38(test_reference_dir: Path, test_chain_dir: Path, tmp_path: Path) -> None:
    chain = test_chain_dir / "hg19ToHg38.over.chain.gz"
    if not chain.is_file():
        pytest.skip(f"{chain} is absent")
    store = ReferenceStore.open(test_reference_dir)
    by_label = {store.assembly_label(digest): digest for digest in store.collections()}
    if not {"GRCh37", "GRCh38"} <= set(by_label):
        pytest.skip(f"{test_reference_dir} holds no GRCh37 and GRCh38 collections")
    source = by_label["GRCh37"]
    contigs = {chrom: found[0] for chrom, found in store.contigs_by_chrom(source).items() if len(found) == 1}
    draw = random.Random(3280)
    wanted: list[tuple[str, int, int, str]] = []  # contig, 1-based POS, REF length, kind
    for chrom in [str(n) for n in range(1, 23)]:
        for kind, n in (("snv", 200), ("deletion", 60), ("insertion", 40), ("sv", 20)):
            for _ in range(n):
                wanted.append((chrom, draw.randrange(1_000_000, contigs[chrom].length - 1_000_000), draw.randrange(2, 30) if kind == "deletion" else 1, kind))
    wanted.sort(key=lambda one: (int(one[0]), one[1]))
    lines = [
        "##fileformat=VCFv4.2",
        *[f"##contig=<ID={chrom},length={contigs[chrom].length}>" for chrom in [str(n) for n in range(1, 23)]],
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTHETIC",
    ]
    for index, (chrom, pos, length, kind) in enumerate(wanted):
        ref = store.fetch(contigs[chrom], [(pos - 1, pos - 1 + length)])[0].upper()
        alt, info = {
            "snv": (next(b for b in "ACGT" if b != ref[0]), "."),
            "deletion": (ref[0], "."),
            "insertion": (ref + "".join(draw.choice("ACGT") for _ in range(draw.randrange(1, 12))), "."),
            "sv": ("<DEL>", f"SVTYPE=DEL;END={pos + draw.randrange(100, 50_000)}"),
        }[kind]
        lines.append(f"{chrom}\t{pos}\tr{index}\t{ref}\t{alt}\t50\tPASS\t{info}\tGT\t0/1")
    vcf = tmp_path / "synthetic.vcf"
    vcf.write_text("\n".join(lines) + "\n")
    resolved = resolve_ref(load(vcf), store, collection=source)
    target = by_label["GRCh38"]
    shipped = liftover(resolved, chain, store, target=target)
    new = liftover_pyliftover(resolved, chain, store, target=target)
    differ = disagreements(shipped, new)
    for case, (theirs, ours) in differ.items():
        assert ours == ("across_chain_gap", None, None, None, None) and theirs[0] in ACROSS_GAP_SHIPPED, (case, theirs, ours)
    assert new.reasons.get("across_chain_gap", 0) == len(differ)
    assert_lifted_rows_agree(shipped, new, apart=set(differ))
