"""RM328, RM350: the core's `liftover` and `lift_positions` against pyliftover's reading of the same chain.

The second reading is `pyliftover_oracle`, a test helper (D8: it was `just_vcf.conversions`, never released);
pyliftover comes with the `dev` group, so this module runs wherever the suite runs and never skips for want of it.
Its test is agreement with the core's `liftover` and `lift_positions`, row by row and reason by reason, on
the synthetic assemblies and chains their own suites build (`test_liftover`, `test_liftover_bnd`,
`test_liftover_repeats`, `test_lift_positions`), and, opt-in, on UCSC's public chains (`JUST_VCF_TEST_CHAIN_DIR`).
The chain's blocks, which steps 2b and 2c and the cutting of `blocks` read, are pyliftover's own reading of
the file (RM336); that they equal `read_chain`'s is tested here too, two parsers of one file. Where the two
lifts differ by design (a chain giving a contig two sizes, which pyliftover refuses), the test names the rows
and says which way each goes, so a disagreement nobody chose fails it.
"""

import gzip
import random
from pathlib import Path

import polars as pl
import pytest

from just_vcf import Lifted, LiftedPositions, ReferenceStore, lift_positions, liftover, load, resolve_ref
from just_vcf.liftover import UNLIFTED_REASONS, read_chain
from just_vcf.schema import CALLS

import test_liftover as lift
import test_liftover_bnd as bnd
import test_liftover_gap_base as gap
import test_liftover_repeats as rep
import test_lift_positions as bare
from pyliftover_oracle import PyliftoverChain, lift_positions_pyliftover, liftover_pyliftover, read_pyliftover_chain
from test_liftover import setup  # noqa: F401  (a fixture)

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


def test_rows_across_a_chain_gap_lift_alike(tmp_path: Path, setup) -> None:
    """Every gap case of the core's suite, step 2b's reasons among them, lifts as `liftover` lifts it: the chain's
    blocks come from pyliftover's reading of the file, so its gaps are read."""
    store, _, _, chain = setup
    resolved, shipped = lift.gap_lifted(tmp_path, store, chain)
    new = liftover_pyliftover(resolved, chain, store)
    assert disagreements(shipped, new) == {}
    assert new.reasons == shipped.reasons
    assert set(new.reasons) <= UNLIFTED_REASONS
    # Step 2b ran: it lifted some rows across a gap and gave each of its own reasons to others.
    assert GAP_ONLY <= set(new.reasons)
    report = new.report.collect()
    across = {case for case, (_, reason) in lift.GAP_CASES.items() if reason is None and case != "inside"}
    assert across and report.filter(pl.col("ids").list.first().is_in(list(across)))["lift_reason"].null_count() == len(across)
    assert_lifted_rows_agree(shipped, new)


def test_blocks_are_cut_at_the_chain_as_liftover_cuts_them(tmp_path: Path, setup) -> None:
    store, _, _, chain = setup
    resolved, shipped = lift.gvcf_lifted(tmp_path, store, chain)
    new = liftover_pyliftover(resolved, chain, store)
    assert disagreements(shipped, new) == {}
    assert_lifted_rows_agree(shipped, new, some=False)  # its one call's `<NON_REF>` is no allele the lift reads
    ours, theirs = (lifted.loaded.blocks.drop("facet_id").collect() for lifted in (new, shipped))
    assert theirs.height > 0
    assert ours.equals(theirs)
    assert new.block_reasons == shipped.block_reasons
    assert {"no_chain_block", "contig_not_in_chain"} <= set(new.block_reasons)


def test_pyliftover_reads_the_blocks_read_chain_reads(tmp_path: Path) -> None:
    """Two parsers of one file: pyliftover's chains, as `read_pyliftover_chain` frames them, are `read_chain`'s
    blocks row for row, on every synthetic chain the agreement tests lift through."""
    (tmp_path / "lift.chain").write_text(lift.chain_text())
    (tmp_path / "bnd.chain").write_text(bnd.chain_text())
    (tmp_path / "bnd_back.chain").write_text(bnd.chain_text(inverse=True))
    (tmp_path / "repeat.chain").write_text(rep.gap_chain(len(rep.SHORT), len(rep.LONG), rep.RUN0 + 2, 0, 1, True))
    bare.write_chain(tmp_path / "bare.chain")
    for path in sorted(tmp_path.glob("*.chain")):
        ours, theirs = read_pyliftover_chain(path).chain, read_chain(path)
        assert ours.blocks.height > 0, path.name
        assert ours.blocks.equals(theirs.blocks), path.name
        assert (ours.source_sizes, ours.target_sizes) == (theirs.source_sizes, theirs.target_sizes), path.name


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
    read = read_pyliftover_chain(path)
    shipped, new = lift_positions(asked, path), lift_positions_pyliftover(asked, read)
    assert_positions_agree(shipped, new)
    assert new.positions["lift_reason"].null_count() > 0
    assert read.chain.blocks.equals(read_chain(path).blocks)


# Opt-in: a store holding GRCh37 and GRCh38 (`JUST_VCF_TEST_REFERENCE_DIR`; the autosomes it holds once, so a
# store of a few contigs serves) and UCSC's hg19ToHg38 chain. The rows are synthetic, drawn at seeded positions on
# the real GRCh37 autosomes with REF read from the store; no genome is read. Besides rows anywhere, indels at the
# chain's own gaps (step 2b and 2c) and a gVCF's blocks (cut at the chain and at each base the assemblies differ).
def _grch37_store(test_reference_dir: Path, test_chain_dir: Path) -> tuple[Path, ReferenceStore, str, str, dict]:
    chain = test_chain_dir / "hg19ToHg38.over.chain.gz"
    if not chain.is_file():
        pytest.skip(f"{chain} is absent")
    store = ReferenceStore.open(test_reference_dir)
    by_label = {store.assembly_label(digest): digest for digest in store.collections()}
    if not {"GRCh37", "GRCh38"} <= set(by_label):
        pytest.skip(f"{test_reference_dir} holds no GRCh37 and GRCh38 collections")
    held = {chrom: found[0] for chrom, found in store.contigs_by_chrom(by_label["GRCh37"]).items() if len(found) == 1}
    contigs = {chrom: held[chrom] for chrom in [str(n) for n in range(1, 23)] if chrom in held}
    if not contigs:
        pytest.skip(f"{test_reference_dir} holds no GRCh37 autosome")
    return chain, store, by_label["GRCh37"], by_label["GRCh38"], contigs


def _vcf_lines(contigs: dict, sample: str, gvcf: bool = False) -> list[str]:
    return [
        "##fileformat=VCFv4.2",
        *[f"##contig=<ID={chrom},length={contig.length}>" for chrom, contig in contigs.items()],
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">',
        *(['##ALT=<ID=NON_REF,Description="Any other allele">', '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">'] if gvcf else []),
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}",
    ]


def test_synthetic_rows_on_grch37_lift_alike_through_hg19_to_hg38(test_reference_dir: Path, test_chain_dir: Path, tmp_path: Path) -> None:
    chain, store, source, target, contigs = _grch37_store(test_reference_dir, test_chain_dir)
    blocks = read_chain(chain).blocks
    draw = random.Random(3280)
    wanted: list[tuple[str, int, int, str]] = []  # contig, 1-based POS, REF length, kind
    for chrom in contigs:
        for kind, n in (("snv", 200), ("deletion", 60), ("insertion", 40), ("sv", 20)):
            for _ in range(n):
                wanted.append((chrom, draw.randrange(1_000_000, contigs[chrom].length - 1_000_000), draw.randrange(2, 30) if kind == "deletion" else 1, kind))
        # At gaps of one chain: the last base of a block before a gap, an insertion of its own base there (a
        # repeat the gap may sit in, step 2c) and a deletion running from it into the gap (step 2b).
        ends = blocks.filter((pl.col("t_chrom") == chrom) & (pl.col("t_end") == pl.col("t_end").max().over("chain")).not_())["t_end"].to_list()
        for at in sorted(draw.sample(ends, min(len(ends), 60))):
            wanted.append((chrom, at, 1, "gap_insertion"))
            wanted.append((chrom, at, draw.randrange(2, 6), "gap_deletion"))
    wanted.sort(key=lambda one: (int(one[0]), one[1], one[3]))
    lines = _vcf_lines(contigs, "SYNTHETIC")
    for index, (chrom, pos, length, kind) in enumerate(wanted):
        ref = store.fetch(contigs[chrom], [(pos - 1, pos - 1 + length)])[0].upper()
        if "N" in ref:
            continue
        alt, info = {
            "snv": (next(b for b in "ACGT" if b != ref[0]), "."),
            "deletion": (ref[0], "."),
            "gap_deletion": (ref[0], "."),
            "insertion": (ref + "".join(draw.choice("ACGT") for _ in range(draw.randrange(1, 12))), "."),
            "gap_insertion": (ref + ref, "."),
            "sv": ("<DEL>", f"SVTYPE=DEL;END={pos + draw.randrange(100, 50_000)}"),
        }[kind]
        lines.append(f"{chrom}\t{pos}\tr{index}\t{ref}\t{alt}\t50\tPASS\t{info}\tGT\t{draw.choice(['0/1', '1/1'])}")
    vcf = tmp_path / "synthetic.vcf"
    vcf.write_text("\n".join(lines) + "\n")
    resolved = resolve_ref(load(vcf), store, collection=source)
    shipped = liftover(resolved, chain, store, target=target)
    new = liftover_pyliftover(resolved, chain, store, target=target)
    assert disagreements(shipped, new) == {}
    assert new.reasons == shipped.reasons
    assert_lifted_rows_agree(shipped, new)
    # Steps 2b and 2c ran on real gaps: rows crossed a gap, and some repeat row was judged by its haplotypes.
    assert any("crossed a gap of one chain" in warning for warning in new.loaded.warnings)
    assert any("repeat" in warning for warning in new.loaded.warnings)


def test_synthetic_blocks_on_grch37_lift_alike_through_hg19_to_hg38(test_reference_dir: Path, test_chain_dir: Path, tmp_path: Path) -> None:
    chain, store, source, target, contigs = _grch37_store(test_reference_dir, test_chain_dir)
    draw = random.Random(336)
    lines = _vcf_lines(contigs, "SYNTHETIC", gvcf=True)
    for chrom, contig in contigs.items():
        at = 1_000_000
        while at < contig.length - 1_000_000 and len(lines) < 400 * len(contigs):
            end = at + draw.randrange(100, 20_000)
            ref = store.fetch(contig, [(at - 1, at)])[0].upper()
            if ref != "N":
                gt = "0/0:30" if draw.random() < 0.9 else "./.:."
                lines.append(f"{chrom}\t{at}\tb{len(lines)}\t{ref}\t<NON_REF>\t.\t.\tEND={end}\tGT:GQ\t{gt}")
            at = end + draw.randrange(1, 100_000)
    vcf = tmp_path / "synthetic.g.vcf"
    vcf.write_text("\n".join(lines) + "\n")
    resolved = resolve_ref(load(vcf), store, collection=source)
    shipped = liftover(resolved, chain, store, target=target)
    new = liftover_pyliftover(resolved, chain, store, target=target)
    assert shipped.loaded.blocks.collect().height > 0
    # Alike but at one-base gaps' bases, which `liftover` alone reads as aligned (RM351).
    gap.assert_gap_bases_are_the_cores_alone(resolved, shipped, new, chain)
    # The chain's gaps cut some block, and some base the assemblies differ at left a `ref` block as the variant the
    # block implies there (RM355): the same rows from both lifts, but at one-base gaps' bases, `liftover`'s alone.
    assert "no_chain_block" in new.block_reasons
    derived = [
        lifted.loaded.calls.filter(pl.col("evidence_basis") == "ref_block").select("chrom", "pos", "ref", "alts", "gt").collect().sort("chrom", "pos")
        for lifted in (shipped, new)
    ]
    assert derived[1].height > 0 and derived[1].join(derived[0], on=["chrom", "pos", "ref", "alts", "gt"], how="anti").is_empty()
    pieces = shipped.loaded.blocks.collect().height
    print(f"\nRM355 oracle blocks: {resolved.blocks.collect().height} blocks cut into {pieces} pieces, {derived[0].height} derived rows "
          f"({derived[1].height} by pyliftover's placement), left behind {dict(shipped.block_reasons)}")  # fmt: skip


# RM335: two faults the pm found in the core's liftover, which the new lift shared (or, for blocks, did not
# reach). Each test states the right outcome. 0.2.1 fixed both in `liftover`, from the chain's gaps and blocks;
# `liftover_pyliftover` reads both from pyliftover's blocks since RM336.
LIFTS = {"liftover": liftover, "liftover_pyliftover": liftover_pyliftover}
RM335_LIFTS = sorted(LIFTS)


def lift_one_contig(tmp_path: Path, lifter, source_seq: str, target_seq: str, chain: str, header: list[str], records: list[str]) -> Lifted:
    store = ReferenceStore.open(tmp_path / "store")
    source = store.add_fasta(lift.write_fasta(tmp_path / "s.fa", {"1": source_seq}), assembly_label="GRCh37")
    target = store.add_fasta(lift.write_fasta(tmp_path / "t.fa", {"1": target_seq}), assembly_label="GRCh38")
    path = tmp_path / "one.chain"
    path.write_text(chain)
    vcf = tmp_path / "one.vcf"
    kept = [line for line in header if not line.startswith("##contig")]
    vcf.write_text("\n".join([kept[0], f"##contig=<ID=1,length={len(source_seq)}>", *kept[1:], *records]) + "\n")
    return lifter(resolve_ref(load(vcf), store, collection=source), path, store, target=target)


@pytest.mark.parametrize("name", RM335_LIFTS)
def test_an_insertion_the_target_already_holds_is_not_lifted_as_one_more_base(tmp_path: Path, name: str) -> None:
    """The source's run of four Ts is five on the target (the chain's one-base target gap after it). A person
    G>GT 1/1 has five Ts on both copies, the target's own sequence: lifted unswapped as G>GT 1/1 it spells
    six. Right: each called haplotype, put on the target, is the target's sequence there (the target's
    spelling), or the row stays behind with a counted reason."""
    left, right = "ACGATCCAGA" * 5, "CAGGACCATG" * 5
    source_seq, target_seq = left + "G" + "TTTT" + right, left + "G" + "TTTTT" + right
    chain = f"chain 100 1 {len(source_seq)} + 0 {len(source_seq)} 1 {len(target_seq)} + 0 {len(target_seq)} 1\n{len(left) + 5} 0 1\n{len(right)}\n\n"
    record = f"1\t{len(left) + 1}\tins\tG\tGT\t50\tPASS\t.\tGT\t1/1"
    lifted = lift_one_contig(tmp_path, LIFTS[name], source_seq, target_seq, chain, lift.SV_HEADER, [record])
    report = lifted.report.collect().row(0, named=True)
    if report["lift_reason"] is not None:
        assert report["lift_reason"] in lifted.reasons
        return
    call = lifted.loaded.calls.collect().row(0, named=True)
    start, alleles = call["pos"] - 1, [call["ref"], *call["alts"]]
    for index in call["gt"]:
        haplotype = target_seq[:start] + alleles[index] + target_seq[start + len(call["ref"]) :]
        assert haplotype == target_seq, (alleles, call["gt"])


@pytest.mark.parametrize("name", RM335_LIFTS)
def test_a_lifted_reference_block_leaves_out_a_base_the_assemblies_differ_at(tmp_path: Path, name: str) -> None:
    """Source and target differ at one base inside a reference block: the person's base there is the source's,
    so on the target it is not reference. Right: that base is in no lifted block, and the block's other bases
    are."""
    source_seq = "ACGATCCAGA" * 10
    differ = 40  # 0-based
    target_seq = source_seq[:differ] + next(b for b in "ACGT" if b != source_seq[differ]) + source_seq[differ + 1 :]
    chain = f"chain 100 1 {len(source_seq)} + 0 {len(source_seq)} 1 {len(target_seq)} + 0 {len(target_seq)} 1\n{len(source_seq)}\n\n"
    first, last = 21, 60  # 1-based, the block's span
    record = f"1\t{first}\tblock\t{source_seq[first - 1]}\t<NON_REF>\t.\t.\tEND={last}\tGT:GQ:MIN_DP:PL\t0/0:30:12:0,30,450"
    lifted = lift_one_contig(tmp_path, LIFTS[name], source_seq, target_seq, chain, lift.GVCF_HEADER, [record])
    covered = {pos for _, pos0, end in lifted.loaded.blocks.collect().select("chrom", "pos", "end_pos").iter_rows() for pos in range(pos0, end + 1)}
    assert differ + 1 not in covered
    assert covered == set(range(first, last + 1)) - {differ + 1}


# RM336: the core's own suite for step 2c and the cut of `ref` blocks (`test_liftover_repeats`), run again with
# `liftover_pyliftover` as the lift. Each of its tests states the right outcome from the person's haplotypes, not
# from either lift's output.
REPEAT_TESTS = [
    *[(rep.test_an_insertion_in_a_run_the_target_has_longer_spells_the_persons_run, {"where": w, "gt": g, "minus": m}) for w in rep.GAP_AT for g in ("1/1", "0/1") for m in (False, True)],
    *[(rep.test_a_deletion_in_a_run_the_target_has_shorter_spells_the_persons_run, {"where": w, "minus": m}) for w in rep.GAP_AT for m in (False, True)],
    *[(rep.test_an_allele_the_target_matches_by_no_haplotype_takes_the_targets_run_as_ref, {"where": w, "minus": m}) for w in rep.GAP_AT for m in (False, True)],
    *[(rep.test_a_target_run_holding_an_n_is_no_allele_to_add, {"where": w}) for w in rep.GAP_AT],
    (rep.test_indels_away_from_the_runs_difference_lift_as_before, {}),
    (rep.test_a_lifted_repeat_row_normalizes_to_the_targets_spelling, {}),
    *[(rep.test_indels_in_a_chain_nested_in_another_chains_gap_lift_as_before, {"outer": o}) for o in ("two_sided", "large")],
    *[(rep.test_a_reference_block_leaves_the_base_the_assemblies_differ_at, {"minus": m}) for m in (False, True)],
]


@pytest.mark.parametrize(("case", "arguments"), REPEAT_TESTS, ids=[f"{case.__name__.removeprefix('test_')}{list(arguments.values())}" for case, arguments in REPEAT_TESTS])
def test_the_core_repeat_suite_passes_with_pyliftover_positions(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, case, arguments: dict) -> None:
    monkeypatch.setattr(rep, "liftover", liftover_pyliftover)
    case(tmp_path, **arguments)


def test_a_base_in_a_one_base_gap_is_liftovers_alone(tmp_path: Path) -> None:
    """RM351: `liftover` reads a single-base row, and a block's base, in a one-base gap of one chain as aligned;
    pyliftover gives that base no target, so `liftover_pyliftover` leaves them `no_chain_block`. Every other row
    and block piece lifts alike."""
    shipped, new = gap.lift_with(tmp_path / "core"), gap.lift_with(tmp_path / "pyliftover", liftover_pyliftover)
    apart = disagreements(shipped, new)
    assert set(apart) == {*gap.GAP_BASE_ROWS, "doubly"}
    assert {theirs[0] for _, theirs in apart.values()} == {"no_chain_block"}
    assert apart["doubly"][0][0] == "multiple_targets"
    assert_lifted_rows_agree(shipped, new, gap.GAP_BASE_ROWS)
    ours, theirs = (set(lifted.loaded.blocks.select("chrom", "pos", "end_pos", "kind", "gq").collect().rows()) for lifted in (new, shipped))
    assert ours < theirs
    # block_same's base, which the target writes as the source does; block_differs' is left behind by both.
    assert [pos == end_pos for _, pos, end_pos, _, _ in theirs - ours] == [True]
    # block_same's and block_differs' bases, and block_doubly's, which the core reads two ways.
    assert new.block_reasons["no_chain_block"] - shipped.block_reasons["no_chain_block"] == 3
