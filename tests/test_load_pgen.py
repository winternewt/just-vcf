"""The PLINK 2 fileset loader (`pgen`, RM358), on filesets written byte by byte (`pgen_files`)."""

import re
import shutil
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import polars as pl
import polars_bio as pb
import pytest
from pgen_files import (
    GRCH37_CONTIGS,
    HET,
    HOM_ALT,
    HOM_REF,
    MISSING,
    Variant,
    example_fileset,
    write_fileset,
    zstd_pvar,
)
from test_reference import SEQ, contig_lines, other, write_fasta
from test_reference import base as ref_base

from just_vcf import (
    MultiSampleError,
    NoSampleError,
    PgenFilesetError,
    ReferenceStore,
    UnsupportedFormatError,
    load,
    pgen_samples,
    resolve_ref,
    sex_chromosome_evidence,
    sniff,
)
from just_vcf import loading as loading_module
from just_vcf.loaders import pgen as pgen_loader
from just_vcf.loaders.pgen import Provisional, Sex, read_pgen_header, read_pvar_header, registered, sex_of
from just_vcf.schema import CALLS, FACETS

ASSET = Path(__file__).resolve().parent.parent / "assets" / "pgen"
SAMPLES = ["IND_A", "IND_B", "IND_C"]

# Three samples, every hardcall code, a multi-base REF and PLINK's code 23. Each sample's column differs, so a
# sample or bit-order slip shows.
VARIANTS = [
    Variant("1", 100, "rs1", "A", "G", [HOM_REF, HET, HOM_ALT]),
    Variant("1", 200, ".", "AT", "A", [HET, MISSING, HOM_REF]),
    Variant("2", 300, "rs3", "C", "T", [HOM_ALT, HOM_REF, HET]),
    Variant("23", 400, "rs4", "G", "A", [MISSING, HOM_ALT, HOM_REF]),
]
ONE = [Variant("1", 100, "rs1", "A", "G", [HET])]
"""One sample, one site: for tests about the files around the genotypes."""
CODE_ALLELES = {HOM_REF: (0, 0), HET: (0, 1), HOM_ALT: (1, 1), MISSING: (None, None)}


def calls_of(path: Path, sample: str | None = None) -> pl.DataFrame:
    return load(path, sample=sample).calls.collect()


def expected_gt(variant: Variant, sample: int) -> list[int | None]:
    """The genotype's indices; a missing hardcall is a no-call of both alleles, as VCF's `./.`."""
    return list(CODE_ALLELES[variant.codes[sample]])


def letters(variant: Variant, sample: int) -> list[str | None]:
    alleles = [variant.ref, *variant.alt.split(",")]
    return [None if i is None else alleles[i] for i in expected_gt(variant, sample)]


def observed(variant: Variant, sample: int) -> list[str | None] | None:
    """`letters` on a row whose REF is provisional: unread (None) where a call sits at a site with an allele that
    is not one base."""
    called = letters(variant, sample)
    one_base = all(len(allele) == 1 for allele in [variant.ref, *variant.alt.split(",")])
    return called if one_base or called == [None, None] else None


def test_the_committed_example_is_what_the_helper_writes(tmp_path: Path) -> None:
    """The asset is reproducible from `pgen_files.example_fileset`, so its bytes have a stated origin."""
    example_fileset(tmp_path)
    for part in ("pgen", "pvar", "psam"):
        assert (ASSET / f"example.{part}").read_bytes() == (tmp_path / f"example.{part}").read_bytes(), part


def test_sniff_reads_the_magic_and_storage_mode(tmp_path: Path) -> None:
    fixed = write_fileset(tmp_path, "fixed", VARIANTS, SAMPLES)
    variable = write_fileset(tmp_path, "variable", VARIANTS, SAMPLES, variable=True)
    assert (sniff(fixed).format, sniff(fixed).evidence) == ("pgen", ("6c 1b 02",))
    assert (sniff(variable).format, sniff(variable).evidence) == ("pgen", ("6c 1b 10",))
    # A PLINK 1 `.bed` shares the magic with mode 0x01; it is not declared, so it is not a `pgen`.
    bed = tmp_path / "plink1.bed"
    bed.write_bytes(b"\x6c\x1b\x01" + bytes(3))
    assert not sniff(bed)
    # The companions are not loadable on their own.
    for companion in ("fixed.pvar", "fixed.psam"):
        with pytest.raises(UnsupportedFormatError):
            load(tmp_path / companion)


def test_rows_state_the_pvar_alleles_where_the_header_says_ref_is_known(tmp_path: Path) -> None:
    path = write_fileset(tmp_path, "known", VARIANTS, SAMPLES, provisional=1)
    assert pgen_samples(path) == SAMPLES
    for index, sample in enumerate(SAMPLES):
        calls = calls_of(path, sample)
        assert calls.schema == CALLS
        assert calls["source_ref"].to_list() == [v.ref for v in VARIANTS]
        assert calls["alts"].to_list() == [[v.alt] for v in VARIANTS]
        assert calls["source_ref_read"].to_list() == [True] * len(VARIANTS)
        assert calls["ref_check"].cast(pl.String).to_list() == ["not_run"] * len(VARIANTS)
        assert calls["ref"].null_count() == calls.height
        assert calls["gt"].to_list() == [expected_gt(v, index) for v in VARIANTS]
        assert calls["gt_alleles"].to_list() == [letters(v, index) for v in VARIANTS]
        assert calls["end_pos"].to_list() == [v.pos + len(v.ref) - 1 for v in VARIANTS]
        assert calls["ids"].to_list() == [None if v.id == "." else [v.id] for v in VARIANTS]
        assert calls["chrom"].to_list() == ["1", "1", "2", "X"]
        # Nothing a fileset does not state is filled.
        for column in ("qual", "filters", "gq", "dp", "ad", "gl", "gp", "source_gt", "dosage"):
            assert calls[column].null_count() == calls.height, column


def test_the_same_calls_as_a_vcf_load_alike(tmp_path: Path) -> None:
    """Parity with the VCF loader over the same records, sample by sample (codes 23-26 aside, which a VCF
    names otherwise)."""
    variants = VARIANTS[:3]
    path = write_fileset(tmp_path, "parity", variants, SAMPLES, provisional=1)
    texts = {HOM_REF: "0/0", HET: "0/1", HOM_ALT: "1/1", MISSING: "./."}
    header = "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *SAMPLES])
    body = [
        "\t".join([v.chrom, str(v.pos), v.id, v.ref, v.alt, ".", ".", ".", "GT", *(texts[c] for c in v.codes)]) for v in variants
    ]
    vcf = tmp_path / "parity.vcf"
    vcf.write_text("\n".join(["##fileformat=VCFv4.2", '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', header, *body]) + "\n")
    columns = ["chrom", "pos", "end_pos", "ids", "source_ref", "alts", "gt", "gt_alleles"]
    for sample in SAMPLES:
        assert calls_of(path, sample).select(columns).equals(calls_of(vcf, sample).select(columns)), sample


def test_a_sample_must_be_chosen_and_must_exist(tmp_path: Path) -> None:
    path = write_fileset(tmp_path, "many", VARIANTS, SAMPLES)
    with pytest.raises(MultiSampleError, match="3 samples"):
        load(path)
    with pytest.raises(MultiSampleError) as refused:
        load(path, sample="NOT_THERE")
    assert "NOT_THERE" not in str(refused.value)
    ids = {load(path, sample=s).facets.collect()["facet_id"][0] for s in SAMPLES}
    assert len(ids) == len(SAMPLES)
    empty = write_fileset(tmp_path, "none", [], [], psam="#IID\tSEX\n")
    with pytest.raises(NoSampleError):
        load(empty)


def test_repeated_iids_are_refused(tmp_path: Path) -> None:
    psam = "#FID\tIID\tSEX\nF1\tIND_A\t1\nF2\tIND_A\t2\n"
    path = write_fileset(tmp_path, "dup", [Variant("1", 100, "rs1", "A", "G", [HET, HOM_REF])], ["x", "y"], psam=psam)
    with pytest.raises(PgenFilesetError, match="repeat"):
        load(path, sample="IND_A")


def test_the_facet_id_digests_the_companions(tmp_path: Path) -> None:
    first = write_fileset(tmp_path / "a", "set", VARIANTS, SAMPLES)
    second = write_fileset(tmp_path / "b", "set", VARIANTS, SAMPLES)
    facet = lambda path: load(path, sample="IND_A").facets.collect()["facet_id"][0]  # noqa: E731
    assert facet(first) == facet(second)
    # Same `.pgen` bytes, other alleles in the `.pvar`: other data, another facet.
    third = write_fileset(tmp_path / "c", "set", [Variant(v.chrom, v.pos, v.id, v.ref, "C", v.codes) for v in VARIANTS], SAMPLES)
    assert first.read_bytes() == third.read_bytes()
    assert facet(third) != facet(first)


@pytest.mark.parametrize(
    ("provisional", "expected"),
    [(0, Provisional.UNSTATED), (1, Provisional.NONE), (2, Provisional.ALL)],
)
def test_the_header_statement_is_read(tmp_path: Path, provisional: int, expected: Provisional) -> None:
    path = write_fileset(tmp_path, "h", VARIANTS, SAMPLES, provisional=provisional)
    assert read_pgen_header(path, None).provisional is expected


@pytest.mark.parametrize("provisional", [0, 2])
def test_a_ref_not_stated_as_known_gives_rows_of_observed_letters(tmp_path: Path, provisional: int) -> None:
    path = write_fileset(tmp_path, "prov", VARIANTS, SAMPLES, provisional=provisional)
    loaded = load(path, sample="IND_B")
    calls = loaded.calls.collect()
    assert calls["source_ref"].null_count() == calls.height
    assert calls["alts"].null_count() == calls.height
    assert calls["gt"].null_count() == calls.height
    assert calls["ref_check"].null_count() == calls.height
    assert calls["source_ref_read"].to_list() == [False] * calls.height
    assert calls["gt_alleles"].to_list() == [observed(v, 1) for v in VARIANTS]
    # One-base letters place the row at its own position; at the `AT`/`A` site nothing places it.
    assert calls["end_pos"].to_list() == [100, None, 300, 400]
    facet = loaded.facets.collect().row(0, named=True)
    assert facet["variant_classes"] is None  # counted by resolve_ref once it reads REF (RM301)
    assert any("read as observed alleles" in w for w in loaded.warnings)


@pytest.mark.parametrize("variable", [False, True])
def test_per_variant_flags_choose_the_rows(tmp_path: Path, variable: bool) -> None:
    """Flags `1, 0, 0, 1`: the first and last rows are letters only, the middle two keep the `.pvar`'s REF.
    Mode 0x10 puts the flags after the record index, so both layouts are read."""
    flags = [True, False, False, True]
    path = write_fileset(tmp_path, "flags", VARIANTS, SAMPLES, provisional=3, flags=flags, variable=variable)
    header = read_pgen_header(path, None)
    assert header.provisional is Provisional.PER_VARIANT and list(header.flags) == flags
    calls = calls_of(path, "IND_A")
    assert calls["source_ref_read"].to_list() == [not flag for flag in flags]
    assert calls["source_ref"].to_list() == [None if flag else v.ref for v, flag in zip(VARIANTS, flags, strict=True)]


def test_per_variant_flags_meet_their_rows_past_one_batch(tmp_path: Path) -> None:
    """The flags are matched to rows by their order in the scan, so the order must hold past polars-bio's
    100,000-row batches: every third variant flagged, read back by position."""
    count = 150_001
    variants = [Variant("1", index + 1, ".", "A", "G", [HET if index % 2 else HOM_REF]) for index in range(count)]
    flags = [index % 3 == 0 for index in range(count)]
    calls = calls_of(write_fileset(tmp_path, "long", variants, ["S"], provisional=3, flags=flags))
    assert calls.height == count
    assert calls.select(((pl.col("pos") - 1) % 3 != 0).alias("known")).to_series().equals(calls["source_ref_read"], check_names=False)
    # The genotypes stay with their rows too: hets at even positions.
    het = calls["gt_alleles"].list.get(0) != calls["gt_alleles"].list.get(1)
    assert het.equals(calls["pos"] % 2 == 0, check_names=False)


def test_scans_of_one_fileset_do_not_cross(tmp_path: Path) -> None:
    """Each scan keeps its own sample and file: two built before either is read, two loads in parallel, and two
    filesets of the same name in different directories."""
    path = write_fileset(tmp_path / "a", "set", VARIANTS, SAMPLES)
    twin = write_fileset(tmp_path / "b", "set", [Variant(v.chrom, v.pos, v.id, v.ref, v.alt, v.codes[::-1]) for v in VARIANTS], SAMPLES)
    genotypes = lambda frame: frame.select(pl.col("genotypes").struct.field("GT").list.first()).collect().to_series().to_list()  # noqa: E731
    column = lambda sample: [None if v.codes[sample] == MISSING else list(CODE_ALLELES[v.codes[sample]]) for v in VARIANTS]  # noqa: E731
    with registered(path, "IND_A") as first, registered(path, "IND_C") as second, registered(twin, "IND_A") as other_file:
        assert genotypes(second) == column(2)
        assert genotypes(first) == column(0)
        # The twin's first sample holds the first file's last sample's genotypes.
        assert genotypes(other_file) == column(2)
    with ThreadPoolExecutor(max_workers=3) as pool:
        loads = list(pool.map(lambda sample: calls_of(path, sample)["gt"].to_list(), SAMPLES * 2))
    assert loads == [[expected_gt(v, index) for v in VARIANTS] for index in range(len(SAMPLES))] * 2


def _tables() -> set[str]:
    return set(pb.sql("SELECT table_name FROM information_schema.tables WHERE table_schema = 'public'").collect()["table_name"].to_list())


def test_a_load_leaves_no_table_registered(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """polars-bio holds a registered fileset's parsed `.pvar` until the table is dropped (RM380): a load registers the
    fileset once for both its passes and drops it, whether the load succeeds or fails, so loading many samples in one
    process does not keep a parsed `.pvar` per load."""
    path = write_fileset(tmp_path, "set", VARIANTS, SAMPLES)
    before = _tables()
    load(path, sample="IND_A")
    assert _tables() == before

    def fails(*args: object, **kwargs: object) -> pl.LazyFrame:
        raise RuntimeError("stopped after the registration")

    with monkeypatch.context() as patch:
        patch.setattr(pgen_loader, "calls_rows", fails)
        with pytest.raises(RuntimeError, match="after the registration"):
            load(path, sample="IND_B")
    assert _tables() == before
    with registered(path, "IND_C") as frame:
        assert _tables() - before and frame.select(pl.len()).collect().item() == len(VARIANTS)
    assert _tables() == before


def test_the_flag_bit_order_is_the_one_polars_bio_checks(tmp_path: Path) -> None:
    """The control for the test above, whose writer and reader share one bit order: polars-bio checks a
    flag bitarray's padding in the high bits of its last byte, so least significant bit first is PLINK's
    order, and the same flags written most significant bit first are refused."""
    flags = [True, False, False, True, True]
    path = write_fileset(tmp_path, "order", VARIANTS + [Variant("2", 500, "rs5", "T", "C", [HET, HET, HET])], SAMPLES, provisional=3, flags=flags)
    calls_of(path, "IND_A")  # least significant bit first: read
    data = bytearray(path.read_bytes())
    data[12] = int(f"{data[12]:08b}"[::-1], 2)
    path.write_bytes(bytes(data))
    with pytest.raises((ValueError, pl.exceptions.ComputeError), match="padding"):
        calls_of(path, "IND_A")


def test_a_headerless_pvar_in_bim_order_is_read_as_letters(tmp_path: Path) -> None:
    """BIM's allele columns are A1/A2, so even a header saying REF is known does not make the fifth column ALT."""
    path = write_fileset(tmp_path, "bim", VARIANTS, SAMPLES, provisional=1, pvar_columns=())
    calls = calls_of(path, "IND_C")
    assert calls["source_ref"].null_count() == calls.height
    assert calls["gt_alleles"].to_list() == [observed(v, 2) for v in VARIANTS]


def test_plink_codes_are_human_contigs_unless_a_chr_set_says_otherwise(tmp_path: Path) -> None:
    variants = [Variant(chrom, 10 * (i + 1), f"rs{i}", "A", "G", [HET]) for i, chrom in enumerate(["23", "24", "25", "26", "0", "1"])]
    human = load(write_fileset(tmp_path, "human", variants, ["S"]))
    assert human.calls.collect()["chrom"].to_list() == ["1", "X", "Y", "MT", "XY"]
    contig_map = human.facets.collect()["contig_map"][0].to_list()
    assert {entry["source"]: entry["chrom"] for entry in contig_map} == {"1": "1", "23": "X", "24": "Y", "25": "XY", "26": "MT"}
    assert any("1 row(s) on chromosome 0" in w for w in human.warnings)

    cattle = load(write_fileset(tmp_path, "cattle", variants, ["S"], meta=("##chrSet=<autosomePairCt=29,X,Y,MT>",)))
    assert sorted(cattle.calls.collect()["chrom"].to_list()) == ["1", "23", "24", "25", "26"]
    assert any("declares a chromosome set" in w for w in cattle.warnings)


def test_split_par_names_are_the_x_pseudo_autosomal_region(tmp_path: Path) -> None:
    """RM360: `plink2 --split-par` moves X's PAR rows to `PAR1` and `PAR2`, which PLINK reads as its code 25 (XY).
    They load on `XY`, the contig PLINK's 25 maps to, placed on X by `resolve_ref` and read as PAR by `karyotype`,
    with their names in `contig_map`; under a `##chrSet` they stay as named, as the codes do."""
    variants = [
        Variant("PAR1", 60001, "p1", "A", "G", [HET]),
        Variant("X", 2781480, "x1", "C", "T", [HOM_ALT]),
        Variant("PAR2", 155701383, "p2", "G", "A", [HET]),
    ]
    human = load(write_fileset(tmp_path, "par", variants, ["S"]))
    assert human.calls.collect().select("chrom", "pos").rows() == [("X", 2781480), ("XY", 60001), ("XY", 155701383)]
    contig_map = human.facets.collect()["contig_map"][0].to_list()
    assert {entry["source"]: entry["chrom"] for entry in contig_map} == {"PAR1": "XY", "PAR2": "XY", "X": "X"}
    other = load(write_fileset(tmp_path, "set", variants, ["S"], meta=("##chrSet=<autosomePairCt=29,X,Y,MT>",)))
    assert sorted(other.calls.collect()["chrom"].to_list()) == ["PAR1", "PAR2", "X"]


def test_output_chr_chrm_names_read_as_the_codes(tmp_path: Path) -> None:
    """RM376 item 3: `plink2 --output-chr chrM` writes chr1 to chr22, chrX, chrY, chrXY and chrM. `chrXY` is code 25
    (X's PAR), read as `XY` where the codes are read; under a `##chrSet` it stays as named, as the codes do."""
    variants = [Variant(chrom, 1000 * (i + 1), f"v{i}", "A", "G", [HET]) for i, chrom in enumerate(["chr1", "chrX", "chrY", "chrXY", "chrM"])]
    human = load(write_fileset(tmp_path, "chrm", variants, ["S"]))
    assert human.calls.collect()["chrom"].to_list() == ["1", "X", "Y", "MT", "XY"]
    assert {entry["source"]: entry["chrom"] for entry in human.facets.collect()["contig_map"][0]}["chrXY"] == "XY"
    other = load(write_fileset(tmp_path, "set", variants, ["S"], meta=("##chrSet=<autosomePairCt=29,X,Y,MT>",)))
    assert "chrXY" in other.calls.collect()["chrom"].to_list()


def test_phase_is_read_for_hets_only(tmp_path: Path) -> None:
    variants = [
        Variant("1", 100, "rs1", "A", "G", [HET, HET, HOM_ALT], alt_first=[False, True]),
        Variant("1", 200, "rs2", "C", "T", [HET, HOM_REF, MISSING]),
    ]
    path = write_fileset(tmp_path, "phase", variants, SAMPLES, variable=True)
    first, second, third = (calls_of(path, s) for s in SAMPLES)
    assert first["gt"].to_list() == [[0, 1], [0, 1]] and first["phased"].to_list() == [[True, True], [False, False]]
    assert second["gt"].to_list() == [[1, 0], [0, 0]] and second["phased"].to_list() == [[True, True], None]
    assert third["phased"].to_list() == [None, None]


def test_a_stored_dosage_is_read_and_a_derived_one_is_not(tmp_path: Path) -> None:
    variants = [
        Variant("1", 100, "rs1", "A", "G", [MISSING, HET, MISSING], dosages={0: 0.125, 2: 1.875}),
        Variant("1", 200, "rs2", "C", "T", [HET, HET, HOM_REF]),
    ]
    path = write_fileset(tmp_path, "dosage", variants, SAMPLES, variable=True)
    only = load(path, sample="IND_A")
    calls = only.calls.collect()
    assert calls["gt"].to_list() == [[None, None], [0, 1]]
    assert calls["dosage"].to_list() == [0.125, None]  # the het's dosage is polars-bio's, from the hardcall
    assert any("store a dosage without a hardcall" in w for w in only.warnings)
    assert calls_of(path, "IND_C")["dosage"].to_list() == [1.875, None]
    # On a row whose REF is provisional the ALT the dosage counts is not known.
    provisional = write_fileset(tmp_path, "dosage_prov", variants, SAMPLES, variable=True, provisional=2)
    withheld = load(provisional, sample="IND_A")
    assert withheld.calls.collect()["dosage"].null_count() == 2
    assert any("stored dosage(s) on a row whose REF is provisional left out" in w for w in withheld.warnings)


def test_a_multi_allelic_row_keeps_every_alt(tmp_path: Path) -> None:
    variants = [Variant("1", 100, "rs1", "A", "G,T", [HET, HOM_REF, HOM_ALT])]
    path = write_fileset(tmp_path, "multi", variants, SAMPLES, variable=True)
    calls = calls_of(path, "IND_C")
    assert calls["alts"].to_list() == [["G", "T"]]
    assert calls["gt"].to_list() == [[1, 1]] and calls["gt_alleles"].to_list() == [["G", "G"]]


SECOND_ALT = [(0, 2), (1, 2), (2, 2), (1, 1), (0, 1), None, (0, 0)]
"""Every genotype over two ALTs: each category, patched and not (RM360 item 3)."""


@pytest.mark.parametrize("provisional", [1, 2], ids=["ref_known", "ref_provisional"])
def test_genotypes_over_a_second_alt_are_read(tmp_path: Path, provisional: int) -> None:
    """A multi-allelic record (pgenlib's patch track, written byte by byte) reads every call over the second ALT:
    indices where REF is known, letters where it is provisional (a site of one-base alleles), a missing call
    `[null, null]`. The sample list's order is its own, so a patch read against the wrong sample shows."""
    samples = [f"S{index}" for index in range(len(SECOND_ALT))]
    variants = [Variant("1", 100, "rs1", "A", "G,T", [], pairs=SECOND_ALT)]
    path = write_fileset(tmp_path, "second", variants, samples, variable=True, provisional=provisional)
    alleles = ["A", "G", "T"]
    for sample, pair in zip(samples, SECOND_ALT):
        calls = calls_of(path, sample)
        want = list(pair) if pair is not None else [None, None]
        assert calls["gt_alleles"].to_list() == [[None if i is None else alleles[i] for i in want]], sample
        if provisional == 1:
            assert calls["gt"].to_list() == [want] and calls["alts"].to_list() == [["G", "T"]], sample
        else:
            assert calls["gt"].to_list() == [None] and calls["alts"].to_list() == [None], sample


def test_the_build_comes_from_the_pvar_header(tmp_path: Path) -> None:
    inferred = load(ASSET / "example.pgen").facets.collect().row(0, named=True)
    assert (inferred["assembly_label"], inferred["assembly_label_basis"]) == ("GRCh37", "inferred")
    assert inferred["sorted_name_length_pairs_digest"] is not None
    assert [entry["name"] for entry in inferred["header_contigs"]] == ["1", "2", "3"]

    stated = load(write_fileset(tmp_path, "stated", ONE, ["S"], meta=("##reference=file:///ref/hs37d5.fa",))).facets.collect()
    assert stated.select("assembly_label", "assembly_label_basis", "reference").row(0) == ("GRCh37", "stated", "hs37d5.fa")

    silent = load(write_fileset(tmp_path, "silent", ONE, ["S"])).facets.collect().row(0, named=True)
    assert (silent["assembly_label"], silent["assembly_label_basis"], silent["sorted_name_length_pairs_digest"]) == (None, None, None)
    assert silent["header_contigs"] == []

    headerless = load(write_fileset(tmp_path, "bare", ONE, ["S"], pvar_columns=())).facets.collect().row(0, named=True)
    assert headerless["header_contigs"] is None and headerless["assembly_label"] is None


GRCH37_CHR_CONTIGS = tuple(line.replace("ID=", "ID=chr") for line in GRCH37_CONTIGS)
"""The same lengths under `chr` names, as the HGDP+1kGP `.pvar.zst` writes its `##contig` lines above rows named `1`."""


@pytest.mark.parametrize("meta", [GRCH37_CONTIGS, GRCH37_CHR_CONTIGS], ids=["names", "chr_names"])
def test_a_zstd_pvar_header_is_read(tmp_path: Path, meta: tuple[str, ...]) -> None:
    """A `.pvar.zst`'s header is read as a plain `.pvar`'s (RM380), so its `##contig` lengths give the build, whether
    they name the contigs as the rows do or with `chr`; the rows load the same."""
    plain = load(write_fileset(tmp_path / "plain", "set", VARIANTS, SAMPLES, meta=meta), sample="IND_B")
    path = write_fileset(tmp_path / "zst", "set", VARIANTS, SAMPLES, meta=meta)
    zstd_pvar(path)
    header = read_pvar_header(path.with_suffix(".pvar.zst"))
    assert (header.read, header.zstd, header.meta, header.columns) == (True, True, list(meta), list(pgen_loader.PVAR_FIXED))
    loaded = load(path, sample="IND_B")
    facet, expected = loaded.facets.collect().row(0, named=True), plain.facets.collect().row(0, named=True)
    assert (facet["assembly_label"], facet["assembly_label_basis"]) == ("GRCh37", "inferred")
    for name in ("assembly_label", "assembly_label_basis", "sorted_name_length_pairs_digest", "header_contigs", "contig_map", "dropped_fields"):
        assert facet[name] == expected[name], name
    columns = [name for name in CALLS if name != "facet_id"]
    assert loaded.calls.collect().select(columns).equals(plain.calls.collect().select(columns))
    assert not [warning for warning in loaded.warnings if ".pvar.zst" in warning]


def test_a_zstd_pvar_reads_info_only_where_its_header_declares_a_key_read(tmp_path: Path) -> None:
    """A `.pvar.zst`'s INFO column is read where its header declares END, SVLEN or an imputation quality, and left
    unread, with a warning, where it declares none of them (RM380), which spares a second pass over the compressed
    rows; a plain `.pvar` is read either way."""
    columns = ("CHROM", "POS", "ID", "REF", "ALT", "INFO")
    variants = [Variant("1", 100, "rs1", "A", "G", [HET], info="AC=3;R2=0.5")]
    r2 = ('##INFO=<ID=R2,Number=1,Type=Float,Description="Estimated Imputation Accuracy">',)
    ac = ('##INFO=<ID=AC,Number=A,Type=Integer,Description="Alternate allele count">',)
    read = {}
    for name, meta, compressed in (("r2", r2, True), ("ac", ac, True), ("ac_plain", ac, False)):
        path = write_fileset(tmp_path / name, "set", variants, ["S"], meta=meta, pvar_columns=columns)
        if compressed:
            zstd_pvar(path)
        loaded = load(path)
        read[name] = (loaded.calls.collect()["imputation_r2"].to_list(), [w for w in loaded.warnings if "INFO keys read" in w])
    assert read["r2"] == ([0.5], [])
    assert read["ac"][0] == [None] and len(read["ac"][1]) == 1
    assert read["ac_plain"] == ([0.5], [])


def test_a_zstd_pvar_cut_short_is_refused(tmp_path: Path) -> None:
    """A `.pvar.zst` that is a zstd magic and nothing more, or a frame cut in half, cannot be read by polars-bio either:
    refused with the fileset's error, which carries no path (RM380)."""
    path = write_fileset(tmp_path, "set", ONE, ["S"], meta=GRCH37_CONTIGS)
    zst = zstd_pvar(path)
    whole = zst.read_bytes()
    for cut in (whole[:4], whole[: len(whole) // 2]):
        zst.write_bytes(cut)
        with pytest.raises(PgenFilesetError, match="not a whole zstd stream"):
            read_pvar_header(zst)
        with pytest.raises(PgenFilesetError, match="not a whole zstd stream"):
            load(path)


def test_a_zstd_pvar_whose_head_is_not_text_is_not_read(tmp_path: Path) -> None:
    path = write_fileset(tmp_path, "set", ONE, ["S"], meta=GRCH37_CONTIGS)
    pvar = path.with_suffix(".pvar")
    pvar.write_bytes(b"##source=\xff\xfe\n" + pvar.read_bytes())
    zstd_pvar(path)
    header = read_pvar_header(path.with_suffix(".pvar.zst"))
    assert (header.read, header.zstd, header.contigs, header.meta) == (False, True, None, [])


def test_dropped_fields_name_the_columns_not_carried(tmp_path: Path) -> None:
    psam = "#FID\tIID\tPAT\tMAT\tSEX\tPHENO1\nF\tS\t0\t0\t1\t-9\n"
    path = write_fileset(tmp_path, "cols", ONE, ["S"], pvar_columns=("CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"), psam=psam)
    facet = load(path).facets.collect().row(0, named=True)
    assert facet["dropped_fields"] == ["pvar.QUAL", "pvar.FILTER", "pvar.INFO", "psam.FID", "psam.PAT", "psam.MAT", "psam.PHENO1"]
    assert facet["sample"] == "S" and facet["ploidy_statements"] == ["SEX=1"]


def test_an_imputation_the_pvar_header_names_types_the_facet(tmp_path: Path) -> None:
    meta = ('##INFO=<ID=R2,Number=1,Type=Float,Description="Estimated Imputation Accuracy">',)
    facet = load(write_fileset(tmp_path, "imputed", ONE, ["S"], meta=meta)).facets.collect().row(0, named=True)
    assert (facet["callset_type"], facet["absence_means"]) == ("imputed", "unknown")
    plain = load(write_fileset(tmp_path, "plain", ONE, ["S"])).facets.collect().row(0, named=True)
    assert (plain["callset_type"], plain["absence_means"]) == (None, "unknown")


def test_a_fileset_is_read_only_as_three_plain_files(tmp_path: Path) -> None:
    path = write_fileset(tmp_path, "set", VARIANTS, SAMPLES)
    archive = tmp_path / "set.zip"
    with zipfile.ZipFile(archive, "w") as zipped:
        zipped.write(path, "set.pgen")
    assert sniff(archive).format == "pgen"
    with pytest.raises(PgenFilesetError, match="archive"):
        load(archive, sample="IND_A")
    renamed = tmp_path / "set.bin"
    shutil.copy(path, renamed)
    with pytest.raises(PgenFilesetError, match=r"not named \.pgen .*plink2 --bfile <prefix> --make-pgen"):
        load(renamed, sample="IND_A")
    (tmp_path / "set.psam").unlink()
    with pytest.raises(PgenFilesetError, match="no .psam"):
        load(path, sample="IND_A")


def test_facet_and_frames_have_the_schema(tmp_path: Path) -> None:
    loaded = load(write_fileset(tmp_path, "schema", VARIANTS, SAMPLES), sample="IND_A")
    facets, calls, blocks = pl.collect_all([loaded.facets, loaded.calls, loaded.blocks])
    assert facets.schema == FACETS and calls.schema == CALLS and blocks.height == 0
    assert facets.row(0, named=True)["absence_means"] == "unknown"


@pytest.fixture
def store(tmp_path: Path) -> ReferenceStore:
    s = ReferenceStore.open(tmp_path / "store")
    s.add_fasta(write_fasta(tmp_path / "ref.fa", SEQ))
    return s


def test_resolve_ref_checks_a_known_ref_and_reads_a_provisional_one(tmp_path: Path, store: ReferenceStore) -> None:
    """A known REF is compared with the reference (`match`, `mismatch`); a provisional one, written as PLINK 1
    writes A2 whatever the reference holds, is read from the reference and its ALTs derived from the letters."""
    right, wrong = ref_base("1", 10), other(ref_base("2", 70))
    variants = [
        Variant("1", 10, "rs1", right, other(right), [HET]),
        Variant("2", 70, "rs2", wrong, ref_base("2", 70), [HOM_ALT]),
    ]
    meta = tuple(contig_lines({"1": 3000, "2": 2000}))
    known = resolve_ref(load(write_fileset(tmp_path, "known", variants, ["S"], meta=meta, provisional=1)), store).calls.collect()
    assert known["ref_check"].cast(pl.String).to_list() == ["match", "mismatch"]
    assert known["ref"].to_list() == [right, ref_base("2", 70)]

    # The second variant's REF and ALT swapped, as A1/A2 can be: its letters are the same either way.
    swapped = [variants[0], Variant("2", 70, "rs2", ref_base("2", 70), wrong, [HOM_REF])]
    loaded = load(write_fileset(tmp_path, "prov", swapped, ["S"], meta=meta, provisional=2))
    resolved = resolve_ref(loaded, store).calls.collect()
    assert resolved["ref"].to_list() == [right, ref_base("2", 70)]
    assert resolved["gt_alleles"].to_list() == [[right, other(right)], [ref_base("2", 70)] * 2]
    for row in resolved.iter_rows(named=True):
        alleles = [row["ref"], *row["alts"]]
        assert [alleles[i] for i in row["gt"]] == row["gt_alleles"]
    assert resolved["ref_check"].null_count() == resolved.height


def test_resolve_ref_reads_a_facet_of_both_kinds_of_row(tmp_path: Path, store: ReferenceStore) -> None:
    """Flags `1, 0, 0`: the first row is letters, read from the reference; the other two keep their stated REF and
    are compared. Classes are left to `resolve_ref`, which counts them over every row it read."""
    first = ref_base("1", 10)
    variants = [
        Variant("1", 10, "rs1", other(first), first, [HOM_ALT]),
        Variant("1", 50, "rs2", ref_base("1", 50, 2), ref_base("1", 50), [HET]),
        Variant("2", 70, "rs3", ref_base("2", 70), other(ref_base("2", 70)), [HET]),
    ]
    meta = tuple(contig_lines({"1": 3000, "2": 2000}))
    loaded = load(write_fileset(tmp_path, "mixed", variants, ["S"], meta=meta, provisional=3, flags=[True, False, False]))
    assert loaded.facets.collect()["variant_classes"][0] is None
    resolved = resolve_ref(loaded, store)
    calls = resolved.calls.collect()
    assert calls["ref"].to_list() == [first, ref_base("1", 50, 2), ref_base("2", 70)]
    assert calls["ref_check"].cast(pl.String).to_list() == [None, "match", "match"]
    assert calls["alts"].to_list() == [[], [ref_base("1", 50)], [other(ref_base("2", 70))]]
    assert calls["gt"].to_list() == [[0, 0], [0, 1], [0, 1]]
    classes = {entry["variant_class"]: entry["alleles"] for entry in resolved.facets.collect()["variant_classes"][0]}
    assert classes == {"snv": 1, "indel": 1}


def test_a_pvar_alt_of_dot_is_refused_by_polars_bio(tmp_path: Path) -> None:
    """PLINK 2 writes `.` for an ALT it does not know (a site monomorphic in the sample); polars-bio 0.37.0
    refuses the whole `.pvar` for it ("malformed ALT allele list"). Pinned until upstream reads it, so the day
    it does this test says so."""
    path = write_fileset(tmp_path, "dot", [Variant("1", 100, "rs1", "A", ".", [HOM_REF])], ["S"])
    with pytest.raises(ValueError, match="malformed ALT allele list"):
        load(path)


def test_a_provisional_indel_is_left_unread_not_read_as_a_base(tmp_path: Path, store: ReferenceStore) -> None:
    """Homozygous for the shorter allele of `AT`/`A`: as letters that is `A`, `A`, which `resolve_ref` would read as
    a reference call at one base. Whichever allele is REF decides what it is, so the genotype is left unread."""
    deletion = ref_base("1", 50, 2)
    variants = [
        Variant("1", 10, "rs1", ref_base("1", 10), other(ref_base("1", 10)), [HET]),
        Variant("1", 50, "rs2", deletion, deletion[0], [HOM_ALT]),
        Variant("1", 90, "rs3", ref_base("1", 90), "<DEL>", [HET]),
    ]
    loaded = load(write_fileset(tmp_path, "indel", variants, ["S"], meta=tuple(contig_lines({"1": 3000, "2": 2000})), provisional=2))
    calls = loaded.calls.collect()
    assert calls["gt_alleles"].to_list() == [[ref_base("1", 10), other(ref_base("1", 10))], None, None]
    assert calls["end_pos"].to_list() == [10, None, None] and calls["phased"].to_list() == [[False, False], None, None]
    assert any("2 of those row(s) are at a site with an allele that is not one base" in w for w in loaded.warnings)
    resolved = resolve_ref(loaded, store).calls.collect()
    assert resolved["ref"].to_list() == [ref_base("1", 10), None, None]
    # The same deletion with its REF known is a VCF row, read and compared.
    known = load(write_fileset(tmp_path, "known_indel", variants, ["S"], meta=tuple(contig_lines({"1": 3000, "2": 2000})), provisional=1))
    assert resolve_ref(known, store).calls.collect()["ref_check"].cast(pl.String).to_list() == ["match", "match", "match"]


def test_unused_contig_lines_do_not_leak_into_rows(tmp_path: Path) -> None:
    """The example's `##contig` lines name 2 and 3, which hold no row: `contig_map` lists only what the rows use."""
    facet = load(ASSET / "example.pgen").facets.collect().row(0, named=True)
    assert facet["contig_map"] == [{"source": "1", "chrom": "1"}]
    assert GRCH37_CONTIGS[0] in (ASSET / "example.pvar").read_text()


GRCH38_SEX = ("##contig=<ID=1,length=248956422>", "##contig=<ID=2,length=242193529>", "##contig=<ID=X,length=156040895>", "##contig=<ID=Y,length=57227415>")
"""GRCh38's lengths: the build is inferred, so its PARs place the X and Y rows."""
SEX_SAMPLES = {"MALE": "1", "FEMALE": "2", "UNSTATED": "0"}
SEX_ROWS = [
    Variant("1", 1000, "a1", "A", "G", [HOM_ALT] * 3),
    Variant("X", 100_000, "par", "A", "G", [HOM_ALT] * 3),
    Variant("X", 3_000_000, "x1", "C", "T", [HOM_ALT] * 3),
    Variant("X", 4_000_000, "x2", "G", "A", [HET] * 3),
    Variant("X", 5_000_000, "x3", "T", "C", [MISSING] * 3),
    Variant("X", 6_000_000, "x4", "T", "C", [HOM_REF] * 3),
    Variant("Y", 3_000_000, "y1", "A", "C", [HOM_ALT] * 3),
]
"""An autosome, X inside GRCh38's PAR1, X outside it (hom ALT, het, missing, hom REF) and Y outside its PARs."""


def sex_fileset(tmp_path: Path, name: str = "sex", meta: tuple[str, ...] = GRCH38_SEX, rows: list[Variant] = SEX_ROWS) -> Path:
    psam = "#IID\tSEX\n" + "".join(f"{iid}\t{sex}\n" for iid, sex in SEX_SAMPLES.items())
    return write_fileset(tmp_path, name, rows, list(SEX_SAMPLES), meta=meta, psam=psam)


def gts(loaded) -> dict[tuple[str, int], list]:
    return {(row["chrom"], row["pos"]): row["gt"] for row in loaded.calls.collect().iter_rows(named=True)}


def test_a_male_x_and_y_outside_the_pars_are_haploid_as_the_psam_sex_states(tmp_path: Path) -> None:
    """RM360 item 2: plink2 writes a male's haploid call as a homozygous pair. Where the `.psam` says SEX=1, the
    homozygous and missing calls on X and Y outside the build's PARs load haploid; a het there keeps both alleles
    (counted), a PAR row and an autosome stay pairs, and a stored dosage on a haploid row is withheld."""
    path = sex_fileset(tmp_path)
    male = load(path, sample="MALE")
    facet = male.facets.collect().row(0, named=True)
    assert facet["assembly_label"] == "GRCh38" and facet["ploidy_statements"] == ["SEX=1"]
    assert "psam.SEX" not in facet["dropped_fields"]
    assert gts(male) == {
        ("1", 1000): [1, 1], ("X", 100_000): [1, 1], ("X", 3_000_000): [1], ("X", 4_000_000): [0, 1],
        ("X", 5_000_000): [None], ("X", 6_000_000): [0], ("Y", 3_000_000): [1],
    }  # fmt: skip
    letters = {(row["chrom"], row["pos"]): row["gt_alleles"] for row in male.calls.collect().iter_rows(named=True)}
    assert letters[("X", 3_000_000)] == ["T"] and letters[("X", 5_000_000)] == [None]
    assert any("4 row(s) on X and Y outside the pseudo-autosomal regions written haploid" in w for w in male.warnings)
    assert any("1 heterozygous call(s) on X and Y outside the pseudo-autosomal regions kept as two alleles" in w for w in male.warnings)
    for sample, sex in (("FEMALE", "2"), ("UNSTATED", "0")):
        other = load(path, sample=sample)
        assert other.facets.collect()["ploidy_statements"].to_list() == [[f"SEX={sex}"]]
        assert all(len(gt) == 2 for gt in gts(other).values()), sample


def test_a_coded_contig_too_long_to_be_human_takes_the_haploid_rule_away(tmp_path: Path) -> None:
    """RM376 item 5: the haploid rule follows `pgen_human` (RM368), not only the `##chrSet` line (RM360). A male's
    fileset whose contig 26 runs past any human mitochondrion is no human set, so its X keeps the pairs as written:
    the PARs and X's hemizygosity are the human rule's. The same rows without that contig read X haploid (the
    control)."""
    long_mt = [*SEX_ROWS, Variant("26", 1_000_000, "mt", "A", "G", [HOM_ALT] * 3)]
    male = load(sex_fileset(tmp_path, "long", rows=long_mt), sample="MALE")
    calls = gts(male)
    assert calls[("X", 3_000_000)] == [1, 1] and calls[("X", 5_000_000)] == [None, None] and calls[("Y", 3_000_000)] == [1, 1]
    assert ("26", 1_000_000) in calls
    assert any("PLINK's codes not read" in w for w in male.warnings)
    assert not any("written haploid" in w for w in male.warnings)
    assert male.facets.collect()["ploidy_statements"].to_list() == [["SEX=1"]]
    control = gts(load(sex_fileset(tmp_path, "short", rows=[*SEX_ROWS, Variant("26", 1_000, "mt", "A", "G", [HOM_ALT] * 3)]), sample="MALE"))
    assert control[("X", 3_000_000)] == [1] and ("MT", 1_000) in control


def test_mt_calls_are_haploid_for_every_sample_of_a_human_set(tmp_path: Path) -> None:
    """RM369 item 5: PLINK reads MT haploid whatever the sex, and plink2 writes such a call as a homozygous pair. In a
    human set every sample's homozygous and missing MT calls load with one allele (on code 26 too); a het, a
    heteroplasmy, keeps both, counted. Under a `##chrSet` 26 is a contig of its own and keeps its pairs."""
    rows = [
        Variant("1", 1000, "a", "A", "G", [HOM_ALT] * 3),
        Variant("MT", 100, "m1", "A", "G", [HOM_ALT] * 3),
        Variant("MT", 200, "m2", "C", "T", [HET] * 3),
        Variant("26", 300, "m3", "G", "A", [MISSING] * 3),
    ]
    for sample in SEX_SAMPLES:
        loaded = load(sex_fileset(tmp_path, "mt", rows=rows), sample=sample)
        assert gts(loaded) == {("1", 1000): [1, 1], ("MT", 100): [1], ("MT", 200): [0, 1], ("MT", 300): [None]}, sample
        assert any("2 row(s) on MT written haploid" in w for w in loaded.warnings), sample
        assert any("1 heterozygous call(s) on MT kept as two alleles" in w for w in loaded.warnings), sample
    other = load(sex_fileset(tmp_path, "set", meta=("##chrSet=<autosomePairCt=29,X,Y,MT>",), rows=rows), sample="FEMALE")
    assert all(len(gt) == 2 for gt in gts(other).values())


def test_karyotype_reads_x_ploidy_only_where_the_psam_states_sex(tmp_path: Path) -> None:
    """A male's X reads haploid (the producer's statement from SEX, never evidence), a female's diploid, and one of
    unstated SEX has its X and Y ploidy withheld (`ploidy_unstated`), never read from pairs."""
    path = sex_fileset(tmp_path)
    male, female, unstated = (sex_chromosome_evidence(load(path, sample=s))[0] for s in SEX_SAMPLES)
    assert (male.ploidy["x_nonpar"].one, male.ploidy["x_nonpar"].two) == (3, 1)
    assert (female.ploidy["x_nonpar"].one, female.ploidy["x_nonpar"].two) == (0, 4)
    assert "x_nonpar" not in unstated.ploidy and "y_nonpar" not in unstated.ploidy
    assert unstated.x_heterozygosity is None and unstated.reason == "ploidy_unstated"
    assert male.reason != "ploidy_unstated" and female.reason != "ploidy_unstated"


def test_without_a_build_or_split_pars_a_male_x_is_read_as_plink_reads_it(tmp_path: Path) -> None:
    """With no build to place the PARs and no PAR1/PAR2 rows, PLINK reads a male's whole X as haploid: so is it read,
    with a warning that X rows inside the PARs, if any, are read haploid too. Split PAR rows stay pairs on XY."""
    rows = [*SEX_ROWS, Variant("PAR1", 100_001, "p1", "A", "G", [HOM_ALT] * 3)]
    male = load(sex_fileset(tmp_path, "nobuild", meta=(), rows=rows), sample="MALE")
    assert male.facets.collect()["assembly_label"].to_list() == [None]
    got = gts(male)
    assert got[("X", 100_000)] == [1] and got[("XY", 100_001)] == [1, 1]
    assert not any("inside the PARs" in w for w in male.warnings), "split PAR rows: X holds no PAR row"
    unsplit = load(sex_fileset(tmp_path, "unsplit", meta=()), sample="MALE")
    assert gts(unsplit)[("X", 100_000)] == [1]
    assert any("PARs are not split" in w for w in unsplit.warnings)


@pytest.mark.parametrize("value", ["1", "M", "m"])
def test_sex_spellings(value: str) -> None:
    assert sex_of(value) is Sex.MALE


@pytest.mark.parametrize("value", ["0", "NA", "-9", "", "U", "male", None])
def test_any_other_sex_value_is_unknown_never_female(value: str | None) -> None:
    assert sex_of(value) is Sex.UNKNOWN


PVAR_INFO_META = (
    *GRCH37_CONTIGS,
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">',
    '##INFO=<ID=R2,Number=1,Type=Float,Description="Estimated imputation accuracy">',
    '##INFO=<ID=ER2,Number=1,Type=Float,Description="Empirical imputation accuracy">',
    '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">',
)
PVAR_INFO_ROWS = [
    Variant("1", 100, "rs1", "A", "G", [HET], info="R2=0.9;ER2=0.8;AF=0.1"),
    Variant("1", 200, "del", "C", "<DEL>", [HET], info="END=5000;AF=0.01"),
    Variant("1", 300, "rs3", "G", "T", [HOM_ALT], info="."),
    Variant("0", 1, "unplaced", "A", "G", [HET], info="R2=0.1"),
    Variant("2", 400, "rs4", "T", "C,G", [HET], info="R2=0.5,0.6"),
    Variant("2", 500, "rs5", "T", "C", [HET], info="AF=0.2;R2=0.7"),
    Variant("2", 600, "rs6", "T", "C", [HET], info="R2=."),
]
"""An SNV with imputation qualities, a symbolic deletion with END, an empty INFO, a row on chromosome 0 (dropped:
the rows after it must still meet their own INFO), a multi-allelic row writing one R2 per ALT, R2 not first, and an R2
of `.` (missing, as a VCF reads it)."""


def test_pvar_info_gives_an_svs_end_and_the_imputation_qualities(tmp_path: Path) -> None:
    """RM360 item 3: polars-bio reads no `.pvar` INFO, so the loader reads it: INFO END is a symbolic allele's
    extent (by the VCF loader's rule), R2/DR2 and ER2 are `imputation_r2` and `imputation_empirical_r2`, several R2
    on one row are withheld, counted. The keys read leave `dropped_fields`; the others are listed by name."""
    columns = ("CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO")
    path = write_fileset(tmp_path, "info", PVAR_INFO_ROWS, ["S"], meta=PVAR_INFO_META, pvar_columns=columns, variable=True)
    loaded = load(path)
    calls = loaded.calls.collect().sort("chrom", "pos")
    assert calls.select("pos", "end_pos").rows() == [(100, 100), (200, 5000), (300, 300), (400, 400), (500, 500), (600, 600)]
    r2 = calls["imputation_r2"].to_list()
    assert r2[0] == pytest.approx(0.9) and r2[1:4] == [None, None, None] and r2[4] == pytest.approx(0.7) and r2[5] is None
    assert calls["imputation_empirical_r2"].to_list()[0] == pytest.approx(0.8)
    assert calls["imputation_empirical_r2"].null_count() == 5
    assert any("1 INFO R2 value(s) withheld" in w for w in loaded.warnings)
    assert not any("not a number" in w or "names another CHROM or POS" in w for w in loaded.warnings)
    facet = loaded.facets.collect().row(0, named=True)
    assert facet["dropped_fields"] == ["pvar.QUAL", "pvar.FILTER", "pvar.INFO/AF"]
    assert facet["callset_type"] == "imputed"


def test_pvar_svlen_gives_a_symbolic_allele_without_end_its_extent(tmp_path: Path) -> None:
    """RM369 item 6: a `.pvar` INFO SVLEN is read by the VCF loader's rule: a symbolic SV allele with no END ends at
    POS + |SVLEN| (a negative SVLEN read as positive), `svlen` keeps the length as stated, END wins where both are
    written, and an SVLEN that is not one value per ALT is read by neither, counted. A row of letters (REF not stated)
    reads no SVLEN, as it reads no END."""
    meta = (*GRCH37_CONTIGS, '##INFO=<ID=SVLEN,Number=A,Type=Integer,Description="Length">', '##INFO=<ID=END,Number=1,Type=Integer,Description="End">')
    rows = [
        Variant("1", 1000, "del", "A", "<DEL>", [HET], info="SVTYPE=DEL;SVLEN=-300"),
        Variant("1", 2000, "dup", "C", "<DUP>", [HET], info="END=2500;SVLEN=400"),
        Variant("1", 3000, "bad", "G", "<DEL>", [HET], info="SVLEN=10,20"),
        Variant("1", 4000, "snv", "T", "C", [HET], info="."),
    ]
    columns = ("CHROM", "POS", "ID", "REF", "ALT", "INFO")
    loaded = load(write_fileset(tmp_path, "sv", rows, ["S"], meta=meta, pvar_columns=columns, variable=True))
    calls = loaded.calls.collect()
    assert calls.select("pos", "end_pos").rows() == [(1000, 1300), (2000, 2500), (3000, 3000), (4000, 4000)]
    assert calls["svlen"].to_list() == [[300], [400], None, None]
    assert any("1 INFO SVLEN value(s) not one per ALT" in w for w in loaded.warnings)
    assert "pvar.INFO/SVLEN" not in loaded.facets.collect()["dropped_fields"][0]
    letters = load(write_fileset(tmp_path, "svp", rows, ["S"], meta=meta, pvar_columns=columns, variable=True, provisional=2)).calls.collect()
    assert letters["svlen"].null_count() == letters.height and letters["end_pos"].to_list()[1:3] == [None, None]


def test_pvar_info_is_not_read_where_the_pvar_has_none(tmp_path: Path) -> None:
    """No INFO column (or a headerless `.pvar`): every row keeps REF's own extent and no imputation quality."""
    plain = load(write_fileset(tmp_path, "plain", PVAR_INFO_ROWS, ["S"], meta=GRCH37_CONTIGS, variable=True)).calls.collect()
    assert plain["imputation_r2"].null_count() == plain.height and (plain["end_pos"] == plain["pos"]).all()


def test_pvar_info_that_does_not_meet_its_row_is_not_read(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """The control for the INFO read: its lines are met with polars-bio's rows by index, and checked by CHROM and POS.
    Shifted by one line, no row meets its own, so no INFO is read and the rows are counted."""
    columns = ("CHROM", "POS", "ID", "REF", "ALT", "INFO")
    path = write_fileset(tmp_path, "shifted", PVAR_INFO_ROWS, ["S"], meta=PVAR_INFO_META, pvar_columns=columns, variable=True)
    read = pgen_loader.info_columns
    monkeypatch.setattr(pgen_loader, "info_columns", lambda *args: read(*args).with_columns(pl.col("_variant") + 1))
    loaded = load(path)
    calls = loaded.calls.collect()
    assert calls["imputation_r2"].null_count() == calls.height and (calls["end_pos"] == calls["pos"]).all()
    assert any(f"{calls.height} row(s) whose .pvar line, read for its INFO, names another CHROM or POS" in w for w in loaded.warnings)


def test_pvar_info_meets_its_rows_past_one_batch(tmp_path: Path) -> None:
    """Past polars-bio's 100,000-row batches each row keeps its own INFO: an R2 that is the row's position."""
    count = 150_001
    variants = [Variant("1", index + 1, ".", "A", "G", [HET], info=f"R2={(index + 1) / 1_000_000}") for index in range(count)]
    meta = (*GRCH37_CONTIGS, '##INFO=<ID=R2,Number=1,Type=Float,Description="Estimated imputation accuracy">')
    calls = calls_of(write_fileset(tmp_path, "long", variants, ["S"], meta=meta, pvar_columns=("CHROM", "POS", "ID", "REF", "ALT", "INFO")))
    assert calls.height == count
    assert ((calls["imputation_r2"] * 1_000_000).round().cast(pl.Int64) == calls["pos"].cast(pl.Int64)).all()


# --- A load restricted to a site list (RM372) ---

SITE_META = (
    "##contig=<ID=1,length=248956422>",
    "##contig=<ID=2,length=242193529>",
    '##INFO=<ID=R2,Number=1,Type=Float,Description="Estimated imputation accuracy">',
)
SITE_COLUMNS = ("CHROM", "POS", "ID", "REF", "ALT", "INFO")


def site_rows(count: int) -> tuple[list[Variant], list[bool]]:
    """`count` variants over contigs 1, 2 and 23 (X under PLINK's codes), each R2 its own `.pvar` line index, and
    every third REF flagged provisional: whatever a restricted load reads at a row has to be that row's own."""
    contigs = ["1"] * (count // 2) + ["2"] * (count // 3) + ["23"] * (count - count // 2 - count // 3)
    variants = [
        Variant(chrom, 1000 + index, f"v{index}", "ACGT"[index % 4], "ACGT"[(index + 1) % 4], [(HOM_REF, HET, HOM_ALT, MISSING)[index % 4]], info=f"R2={index / count:.6f}")
        for index, chrom in enumerate(contigs)
    ]
    return variants, [index % 3 == 0 for index in range(count)]


def restricted(full: pl.DataFrame, sites: pl.DataFrame) -> pl.DataFrame:
    """The rows of a whole load at `sites`, in their order, without `facet_id`."""
    return full.join(sites.select("chrom", "pos"), on=["chrom", "pos"], how="semi", maintain_order="left").drop("facet_id")


@pytest.mark.parametrize("count", [40, 150_001])
def test_a_site_list_keeps_the_rows_a_whole_load_has_at_those_sites(tmp_path: Path, count: int) -> None:
    """RM372: rows at sites that are no prefix of the fileset (every seventh, from the fifth on, and past polars-bio's
    100,000-row batches at 150,001) read as a load of the whole fileset reads them: their per-variant REF flags,
    their INFO R2 and their genotype are their own, met by the `.pvar` index taken before the restriction."""
    variants, flags = site_rows(count)
    path = write_fileset(tmp_path, "sites", variants, ["S"], meta=SITE_META, pvar_columns=SITE_COLUMNS, provisional=3, flags=flags, variable=count < 65_536)
    full = load(path).calls.collect()
    sites = full.select("chrom", "pos").gather_every(7, offset=5).sample(fraction=1.0, shuffle=True, seed=372)
    loaded = load(path, sites=sites)
    calls = loaded.calls.collect()
    assert calls.height == sites.height > 0
    assert calls.drop("facet_id").equals(restricted(full, sites))
    # The control on the meeting: every row's R2 is its own line index, and its REF is read only where unflagged.
    index = calls["pos"].cast(pl.Int64) - 1000
    assert ((calls["imputation_r2"] * count).round().cast(pl.Int64) == index).all()
    assert calls["source_ref_read"].to_list() == [not flags[i] for i in index.to_list()]
    assert set(calls["chrom"]) == {"1", "2", "X"}
    assert not any("names another CHROM or POS" in w for w in loaded.warnings)
    assert any(f"load restricted to {sites.height} listed site(s): {sites.height} row(s) kept, 0 listed site(s) with no row" in w for w in loaded.warnings)


def test_a_site_list_reads_contigs_as_the_rows_read_them(tmp_path: Path) -> None:
    """PLINK's 23 is X in a human fileset's rows, so a site on X is met and a site naming contig 23 is not (the list's
    own names are read without PLINK's codes): counted, never read as the other."""
    variants, _ = site_rows(40)
    path = write_fileset(tmp_path, "codes", variants, ["S"], meta=SITE_META, pvar_columns=SITE_COLUMNS, variable=True)
    on_x = [v.pos for v in variants if v.chrom == "23"][:3]
    loaded = load(path, sites=pl.DataFrame({"chrom": ["X", "X", "23"], "pos": [on_x[0], on_x[1], on_x[2]]}))
    assert loaded.calls.collect().select("chrom", "pos").rows() == [("X", on_x[0]), ("X", on_x[1])]
    assert any("3 listed site(s): 2 row(s) kept, 1 listed site(s) with no row" in w for w in loaded.warnings)


def test_a_site_list_with_alleles_keeps_rows_carrying_both(tmp_path: Path) -> None:
    """With `ref` and `alt`, a row is kept where both of the site's alleles are among its own, in either order: a
    swapped pair is kept, another variant at the same position is not, and a multi-allelic row two pairs meet is kept
    once."""
    variants = [
        Variant("1", 100, "snv", "A", "G", [HET]),
        Variant("1", 100, "indel", "A", "AT", [HOM_REF]),
        Variant("1", 200, "multi", "C", "T,G", [HET]),
        Variant("1", 300, "other", "G", "A", [HOM_ALT]),
    ]
    path = write_fileset(tmp_path, "alleles", variants, ["S"], meta=GRCH37_CONTIGS, variable=True)
    sites = pl.DataFrame({"chrom": ["1", "1", "1", "1"], "pos": [100, 200, 200, 300], "ref": ["G", "C", "C", "G"], "alt": ["A", "T", "G", "C"]})
    calls = load(path, sites=sites).calls.collect()
    assert calls.select("pos", "ids").rows() == [(100, ["snv"]), (200, ["multi"])]


def test_a_restricted_facet_is_its_own_and_says_so(tmp_path: Path) -> None:
    """The site list enters `facet_id` and `derivation_inputs`, so a restricted load never shares a spill with the
    whole one or with another list; a frame, a tab-separated file and a parquet file of the same sites are one list,
    whatever their order and repeats; and no content filter is inferred from the sites a caller chose."""
    variants, _ = site_rows(40)
    path = write_fileset(tmp_path, "facet.snp", variants, ["S"], meta=SITE_META, pvar_columns=SITE_COLUMNS, variable=True)
    whole = load(path).facets.collect().row(0, named=True)
    frame = pl.DataFrame({"chrom": ["1", "2", "1"], "pos": [variants[3].pos, variants[25].pos, variants[3].pos]})
    tsv, parquet = tmp_path / "sites.tsv", tmp_path / "sites.parquet"
    frame.reverse().with_columns(pl.col("chrom").str.replace("^", "chr")).write_csv(tsv, separator="\t")
    frame.write_parquet(parquet)
    facets = [load(path, sites=sites).facets.collect().row(0, named=True) for sites in (frame, tsv, parquet, frame.lazy())]
    assert len({facet["facet_id"] for facet in facets}) == 1 and facets[0]["facet_id"] != whole["facet_id"]
    other = load(path, sites=frame.head(1)).facets.collect().row(0, named=True)
    assert other["facet_id"] not in (whole["facet_id"], facets[0]["facet_id"])
    (entry,) = facets[0]["derivation_inputs"]
    assert entry["role"] == "site_list" and entry["name"] is None and len(entry["sha256"]) == 64
    assert whole["derivation_inputs"] is None
    assert whole["content_filter"] == "snv_only" and facets[0]["content_filter"] is None
    assert facets[0]["variant_classes"] == [{"variant_class": "snv", "alleles": 2}]


def test_a_restricted_load_reads_the_fileset_s_contigs_from_every_variant(tmp_path: Path) -> None:
    """Whether PLINK's codes are human's is decided on the whole fileset (RM368: a coded contig longer than any human
    X), so sites on contig 1 alone read the fileset as the whole load does: 23 kept as contig 23, with the warning."""
    variants = [Variant("1", 100, "a", "A", "G", [HET]), Variant("23", 200_000_000, "b", "C", "T", [HET])]
    path = write_fileset(tmp_path, "long", variants, ["S"], pvar_columns=())
    whole, restricted_load = load(path), load(path, sites=pl.DataFrame({"chrom": ["1"], "pos": [100]}))
    assert restricted_load.facets.collect()["contig_map"].to_list() == whole.facets.collect()["contig_map"].to_list()
    assert [entry["chrom"] for entry in whole.facets.collect()["contig_map"][0]] == ["1", "23"]
    assert any("PLINK's codes not read" in w for w in restricted_load.warnings)


def test_a_restricted_load_flushes_its_working_rows_in_small_groups(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """RM372: a kept row holds its scan batch's buffers until it is written, so a restricted load's working sink
    flushes every `RESTRICTED_ROW_GROUP` rows; a whole load keeps the spill's row group."""
    seen: list[int | None] = []
    real = pl.LazyFrame.sink_parquet

    def spy(self: pl.LazyFrame, path: object, *args: object, **kwargs: object) -> object:
        if Path(str(path)).name == "rows.parquet":
            seen.append(kwargs.get("row_group_size"))
        return real(self, path, *args, **kwargs)

    monkeypatch.setattr(pl.LazyFrame, "sink_parquet", spy)
    path = example_fileset(tmp_path)
    load(path, sites=pl.DataFrame({"chrom": ["1"], "pos": [752566]}))
    load(path)
    assert seen == [pgen_loader.RESTRICTED_ROW_GROUP, loading_module.SPILL_ROW_GROUP]
    assert pgen_loader.RESTRICTED_ROW_GROUP < loading_module.SPILL_ROW_GROUP


@pytest.mark.parametrize(
    "sites, message",
    [
        (pl.DataFrame({"chrom": ["1"]}), "chrom and pos"),
        (pl.DataFrame({"chrom": ["1"], "pos": [100], "ref": ["A"]}), "both ref and alt"),
        (pl.DataFrame({"chrom": ["1"], "pos": [0]}), "1 whose position"),
        (pl.DataFrame({"chrom": ["1"], "pos": ["12.5"]}), "1 whose position"),
        (pl.DataFrame({"chrom": [" "], "pos": [100]}), "1 row(s) with no contig"),
        (pl.DataFrame({"chrom": ["1"], "pos": [100], "ref": ["A"], "alt": [None]}, schema_overrides={"alt": pl.String}), "1 with an allele missing"),
        ([("1", 100)], "polars frame or a path"),
    ],
)
def test_a_site_list_that_cannot_be_read_is_refused(tmp_path: Path, sites: object, message: str) -> None:
    with pytest.raises(pgen_loader.SiteListError, match=re.escape(message)):
        load(example_fileset(tmp_path), sites=sites)


def test_a_site_list_for_another_format_is_refused_before_the_file_is_read(tmp_path: Path) -> None:
    """Never the whole file in place of the sites asked for: a VCF given `sites` is refused."""
    vcf = tmp_path / "one.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n")
    with pytest.raises(pgen_loader.SiteListError, match="PLINK 2 fileset's load only"):
        load(vcf, sites=pl.DataFrame({"chrom": ["1"], "pos": [100]}))
