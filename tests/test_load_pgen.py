"""The PLINK 2 fileset loader (`pgen`, RM358), on filesets written byte by byte (`pgen_files`)."""

import shutil
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import polars as pl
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
    sniff,
)
from just_vcf.loaders.pgen import Provisional, read_pgen_header, read_pvar_header, scan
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
    first, second, other_file = scan(path, "IND_A"), scan(path, "IND_C"), scan(twin, "IND_A")
    genotypes = lambda frame: frame.select(pl.col("genotypes").struct.field("GT").list.first()).collect().to_series().to_list()  # noqa: E731
    column = lambda sample: [None if v.codes[sample] == MISSING else list(CODE_ALLELES[v.codes[sample]]) for v in VARIANTS]  # noqa: E731
    assert genotypes(second) == column(2)
    assert genotypes(first) == column(0)
    # The twin's first sample holds the first file's last sample's genotypes.
    assert genotypes(other_file) == column(2)
    with ThreadPoolExecutor(max_workers=3) as pool:
        loads = list(pool.map(lambda sample: calls_of(path, sample)["gt"].to_list(), SAMPLES * 2))
    assert loads == [[expected_gt(v, index) for v in VARIANTS] for index in range(len(SAMPLES))] * 2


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


def test_a_zstd_pvar_header_is_not_read(tmp_path: Path) -> None:
    zst = tmp_path / "set.pvar.zst"
    zst.write_bytes(b"\x28\xb5\x2f\xfd")
    header = read_pvar_header(zst)
    assert (header.read, header.contigs, header.meta) == (False, None, [])


def test_dropped_fields_name_the_columns_not_carried(tmp_path: Path) -> None:
    psam = "#FID\tIID\tPAT\tMAT\tSEX\tPHENO1\nF\tS\t0\t0\t1\t-9\n"
    path = write_fileset(tmp_path, "cols", ONE, ["S"], pvar_columns=("CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"), psam=psam)
    facet = load(path).facets.collect().row(0, named=True)
    assert facet["dropped_fields"] == ["pvar.QUAL", "pvar.FILTER", "pvar.INFO", "psam.FID", "psam.PAT", "psam.MAT", "psam.SEX", "psam.PHENO1"]
    assert facet["sample"] == "S"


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
