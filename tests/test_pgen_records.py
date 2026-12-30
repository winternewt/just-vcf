"""`just_vcf.loaders.pgen_records` against the same bytes read through polars-bio (RM402).

The fileset is written here, byte by byte (`tests/pgen_files.py`), with a record of every representation the
reader decodes; polars-bio reads it through `just_vcf.load`, so the oracle is another implementation of the
same format, not this module's own encoder.
"""

import struct

import numpy as np
import polars as pl
import pytest

from just_vcf.ancestry._projection import DEFAULT_MISSING
from just_vcf.ancestry.sites import facet_of, panel_sites, site_dosages
from just_vcf.loaders.pgen_records import LD_COMPRESSED, MISSING, MULTIALLELIC, VBLOCK, PgenRecordError, read_alt_copies, read_index, self_contained
from just_vcf.loading import load

from pgen_files import GRCH37_CONTIGS, HOM_ALT, HOM_REF, Variant, difflist_record, ld_record, one_bit_record, write_fileset

SAMPLES = [f"IND{index:02d}" for index in range(40)]
MISSING_CODE = 3


def _codes(seed: int, weights: tuple[float, float, float, float]) -> list[int]:
    return list(np.random.default_rng(seed).choice(4, size=len(SAMPLES), p=weights))


def _variants() -> list[Variant]:
    """One variant per representation the reader decodes, and one LD-compressed one, on GRCh37 chromosome 1."""
    dense = _codes(1, (0.4, 0.3, 0.2, 0.1))
    mostly_ref = _codes(2, (0.9, 0.05, 0.03, 0.02))
    mostly_alt = _codes(3, (0.03, 0.05, 0.9, 0.02))
    two_valued = _codes(4, (0.5, 0.0, 0.45, 0.05))
    after_dense = list(dense)
    after_dense[3], after_dense[17], after_dense[38] = HOM_ALT, MISSING_CODE, HOM_REF
    at = lambda index: 100_000 + 1_000 * index  # noqa: E731
    return [
        Variant("1", at(0), "dense", "A", "G", dense),
        Variant("1", at(1), "ld", "C", "T", after_dense, written=ld_record(after_dense, dense)),
        Variant("1", at(2), "common_ref", "G", "A", mostly_ref, written=difflist_record(mostly_ref, HOM_REF)),
        Variant("1", at(3), "common_alt", "T", "C", mostly_alt, written=difflist_record(mostly_alt, HOM_ALT)),
        Variant("1", at(4), "one_bit", "A", "C", two_valued, written=one_bit_record(two_valued, HOM_REF, HOM_ALT)),
        Variant("1", at(5), "all_ref", "G", "T", [HOM_REF] * len(SAMPLES), written=difflist_record([HOM_REF] * len(SAMPLES), HOM_REF)),
        Variant("1", at(6), "all_missing", "C", "A", [MISSING_CODE] * len(SAMPLES), written=difflist_record([MISSING_CODE] * len(SAMPLES), MISSING_CODE)),
    ]


@pytest.fixture
def fileset(tmp_path):
    variants = _variants()
    return write_fileset(tmp_path, "records", variants, SAMPLES, meta=GRCH37_CONTIGS, variable=True), variants


def _sites(variants: list[Variant]) -> pl.DataFrame:
    return panel_sites(
        pl.DataFrame(
            {
                "chrom": [v.chrom for v in variants],
                "pos": [v.pos for v in variants],
                "ref_allele": [v.ref for v in variants],
                "effect_allele": [v.alt for v in variants],
            },
            schema={"chrom": pl.String, "pos": pl.Int64, "ref_allele": pl.String, "effect_allele": pl.String},
        )
    )


def test_the_index_names_every_record_and_which_stand_alone(fileset) -> None:
    path, variants = fileset
    index = read_index(path)
    assert (index.variants, index.samples) == (len(variants), len(SAMPLES))
    assert [int(kind) & 7 for kind in index.types] == [0, 2, 4, 6, 1, 4, 7]
    assert self_contained(index).tolist() == [True, False, True, True, True, True, True]
    # The offsets follow one another, the first after the header and the index.
    assert (index.offsets[1:] == index.offsets[:-1] + index.lengths[:-1]).all()
    assert int(index.offsets[-1] + index.lengths[-1]) == path.stat().st_size


def test_every_self_contained_record_reads_as_polars_bio_reads_it(fileset) -> None:
    path, variants = fileset
    index = read_index(path)
    standing = np.flatnonzero(self_contained(index))
    sites = _sites([variants[int(i)] for i in standing])
    ours = read_alt_copies(index, standing)
    for column, sample in enumerate(SAMPLES):
        loaded = load(path, sample=sample)
        theirs = site_dosages(loaded, facet_of(loaded), sites).dosage
        expected = np.where(theirs == DEFAULT_MISSING, MISSING, theirs)
        assert ours[:, column].tolist() == expected.tolist(), f"{sample} differs"


def test_what_the_records_mean_is_what_was_written(fileset) -> None:
    """A second reading of the same answer: the codes the fileset was written from, not polars-bio's."""
    path, variants = fileset
    index = read_index(path)
    standing = np.flatnonzero(self_contained(index))
    ours = read_alt_copies(index, standing)
    written = np.array([[MISSING if code == MISSING_CODE else code for code in variants[int(i)].codes] for i in standing])
    assert (ours == written).all()


def test_an_ld_compressed_record_is_refused_and_the_file_is_still_good(fileset) -> None:
    path, variants = fileset
    index = read_index(path)
    ld = next(index_of for index_of, variant in enumerate(variants) if variant.id == "ld")
    with pytest.raises(PgenRecordError) as refused:
        read_alt_copies(index, np.array([ld]))
    assert refused.value.reason == LD_COMPRESSED and refused.value.variant == ld
    # polars-bio reads the record our reader will not, so the bytes are a valid LD-compressed record.
    loaded = load(path, sample=SAMPLES[3])
    dosage = site_dosages(loaded, facet_of(loaded), _sites([variants[ld]])).dosage
    assert dosage.tolist() == [float(variants[ld].codes[3])]


def test_the_caller_chooses_the_variants_and_the_people_and_their_order(fileset) -> None:
    path, variants = fileset
    index = read_index(path)
    whole = read_alt_copies(index, np.array([0, 2, 3, 4, 5, 6]))
    some = read_alt_copies(index, np.array([4, 0, 6]), samples=np.array([7, 2, 2]))
    assert some.tolist() == [whole[3][[7, 2, 2]].tolist(), whole[0][[7, 2, 2]].tolist(), whole[5][[7, 2, 2]].tolist()]


def test_a_variant_outside_the_fileset_is_refused(fileset) -> None:
    path, _ = fileset
    index = read_index(path)
    with pytest.raises(PgenRecordError) as refused:
        read_alt_copies(index, np.array([index.variants]))
    assert refused.value.reason == "variant_unknown"


def test_a_pgen_whose_index_is_not_in_the_file_is_refused(tmp_path) -> None:
    path = write_fileset(tmp_path, "flat", _variants()[:1], SAMPLES, meta=GRCH37_CONTIGS)
    with pytest.raises(PgenRecordError) as refused:
        read_index(path)
    assert refused.value.reason == "storage_mode"


def test_an_ld_compressed_record_is_read_through_its_base(tmp_path) -> None:
    """Types 2 and 3, the second of two in a row included: its base is the record before *both*, not the LD-compressed
    one in front of it. Read for everybody and checked against polars-bio and against the codes written."""
    base = _codes(11, (0.4, 0.3, 0.2, 0.1))
    near, inverted, last = list(base), [{0: 2, 2: 0}.get(code, code) for code in base], list(base)
    near[5], near[21] = (near[5] + 1) % 3, MISSING_CODE
    inverted[0], inverted[39] = MISSING_CODE, HOM_REF
    last[5], last[30] = (last[5] + 2) % 3, HOM_ALT
    other = _codes(12, (0.9, 0.05, 0.03, 0.02))
    # Taken from `other`, so that reading it against any other record gives other codes.
    of_common = list(other)
    of_common[7], of_common[21] = (of_common[7] + 1) % 3, MISSING_CODE
    written = [
        ("base", base, None),
        ("ld", near, ld_record(near, base)),
        ("ld_inverted", inverted, ld_record(inverted, base, inverted=True)),
        ("ld_again", last, ld_record(last, base)),
        ("common_ref", other, difflist_record(other, HOM_REF)),
        ("ld_of_common", of_common, ld_record(of_common, other)),
    ]
    variants = [Variant("1", 100_000 + 1_000 * n, name, "A", "G", codes, **({"written": record} if record else {})) for n, (name, codes, record) in enumerate(written)]
    path = write_fileset(tmp_path, "ld", variants, SAMPLES, meta=GRCH37_CONTIGS, variable=True)
    index = read_index(path)
    assert [int(kind) & 7 for kind in index.types] == [0, 2, 3, 2, 4, 2]
    ours = read_alt_copies(index, np.arange(6), follow_ld=True)
    assert ours.tolist() == [[MISSING if code == MISSING_CODE else code for code in variant.codes] for variant in variants]
    for column in (0, 5, 21, 30, 39):
        loaded = load(path, sample=SAMPLES[column])
        theirs = site_dosages(loaded, facet_of(loaded), _sites(variants)).dosage
        assert ours[:, column].tolist() == np.where(theirs == DEFAULT_MISSING, MISSING, theirs).tolist()
    standing = self_contained(index)
    assert (read_alt_copies(index, np.flatnonzero(standing)) == ours[standing]).all()


def test_an_ld_compressed_record_reads_through_a_base_of_two_alts(tmp_path) -> None:
    """The base's own copies are refused, since the reader counts one ALT; the record written against it needs its main
    track alone, which holds a category a sample whatever the ALTs are."""
    pairs = [(0, 0), (0, 1), (0, 2), (1, 2), None] * (len(SAMPLES) // 5)
    categories = [{(0, 0): 0, (0, 1): 1, (0, 2): 1, (1, 2): 2, None: MISSING_CODE}[pair] for pair in pairs]
    codes = list(categories)
    codes[3], codes[36] = HOM_REF, HOM_ALT
    dense = _codes(13, (0.4, 0.3, 0.2, 0.1))
    variants = [
        Variant("1", 100_000, "dense", "A", "G", dense),
        Variant("1", 101_000, "two_alts", "A", "G,T", [], pairs=pairs),
        Variant("1", 102_000, "ld", "A", "G", codes, written=ld_record(codes, categories)),
    ]
    path = write_fileset(tmp_path, "two_alts", variants, SAMPLES, meta=GRCH37_CONTIGS, variable=True)
    index = read_index(path)
    ours = read_alt_copies(index, np.array([2]), follow_ld=True)[0]
    assert ours.tolist() == [MISSING if code == MISSING_CODE else code for code in codes]
    for column in (0, 1, 2, 3, 4, 36):
        loaded = load(path, sample=SAMPLES[column])
        theirs = site_dosages(loaded, facet_of(loaded), _sites(variants[2:])).dosage
        assert ours[column] == (MISSING if theirs[0] == DEFAULT_MISSING else theirs[0])
    with pytest.raises(PgenRecordError) as refused:
        read_alt_copies(index, np.array([1]), follow_ld=True)
    assert (refused.value.reason, refused.value.variant) == (MULTIALLELIC, 1)


def _two_blocks(provisional: int, flags: bytes, counts: bytes = b"", allele_width: int = 0) -> bytes:
    """A `.pgen` of one sample and `VBLOCK + 100` dense records, the second block's genotypes all hom ALT. `flags` and
    `counts` are one variant byte each, repeated as the control byte's fields ask."""
    sizes = (VBLOCK, 100)
    index = b"".join(bytes(n) + b"\x01" * n + counts * n + flags * ((n + 7) // 8) for n in sizes)
    start = 12 + 8 * len(sizes) + len(index)
    head = b"\x6c\x1b\x10" + struct.pack("<II", sum(sizes), 1) + bytes([4 | allele_width << 4 | provisional << 6])
    return head + struct.pack("<QQ", start, start + VBLOCK) + index + bytes(VBLOCK) + bytes([HOM_ALT]) * 100


@pytest.mark.parametrize(("provisional", "flags", "counts", "width"), [(1, b"", b"", 0), (3, b"\x55", b"", 0), (3, b"\x55", b"\x02", 1)])
def test_the_second_block_is_found_past_the_flags_of_the_first(tmp_path, provisional: int, flags: bytes, counts: bytes, width: int) -> None:
    path = tmp_path / "blocks.pgen"
    path.write_bytes(_two_blocks(provisional, flags, counts, width))
    index = read_index(path)
    assert set(index.types.tolist()) == {0} and set(index.lengths.tolist()) == {1}
    assert int(index.offsets[-1] + index.lengths[-1]) == path.stat().st_size
    assert read_alt_copies(index, np.array([0, VBLOCK - 1, VBLOCK, VBLOCK + 99])).ravel().tolist() == [0, 0, HOM_ALT, HOM_ALT]


def test_an_index_whose_blocks_do_not_meet_is_refused(tmp_path) -> None:
    path = tmp_path / "blocks.pgen"
    whole = bytearray(_two_blocks(1, b""))
    whole[20] += 1  # the second block's offset
    path.write_bytes(whole)
    with pytest.raises(PgenRecordError) as refused:
        read_index(path)
    assert refused.value.reason == "index_inconsistent"
