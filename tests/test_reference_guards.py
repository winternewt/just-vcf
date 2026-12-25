"""After RM374 (RM375): no result read from a damaged store outlives the repair, and every reader checks.

RM374 made `resolve_ref` read back each contig its rows come from before reading a base. Two gaps were left:

- A result a step keeps in its spill was keyed by the collection's digest, which a repaired store keeps. A result
  computed from damaged bases (an older version's, or one a kept match vouched for after the file decayed in place)
  was a cache hit after the repair. Each spill read from the store is now keyed by the identity of the sequence
  files it read too, which a rebuild or a copy back changes.
- Only `resolve_ref` checked. `liftover`'s target and source, `normalize`, `mint_vrs_ids`, `write_vcf`'s blocks, an
  array's build inference, the I/D orientation reading and `fetch` itself now refuse a damaged contig the same way.

A disk that decays under a file never rewritten leaves its metadata alone, so a kept match still names it. A test
cannot change bytes without moving the file's status-change time, so `decay_in_place` writes the kept match under
the damaged file's identity, the state such a disk leaves. Every other damage here is a plain write, whose new
status-change time the check sees. Expected bases come from the tests' own sequences, never the store's.

The names this change adds are read inside the tests, so the module runs against code without them.
"""

import gzip
import os
import shutil
from pathlib import Path

import polars as pl
import pytest
from gtars.refget import StorageMode

from just_vcf import ReferenceStore, liftover, load, mint_vrs_ids, normalize, resolve_ref, write_vcf
from just_vcf.reference import Contig, DamagedReferenceError, _ungated_code_rows
from test_id_orientation import export as id_export
from test_id_orientation import manifests, store as id_store  # noqa: F401 (fixtures)
from test_liftover import CASES, HEADER as LIFT_HEADER, S1, SOURCE, TARGET, chain_text
from test_liftover import write_fasta as write_lift_fasta
from test_reference import OTHER_SEQ, PREAMBLE_23, SEQ, array_text, bare_array, base, contig_lines, drawn_rows, frames, labelled_store, other, vcf, write_fasta
from test_reference_integrity import alter, raw_store, seq_file
from test_write_gvcf import HEADER as GVCF_HEADER, RECORDS as GVCF_RECORDS
from test_write_gvcf import SEQ as GVCF_SEQ
from test_write_gvcf import write_fasta as write_gvcf_fasta


def contig(store: ReferenceStore, name: str, digest: str | None = None) -> Contig:
    (digest,) = [digest] if digest is not None else store.collections()
    (found,) = [c for c in store.contigs(digest) if c.name == name]
    return found


def flip(store: ReferenceStore, name: str, digest: str | None = None) -> None:
    """Change one byte of `name`'s file near its end, keeping size and modification time: in the packed
    encoding it decodes to other bases, in the raw one to another letter."""
    (path,) = (store.path / "sequences").glob(f"*/{contig(store, name, digest).digest}.seq")
    with path.open("rb") as handle:
        handle.seek(path.stat().st_size - 10)
        byte = handle.read(1)[0]
    alter(path, path.stat().st_size - 10, bytes([byte ^ 0xFF]))


def raw_base(store: ReferenceStore, name: str, pos: int, letter: str) -> None:
    """Write `letter` over the 1-based `pos` of `name` in a raw store."""
    path = seq_file(store, name)
    alter(path, path.stat().st_size - len(SEQ[name]) + pos - 1, letter.encode())


def decay_in_place(store_dir: Path, name: str, intact, digest: str | None = None) -> None:
    """The state a disk that decays under an unchanged file leaves: the match kept for the intact bytes still
    names the file. Written under the damaged file's current identity, through the store's own keeper."""
    opened = ReferenceStore.open(store_dir)
    opened._keep_verdict(contig(opened, name, digest), intact)


def in_cache(monkeypatch: pytest.MonkeyPatch, cache: Path, run):
    """`run()` with the loader cache at `cache`, the test's own cache restored after."""
    before = os.environ["JUST_VCF_CACHE_DIR"]
    monkeypatch.setenv("JUST_VCF_CACHE_DIR", str(cache))
    try:
        return run()
    finally:
        monkeypatch.setenv("JUST_VCF_CACHE_DIR", before)


def rebuild(store_dir: Path, fasta: Path) -> str:
    """The repair: the store removed and built again from its FASTA, which gives the collection its digest back."""
    shutil.rmtree(store_dir)
    return ReferenceStore.open(store_dir).add_fasta(fasta)


def snv_facet(tmp_path: Path, chroms: tuple[str, ...], pos: int = 10, name: str = "calls.vcf"):
    records = [(chrom, pos, base(chrom, pos), other(base(chrom, pos)), "0/1") for chrom in chroms]
    return load(vcf(tmp_path, records, contig_lines({"1": 3000, "2": 2000, "X": 1500, "MT": 400}), name=name))


# (1) A result cached from a damaged store is not served after the repair.


def test_a_resolve_result_cached_from_a_damaged_store_is_not_served_after_the_repair(tmp_path: Path) -> None:
    store = raw_store(tmp_path)
    (digest,) = store.collections()
    intact = store.check_intact([contig(store, "1")]).sequences[0]
    damaged_base = other(base("1", 10))
    raw_base(store, "1", 10, damaged_base)
    decay_in_place(store.path, "1", intact)
    loaded = snv_facet(tmp_path, ("1",))

    _, calls = frames(resolve_ref(loaded, ReferenceStore.open(store.path)))
    assert calls["ref"].to_list() == [damaged_base]  # the decayed bytes were read under the kept match

    assert rebuild(store.path, tmp_path / "ref.fa") == digest
    _, calls = frames(resolve_ref(loaded, ReferenceStore.open(store.path)))
    assert calls["ref"].to_list() == [base("1", 10)]
    assert calls["ref_check"].cast(pl.String).to_list() == ["match"]


def other_than(*bases: str) -> str:
    return next(b for b in "ACGT" if b not in bases)


def insertion_site() -> int:
    """A 1-based position on contig 1 whose base and the base after differ from the inserted letter, so the
    insertion's VRS location is that one point, and a damaged base after it equal to the letter widens it."""
    for pos in range(20, 2900):
        letter = other_than(base("1", pos), base("1", pos + 1))
        if base("1", pos + 2) != letter:
            return pos
    raise AssertionError("no site")


def test_a_vrs_id_cached_from_a_damaged_store_is_not_served_after_the_repair(tmp_path: Path, isolated_cache: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    pos = insertion_site()
    letter = other_than(base("1", pos), base("1", pos + 1))
    records = [("1", pos, base("1", pos), base("1", pos) + letter, "0/1")]
    store = raw_store(tmp_path)
    (digest,) = store.collections()
    resolved = resolve_ref(load(vcf(tmp_path, records, contig_lines({"1": 3000, "2": 2000}))), store)
    main_cache = isolated_cache

    def minted(cache: Path) -> list:
        monkeypatch.setenv("JUST_VCF_CACHE_DIR", str(cache))
        ids = mint_vrs_ids(resolved, ReferenceStore.open(store.path)).calls.collect()["vrs_allele_ids"].to_list()
        monkeypatch.setenv("JUST_VCF_CACHE_DIR", str(main_cache))
        return ids

    expected = minted(tmp_path / "cache-intact")  # on the intact store, in a cache of its own
    intact = store.check_intact([contig(store, "1")]).sequences[0]
    raw_base(store, "1", pos + 1, letter)
    decay_in_place(store.path, "1", intact)
    damaged = minted(main_cache)
    assert damaged != expected  # the damaged base moved the insertion's location

    assert rebuild(store.path, tmp_path / "ref.fa") == digest
    assert minted(main_cache) == expected


def test_verify_drops_the_kept_match_of_a_sequence_it_finds_damaged(tmp_path: Path) -> None:
    """A kept match vouches for a file until its identity changes. `verify` reads every sequence; one it finds
    damaged loses its kept match, so the next run reads it again and refuses."""
    store = raw_store(tmp_path)
    intact = store.check_intact([contig(store, "1")]).sequences[0]
    raw_base(store, "1", 10, other(base("1", 10)))
    decay_in_place(store.path, "1", intact)
    assert ReferenceStore.open(store.path).check_intact([contig(store, "1")]).sequences[0].from_verdict

    assert ReferenceStore.open(store.path).verify().intact is False
    with pytest.raises(DamagedReferenceError, match=r"contig 1\b.*damaged"):
        resolve_ref(snv_facet(tmp_path, ("1",)), ReferenceStore.open(store.path))


def rolling_insertion(pos: int = 20) -> tuple[int, str, str]:
    """A 1-based anchor `pos` on contig 1, the inserted text and the letter that, written over the base before the
    anchor, lets the insertion roll one base further left: the text ends in the anchor's base, so it rolls once
    on the intact sequence, and starts with a letter the base before differs from, so it stops there."""
    letter = other_than(base("1", pos - 1), base("1", pos))
    return pos, letter + base("1", pos), letter


def test_a_normalize_result_cached_from_a_damaged_store_is_not_served_after_the_repair(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    pos, inserted, letter = rolling_insertion()
    records = [("1", pos, base("1", pos), base("1", pos) + inserted, "0/1")]
    store = raw_store(tmp_path)
    (digest,) = store.collections()
    resolved = resolve_ref(load(vcf(tmp_path, records, contig_lines({"1": 3000, "2": 2000}))), store)

    def normalized() -> list:
        return normalize(resolved, ReferenceStore.open(store.path)).calls.collect().select("pos", "ref", "alts").rows()

    expected = in_cache(monkeypatch, tmp_path / "cache-intact", normalized)
    intact = store.check_intact([contig(store, "1")]).sequences[0]
    raw_base(store, "1", pos - 1, letter)
    decay_in_place(store.path, "1", intact)
    assert normalized() != expected  # the damaged base let the insertion roll further left

    assert rebuild(store.path, tmp_path / "ref.fa") == digest
    assert normalized() == expected


def test_a_lift_cached_from_a_damaged_target_is_not_served_after_the_repair(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """The plus-strand SNV at source 201 lands on target 1:151 (test_liftover's construction). Its target base
    decayed to the row's ALT swaps the lifted row; after the repair the lift reads the target's own base again."""
    def built() -> tuple[ReferenceStore, str, str]:
        store = ReferenceStore.open(tmp_path / "lift-store")
        store.store.set_encoding_mode(StorageMode.Raw)
        source = store.add_fasta(write_lift_fasta(tmp_path / "source.fa", SOURCE), assembly_label="GRCh37")
        return store, source, store.add_fasta(write_lift_fasta(tmp_path / "target.fa", TARGET), assembly_label="GRCh38")

    store, _, target = built()
    chain = tmp_path / "source_to_target.chain.gz"
    chain.write_bytes(gzip.compress(chain_text().encode()))
    path = tmp_path / "source.vcf"
    path.write_text("\n".join([*LIFT_HEADER, CASES["plus_snv"]]) + "\n")
    resolved = resolve_ref(load(path), store)

    def lifted() -> list:
        return liftover(resolved, chain, ReferenceStore.open(store.path)).loaded.calls.collect().select("chrom", "pos", "ref", "alts", "gt").rows()

    expected = in_cache(monkeypatch, tmp_path / "cache-intact", lifted)
    alt = CASES["plus_snv"].split("\t")[4]
    assert alt != S1[200]
    intact = store.check_intact([contig(store, "1", target)]).sequences[0]
    (file,) = (store.path / "sequences").glob(f"*/{contig(store, '1', target).digest}.seq")
    alter(file, file.stat().st_size - len(TARGET["1"]) + 150, alt.encode())
    decay_in_place(store.path, "1", intact, target)
    assert lifted() != expected  # the decayed target base swapped the row

    shutil.rmtree(store.path)
    assert built()[2] == target
    assert lifted() == expected


# (2) Every reader that takes bases from the store checks them first.


def test_fetch_refuses_a_damaged_contig(tmp_path: Path) -> None:
    store = raw_store(tmp_path)
    raw_base(store, "2", 5, "U")
    reopened = ReferenceStore.open(store.path)
    with pytest.raises(DamagedReferenceError, match="damaged"):
        reopened.fetch(contig(reopened, "2"), [(0, 10)])
    assert reopened.fetch(contig(reopened, "1"), [(9, 10)]) == [base("1", 10)]


@pytest.fixture
def lift_setup(tmp_path: Path):
    store = ReferenceStore.open(tmp_path / "store")
    source = store.add_fasta(write_lift_fasta(tmp_path / "source.fa", SOURCE), assembly_label="GRCh37")
    target = store.add_fasta(write_lift_fasta(tmp_path / "target.fa", TARGET), assembly_label="GRCh38")
    chain = tmp_path / "source_to_target.chain.gz"
    chain.write_bytes(gzip.compress(chain_text().encode()))
    order = sorted(CASES.values(), key=lambda line: (line.split("\t")[0], int(line.split("\t")[1])))
    path = tmp_path / "source.vcf"
    path.write_text("\n".join([*LIFT_HEADER, *order]) + "\n")
    return store, source, target, chain, resolve_ref(load(path), store)


def test_liftover_refuses_a_damaged_target_contig(lift_setup) -> None:
    store, _, target, chain, resolved = lift_setup
    flip(store, "1", target)
    with pytest.raises(DamagedReferenceError, match=r"target collection .*contig 1\b.*damaged"):
        liftover(resolved, chain, store)


def test_liftover_refuses_a_source_contig_damaged_after_resolve_ref(lift_setup) -> None:
    store, source, _, chain, resolved = lift_setup
    flip(store, "1", source)
    with pytest.raises(DamagedReferenceError, match=r"source collection .*contig 1\b.*damaged"):
        liftover(resolved, chain, store)


def test_normalize_refuses_a_contig_damaged_after_resolve_ref(tmp_path: Path) -> None:
    store = ReferenceStore.open(tmp_path / "store")
    store.add_fasta(write_fasta(tmp_path / "ref.fa", SEQ))
    resolved = resolve_ref(snv_facet(tmp_path, ("1", "2")), store)
    flip(store, "2")
    with pytest.raises(DamagedReferenceError, match=r"contig 2\b.*damaged"):
        normalize(resolved, store)


def test_mint_vrs_ids_refuses_a_contig_damaged_after_resolve_ref(tmp_path: Path) -> None:
    store = ReferenceStore.open(tmp_path / "store")
    store.add_fasta(write_fasta(tmp_path / "ref.fa", SEQ))
    resolved = resolve_ref(snv_facet(tmp_path, ("1", "2")), store)
    flip(store, "1")
    with pytest.raises(DamagedReferenceError, match=r"contig 1\b.*damaged"):
        mint_vrs_ids(resolved, store)


def test_write_vcf_refuses_a_damaged_contig_its_blocks_are_read_from_and_writes_nothing(tmp_path: Path) -> None:
    store = ReferenceStore.open(tmp_path / "store")
    store.add_fasta(write_gvcf_fasta(tmp_path / "ref.fa", GVCF_SEQ))
    source = tmp_path / "in.g.vcf"
    source.write_text("\n".join([*GVCF_HEADER, *GVCF_RECORDS]) + "\n")
    resolved = resolve_ref(load(source), store)
    flip(store, "2")  # a contig only blocks stand on
    out = tmp_path / "out.g.vcf.gz"
    with pytest.raises(DamagedReferenceError, match=r"contig 2\b.*damaged"):
        write_vcf(resolved, out, blocks=True, reference=store)
    assert not out.exists()


def test_build_inference_refuses_a_damaged_candidate_collection(tmp_path: Path) -> None:
    """An array that states no build is scored against every collection before one is chosen: a damaged
    contig in a collection that would not be chosen still moves the scores, so it refuses too."""
    store, digests = labelled_store(tmp_path, "two", {"GRCh37": SEQ, "GRCh38": OTHER_SEQ})
    flip(store, "1", digests["GRCh38"])
    with pytest.raises(DamagedReferenceError, match=r"contig 1\b.*damaged"):
        resolve_ref(bare_array(tmp_path, drawn_rows(SEQ)), store)


def test_the_id_orientation_reading_refuses_a_damaged_contig(tmp_path: Path, id_store: Path, manifests: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """With the manifests at hand, the code rows are read from the contig; a damaged one refuses first."""
    monkeypatch.setenv("JUST_VCF_MANIFESTS_DIR", str(manifests))
    loaded = load(id_export(tmp_path, "one", {"rs100": "II", "rs200": "II"}))
    store = ReferenceStore.open(id_store)
    rows, counts = _ungated_code_rows(loaded, store)
    assert counts["code_resolved"] == 2  # intact, both rows are read from contig 1
    flip(store, "1")
    with pytest.raises(DamagedReferenceError, match=r"contig 1\b.*damaged"):
        _ungated_code_rows(loaded, store)
