"""Reference store integrity (RM374): `ReferenceStore.verify` reads each sequence back and checks it against
the digests the store recorded at write, and `resolve_ref` refuses a contig whose bases fail that check.

A store on a failing disk returned GRCh37 chr7 with 11,455 letters that are no base and plain substitutions,
while every digest it recorded at write still read correct; `resolve_ref` trusted those records, and the
damage showed only as REF mismatches. The file's modification time was its write and its status-change time
the day the disk was copied back. Each test here alters a sequence's file after the store wrote it, keeping
its size and modification time, and checks the outcome against the test's own reading of the sequence,
never the store's.

The names this change adds are read from `just_vcf.reference` inside the tests, not imported at the top, so
the module runs against code without them and each test fails on its own assertion.
"""

import hashlib
import json
import os
from pathlib import Path

import polars as pl
import pytest
from gtars.refget import StorageMode
from typer.testing import CliRunner

from just_vcf import ReferenceMismatchError, ReferenceStore, load, resolve_ref
from just_vcf import reference as reference_module
from just_vcf.cli import ExitCode, app
from test_reference import SEQ, base, contig_lines, frames, other, vcf, write_fasta

IUPAC_NOT_N = set("RYSWKMBDHV")


def md5(text: str) -> str:
    return hashlib.md5(text.encode()).hexdigest()


def seq_file(store: ReferenceStore, name: str) -> Path:
    """The file a standalone store keeps `name`'s bases in, found by the digest the store lists for it."""
    (meta,) = [meta for meta in store.store.list_sequences() if meta.name == name]
    (found,) = (store.path / "sequences").glob(f"*/{meta.sha512t24u}.seq")
    return found


def alter(path: Path, offset: int, data: bytes) -> None:
    """Overwrite `data` at `offset` in place, then put the modification time back: same size, same mtime,
    other bytes."""
    before = path.stat()
    with path.open("r+b") as handle:
        handle.seek(offset)
        handle.write(data)
    os.utime(path, ns=(before.st_atime_ns, before.st_mtime_ns))
    after = path.stat()
    assert (after.st_size, after.st_mtime_ns) == (before.st_size, before.st_mtime_ns)


def raw_store(tmp_path: Path) -> ReferenceStore:
    """A store that keeps each base as its own byte, so a byte written over one reads back as that letter."""
    store = ReferenceStore.open(tmp_path / "store")
    store.store.set_encoding_mode(StorageMode.Raw)
    store.add_fasta(write_fasta(tmp_path / "ref.fa", SEQ))
    return store


def encoded_store(tmp_path: Path) -> ReferenceStore:
    """A store in gtars' default packed encoding (two bits a base for these ACGT-only contigs)."""
    store = ReferenceStore.open(tmp_path / "store")
    store.add_fasta(write_fasta(tmp_path / "ref.fa", SEQ))
    return store


def outcomes(result) -> dict[str, str]:
    return {check.name: check.outcome.value for check in result.sequences}


def test_verify_passes_an_intact_store_against_the_tests_own_md5s(tmp_path: Path) -> None:
    store = encoded_store(tmp_path)
    result = store.verify()
    assert outcomes(result) == {name: "match" for name in SEQ}
    assert result.intact is True and bool(result)
    assert result.counts() == {"match": len(SEQ), "mismatch": 0, "unreadable": 0}
    by_name = {check.name: check for check in result.sequences}
    for name, sequence in SEQ.items():
        check = by_name[name]
        assert (check.length, check.bases_read) == (len(sequence), len(sequence))
        assert check.recorded_md5 == check.computed_md5 == md5(sequence)
        assert check.md5_matches is True and check.digest_matches is True
        assert (check.non_acgtn, check.non_iupac, check.letters) == (0, 0, {})


def test_verify_reports_a_sequence_altered_on_disk_by_name_length_and_foreign_letters(tmp_path: Path) -> None:
    store = raw_store(tmp_path)
    path = seq_file(store, "2")
    offset = path.stat().st_size - len(SEQ["2"])  # a raw file is the bases, after any header
    substituted = other(SEQ["2"][500])
    alter(path, offset + 100, b"RYU")
    alter(path, offset + 500, substituted.encode())
    damaged = SEQ["2"][:100] + "RYU" + SEQ["2"][103:500] + substituted + SEQ["2"][501:]

    result = ReferenceStore.open(tmp_path / "store").verify()
    assert outcomes(result) == {"1": "match", "2": "mismatch", "X": "match", "MT": "match"}
    assert result.intact is False and not bool(result)
    assert result.counts() == {"match": 3, "mismatch": 1, "unreadable": 0}
    (check,) = result.mismatches
    assert (check.name, check.length, check.bases_read) == ("2", len(SEQ["2"]), len(SEQ["2"]))
    assert check.recorded_md5 == md5(SEQ["2"])
    assert check.computed_md5 == md5(damaged)
    assert check.md5_matches is False and check.digest_matches is False
    assert check.letters == {"R": 1, "Y": 1, "U": 1}
    assert check.non_acgtn == 3
    assert check.non_iupac == sum(n for letter, n in check.letters.items() if letter not in IUPAC_NOT_N) == 1


def test_verify_reports_a_substitution_in_a_packed_store(tmp_path: Path) -> None:
    """In the default encoding a damaged byte decodes to other bases, not to foreign letters: the md5
    still catches it, and the letter counts say there are none."""
    store = encoded_store(tmp_path)
    path = seq_file(store, "1")
    with path.open("rb") as handle:
        handle.seek(path.stat().st_size - 10)
        byte = handle.read(1)[0]
    alter(path, path.stat().st_size - 10, bytes([byte ^ 0xFF]))
    result = ReferenceStore.open(tmp_path / "store").verify()
    assert outcomes(result) == {"1": "mismatch", "2": "match", "X": "match", "MT": "match"}
    (check,) = result.mismatches
    assert check.computed_md5 != md5(SEQ["1"]) == check.recorded_md5
    assert (check.non_acgtn, check.letters) == (0, {})


def test_verify_tells_an_unreadable_sequence_from_a_mismatch(tmp_path: Path) -> None:
    store = encoded_store(tmp_path)
    seq_file(store, "X").unlink()
    truncated = seq_file(store, "MT")
    with truncated.open("r+b") as handle:
        handle.truncate(truncated.stat().st_size // 2)
    result = ReferenceStore.open(tmp_path / "store").verify()
    assert outcomes(result) == {"1": "match", "2": "match", "X": "unreadable", "MT": "unreadable"}
    assert result.counts() == {"match": 2, "mismatch": 0, "unreadable": 2}
    assert result.intact is False
    for check in result.unreadable:
        assert check.computed_md5 is None and check.md5_matches is None and check.error


def test_verify_of_an_empty_store_is_unknown_not_intact(tmp_path: Path) -> None:
    result = ReferenceStore.open(tmp_path / "empty").verify()
    assert result.sequences == ()
    assert result.intact is None
    assert not bool(result)


def test_verify_one_collection_reads_only_its_sequences(tmp_path: Path) -> None:
    store = encoded_store(tmp_path)
    other_digest = store.add_fasta(write_fasta(tmp_path / "other.fa", {"9": SEQ["1"][:700]}))
    result = store.verify(collection=other_digest)
    assert outcomes(result) == {"9": "match"}
    assert {check.name for check in store.verify().sequences} == {*SEQ, "9"}


def facet_on(tmp_path: Path, chroms: tuple[str, ...]):
    """A VCF facet with one correct SNV on each of `chroms`, stating their lengths."""
    records = [(chrom, 10, base(chrom, 10), other(base(chrom, 10)), "0/1") for chrom in chroms]
    return load(vcf(tmp_path, records, contig_lines({"1": 3000, "2": 2000, "X": 1500, "MT": 400})))


def test_resolve_ref_refuses_a_contig_damaged_after_the_store_wrote_it(tmp_path: Path) -> None:
    store = raw_store(tmp_path)
    path = seq_file(store, "1")
    alter(path, path.stat().st_size - len(SEQ["1"]) + 2000, b"U")
    loaded = facet_on(tmp_path, ("1", "2"))
    with pytest.raises(ReferenceMismatchError, match=r"contig 1\b.*damaged") as refused:
        resolve_ref(loaded, ReferenceStore.open(tmp_path / "store"))
    assert isinstance(refused.value, reference_module.DamagedReferenceError)
    assert "contig 2" not in str(refused.value)


def test_resolve_ref_refuses_a_contig_damaged_after_a_run_read_it_intact(tmp_path: Path) -> None:
    """The incident's order: a run reads the store while it is intact (its verdict is kept), the file is
    then damaged in place with its size and modification time unchanged, and the next run, whose input is
    the same, must not reuse what the first one wrote."""
    store = encoded_store(tmp_path)
    loaded = facet_on(tmp_path, ("1", "2"))
    _, calls = frames(resolve_ref(loaded, store))
    assert calls["ref"].to_list() == [base("1", 10), base("2", 10)]

    path = seq_file(store, "1")
    with path.open("rb") as handle:
        handle.seek(path.stat().st_size - 10)
        byte = handle.read(1)[0]
    alter(path, path.stat().st_size - 10, bytes([byte ^ 0xFF]))
    with pytest.raises(ReferenceMismatchError, match=r"contig 1\b.*damaged"):
        resolve_ref(loaded, ReferenceStore.open(tmp_path / "store"))


def test_resolve_ref_reads_a_facet_whose_rows_avoid_the_damaged_contig(tmp_path: Path) -> None:
    """Only the contigs a facet's rows are read from are checked: damage on X does not refuse a facet with
    rows on 1 and 2, and its verdicts are kept, so a second run on another store object reads none again."""
    store = raw_store(tmp_path)
    path = seq_file(store, "X")
    alter(path, path.stat().st_size - len(SEQ["X"]) + 7, b"U")
    loaded = facet_on(tmp_path, ("1", "2"))
    _, calls = frames(resolve_ref(loaded, ReferenceStore.open(tmp_path / "store")))
    assert calls["ref"].to_list() == [base("1", 10), base("2", 10)]
    assert calls["ref_check"].cast(pl.String).to_list() == ["match", "match"]

    checks = ReferenceStore.open(tmp_path / "store").check_intact(
        [contig for contig in store.contigs(store.collections()[0]) if contig.name in ("1", "2")]
    )
    assert outcomes(checks) == {"1": "match", "2": "match"}
    assert all(check.from_verdict for check in checks.sequences)


def run_cli(*args: str | Path):
    return CliRunner().invoke(app, [str(arg) for arg in args])


def test_cli_verify_reference_counts_outcomes_and_exits_by_them(tmp_path: Path) -> None:
    store = raw_store(tmp_path)
    (digest,) = store.collections()
    intact = run_cli("verify-reference", tmp_path / "store", "--json")
    assert intact.exit_code == ExitCode.OK, intact.stderr
    assert json.loads(intact.stdout) == {
        "sequences": len(SEQ), "match": len(SEQ), "mismatch": 0, "unreadable": 0,
        "bases_read": sum(map(len, SEQ.values())), "letters_outside_acgtn": 0, "letters_outside_iupac": 0,
        "collections": [{"digest": digest, "assembly": None, "match": len(SEQ), "mismatch": 0, "unreadable": 0}],
    }  # fmt: skip

    path = seq_file(store, "MT")
    alter(path, path.stat().st_size - len(SEQ["MT"]) + 3, b"RU")
    damaged = run_cli("verify-reference", tmp_path / "store", "--json")
    assert damaged.exit_code == ExitCode.REFERENCE_DAMAGED
    got = json.loads(damaged.stdout)
    assert (got["match"], got["mismatch"], got["letters_outside_acgtn"], got["letters_outside_iupac"]) == (len(SEQ) - 1, 1, 2, 1)
    for result in (intact, damaged):
        assert str(tmp_path) not in result.stdout + result.stderr
        assert "MT" not in result.stdout  # counts only: no sequence is named


def test_cli_verify_reference_refuses_what_is_no_store_and_creates_none(tmp_path: Path) -> None:
    absent = tmp_path / "no-store"
    assert run_cli("verify-reference", absent).exit_code == ExitCode.USAGE
    assert not absent.exists()
    fresh = ReferenceStore.open(tmp_path / "fresh")  # gtars writes nothing until a sequence comes in
    assert run_cli("verify-reference", fresh.path).exit_code == ExitCode.USAGE

    emptied = raw_store(tmp_path)
    (digest,) = emptied.collections()
    emptied.store.remove_collection(digest)
    left = run_cli("verify-reference", emptied.path, "--json")  # gtars keeps the sequences: they are still read
    assert left.exit_code == ExitCode.OK and json.loads(left.stdout)["match"] == len(SEQ) and json.loads(left.stdout)["collections"] == []


def test_cli_check_refuses_a_damaged_contig_with_its_own_exit_code(tmp_path: Path) -> None:
    store = raw_store(tmp_path)
    path = seq_file(store, "1")
    alter(path, path.stat().st_size - len(SEQ["1"]) + 2000, b"U")
    records = [("1", 10, base("1", 10), other(base("1", 10)), "0/1")]
    calls = vcf(tmp_path, records, contig_lines({"1": 3000, "2": 2000}))
    result = run_cli("check", calls, "--reference", tmp_path / "store")
    assert "contig 1" in result.stderr and "damaged" in result.stderr and str(tmp_path) not in result.stderr
    assert result.exit_code == ExitCode.REFERENCE_DAMAGED


def test_an_unreadable_kept_verdict_is_read_again_not_trusted_and_not_a_crash(tmp_path: Path, isolated_cache: Path) -> None:
    """A verdict file cut short or rewritten (the cache dir may sit on the same failing disk) is no verdict:
    the contig is read again, and the run neither crashes nor takes the damaged file's word."""
    store = encoded_store(tmp_path)
    loaded = facet_on(tmp_path, ("1",))
    resolve_ref(loaded, store)
    (kept,) = (isolated_cache / "reference_checks").glob("*.json")
    contig = next(contig for contig in store.contigs(store.collections()[0]) if contig.name == "1")
    for text in (kept.read_text()[:40], "[]", '{"identity": 1}'):
        kept.write_text(text)
        (check,) = ReferenceStore.open(tmp_path / "store").check_intact([contig]).sequences
        assert check.outcome.value == "match" and not check.from_verdict
    assert ReferenceStore.open(tmp_path / "store").check_intact([contig]).sequences[0].from_verdict


# gtars hands pyo3 the UnicodeDecodeError it then panics over, and pyo3 reports it as unraisable: gtars' noise,
# not ours, and the test asserts what the panic leaves the caller.
@pytest.mark.filterwarnings("ignore::pytest.PytestUnraisableExceptionWarning")
def test_a_byte_that_is_no_text_is_unreadable_and_refuses_not_a_crash(tmp_path: Path) -> None:
    """A store that keeps bases as bytes can return a byte that is not UTF-8: gtars 0.12.1 panics on it
    instead of raising (pyo3's PanicException, a BaseException). `verify` reports the sequence unreadable,
    and `resolve_ref` refuses the facet before any read reaches the panic."""
    store = raw_store(tmp_path)
    path = seq_file(store, "1")
    alter(path, path.stat().st_size - len(SEQ["1"]) + 50, b"\xff\xfe")
    result = ReferenceStore.open(tmp_path / "store").verify()
    assert outcomes(result) == {"1": "unreadable", "2": "match", "X": "match", "MT": "match"}
    with pytest.raises(ReferenceMismatchError, match=r"contig 1\b.*could not be read"):
        resolve_ref(facet_on(tmp_path, ("1", "2")), ReferenceStore.open(tmp_path / "store"))
