# gtars: pending fixes

Behaviour of gtars (databio/gtars, a core dependency: VRS allele ids, allele normalization, refget)
that needs an upstream change first. Each entry notes the mitigation already in place here. Filing
goes to gtars' GitHub issue tracker and needs the person's go per batch; the issue reference is
recorded here once filed. The upstream-liaison seat keeps this ledger, beside
`docs/POLARS_BIO_PENDING_FIXES.md`.

The mirror: `data/interim/gtars/`, a read-only clone of databio/gtars at the tag `uv.lock` pins
(`gtars-python-v0.12.1`, `ac0b033`), for locating code paths; never edited, never filed into. Refresh
with `git -C data/interim/gtars fetch --tags` and a checkout of the new `gtars-python-v<version>` tag.
The seat's `upstream-index` watcher says a final gtars release on PyPI the day it is out (added
2026-11-16); the seat's start check still compares `uv.lock`'s gtars version against the pin above.
Read mark: gtars-python 0.12.1 (read 2026-12-16: G2 reproduces there); the lock is on it too, since RM319
(merge `4b7fecc`, 2026-12-19). G1, fixed in 0.12.1, moved to `docs/PREVIOUS_ISSUES.md` that day.

## Verdicts at a glance

| Item | Verdict | File at |
|---|---|---|
| G2 a one-base sequence or a two-residue protein reads back wrong (2026-10-26, widened 2026-12-16) | a record does not say whether its bytes are raw or packed, and the length decides; wrong in `SequenceRecord.decode()`, and stored wrong by Python's `add_sequence` and `add_sequence_collection`; longer sequences fixed in 0.11.1 | filed: https://github.com/databio/gtars/issues/285 (2026-12-16); the maintainer says fixed in 0.13.0 |
| G3 `enable_encoding()` on an on-disk Raw store misreads every sequence until it is reopened (2026-12-16) | not located; not gated | not filed: synthetic, met nowhere in use |
| G4 a byte that is not UTF-8 in a Raw store's `.seq` file panics the reader instead of raising (2026-12-25) | located: Raw bytes read from disk reach `String::from_utf8_unchecked` unvalidated, and pyo3 panics on the string Python cannot decode | not filed: the correspondence seat's, with the person's go |

## G2 — `add_sequence` into an Encoded store reads back wrong bases

Found by a just-vcf builder (the lead's relay, commit `00f442f` on its branch) as lowercase: a
`SequenceRecord` whose `sequence` was set by hand to `acgtacga` reads back as `CATCCATG` from a store in
`StorageMode.Encoded`, the mode `RefgetStore.in_memory()` starts in. Case is not the cause. Reproduced on
gtars 0.10.0 with synthetic sequences only: `ACGTACGA` reads back `CTTCCTTG` too, and so does the record
`digest_sequence(b"ACGTACGA")` makes, untouched, which is the usage `add_sequence`'s own docstring shows.
In `StorageMode.Raw` every case reads back as given (lowercase stays lowercase). The DNA lookup tables
map lowercase to the right codes (`gtars-refget/src/digest/alphabet.rs:129-141`, `:157-175`); the defect
is that 0.10.0's `add_sequence_record` stores a full record's bytes as they are
(`gtars-refget/src/store/readonly.rs:835-880`), while an Encoded store decodes what it holds as packed
bits. Its debug-only assert allows ASCII bytes in either mode, so nothing refuses them in a release
build. A store built from a FASTA is not affected: that import packs the bases itself.

Mitigation: none needed. just-vcf adds sequences only through `add_fasta` (the FASTA import); `src/`
never calls `add_sequence`, and the one test that does (`tests/test_reference.py`, from `00f442f`) sets
the store to Raw first. `ReferenceStore.fetch` still uppercases a sequence the store holds no FASTA
record for.

*Upstream (2026-10-26).* Not reported on gtars' tracker (searched live: "add_sequence", "encoded mode",
"SequenceRecord encoded"), and **already fixed on trunk**: `03656182` (2026-09-16, "Fix encoded sequence
ingestion and add byte reads") packs a record whose bytes look like ASCII before storing it in an
Encoded store (`pack_raw_ascii_for_encoded_mode`), and is in the `gtars-python-v0.11.0` tag; PyPI's
newest is still 0.10.0. Nothing to file. Read, not run: the new check takes bytes as ASCII only when
their length differs from the packed size, which for the 2- and 3-bit DNA alphabets is false at length 1,
so a one-base hand-added sequence would still be stored unpacked. Too small to file on a reading; check it
when `uv.lock` moves to 0.11 and file then if it reproduces.

*Rechecked (2026-11-20), gtars 0.12.0.* The one-base case reproduces, run in an overlay
(`uv run --with gtars==0.12.0`) on synthetic bases only: `digest_sequence(b"A")` (and `C`, `G`, `T`) added
with `add_sequence` to `RefgetStore.in_memory()` reads back `C` from `get_substring`; `AC` and `ACGTACGA`
read back as given. Upstream knows the ambiguity: 0.12.0's `pack_raw_ascii_for_encoded_mode`
(`gtars-refget/src/store/readonly.rs:1267-1272`) says a single-base sequence is ambiguous and points to
`ingest_sequence` (`:1308`, added with `03656182`), which takes raw bytes and packs them always. That
method is Rust only; the Python `add_sequence` (`gtars-python/src/refget/mod.rs:1766`), whose own
docstring shows `digest_sequence` then `add_sequence`, still goes through the ambiguous check. Not on
gtars' tracker (searched live: "single base", "add_sequence", "ingest_sequence", "one base"). Still no
mitigation needed here: `src/` never calls `add_sequence`. **File at databio/gtars:** a one-base record
from `digest_sequence` added with Python `add_sequence` to an Encoded store reads back wrong; expose
`ingest_sequence` to Python, or have `add_sequence` pack a record `digest_sequence` made (its bytes are
always raw). Rode with G1 on desk #77, which closed unanswered on 2026-11-21: not filed.

*Rechecked (2026-12-16), gtars 0.12.0, still the newest release.* It reproduces, and it is wider than one base: the check
fails wherever the packed length equals the raw one, which is length 1 in every packed alphabet and length 2 in the 5-bit
protein one. `EL` reads back `KX` and `*M` reads back `GL`; `A`, `G` and `T` read back `C`, `N` reads back `G`. Two bases
of DNA and longer, and three residues of protein and longer, read back as given. `dev` (`939eb5c4`, read, not run) has the
same check (`readonly.rs:1534-1545`) and Python still has no `ingest_sequence`.

*Gated (2026-12-16).* The store is half of it: `SequenceRecord.decode()` guesses by the same length rule
(`gtars-refget/src/digest/types.rs:172`), so `digest_sequence(b"A").decode()` is `C` with no store, and `load_fasta` then
`write_fasta` writes wrong letters; `load_fasta` with `add_sequence_collection` stores them wrong too. The one-base case is in
the Rust docs of `ingest_sequence`, not in Python's. The "packed" guess is pinned by upstream tests (`fix4_decode_*_length1`),
so always packing in `add_sequence`, which this entry asked for, would break the packed records it accepts: the fix is a
raw-or-packed mark on the record. `disable_encoding()` before adding avoids it in a store read with `get_substring`.
Gates: docs 2026-12-16 AMEND, trackers 2026-12-16 AMEND (a review comment on gtars #214 named the ambiguity); each claim
re-run by the seat, the draft amended. Asked on desk #848 (2026-12-16), held by the person: "defer 2, it is synthetic, post it after 1 is dealt with, don't spend
maintainers attention on stuff that is a synthetic test, impededs the real bug fix". Posted once #282 is dealt with, after a
re-run on the newest release and gate 2 again.

*Rechecked and filed (2026-12-16), gtars 0.12.1.* The draft's repro prints the same on 0.12.1, which touches neither length check
(now `readonly.rs:1534-1545`, `types.rs:173`). Gate 2 again, 2026-12-16: not reported, no open item to comment on, AMEND (the
`fix4` tests' helper builds the record by hand, so a raw-or-packed mark means changing it, and `Full` is a public enum variant);
checked by the seat at `test_decode.rs:133`, the draft amended.
Filed: https://github.com/databio/gtars/issues/285 (2026-12-16) · Last checked: 2026-12-19, open. nsheff, 2026-12-17: "thanks for pointing this out. though it's unlikely to store a sequence with 1 or 2 characters in it, this indicates just a more fundamental issue with the way gtars was storing encoding information. this will be fixed in the 0.13.0 release."

## G3 — `enable_encoding()` on an on-disk Raw store misreads every sequence

Found by the gate on G2, re-run by the seat on gtars 0.12.0 with made-up sequences: a store made with `RefgetStore.on_disk`,
`disable_encoding()`, then filled (`load_fasta` with `add_sequence_collection`), reads every sequence back right. After
`enable_encoding()` on the same handle it reads `ACGT` as `CTTC`, and the rest wrong too. The files are not touched: reopened
with `open_local` the store is Raw, reads right and passes `verify()`. In memory the same calls convert correctly. The
docstring promises only sequences "in memory".

Mitigation: none needed; just-vcf never calls `enable_encoding`.

Not located in the source, not searched on the tracker, not gated. Synthetic and met nowhere in use, so last in rank:
located and gated once #285 is dealt with, or if we meet it.

## G4 — a byte that is not UTF-8 in a Raw store's `.seq` file panics the reader

Found by just-vcf's RM374 (a store on a failing disk) and pinned by RM375, on gtars 0.12.1 with made-up sequences. A
store in `StorageMode.Raw` keeps each base as one byte. When a byte of a `.seq` file on disk is not valid UTF-8 (a
damaged disk, or any file not written by gtars), `get_substrings` does not raise: Python first sees a
`UnicodeDecodeError` that gtars itself never raised, pyo3 reports it as unraisable, and the call then panics with
`pyo3_runtime.PanicException: PyObject pointer is null`. The panic is a `BaseException`, so `except Exception` does
not catch it. The minimal repro (stdlib and gtars only):

```python
import tempfile
from pathlib import Path
from gtars.refget import RefgetStore, StorageMode

root = Path(tempfile.mkdtemp())
(root / "one.fa").write_text(">s\nACGTACGTAC\n")
store = RefgetStore.on_disk(str(root / "store"))
store.set_encoding_mode(StorageMode.Raw)
meta, _ = store.add_sequence_collection_from_fasta(str(root / "one.fa"))
digest = store.get_collection_level2(meta.digest)["sequences"][0].removeprefix("SQ.")
(seq,) = (root / "store" / "sequences").glob(f"*/{digest}.seq")
data = bytearray(seq.read_bytes())
data[-5] = 0xFF  # one base overwritten with a byte that is not UTF-8
seq.write_bytes(bytes(data))
RefgetStore.open_local(str(root / "store")).get_substrings(digest, [(0, 10)])
```

Its output, verbatim:

```
UnicodeDecodeError: 'utf-8' codec can't decode byte 0xff in position 5: invalid start byte

thread '<unnamed>' (3227224) panicked at /root/.cargo/registry/src/index.crates.io-1949cf8c6b5b557f/pyo3-0.29.3/src/instance.rs:347:60:
PyObject pointer is null
```

Where (the mirror, gtars-refget 0.12.1): `get_substrings` in `gtars-refget/src/store/readonly.rs` maps every range
through `decoded_sequence_to_string`, which is `unsafe { String::from_utf8_unchecked(bytes) }` behind a `debug_assert!`
that the bytes are ASCII. Its comment says Raw mode "stores one ASCII base per byte per the refget data model" and that
"remote data is validated in `get_substring_from_remote` before it reaches this conversion"; bytes read from a local
`.seq` file in Raw mode (`get_substring_from_disk`, or a loaded sequence's `seq[start..end].to_vec()`) are not
validated, so a release build hands pyo3 a `String` that is not UTF-8, and the conversion to a Python `str` fails into
the panic. In the Encoded mode a damaged byte decodes to other letters of the alphabet and reads back as wrong bases,
which a digest check catches; only the Raw mode reaches the unchecked conversion. What to ask for: validate local Raw
bytes as the remote ones are (or return them as `bytes`), and raise an error the caller can catch.

Mitigation in place: `ReferenceStore._read_back` catches the panic (`_gtars_panic`) and reports the sequence
`unreadable`, and every reader checks a sequence intact before it reads it (RM374, RM375), so no read of a damaged Raw
sequence reaches gtars outside that check. `tests/test_reference_integrity.py`'s
`test_a_byte_that_is_no_text_is_unreadable_and_refuses_not_a_crash` pins it.

Not filed: the correspondence seat files it (search the tracker for a duplicate first), with the person's go per batch.
