# gtars: pending fixes

Behaviour of gtars (databio/gtars, a core dependency: VRS allele ids, allele normalization, refget)
that needs an upstream change first. Each entry notes the mitigation already in place here. Filing
goes to gtars' GitHub issue tracker and needs the person's go per batch; the issue reference is
recorded here once filed. The upstream-liaison seat keeps this ledger, beside
`docs/POLARS_BIO_PENDING_FIXES.md`.

The mirror: `data/interim/gtars/`, a read-only clone of databio/gtars at the tag `uv.lock` pins
(`gtars-python-v0.10.0`, `90141b6`), for locating code paths; never edited, never filed into. Refresh
with `git -C data/interim/gtars fetch --tags` and a checkout of the new `gtars-python-v<version>` tag.
The seat's `upstream-index` watcher says a final gtars release on PyPI the day it is out (added
2026-11-16); the seat's start check still compares `uv.lock`'s gtars version against the pin above.
Read mark: gtars-python 0.12.1 (read 2026-12-16: G1 fixed there, G2 reproduces there); the lock is on 0.10.0. Bump note for 0.12: `tests/test_reference.py`, `test_reference_support.py`,
`test_unstated_ref.py` and `test_vrs.py` pass on it (105 passed, 5 skipped), but its collection aliases are
one-to-one and refuse a re-point (`OSError: alias conflict`), so `ReferenceStore.add_fasta(…,
assembly_label=X)` for a second collection of X raises there; on the lock it silently moves the label off
the first collection (synthetic two-FASTA probe, 2026-11-20). The lead closed it in `ed7edfa`: `add_fasta`
refuses a label another collection holds with a `ReferenceMismatchError`, on 0.10 and 0.12 alike, so the
bump has nothing left from this.

## Verdicts at a glance

| Item | Verdict | File at |
|---|---|---|
| G1 VRS ids differ from vrs-python on deletions, repeat insertions and reference alleles | normalization never returns a `ReferenceLengthExpression`; the Python API digests literal states only | **fixed in 0.12.1**, checked 2026-12-16; was https://github.com/databio/gtars/issues/282. Left for us: the lock's bump, then RM319 |
| G2 a one-base sequence or a two-residue protein reads back wrong (2026-10-26, widened 2026-12-16) | a record does not say whether its bytes are raw or packed, and the length decides; wrong in `SequenceRecord.decode()`, and stored wrong by Python's `add_sequence` and `add_sequence_collection`; longer sequences fixed in 0.11.1 | filed: https://github.com/databio/gtars/issues/285 (2026-12-16); the maintainer says fixed in 0.13.0 |
| G3 `enable_encoding()` on an on-disk Raw store misreads every sequence until it is reopened (2026-12-16) | not located; not gated | not filed: synthetic, met nowhere in use |

## G1 — VRS ids differ from vrs-python on deletions, repeat insertions and reference alleles

Found by the lead seat building RM271 (merged as `b41bda5`), on 19,000 real PGP-HMS alleles. VRS 2.x
normalization ends a deletion, a reference-derived (repeat) insertion and a reference allele in a
`ReferenceLengthExpression` state, not a literal sequence: vrs-python 2.3.3 does so at spec steps 2.a,
5.b and 5.c (`ga4gh/vrs/normalize.py:161-167`, `:199-203`, `:206-223`). gtars 0.10 always ends in a
literal sequence, so its ids for those alleles are not the VRS ids every other implementation mints.
SNVs and substitutions agree.

Mitigation: just-vcf writes the VRS state and the canonical JSON itself (`src/just_vcf/vrs.py`) and uses
gtars only for rolling and `sha512t24u`; its ids equal vrs-python's on the lead's 19,000 alleles.
RM271 in `docs/ROADMAP.md` records it, and `docs/LANDSCAPE.md`'s gtars row is corrected. Once gtars
has the state, `_justify` and the JSON writer shrink to calls. Not filed: desk #77 closed unanswered on
2026-11-21, so its default, not filed, is the decision.

*Upstream (2026-10-22).* Not reported (gtars' tracker searched live for "ReferenceLengthExpression" and
"vrs-python": nothing). Reproduced with a synthetic 32-base sequence and its own `SQ.` digest
(no real data): gtars 0.10.0 `normalize_allele` plus `vrs_id` against vrs-python 2.3.3 `normalize` plus
`ga4gh_identify` agree on an SNV and differ on a deletion in a T run, an insertion in that run, a
deletion with no repeat and a reference allele; vrs-python's state is a `ReferenceLengthExpression` in
all four. Where it is in gtars: the Rust model and digest know the state
(`gtars-vrs/src/models.rs:27-31`, `gtars-vrs/src/digest.rs:125-135`, checked by
`gtars-vrs/tests/vrs_compliance.rs:161-175`), but `normalize_ref` returns a start, an end and literal
bytes (`NormalizedAllele`, `gtars-vrs/src/normalize.rs:170-174`), the Python `vrs_id` and `vrs_digest` build only a literal
allele (`gtars-python/src/vrs/funcs.rs:10-41`), and the VCF batch path digests through the literal-only
fast writer (`gtars-vrs/src/vcf.rs:149-154`; `digest.rs:37-41` says it does not support the other
state). gtars main after 0.10.0 changes none of these files. **File at databio/gtars:** a VRS 2.x
normalization result (the RLE state where the spec ends in one), in `normalize_ref`, the Python API and
the VCF batch path; cite vrs-python's steps and the repro.

*Rechecked (2026-11-14).* Still true at gtars-python v0.11.2, the newest tag (2026-11-03): `NormalizedAllele` (`gtars-vrs/src/normalize.rs:170`) still carries literal bytes, the Python `vrs_id` and `vrs_digest` build only a literal allele (`gtars-python/src/vrs/funcs.rs:11`), and the VCF path digests through `allele_identifier_literal` (`gtars-vrs/src/vcf.rs:154`). Nothing on gtars' tracker. Desk #77 updated: still waiting, nothing filed by default. Again at gtars-python v0.12.0 (2026-11-20): the release touches only `ref_view_for` in `gtars-vrs/src/normalize.rs` (how a stored sequence is viewed); `NormalizedAllele` (`:170`), the literal-only Python `vrs_id` and `vrs_digest` (`gtars-python/src/vrs/funcs.rs:11`) and `allele_identifier_literal` in the VCF path (`gtars-vrs/src/vcf.rs:154`) are as they were.

*Rechecked (2026-12-16).* 0.12.0 is still the newest release. Run on it in an overlay (`uv run --with gtars==0.12.0`)
against vrs-python 2.3.3, the synthetic 32-base sequence gives what 0.10.0 gives: an SNV, an MNV and an insertion with no
repeat agree; a deletion in a T run, an insertion in it, a deletion with no repeat and a reference allele differ. For the
reference allele gtars trims the whole allele away first (start 6, end 6, empty), so its location differs as well as its
state. Read, not run: `dev` (`939eb5c4`) and `feat/vrs-rgvcf` (`2719a8f1`) still mint every id through
`allele_identifier_literal`. A public file shows the form: gnomAD v4.1.1's sites VCFs (VRS 2.0.1, vrs-python 2.2.0 by
their header) carry `VRS_Lengths` and `VRS_RepeatSubunitLengths`; v4.1's are VRS 1.3 and are no comparison. Owed under
the kit's D319: the draft, both gates, then the desk again naming #77.

*Measured and gated (2026-12-16).* On gnomAD v4.1.1's chr21:33,000,000–33,020,000, gtars 0.12.0 equals all 4,279 published
ids with a literal state (27 insertions that roll without being reference-derived among them) and none of the 5,101 with a
reference-length one (4,690 reference alleles, 300 deletions, 111 insertions). **VRS 2.1 moved the rule for
reference-derived insertions**: the repeat unit is the smallest factor that works, where 2.0 took the greatest
(ga4gh/vrs#700, merged 2026-07-15); 23 of the 111 change id with it. vrs-python 2.3.3, the newest, and our own `_justify` follow 2.0;
ga4gh/vrs-python#690 (open) moves it. The spec's computed-identifiers page also forbids "any other normalization".
Gates: docs 2026-12-16 AMEND (the fix also needs the reference allele's input location; two upstream tests pin today's),
trackers 2026-12-16 AMEND (the 2.0/2.1 rule); each claim re-run by the seat, the draft amended. Asked on desk #848 (2026-12-16), answered the same day: post this one.
Filed: https://github.com/databio/gtars/issues/282 (2026-12-16) · Last checked: 2026-12-16, closed by the maintainer as fixed in 0.12.1
Watching: https://github.com/ga4gh/vrs-python/pull/690, https://github.com/ga4gh/vrs/issues/734, https://github.com/ga4gh/vrs/pull/735 (2026-12-16, all open; no reaction given)

*Fixed upstream (2026-12-16), gtars-python 0.12.1.* nsheff closed #282 seven hours after it was posted
(https://github.com/databio/gtars/issues/282#issuecomment-7780670670; `900ab248`, `95d0f440`, PR #283) and released the fix
the same evening. `normalize_allele` takes `vrs_version` ("2.0" by default, or "2.1") and also returns
`repeat_subunit_length`, the unit of a `ReferenceLengthExpression` or None for a literal; the reference allele keeps its
span. `vrs_id` and `vrs_digest` take that value as a **required fifth argument**, which breaks older calls; `src/` calls
neither, only `normalize_allele`. `RefgetStore.compute_vrs_ids` and the HGVS path take `vrs_version` too, "1.0" to "1.3" included.
Run by the seat on 0.12.1 in an overlay: the seven synthetic cases all equal vrs-python 2.3.3's, and on gnomAD v4.1.1's
chr21:33,000,000–33,020,000 all 9,380 published ids match under "2.0", where 0.12.0 matched 4,279. Under "2.1" 9,357 match
and 23 insertions differ, as many as the 2.1 rule was found to change. just-vcf's full suite on 0.12.1, the lock's polars: 3202 passed, 86 skipped, 8 xfailed in 877.16s (0:14:37).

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
