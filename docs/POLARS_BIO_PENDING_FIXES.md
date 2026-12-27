# polars-bio: pending fixes

Behaviour of polars-bio that needs an upstream change first. Each entry notes the mitigation already in
place here. polars-bio has no inbox; filing goes to its GitHub issue tracker, and the issue reference
is recorded here once filed. The mirror under `data/interim/` (below) is a read-only clone at the
pinned revisions, for locating code paths; it is never edited and never filed into.

A watcher now follows the releases (2026-11-16, 6f06b56): the seat holds the kit's liaison role, and its
`upstream-index` watcher says a final release of polars-bio or polars on PyPI the day it is out. Each
release is read against this ledger then, without waiting for `uv.lock` to move; the start check still
compares the lock against the pin below, and a pin move still triggers the re-check pass. Trunk commits
are not watched. The first filing is P27 (polars-bio #533, 2026-12-15); since then the seat's watcher
`polars-bio-issues` says each comment and state change on the issue numbers its `skip` in
`.blueprints.toml` names (7d713b3, eeeb0bf). Each new filing's number goes to the tooling seat to add; a
filing at another repository is read by hand at each start.

Read marks, the last release read against this ledger:

- **polars-bio: 0.37.0** (read 2026-11-14, the desk sweep: P16 fixed there, P15, P17–P19, P21 and P22
  still reproduce). The lock moved to 0.37.0 with RM288 (merged 2026-11-16, `0adf89c`); P16 passed its
  repro on the lock and moved to `docs/PREVIOUS_ISSUES.md`. P1–P14 were re-run on the lock on 2026-11-17:
  all hold except P6a, which 0.37.0 narrowed to concurrent scans.
- **polars-bio: 0.38.0** (2026-11-17; read 2026-11-18, the lock stays on 0.37.0). Its notes have nothing
  for us: a progress-bar session option (#506), sequence operations (`seq` namespace, #510), a fix to the
  frames' `config_meta` cache (#505), and build changes. It moves datafusion-bio-formats to v1.17.0 and
  datafusion-bio-functions to v0.27.0. In bio-formats v1.16.1 and v1.17.0 the VCF and core crates change
  only their version (the work is FASTQ and FASTA); bio-functions v0.26.0 adds sequence kernels and
  v0.27.0 bumps bio-formats. Every repro re-run on 0.38.0 with synthetic files (polars 2.1.0): P1–P15,
  P17–P19, P21 and P22 all hold as recorded. Concurrent threaded scans (P6a) panic again with "table
  already exists"; on 0.37.0 the same race showed "No table named"; it is one race either way.
- **polars: 2.1.0.** The lock moved to 2.1.0 with RM288. What breaks us and what fixed our
  workarounds were read there: the builder re-checked each of CLAUDE.md §5's polars 1.44 quirks on 2.1.0
  and recorded the three 2.x changes the suite met. P23 was re-run on 2.1.0 (2026-11-17) and still
  holds. The release notes of py-2.0.0-rc.1, rc.2, 2.0.0 and 2.1.0 were read for levers on 2026-11-17
  (below, "Our pieces an upstream release could replace"). There is no 1.45 to 1.49. The migration guide
  (`docs/source/releases/upgrade/2.md` on polars main, the live https://docs.pola.rs/releases/upgrade/2/),
  which alone holds what changed on the 2.0 branch before rc.1, was read on 2026-12-07 by a subagent against
  `src/`, and the seat re-ran its testable claims on 2.1.0 and 1.44.2 with synthetic frames:
  - *Breaks an assumption, no failure found.* "Lazy API defaults to the streaming engine", which "does not
    guarantee row order for operations that don't require it (`unpivot`, `group_by`, joins …)". A lazy
    `how="left"` join of 50,000 rows kept the left frame's order 0 times in 5 on 2.1.0, and 5 in 5 on
    1.44.2 and with `engine="in-memory"`. The subagent read the 25 joins in lazy contexts in `src/` (of
    98 without `maintain_order`; eager joins are exempt, "Eager `DataFrame` operations are unaffected"):
    each is re-sorted on a unique key, used as a keyed lookup, or picked with `sort_by(...).first()`. A
    reading of call sites, not a proof; the suite, which passes on 2.1.0, reorders at 1,000 rows already.
    The two-major suite run thus covers both engines (a bare lazy `collect()` is in-memory on 1.x).
  - *Ours that polars now does:* the explicit `engine="streaming"` (`callset.py:148`, `:246`,
    `coverage.py:1065`, `:1069`, `loaders/vcf.py:1185`, `:1195`, `:1778`) is the default on 2.x, kept
    for 1.x.
  - *Levers, sent to the lead:* `join(..., maintain_order="left")` where a lazy left join's order matters
    (the guide's own advice; same order on both majors); one suite run on 2.1.0 under
    `POLARS_ENGINE_AFFINITY=in-memory` to expose an order dependence the reading missed. `atlas.py:142`'s
    "read_csv, not scan_csv: it decompresses a gzipped BED" is stale: `scan_csv` reads a gzipped BED on
    both majors (2 of 2 rows, synthetic).
  - *Fixed what we work around, kept for 1.x:* `explode`'s `empty_as_null`, horizontal `concat`'s
    `strict` and `truncate_ragged_lines` (all three in CLAUDE.md §5); "Automatically disable
    `raise_if_empty` when `has_header=False` and `schema` is given", the reason for `except NoDataError`
    at `atlas.py:154` and `coverage.py:482`; "Treat labels outside an `Enum` as absent in `is_in()`"
    (an Enum's `is_in(["zz"])` raises `InvalidOperationError` on 1.44.2, answers `False` on 2.1.0).
  - The `Int128` supertype for signed integers with `UInt64`: no mix found among the count columns
    (`consensus.py`, `atlas.py`); other columns not searched. Everything else in the guide is nothing for
    us (Decimal, SQL, Map and extension dtypes, struct casts, the removed-API table, among 57 sections).
- **polars: 2.2.0** (2026-11-24; read the same day, the lock stays on 2.1.0). #30430 "Mark Expr.replace with
  literal as elementwise" (merged 2026-10-29, fixing #30404) makes `replace` and `replace_strict` with a
  mapping stream: P23 is fixed there (below). The whole suite run on it through an overlay
  (`uv run --with polars==2.2.0`, opt-in variables empty): 39 failed, 2,902 passed, 78 skipped, 8 xfailed,
  every failure P24 (below), a polars regression in `tests/test_karyotype.py`; `tests/test_spill_streams.py`'s
  flip test fails as meant and was left out. `join_where` with an equality is still an inner join with no
  IEJoin (synthetic probe; #30612 only speeds IEJoin itself). The lock cannot take 2.2.0 yet anyway:
  polars-bio 0.38.0 requires `polars>=1.40.0,<2.2`, and its main says the same (just-dna-compiler's
  liaison, 2026-11-24 18:20Z). Their PR #527 raises the bound to `<2.3`: merged on master 2026-12-22 (`c8cd4f5`), waiting for a release after 0.38.0.

Fellow liaisons (the role's outbound step: poll them before a filing): none on this machine stands on
polars-bio (checked 2026-11-16). just-prs and just-dna-lite lock it and run no seats; the seated
repos with a liaison (just-dna-compiler, just-dna-registry, just-module-creator, the kit) do not
lock it. So the five drafts on desk #161 would have gone up alone; #161 closed unanswered on 2026-11-26 and nothing was posted.

A report filed upstream opens with a line saying an AI agent wrote it and the account holder reviewed
it before posting (the kit's liaison role, from its sysadmin role's "AI disclaimer in top, not
bottom"). The drafts on desk #161 predate the rule; the line was to be added before posting, and the desk
question said so (2026-11-16). #161 closed on its default (2026-11-26): none were posted.

polars-bio reads VCF through two layers it does not own in-repo: `datafusion-bio-formats` (the table
provider, same org) and a biodatageeks fork of `noodles` (the parser). An entry names the layer the
defect lives in, because that is where it has to be filed.

## Our pieces an upstream release could replace

The liaison role's register: a piece built here because an upstream lacked something, against the
release that now has it. Each claim was checked against the release notes and our code, and run on
polars 2.1.0 with synthetic frames (2026-11-17). Neither piece can be replaced while the floor still
admits polars 1.x (RM288 keeps 1.x for consumers such as just-prs). Both go to the lead when that
changes.

| Ours | Theirs, since | What replacing ours costs |
|---|---|---|
| `schema.canonical_chrom_expr` (`src/just_vcf/schema.py:413`): `map_batches` + `replace`, because `replace(mapping)` falls back to the in-memory engine (P23) | **polars 2.2.0, #30430: plain `replace(CONTIG_ALIASES)` streams, no fallback node (2026-11-24), the simplest replacement.** Before it, polars 2.0.0, #29605 "Lower gathering from literal as elementwise": `pl.lit(Series(values)).gather(col.cast(pl.Enum(keys), strict=False).to_physical())`, coalesced with the column. It gives `replace(CONTIG_ALIASES)`'s values, nulls and unknown names included, and has no fallback node. The `Map` dtype (2.0.0-rc.2 #28984, #29296) is a second route; its `map.get(expr)` is unverified | small. It drops a Python callback per batch; `map_batches` already streams. A 2.x-only expression |
| `loading._spill_files` / `canonical_parts` (`loading.py:545`, `:604`): sink unsorted, then sort one part at a time, because a global sort held 11 GB | polars 2.0.0, #29657 "Add streaming (out-of-core) sort", #29741 on by default at 80 % of RAM, #29734 a 64 GB disk budget; 2.1.0 #30268 and #30297 sort-spill memory fixes | a measured trial first. The sort's key, `replace_strict(CONTIG_RANK)` (`schema.py:433`), is a fallback node on 2.1.0 and streams on 2.2.0 (#30430; a sort keyed on it shows no fallback node), so on 2.2.0 it needs no other form. `canonical_batches` (`loading.py:579`) also reads the parts one group at a time for `resolve_ref`, `normalize` and liftover. Where polars spills by default is unverified (the large caches belong on `/data`) |

Read and found nothing for us: `join_where` with an equality is still planned as a filtered cross join
(#29218 only fuses the filter into the join). No entry makes `replace` or `replace_strict` stream (#29535
only parallelises the fallback). `sink_*` partitioning entries cover Iceberg only. No entry touches
`tab_fields` or `vrs._EQUAL_HEIGHTS`. #29658 "Raise on ragged rows" is the refusal `tab_fields` works
around, not a cure. 2.1.0 #29783 drops a streaming as-of join's memory when it is done, which may lower
what `intervals.py:49` holds; not measured.

## Upstream status sweep (2026-09-30)

Every entry below carries an *Upstream* block from one sweep: all issues and PRs, open and closed, of
polars-bio (153 issues, 320 PRs), datafusion-bio-formats (80, 178) and zaeleus/noodles (291 issues),
plus the docs, docstrings, `openspec/` designs and source of each. None of the nine is reported in any
of those trackers, and no upstream non-goal covers any of them. Nothing was filed.

P10–P14 and the harvest section at the end come from the same day's read-only sweep of the consumer
siblings (`../just-prs`, `../just-dna-lite`, `../just-dna-format`) for polars-bio notes and workarounds,
each re-checked on 0.36.0 the same way.

The mirror is under `data/interim/` (git-ignored), for grepping:

| Path | What | Pinned at |
|---|---|---|
| `polars-bio/` | full clone, docs in `docs/` | tag `0.37.0` (`d142e6b`, 2026-11-07), the release `uv.lock` pins; `diff` against the installed wheel is clean (moved from 0.36.0 on 2026-11-29) |
| `datafusion-bio-formats/` | full clone | tag `v1.15.0` (`a754d55`), the one polars-bio 0.37.0 pins |
| `noodles/` | biodatageeks fork, full history; remote `upstream` = zaeleus/noodles | `42a3c01`, the rev datafusion-bio-formats pins; 21 commits on `noodles-0.113.0` (`fe2b112`); moving it means re-extracting `READER_DEFINITIONS` (P22) |
| `opendal/` | apache/opendal, full clone (remote reads: s3, gcs, azblob, http) | `1755db1`, the rev datafusion-bio-formats pins; main, 279 commits after `v0.55.0`, not a release |
| `bigtools/` | biodatageeks fork; remote `upstream` = jackh726/bigtools | `0d7a572`, the rev polars-bio's `Cargo.lock` pins; 17 commits on upstream `b1fd283` |
| `datafusion-bio-functions/` | full clone, LFS files left as pointers | tag `v0.24.0` (`44435df`), the one polars-bio 0.37.0 pins |
| `hts-specs/` | `VCFv4.2.tex`, `VCFv4.3.tex`, `VCFv4.5.tex` | samtools/hts-specs master |
| `vcf-zarr-spec/` | sgkit-dev/vcf-zarr-spec, `vcf_zarr_spec.md` (2026-12-24, for P30–P33) | HEAD `6261fc5` is spec 0.5; the reader targets 0.4, cited at `306dbfc`, the last commit before the 0.5 bump |
| `polars-bio-issues/*.json` | tracker dumps; `q.py '<regex>' [file…]` greps title and body | 2026-11-29 |

Refresh a dump with `gh issue list -R biodatageeks/polars-bio --state all --limit 1000 --json
number,title,state,body,labels,closedAt,createdAt,url > issues.json` (likewise `gh pr list`, and the
other two repos). The dumps hold bodies only; a maintainer's "by design" usually lives in the comments,
so read `gh api repos/<owner>/<repo>/issues/<n>/comments` for any hit before relying on it.

## Verdicts at a glance (2026-09-30)

| Item | Verdict | File at |
|---|---|---|
| P1 undeclared keys dropped | real bug, `physical_exec.rs:1849` `continue` | datafusion-bio-formats |
| P2 `##fileformat` not first | **our doc was wrong** — spec says "must be the first line" (`VCFv4.5.tex:142`); refusal is correct | don't file |
| P3 SV `end` one short | real bug in noodles `variant_end` (`record.rs:104`); spec example confirms END = POS+\|SVLEN\|; negative SVLEN also errors | zaeleus/noodles |
| P4 leading `\|` dropped | noodles parses it; dbf discards it (`if !first`, `:1861`/`:2497`) | datafusion-bio-formats |
| P5 `fmt_DP` vs `DP` | intended (dbf #160, pb #354), undocumented for users; related open: pb #394, dbf #258 | polars-bio (docs) |
| P6a "table already exists" | narrowed in 0.37.0: each collect now takes its own lease; concurrent scans still race, the scan-time lease covers Cool/MSA only (`io.py:5340`) | polars-bio |
| P6b (new) | `register_vcf` returns 0-based despite 1-based docstring + global; reproduced 99 vs 100 | polars-bio |
| P7 no `format_fields`/`samples` | never existed; `register_bcf` got them in #435 — ask parity; filed #537, spec approved, PR #557 (2026-12-24) | polars-bio |
| P8 backslash in header | spec-correct strictness | low priority, don't file |
| P9 POS 0 | noodles `None` by design (noodles #343); dbf turns it into the failure | datafusion-bio-formats |
| P10 FORMAT `Number=LA/LR/LG/P/M` | spec-legal 4.5 header refuses the file; pinned noodles fork parses none; zaeleus master parses only `P` (since 0.91.0) | zaeleus/noodles (LA/LR/LG/M); dbf fork bump (P) |
| P11 FILTER `.` read as `""` | intended-ish, undocumented; "not applied" becomes a value | polars-bio (docs), low |
| P12 multi-allelic ALT joined with `\|` | intended (dbf #252), documented only in the dbf README | polars-bio (docs), low |
| P13 `write_vcf` drops undeclared columns | works through `set_source_metadata`; the account holder's own #351, closed as answered; related open pb #474 | don't file |
| P14 fork after a polars-bio call hangs the child | inherent to native thread pools (plain Polars hangs too) | polars-bio (docs), low |
| P15 haploid no-call GT `.` read as null (2026-10-22) | noodles maps `.` to missing before its GT parser; dbf writes null, same as no GT | not filed: desk #161 closed on its default (2026-11-26); datafusion-bio-formats if that changes |
| P17 `depth()` wraps past 32,767 (2026-10-24) | an `i32` count cast `as i16` into an Int16 column | not filed: desk #161 closed on its default (2026-11-26); datafusion-bio-functions if that changes |
| P18 `depth()` block mode drops a run that reaches a contig's last base, 1-based only (2026-10-24) | the end marker of a 1-based read lands one past the dense array | not filed: desk #161 closed on its default (2026-11-26); datafusion-bio-functions if that changes |
| P19 `depth()` block mode builds every contig's batches before emitting (2026-10-24) | `merge_dense_results` fills one queue for the whole file | not filed: desk #161 closed on its default (2026-11-26); datafusion-bio-functions if that changes |
| P20 an indexed BAM `depth()` reads the file twice (2026-10-24) | seen on real 30x BAMs, not reproduced on a 12 MB synthetic one | unconfirmed |
| P21 a scalar INFO/FORMAT value that fails to parse is refused without its key (2026-10-25) | noodles parses scalars inside its iterator and drops the key with the error; dbf wraps it bare, while its list paths name the key | not filed: desk #161 closed on its default (2026-11-26); datafusion-bio-formats if that changes |
| P22 an undeclared key's bad value fails the scan though the key is dropped; an unparsable GT fails it too (2026-10-26) | the first: noodles reads an undeclared reserved key by its reserved type, and dbf parses every key before it drops the undeclared ones; the second is dbf's stated choice | not filed: desk #161 closed on its default (2026-11-26); datafusion-bio-formats (the first, with P21) if that changes; the second by design |
| P23 `replace` with a mapping holds every column of a streaming sink (2026-10-26) | polars, not polars-bio: `replace` and `replace_strict` run as a columnar function the streaming engine does not split; fixed in polars 2.2.0 (#30430), the lock on 2.1.0 | nothing to file; the #24393 comment is moot |
| P24 a filter mask built on `concat_list` of a literal and an all-null list panics a grouped `median` (2026-11-24) | polars 2.2.0 regression, not polars-bio; 2.1.0 is fine; the likely change (#30604, a dedicated `concat_list` kernel) is not read | reported by another user as pola-rs/polars #31086 (likely the same defect); fix #31088 open; re-run at the next polars release |
| P25 two header lines of one non-reserved key sharing an ID (`##GATKCommandLine=<ID=ApplyVQSR,…>` twice) refuse a VCF 4.2 file (2026-12-07) | noodles applies VCF 4.3's unique-ID rule to every version and leaves duplicates to the caller by design (noodles #314, closed 2026-10-28); dbf reads the header with noodles' strict `read_header` and has no fallback; the error also drops the ID | not filed: asked on desk #624 (2026-12-07); datafusion-bio-formats if filed |
| P26 a new progress bar raises `Set changed size during iteration` when the GC finalizes an unclosed one inside `_get_free_pos` (2026-12-12) | tqdm, not polars-bio: a finalizer re-enters tqdm's reentrant lock on the same thread and its `remove` commits the WeakSet's deferred removals mid-iteration; polars-bio never closes its row bars, so their removal rides on finalizers | filed 2026-12-16: https://github.com/tqdm/tqdm/issues/1987 and https://github.com/biodatageeks/polars-bio/issues/534 |
| P27 the PyPI x86_64 wheels need AVX2, so `import polars_bio` dies with SIGILL on an older CPU (2026-12-15) | `publish_to_pypi.yml:206` builds them with `-Ctarget-cpu=skylake`, while the Bioconda recipe clears the flag as wrong for a redistributable package; just-vcf imports polars-bio at module top, so it dies too | filed: https://github.com/biodatageeks/polars-bio/issues/533 (2026-12-15) |
| P28 a text VCF over HTTPS registers, then panics on collect (2026-12-16) | dbf's scan has no HTTP arm (`unimplemented!`), though its header reader does | not filed, not drafted; datafusion-bio-formats |
| P29 a `.pvar` REF or ALT of `.` refuses the whole PLINK 2 fileset (2026-12-24) | dbf's `.pvar` parser refuses a lone `.` (`pvar.rs:647`, `:655`); plink2's reader takes it as a missing allele in a biallelic row | not filed: synthetic only, held behind dbf's real reports (desk #848's rule); datafusion-bio-formats |
| P30 VCF Zarr: a row with no filter flag set reads as `PASS` (2026-12-24) | dbf's zarr reader renders an all-false `variant_filter` row `PASS` (`zarr/arrays.rs:270`); the spec says all-false means no filter applied, `PASS` has its own column | not filed: synthetic only, held behind dbf's real reports (desk #848's rule); datafusion-bio-formats |
| P31 VCF Zarr: missing and fill sentinels read as values, not null (2026-12-24) | dbf's zarr reader appends raw values (`zarr/arrays.rs:1349`, `build_primitive_list_array`): an integer `-1`/`-2` reads as a number, a float sentinel as NaN; the VCF reader gives null for `.` | not filed: synthetic only, held behind dbf's real reports (desk #848's rule); datafusion-bio-formats |
| P32 VCF Zarr: the frame's header metadata has no contigs (2026-12-24) | dbf's zarr schema metadata (`zarr/schema.rs:251-263`) carries version, coordinate system and samples, never `contig_id`/`contig_length`; `scan_vcf` gives them from `##contig` | feature request, not filed; held with P30; datafusion-bio-formats |
| P33 VCF Zarr: a store without `vcf_meta_information` reports `VCFv4.3` (2026-12-24) | `zarr/schema.rs:492` defaults the version; the spec makes the attribute optional and states no default | intended, undocumented; not filed alone, rides with P32 |
| P34 PLINK 2: a scan holds the parsed `.pvar` twice, and a site list cannot reach the reader (2026-12-25) | polars-bio keeps PGEN's scan-time registration (`io.py:5355`) beside each collect's own (`io.py:4953`), each a whole `PvarTable` (`fileset.rs:300`); dbf's exact filters have no OR and test IN by a linear scan of the list per variant at plan time (`filter.rs:127`, `table_provider.rs:220`) | not filed; polars-bio (the registration) and datafusion-bio-formats (the filters) |

## Verdicts by kind (2026-09-30)

The same items, split by what they ask of upstream. An item sits in the first table that fits it. The
*Ours* column is the work we carry whatever upstream does, in `src/just_vcf/loaders/vcf.py` unless
another path is named.

### Bugs: upstream contradicts the spec or its own docs

| Item | Defect | Owner | Ours |
|---|---|---|---|
| P1 | undeclared FORMAT/INFO keys dropped without a word; the spec only says "should" declare | datafusion-bio-formats | declare them in a rewritten copy, warn (done) |
| P3 | symbolic SV `end` = POS+SVLEN−1; negative SVLEN errors | zaeleus/noodles | compute `end` ourselves (done) |
| P4 | leading GT phase indicator discarded after noodles parsed it | datafusion-bio-formats | withhold `phased[0]` and `source_gt` on 4.4+, warn (done) |
| P6a | concurrent collects of one VCF panic on the stem-named table | polars-bio | register once under a unique name (done) |
| P6b | `register_vcf` returns 0-based starts; docstring and global setting say 1-based | polars-bio | convert `start` and check the first record (done) |
| P9 | a spec-legal POS 0 record fails the whole scan | datafusion-bio-formats | re-read without POS 0 rows, count them (done) |
| P10 | spec-legal FORMAT `Number=LA/LR/LG/M` refuses the whole file | zaeleus/noodles | `Number=P` read through a copy declaring `Number=.`, warned (`8b72a46`, text VCF only); **none yet** for LA/LR/LG/M or for BCF |
| P15 | a haploid no-call GT `.` reads as null, the same as a sample with no GT | datafusion-bio-formats | a no-call block for CGI VCFs only (`518f796`); elsewhere `gt`, `gt_alleles`, `source_gt` stay null |
| P17 | `depth()` returns a depth over 32,767 wrapped negative; mosdepth and samtools count in 32 bits | datafusion-bio-functions | a negative depth is left out of its window and counted in a warning (`coverage.py`) |
| P18 | 1-based `depth()` in block mode emits nothing for a run of coverage that reaches a contig's last base; 0-based and per-base mode count it | datafusion-bio-functions | per-base mode, folded into windows here (`coverage.py`) |
| P22 | a key the scan drops for being undeclared (P1) still fails the whole scan when its value does not parse as the type the spec reserves for its name | datafusion-bio-formats | under 4.3+ the copy declares every undeclared reserved key `Number=.` and skips it (`c5daa78`, `READER_DEFINITIONS`); a Flag written with a value still fails, refused by name where read ahead (`b191114`) |
| P25 | a VCF 4.2 header with two lines of one non-reserved key sharing an ID is refused whole; 4.2 has no unique-ID rule, and htslib keeps the first line silently (noodles #314) | datafusion-bio-formats | the header-refused retry onto a structural copy (`loaders/vcf.py:1213` `_register`, P8's), which drops the lines; the copy holds every sample (F36) |
| P26 | `_get_free_pos` iterates `_instances` under a reentrant lock, so a bar's finalizer run by the GC inside the loop mutates the set on the same thread; seen once in a suite run | tqdm | none yet; `TQDM_DISABLE=1` before tqdm's import, or `pb.set_progress_bar(False)` on 0.38.0, takes the trigger away (the lead's call) |
| P29 | a biallelic `.pvar` REF or ALT of `.`, plink2's missing allele code, refuses the whole fileset | datafusion-bio-formats | none yet: RM358's loader is unreleased; its test pins the refusal (RM360) |
| P30 | a VCF Zarr row with no filter flag set reads as `PASS`, so PASS and FILTER `.` cannot be told apart | datafusion-bio-formats | RM359's loader counts the flags itself and withholds a `PASS` it cannot place (`loaders/vcf_zarr.py` `filter_flag_counts`, `_pass_reading`; unreleased) |
| P31 | VCF Zarr missing and fill sentinels come through as values (`-1`, `-2`, NaN), where the VCF reader gives null | datafusion-bio-formats | RM359's loader nulls the sentinels itself (unreleased); the NaN payloads survive into the frame, so missing and fill can be told apart by bits |

### Feature requests: works as designed, we want more

| Item | Ask | Owner | Ours |
|---|---|---|---|
| P7 | `format_fields` and `samples` on `register_vcf`, as `register_bcf` has | polars-bio | call private `SQL._register_variant` (done; breaks on upgrade) |
| P6b | `use_zero_based` on `register_vcf`, as `register_bcf` and `register_vcf_zarr` have (same issue as the bug fix) | polars-bio | as above |
| P10 | move the noodles fork past 0.91.0, which parses `Number=P` | datafusion-bio-formats | as above |
| P19 | block-mode `depth()` emits contig by contig, as per-base mode does (22.6 GB peak on a 27 GB BAM against per-base mode's 13.3 GB) | datafusion-bio-functions | per-base mode (`coverage.py`) |
| P13 | warn or refuse when `write_vcf`/`sink_vcf` drop an undeclared column; see open pb #474 | polars-bio | nothing until we write VCF through polars-bio |
| P26 | close each processed-rows bar when its stream ends (`io.py:5020`, `range_op_io.py:161`, `utils.py:102`, `pileup_op.py:195`), so none waits for a finalizer | polars-bio | as above |
| P27 | an x86_64 wheel that runs without AVX2 (a lower target, or a compat variant as polars has), and a CPU check before the native import | polars-bio | none, by the person's decision (RM315): "wait for them to accept/reject, do not build WA" |
| P32 | a VCF Zarr store's contigs (`contig_id`, `contig_length`) in the frame's header metadata, as `scan_vcf` gives `##contig` | datafusion-bio-formats | RM359's loader reads both arrays itself (`loaders/vcf_zarr.py` `contigs`; unreleased) |
| P33 | no version stated where the store states none, instead of `VCFv4.3` | datafusion-bio-formats | RM359's loader reads `fileformat` from the attribute itself |
| P21 | name the key in every INFO/FORMAT parse error, as the list-valued paths already do | datafusion-bio-formats | the retry without a named key (`loaders/vcf.py:262`, `:609`); a keyless refusal still refuses the file |
| P34 | lease PGEN's scan-time registration as Cool's is (or share one parsed fileset between a scan and its collects); test a pushed IN with a hash set; a way to select variants by (chrom, start) pairs, so a site list reaches `VariantSelection` and only those records are read | polars-bio; datafusion-bio-formats | RM372: one scan-side pass, a site list met by a join after the scan (`loaders/pgen.py` `restrict`), CLAUDE.md §5's rule against `is_in` on a scan; the floor and the full decode stay |
| P23 | `replace` and `replace_strict` streamed batch by batch, as an elementwise map is | pola-rs/polars | `schema.canonical_chrom_expr` maps per batch (`map_batches(..., is_elementwise=True)`, `85dcebd`); `tests/test_spill_streams.py` flips when polars streams it, and does on 2.2.0 |
| P24 | a grouped `median` over a column filtered by a `concat_list` mask must not panic when the list column is all null | pola-rs/polars (#31086, another user's; fix #31088 open) | none yet: the lock stays on polars 2.1.0; `karyotype.measure` (`karyotype.py:951`, `sequence_alt`) panics on 2.2.0 |
| P5 | document the `fmt_` rename, and that one sample gives flat columns while several give a `genotypes` struct | polars-bio (docs) | map columns by the header's own namespace (done) |
| P11 | document that FILTER `.` reads as `""` | polars-bio (docs) | `""` → null (done, `:455`) |
| P12 | document that multi-allelic ALT is joined with `\|` | polars-bio (docs) | split on `\|` (done, `:390`) |

### Ours: the input or the platform, nothing to ask upstream

| Item | Why it is ours | Ours |
|---|---|---|
| P2 | a late `##fileformat` makes the file invalid (`VCFv4.5.tex:142`) | reorder the header, warn (done) |
| P8 | an unescaped backslash in a quoted header value is invalid (`VCFv4.5.tex:174`); a lenient noodles mode would be a nice-to-have, not a filing | retry on a stripped header, warn (done) |
| P14 | no native thread pool survives `fork()`; plain Polars hangs the same way | never fork after polars-bio runs; use `spawn` (nothing in `src/` forks today) |

## P1 — INFO and FORMAT keys missing from the header are dropped silently

Seen with polars-bio 0.36, while declaring the VCF formats (2026-09-29). A key that a row uses but the
header does not define is dropped without a warning, GT included. A header repaired or synthesised by
just-vcf (the `vcf_no_meta` and `freebayes_varscan2_keyvalue` formats) must define every key the rows
use, or the genotypes vanish.

Mitigation: the VCF loader declares every carried FORMAT key, and INFO `END` and `SVLEN`, that the rows
use without a declaration, in a rewritten copy of the file, and says so in `Loaded.warnings`
(`loaders/vcf.py`, `readable_path`); the other undeclared keys the first rows use are listed in
`facets.dropped_fields`. `vcf_no_meta` loads this way (2026-10-22). Not filed.

*Upstream (2026-09-30).* Not reported anywhere. The drop is in datafusion-bio-formats
`bio-format-vcf/src/physical_exec.rs:1849`: the column index is built from the header, and a row key
not in it hits `else { continue; }`. The spec says the format of each INFO key "should be specified in
the meta-information" (`VCFv4.5.tex:437`), so an undeclared key is tolerated, not invalid, and dropping
it without a word is a defect. **File at datafusion-bio-formats:** warn with a per-key count, or read
the key as String.

*Rechecked (2026-11-17), on the lock: polars-bio 0.37.0, polars 2.1.0, synthetic files.* Still true: an undeclared INFO key and an undeclared FORMAT key are both dropped without a word.

*Revalidated (2026-12-16), polars-bio 0.38.0 (dbf v1.17.0; `master` `40dccdb` has the same reader code).* Holds. INFO is dropped at
`physical_exec.rs:774` (an `if let` with no else), FORMAT at `:1888` and `:2517`; the `continue` cited above is the FORMAT path only.
dbf PR #297 (the maintainer's, 2026-12-14, open) gives undeclared FORMAT keys a column and leaves INFO as it is, so the
draft asks for INFO alone. Public sample: PGP-HMS hu297A5D's freeBayes+VarScan2 VCF, which shows the trait and is not the
recorded origin. Draft: `docs/upstream_drafts/P1.md`.

Gates: docs 2026-12-16 amended, trackers 2026-12-16 amended
Filed: https://github.com/biodatageeks/datafusion-bio-formats/issues/298 (2026-12-16, on the person's "Post all") · Last checked: 2026-12-16, open, just posted

## P2 — Headers that do not start with `##fileformat` are refused

Seen with polars-bio 0.36. A VCF whose meta lines are sorted (`##fileformat` on line 199), or that has
only a `#CHROM` line, is refused. The sniffer recognises both (`vcf`, `vcf_no_meta`); the loader will
need to reorder or synthesise the meta block before handing the file over.

Mitigation: the VCF loader rewrites the header with `##fileformat` first and warns.

*Upstream (2026-09-30).* **Not upstream's bug; do not file.** The spec requires the line first: "A
single `fileformat' line is always required, must be the first line in the file" (`VCFv4.5.tex:142`,
same in 4.3), and again "with the exception of ##fileformat which must come first" (`:2804`). The
refusal is noodles' `MissingFileFormat` (`noodles-vcf/src/header/parser.rs:263`), which reads the first
line as the file format and nothing else. Such files are invalid, and repairing them is our job. An
earlier version of this entry said the spec allows `##fileformat` later; it does not.

*Rechecked (2026-11-17), on the lock: polars-bio 0.37.0, polars 2.1.0, synthetic files.* Unchanged: a header whose first line is not `##fileformat` is refused (`missing fileformat`), as the spec requires.

## P3 — `end` for a symbolic SV is one short

Seen with polars-bio 0.36 (2026-09-30). `<DEL>` with `SVLEN=30` at POS 200 gives `end=229`. VCF 4.5
computes END for a symbolic SV as `POS + SVLEN` (230), because POS is the base before the event.

Mitigation: the loader computes `end` itself (docs/SCHEMA.md, Decision 6). Not filed.

*Upstream (2026-09-30).* Not reported anywhere (zaeleus/noodles #343 and #346 touch SVLEN and END but
are different bugs). The arithmetic is noodles' `variant_end` (`noodles-vcf/src/variant/record.rs:75`):
for VCF ≥ 4.5 it takes `max(len(REF), max SVLEN, max LEN)` and returns `start + len - 1` (`:104`),
treating SVLEN as if it counted from POS. The spec's own example says otherwise: `2 321682 T <DEL>
END=321887;SVLEN=-205` (`VCFv4.2.tex:521`), so END = POS + |SVLEN|. VCF < 4.5 files take INFO/END
instead, so the bug only shows on 4.5. The same function converts SVLEN with `usize::try_from` (`:167`),
so a negative SVLEN, which the spec says to read as its absolute value, is an error there.
datafusion-bio-formats calls it unchanged (`physical_exec.rs:834`). **File at zaeleus/noodles**, the
fork's upstream; both points belong in one issue.

*Rechecked (2026-11-17), on the lock: polars-bio 0.37.0, polars 2.1.0, synthetic files.* Still true: `<DEL>` with `SVLEN=30` at POS 200 gives `end=229`.

*Revalidated (2026-12-16), polars-bio 0.38.0 (dbf v1.17.0), synthetic and public files.* Holds: `<DEL>` with `SVLEN=30` at
POS 200 ends at 229, and with `SVLEN=-30` the scan panics (dbf's `.unwrap()` on noodles' error, `physical_exec.rs:873`).
A third case, new here: `<INS>` with `SVLEN=30` ends at 229 where htslib 1.24 gives 200, since noodles counts inserted
bases as reference, so a plain +1 would make `<INS>` worse. just-vcf's `end_pos` is right in all three (230, 230, 200).
`variant/record.rs:75-106` and `:149-193` are the same on zaeleus master (`640f4f2`). No duplicate. Draft, for
zaeleus/noodles: `docs/upstream_drafts/P3.md`; its public files are stand-ins, not where it was found.

Gates: docs 2026-12-16 amended, trackers 2026-12-16 amended
Filed: https://github.com/zaeleus/noodles/issues/539 (2026-12-16, on the person's "Post all") · Last checked: 2026-12-19, closed as fixed by zaeleus on 2026-12-16 (`c87b600d`, "Use absolute value of INFO SVLEN in variant end calculation"; also `e02d6e14`, `3bf768c8`), in noodles 0.122.0 (2026-12-17); it reaches us only when datafusion-bio-formats moves its noodles fork past it

## P4 — The leading phase indicator of a GT is dropped

Seen with polars-bio 0.36 (2026-09-30). `|0/1/2` comes back as `0/1/2`. Since VCF 4.4 the first phase
indicator is optional and meaningful: `|0/1/2` says the first allele is phased. Dropping it loses that.

Mitigation: for VCF 4.4+ files the loader withholds `phased[0]` and `source_gt`, with a warning; older
files cannot carry a leading indicator. Reading raw GT text would restore both. Not filed.

*Upstream (2026-09-30).* Not reported anywhere. noodles parses it correctly: the first allele's phasing
is the explicit leading indicator when present, else the implicit one (`/` if any separator is `/`,
`|` otherwise; `noodles-vcf/src/record/samples/series/value/genotype.rs:33`, spec
`VCFv4.5.tex:614`). datafusion-bio-formats throws it away when it rebuilds the string: `if !first`
skips the first allele's phasing (`physical_exec.rs:1861` and `:2497`). It could write the leading
indicator exactly when it differs from the implicit one, which reproduces the source for every valid
GT. **File at datafusion-bio-formats.**

*Rechecked (2026-11-17), on the lock: polars-bio 0.37.0, polars 2.1.0, synthetic files.* Still true: `|0/1/2` reads back as `0/1/2`.

*Revalidated (2026-12-16), polars-bio 0.38.0 (dbf v1.17.0; `master` `40dccdb` has the same reader code).* Holds, and the other way round too:
`/0|1` reads `0|1`, which phases an allele the source left unphased. `physical_exec.rs:1900`, `:2536`. No duplicate. Synthetic only: no
PGP-HMS VCF declares 4.4. Draft: `docs/upstream_drafts/P4.md`.

Gates: docs 2026-12-16 amended, trackers 2026-12-16 amended
Filed: https://github.com/biodatageeks/datafusion-bio-formats/issues/304 (2026-12-16, on the person's "Post all") · Last checked: 2026-12-22: closed by the bot, the fix released in datafusion-bio-formats v1.17.3 (the crate), not yet in a polars-bio release (0.38.0 is still the newest); the bot's datafusion-bio-formats PR #309 and polars-bio PR #543 merged 2026-12-20. Our mitigation stays until the lock moves past the polars-bio release that carries it

## P5 — Whether a column is INFO or FORMAT depends on what else the header declares

Seen with polars-bio 0.36 (2026-09-30), with one sample. When INFO and FORMAT both declare `DP`, the
columns are `DP` (INFO) and `fmt_DP` (FORMAT). When only FORMAT declares it, FORMAT/DP is `DP`. The
same column name means different quantities in different files.

Mitigation: the loader maps keys by the header's namespace, read by its own header parser
(docs/SCHEMA.md, Decision 3). Not filed.

*Upstream (2026-09-30).* **Intended; a documentation gap, not a bug.** The rename was added on purpose
in datafusion-bio-formats PR #160 and polars-bio PR #354 ("handle INFO/FORMAT column name collision in
single-sample VCFs"). It is documented nowhere a user reads: the `scan_vcf` docstring says
single-sample FORMAT fields are top-level columns such as `GT` and `DP` and does not mention `fmt_`.
`docs/developers.md:444` documents Arrow field metadata (`bio.vcf.field.field_type`) that tells the two
apart, but polars-bio PR #464 notes that Polars strips field metadata, so a frame cannot carry it; only
`describe_vcf` or a header parse can. Related open items: polars-bio #394 (per-sample columns, raises
INFO/FORMAT collisions for the multi-sample case; no maintainer position yet) and datafusion-bio-formats
#258 (an INFO field named like a core column breaks the schema). If filed, ask polars-bio for the rename
rule in the `scan_vcf` docstring.

The shape also depends on the sample count, checked on 0.36.0 with INFO/DP and FORMAT/DP declared: one
sample gives flat `DP` and `fmt_DP`, two samples give INFO `DP` plus a nested `genotypes` struct holding
FORMAT/DP. just-dna-lite (`just-dna-pipelines/.../io.py`, ~L255-280) still drops a FORMAT field whenever
INFO declares the same key, a workaround for a `DuplicateQualifiedField` error around polars-bio 0.19;
on 0.36.0 that workaround only loses data.

*Rechecked (2026-11-17), on the lock: polars-bio 0.37.0, polars 2.1.0, synthetic files.* Unchanged: with INFO and FORMAT both declaring `DP`, one sample gives `DP` and `fmt_DP`.

## P6 — `scan_vcf` registers a stem-named table on every run, and `register_vcf` ignores the coordinate setting

Seen with polars-bio 0.36 (2026-09-30). Two scans of one file in one plan, or `pl.collect_all` over two
frames from it, panic with `The table <stem> already exists`. A named `register_vcf` avoids it, but
returns 0-based half-open `start` where `scan_vcf(use_zero_based=False)` returns 1-based.

Mitigation: `loaders/vcf.py` `scan` registers once per source under a unique name (ported from
just-prs) and converts `start`, checking the first record against the file. Not filed.

*Upstream (2026-09-30).* Two defects, neither reported.

(a) The race. Reproduced on 0.36.0: `pl.collect_all` over two `scan_vcf` frames of one file panics
with `Failed to register VCF table: Execution("The table t already exists")`. polars-bio already has
the fix, for other formats: `_lazy_scan` registers under a per-collect `_pb_<fmt>_collect_<uuid>` lease
(`polars_bio/io.py:5010`), but only for Cool, Stockholm, A2M and A3M. VCF still re-registers under the
stem name. The lease came in with Cooler support (PR #446) and its description gives no reason for
leaving the other formats out. **File at polars-bio:** extend the lease to VCF (and the other
file-backed formats).

(b) The coordinates. `register_vcf` has no `use_zero_based` parameter, unlike `register_bcf` and
`register_vcf_zarr`. `SQL._register_variant` builds `VcfReadOptions` without `zero_based`
(`polars_bio/sql.py:211`), so the Rust default `zero_based=true` (`src/option.rs:389`) wins over the
global `datafusion.bio.coordinate_system_zero_based`, which is `false`. The docstring promises "the VCF
reader uses 1-based coordinates", and PR #263 made 1-based the global default. Reproduced: a record at
POS 100 comes back `start=99` from `register_vcf` and `start=100` from `scan_vcf`, with the global
option `false`. **File at polars-bio:** pass the resolved global setting and add `use_zero_based`.

just-prs carries the same two workarounds (a lock around a named `register_vcf` and `+1` on `start`,
`src/just_prs/vcf.py:37-63`, test `tests/test_vcf.py:98`); its commit `c424bec` (2026-07-17) is the
earliest dated record of both symptoms.

*Rechecked (2026-11-17), on the lock: polars-bio 0.37.0, polars 2.1.0, synthetic files.* (a) Narrowed. `pl.collect_all` over four `scan_vcf` frames of one file no longer panics (30 runs): 0.37.0 registers every collect under its own `_pb_<fmt>_collect_<uuid>` lease, for every format (`polars_bio/io.py:4953-4970`). Concurrent `scan_vcf` calls from threads still race: eight threads scanning one file failed in 10 of 10 runs with `Failed to register table: Error during planning: No table named '<stem>'`. Schema discovery in `_read_file` takes a per-scan lease only for Cool, Stockholm, A2M and A3M (`io.py:5340-5345`) and registers VCF under its stem. The ask narrows to adding VCF (and the other file formats) to that tuple. (b) Still true: `register_vcf` returns `start=99` for POS 100.

*Revalidated (2026-12-16), polars-bio 0.38.0 (dbf v1.17.0), synthetic and public files.* (a) Holds at scan time,
with no collect: eight threads over one file fail in every batch of ten, mostly `PanicException: … The table <stem>
already exists`, the rest `No table named`. #494 (merged 2026-10-21) fixed the collect side and keeps the stem-named
table on purpose, for `pb.sql`, so the ask is a lock around deregister, register and lookup rather than only a lease.
(b) Holds and is wider: `register_bcf`, `gff`, `gtf`, `bed`, `bam` and `sam` are 0-based too, and take no
`use_zero_based` (this entry said `register_bcf` did; it does not). `register_vcf_zarr`, `bigwig`, `bigbed`, `cool`,
`bgen` and `pgen` do. The registered table's metadata says 0-based, so it is consistent with itself; the docs and the
global setting say otherwise. Two drafts for polars-bio: `docs/upstream_drafts/P6A.md` and `P6B.md`.

*Is it a setting instead? (2026-12-16, asked by the person.)* No. On 0.38.0 `register_vcf` returns 99 for POS 100 with the
global option `True` or `False`, set before or after, after a 1-based scan of the same file, and with metadata set on the
`pb.sql` frame; SQL `SET` refuses the key. The live docs page promises 1-based and names no setting. The public way round it
is `pb.from_polars(name, pb.scan_vcf(path))`. The draft says both.

*VCF Zarr (2026-12-24, from RM359).* The lead reported that `scan_vcf_zarr` registers under the directory's stem, so
`a/out.vcz` and `b/out.vcz` would read each other's rows. Not reproduced as a cross-read: scanned one after the other, and
eagerly, each read its own rows (0.37.0 and 0.38.0), since every collect takes its own lease by path. From eight threads over
the two, 30 of 80 scans on 0.37.0 (25 on 0.38.0) failed as (a) does, `The table out_vcz already exists` or `No table named
'out_vcz'`, and none read the other store's rows. That was through `scan_vcf_zarr` and `read_vcf_zarr` only, with the two stores
sharing one schema; an unnamed `register_vcf_zarr`, the path the lead's loader replaced, was not tried, and a second
unnamed registration of one stem replacing the first is what a stem name means there. So it is (a), for one more format and across two paths. #535's fix on
master (`189766e`) takes a lock keyed by the default table name for every format (`_table_name_lock`, keyed by
`py_default_table_name`), which covers two paths of one stem too; it waits on the release, as (a) does. RM359's loader
registers each store under a name of its own meanwhile.

Gates: docs 2026-12-16 amended, trackers 2026-12-16 amended
Filed: https://github.com/biodatageeks/polars-bio/issues/535 (a) and https://github.com/biodatageeks/polars-bio/issues/536 (b) (2026-12-16, on the person's "Post all") · Last checked: 2026-12-22: both open, both reproduced by polars-bio's triage bot on 0.38.0 and master (labels `confirmed`; #535 size S, #536 size L). For #535 the bot opened draft PR #541 (a lock held across the replace and the read), then stopped after three failed runs and handed it to a maintainer (`needs-human`, 2026-12-18). No person had commented by then. PR #541 ("serialize the stem-named table registration of scans") went green in a later set, mwiewior approved it, and it merged on 2026-12-20 as `189766e`: #535 is `fixed-on-master`, open until a release carries it, when the bot closes it. Read the next polars-bio release for it; our mitigation stays until the lock moves past it. #536: mwiewior's own PR #555 ("register_* honour the coordinate system setting") merged on 2026-12-22 as `2d108a24`, after an outside contributor's PR #553 for it was closed unmerged; the bot closed #536 as completed the same day, without waiting for a release (unlike #535). Read the next polars-bio release for both; our mitigations stay until the lock moves past it.

## P7 — `register_vcf` cannot restrict FORMAT fields or samples

Seen with polars-bio 0.36 (2026-09-30). `register_vcf` passes `format_fields=None` and `samples=None` to
its internal `SQL._register_variant`, so every FORMAT field of every sample is parsed. One malformed
field the loader does not even carry then fails the load: a Genos exome VCF's `CGIANN_1000GAF` holds a
value that is not a float.

Mitigation: `loaders/vcf.py` `scan` calls `polars_bio.sql.SQL._register_variant` directly with the
carried FORMAT keys and the chosen sample. That is a private API; a polars-bio upgrade can break it, and
the tests will show it. Filing upstream: ask for `format_fields` and `samples` on `register_vcf`. Not filed.

*Upstream (2026-09-30).* Not reported, and not a removal: `register_vcf` never had these parameters
(checked at `4b73db1^`). PR #435 ("native BCF APIs with VCF parity") gave them to `register_bcf` and
left `register_vcf` hardcoding `None`, so the ask is parity with `register_bcf`. Some issue text calls
`register_vcf(format_fields=…)` as if it existed (datafusion-bio-formats #88–#91, open polars-bio PR
#334 with `samples=`); those calls would fail with a `TypeError` on 0.36.0, which is worth citing.
**File at polars-bio.** P6(b) is the same function and can go in the same issue.

*Rechecked (2026-11-17), on the lock: polars-bio 0.37.0, polars 2.1.0, synthetic files.* Still true: `register_vcf` takes `info_fields` and no `format_fields` or `samples`.

*Revalidated (2026-12-16), polars-bio 0.38.0 (dbf v1.17.0), synthetic and public files.* Holds. Open PR #334
(the maintainer's, last updated 2026-03-06) would add both parameters to `register_vcf`, with `format_fields=None`
reading no FORMAT at all; this entry said it only called them. Seen on a public file, PGP-HMS hu21731A's Genos exome.
Draft, for polars-bio: `docs/upstream_drafts/P7.md`, which cites #334.

*Is there another way already? (2026-12-16, asked by the person.)* Yes, a public one this entry lacked:
`pb.from_polars(name, pb.scan_vcf(path, format_fields=…, samples=…))` and then `pb.sql` works, lazily too. So this is a
convenience and parity request, not a missing capability; the draft says so.

Gates: docs 2026-12-16 amended, trackers 2026-12-16 amended
Filed: https://github.com/biodatageeks/polars-bio/issues/537 (2026-12-16, on the person's "Post all") · Last checked: 2026-12-24, open: polars-bio's triage bot confirmed it missing on 0.38.0 and master, an enhancement of size L (2026-12-19); the maintainer (mwiewior) labelled it `approved:spec` and opened PR #557 (2026-12-24), an openspec proposal: keyword-only `format_fields` and `samples` on `register_vcf`, defaults `None` (all), selection as `scan_vcf`'s; implementation waits on their `approved:implementation`. 👍 given. When a release carries it, the lead's `loaders/vcf.py` can drop the private `_register_variant` call

## P8 — A backslash inside a quoted header value refuses the whole file

Seen with polars-bio 0.36 (2026-09-30) on a GATK 3.4 UnifiedGenotyper VCF: its
`##GATKCommandLine.UnifiedGenotyper=<…,CommandLineOptions="…">` line holds a Windows path with raw
backslashes, and registration fails with `IO error: invalid record`. A minimal repro is one such line,
`CommandLineOptions="a=C:\Users\x\ref.fa"`; the same line with `/` reads fine. VCF 4.5 does say a
backslash in a quoted value must be escaped, so the file is strictly invalid, but it is how GATK wrote
them.

Mitigation: when registration is refused, the loader retries once on a cached copy whose header keeps
only `##fileformat`, INFO, FORMAT, FILTER, ALT and contig lines, and warns. The full header is still read
by the loader's own parser for the facet. Not filed.

*Upstream (2026-09-30).* **Spec-correct; not a bug.** noodles' `parse_escaped_string` accepts only
`\\` and `\"` and returns `InvalidEscapeSequence` for anything else
(`noodles-vcf/src/header/parser/record/value/map/field/value/string.rs:74`), as `VCFv4.5.tex:174`
requires. Not reported anywhere. The only fair ask is a lenient mode that keeps an unknown escape
literally, at zaeleus/noodles; low priority while our retry works.

*Rechecked (2026-11-17), on the lock: polars-bio 0.37.0, polars 2.1.0, synthetic files.* Unchanged: one quoted header value with backslashes refuses the file (`invalid record`).

## P9 — A record at POS 0 fails the scan

Seen with polars-bio 0.36 (2026-09-30) on Illumina `GenotypingToVCF` exports, which put unmapped probes
at `CHROM NA`, `POS 0`, `REF N`: collecting fails with `Execution error: Missing variant start`. VCF 4.5
allows POS 0 (a telomere).

Mitigation: on that error the loader reads a copy without the POS 0 records and says how many were left
out. Not filed.

*Upstream (2026-09-30).* The error text is datafusion-bio-formats' (`physical_exec.rs:1173` and
`:3063`): noodles returns `None` from `variant_start()` for POS 0, and the reader turns `None` into a
failure. The noodles side is by design. zaeleus/noodles #343 (open since 2025-06) covers POS 0; the
maintainer answered that the record parses fine and the caller should handle it, and a commenter cited
the telomere rule (`VCFv4.5.tex:396`). **File at datafusion-bio-formats:** map `None` to position 0, or
at least skip the record with a count, instead of failing the scan. Cite noodles #343.

*Re-checked (2026-10-18), after the stack audit read the noodles fork's delta.* The fork does change POS 0,
but only in the `RecordBuf` parser (`noodles-vcf/src/io/reader/record_buf/position.rs`, 21 commits over
`noodles-0.113.0`): there `0` is now invalid and `.` is missing. datafusion-bio-formats reads VCF
through the lazy `noodles_vcf::Record` (`physical_exec.rs:1173`), whose `variant_start`
(`noodles-vcf/src/record/fields.rs:22-36`) the fork did not touch and which still returns `None` for
`0`. The owning layer stays datafusion-bio-formats. A synthetic two-record 4.5 file with one POS 0 row
still fails `scan_vcf(...).collect()` on 0.36.0 with `Execution error: Missing variant start`.

*Rechecked (2026-11-17), on the lock: polars-bio 0.37.0, polars 2.1.0, synthetic files.* Still true: a record at POS 0 fails the scan (`Missing variant start`).

*Revalidated (2026-12-16), polars-bio 0.38.0 (dbf v1.17.0; `master` `40dccdb` has the same reader code).* Holds, and two paths panic
instead of erring: plain gzip (`physical_exec.rs:970`) and a projection of `end` alone with an SNV at POS 0 (`:871`); the remote
reader has the same unwrap (`:1509`, read only). noodles #343 is closed (2026-10-28), by design. Public sample: PGP-HMS
hu250634, download 1241 (96,945 of 2,391,739 records at POS 0, the subagent's count). Draft: `docs/upstream_drafts/P9.md`.

Gates: docs 2026-12-16 amended, trackers 2026-12-16 amended
Filed: https://github.com/biodatageeks/datafusion-bio-formats/issues/299 (2026-12-16, on the person's "Post all") · Last checked: 2026-12-22: closed by the bot, the fix released in datafusion-bio-formats v1.17.3 (the crate), not yet in a polars-bio release (0.38.0 is still the newest); the bot's datafusion-bio-formats PR #306 and polars-bio PR #542 merged 2026-12-19. Our mitigation stays until the lock moves past the polars-bio release that carries it

## P10 — FORMAT `Number=LA`, `LR`, `LG`, `P` or `M` refuses the whole file

Found 2026-09-30 through just-dna-format (`docs/probes/METHYLATION_PACBIO.md:286-291`, quoting rastair,
which writes `Number=.` instead to dodge exactly this). VCF 4.4/4.5 add these FORMAT-only Number values
(`VCFv4.5.tex:191-199`; `M` for base modifications, `:203-227`). On 0.36.0 a header declaring any of
`LA`, `LR`, `LG` or `M` fails registration with `IO error: invalid record`, which does not point at the
header. `P` was not run but takes the same path.

Mitigation: none yet. The cached-copy header rewrite could turn these into `Number=.` and warn.

*Upstream (2026-09-30).* No issue in any tracker. The pinned noodles fork's `parse_number`
(`noodles-vcf/src/header/parser/record/value/map/format/number.rs:32`) accepts only `A`, `R`, `G`, `.`
and integers. The `Number` enum already has variants for all five (`header/record/value/map/format/number.rs`).
zaeleus/noodles master parses `P` for VCF ≥ 4.4 (commit `a8f7445`, noodles-vcf 0.91.0) and still not
`LA`, `LR`, `LG` or `M`. **File at zaeleus/noodles** for the four; `P` needs datafusion-bio-formats to
move its noodles fork past 0.91.0.

*Re-checked (2026-10-18), after the stack audit read the noodles fork's delta.* The fork relaxes header
validation (`noodles-vcf/src/header/parser/record/value.rs:230-234`, `:254-256`), but only the check of a
reserved key's declared `Number` against the spec's table, which runs after parsing. `parse_number`
(`number.rs:32-41`) is unchanged and still rejects `LA`, `LR`, `LG`, `P` and `M`. A synthetic 4.5 file
declaring `FORMAT=<ID=LAD,Number=LR,...>` still fails registration on 0.36.0 with `IO error: invalid
record`. Verdict unchanged.

*Mitigated for `P` (2026-10-24), from the lead seat's PSL work (merged as `8b72a46`).* polars-bio 0.36 still
refuses a `Number=P` header (the PSL builder re-confirmed it). The text-VCF loader now reads any FORMAT
key declared `Number=P` (PSL, PSO, PSQ in practice) through its rewritten copy, declared `Number=.`, and
checks each value's count against GT (`READ_AS_ANY_NUMBER`, `loaders/vcf.py:83`; `REWRITE_VERSION` 9),
with a warning naming the keys (`loading.py:712`). `LA`, `LR`, `LG` and `M` are not rewritten and still
refuse the file, and a BCF declaring `Number=P` still refuses: the BCF path reads no rewritten copy. The
filings are unchanged.

*Rechecked (2026-11-17), on the lock: polars-bio 0.37.0, polars 2.1.0, synthetic files.* Still true: a FORMAT key declared `Number=P` or `Number=LA` refuses the file (`invalid record`).

*Revalidated (2026-12-16), polars-bio 0.38.0 (dbf v1.17.0), synthetic and public files.* Holds for `LA`, `LR`, `LG`, `M`
and `P`, `parse_number` now at `number.rs:31`. zaeleus master (`640f4f2`) parses `P` from 4.4 (noodles 0.114.0) and
still not the other four, though its own header writer emits them. dbf v1.17.1 keeps the old fork pin. No duplicate.
Two drafts: `docs/upstream_drafts/P10.md` (the four, zaeleus/noodles) and `P10_DBF.md` (`P`, a fork rebase at dbf).

Gates: docs 2026-12-16 amended, trackers 2026-12-16 amended
Filed: https://github.com/zaeleus/noodles/issues/540 (LA, LR, LG, M) and https://github.com/biodatageeks/datafusion-bio-formats/issues/303 (P, the fork) (2026-12-16, on the person's "Post all") · Last checked: 2026-12-19: noodles #540 closed as fixed by zaeleus on 2026-12-16 (`8e86628a`), in noodles 0.122.0 (2026-12-17), no comment; it reaches us only when datafusion-bio-formats moves its fork. datafusion-bio-formats #303 open: its triage bot reproduced it on v1.17.1 and master `97f821e` (2026-12-18), size L, a maintainer to decide

## P11 — FILTER `.` comes back as an empty string

Recorded in just-prs (`src/just_prs/normalize.py:50`) and in our CLAUDE.md §5; reproduced on 0.36.0: a
record with FILTER `.` gives `filter == ""`. The spec says `.` means filters have not been applied
(`VCFv4.5.tex:426`), which is unknown, not a value.

Mitigation: the loader has to map `""` to null. No valid record has an empty FILTER, so the mapping is
lossless.

*Upstream (2026-09-30).* No issue, no docs. noodles yields no items for `.` (`noodles-vcf/src/record/filters.rs:48`)
and datafusion-bio-formats joins that empty iterator into `""` (`physical_exec.rs:992`, also `:1263`,
`:1531`, `:3165`); its `unwrap_or(".")` never fires. **Intended in effect, undocumented.** A docs note
at polars-bio, low priority; asking for null would be a breaking change for them.

*Rechecked (2026-11-17), on the lock: polars-bio 0.37.0, polars 2.1.0, synthetic files.* Still true: FILTER `.` reads as `''`.

## P12 — Multi-allelic ALT is joined with `|`

Recorded in just-prs (`normalize.py:67`), just-dna-lite (CLAUDE.md) and our CLAUDE.md §5; reproduced on
0.36.0: `ALT=T,G` gives `alt == "T|G"`.

Mitigation: the loader splits `alt` on `|`.

*Upstream (2026-09-30).* **Intended.** datafusion-bio-formats joins with `'|'` (`physical_exec.rs:990`
and the other readers) and PR #252 pins the encoding in a test. It is documented only in the
datafusion-bio-formats README (`bio-format-vcf/README.md:245`, the `vcf_ac`/`vcf_af` UDFs); the
`scan_vcf` docstring and polars-bio docs do not say it. A docs note at polars-bio, low priority.

*Rechecked (2026-11-17), on the lock: polars-bio 0.37.0, polars 2.1.0, synthetic files.* Still true: ALT `G,T` reads as `'G|T'`.

## P13 — `write_vcf` and `sink_vcf` drop columns the header metadata does not declare

Recorded in just-dna-lite (CLAUDE.md:561-563, `annotation/vcf_export_logic.py:57-105`); reproduced on
0.36.0: a frame with a `score` column and no source metadata is written with INFO `.`, no `##INFO` line
and no warning. Declaring `score` through `set_source_metadata` writes it. The write-side twin of P1.
Missing core columns and a non-UInt32 `start` do raise, loudly.

Mitigation: none needed until just-vcf writes VCF through polars-bio. When it does, declare every
carried field and check the written header against the frame.

*Upstream (2026-09-30).* polars-bio #351 (closed) got the `set_source_metadata` recipe as its answer;
#464 (merged) added the `INFO_<id>` convention, which also needs the id declared; #474 (open) proposes
an explicit column-to-id mapping. A column declared in neither INFO nor FORMAT metadata passes through
`src/write.rs:395-405` unmarked and the serializer skips it. **File at polars-bio:** warn or refuse with
the dropped column names; cite #351 and #474.

*Rechecked (2026-11-17), on the lock: polars-bio 0.37.0, polars 2.1.0, synthetic files.* Still true: `write_vcf` leaves out a column the header metadata does not declare.

*Revalidated (2026-12-16), polars-bio 0.38.0 (dbf v1.17.0), synthetic and public files.* Holds; the branch is
`src/write.rs:480-483`. The "assume INFO" fallback it counts on never runs from Python, which always passes write options
(`io.py:4636`). #474 covers renamed columns only. Draft, for polars-bio: `docs/upstream_drafts/P13.md`.

**Do not file (2026-12-16).** It is polars-bio #351 again, which the account holder opened on 2026-03-30: same symptom, answered
with `set_source_metadata`, accepted ("Works like a charm, thanks!") and closed. The person asked for exactly this check.
The redraft is withdrawn; it is in git at c8f0ad3.

## P14 — `fork()` after a polars-bio call hangs the child

Recorded in just-dna-lite (`docs/GRANIAN_POLARS_FORK_DEADLOCK.md`, `docs/DAGSTER_GUIDE.md:179`);
reproduced on 0.36.0 with synthetic input: a child forked after a warm `scan_vcf` or `describe_vcf`
hangs on its next polars-bio call and ignores SIGTERM. A child forked after a plain Polars sort hangs on
the next sort too, and `import polars_bio` alone is harmless.

Mitigation: just-vcf must not use fork-based multiprocessing once polars-bio has run; use `spawn`.

*Upstream (2026-09-30).* Nothing in any tracker or doc. polars-bio builds Tokio runtimes in its Rust
entry points (`src/scan.rs:1101`, `:1176`), and neither Tokio nor Rayon survives `fork()`. **Inherent,
not a bug.** At most a "use spawn" note in polars-bio docs.

*Rechecked (2026-11-17), on the lock: polars-bio 0.37.0, polars 2.1.0, synthetic files.* Still true: a child forked after a warm `scan_vcf` hangs on its own `scan_vcf` (killed after 30 s).

## P15 — A haploid no-call GT `.` comes back as null

Found by the lead seat on a PGP-HMS Complete Genomics vcfBeta (merged as `bd5c02e`): on male X and Y the
no-called records write GT `.`, and 139,310 of them loaded with no genotype at all. VCF says a no-call
writes `.` for each missing allele, "`./.` for a diploid genotype and `.` for haploid genotype"
(`VCFv4.5.tex:619`), so `.` is a called-as-unknown haploid genotype, not an absent field. polars-bio
0.36 returns it as null, the same value as a sample whose FORMAT has no GT, so the ploidy and the fact
that the caller wrote a no-call are both lost. `./.` and `.|1` survive.

Mitigation: for Complete Genomics VCFs only (a header declaring `CGA_NOCALL`), a record with ALT `.`, no
`END` and a null GT goes to `blocks` as a no-call span (`518f796`, `loaders/vcf.py`, `to_rows`). In any
other VCF a haploid `.` loads with `gt`, `gt_alleles` and `source_gt` null. Not filed.

*Upstream (2026-10-22).* Not reported in any of the three trackers (searched live for "haploid"; noodles
#328, about BCF genotypes, is unrelated). Reproduced on 0.36.0 with a synthetic 4.5 file: GT `.` reads
as null, exactly as a record whose FORMAT is `DP` alone. The information goes in noodles: the lazy
record's `parse_value` returns `None` for `.` before it checks for the GT key
(`noodles-vcf/src/record/samples/series/value.rs:24-29` at the fork's `42a3c01`; zaeleus master has
the same order), so the genotype parser, which reads `.` as one missing allele, never sees it. datafusion-bio-formats
then writes null for any GT value that is not a `Genotype` (`physical_exec.rs:1853-1877`, and
`:2489-2514` for several samples). It can tell the two apart without a noodles change: a sample's
`iter` zips the FORMAT keys with the values present (`noodles-vcf/src/record/samples/sample.rs:46-51`),
so a GT key yielded with `None` means the text was `.`, and writing `.` there reproduces the source. A
sample written as `.` alone would then read as a haploid no-call too. **File at
datafusion-bio-formats**, citing the noodles ordering; the same one-line reorder in the biodatageeks fork
or at zaeleus/noodles would fix it at the root.

*Rechecked (2026-11-14).* Still true on polars-bio 0.37.0 (2026-11-07, on datafusion-bio-formats v1.15.0 and datafusion-bio-functions v0.24.0): the draft 2 repro re-run as drafted still reads `.` as null. The newest tags, formats v1.16.0 and functions v0.25.0 (both 2026-11-14), leave the code path unchanged apart from line numbers, and noodles stays at the same pin. Nobody has reported it. Not filed: desk #161 closed unanswered on 2026-11-26, so its default, nothing posted, is the decision. Should that change, the draft's version lines and code links move to the newest tags first.

*Revalidated (2026-12-16), polars-bio 0.38.0 (dbf v1.17.0; `master` `40dccdb` has the same reader code).* Holds; `preserve_record_layout=True`
tells the two apart through `_vcf_format_keys`. `physical_exec.rs:1916`, `:2552`. No duplicate. Public sample: PGP-HMS hu1B2689's
Complete Genomics vcfBeta, X:2699521. Draft: `docs/upstream_drafts/P15.md`, which replaces the one on desk #140.

Gates: docs 2026-12-16 amended, trackers 2026-12-16 amended
Filed: https://github.com/biodatageeks/datafusion-bio-formats/issues/300 (2026-12-16, on the person's "Post all") · Last checked: 2026-12-16, open, just posted

## P17 — `depth()` wraps a depth past 32,767

Found by the lead seat building alignment coverage (`src/just_vcf/coverage.py`). polars-bio's
`depth()` comes from datafusion-bio-functions' pileup crate (tag `v0.22.2`, which polars-bio 0.36.0
pins). It counts in `i32` and writes the column as `Int16` with a wrapping cast: `prev_cov as i16` in
block mode (`bio-function-pileup/src/coverage.rs:76`, `:144`, `:189`) and `self.cumulative_cov as i16`
in per-base mode (`:374`), into the `Int16` field of both output schemas (`schema.rs:33`, `:52`). The
type is documented (the crate README's tables, `polars_bio/pileup_op.py:98-100`), the wrap is not.
Reproduced on 0.36.0 with a synthetic BAM: 32,770 reads over five bases come back as depth -32,766, in
both modes. Amplicon panels, mitochondria and centromeric repeats pass 32,767 on real data; mosdepth
and `samtools depth` count in 32 bits.

Mitigation: a negative depth is left out of its window and the count of such bases is warned
(`coverage.py`, `test_a_depth_past_int16_is_left_out_and_counted`). A depth past 65,535 would wrap back
to a positive value and is not caught. Not filed.

*Upstream (2026-10-24).* Not reported (polars-bio, datafusion-bio-functions and datafusion-bio-formats
searched live for "depth", "coverage", "pileup" and "Int16"). The pileup source is unchanged on
datafusion-bio-functions main after `v0.22.2` (newest tag `v0.23.1`). **File at
datafusion-bio-functions:** an `Int32` (or `UInt32`) coverage column, or at least a saturating cast.

*Rechecked (2026-11-14).* Still true on polars-bio 0.37.0 (2026-11-07, on datafusion-bio-formats v1.15.0 and datafusion-bio-functions v0.24.0): the repro re-run as drafted gives `-32766`. The newest tags, formats v1.16.0 and functions v0.25.0 (both 2026-11-14), leave the code path unchanged apart from line numbers, and noodles stays at the same pin. Nobody has reported it. Not filed: desk #161 closed unanswered on 2026-11-26, so its default, nothing posted, is the decision. Should that change, the draft's version lines and code links move to the newest tags first.

*Revalidated (2026-12-16), polars-bio 0.38.0 on datafusion-bio-functions v0.27.0.* Holds: the repro gives `-32766` in both modes, on 0.37.0 too. The pileup source is byte-identical at v0.27.0, v0.27.2 and `master` (`350bdb1`). polars-bio
#522 (open, the maintainer's feature list, 2026-11-20) plans to widen `coverage` "with an overflow check"; the draft links it.
Seen on private BAMs, so the repro is synthetic only. Draft: `docs/upstream_drafts/P17.md`, which replaces the one on
desk #104.

*Did it fire in real use? (2026-12-16, asked by the person.)* Yes: `docs/ROADMAP_HISTORY.md` (RM278) records a few windows past
32,767 in each real BAM, and the transcripts hold the loader's own warning from those runs (2026-10-23 to 2026-11-03).

Gates: docs 2026-12-16 amended, trackers 2026-12-16 amended
Filed: https://github.com/biodatageeks/datafusion-bio-functions/issues/344 (2026-12-16, on the person's "Post all") · Last checked: 2026-12-16, open, just posted

## P18 — `depth()` block mode drops a run that reaches a contig's last base (1-based)

Found by the lead seat (`test_coverage.py::test_a_read_on_a_contigs_last_base_is_counted`; on a real
BAM the last window of 60 contigs read zero). Reproduced on 0.36.0 with a synthetic BAM (contigs of 100,
50 and 40 bases): with reads on chrX 30–40 and 40–50 and one on all of chrY, 1-based block mode returns
chr1's block and chrX's 30–39 and 40–40, without chrX 41–50 and all of chrY (corrected 2026-12-16); `use_zero_based=True` returns all three, and
`dense_mode="disable"` (the sparse path) returns all three in 1-based too. A contig whose reads stop
one base short is fine.

The cause: polars-bio builds the BAM provider in the caller's coordinate system (`src/pileup.rs:166-168`),
so 1-based reads arrive with 1-based starts. The dense array is sized for 0-based ones, the contig's
length plus one sentinel (`bio-function-pileup/src/events.rs:184`). A 1-based read ending on the last
base puts its `-1` at length + 1, which `apply_binary_cigar_to_depth` skips as out of range
(`cigar.rs:206-209`). The run never closes, and the block walk emits a block only when the depth
changes and has no flush at the end (`coverage.rs:165-201`), so the contig's last block is lost, back to the
last change of depth (corrected 2026-12-16; this said back to the last zero). Per-base mode does not need the closing delta. A related fix,
datafusion-bio-functions #204 and pb #427 (0-based blocks made half-open), touched only the block ends.

Mitigation: just-vcf uses per-base mode and folds it into windows (`coverage.py`). Not filed.

*Upstream (2026-10-24).* Not reported (same searches as P17); the pileup source is unchanged after
`v0.22.2`. **File at datafusion-bio-functions:** size the dense array for the coordinate system in use
(or shift 1-based starts to 0-based before accumulating), with the repro. Also worth naming: the
dense merge drops a contig whose batches fail to build without an error (`physical_exec.rs:420-430`,
`if let Ok(...)`).

*Rechecked (2026-11-14).* Still true on polars-bio 0.37.0 (2026-11-07, on datafusion-bio-formats v1.15.0 and datafusion-bio-functions v0.24.0): the repro re-run as drafted still returns 3 rows in 1-based block mode, without `chrX 41-50` and `chrY 1-40`. The newest tags, formats v1.16.0 and functions v0.25.0 (both 2026-11-14), leave the code path unchanged apart from line numbers, and noodles stays at the same pin. Nobody has reported it. Not filed: desk #161 closed unanswered on 2026-11-26, so its default, nothing posted, is the decision. Should that change, the draft's version lines and code links move to the newest tags first.

*Revalidated (2026-12-16), polars-bio 0.38.0 on datafusion-bio-functions v0.27.0.* Holds, same on 0.37.0. The pileup source is byte-identical at v0.27.0, v0.27.2 and `master` (`350bdb1`). No duplicate. A public file shows it:
PGP-HMS huCA4479, `https://my.pgp-hms.org/user_file/download/3908` (BAM, 902 MB): five contigs covered to their last
base, five blocks fewer in 1-based output, MT's base 16,569 among them (the subagent's run, not repeated by the seat; the
URL is built from the manifest's id and not fetched, since the site's certificate did not verify here). A flush after
the loop is no fix by itself: the slice ends at the last written delta, so it would need the contig's length; the draft
asks for `length + 2` entries. Draft: `docs/upstream_drafts/P18.md`.

*The public run repeated by the seat (2026-12-16).* 7,384,965 blocks 1-based against 7,384,970 0-based; MT's last block ends at 16,568.

Gates: docs 2026-12-16 amended, trackers 2026-12-16 amended
Filed: https://github.com/biodatageeks/datafusion-bio-functions/issues/345 (2026-12-16, on the person's "Post all") · Last checked: 2026-12-22: closed by the bot, the fix released in datafusion-bio-functions v0.27.6 (the crate), not yet in a polars-bio release (0.38.0 is still the newest); the bot's datafusion-bio-functions PR #351 and polars-bio PR #540 merged 2026-12-20. Our mitigation stays until the lock moves past the polars-bio release that carries it

## P19 — `depth()` block mode builds every contig's batches before emitting any

Found by the lead seat on 30x BAMs: block mode peaks at 22.6 GB on a 27 GB BAM and 33.6 GB on a 48 GB
one, per-base mode at 13.3 GB on the first. In the pileup crate's dense merge, block mode turns every
contig into record batches and queues them all before it emits the first
(`bio-function-pileup/src/physical_exec.rs:418-435`); per-base mode queues the contigs and builds each
one's batches as it is emitted (`:406-416`). Both keep every contig's dense array, four bytes per base,
until the input is read. Not reproduced here, since a synthetic BAM small enough to build is too small
to show it; the code path is plain from the source.

Mitigation: per-base mode (`coverage.py`, the comment at `:596-598`). Not filed.

*Upstream (2026-10-24).* Not reported; datafusion-bio-functions #2 (closed) added the batch-size
chunking that block mode now uses, but not streaming. **File at datafusion-bio-functions**, together
with P18 if it is filed: emit block-mode batches contig by contig, as per-base mode does.

*Filing P17–P19 (2026-10-27).* The person's answer on desk #104: file all three at
datafusion-bio-functions, but draft them first and wait for the person to vet the drafts. The three
drafts are on desk #104 (comment of 2026-10-27), with the code linked at main `ea47537`, where the
pileup crate (`datafusion/bio-function-pileup/`) is unchanged since `v0.22.2` but for its Cargo.toml.
The repros for P17 and P18 were rerun as written on 0.36.0 with synthetic BAMs, and the trackers were
searched again: no duplicates. Nothing is posted until the person says so; record `Filed:` here then.

*Rechecked (2026-11-14).* Still true on polars-bio 0.37.0 (2026-11-07, on datafusion-bio-formats v1.15.0 and datafusion-bio-functions v0.24.0): not re-runnable on a small file; the block branch of `physical_exec.rs` (v0.25.0 `:410-437`) still builds every contig's batches before emitting. The newest tags, formats v1.16.0 and functions v0.25.0 (both 2026-11-14), leave the code path unchanged apart from line numbers, and noodles stays at the same pin. Nobody has reported it. Not filed: desk #161 closed unanswered on 2026-11-26, so its default, nothing posted, is the decision. Should that change, the draft's version lines and code links move to the newest tags first.

*Revalidated (2026-12-16), polars-bio 0.38.0 on datafusion-bio-functions v0.27.0.* Holds by reading the code, not re-run. The pileup source is byte-identical at v0.27.0, v0.27.2 and `master` (`350bdb1`). Block mode is
`physical_exec.rs:421-441`, per-base `:410-420` and `:548-556`; the silent `let Ok(batches)` is `:424-434`. No duplicate.
Draft: `docs/upstream_drafts/P19.md`, without the peak-memory figures above, which come from private BAMs.

*On a public BAM (2026-12-16, PGP-HMS huCA4479, 902 MB).* No difference: 7.8 and 8.3 GB in block mode, 8.3 GB per-base. The draft says so.

Gates: docs 2026-12-16 amended, trackers 2026-12-16 amended
Filed: https://github.com/biodatageeks/datafusion-bio-functions/issues/346 (2026-12-16, on the person's "Post all") · Last checked: 2026-12-22: closed by the bot, the fix released in datafusion-bio-functions v0.27.6 (the crate), not yet in a polars-bio release (0.38.0 is still the newest); the bot's datafusion-bio-functions PR #352 and polars-bio PR #546 merged 2026-12-19. Our mitigation stays until the lock moves past the polars-bio release that carries it

## P20 — An indexed BAM `depth()` scan reads the file twice

Found by the lead seat on real 30x BAMs: the bytes read come to about twice the file's size when it has
an index. **Not reproduced**: on a 12 MB synthetic BAM (two 5 Mb contigs, 300,000 reads), `depth()` reads
1.00–1.01 times the file, with or without its `.bai`, in both modes. The likely place is the BAM
provider's index-driven partitioning in datafusion-bio-formats (`bio-format-core/src/partition_balancer.rs`
splits a long contig into ranges), which a small file may not trigger. Owner unknown until it is
reproduced; nothing to file yet. Mitigation: none needed for correctness.

## P21 — A scalar INFO/FORMAT value that fails to parse is refused without its key

Found by the lead seat on the VCF loader (merged `20fb9b0`). A scalar value that does not parse as its
declared type (FORMAT `GQ` `Number=1,Type=Integer` holding `30.5`, INFO `END=10.5`) fails the scan with
`Error reading FORMAT field: invalid digit found in string` or `Error reading INFO field: ...`, no key
named. The same fault in a list-valued key names it: `Error reading FORMAT field 'AD': ...`, `Error
reading INFO array field 'SVLEN': ...`. Reproduced on 0.36.0 with four one-record synthetic VCFs, one per
case.

The cause is in two layers. noodles parses a scalar value inside its field iterator and returns
`io::Result<(key, value)>`, attaching the key only on success (`noodles-vcf/src/record/info.rs:62`,
`record/samples/sample.rs:50`, fork `42a3c01`), and its message names no key. A list value is parsed
lazily, after the key is known. datafusion-bio-formats then wraps the iterator's error bare
(`bio-format-vcf/src/physical_exec.rs:736` for INFO, `:1846` and `:2474` for FORMAT, v1.13.1), while its
own helpers for the list paths name the key (`info_array_error`, `format_value_error`, `:671-685`).
Unchanged on its main after v1.14.0 (`:736`, `:1852`, `:2480`).

Mitigation: the loader reads again without a key polars-bio names in its refusal (`_UNPARSED_FIELD`,
`loaders/vcf.py:262`; `can_leave_out`, `:609`). A keyless refusal gives it nothing to leave out, so such
a file still refuses as a whole. Not filed.

*Upstream (2026-10-25).* Not reported (polars-bio, datafusion-bio-formats and both noodles trackers
searched live for the two messages and "invalid digit"; pb #380, closed, was a bare INFO key, not this).
**File at datafusion-bio-formats**, which can fix it alone: on the error path, find the failing key by
reading each selected key with `info.get(header, key)` / `sample.get(header, key)`, which costs nothing
on a good record, and name it as the list paths do. A noodles change (the key in the iterator's error)
would be the deeper fix, and could be mentioned. Goes well in one batch with P15, also
datafusion-bio-formats.

*Rechecked (2026-11-14).* Still true on polars-bio 0.37.0 (2026-11-07, on datafusion-bio-formats v1.15.0 and datafusion-bio-functions v0.24.0): the draft 1 repro re-run as drafted gives the same errors, scalar ones still without the key. The newest tags, formats v1.16.0 and functions v0.25.0 (both 2026-11-14), leave the code path unchanged apart from line numbers, and noodles stays at the same pin. Nobody has reported it. Not filed: desk #161 closed unanswered on 2026-11-26, so its default, nothing posted, is the decision. Should that change, the draft's version lines and code links move to the newest tags first.

## P22 — An undeclared key's bad value fails the scan; so does one unparsable GT

Found by the lead seat fixing genotype reading, the noodles half traced by the seat-builder. Two
behaviours, reproduced on 0.36.0 with synthetic two-record VCFs (VCF 4.3, one good record first):

- **An undeclared key that the scan drops can still fail it.** FORMAT `GQ` used but not declared, with
  the value `30.5`, fails the load (`Error reading FORMAT field: invalid digit found in string`, no key
  named, as in P21), although an undeclared key is never a column (P1). An undeclared INFO `END=10.5`
  fails it the same way once any INFO key is declared; with none declared the INFO pass is skipped and
  the file loads. An undeclared key the spec does not reserve (`FOO=30.5`) loads, read as a String and
  dropped. The cause: noodles takes an undeclared key's Number and Type from the definition the file's
  VCF version reserves for that name (`.or_else(|| definition(header.file_format(), key))`,
  `noodles-vcf/src/record/samples/series/value.rs:36`, `record/info/field.rs:23`, fork `42a3c01`), which
  is reasonable; datafusion-bio-formats iterates every key of a sample or an INFO column, parsing each,
  and only then skips the ones it has no column for (`bio-format-vcf/src/physical_exec.rs:736`, `:1846`
  and `:2474` against the `field_to_index` lookup after them). It iterates once on purpose, to avoid a
  `get` per key (the comment at `:666-667`), so the unselected keys are parsed too.
- **One unparsable GT fails the whole scan.** `GT=0/x` gives `Error reading FORMAT field 'GT': invalid
  digit found in string`. noodles parses GT lazily; datafusion-bio-formats refuses the scan on the first
  allele that does not decode, and says why in its own comments: mapping undecodable data to null "would
  present corrupt data as merely absent" (`:668-685`). By design, not a defect. just-vcf's text loaders
  withhold such a genotype instead (`loaders/text.py:123`); the VCF loader cannot, since the refusal comes
  before any row and GT is never left out (`can_leave_out`, `loaders/vcf.py:609`).

Mitigation: under VCF 4.3+ the structural copy declares every key the reader reserves and the file does
not declare, carried or not (FORMAT `MQ`, INFO `DP`), `Number=.` with the reader's Type for that version,
so it is read as text and skipped (`7c37f1a`, `c5daa78`; `READER_DEFINITIONS`, `loaders/vcf.py:176`,
`REWRITE_VERSION` 17). Flags are the exception: noodles refuses a Flag declared with a Number other than
0, so `DB=1` still fails a 4.3+ read, declared or not: a file's own `DB` line with another Type is
refused for the reserved name and left out of the copy, and noodles reads `DB` as its reserved Flag. The
loader refuses such a file naming the key when the records it reads ahead show it, and otherwise lists
the version's Flags (`named_flag_refusal`, `b191114`). The stats pass reads every INFO column the frames
read, so an INFO failure reaches the retry rather than escaping from the spill (`5f976d3`). The GT case
still refuses the file. Not filed.

`READER_DEFINITIONS` is copied by hand from the noodles fork at `42a3c01`
(`header/record/value/map/{info,format}/definition/v4_*.rs`): **re-extract it whenever the noodles pin
moves.**

*Upstream (2026-10-26).* Neither is reported (the searches of P21). **File the first at
datafusion-bio-formats, with P21**: one change covers both. On an error from the key iterator, find the
failing key with `get` (cost only on a bad record); if it has no column, skip it and go on; if it has,
fail naming it. The GT case is their stated choice; at most a wish for an opt-in lenient read that nulls
an undecodable value and counts it. Not worth filing on its own.

*Filing P15, P21 and P22(a) (2026-10-27).* The person's answer on desk #140, which covers P21
and P22(a): draft first and wait for the person to vet, as for P17–P19. Two drafts are on desk #140
(comment of 2026-10-27): P21 with P22(a) as one issue, and P15 as a second, since #140's recommended
option files it with them (P15's own question, desk #69, is unanswered). Code is linked at dbf main
`6af1fa1` and the noodles fork `42a3c01`, both unchanged for these paths; the repros were rerun as
written on 0.36.0 with synthetic VCFs, and the trackers searched again: no duplicates. P22(b), the GT
`0/x` case, is named in the draft as not asked. Nothing is posted until the person says so.

*Rechecked (2026-11-14).* Still true on polars-bio 0.37.0 (2026-11-07, on datafusion-bio-formats v1.15.0 and datafusion-bio-functions v0.24.0): the draft 1 repro re-run as drafted gives the same errors, and an undeclared `MQ` still fails the scan. The newest tags, formats v1.16.0 and functions v0.25.0 (both 2026-11-14), leave the code path unchanged apart from line numbers, and noodles stays at the same pin. Nobody has reported it. Not filed: desk #161 closed unanswered on 2026-11-26, so its default, nothing posted, is the decision. Should that change, the draft's version lines and code links move to the newest tags first.

*Revalidated (2026-12-16), polars-bio 0.38.0 (dbf v1.17.0; `master` `40dccdb` has the same reader code).* P21 and (a) hold, and a declared
scalar the caller did not select fails too: `format_fields=["GT"]` still fails on a bad `GQ`. `physical_exec.rs:763-774`,
`:1882-1890`, `:2510-2520`. (b) is still dbf's stated choice. No duplicate. Synthetic only. One draft for P21 and (a):
`docs/upstream_drafts/P21.md`, which replaces the one on desk #140.

Gates: docs 2026-12-16 amended, trackers 2026-12-16 amended
Filed: https://github.com/biodatageeks/datafusion-bio-formats/issues/301 (P21 with P22 a) (2026-12-16, on the person's "Post all") · Last checked: 2026-12-22: closed by the bot, the fix released in datafusion-bio-formats v1.17.3 (the crate), not yet in a polars-bio release (0.38.0 is still the newest); the bot's datafusion-bio-formats PR #307 and polars-bio PR #545 merged 2026-12-19. Our mitigation stays until the lock moves past the polars-bio release that carries it

## P23 — `replace` with a mapping holds every column of a streaming sink

**Fixed upstream in polars 2.2.0** (2026-11-24), by #30430; the lock is on 2.1.0, and the mitigation
stays while polars 1.x and 2.1 are admitted. The #24393 comment is moot.

Not polars-bio's: polars itself, which polars-bio and just-vcf both build on. Found by the lead seat as
F26 (`docs/PREVIOUS_ISSUES.md`): a WGS gVCF `load` held 8 GB for 2.6 GB of rows. In a streaming sink,
polars 1.44 runs `pl.col(x).replace(mapping)` as a `columnar-function` node behind an in-memory engine
fallback, so the stream splits there and every other column of the plan is held until the function
has seen its whole column.

Reproduced on 1.44.2 with synthetic data only (30M rows; a constant string column mapped, an integer
and a formatted string beside it; `sink_parquet`): peak RSS 0.84 GB without the replace, 2.74 GB with
it, 0.91 GB with the same mapping inside `map_batches(..., is_elementwise=True)`. The physical graph
(`show_graph(engine="streaming", plan_stage="physical")`) shows the fallback node for
`replace(mapping)`, `replace(old_list, new_list)` and `replace_strict(mapping, default=...)` alike, and
none for the `map_batches` form.

Mitigation: `schema.canonical_chrom_expr` maps one batch at a time (`85dcebd`).
`tests/test_spill_streams.py` asserts a plain `replace` still falls back, so it fails once polars
streams it and the plain expression can return. Any new `replace`/`replace_strict` in a plan that
should stream needs the same form (CLAUDE.md §5 says so).

*Upstream (2026-10-26).* Already open as **pola-rs/polars #24393** (2025-09-07, labels `bug`,
`needs triage`, no maintainer reply): "Streaming `replace_strict` does in-memory-map, unless
`eval`uated in a list"; two later comments say it persists in 1.42.0 and show a `when/then` chain as
a workaround, and it links #23040 (the same function's memory inside `list.eval`). The issue names
only `replace_strict`; plain `replace` goes through the same fallback, which is the one thing a
comment would add, with 1.44.2 and the `map_batches` form. Nothing to file new. Not put to the
person on its own: the mitigation holds, and the issue's fix covers ours if `replace` shares the
code path, which is likely but not read in the source. Comment only alongside another batch.

*Shared upstream (2026-11-04).* just-dna-compiler also stands on polars 1.44.2, for its parquet
writes. Under the kit's rule that a defect in a shared upstream goes up once with every repository's
reproduction, its liaison was asked on the seats' chat (topic `upstream polars`) whether it sees the
same fallback. It does not: its one `replace_strict` runs on an eager frame and no sunk plan maps
with `replace`. The #24393 comment stays just-vcf's alone.

*Rechecked (2026-11-17), polars 2.1.0 (the lock since RM288).* Still true. The physical graph of a
`with_columns` over `replace(mapping)` or `replace_strict(mapping, default=None)` still has a
`columnar-function` node in the fallback colour, and the same mapping in `map_batches(...,
is_elementwise=True)` has none (as the lead found on 2026-11-16, CLAUDE.md §5). pola-rs/polars #24393
is still open, with no maintainer reply and nothing new since 2026-07-02. The comment would now name
2.1.0.

## P24 — A `concat_list` mask over an all-null list panics a grouped `median` (polars 2.2.0)

Not polars-bio's: polars itself, a regression in 2.2.0 (2026-11-24). Found by this seat running the
suite on 2.2.0 before any bump: 39 of `tests/test_karyotype.py`'s tests panic in `karyotype.measure`
(`karyotype.py:1017`, the per-group `agg`) with `PanicException: called Result::unwrap() on an Err
value: ComputeError("validity mask length must match the number of values")`; all pass on 2.1.0. The
failing aggregates are the five `dp.filter(...).median()` and `balance` medians; `sum` and `mean` over
the same filter do not panic. Their masks hold `unread_slot`, built on `sequence_alt =
pl.concat_list(pl.lit(False), alts.list.eval(...))` (`karyotype.py:951`), and on an array's frame
`alts` is null in every row.

Reduced, synthetic, four rows: `pl.DataFrame({"g": ["a", "b", "a", "b"], "x": [1, 2, 3, 4], "bl":
pl.Series([None] * 4, dtype=pl.List(pl.Boolean))}).lazy().group_by("g").agg(pl.col("x").filter(
pl.concat_list([pl.lit(False), pl.col("bl")]).list.any().fill_null(False)).median()).collect()` panics on
2.2.0 and gives `None` per group on 2.1.0. `pl.lit(False).list.concat(pl.col("bl"))` panics the same way.
It does not panic when `bl` holds lists, when the mask is `bl.list.any()` alone, with `sum` or `mean`,
in a `select` without groups, or with one group. The concatenation itself still reads `[None, None,
None, None]` on both versions, so the fault is somewhere between the mask's validity and the grouped
median's gather. 2.2.0's notes list #30604 "Add dedicated kernel for `concat_list`"; that it is the cause
is a guess from the notes, not read in the source. Not checked on polars main.

Mitigation: none; none needed while the lock is on polars 2.1.0. Moving the lock to 2.2.0 waits on
this, or on `sequence_alt` built another way (the lead's).

*Upstream (2026-11-24).* Not on polars' tracker (searched live: "validity mask length must match the
number of values", which finds only closed parquet and streaming cases, "concat_list group_by panic",
"concat_list validity"). **File at pola-rs/polars:** the four-row repro, 2.1.0 against 2.2.0. Asked on
desk #419 (2026-11-24); not filed until the person answers.

*Upstream (2026-11-29).* Another user reported the same panic about five hours after the search above:
pola-rs/polars #31086 (2026-11-24 23:44Z, open), a `concat_list` of two nested `list.eval` results in a
lazy `select`, 2.2.0 against 2.1.0. Its fix is open and approved, not merged: #31088 "Use the stored
length of scalar columns in concat_list" (`crates/polars-ops/src/series/ops/concat_list.rs`), whose
reason is that `list.eval` on an all-null column returns a scalar column, and `concat_list` took its
length from the column rather than the stored series, giving a one-bit validity mask for N rows. Read,
not run. Our four-row repro re-run on 2.2.0 with `RUST_BACKTRACE=1` panics at the same place
(`polars_compute::horizontal_concat_list::horizontal_concat_list_unchecked`, `list/mod.rs:88`, through
`lst_concat`), reached from `concat_list` evaluated on groups, so the fault is in `concat_list`, not in
`median`. Same panic site, different trigger (ours is a group-by, with a literal and a plain all-null
column, theirs a `select`): likely one defect, not proven until a release carrying #31088 passes our
repro. Desk #419 withdrawn as moot. **Next:** re-run the four-row repro and `tests/test_karyotype.py`
on the first polars release after 2.2.0; if either still panics, file the repro at pola-rs/polars, a
new ask on the desk.

## P25 — Two header lines of one non-reserved key with the same ID refuse the file

Seen with polars-bio 0.37.0 and polars 2.1.0 (2026-12-07), relayed by the lead from F36 in
`docs/DOGFOODING.md`. The 1000 Genomes T2T-CHM13 per-chromosome VCFs declare `##fileformat=VCFv4.2`
and carry two `##GATKCommandLine=<ID=ApplyVQSR,…>` lines (VQSR run once for indels, once for SNPs;
checked on the public cut `hprc/chrY.vcf.gz` under `/data/just-dna-cache/t2t-1kgp`). Registration fails
with `Failed to register table: IO error: invalid record value`, which does not name the key or the ID.

Repro, synthetic, one record each, `scan_vcf(...).collect()`: two `##GATKCommandLine=<ID=ApplyVQSR,…>`
lines are refused (`invalid record value`); either line alone reads, and so do two lines with different
IDs, and two unstructured `##source=` lines. Two `##INFO=<ID=DP,…>` lines are refused as `duplicate INFO
ID: DP`, and two `##contig=<ID=chr1,…>` as `duplicate contig ID: chr1`: the reserved keys name the ID,
the other keys do not.

Mitigation: the loader's header-refused retry (`_register`, `loaders/vcf.py:1213`) reads a structural
copy whose header keeps only `##fileformat`, FILTER, ALT, contig and the carried INFO and FORMAT lines
(`_STRUCTURAL_META`, `:363`), so the duplicate lines are gone and the file reads, with P8's warning. The
copy is written with every sample, which on a 3,202-sample cohort file is larger than the source before
the first read (F36's measurement); that cost is ours (the lead's), not upstream's.

*Upstream (2026-12-07).* noodles: `insert_other_record` (`noodles-vcf/src/header/parser.rs:382`, the
pinned fork `42a3c01`, unchanged on zaeleus master at noodles 0.118.0, as the mirror fetched it on 2026-11-29) adds each structured line of a
non-reserved key to an `IndexMap` keyed by ID, and a second ID returns `AddError::DuplicateId`
(`header/record/value/collection.rs:64`), wrapped as `ParseError::InvalidRecordValue`, whose `Display`
prints only "invalid record value" (`parser.rs:240`); the ID is in its `source()`, which the error
chain up through polars-bio drops. The parser applies the rule whatever `##fileformat` says. The same
case is noodles #314 (2024-12-18, two `##GATKCommandLine=<ID=CombineGVCFs,…>` lines in a VCFv4.2 file);
the maintainer cited VCF 4.3, said htslib keeps the first line and drops the rest silently for every
version, added a raw header reader (noodles 0.87.0, `Reader::header_reader`) for callers to handle
duplicates, and closed it on 2026-10-28: "To avoid silently dropping records, callers must manually
handle header records with duplicate IDs." So noodles' stance is by design. datafusion-bio-formats is
the caller: it reads the header with noodles' `read_header` (`datafusion/bio-format-vcf/src/storage.rs:205`
for a local BGZF file, `:209`, `:213`, and the remote readers at `:310`–`:318`) and has no fallback.
polars-bio's tracker has no report (#350 is a duplicate FORMAT/INFO column name, P5's); neither has
dbf's. Spec: VCF 4.3 and 4.5 make it invalid ("All structured lines require an ID which must be unique
within their type", `VCFv4.3.tex:121`, `VCFv4.5.tex:119`); VCF 4.2 has no such sentence (searched for
"unique" and "duplicate": only sample IDs and record IDs). **Real gap at datafusion-bio-formats for a
VCF 4.2 file**: the file is legal under the version it declares, GATK 4 writes such headers, and
htslib reads them (the maintainer's demonstration in #314). The smallest ask: read the header raw, keep the first line of a duplicated
non-reserved ID as htslib does (or refuse only under 4.3+), and say which ID was dropped; failing
that, name the key and ID in the error. Under 4.3+ the refusal is spec-correct and the second ask
alone stands. **File at datafusion-bio-formats**: asked on desk #624 (2026-12-07), default not filed.
*Public sample (2026-12-16).* The whole public file triggers it, read remotely, no download:
`pb.scan_vcf("https://human-pangenomics.s3.amazonaws.com/T2T/CHM13/assemblies/variants/1000_Genomes_Project/chm13v2.0/all_samples_3202/1KGP.CHM13v2.0.chrY.recalibrated.snp_indel.pass.vcf.gz").head(1).collect()`
raises `ValueError: Failed to register table: IO error: invalid record value` on polars-bio 0.38.0 (polars 2.1.0); its
header (a range read of the first 256 KB) declares `VCFv4.2` and two `##GATKCommandLine=<ID=ApplyVQSR,…>` lines. The
draft cites this file as its repro, the synthetic one second (the person, 2026-12-16: point to a direct sample in the
catalog that triggers the bug, in every such case).
Filed: not filed · Last checked: 2026-12-11, reproduced on the lock again, every case as above, with the venv's
`polars_bio.abi3.so` matching the wheel's RECORD (the 12-07 run had loaded a copy the /data disk had damaged in
4 pages, found and repaired 2026-12-11)

*Revalidated (2026-12-16), polars-bio 0.38.0 (dbf v1.17.0; `master` `40dccdb` has the same reader code).* Holds on the public file and the
synthetic cases. `storage.rs:203-216`, `:308-321`, `:620`. No duplicate. Draft: `docs/upstream_drafts/P25.md`.

Gates: docs 2026-12-16 amended, trackers 2026-12-16 amended
Filed: https://github.com/biodatageeks/datafusion-bio-formats/issues/302 (2026-12-16, on the person's "Post all") · Last checked: 2026-12-22: closed by the bot, the fix released in datafusion-bio-formats v1.17.3 (the crate), not yet in a polars-bio release (0.38.0 is still the newest); the bot's datafusion-bio-formats PR #308 and polars-bio PR #544 merged 2026-12-19. Our mitigation stays until the lock moves past the polars-bio release that carries it

## P26 — A new progress bar can raise `Set changed size during iteration` when the GC finalizes another

Seen with polars-bio 0.37.0, tqdm 4.70.1, Python 3.13.16 and polars 2.1.0 (2026-12-12), relayed by the lead: once,
in a full serial suite run, `tests/test_concordance_bnd.py::test_mates_on_two_records_count_once` raised
`RuntimeError: Set changed size during iteration` in tqdm's `_get_free_pos`, reached from polars-bio's
`_overlap_source` (`io.py:5020`, `progress_bar = tqdm(unit="rows")`). It passed alone and in the next full run.

Repro, deterministic, tqdm alone (`forced.py`, below): three open bars, a fourth left unclosed in a dead
reference cycle, the cyclic GC off; a fifth bar is created while a trace function runs `gc.collect()` once at the
`yield` of `WeakSet.__iter__`, which is where an automatic collection can land (CPython 3.12+ runs the GC at
eval-breaker points, a loop's backward jump among them). It raises `RuntimeError: Set changed size during
iteration`. The same script under `TQDM_DISABLE=1` does not. A brute-force run without the forced collection
(20,000 leaked bars at `gc.set_threshold(1, 1, 1)`) never hit it: the window is a collection that starts inside
the loop.

```python
import gc, io, sys
from tqdm import tqdm
class Holder: pass
gc.disable()
live = [tqdm(file=io.StringIO()) for _ in range(3)]
h = Holder(); h.self = h; h.bar = tqdm(file=io.StringIO()); del h   # an unclosed bar in a dead cycle
def tracer(frame, event, arg):          # gc.collect() once, at WeakSet.__iter__'s yield
    if frame.f_code.co_name == "__iter__" and frame.f_code.co_filename.endswith("_weakrefset.py"):
        def local(f, ev, a):
            if ev == "line" and not getattr(tracer, "done", False) and f.f_lineno == 70:
                tracer.done = True; gc.collect()
            return local
        return local
sys.settrace(tracer)
tqdm(file=io.StringIO())                # RuntimeError: Set changed size during iteration
```

(70 is the `yield item` line of `_weakrefset.py` on 3.13.16; the run on record matched the line by its text.)

Root cause, tqdm 4.70.1: `__init__` calls `_get_free_pos` under `cls._lock` (`tqdm/std.py:1095`–`:1097`), which
iterates the WeakSet `cls._instances` (`:683`). A cyclic collection that runs inside that loop first calls the
weakref callbacks of the dead bars, which the WeakSet defers while it is iterated (`_weakrefset.py:43`), then
runs their finalizers: `tqdm.__del__` (`:1153`) → `close` → `_decr_instances` (`:688`), whose `with cls._lock`
is re-entered on the same thread, the lock being reentrant, and whose `cls._instances.remove` (`:699`) first
commits the deferred removals (`_weakrefset.py:110`–`:112`). The set under iteration loses an entry, and the
next step of the loop raises. The lock was added for exactly this error across threads (tqdm PR #754, merged
2019-06-18, superseding #700; issue #481 was the monitor thread's form); a finalizer on the same thread is the
case it cannot exclude. polars-bio's share: none of its four bars is ever closed (`io.py:5020`,
`range_op_io.py:161`, `utils.py:102`, `pileup_op.py:195` in 0.37.0; the same in 0.38.0 through
`_progress.row_progress_bar`), so a bar's removal from `_instances` rides on its finalizer. A finished scan
frees its bar by reference count at once (checked: five collects, an early `head(1)` and a failing collect leave
no bar open), so only a bar caught in a reference cycle reaches the GC; which one did in the suite run is not
known, and any tqdm user's bar would do.

Mitigation: none in place. The trigger goes when no bar stays open: `TQDM_DISABLE=1` in the environment before
tqdm is first imported (tqdm reads its `TQDM_` defaults at import, checked: set after the import it does
nothing), or `pb.set_progress_bar(False)` from polars-bio 0.38.0 (#506, the `datafusion.bio.progress_bar`
option). A disabled bar still calls `_get_free_pos` but leaves `_instances` at once, so with every bar disabled
the set stays empty and no bar is left for a finalizer. Whether the suite, or the library for its callers, turns
polars-bio's bar off is the lead's call; the bar also prints a line to stderr on every collect.

*Python versions (2026-12-16, a subagent's runs).* The forced repro raises on Python 3.10, 3.12 and 3.13 and not on
3.14, where `WeakSet` iterates a copy (python/cpython#123089). tqdm #1987 names 3.13 only.

*Upstream (2026-12-12).* tqdm's tracker, searched for "_get_free_pos", "changed size during iteration",
"WeakSet _instances" and the GC: #481 (2017, the monitor thread iterating unlocked, closed) and PRs #332, #700 and
#754 (the cross-thread race, fixed by the lock in #754); nothing on a finalizer re-entering on the same thread.
tqdm 4.70.1 is the newest release. polars-bio: #504 (closed 2026-11-17) and #428 (closed 2026-08-02) asked for a
way to turn the bar off, not for closing it; nothing on this error. No spec applies. **Real bug at tqdm**: the
smallest fix is a snapshot taken without running Python code, `{abs(i.pos) for i in [r() for r in
set(cls._instances.data)] if ...}` (a C-level `set` copy has no eval-breaker point), or a retry on
`RuntimeError`, in `_get_free_pos` and in `_decr_instances`' `filter` over `_instances` (`:707`–`:709`), which has
the same shape. **A smaller ask at polars-bio**: close each row bar when its stream ends (`try`/`finally`
around the loop of `_overlap_source` and its three siblings), so a bar's removal does not wait for a finalizer.
Filed: https://github.com/tqdm/tqdm/issues/1987 and https://github.com/biodatageeks/polars-bio/issues/534 (2026-12-16, the person's text on desk #723) · Last checked: 2026-12-22, both open (polars-bio #534 until its release); polars-bio's triage bot called #534 an enhancement of size S (a `try`/`finally` closing the bar at four call sites, 2026-12-19), and its pipeline opened PR #552 ("close the processed-rows bar when its stream ends", io.py, pileup_op.py, range_op_io.py, utils.py and a test), green and ready for a maintainer on 2026-12-21, merge approved by mwiewior and merged on 2026-12-22 (f0de5e0), `fixed-on-master`, waiting for a polars-bio release after 0.38.0; tqdm PR #1988 still open and unmerged. On 2026-12-16 the repro held on tqdm 4.70.2 (released 2026-12-15) as on 4.70.1
Watching: https://github.com/tqdm/tqdm/pull/1988 (2026-12-16, open, by AndresDvst, an outside contributor who reproduced it;
👍 given): `_instances` becomes a `WeakSet` whose `__iter__` walks a copy, which also covers `TMonitor.get_instances`. Read,
not run. It closes P26's tqdm half once merged and released; re-run `forced.py` then

## P27 — The PyPI x86_64 wheels need AVX2, and the import dies without it

Seen with polars-bio 0.38.0 (2026-12-15) on a Xeon E5-1620 v2 (no AVX2, FMA, BMI1/2, LZCNT or MOVBE), reported by
just-dna-lite as S8: `import polars_bio` ends the process with an illegal instruction (exit 132), and `import just_vcf`
with it (`loaders/vcf.py`, `coverage.py`). The crash is that machine's administrator's report, not re-run here: no CPU
or emulator without AVX2 is at hand. Checked here: the published 0.38.0 linux wheel (sha256 `0ace8746…`) disassembles
to 66,089 BMI2, 40,723 AVX2-class and 5,550 LZCNT instructions. The lock's 0.37.0 is built with the same flag
(`publish_to_pypi.yml:137`, `:154`).

Mitigation: none, by the person's decision (2026-12-15): "Ok then, submit upstream, wait for them to accept/reject, do
not build WA". RM315 waits on the answer. If they accept, the floor moves to the release that carries the wheel; if they
reject, a workaround is the person's decision again.

*Upstream (2026-12-15).* polars-bio's tracker searched for AVX2, skylake, illegal instruction, SIGILL, target-cpu and
x86-64-v2: no report. #462 (merged 2026-09-20) set the aarch64 wheel to `generic` because its tag cannot express a newer
ISA, and kept `skylake` for x86_64 without a reason. Cause: `.github/workflows/publish_to_pypi.yml` at 0.38.0, `:206`
(Linux), `:45` and `:248` (Windows), `:279` (macOS x86_64); the same on their default branch (`a870b2e`).
`bioconda-recipe/build.sh:8-12` clears the flag, and Bioconda carries linux-64 0.38.0 built so (not tested here). A lower
target may cost overlap speed: `coitrees` (the default algorithm) and `superintervals` choose their AVX2 code at compile time (not measured). **A feature request in form, a packaging
defect in substance. File at polars-bio.**
Filed: https://github.com/biodatageeks/polars-bio/issues/533 (2026-12-15) · Last checked: 2026-12-28, open, no maintainer's answer yet
Triage (their bot, 2026-12-19): new, size L, with a speed worry "for all x86_64 users" that holds only for lowering the
existing wheel's target, not for a compat build beside it.
Commented: https://github.com/biodatageeks/polars-bio/issues/533#issuecomment-8132369657 (2026-12-28, the person: "Add a comment hinting the bot it may have conflated
things"): the two options told apart, a skylake against x86-64-v2 benchmark offered (polars-bio-bench, AVX2 machine; the
compat build also on the Xeon), and a PR, OpenSpec proposal first, if they approve the direction.
Gates (2026-12-28): both AMEND, applied. Size stays L by their own rule (bug-pipeline `prompts/judge.md`: any new public
API or dependency is L, spec first), so the comment does not contest it; the PR is more than a few config lines (three
build jobs, a second PyPI package they register, a loader in `__init__.py`, `seq.py:73`'s `plugin_path`). A reply does not
re-trigger the bot. No benchmark or branch for it exists there.

The text as posted:

````markdown
> *This request was written by an AI agent (Claude Code) and posted on the account holder's instruction. The crash and the source build below are relayed from a downstream project's machine; the workflow lines and the wheel's contents were checked directly against 0.38.0.*

### Preliminary checks

- [x] I searched existing issues and this has not been requested yet. (Searched: AVX2, skylake, illegal instruction, SIGILL, target-cpu, x86-64-v2. #462 is the closest; it set the aarch64 wheel to `generic` and kept `skylake` for x86_64.)

### Problem / motivation

The PyPI wheels for x86_64 are built with `-Ctarget-cpu=skylake`, so `import polars_bio` ends the process with an illegal instruction (SIGILL, exit code 132) on an x86_64 CPU without AVX2, FMA and BMI1/2. We hit it with polars-bio 0.38.0 on Linux, on a Xeon E5-1620 v2 (Ivy Bridge). The same machine runs `polars[rtcompat]==2.1.0` from PyPI.

Nothing warns the user first. The wheel's tag (`manylinux_2_17_x86_64`) lets pip and uv install it on any x86_64 machine, and a SIGILL is not an exception, so a package that depends on polars-bio cannot catch it with `try: import polars_bio`.

Where it comes from, in `.github/workflows/publish_to_pypi.yml` at tag 0.38.0 (the same on the default branch at a870b2e):

- line 206, Linux x86_64: `-Ctarget-cpu=${{ matrix.target == 'aarch64' && 'generic' || 'skylake' }}`
- lines 45 and 248, Windows: `TARGET_CPU: skylake`
- line 279, macOS x86_64: `apple_cpu_target: "skylake"`

The published Linux wheel does carry the newer instructions throughout: disassembling `polars_bio.abi3.so` from `polars_bio-0.38.0-cp311-abi3-manylinux2014_x86_64.manylinux_2_17_x86_64.whl` shows about 66,000 BMI2 instructions (`shlx`, `mulx`, `rorx`, ...).

The repository already treats this as a problem in two other places:

- Line 205 of the same workflow, on the aarch64 wheel: "manylinux aarch64 tags cannot express a newer ISA". The same is true of the x86_64 tag.
- `bioconda-recipe/build.sh` unsets `RUSTFLAGS` because the flag "emits instructions that fault on older hardware", and builds "for the baseline architecture".

### Proposed solution

Either of these would solve it for us:

1. **Build the PyPI x86_64 wheels for a lower target**, `x86-64-v2` or the default `x86-64`. This is the smallest change: the `skylake` values above.
2. **Keep the Skylake wheel and publish a compatible variant beside it**, as polars does with `polars-runtime-compat` and the `polars[rtcompat]` extra.

With either one, or on its own if neither suits you: **check the CPU before the native module loads** (`polars_bio/__init__.py`, line 9) and raise or warn with a message that names the missing features. polars does this in `polars/_cpu_check.py`. It would turn a silent crash into something a user can act on.

Option 1 has a cost you will want to measure. `coitrees` 0.4.0 (`src/lib.rs`, lines 22-52), behind the default overlap algorithm, and `superintervals` (`superintervals.rs` in datafusion-bio-functions v0.27.0) both pick their AVX2 code at compile time with `#[cfg(target_feature = "avx2")]`. A lower target would give every x86_64 machine their non-AVX2 code, unless that becomes a runtime check. We have not benchmarked the difference.

### Alternatives considered

- **Building from source.** The 0.38.0 sdist built with `RUSTFLAGS="-Ctarget-cpu=x86-64-v2"` (Rust 1.95.0) imports on the affected machine and ran one `pb.overlap` there. It took about 35 minutes with 6 jobs, and every install on such a machine would need a Rust toolchain.
- **The Bioconda package.** Its recipe targets the baseline, but it does not help projects that install from PyPI with pip or uv. We have not tested it on the affected machine.

### Additional context

We can test a wheel or a commit on the affected CPU and report back here.
````

## P28 — Scanning a text VCF over HTTPS registers, then panics

Seen with polars-bio 0.38.0 (2026-12-16) by the revalidation's subagent, on a public PGP-HMS Arvados URL:
`pb.scan_vcf("https://….vcf.gz").head(1).collect()` panics with `not implemented: Unsupported storage type: HTTP`
(dbf `physical_exec.rs:2758`, an `unimplemented!`). The header is read over HTTPS without trouble, so the failure comes
only at the collect; `gs://` works. Not re-run by the seat beyond reading the line.

Mitigation: none needed: just-vcf reads local files.

*Upstream (2026-12-16).* dbf's and polars-bio's trackers searched for "Unsupported storage type" and "HTTP storage": no
report, which was wrong: polars-bio #155 ("Add support for http/https streaming", open, the maintainer's) is it. **A comment
there, not an issue.**
Filed: not filed · Last checked: 2026-12-16

Gates: docs 2026-12-16 amended, trackers 2026-12-16 amended
Filed: a comment on https://github.com/biodatageeks/polars-bio/issues/155 (2026-12-16, on the person's "Post all") · Last checked: 2026-12-16, open, just posted

## P29 — A `.pvar` REF or ALT of `.`, PLINK 2's missing allele code, refuses the whole fileset

Seen with polars-bio 0.37.0 (2026-12-24) by the lead, building RM358's PLINK 2 loader on synthetic filesets; repeated by
the seat the same day: a two-variant fileset (`.pgen` mode 0x02, written byte by byte as the lead's
`tests/pgen_files.py` does) reads through `pb.scan_pgen(...).collect()` with REF `G` and ALT `A` on its second variant, and
the same fileset with ALT `.` there fails to register: `PVAR … line 3 has malformed ALT allele list`; with REF `.`,
`… has malformed REF allele`. One such variant refuses the whole fileset.

Mitigation: none yet; the loader is unreleased (RM358) and its test pins the refusal as an upstream gap (RM360 item 4).
What a consumer can do meanwhile is drop or recode those variants with plink2 before loading.

*Upstream (2026-12-24).* datafusion-bio-formats' tracker searched for "pvar ALT", polars-bio's for "pgen ALT": no report
(polars-bio #453, the companion-file cap, is unrelated). Root cause: datafusion-bio-formats
`datafusion/bio-format-pgen/src/pvar.rs:647` refuses a REF of `.` and `:655` an ALT of `.` (tag v1.15.0, which polars-bio
0.37.0 pins; the same on `master`, read 2026-12-24). *Reference implementation:* PLINK 2's documentation pages
(`formats`, `data`) do not state the `.pvar` missing allele code, so the reference reader decides: plink-ng `master`
(`e8334dd`, 2026-12-17) `2.0/plink2_pvar.cc` counts a lone `.` REF (`:2098`) or ALT (`:2157`) as a missing allele and
refuses it only among several ALTs (`:2129`, `:2169`), with the comment at `:2559`: "we must permit one or even both alleles
to be missing in the biallelic case, for .ped data to be usable". So a biallelic `.` is a valid `.pvar` row (a monomorphic
site, or one converted from PLINK 1 whose allele was `0`). **Real bug. File at datafusion-bio-formats.** Met only on synthetic
filesets so far: by the person's rule (desk #848) it waits behind the real reports open at datafusion-bio-formats (#298,
#300, #303), unless a real public fileset shows it first.
Gates: docs not run, trackers not run
Filed: not filed · Last checked: 2026-12-24, reproduced on 0.37.0

## P30 — VCF Zarr: a row with no filter flag set reads as `PASS`

Seen with polars-bio 0.37.0 (2026-12-24) by the lead, building RM359's VCF Zarr loader on stores just-vcf's own writer
made (the repro, its scripts and output: `docs/upstream_drafts/VCF_ZARR_REPRO.md`, for P30–P33 and P6's note); repeated by the seat the same day, and on 0.38.0, on datafusion-bio-formats' own bio2zarr fixture
(`datafusion/bio-format-vcf/tests/data/vcf_zarr/multi_chrom.vcz`, 1,000 variants) with `filter_id` = `[PASS, q10]` and
`variant_filter` rewritten uncompressed so its bytes are known: rows with the PASS flag set, rows with no flag set and rows
with `q10` set read through `pb.read_vcf_zarr` as `PASS`, `PASS` and `q10`. A VCF's FILTER `.` and `PASS` become one value. The control, a text VCF with the three rows through `read_vcf` (0.37.0 and
0.38.0): `PASS`, `""` (P11) and `q10`, three values.

Mitigation: RM359's loader (unreleased, branch `rm359-vcf-zarr-loader`) counts the store's flags itself: where no row lacks
a flag, `PASS` is PASS; where no row has the PASS flag, it is FILTER `.`; where both occur, a `PASS` is withheld (null), with
a warning.

*Upstream (2026-12-24).* polars-bio's and datafusion-bio-formats' trackers searched live (all states) for `zarr`,
`vcf_zarr`, `vcz`, `VCF Zarr`, `FILTER PASS`: no VCF Zarr report in either; sgkit-dev/vcf-zarr-spec's tracker has none on
filters. polars-bio's design for the reader (`openspec/changes/add-vcf-zarr-support/design.md:56-60`) promises the logical
VCF columns, `filter` among them, so that "existing polars-bio filters ... should work without users learning raw VCF Zarr
array names"; it says nothing of an all-false row. Root cause: datafusion-bio-formats
`datafusion/bio-format-vcf/src/zarr/arrays.rs:270-271` (`if active.is_empty() { Some("PASS") }`), tag v1.15.0 and `master`
`27d9231` alike. Spec: VCF Zarr 0.4 (`sgkit-dev/vcf-zarr-spec` `306dbfc`, `vcf_zarr_spec.md:113-114`): "If no filters have
been applied for a variant, all values are false", and `:136`, `PASS` is always first in `filter_id`, a flag of its own.
**Real bug. File at datafusion-bio-formats.** Met only on synthetic stores: by the person's rule (desk #848) it waits behind
the real reports open there (#298, #300, #303), unless a public store shows it first.
Gates: docs not run, trackers not run
Filed: not filed · Last checked: 2026-12-24, reproduced on 0.37.0 and 0.38.0

## P31 — VCF Zarr: missing and fill sentinels read as values, not null

Seen with polars-bio 0.37.0 (2026-12-24) by the lead (RM359), reported as "missing and padding NaNs read the same". The
seat's repro on the same fixture as P30, `variant_AF` and `variant_DP` rewritten uncompressed (0.37.0 and 0.38.0): the
float sentinels come through as NaN with their payloads kept (`0x7F800001` missing, `0x7F800002` fill, read back bit for
bit through Arrow), so they *can* be told apart, which the report said they could not; but nothing is null. An `Int8` DP of
`-1` (missing) and `-2` (fill) reads as the numbers -1 and -2, and a missing AF as NaN, where `scan_vcf` gives null for a
VCF's `.`. A depth of -1 looks like data. The control, the same values in a text VCF through `read_vcf` (0.37.0 and 0.38.0): `DP=.` and
`AF=.` read as null.

Mitigation: RM359's loader (unreleased) maps the spec's sentinels to null itself: integer -1 and -2, float NaN.

*Upstream (2026-12-24).* Trackers as P30: no report. polars-bio's design (`design.md:56-60`, `:74`) promises the logical VCF
schema with native types and names no sentinel handling; nothing states raw sentinels as a choice. Root cause:
datafusion-bio-formats `datafusion/bio-format-vcf/src/zarr/arrays.rs:1349` (`read_primitive_2d_as_list_array`) hands raw
values to `build_primitive_list_array`, which appends every value as valid, and a one-dimensional field such as `DP` goes
through `read_primitive_1d_as_array` (`:612` for `|i1` and its siblings at `:600-614`), which builds the array with
`PrimitiveArray::from_iter_values`, every value valid too (v1.15.0 and `master` `27d9231`). Of the
spec's `_mask` arrays only `call_genotype_mask` is read, exposed as a typed `GT_mask` field in raw GT mode
(`zarr/schema.rs:205-217`); every other `_mask` is left out of field discovery (`:412`, `:428`) and masks nothing. Spec: VCF Zarr 0.4 `vcf_zarr_spec.md:57-72`, missing and fill values per dtype
(integers -1 and -2, the float NaN payloads), and the optional `_mask` arrays "where true values indicate that the
corresponding values are missing or fill values, and should be masked out"; `:124` the same for `call_genotype`. sgkit-dev/vcf-zarr-spec
#12 (open, "Clarify status of negative integers") asks whether other negatives are legal, not whether -1 and -2 are
sentinels. **Real bug. File at datafusion-bio-formats.** Synthetic only, held with P30.
Gates: docs not run, trackers not run
Filed: not filed · Last checked: 2026-12-24, reproduced on 0.37.0 and 0.38.0

## P32 — VCF Zarr: the frame's header metadata has no contigs

Seen with polars-bio 0.37.0 (2026-12-24) by the lead (RM359): contigs and their lengths are not returned. Repeated by the
seat on the P30 fixture, which holds `contig_id` and `contig_length`: `pb.get_metadata(pb.scan_vcf_zarr(...))["header"]["contigs"]`
is `[]`, where `scan_vcf` on a VCF with one `##contig=<ID=chr1,length=…>` gives `[{'id': 'chr1', 'length': …}]`
(0.37.0 and 0.38.0).

Mitigation: RM359's loader reads `contig_id` and `contig_length` itself (`loaders/vcf_zarr.py` `contigs`, unreleased).

*Upstream (2026-12-24).* Trackers as P30: no report. Root cause: datafusion-bio-formats
`datafusion/bio-format-vcf/src/zarr/schema.rs:251-263` builds the schema metadata from the store version, coordinate system,
file format and sample names only (v1.15.0 and `master`). Spec: `contig_length` is optional (`vcf_zarr_spec.md:132`), so a
store may have lengths or not; `contig_id` is required. **Feature request (parity with `scan_vcf`). File at
datafusion-bio-formats**, with P33, behind P30.
Gates: docs not run, trackers not run
Filed: not filed · Last checked: 2026-12-24, reproduced on 0.37.0 and 0.38.0

## P33 — VCF Zarr: a store without `vcf_meta_information` reports `VCFv4.3`

Seen with polars-bio 0.37.0 (2026-12-24) by the lead (RM359). Repeated by the seat on the P30 fixture: with
`[["fileformat", "VCFv4.2"]]` the frame's metadata says `VCFv4.2`; with the attribute removed it says `VCFv4.3`.

Mitigation: RM359's loader reads `fileformat` from the attribute itself and leaves the version unknown where the store
states none.

*Upstream (2026-12-24).* Trackers as P30: no report. Root cause: datafusion-bio-formats
`datafusion/bio-format-vcf/src/zarr/schema.rs:492` (`.unwrap_or_else(|| "VCFv4.3".to_string())`). Spec: VCF Zarr 0.4
`vcf_zarr_spec.md:28-35` makes `vcf_meta_information` optional and states no default version; 0.4 is the release that dropped
the mandatory `vcf_header` (`:198`), so a 0.4 store from another writer may carry neither. **Intended, undocumented**: a
default, not a defect in what is read. Not filed alone; a line in P32's request (state no version, or document the default).
Gates: docs not run, trackers not run
Filed: not filed · Last checked: 2026-12-24, reproduced on 0.37.0 and 0.38.0

## P34 — PLINK 2: a scan holds the parsed `.pvar` twice, and a site list cannot reach the reader

Seen with polars-bio 0.37.0 (2026-12-25) by the lead (RM372, F44), on the PGS Catalog's HGDP+1kGP release
(`pgsc_HGDP+1kGP_v1`, GRCh38: 84,325,213 variants, 3,942 samples, a 13.2 GB `.pgen` beside a 1.9 GB `.pvar.zst`, written
by PLINK v2.00a4; public, docs/PROVENANCE.md) and on synthetic filesets of the same shape (`chrom:pos:ref:alt` ids).

**1. The floor: two whole `.pvar` tables.** `pb.scan_pgen(path, genotype_fields=("GT", "PHASED", "DS_STORED"),
samples=[one], use_zero_based=False).select(pl.len()).collect()`, with no genotype decoded, peaked at **9,381 MB**
(RSS plus swap), 1,328 s wall and 498 s CPU on two threads, on the HGDP+1kGP fileset: about 111 bytes a variant, before
anything of ours runs. Two copies of the parsed `.pvar` make it. `scan_pgen` registers the fileset when the frame is
built (`polars_bio/io.py:5355`, `py_register_table(ctx, path, None, …)`) and leaves it registered under its path's
name; the scan-time lease of `io.py:5342` covers Cool, Stockholm, A2M and A3M only. Each collect then registers it again
under a lease (`io.py:4953`, "Re-register file-backed sources on each execution"), and every registration parses the
whole `.pvar` into a `PvarTable` (datafusion-bio-formats `bio-format-pgen/src/fileset.rs:300`, `parse_pvar`;
`pvar.rs:204`). On a synthetic 5M-variant fileset the scan-time table is 290 MB (58 bytes a variant) and the count
peaks at 812 MB; with that table deregistered before the collect (an experiment through polars-bio's private
`ctx.deregister_table`, not used), 559 MB. So a lease for PGEN's scan-time registration would take 22 to 31% off the peak
(253 MB of 812 here; 44 MB on a 1.5M-variant fileset re-run on 0.38.0, `docs/upstream_drafts/PGEN_P34.md`), the saving
on HGDP+1kGP not measured; each collect still parses the `.pvar` once, about four minutes of CPU there.

**2. A site list cannot reach the reader.** The PGEN provider takes exact filters (`filter.rs:6`, an AND of
comparisons, BETWEEN and IN on `chrom`, `id`, `start`, `end`; no OR) and tests them on every variant while the scan is
planned, on one thread (`table_provider.rs:220`), IN by a linear scan of its list (`filter.rs:127`,
`evaluate_in_list`). polars-bio pushes `pl.col("start").is_in(list)` there. Measured on 1.2M variants, one sample's
genotypes read: unfiltered 5.7 s; 1,000 positions 14.4 s; 10,000, 94.7 s; 50,000, 713 s: 7 to 12 ns per variant per
listed value, so the 51,802 sites ancestry reads would cost 8 to 14 hours on HGDP+1kGP. Without OR a list of (contig,
position) pairs cannot be written at all: `start IN` meets a listed position on every contig.

Mitigation (RM372): the scan-side counts are one pass, not two (one parse fewer per load); a site list is met by a
join after the scan (`loaders/pgen.py` `restrict`), so only the kept rows are written, counted and sorted; CLAUDE.md
§5 forbids `is_in` on a scan. Every variant is still decoded. RM380, after the gates' verdict on (a): the load
registers the fileset once (`pb.register_pgen` under a name of its own) and reads both passes through `pb.sql`, then
drops the table (`loaders/pgen.py` `registered`), so one parsed `.pvar` is held, not two per collect: on 5M synthetic
variants, polars-bio 0.37.0, the two passes peak at 488 MB against 922 MB; on HGDP+1kGP the count alone peaks at
5,069 MB in 158 s against the 9,381 MB above.

*Asks.* (a) polars-bio: lease PGEN's scan-time registration as Cool's is, or let a scan and its collects share one
parsed fileset. (b) datafusion-bio-formats: test a pushed IN with a hash set (DataFusion's own `InListExpr` does). (c)
either: a way to select variants by (contig, start) pairs (an OR of conjunctions, or a list of sites or variant indices
on `scan_pgen`), so the selection reaches `VariantSelection::from_sorted_indices` and only those records are read from
the `.pgen`. (a) and (b) are defects of cost, (c) a feature request.
Gates (2026-12-25, both effects re-measured on 0.38.0; verdicts and citations in `docs/upstream_drafts/PGEN_P34.md`):
(a) killed by the docs gate: the scan's table is kept on purpose so `pb.sql` can query it (polars-bio
`docs/features/reading.md:1406-1419`, PR #494, #541), and the per-open `.pvar` parse is planned
(`openspec/changes/add-pgen-companion-sidecar-cache`). Their documented path, `pb.register_pgen(path, name)` then
`pb.sql`, avoids the second copy (+134 MB against +196 MB for the scan's count, 0.38.0): a change on our side, told to
the lead. (c) killed as written: `chrom = c AND start IN (...)` is exact pushdown (datafusion-bio-formats
`bio-format-pgen/README.md:69-71`), so a site list split per contig reaches `from_sorted_indices` already. (b) stands:
the per-contig form costs the same linear IN. Trackers gate: no duplicate of any in either tracker.
Filed: (a) and (c) do not file. (b) not filed, held behind datafusion-bio-formats #298, #300 and #303 (desk #848: a
synthetic-only report waits behind our real ones at the same maintainer); when filed it cites
`add-pgen-matrix-variant-selection` (its `design.md:28-30`), dbf #291 and #292 · Last checked: 2026-12-25, on 0.38.0

## The batch of 2026-12-16: what is posted and what waits

The person, 2026-12-16: post the items with a non-synthetic repro first; integer overruns and the like wait "unless they
fired in our code in reality"; before posting, one gate through their documentation and one fresh read of their open and
closed issues, and the survivors are submitted; "the synthetic ones go through my desk".

- **Posted 2026-12-16** (the person: "Post all, beefed up with references to the mentions you found"), all fifteen, each
  with both gates' references and where it was met; P28 as a comment on polars-bio #155; #533, #534 and tqdm #1987 edited
  with the tracker gate's history ("yes"). Was: posted if both gates pass: P1, P3, P6A, P6B, P7, P9, P15, P18, P25 (real public files), and P17 and P19 (met in real use).
- Each says where we met it, anonymized (the person, the same day: "post anonymized context then, that it is not some
  theoretical audit read"): rounded aggregates of a run, never a file, a person, a position or a genotype.
- **Gate 2, the trackers (dump of 2026-12-16 00:02Z, all states, bodies and comments): nothing killed.** Amended, each citation
  checked by the seat: P1 (naming the key panics, `table_provider.rs:191`; polars-bio #191), P6A (#494 lists this race as "Not
  fixed by this PR"), P6B (their own TODO, `tests/test_io_bed.py:58-59`; #415), P7 (open PR #349 as well as #334), P9 (#218:
  the BCF reader refuses such records on purpose), P15 (#296), P21 (#183, #218), P25. Survive: P3, P4, P10, P10_DBF, P17, P18,
  P19. P28 is polars-bio #155, open, the maintainer's own: a comment there, not an issue. Of those posted before the gates,
  #533 survives; #534 repeats a suggestion made twice in PR #506's review; tqdm #1987 lacks its history (#469, #481, #754).
- To the desk: P4 and P21 with P22(a) (synthetic, and no real file in the transcripts shows either), P10 and P10_DBF (their
  public files are hand-written conformance tests).

## Harvested and closed without an entry (2026-09-30)

Items the sibling sweep found that need nothing from upstream now.

| Source | Item | Verdict |
|---|---|---|
| just-dna-lite `just-dna-pipelines/.../io.py:113-116` | INFO `ALLELE_ID` (Number=R with `.`) panicked | fixed upstream (pb #312/#314, dbf #74/#178); passes on 0.36.0 |
| just-dna-lite `io.py:308-312` | predicate pushdown bug in `_translate_in_expr` (0.23) | fixed by pb #407; semi-join and `is_in` pass on 0.36.0 |
| just-prs `CLAUDE.md:593`, just-dna-lite `CLAUDE.md:559` | PGEN 512 MiB companion cap (pb #453) | fixed by pb #454 in 0.36.0; #453 still shows open |
| just-dna-lite `webui/.../compute/tasks.py:21` | `scan_vcf` plan cannot be serialized or pickled | inherent to Polars Python IO sources (needs cloudpickle); not polars-bio's |
| just-prs `CLAUDE.md:592` | "all columns in a record batch must have the same length" on multi-column aggregation | not reproduced on 4-row or 300k-row inputs; no version or query recorded |
| just-prs `sample_scores/publish.py:226,248` | "invalid BGZF" on some `.vcf.gz` | not reproduced on plain, nameless, multi-member or misnamed gzip; needs the failing file's first 18 bytes |
| just-prs `vcf.py:49-55` | `register_vcf(chunk_size=8, concurrent_fetches=1)` | no defect recorded; tuning |
| just-dna-format | — | does not use polars-bio; its one indirect item is P10 |

Two sibling workarounds are now harmful rather than stale: just-dna-lite's INFO/FORMAT key drop (see P5)
and its `ALLELE_ID` blocklist. Both belong in just-dna-lite's `docs/FEEDBACK.md`, not here.
