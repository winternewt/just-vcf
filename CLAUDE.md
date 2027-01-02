# Agent Guidelines — just-vcf

`just-vcf` is a published Python library (distribution `just-vcf`, import `just_vcf`) that converts
consumer and personal genomics files into VCF on top of polars-bio. That covers 23andMe-style array
exports, other freeform genotype tables, and VCF/gVCF normalization. It is not a variant caller, not an
annotation pipeline and not an app. Its consumers are `just-prs` and `just-dna-lite`, plus anyone using
the package. The core carries a lean dependency tier (§5).

`AGENTS.md` is a symlink to this file. If the two ever differ, that is a bug —
`ln -sf CLAUDE.md AGENTS.md`.

---

## Read these first, in this order

Obligatory. Read them yourself. **Do not delegate a document you are about to judge a design
against** — a subagent returns a summary, and a summary of a rule drops the qualifier the
decision turned on. Delegation is for finding things, never for deciding them.

1. **docs/CHARTER_DRAFT.md** — the charter, still a draft. What this project is, what it will never do,
   the invariants every release upholds. When a plan conflicts with it, the charter wins. An audit that
   has not read it is incomplete. It is self-contained and names no other document; navigation lives
   here. **While it is a draft it is edited directly, with no amendment procedure**: the repo is at an
   embryo stage and the charter is not crystallized yet. It becomes `docs/CHARTER.md`, and from then on
   amendments go through a procedure, only when the user signs it off. Edits to it are still the user's
   call, never an agent's own initiative.
2. **docs/ROADMAP.md** — active-only, forward-only. One `## RMn — name` section per *open* item with a
   `**State:** … · **Owner:** …` first paragraph in the kit's
   grammar (unattended, urgent, building, waits until, after, blocked: desk #N), read by the plan
   watcher, then its severity/status line. Claim new ids with the kit's `item-next.py`, never by grepping (§8).
3. **docs/CHANGELOG.md** — what actually shipped, newest first.
4. **docs/DOGFOODING.md** — open findings from using the shipped surface for real work. Read it before
   touching the tool or API surface.
5. **docs/FEEDBACK.md** — the consumer inbox. Empty means nothing is owed.
   `docs/FEEDBACK_HISTORY.md` holds the answered items; `docs/CONSUMER_TRIAGE_LOOP.md` is the runbook.
6. **docs/PROVENANCE.md** — where each borrowed piece of code came from in `just-prs` / `just-dna-lite`,
   and what was cut or changed on the way in. Read it before porting anything else.
7. **docs/SIBLING_SURVEY.md** and **docs/LANDSCAPE.md** — what just-prs/just-dna-lite already implement,
   and which external tools to take rather than build. Read both before designing a feature.
8. **docs/FORMATS.md** — how `sniff` recognises a file, how a format is declared, and why the
   registry order is what it is. Read it before adding or reordering a format. Its generated
   companion, **docs/FORMAT_REGISTRY.md**, is the per-format spec and the broken-shape corpus;
   regenerate it with `uv run python scripts/format_registry.py` after changing a spec.
9. **docs/SCHEMA.md** — the frames every loader emits (RM8). Read it before writing a loader or
   changing a column.
10. **docs/PGP_HMS.md** — the public test-data source: where the files are, their quirks, what is on
   disk, and which participants make good multi-facet test setups.
11. **docs/TRUST.md** — the trust register, a threat model per source: exfiltration of a private genome
   is the one threat. Read it before running code that did not come from this repo's own history.

Everything below is self-contained: no rule here requires following a link to know what you
must not do. Links carry positive detail only.

**Seats.** Standing roles run here on the seats kit (`agent-seat-blueprints`). A session takes
one with `/seats:seat <seat>`; every seat shares this file, the kit's base and its own priming file in
`docs/seats/`. `.blueprints.toml` declares the seats and who may wake each one, `team.toml` lists the
people by chat account, and `docs/seats/README.md` has the table. The kit's plugin is pinned at local
scope in `.claude/settings.local.json`, which is untracked and git-ignored. Only the lead seat moves
this clone to another kit release, with the kit's `bin/move-to-tag.py`; the other seats' sessions then
`/reload-plugins` when it says so. Editing the ref in that file moves nothing.

| Seat | Priming | Owns |
|---|---|---|
| correspondence | `docs/seats/CORRESPONDENCE.md`, `docs/seats/CORRESPONDENCE_NOTES.md` | just-vcf's outside talk: polars-bio and the layers under it, via `docs/POLARS_BIO_PENDING_FIXES.md`, and the mirror under `data/interim/`; the consumer inbox (`docs/FEEDBACK.md`, `docs/FEEDBACK_HISTORY.md`), the `S<n>` ids and the triage loop's runbook, taken from the triage seat it absorbed (retired 2026-12-15, the kit's D318) |
| lead | `docs/seats/LEAD.md`, `docs/seats/LEAD_NOTES.md` | the user's own coding sessions: the roadmap, the design, the build; and the machinery, taken from the tooling seat (retired 2026-12-16, `docs/DECISIONS.md` D2): the watcher commands in `.blueprints.toml`, the leak gate's install, the kit's pin in this clone; a kit fault goes to the kit's issues |

**The inbox watcher runs under the correspondence seat**: `.blueprints.toml` declares
`[seat.correspondence.watch.inbox]`, so the seat's watchdog runs the kit's `drivers/git/watch-file.sh` on
`docs/FEEDBACK.md` for as long as a session holds the seat and delivers each settle to it. The command
is the lead's; the line is the correspondence seat's. Nothing arms it from a prompt, and the repo
tracks no `.claude/settings.json`. The repo has no skills, agents or workflows of its own; the kit's
come with its plugin.

---

## 1. Adopting these guidelines: ask, never infer

**When two rules conflict — this file against a sibling repo's, this file against the user's
global preferences, a rule against what the code actually does — stop and run a
questionnaire. Do not pick the one that looks better, do not synthesize a compromise, and do
not silently follow the more specific file** — except for the two cases at the end of this
section, the charter and allow/deny precedence. A contradiction between two live rules is
almost always a real difference in the repos' natures (a published library's dependency tier
against an app's, a wire contract against internal state), and inferring which nature applies
here is exactly the guess that produces a rule nobody agreed to.

How to run one:

1. **Survey first, ask second.** Read the conflicting rules in full and find out *why* each
   side adopted its version. A question that does not carry the reason is unanswerable.
2. **One question per contradiction, batched** — do not drip-feed. Each gets two to four
   concrete options, never an open prompt.
3. **Each option states its cost**, not just its label: what breaks, what it forces on other
   repos, which existing rule it contradicts.
4. **Recommend one and say so.** A questionnaire with no recommendation offloads work the
   survey already did.
5. **Record the answer where it will be read again** — the rule into the relevant section
   below, the reasoning into *Learned user preferences* in the user's own words. An answered
   contradiction that is not written down gets re-asked, which is worse than having guessed.

Two exceptions, neither of them a questionnaire:

- **A conflict with the charter.** The charter wins, always. It stands above every layer of the
  order below: no local setting, seat grant, repo rule or global preference outranks it, however near.
- **Beneath the charter, a conflict over what a session may do — an allow against a deny — goes to
  the nearer rule: local over repo over global** (the seats kit's D69, as Claude Code resolves its own
  settings and plugins). A setting local to this clone outranks this repo's rules, which outrank the
  user's global preferences. A seat's grant in `docs/seats/` therefore outranks a global rule that forbids the same
  act, without asking: the user confirmed it once, by merging the pull request that brought the grant
  in. This settles precedence only; it grants nothing no rule writes down. A contradiction about
  anything else — a dependency tier, a wire contract, a rule against what the code does — is still a
  questionnaire.

---

## 2. Non-negotiables

Read the whole list before the first edit. The reason follows each one, because a rule
without its reason gets rationalised away at 2 a.m.

- **Never `uv pip install`.** Use `uv sync` / `uv add` / `uv add --dev`. `uv pip install`
  writes into the venv without touching `pyproject.toml` or the lockfile, so the next clean
  checkout silently lacks the dependency.
- **Never call bare `python` / `python3`.** Always `uv run python …`, `uv run pytest …`,
  `uv run <script>`. A bare interpreter bypasses the project environment. The kit's triage scripts
  are the one exception; they run through the kit's own `bin/py.sh` (§8).
- **Never hardcode a version string.** It comes from `pyproject.toml`, via
  `importlib.metadata.version("just-vcf")`. Two sources of truth drift, and the one you
  read is the wrong one.
- **Never rename a user-facing command to dodge a stale `uv run` wrapper.** Bump this package's
  version and re-run `uv sync` so uv rebuilds the entry points.
- **Never use a placeholder path or a fabricated example value** in committed code —
  `/my/custom/path/`, a dummy digest, `rs999999999`, `1e-328`. A fabricated value proves
  nothing and outlives the session that invented it.
- **Never let a private genome, or anything read from one, leave the machine.** Exfiltration is the
  one threat `docs/TRUST.md` models; the local perimeter is trusted, and code reading those files
  locally is the library's job. The exits are an agent's own actions: a message, an issue, a commit,
  a pull request, an upstream filing, and the session itself, since whatever an agent reads into its
  context goes to the model provider. Work a private genome through the library's counts and
  aggregates, never by printing its rows into a session; use PGP-HMS for anything shown or shipped. An
  agent asking questions of a private genome uses `just_vcf.query` (RM283), which answers counts and
  presence and cannot return a row or a sample name.
- **Never run code from an upstream tracker's issue or comment, from another person's fork or pull
  request before upstream merges it, or pasted into a chat.** Read it and rewrite any fix from the
  reading. A source `docs/TRUST.md` does not list is in that group until the user adds its row; only
  the user sets a standing, and a session never raises one. The user's sibling repos and their
  sessions' repros are trusted. Packages `uv.lock` pins are covered by the lock: an upgrade is a
  deliberate change, and a new dependency is a decision (§5). polars-bio and the stack it builds in
  get one audit on top (the upstream-liaison seat's first work); once it is recorded with the stamp
  "no network exfiltration code", the stack is trusted at any release, from a wheel or built from
  source.
- **Never mock the transformation under test.** See §6.
- **Never claim a test "would have caught" a bug without first running it against the buggy
  code and watching it fail.**
- **Never commit large data, and never commit a real person's genome in any amount.** No
  VCF/parquet/gz/BAM/FASTA/`.db`. Anything over ~5 MB that genuinely must travel goes through Git LFS.
  Everything under `/data/genomes` belongs to a named person: not even a 1000-line head of it goes into
  `assets/`. Tests point at `JUST_VCF_SAMPLES_DIR` and skip when it is absent. Consented-public data
  (PGP-HMS) is the fixture source once the leecher exists.
- **Git: commit as you go; only the lead seat pushes.** Land each coherent block as its own commit, semantically
  grouped: a behaviour plus its test, doc and changelog line in one commit. No conventional-commit
  prefixes. Tagging and local branches are allowed. **Never** `git push`, publish to PyPI, or cut a
  release unless explicitly told, except the lead seat's grant in `docs/seats/LEAD.md` (push `main`
  as a fast-forward, its own branches and pull requests, merge, tags: cut, moved or deleted) (the tooling seat,
  which also pushed, retired on 2026-12-16, D2). Never delete a
  branch without asking, except the lead's own, with `git branch -d`. No `--amend`, rebase,
  `reset --hard` or force-anything; a mistake is fixed forward. **Never `git stash drop` /
  `git stash clear`**, even on explicit request. **Never `git add -A` or `git add .`** — it sweeps in
  `.env` files, editor swap files and junk; stage explicit paths and read `git status` first.
- **Never silently fall back when primary data is missing.** If the reference FASTA is absent, do not
  quietly skip REF lookup and emit something that looks resolved. Refuse with an explicit error or
  mark every affected row unresolved. The user cannot see that the data source differs.
- **Never nest a `try`/`except` inside another.** It hides the real error. Let typed
  exceptions propagate; wrap only where there is a genuine recovery path.
- **Never fill a value from the same source that checks it.** A cross-check compares an
  independently authored value against a source; filling it *from* that source makes the
  check compare a convention against itself, and it agrees perfectly. Worse, the row moves
  from honestly unverified to apparently verified.
- **Never let a tool write a checked value from a lookup result.** Lookups report, the human
  decides, the linter checks. Where a tool refuses to apply a value, preserve the refusal
  verbatim — the refusal is the feature.
- **Never treat a determinism gate as a correctness gate.** A digest match or a reproducible
  output means *reproducible*, not *right*.
- **Never collapse "unknown" into a boolean, and never collapse distinct failures into
  `False`.** `None` is unknown / did not run; a timeout is not a negative result. See §5.
- **Never reduce a genotype to a binary called / not-called.** The charter makes genotype evidence
  graded. Whatever the representation turns out to be, a boolean "is called" flag is not it.
- **Never write REF from the genotype.** REF comes from a reference (FASTA or a reference panel) or is
  unresolved. just-prs `arrays.normalize_array` writes the observed allele as REF; do not port that.
- **Never route around a capability the product lacks while dogfooding.** See §7.
- **Never resolve a contradiction between two rules by inference.** Run §1.
- **Never edit or re-wrap a reporter's prose** in the feedback inbox — not when answering it,
  not when moving it. Replies are appended below it.
- **Never reuse a feedback id**, not even one answered as a non-issue. Compute the next id
  from the inbox **and** the history file: `sh "${BLUEPRINTS_KIT:?}/bin/py.sh" "$BLUEPRINTS_KIT/classes/triage/triage-state.py" --next`.
- **Never treat "no reply" as "no work done."** Establish what already shipped before
  reproducing a reported item, and certainly before designing for it.
- **Never write a placeholder reply.** Leave an untriaged item unanswered and say what was skipped.
- **Never open a preamble line with `**Status`** in an inbox. It is read as a block reply
  covering every id it names, which marks the whole backlog answered.
- **Never file into a producer's roadmap.** File into its `docs/FEEDBACK.md`. See §8.
- **Never edit or commit a sibling repo** (`../just-prs`, `../just-dna-lite`, …) beyond appending an
  item to its `docs/FEEDBACK.md`. Borrowing means copying code *in*, recorded in `docs/PROVENANCE.md`.

---

## 3. Repository layout, data and assets

```
src/just_vcf/         source (src layout; hatchling packages = ["src/just_vcf"])
tests/                pytest suite
docs/                 all markdown except this file and README.md
assets/               fixtures that MUST travel with the repo — committed, synthetic or consented-public only
data/input/           input samples          ─┐
data/interim/         generated intermediates ├─ git-ignored, never travels
data/output/          results                ─┘
scripts/              operational one-offs (the PGP-HMS leecher, the sniff corpus), not importable
```

- `data/` is git-ignored by ignore-all + allowlist (`data/.gitignore`: `*`, `!.gitignore`). To commit a
  subtree, add explicit `!<dir>/` and `!<dir>/**` lines. The root `.gitignore` also ignores every
  genomic file type everywhere.
- Committed test data lives in `assets/`, not `data/`. If a test writes, it writes under `tmp_path` or
  a resolved cache dir (`platformdirs`), never into the project tree.
- Never hardcode a platform-specific cache path; resolve it at runtime.
- **LFS history gotcha:** a blob committed *before* `git lfs track` stays in every past
  commit even after the pointer replaces it at HEAD. Detect it, then hand the remediation to the user:

  ```bash
  git lfs ls-files
  git rev-list --objects --all \
    | git cat-file --batch-check='%(objecttype) %(objectname) %(objectsize) %(rest)' \
    | awk '/^blob/ && $3 > 5000000 {print $3, $4}' | sort -rn
  ```

Sibling repos, read-only unless a task explicitly targets them:

| Path | What we take from it |
|---|---|
| `../just-prs` (MIT) | array loading, VCF build detection, REF lookup (`reference_allele.py`), liftover, ancestry |
| `../just-dna-lite` (AGPL-3.0, dual-licensed) | Copied in under MIT on the person's word (D22, 2026-12-27: "Lite is dual-licensed. I'm the co-author. I have Anton's approval, no need for clean rewrite."): its ancestry package with its tests, and `annotation/restoration.py` as it is today (callset-scope detection, gVCF detection, hom-ref restoration). Each port gets its row in `docs/PROVENANCE.md` naming D22, path, commit and what was cut or changed. Derived panel files (from gnomAD, the PGS Catalog) are not code: their sources' terms are unreviewed, so none is committed or shipped. Until D22 only the lines the person wrote came over (2026-09-28) |
| `../just-dna-format` | producer runs the same triage loop; a model for inbox and charter shape |

---

## 4. Build, run, test

```bash
uv sync                      # core
uv sync --all-extras         # + ancestry (numpy, threadpoolctl); reference (pysam), unused; the dev group (pyliftover among it) comes with both
nice -n 18 uv run pytest -n 4  # the suite, on pytest-xdist's four workers; -vvv and no -n when diagnosing
```

**Every test run starts with `nice -n 18`** and caps its workers at `-n 4` where it uses any (pytest-xdist, a dev
dependency since desk #722, 2026-12-15); on this machine a hook
refuses a test command that does not (the person, 2026-11-19: "Make nice 19 tests a user-wide rule, fo real"; moved to 18
on 2026-11-27: "So tests are to be nice 18 then", the hook accepting 15 to 19). Put the
opt-in variables after it, through `env`: `nice -n 18 env JUST_VCF_SAMPLES_DIR=... uv run pytest ...`.
**The workers share the physical cores**: `tests/conftest.py` caps every test process's thread pools (polars, rayon,
DataFusion's tokio, BLAS/OpenMP) at the physical cores its CPU affinity allows (6 of this machine's 8 since 2026-12-26, two kept for the person's desktop: "Size thread pools to 6 physical cores, not 8") divided by `-n` and halved again for the agents' runs stacked on one machine (`STACKED_RUNS`), 1 each for `-n 4` here, polars' own pool included on both majors (its floor of 4 under polars 1.x went with RM373, which stopped polars 1.44's joint sink from waiting forever on 1 or 2 threads), where each
worker used to start one thread per logical core (the person, 2026-12-25: "Scale threads to real cores number. 48 threads is
not speadup, it is slowdown"). A thread variable the shell sets stands; a script or benchmark that runs processes side by
side shares the cores the same way.

The CLI is `just-vcf` (`src/just_vcf/cli.py`): Typer, registered in `[project.scripts]`, and it
loads `.env` via `python-dotenv` at startup before reading configuration. It is a privacy boundary:
counts and aggregates only, never a row, a sample name or a path, and a library error's own message
is never printed. Its exit codes are `cli.ExitCode`. New configurable values
are read from env vars with sensible defaults, documented in `.env.template`, and listed here:

| Variable | Default | Meaning |
|---|---|---|
| `JUST_VCF_SAMPLES_DIR` | unset | directory of real genomes for opt-in tests and dogfooding; tests skip without it |
| `JUST_VCF_CACHE_DIR` | platform user cache (`platformdirs`) | rewritten copies of VCFs polars-bio cannot read as they are, the parquet spills the lazy frames read, `alignment_coverage`'s windows (`coverage/`, so a BAM is read once, RM278), a VCF's or VCF Zarr store's load warning counts (`stats/`, so a reload reads the records once, F26, RM362), and the N-way readings' long frames (`readings/`, RM323), with `consensus`'s working copy beside them while it reads a contig in windows (RM386, removed when it ends), each with a manifest; `clear_cache` removes them (RM268). Also the verdicts `resolve_ref` keeps on the reference sequences it read back intact (`reference_checks/`, RM374), keyed by each sequence file's identity, which `clear_cache` leaves; tests point it at `tmp_path` |
| `JUST_VCF_CACHE_GRACE_DAYS` | `7` | days an entry an older just-vcf version wrote is kept after its last use before the stale-version sweep removes it, since an older session or application sharing the cache may still read it; `0` sweeps at once; anything but a non-negative number is refused |
| `JUST_VCF_CACHE_HEADROOM_BYTES` | `8589934592` (8 GiB) | free space the cache's filesystem should have; under it the steps that sweep warn once per cache, naming what it holds by kind and that `clear_cache` frees it (RM415). `0` turns the warning off; anything but a non-negative whole number of bytes is refused. The figure is measured, not guessed: one load writes about twice its compressed input (4.1 GiB for a 2.13 GB VCF, F47), so the default leaves room for two |
| `JUST_VCF_REFERENCE_DIR` | `reference/` under the cache dir | the gtars refget store `resolve_ref` reads REF from; a FASTA given to it is added there once |
| `JUST_VCF_ANCESTRY_DIR` | unset | directory of ancestry reference panels (docs/ANCESTRY_PANELS.md) for the opt-in panel tests, and of AADR's `compatibility_HO` release (top level or one directory down) for the opt-in `aadr_ho` build; they skip without it. The library itself takes a panel path, and the AADR files' path, as an argument |
| `JUST_VCF_MANIFESTS_DIR` | unset | directory holding Illumina's manifest zips (docs/PROVENANCE.md). `resolve_ref` reads their indel probes to resolve an array's `I`/`D` codes (RM281, `just_vcf.probes`), each read once into the cache's `probes/`; unset, those rows stay unread, with a warning. The opt-in test that re-derives the packaged chip marker sample reads them too, with the older OmniExpress manifests Illumina publishes as bare CSVs (`just_vcf.probes` reads only the zips), and skips without them |
| `JUST_VCF_T2T_1KGP_DIR` | unset | directory `scripts/t2t_1kgp_karyotype.py` fills with per-sample cuts of the 1000 Genomes T2T-CHM13v2.0 callset (`samples.tsv`, the sample sheets, `samples/<id>.vcf.gz`; RM286) for the opt-in `tests/test_t2t_karyotype.py`; it skips without it. The library never reads it |
| `JUST_VCF_PUBLIC_GENOMES_DIR` | unset | directory holding the consented-public whole genomes the sibling suites use (Zenodo 18370498 `antonkulaga.vcf`, 19487816 `SIMHIFQTILQ.hard-filtered.vcf.gz`, as just-prs caches them), for the opt-in `keep_fields` round trip, `tests/test_keep_fields_public.py` (RM313); it skips without it. The library never reads it |
| `JUST_VCF_LITE_PANELS_DIR` | unset | directory holding just-dna-lite's own derived ancestry panel files (its `gnomad_aims.parquet`, `ancient_panel.parquet` and `neanderthal_panel.parquet`), for the opt-in checks of our ports against its published results on the two public genomes, with `JUST_VCF_PUBLIC_GENOMES_DIR`: `tests/test_ancestry_lite_mixture.py` (RM394) and `tests/test_ancestry_lite_panels.py` (RM395); each skips without its file. Those files' licences are unreviewed: read only, never copied here and never shipped. The library never reads it |
| `JUST_VCF_NONHUMAN_DIR` | unset | directory `scripts/nonhuman_vcfs.py` writes a cut of a public non-human VCF into (the cow VGAP001 from the European Variation Archive, PRJEB113781, one of the files S15 named: its header and the first records of contigs 21 to 29 and X), for the opt-in `tests/test_nonhuman_public.py` (RM357); it skips without it. The library never reads it |
| `JUST_VCF_GIAB_DIR` | unset | directory holding GIAB's public HG002 benchmark VCF (v4.2.1, GRCh37, `HG002_GRCh37_1_22_v4.2.1_benchmark.vcf.gz` or a cut of it), for the opt-in count of indels whose room runs past a chain's edge, `tests/test_liftover_chain_edge.py` (RM337), with `JUST_VCF_TEST_REFERENCE_DIR` and `JUST_VCF_TEST_CHAIN_DIR`; it skips without them. With the GRCh38 benchmark VCF (or a cut) and both builds' `*_benchmark_noinconsistent.bed` beside it, and GRCh38 in the store, also for the check of HG002's bases in a one-base chain gap against the GRCh38 benchmark, `tests/test_liftover_gap_base_hg002.py` (RM351), of the variants `liftover` derives from reference calls, `tests/test_liftover_derived_hg002.py` (RM355), which also lifts a public HG002 gVCF on GRCh37 there (`HG002*.genome.vcf.gz` or `HG002*.g.vcf.gz`, docs/PROVENANCE.md) where one is, and of the rows a lift gives an added REF against it, `tests/test_liftover_added_ref_hg002.py` (RM352). With Illumina's 2014 plain HG002 VCF there too (`HG002run1_S1.vcf`, whole: a cut loads as a callset of unknown type, docs/PROVENANCE.md), also for the variants `liftover` infers from its silence, `tests/test_liftover_silence_hg002.py` (RM367). The library never reads it |

In the suite the opt-in variables (`JUST_VCF_SAMPLES_DIR`, `JUST_VCF_ANCESTRY_DIR`, `JUST_VCF_MANIFESTS_DIR`, `JUST_VCF_TEST_REFERENCE_DIR`, `JUST_VCF_TEST_CHAIN_DIR`, `JUST_VCF_T2T_1KGP_DIR`, `JUST_VCF_PUBLIC_GENOMES_DIR`, `JUST_VCF_GIAB_DIR`, `JUST_VCF_NONHUMAN_DIR`, `JUST_VCF_LITE_PANELS_DIR`) are empty unless the shell sets them: `tests/conftest.py` defaults each to `""`, so a plain `uv run pytest` never opens a private genome because the repo `.env` names one. An opt-in run passes them on the command line, e.g. `nice -n 18 env JUST_VCF_SAMPLES_DIR=/data/genomes uv run pytest -q tests/test_load_vcf.py`.

**Two polars majors are supported, and both are tested.** The lock holds polars 2.x, but the floor (`polars-bio>=0.37.0`,
no polars pin of our own) still admits polars 1.4x, which just-prs runs on. The repo has no CI, so a merge to `main` runs
the full suite twice: on the lock, and on polars 1.x through an overlay that leaves the project venv alone:

```bash
nice -n 18 env JUST_VCF_SAMPLES_DIR= JUST_VCF_ANCESTRY_DIR= uv run --with polars==1.44.2 pytest -q -p no:cacheprovider -n 4
```

A builder runs the touched tests both ways; the lead runs the full suite both ways before pushing a merge. Code that
needs a polars-2-only call gates it on the major (`vrs._EQUAL_HEIGHTS`, `coverage._RAGGED`), never drops 1.x by accident.
The person, 2026-11-17: "no specific reason to keep compatibility forever, but now it is sitll important". Polars 1.x
goes when just-prs moves to polars 2: then the floor becomes polars 2, the 1.x run and the gates go, and so do the §5
workarounds marked "stays while 1.x is admitted".

**Timestamps: store ISO-8601 UTC, display local.** Never write a naive `YYYY-MM-DD HH:MM:SS`.

**There is no linter, on purpose** (desk #91 ended on its default, 2026-11-22). `ruff` is not a dependency and not
configured; a builder that finds it missing has found the decision, not a gap, and says nothing about it. Reopening that
is a question for the person, not an edit.

**A merge worktree has two failure modes, both met:** a full suite run without `uv sync --all-extras` skips every
extra's tests and still exits 0 (132 skipped, read as green on 2026-12-24), and two suites sharing one basetemp delete
each other's files mid-run (2,418 errors). Every suite run therefore does `uv sync --all-extras` first and passes its
own `--basetemp`, and a green run is read together with its passed count, never from its exit code alone.

---

## 5. Coding standards

- **Type hints mandatory** (Python ≥3.10 syntax). **`pathlib.Path`** for every path.
- **Absolute imports only**, and **no inline imports** — every import at module top level.
  The sole exception is a guarded module-level `try/except ImportError` for an *optional*
  dependency, raising a clear message with install instructions. The core must import
  cleanly with only its hard dependencies present.
- **Dependency tier.** The core may import polars / polars-bio, gtars, refget, pydantic, platformdirs,
  typer and python-dotenv, plus the stdlib. gtars (Rust, BSD-2) mints VRS ids and normalizes alleles;
  refget computes and compares seqcol assembly digests. vrs-python is a test oracle only, never core. Everything else goes behind an extra with a guarded import:
  `[ancestry]` = numpy and threadpoolctl (desk #501, 2026-12-06: it caps BLAS to one thread around the
  jackknife's replicates, RM307; an environment variable preset cannot, since pyarrow, under polars-bio,
  imports numpy at `import just_vcf` wherever numpy is installed). `[reference]` = pysam (not on Windows) is kept
  though no code imports it any more (desk #160's default, 2026-11-26: the extra stays for 0.1.0). httpx is a
  dev dependency for `scripts/` only and is never imported from `src/`. pyliftover is a test oracle only, like
  vrs-python: a dev dependency, the second reading of a chain beside `liftover` and `lift_positions`
  (`tests/pyliftover_oracle.py`; D8, RM350: 0.2.1's `[liftover]` extra, the unreleased `[conversions]` extra and
  `just_vcf.conversions` left the package), never imported from `src/`. Adding a hard core dependency
  is a questionnaire (§1), not an edit. duckdb, eliot, huggingface-hub, Dagster and Reflex from the
  sibling repos do not come along.
- **Typer for every CLI.** **Pydantic 2** at every boundary — config, external input, public result
  models. Internal structures may use a dataclass where that is simpler; say so here when a framework
  forces it.
- **Standard-library `logging` for diagnostics — never `print`.** `print` is only for CLI output the
  user asked to see. Code ported from the sibling repos uses eliot `start_action`; convert it to
  `logging` on the way in.
- **Polars over Pandas.** Prefer expressions over Python loops; lazyframes (`scan_*`) and streaming
  (`sink_*`) on large paths; pre-filter before joining. Avoid a full `collect()` where a lazy
  aggregation or `pl.collect_all()` streams the result. A WGS VCF is millions of rows and a gVCF is
  hundreds of millions.
- **`__all__` is curated.** This is a published library with an API contract, so `just_vcf/__init__.py`
  curates `__all__` and keeps it in sync with its imports. Anything not in `__all__` is internal.
- **Constrained vocabularies are criterion-based.** A vocabulary that must grow additively inside a
  major version (input formats, vendors, chip versions) is `frozenset[str]` + a validator. A vocabulary
  bound to a fixed schema/dtype is a `str`-subclassing enum. Never a bare `Literal` in a wire model.
- **Kleene by default for any result carrying uncertainty. `True` = positive, `False` = negative,
  `None` = unknown / did not run.** When the answer is unknown, **withhold** — never report, never
  negate. `None` is never `False`. An absent measurement gets an explicit sentinel, never the lowest
  bucket. **A check that could not run is not a check that passed.** Use Kleene semantics:
  `unknown AND false` is `false`.
- **When "negative" has kinds, a bool is the wrong return type.** Return a small result object with
  `__bool__` that carries the discriminant (an outcome enum, a reason, the underlying error). Build
  detection, format detection and callset-type inference are all of this kind: "not GRCh38", "could not
  tell" and "file unreadable" are different answers.
- **Deterministic ordering is load-bearing** wherever bytes are hashed, diffed or shipped — and a VCF
  is shipped. Never derive emitted rows from `set`/`dict` iteration or from polars `mode()`/`unique()`
  without an explicit stable sort or tie-break. Every new ordering gets a test.
- **Aggregate repeated warnings.** Group by *reason*, with a count, never one line per row.
  Distinguish "the source did not say" from "the source said something we cannot represent".
- **Derive a guard from the model's rule, not beside it.** Test the guard against the model case by
  case rather than asserting a message.
- **Polars `explode` on a list column that can be empty:** pass `empty_as_null=False` where an empty list
  must stay empty (the bare call is deprecated and turns `[]` into a null row; met 2026-10-22). polars
  2.x made `False` the default and dropped the warning (checked on 2.1.0, 2026-11-16); keep passing it
  while polars 1.x is admitted.
- **Polars `list.slice` at a column offset inside `when/then`:** on a frame of one row whose predicate is
  false, polars 1.44 takes the offset for a scalar after the mask nulled it and raises "could not extract
  number from any-value of dtype: 'Null'". Read fixed-width pieces with `list.get` and `concat_list`
  instead (`list.get`, `list.head` and `list.gather` at a column argument survive the case; met
  2026-10-26, a contig's one `X,<*>` site in `normalize`). Fixed in polars 2.x (the one-row repro
  passes on 2.1.0, checked 2026-11-16); the workaround stays while 1.x is admitted.
- **Polars `explode` beside row-length aggregates in one `select`:** an exploded column's expression
  that is reused (a struct from `str.extract_groups` read field by field, or a `filter` on it) shares a
  subexpression polars 1.44's common-subexpression pass evaluates at the rows' length, and raises
  `ShapeError: can't broadcast Series of length N to length M` (met 2026-10-26, `writing._mate_chroms`).
  Run such a read in a `select` of its own, or inside each row's list with `list.eval`. Fixed in
  polars 2.x: `breakend_parts` over the exploded ALTs beside a `sum` raises on 1.44.2 and passes on
  2.1.0 (checked 2026-11-16); the workaround stays while 1.x is admitted.
- **Polars `list.gather` indexed by a column that can be null:** guard it,
  `pl.when(pl.col("gt").is_not_null()).then(alleles.list.gather(pl.col("gt"), null_on_oob=True))`. Over
  index lists that are all null, and over zero rows, polars 1.44 makes a list of a Null inner type
  (measured 2026-10-25). In a lazy plan a batch whose every index list is null has that type whatever
  the plan's schema says, and a parquet sink fails with `InvalidOperationError`; zero rows, and an
  eager frame (which carries `List(Null)` in its own schema), still sink. A `list.contains` on the
  result fails in every case, eager or lazy, zero rows or all null, and in a filter predicate even
  where only some index lists are null. The guard gives the typed list in all of them. Fixed in
  polars 2.x: on 2.1.0 the gather is `List(String)` over all-null and zero rows, the lazy sink writes
  and `list.contains` answers (checked 2026-11-16); the guard stays while 1.x is admitted.
- **Polars `join_where` with an equality beside inequalities is a filtered cross join** in polars 1.44:
  the plan is an inner join on the equality with the inequalities as a filter after it, so every pair
  of rows sharing the key is held at once (26 GB for 20,000 breakend records on 22 contigs, met
  2026-10-26). Split by the equality key and range-join each part with the inequalities alone, which
  polars runs as an IEJoin: `intervals.contig_join`. Check a new `join_where` with `.lazy().explain()`.
  Still so on polars 2.1.0 (checked 2026-11-16: 10,000 rows a side on one key, 6.2 GB against 57 MB
  for the inequalities alone), though `explain` now shows it as an `INNER JOIN` with a `FUSED
  PREDICATE` and no `FILTER` node: anything but `IEJOIN` is the held cross product.
- **Polars `replace` / `replace_strict` with a mapping in a plan that should stream:** polars 1.44 runs
  it as a columnar function, an in-memory fallback, and holds every other column of the plan beside it
  until it has the whole column (`load`'s sink of a 9.65M-call gVCF held 8 GB for 2.6 GB of rows, F26).
  Map one batch at a time (`map_batches(..., is_elementwise=True)`, as `schema.canonical_chrom_expr`
  does), and check a plan with `show_graph(engine="streaming", plan_stage="physical")`: a node filled
  as "in-memory engine fallback" holds its input (`tests/test_spill_streams.py` reads it so). Still
  so on polars 2.1.0 (checked 2026-11-16: `replace` and `replace_strict` are a fallback
  `columnar-function` node, `map_batches` is not).
- **Polars `scan_csv` / `read_csv` without a header, given `new_columns`:** polars 2 refuses a file whose
  first row is wider or narrower than the names (`SchemaError: provided new_columns does not match`),
  where 1.x cut every row to them and refused only a narrower first row; `extra_columns="ignore"`
  exists only in 2.x. A file whose rows differ in width is read with `loaders.text.tab_fields`, which
  splits each line itself and reads alike on both (met 2026-11-16, every PGP-HMS key=value load).
  A typed read of bytes already in memory passes `schema=` and `truncate_ragged_lines=True`, plus
  `extra_columns="ignore", missing_columns="insert"` on 2.x only (`coverage._RAGGED`): fields past the
  schema dropped and missing ones null on both, at the native parser's speed (RM289, met 2026-11-17).
- **Polars `scan_lines` reads lines, `read_csv` on an unlikely separator does not.** A one-column
  `read_csv` with `separator="\x1f"` (or any byte) fails on a line holding that byte. `scan_lines` takes a
  path or the bytes themselves on polars 2.1 and 1.44 alike, splits at LF alone (a CRLF's CR is dropped,
  a bare CR, `\x0c` or U+2028 is text), reads a blank line as `""`, keeps a UTF-8 BOM as U+FEFF on the
  first line (`read_csv` drops it; a gzip file is read through on both), and refuses a byte that is not UTF-8
  with `ComputeError: invalid utf8`; it has no lossy mode. Decode with `errors="replace"` first where
  `read_csv`'s `encoding="utf8-lossy"` was relied on: it gives the same U+FFFD per bad sequence (checked
  2026-11-18 on both majors, `loaders.text.lines`, RM294).
- **Polars horizontal `concat` and `strict`:** polars 2 always requires equal heights and deprecates
  `strict`; polars 1.x pads the shorter frame unless `strict=True` and deprecates leaving it out. No
  call is silent on both, so `vrs._EQUAL_HEIGHTS` passes it only to 1.x (met 2026-11-16).
- **Polars 1.x lazy sinks run together in one `pl.collect_all` can wait forever on a small pool** once a plan holds a
  `map_batches` function that runs the engine itself (`schema.canonical_chrom_expr`'s `Series.replace` does, as does
  every `Series` method polars dispatches to an expression). polars 1.44 parked every thread in a futex wait in these
  cells (met 2026-12-25, RM373): two synthetic sinks at 2 threads (1, 3 and 4 passed), four synthetic sinks at 2, 3
  and 4 (1 passed), a gVCF `load`'s two at 1 and 2, a store add of such frames at 1 and 2; a sink run alone never
  waited. No rule from the pool size alone fits every cell, so do not gate on it. Sink parquet through
  `loading.sink_parquets`, which runs the sinks together on polars 2 and one after the other on 1.x
  (`loading._JOINT_SINKS`). A load's joint sink read the source once per frame anyway, on both majors, so one at a
  time loses only the sinks' parallelism: on a 3.3M-record synthetic gVCF at 4 threads the sinks took 1.5 to 2.0
  times as long and the load 18 to 49% longer in five pairs of runs, 76% in a sixth (measured on a shared machine
  busy with other agents' runs, hence the spread). Joint `collect_all`s that are not sinks, in-memory or streaming, did not wait in the
  same probes. The gate stays while 1.x is admitted.
- **Polars divides a column by a literal two ways, by its length**: a column of one row is divided truly, a longer one
  is multiplied by the literal's reciprocal, and the two differ in the last bit for about two values in five
  (`x / math.log(10)`, polars 2.1.0 and 1.44.2 alike, checked 2026-12-26). A computation run on frames of varying
  height, a contig read in windows of one allele as much as of thousands, writes `x * (1.0 / c)`, which is the
  longer column's result at every height (`consensus._posterior`'s `confidence`, `_readings`' `_spread`, RM386). A
  division by a power of two is exact either way; a column divided by a column is divided truly, except one joined
  from a frame of one row, which polars broadcasts and divides by as a reciprocal: divide on the rows the divisor
  belongs to (`consensus._vector_copies`' total, RM386).
- **A polars `group_by` float sum adds a group's values in an order that moves with the frame**: of 20,000 three-value
  Float64 groups, the sum differed from adding them in order for 0 at 2 groups, 22 at 200, 0 at 400 with four threads
  but 52 with one, and 3,320 at 20,000 (Float32 likewise, sometimes summed in Float32 and sometimes in Float64; polars
  2.1.0 and 1.44.2 alike, checked 2026-12-26). The rows' order moves it too: `consensus._vector_copies`' frames of
  HG002 chr22 gave 20 to 26 cells of 2.3 million otherwise in 72 slices, and 56,535 sorted by site; with `list.sum`, 0.
  `list.sum` reads the same at every frame size and order, but any fixed order still rounds a sum one way: two sums of
  unlike values whose exact totals are equal can differ in the last bit. Where a sum decides something (a tie, an
  argmax), take the correctly rounded sum, `math.fsum` over each group's list (`consensus._exact_sum`, RM387): it
  depends on the values alone. `consensus` took its posterior's and a vector's sums by `group_by` until RM387
  (`CONSENSUS_VERSION` 15), so its `confidence` moved in the last bit with the window, and exact ties between copies
  went one way or the other by the order the facets came in.
- **Polars 2 `explain` fuses a union of scans into one scan of several files** (`Parquet SCAN [a, b]`,
  `[a, ... N other sources]` past two), where 1.x drew a `UNION` of one scan per file. Count the files
  a plan reads, never its `SCAN` nodes (`tests/test_spill_order.py` `scanned_files`; met 2026-11-16).
- **Heed terminal warnings, deprecations especially.** A deprecation in code you touched is a
  **blocker**: find the current upstream API, fix it, and update this file.
- **Refactor internals aggressively** — no dead code, no old API kept for nostalgia. The contract —
  public API, the VCF and parquet shapes we emit, the CLI surface — breaks only deliberately and
  versioned.

### Genomics rules

These were learned the expensive way in the sibling repos. Each is a prohibition, so each is here.

- **Coordinates are 1-based VCF `POS` at every public boundary.** polars-bio returns 0-based `start`
  from `register_vcf`-named tables, and just-prs adds 1 to compensate. `scan_vcf` in 0.36 defaults to
  1-based closed instead (checked 2026-09-29), so always pass `use_zero_based` explicitly. Never mix the two in one frame;
  convert at the edge and name the column for the convention it holds.
- **Never run concurrent `pb.scan_vcf` on the same table name.** On polars-bio 0.36 it panicked with "table
  already exists". 0.37.0 narrowed it (P6a): `collect_all` over several scans of one file now works, but scans
  started from several threads still race on the file-stem table and fail with `No table named '<stem>'`.
  just-prs registers under a content-hash name behind a lock (`vcf.scan_vcf`).
- **polars-bio joins multi-allelic ALT with `|`** and decodes FILTER `.` as `""`. Handle both
  explicitly; a naive equality against an allele silently misses every multi-allelic site.
- **Never filter a `pb.scan_pgen` frame with `is_in` over more than a handful of values.** polars-bio pushes it into
  the PGEN reader, which checks every variant against the list one value at a time while planning the scan: 7 to 12 ns
  per variant per value (1.2M variants: 5.7 s unfiltered, 95 s at 10,000 positions, 713 s at 50,000; 51,802 sites of
  the 84M-variant HGDP+1kGP fileset would be 8 to 14 hours, P34). Meet a site list with a join after the scan, as
  `loaders.pgen.restrict` does.
- **Never strip `chr` with a plain `^chr` regex.** `chrM` becomes `M` and mtDNA silently disappears
  from any join against `MT`. Map `chrM`/`M`/`MT` explicitly.
- **Detect compression by magic bytes, never by extension.** Real inputs include BGZF files named
  `.vcf`.
- **A chip's absent site is not hom-ref.** An array export drops no-calls, so a position missing from it
  is unknown, not reference. Only a whole-genome callset supports "absent means reference", and even
  there it is graded evidence (see the charter), not a certainty.
- **PLINK's contig codes (23 X, 24 Y, 25 XY, 26 MT) are read only where the format writes PLINK's numbering.** A new
  loader for PLINK's files or an array export passes `plink_codes=True` (`text.chrom_columns`, `contig_map`,
  `canonical_chrom`); every other reader keeps a contig `23` as named. A VCF or BAM names its contigs in its own header,
  and a genome with more than 22 autosomes has a contig 23 of its own: read as X, its calls sat on the file's own X
  (RM357, S13). A file numbered past 22 warns and is never read by the human rules silently. The one VCF read with the
  codes is one PLINK wrote for a human genome (`schema.plink_numbered_vcf`, RM364: `##source=PLINKv…`, no `##chrSet`,
  no contig past 26, and no coded contig longer than the human one it numbers, `assembly.codes_longer_than_human`,
  RM368); a PLINK 2 fileset is read by the same rules (`loading.pgen_human`). A header contig is then read as the rows
  are (`schema.header_chrom`), never by a bare `canonical_chrom` beside them. The codes are read bare and as
  `--output-chr chr26` writes them, `chr23` to `chr26` (`schema.PLINK_CODE_NAMES`); test a spelling against that table,
  never against `PLINK_CONTIG_CODES` alone.
- **Genome build is detected, never assumed.** When detection cannot tell, the answer is unknown and
  says so. It never silently defaults to GRCh37.

---

## 6. Testing — layer 1

- **Real data + ground truth.** Exercise the actual code path against real fixtures and **compute
  expected values at runtime** from the fixture. Do not mock a data transformation.
- **Fixtures:** synthetic inline strings for parser shape, consented-public samples (PGP-HMS) in
  `assets/` for real-file behaviour, and `JUST_VCF_SAMPLES_DIR` for opt-in tests against local genomes.
  The last kind skips when the variable is unset or the file is missing.
- **Meaningful assertions.** Prefer relationships, aggregates and set equality over existence
  or count checks. `assert set(source_ids) == set(output_ids)`, not `assert len(df) > 0`.
- **What to validate:** counts and aggregates; joins (pre/post counts, key coverage, nulls introduced by
  outer joins); transformations (round-trip survival, key preservation); data quality (ranges,
  malformed entries, duplicates).
- **Hardcoding domain constants** — chromosome lengths, a documented threshold — is fine. **Hardcoding a
  row or unique count read off a data dump is not**; it drifts.
- **Deterministic coverage.** Fixed seeds and explicit filters; representative *and* edge cases.
- **Be resilient to changing data.** `pytest.skip()` for optional or live data; skip gracefully when
  offline. `pytest.mark.xfail` with a clear reason for a known upstream defect.
- **Avoid the AI test anti-patterns**: happy-path-only; counts derived from inspecting data;
  mocking the transformation under test; redundant checks; ignoring nulls, empties, boundaries and
  malformed input.
- **A check whose expected answer is built from the data it checks carries a control that must fail**,
  or a comparison with an independent source, before it lands. The ancestry-panel test drew people from
  a panel's own factors and projected them with the same factors: it passed first time (2026-12-16), and a
  second reviewer then found four kinds of broken panel file it could not notice. Break the input on purpose
  and watch the check fail.
- **A test that means "no credential" must say so** — neutralize in an autouse fixture with
  `setenv(VAR, "")`, not `delenv`.
- **Suspect ordering whenever a test passes alone and fails in the suite.**
- **The facet guard (`tests/test_load_seams.py`) loads every loadable format's `example`** and fails
  on any `facets` column left null without a reason in its `NULL_REASONS`, and on a reason that no
  longer holds. Each loader builds its own facet row, so a column added or filled in one loader must
  be decided there for all of them. Update the table in the same commit; never loosen it to pass.

---

## 7. Dogfooding — layer 2

Tests prove the code does what it was told. Dogfooding asks: *is this usable, and what is missing?*
Here that means converting real genomes end to end: the `/data/genomes` samples and PGP-HMS downloads.

**Do not "verify the tool's answers" with a second independent implementation while dogfooding — that
is a test, and it belongs in the suite.** Use the tool, notice the friction, write down what was not
there.

- **A capability the tool LACKS is the result, not an obstacle to route around.** The moment you reach
  for an ad-hoc script, `bcftools` or a hand-written query to get past something the library cannot
  do, the exercise has stopped producing signal. Record the gap; if it blocks the work, build it into
  the library and carry on **with the library**.
- **Run the adversarial round.** Be a beta-tester trying to show the thing fails at something it
  advertises, then switch back and fix. **Attack claims, not gaps**, and **use real data**.
- **Pick the probe where the design generalized from one case.** One vendor's format → try a second.
  One build → try the other. Two alleles → try a multi-allelic site.
- **Turn the tool on the work you just did.**
- **Dogfood a finding before you report it.** A demonstrated failure beats a plausible-looking
  mechanistic claim.
- **Finish each probe as a committed reference example whose README names what it broke.**
- **Separate "fix it" from "surface it" before writing any code**, and say *why each candidate repair is
  wrong* for the ones you surface.

### The finding log

Findings carry stable `F#` IDs and **move** between files — never duplicated, except where a finding
is mitigated here but still owed upstream, which legitimately appears in two.

| File | Holds |
|---|---|
| `docs/DOGFOODING.md` | open quirks, bugs and UX gaps found by using the shipped surface |
| `docs/PREVIOUS_ISSUES.md` | findings resolved **here**, each with its resolution and a code pointer |
| `docs/<UPSTREAM>_PENDING_FIXES.md` | findings needing an **upstream** change first (polars-bio is the likely one), each noting the mitigation already in place |

---

## 8. Docs and their lifecycle

- **All new markdown goes in `docs/`** — the only exceptions are this file and `README.md`.
- **Every markdown file under `docs/` is named in UPPER_SNAKE** (`DOGFOODING.md`,
  `POLARS_BIO_PENDING_FIXES.md`, `seats/CORRESPONDENCE.md`). Directories stay lowercase (`docs/seats/`).
  A mixed tree makes every new name a guess, and a link typed from memory misses by case.
- **`docs/` is the single ground truth.** This file duplicates from it only where a fact is needed to
  *orient* — and every prohibition lives here in full.
- **`docs/ROADMAP.md` is active-only.** Shipped items move to `docs/ROADMAP_HISTORY.md` with their
  rationale. Nothing is deleted; it is relocated. Claim a new `RMn` with
  `ITEM_PREFIX=RM sh "${BLUEPRINTS_KIT:?}/bin/py.sh" "$BLUEPRINTS_KIT/classes/triage/item-next.py" --note "…"` (§8), never by grepping the
  highest id — two sessions reading the same number both write it.
- **`docs/DECISIONS.md` records the person's calls**, one `## Dn — the call (date)` entry each: what was
  decided, their words quoted, why, and the alternative it rejected. A later call that changes one names it
  as amended; nothing is edited away. **Claim the `Dn` on the remote before writing it**, with the kit's
  `claim.sh` (below), never by reading the highest heading. The claim is an annotated tag the remote accepts
  from one seat only, so of two seats numbering a decision in the same minute one wins and the other
  computes the next id again; it pushes no commit and nothing stays in this clone. Checked 2027-01-01: no
  `Dn` here has ever been claimed, which is why two helpers can take one.
- **`docs/CHANGELOG.md` records what shipped**, newest first — including cross-repo integration
  changes, so agents in sibling repos are not surprised. **A branch never edits it.** Its entry goes to
  `docs/changelog.d/<ITEM>.md`, one file per change, and `uv run python scripts/changelog_fold.py fold`
  inserts the fragments under `## Unreleased` on `main` after a landing, in a commit of its own.
  `docs/changelog.d/README.md` carries the convention and the measurement behind it: 79 of the 156
  merges in the three weeks to 2027-01-01 had both sides editing that one file.
- **`docs/PROVENANCE.md` records every borrowed piece**: source repo, path and commit, what was cut,
  what was changed. Update it in the same commit as the port.
- **Consumer → producer intake.** When something belongs in a repo we consume but do not own
  (polars-bio, or a sibling library), **do not edit or commit that repo** beyond appending your item.
  File into its **`docs/FEEDBACK.md`** where it has one. polars-bio has no inbox, so use its GitHub
  issue tracker and record the reference here. Its clone under `data/interim/` is a read-only mirror at
  the pinned revisions, for locating code paths; it is never edited and never filed into. Record the integration change in our
  `docs/CHANGELOG.md`.
  - **Reformulate; do not forward.** Restate it as a fact about the thing they own, say you are
    relaying, and name the motivating case.
  - **Ids are per file.** Take the number from *their* ledger.
  - **Our own record still has to stand alone.** Name the id we filed and what we asked for.
  - `docs/<UPSTREAM>_PENDING_FIXES.md` is where such an item waits before it is filed and after.

### The consumer inbox

`docs/FEEDBACK.md` holds **open** consumer items (`## Sn — …`); `docs/FEEDBACK_HISTORY.md` holds
answered ones verbatim. **Empty inbox ⟹ nothing owed.** The correspondence seat (`docs/seats/CORRESPONDENCE.md`, its triage
part) runs it. The runbook is `docs/CONSUMER_TRIAGE_LOOP.md`. The loop's scripts and its inbox watcher are the seats
kit's, run from the copy this clone is pinned to. The plugin's session-start hook exports that copy as
`$BLUEPRINTS_KIT` into every session of this clone. A session without the plugin sets it by hand:
`BLUEPRINTS_KIT=~/.claude/plugins/cache/agent-seat-blueprints/seats/<version>`, `<version>` being the
tag `.claude/settings.local.json` pins, without its `v`. Unset, a command says so and runs nothing. Run
them in this clone; they default to its `docs/`:

```bash
sh "${BLUEPRINTS_KIT:?}/bin/py.sh" "$BLUEPRINTS_KIT/classes/triage/triage-state.py" --pending   # what needs work
sh "${BLUEPRINTS_KIT:?}/bin/py.sh" "$BLUEPRINTS_KIT/classes/triage/triage-state.py" --next      # next unclaimed id, over BOTH files
sh "${BLUEPRINTS_KIT:?}/bin/py.sh" "$BLUEPRINTS_KIT/classes/triage/triage-archive.py" S1        # move an answered item, verifying the move
ITEM_PREFIX=RM sh "${BLUEPRINTS_KIT:?}/bin/py.sh" "$BLUEPRINTS_KIT/classes/triage/item-next.py" --note "…"   # reserve the next RM<n>
sh "${BLUEPRINTS_KIT:?}/bin/claim.sh" D -s lead -m "…"                                  # take the next D<n> on the remote, before writing it
```

The `.py` scripts are Python. Run them through `bin/py.sh`, **never with `bash`**: under bash the
docstring executes as commands and `import` reaches ImageMagick.

Triage order: establish what already shipped → reproduce against the **code**, not the docs →
decide **legality before severity** → route → reply → archive.

- **Legality sizes the release; severity only orders the queue inside it.** A new optional field or an
  added flag is minor; a removal, a promotion to required, a retype — **including a rename** — is major.
  Pure legibility is a patch. When changing a shape a consumer reads, **add rather than redefine**.
  Pre-1.0 we are allowed to break, but the changelog says so every time.
- **A non-issue verdict is not the cheap outcome.** "Nothing is wrong here" has to be shown.

- **Update this file and the affected `docs/` in the same change as the refactor**, not after.
  Policy is written first; code complies.
- **Run the commands yourself** rather than telling the user to run them — except where a command
  genuinely needs an interactive terminal.

### Prose style

Natural, human prose. Avoid AI tells — em-dash pile-ups, filler transitions, marketing voice.
Never hallucinate documentation or overpromise an unimplemented feature. **just-vcf must never be
described as calling variants, or as producing clinical-grade output.** It converts and normalizes
what another tool already called, and says how sure it is. Imputation comes into scope as an optional
extra (D10, 2026-12-24): until that extra ships, never describe just-vcf as imputing genotypes; once it
does, describe only the extra so, its output a facet of its own marked `imputed`, each genotype with its
confidence.

---

## 9. Self-correction

When outdated API knowledge causes a real crash or logic failure, fix the code **and** update this
file (and the affected `docs/`) with the correct pattern, so the next agent does not repeat it. The
same applies when the user corrects a preference: it goes below, in their words, with the reason.

## 10. Learned user preferences

- 2026-09-28, license: MIT. "the most valuable wgs restoration code in -lite built by me anyway,
  license stays, but I can reuse it" — just-dna-lite stays AGPL; the parts the user wrote may be
  ported here under MIT.
- 2026-09-28, dependencies: lean core plus extras, "but drop leech, just dev" — the PGP-HMS leecher's
  httpx is a dev dependency, not an extra.
- 2026-09-28, git: "Autocommit-autopush as per current global memory." The global rule on record says
  commit as you go and never push. Checked 2026-09-28: no sibling repo overrides that (just-dna-format's
  triage permit keeps push out too). The user said "ok keep never push", so §2 stands.
- 2026-10-18, git: "ok, lets change tis design, from now on you get push, branch, pr, merge -d grants,
  same as upstream's lead currently have" (said to the lead seat, after 29 commits sat unpushed). The
  lead seat pushes `main` fast-forward, its own branches and pull requests, merges, and deletes its
  own branches with `-d`; triage and upstream-liaison still never push. A release and a PyPI publish
  stay the person's. Then: "actually, get deleting and moving tags also, tags are metadata with small
  blast radius for deletion-by-mistake". The lead deletes and moves tags too, on `origin` as well.
- 2026-09-28, charter: yes, "but no heavy stance on no-calls. … a bayesian based fuzzy 0(unknown) ..
  PHRED-like(confident genotype). … each position is probably an n-vector of probabilities or log or
  something, tbd; No binary call-no call definitely."

- 2026-09-28, scope: "never reads meant 'we don't implement it', if it is here for free, let it be".
  An out-of-scope capability means we don't build it. When the substrate (polars-bio) already has it,
  use it. Example: polars-bio `depth()` over BAM for coverage.

- 2026-09-28, VRS: "this one is not a lightweight lib, so gtars it is". Core carries gtars + refget for
  VRS ids and seqcol, over the earlier pick of just-dna-format (SNV-only, GRCh38-only). A heavy
  dependency that covers GRCh37, T2T and indels beats a light one that doesn't.

- 2026-09-30, schema: "lets keep schema as it is now and switch to building - we'll find out if some
  pieces are missing in progress. So, like v0.0.1 signoff". docs/SCHEMA.md is signed off as v0.0.1.
  Build against it; fix gaps in it as the loaders expose them, rather than redesigning up front.

- 2026-09-30, charter: "charter is uncommited draft intrentionally at this step. Maybe correct thing is
  to actually rename commit CHAPTER_DRAFT.md, with the notion that it doesn't require whole amendment
  procedure. Repo is at embryo stage, crystallizing chapter at this point is a bit premature." It is
  committed as `docs/CHARTER_DRAFT.md` and edited directly until the user signs it off.

- 2026-09-30, doc names: "upper_snake to all, and convention to onboarding gist". Every `docs/`
  markdown file is UPPER_SNAKE, seat files included; the onboarding gist's template carries the same rule.

- 2026-10-18, rule precedence: "kit is right, near order wins. This is intentional, otherwise it becomes
  far order wins (global wins by conflict, resulting in everytime confirmation, which is functional
  equivalent of explicit requests (sync, blocked on action)). Therefore it only makes sense to confirm
  the overrides Once, which is done at kit signoff stage (merge)". §1 sends allow/deny conflicts to the
  nearer rule; merging a seat's pull request is the one confirmation of its grant. Then: "Charter should
  be always on top" — nearer-wins orders only what sits beneath the charter.

- 2026-10-18, trust: "there should be a threat model for each lib, this is mature security aproach,
  not this random alarmism"; "vcf lib fears data exfiltration, that's basically it. Local perimiter is
  considered safe and secure"; "single audit with 'no network exfiltration code' stamp per lib is
  enough" (relayed through the kit's seat-builder on the desk). `docs/TRUST.md` became a threat model
  per source with exfiltration as the one threat; the public-genomes-only rule for outside code and
  the per-run approvals went, and §2 says so.

- 2026-10-18, tooling grant: "On top, tooling gets same set of grants on tree ops upstream tooling
  has". The tooling seat may commit, push `main` as a fast-forward, push patch tags, and delete its own
  merged `fix/<n>` branches and worktrees, as the kit's tooling seat does. Triage and
  upstream-liaison still never push.

- 2026-10-22, filtered genome files: "If [the file] is filtered (indirect evidence is file extension) and snv
  only, indel-only, it can't be treated same as WGS anymore, or it can, but with a caveat that ref
  restoration is additionally gated (needs force)". A whole-genome file that kept one variant class stays
  `wgs`; the facet records which classes it carries, absence reads as reference only for those, and any
  hom-ref restoration refuses a filtered facet without `force=True`.

- 2026-10-23, the extended shape (the Part 2 interview, answered in chat): a person is a subject id the
  caller supplies, checked by relatedness, never regrouped by the library; relatedness both by somalier and
  our own; concordance graded where possible; coverage from summaries and BAM depth; a links frame; a
  parquet store per person plus a VCF Zarr export; the posterior only after the error atlas; XX and XO wait
  for coverage. Every answer is in docs/MVP_READINESS.md and the RM272–RM286 entries.

- 2026-11-16, what counts as a decision: "items that have no contras and only pros, do not become a blocked
  decision. I expect decision's to have some valid forks/drawbacks on each side to be dropped on me. Sy 'yes'
  is not a decision, I'm not a parrot" (said to the lead, after it asked for a go on the polars 2 move, whose
  only cost was the work). A choice is put to the person, in chat or on the desk, only when each option has
  a real drawback, which the question names. A one-sided choice is decided by the seat: built, or filed as an
  item with its state (`unattended`, or `urgent` when quick), and reported as done, never asked. "Should I do
  X?" with nothing against X is not a question. A 5-minute chore is likewise just done (same day: "If it takes
  5 min why do you even ask?"). Doubt about *when* is not a question either: "If your doubts ar on the priority
  of the item, then it's likely not urgent and to be done nightly, when the time permits". Such an item is
  `unattended`, built while the person is away.

## 11. Learned workspace facts

- Real genomes live under `/data/genomes/<person>/`, all private. What is there by kind:
  - `angellos/2024_genotec.txt` — a 23andMe-format array export, the only consumer array file locally.
  - `advocate/deepvariant/`, `john/deepvariant/` — DeepVariant `.g.vcf.gz` + `.vcf.gz` pairs with `.tbi`.
  - `anton/variants/` — GRCh37 CrossMap/Picard liftover outputs, with reject files.
  - `olga/` — a zipped VCF (a GRCh38→37 liftover); `ksuhaster/deepvariant/*.zip` likewise.
  - `sergey/` — a DRAGEN `hard-filtered.vcf.gz` and a GATK HaplotypeCaller VCF.
  - `gennet/` — HapMap CEU lifted VCFs. `prive/`, `aadr/`, `dataverse_66p1/` are ancestry reference data.
- PGP-HMS and `angellos/` are no longer under `/data/genomes` (checked 2026-10-22): read them from the
  Krypton copy, `/mnt/krypton/Genomes/genomes/`. Who's who across every alias, and which people have
  several facets, is in `docs/LIVE_SAMPLES.md`.
- `/data/genomes/pgp-hms/participants/<hu>/` (now on Krypton only) holds PGP-HMS data per person (`scripts/pgp_participants.py`):
  `arvados-<collection>/` for PGP's own sequencing (freeBayes+VarScan2 hg19 VCFs; the caller of a row is
  INFO/SF, not a sample column, and most merges keep only one caller's genotype where both called; Complete Genomics `var`/`masterVarBeta`/`vcfBeta`) and `upload-<download id>/` for the
  person's own uploads. `manifest.jsonl` there records every file and every folded duplicate.
- `/data/genomes/pgp-hms/` holds PGP-HMS downloads from `scripts/pgp_leech.py`. Those are consented-public,
  unlike the rest of `/data/genomes`, and CC0 per the PGP Researcher FAQ, so a small one may become an
  `assets/` fixture. Data types are self-reported, so a file labelled 23andMe may be something else. Check the file first:
  participant uploads can carry real names in file names.
- A full copy of `/data/genomes` (a superset: `pgp-hms` plus every person's folder) is on the Krypton
  array at `/mnt/krypton/Genomes/genomes`, an SMB 3.1.1 share (`//192.168.200.10/Krypton`, autofs) served
  by a VM behind the local bridge `virbr-krypton`; `pgp.VALIDATE.txt` there records the hash check of the
  PGP-HMS copy. Measured 2026-10-09 against the local NTFS copy: sequential reads 120–150 MB/s against
  about 540 MB/s; `sniff` 55 ms against 15 ms per file; one VCF `load()` 16–30% slower, same rows; four
  loads in parallel 81 s against 57 s, every Krypton worker finishing together, which means the array's
  bandwidth is the limit.
- `../just-prs/data/input/vcf/newton_winter.vcf` is BGZF despite the `.vcf` name.
- `~/.cache/just-vcf`, the cache's default, is a symlink to `/cache/just-dna-cache/just-vcf` on this machine (since
  2026-12-27; from 2026-11-22 it pointed at `/data/just-dna-cache/just-vcf`, the person: "evict your caches to
  /data/just-dna-cache/"). It moved when /data began losing writes silently (the sysadmin seat, for the person,
  2026-12-27: "write nothing to /data you cannot recompute ... keep new caches and outputs on root or /cache"); the old
  entries stay on /data unread. The link, not `JUST_VCF_CACHE_DIR`, so every process that imports just-vcf follows it,
  the sibling apps included, and a manifest's absolute path stays valid. Never replace it with a plain directory.
- Public WGS samples used by the sibling suites are on Zenodo, records 18370498 and 19487816.
- `data/interim/` holds a greppable mirror of the VCF stack under polars-bio: clones of polars-bio,
  datafusion-bio-formats and the pinned noodles fork, the VCF 4.2/4.3/4.5 spec sources, and JSON dumps
  of all three issue trackers. Pins and the refresh command are in `docs/POLARS_BIO_PENDING_FIXES.md`.
- PGP-HMS publishes consented 23andMe exports at
  `https://my.pgp-hms.org/public_genetic_data?data_type=23andMe`; the leecher (roadmap) fetches them.
