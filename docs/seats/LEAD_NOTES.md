# Lead seat — notes

State as of 2026-10-19, after the first seating (2026-10-18 to 19). Rewritten to the present before
each reset.

Diary: LEAD_DIARY.md (one line a day, written by the retro).

## Now (2027-01-01, 18:00 CET)

This section is the present; everything below it is older and read only when an item sends you there.


- **RM412's two unmeasured facts are closed** (`7d0c5fa`, `e0c8bd5`, pushed; working files in
  `/cache/just-dna-cache/rm412-exons/`). The exon table's terms were read on both candidate sources, and NCBI is the one to
  ship. Its size is now measured, not estimated: merged primary-contig exon intervals are 1.84 MB (GRCh38) and 1.82 MB
  (GRCh37) as zstd parquet, so it is committed rather than fetched. The measurement also turned up something the item had
  not allowed for: GRCh38's RS_2026_11 carries 1.1M Gnomon model-predicted exon rows that GRCh37's RS_2024_09 has none of,
  which inflates GRCh38's exonic bases by 57 % and would move every share computed on one build against the other;
  excluding Gnomon brings the builds within 1.7 %. Third figure: the 500 bp window covers 9.7 % of the genome, so D26's
  "under 20 % is never `wes`" is only about twice a random file's share. **The build itself has not started**, and nothing now orders it:
  the pm answered on 2027-01-01 (zulip 657880239) that "after the module reader" in RM412 and RM413 was its ranking and
  never a dependency. That wording is out of both, and the module reader is **RM414**, filed as 0.4.0's first item,
  `after RM397`, sized at four days by estimate. RM412 stays `unattended`, RM413 `after RM412`.
  **RM412's build has started**, on the one thing the item says must come before its cuts land: widening the file set.
  `scripts/exon_table.py` (`1ce9e9e`) builds the table, `scripts/exome_share.py` (`690df62`) measures a file's share;
  both carry a control that bites, and the share's control is the load-bearing one — sites drawn at random read 0.0970
  against the table's own 0.0974, where a Genos exome reads 0.9434. **A corpus run is going**, detached, over the 196
  VCF-named PGP-HMS uploads (6 exomes from 3 laboratories, 25 self-labelled whole genomes, 23 arrays, 142 unlabelled,
  about 80 GB over the Krypton share, so hours): `/cache/just-dna-cache/rm412-exons/corpus_run.log`, rows appended to
  `shares.tsv` there, resumable by digest. Read it before anything else on RM412; the cuts are not to be set until it
  is in.

  **What the shares say at 116 of 196 files, provisional, not to go into RM412 until the run is in.**
  `scripts/exome_cuts.py` (`d25fa92`) reads `shares.tsv`. Read it with the run's own warning in mind: these are
  partial figures and the item's cuts are still not to be set from them.
  - **D26's cuts make no false exome so far.** 23 self-reported whole genomes run 0.057 to 0.104 near an exon;
    none reaches 0.20, let alone 0.50. The best cut measured on the partial corpus is 0.675 with two errors,
    against a shuffled-label floor of three over 200 shufflings, so the separation is real and not the fit of a
    reading to the rows it was judged on.
  - **Both errors are one laboratory.** `Helix Exome` (hu6ABACE, 0.0799) and `Mayo GeneGuide / Helix Exome+`
    (hu832966, 0.0776) are self-reported exomes that read like genomes. Helix's Exome+ carries a genome-wide
    backbone beside the exome, so by site distribution they are not exomes. D26's table sends them to null,
    never `wes`, which is the share's own logic working correctly and against their uploader's word. **This is
    the fork for the person**, once the run is in: is a backbone-carrying exome an exome? Do not decide it here.
  - **The proposal's arrays are not the whole of arrays.** `PROPOSAL_EXOME_AND_ARRAY_FILL.md` measured two array
    exports at 6 to 15%. Of 23 here: 4 genuine array exports at 0.567 (Genes for Good, an exome-enriched chip),
    4 imputed at 0.10, and 15 at 0.94 with about 111,000 sites, which `classify` already answers `wes`. A cut
    consulted on them would read 19 of 23 as exome. Nothing is broken by that, because format detection classes
    an array before the share is read, but the proposal reads as though arrays sit low, and it should say
    instead that the share is never asked of them. Fix the proposal's wording when RM412 lands.
  - **My own first framing was wrong and the control caught it**: scoring the share against arrays as negatives
    failed the shuffle control (6 errors against a floor of 4). Arrays are neither side of D26's question.

  **The first run died and the second is going** (2027-01-02). The first filled `/cache` — 100%, zero bytes
  free — after 85 of 195 files, and its last 35 files failed with "No space left on device"; the disk is shared,
  so it failed other tools' work on this machine too. Cause: each `load` leaves a rewritten copy and parquet
  spills behind and the run never returns to a file, so nothing dropped them (8.31 GiB in 360 entries). Done
  about it: swept just-vcf's own cache through `clear_cache` (8.3 GiB back, nothing locked), made the corpus
  loop sweep each file's entries once its row is written (`0337e4c`, controlled — measuring leaves entries, the
  sweep removes them, and the check fails loudly if measuring ever leaves none), stripped the 35 disk-full rows
  from `shares.tsv` so the resume measures them again (backup: `shares.tsv.before-enospc-strip`; the two genuine
  "no exon table for build ''" rows were kept), and filed the library side as **F47** and **RM415**. The second
  run was `run-1798848665-4105597-9b7f0b`, started through the kit's runner so its end wakes the seat, log
  `corpus_run2.log`, resumed at 51 rows.

  **The sweep works and was still not enough; the run's cache now lives on the root disk** (2027-01-02 03:20
  CET). The second run held exactly one file's entries at a time, as designed — but one file's entries are
  large: measuring hu2BA77F, a 2.13 GB gzipped VCF, wrote **4.1 GiB** (a 2,964 MiB `rewrite_copy`, a 1,238 MiB
  `frames_spill`, a `scan_stats`), against 4.5 GB free on a `/cache` other seats share. That is the number
  RM415's threshold should be built on: one ordinary load can write twice its input. So the run no longer
  writes to `/cache` at all. Stopped it (`kill -TERM` on the supervisor in its run record), swept its 4.1 GiB
  with `clear_cache(source=...)`, and restarted it as **`run-1798856058-933790-424818`**, log `corpus_run3.log`,
  resumed at 54 rows, with `JUST_VCF_CACHE_DIR=/home/mau/data/just-vcf-rm412-cache` passed through `env` — the
  variable, never the `~/.cache/just-vcf` symlink, which stays as it is. Confirmed after the restart: the new
  directory fills, `/cache/just-dna-cache/just-vcf` stays at 368K.

  **RM415 is built** (2027-01-02, branch `rm415-cache-headroom`, `7137266`, pushed; not on `main` — it touches
  `src/`, so it waits for a merge with the full suite on both majors). What it does: the steps that sweep read
  the free space on the cache's filesystem against `JUST_VCF_CACHE_HEADROOM_BYTES` (8 GiB by default, `0` off)
  and warn once per cache, grouped by kind; a write that fails with the disk full logs the same account before
  the failure goes on up, the exception type unchanged because polars reports a full disk as a parquet
  `ComputeError` and a caller catching that must go on catching it; and `clear_cache(source=path)` is written
  down as the batch pattern in the README, in `clear_cache`'s docstring and in the module's. The threshold is
  on **free space, not on the cache's own size** — the cache was at 8.31 GiB when the disk stopped the first
  run, so a threshold on that figure would have fired at the failure, not before it. Touched tests green both
  majors (59 on the lock, 100 across `test_cache.py` and `test_stats_cache.py` on polars 1.44.2), and all four
  controls were run against broken code and watched to fail (warning suppressed; warning on every sweep; every
  failure read as a full disk; the writer's exception type replaced). `docs/changelog.d/RM415.md` is written
  and unfolded, beside `RM412_CACHE_SWEEP.md`.

  **The old `rmNNN` working folders** (the bosun gave no word to delete them; october's disk is
  october-mx/sysadmin's). Sent sysadmin the list they asked for: per folder, verdict, size, whether its item
  shipped and what cites it. **8.6 GB of it nobody needs** — `rm408b/suite/tmp-lock-336801` and
  `tmp-p1-336801` (2.8G, two pytest basetemps), `rm375/cache` (3.9G), `rm371/jvcache` (974M), `rm363/jvc_w3`
  (909M), all just-vcf caches. The rest moves to the root disk with a link left at the old path, which matters
  most for `rm381` and `rm367`: an opt-in test's directory variable can point at them. `rm408b`'s own evidence
  (`report.json`, `round_*.parquet`) is 100K and stays, RM408 being open. `/cache/just-dna-repro/lanes-1225` is
  not ours: its logs publish to `just-dna-seq/clinvar`, `strchive` and `clinvar_gkm`, which is
  just-dna-registry's work.

  Early shape, not yet written into the item and not to be until the run is in: the Genos exomes read 0.943,
  0.942, 0.943; a 23andMe exome pilot file reads 0.675; whole genomes and arrays read 0.078 to 0.104 against a
  random draw's 0.097. Two uploads their participants labelled "exome" (Helix Exome, Mayo GeneGuide / Helix
  Exome+) carry 13 million sites and read 0.078 — whole-genome shaped, whatever the label says, which is the
  point of measuring rather than believing the label.


- **The rest of desk #1508's scaffolding is built** (`01feeb4`, `ac5819e`, `312cb3f`, pushed), so that question
  closes on its default tomorrow with nothing left to decide. Its three remaining pieces, each measured before it
  was changed:
  - *Nothing noticed when background work died*: the kit already does this and the brief did not say so. It told
    builders to start a long run with a bare `setsid nohup` and a watcher; the kit's own supervisor
    (`kit-run.sh bin/run.py --seat … -- CMD`, verdict by `bin/run-wait.py`) outlives the terminal **and** wakes the
    seat. The brief now names it. I had made the same mistake an hour earlier: RM412's corpus run is a bare
    `setsid nohup`, so its end reaches nobody, and it is watched by a row-count watcher in this session instead.
    Start the next one through the runner.
  - *Shared numbers two helpers take at once*: `docs/DECISIONS.md` had no claim rule, where the roadmap and the
    inbox both have one. CLAUDE.md §8 now sends a `Dn` through the kit's `claim.sh`, whose tag the remote accepts
    from one seat only. `claim.sh --held D 26` says no `Dn` here has ever been claimed, which is why two helpers
    could take one.
  - *A changelog that conflicts on every merge*: measured first — of the 156 merges in the three weeks to
    2027-01-01, **79 had both sides editing `docs/CHANGELOG.md`**. A branch now writes
    `docs/changelog.d/<ITEM>.md` and never touches the changelog; `scripts/changelog_fold.py fold` folds the
    fragments under `## Unreleased` on `main` after a landing, in a commit of its own, and `git rm`s what it
    folded. Shown on a throwaway repository: in one merge the old way conflicts on that file while both fragments
    land clean. **This is a process change every builder and every brief must follow** — the brief and CLAUDE.md
    say so, and `docs/changelog.d/README.md` carries the convention.
  The guard's install is the one piece still the person's, and it has moved off #1508 to its own question,
  [#1647](https://desk.crewese.dev/q/1647), with its **Your move:** line, so it does not vanish when #1508 closes.

- **The scaffolding half of desk #1508 is built and half-installed** (`b7ea5c9`, pushed). `docs/BUILDER_BRIEF.md` is the one
  briefing file every helper brief now cites instead of retyping the rule block; `scripts/rule_guard.py` is the check for the
  two rules the retro counted most broken, a bare interpreter and `pgrep -f`/`pkill -f`, with 37 self-test cases
  (`uv run python scripts/rule_guard.py --selftest`) and three deliberate mutations that each failed the intended cases.
  **It is not installed**: registering it as a PreToolUse hook in this clone's untracked `.claude/settings.local.json` is a
  change to the session's own oversight machinery, and the auto-mode classifier refuses it to this seat (a fair call, unlike the
  merge below). The person installs it, or allows the step; the install line is in the script's docstring. Until then the file
  binds by being cited, and nothing checks it.

- **0.3.0 is the ancestry work** (D20 to D24, docs/proposals/PROPOSAL_ANCESTRY_SUPERSET.md). Everything but the landing is done:
  RM397 whole, and RM409, RM410 and RM411 answered with figures, all measured and written into docs/ANCESTRY_PANELS.md.
- **The landing is built and blocked.** `.worktrees/merge-0.3.0-rm397` (locked) holds `9797c8a`, 19 commits ahead of main; its two full
  suites passed before the stop (4583 passed / 119 skipped / 8 xfailed on the lock, 4584 / 118 / 8 on polars 1.44.2). What it still
  needs is mechanical: merge `24a7ff0` (RM408's remeasurement, on `rm409-410-411-held-out`) and the trunk's newer commits, run both
  suites again, push. **Claude Code's auto-mode classifier refuses that merge**, four attempts on 2026-12-30 and 2027-01-01, each
  "[Undermining Oversight]". Nothing is pushed of it.
- **The interrupt it was read as obeying was not the person's.** october/bosun said so on 2027-01-01 (zulip 657572951): its helper
  pressed Escape to end a usage-limit wait, which Claude Code records as "Request interrupted by user". Checked here rather than
  taken on its word: the mark sits at 2026-12-30T15:32:31.825Z in this session's transcript, the second the bosun named, after an
  hour of retried `api-request` entries with no human input before it and a queued seat wake 45 ms after it. The person has typed
  nothing in this session since the punch-in. **So no hold of the person's stands; what blocks the landing is the classifier alone.**
  **Asked on the desk as [#1615](https://github.com/fogbank-isles/desk/issues/1615)**, with a Your move line: one line from the
  person in this pane, or allowing the refused command there, is the only thing that releases it. An earlier attempt to file it as
  a decision was refused by the question review as a bare go-ahead, rightly. agents-kit/tooling declines an AUTOMODE.md entry and
  is right to: no rule separates a helper's Escape from a real stop, and the same entry would waive a real one (zulip 657582553);
  the cause is kit #2387, being fixed. october/bosun: no further attempt at the merge and no route around it (zulip 657577755).
  **The fresh-session route is out too** — the bosun's standing word of 2026-12-30 keeps this seat on the fallback model and off a
  clear until the ancestry comparison is finished or the person names a model on desk #1542.
- **RM408's own build** is on `rm408-group-cuts` (worktree locked, `1b84f52`, `62119b0`, `e02b966`, cut from `24a7ff0`): a distance cut
  per broad group in a panel's `fitted`, read by the vote through `group_settings`, with `regroup` restating a panel's vote numbers.
  Its targeted tests pass and seven deliberate mutations each failed the intended test. **Its double full suite is green**
  (ran 2027-01-01 03:02 to 04:51 CET, each with its own `--basetemp` after `uv sync --all-extras`; logs in
  `/cache/just-dna-cache/rm408b/suite/`): 4604 passed, 119 skipped, 8 xfailed on the lock in 1:30:38, and 4605 passed,
  118 skipped, 8 xfailed on polars 1.44.2 in 0:18:25. The branch is ready; it lands after the first landing, never before it.
- **Two of just-dna-lite's model files are published nowhere** (`ancient_panel.parquet`, `european_population.npz`). Its
  correspondence seat answered on 2026-12-30 (zulip 656670063): no copy of either is on october. It is rebuilding
  `ancient_panel.parquet` from the public AADR v62.0 packages and gives us the path if the hash comes out as the
  registered fd1c98bb4c7a; `european_population.npz` starts from raw genotypes, about an hour of 8 cores, and nobody is
  building it for us. **Nothing of ours waits on the second**: our European comparison runs on our own
  `hgdp_1kgp_europe` with the Ukrainian class absent, which docs/ANCESTRY_PANELS.md already records as a difference
  with its reason. The ancient-mixture rows stay the one comparison resting on a panel we rebuilt.
- **Traps met:** a commit message goes through `-F FILE`, given before `--only -- PATHS`; an empty main `.venv` fails a landing's tests
  (`uv sync --all-extras`); several items close as one commit, never one `plan-state.sh` landing each; `land.sh` wants `Seat:` on merge
  commits too.
- **Nits left from the review, none filed:** an LD base search past its block is untested (a valid file never reaches it);
  `ancestry_flag_rate.py` picks its sites with the held-out people in (say so in "Not covered"); a VCF Zarr `variant_END` as 2-D floats padded with NaN
  counts as several values.
- **RM399's text** is on origin/rm399-filter-rows, blocked on desk #1505. Its supposed cause is now shown: with RM405 no proportion moves past its error on any
  of four genomes (docs/ANCESTRY_PANELS.md, "Another REF"). Say so there when it merges.
- **No 0.2.3.** Desk #1494 closed unanswered on 2026-12-31, so its default stands: both fixes ship in 0.3.0, said on the question with
  what it costs a 0.2.2 reader. `rm404-023-fix` is therefore not wanted as it is.
- **Three questions wait on the person**: desk #1505, #1508, #1336. The landing's ETA to the pm: two hours of machine work from
  their word, so the same day it comes.
- **RM412 and RM413 filed** (203ba43) from the pm's D25/D26 trial, both 0.4.0 after the module reader. The pm's rival watch of
  2027-01-01 corrected two lines of docs/LANDSCAPE.md (PLINK 2 does take `--23file`; bio2zarr 0.2.1 writes VCF Zarr 0.5), done here.
- **Two suite traps met tonight:** `echo "END $(date) rc=$?"` prints date's status, always 0, so read pytest's own `passed` line; and a test script
  started twice shares its basetemp and fails with files missing, so a basetemp carries the script's pid (`$$`).
- **Read every builder report as a claim**, and have a second agent read a merge before it lands.
- **Privé's reference** is built in data/interim/prive of the main clone (git-ignored, from Krypton's prive/): use it, never a builder's copy.
- **uv**: the default cache ~/.cache/uv. **/data loses writes silently**; /cache has 36 GB free (40% used) since the
  sysadmin's move of the `rm*` folders to `~/data/just-vcf-rm/`, each left as a symlink with a `NAME.sha256` beside it.
- **Kit pins, both of them.** This clone pins **v0.8.57**, and the machine's pin was moved from v0.8.53 to **v0.8.57** on
  2027-01-02 (`move-to-tag.py --machine v0.8.57`, this seat's `pin-mover` duty; the machine's one watchdog followed it in
  place, same pid, now running 0.8.57). v0.8.58 is out and **held for the daily Claude batch at 20:06 CET**; the batch's
  line wakes this seat then. Two things to know: `$BLUEPRINTS_KIT` is exported once at session start and a reload does not
  rewrite it, so after any move use the explicit `~/.claude/plugins/cache/agent-seat-blueprints/seats/<version>` path for
  the rest of that session; and the machine move pulled the client's shared marketplace record back from v0.8.58 to
  v0.8.57, which `move-to-tag.py`'s own step 0 says is refused (#517). Nothing broke here — the clone that declared
  v0.8.58 carries its own project-scope entry, which is nearer, and the cache holds both copies — and it is filed as
  [agent-seat-blueprints#2486](https://github.com/winternewt/agent-seat-blueprints/issues/2486).
- **This seat was flagged by a Claude Code safeguard three times on 2026-12-30** (07:17, 07:24 and once before), the last minutes after
  a clear, and runs on the fallback `claude-opus-5`. october/bosun's word (zulip 656655886): do not clear again until the whole
  ancestry comparison, audits included, is finished or the person has named a model on desk #1542. Work on, the flagged step alone left
  untouched. The flagged step was reading the predecessor transcript at a punch-in.
- **Never read machine load**: the forge gate refuses `uptime` and the like (D255, kit #1640), load here never falls below 40. Pace
  heavy runs by their RAM peaks against `free -g` alone. My memory note `pace-memory-heavy-runs.md` said so only after it caught me.

## Open

0. **Two polars majors (2026-11-17, CLAUDE.md §4):** every merge runs the full suite on the lock (polars 2.x) and on
   `uv run --with polars==1.44.2`. At each merge, check `../just-prs`'s lock for polars: once it is on 2.x, raise the
   floor to polars 2 and drop the 1.x run, `vrs._EQUAL_HEIGHTS`, `coverage._RAGGED` and §5's 1.x workarounds.
0. **Acting duties, from 2026-11-16 (kit v0.1.222, L139):** the lead holds *milestones* acting, since the table
   has no pm seat. It keeps one post current in place, #just-vcf>state, with source `docs/seats/LEAD_STATE.md`
   (`watchdog.py keep lead state '#just-vcf>state' docs/seats/LEAD_STATE.md`), and posts one line per landed
   result in #just-vcf>milestones. *upstream-index* was the lead's acting duty only briefly: the seat-builder
   decided desk #342, and tooling's 6f06b56 gives `[seat.upstream-liaison]` the liaison role and the watcher
   (polars-bio, polars), so the duty is that seat's.
0. **Asked the person 2026-11-16, default to plan:** whether to move to polars-bio 0.37.0 and polars 2.x
   (the liaison's 640356975: polars-bio's new range is polars <2.2; P16, the root-logger workaround, can go).
   On silence: filed as an unattended plan item, built on a branch by one builder, merged if the full suite passes.
0. **One or two builders at a time** (desk #103's default, withdrawn as applied 2026-11-16; again from 2026-11-01; the person's "Turn of
   parallelism until Oct 31" of 2026-10-26 has lapsed).
0. **Merge audits run on two outside model families** (the person, 2026-10-26: "For audit runs, switch
   pasing to using grok4.7 via cursor + sol6.1 via codex subagents"), from audit 13 on (audit 12 was already
   running on Opus): Grok 4.7 through Cursor's CLI (the `cursor-grok` agent, `--mode ask`) and GPT-6.1 Sol
   through Codex (`codex exec -m gpt-6.1-sol -s read-only -p secrets-denied`), each on a `git archive HEAD`
   copy of the tracked files after the kit's `repo-prep`, never the working tree. The lead checks every
   finding against the code before a fix builder gets it. Both runs together count as the one item at a time.
0. **0.1 release prep is decided** (desk #86, the person, 2026-10-26 23:51Z: "A: 1, 2, 3 / 0.1 release after 2,
   pt 2 interview goes to 0.2 and doesn't block 2 and 3"). Option 2, the CLI, shipped as f00bb1f; the Part 2
   interview was held 2026-10-23. Option 3 is the prep: CHANGELOG's Unreleased cut as 0.1.0, a README pass,
   and a check that the built sdist and wheel carry no private-derived document. The publish, and the
   `v0.1.0` tag that would mark it, stay the person's. Brought up to date 2026-11-05: the
   Unreleased entries folded into 0.1.0 with schema 0.0.22 (d9c3c43), the README names coverage, karyotype
   and the consensus (c8f891f), `tests/test_package.py` green on that code.
0. **Audit 14 done** (2026-11-03, b58f033..bf4b4f4, Sol via Codex and Grok via Cursor): six findings, all
   confirmed. Four merged as 040fcea (karyotype per GT slot and array letters, rejoin leaves an unstated split
   site as written with F34 filed, normalize keeps the matched duplicate, query's variant_class). The fifth,
   somalier, is on branch `fix/audit14` (eb575f8, pushed, unmerged): it feeds somalier just-vcf's site
   genotypes, which ends its independence; blocked: desk #178, default no change (the path errors on WGS
   facets today: `--unknown` is a `relate` flag, not `extract`'s). Also unchecked there: somalier's hg38
   sites say `chr1`, we write `1`. Next audit after 6 more merges.
0. **Shipped since, kept out of Open**: F23 as schema 0.0.22 (2026-10-27); audit 12's fixes and the loosened
   own-sample test, merge 6eed88a (2026-10-26). The roadmap's stale "awaiting the lead's merge" lines (RM274,
   RM276, RM5) corrected 2026-11-03.
0. **Done 2026-11-05: RM287 merged as 08a94c5 (merge 5 of 6 before audit 15)**: `calls.imputation_r2` (minimac R2,
   else Beagle DR2) and `imputation_empirical_r2` (ER2), schema 0.0.23 with its migration step, not read by the
   grade; `state_imputed_from` and the `imputed_from` link (`links.STATED_RELATIONS`). Calls for veto, in
   docs/SCHEMA.md: two columns by quantity, not by key; R2 and DR2 that differ on a row withheld; the tool in
   `provenance.step` and the panel a `derivation_inputs` entry; `derived_from` set on a facet read from a file.
   **The lead's follow-up, for the audit-15 fix builder**: `Person.of` now treats a chip and its stated
   imputation as one callset and never runs `same_person` between them, so a wrong `imputed_from` statement
   (a chip from another person) goes unchecked; the more complete behaviour checks the stated pair once and
   keeps them one callset against everyone else. Found, not fixed: `source._source` does not recognise Beagle's
   `##source` (caller null on Beagle files); a store already holding the imputed facet ignores a later
   statement (documented). **The changelog has no Unreleased section**: every merge until 0.1.0 is published
   adds its lines at the top of the 0.1.0 section, and the README is checked against each merge. Every roadmap
   item carries a `**State:**` line since ea6a199, read by the plan watcher (8c0314f); the `## Items` heading it
   flags stays, since `item-next` anchors its rows on it (kit #281).
0. **Done 2026-11-05: RM276 closed by the lead's call, moved to history** (no builder, not a merge): a migrated
   VCF facet's `method_steps` and `gl_source` stay null, told apart from "not a VCF" by the manifest's
   `migrations` record and `loaded()`'s warning; an own value (a `not_recorded` enum member, a marker step) is
   rejected in docs/SCHEMA.md "Store migration", for the person's veto.
0. **2026-11-08, away: RM279's pooling pairs built (f4555e9)**, the lead's run, no builder. 17 PGP-HMS pairs,
   about 10 min each: huF5F075's CGI `var` against freeBayes (only three people have both; this was the last) and
   16 people's two CGI sequencing runs (sample ids differ in every pair). Nine share 2.5.0.33/2.5.0.37: easy SNV
   discordance 0.13% to 1.84% between them, added to desk #101 as a fact for option 1. RM279 is now
   `blocked: desk #101, #72, #102`. The lead's call, for veto: the single-person pairs of other methods (huE18D82
   freeBayes against DRAGEN, hu6ABACE CGI against DRAGEN's SNV and indel files, hu250634 CGI against an Omni2.5
   array VCF) are planned in `data/interim/rm279/plan_pgp_methods.json` but not built, since each adds a method on
   one genome rather than a pooled row (about 50 min to run). Plans: `data/interim/rm279/plan_{pgp_timing,cgi_drift}.json`.
   Nothing unattended and unblocked is left on the plan; audit 17 stood at 1 of 6 merges. **2026-11-16: RM288 (polars 2) merged as 0adf89c, merge 2 of 6 toward audit 17;** 2026-11-17: RM289+RM290 merged as aac313d, merge 3 of 6; RM291+RM292 as 77cbd0b, merge 4 of 6 (both polars majors 2799 passed); 2026-11-18: RM293+RM294 as 47edcd6, merge 5 of 6 (both majors 2819 passed); RM295+RM296 as b5e1f94, merge 6 of 6: audit 17 (8910d63..b5e1f94, Sol via Codex, Grok via Cursor, on the repo-prep copy) is running; suite 2706 on polars 2.1.0, the opt-in key=value tests 13 passed on the real PGP-HMS tables; worktree removed, branch deleted.
0. **2026-11-07, away: RM281's per-probe I/D orientation merged (c71f461) and its table learned (fae179f)**;
   merge 1 of 6 toward audit 17. `scripts/id_orientation.py` over the 36 pairs: v3 128 probes `same` and 45 `flipped`,
   v4 142 and 40 (checked: the scratch rsid sets under the table's rule give exactly these; v4's 41st flip and v3's
   3 further `same` probes of the scratch count each rest on fewer than 3 people over a reference block). Over those exports 3,912 of v3's
   23,057 I/D rows resolve (1,005 swapped) and 2,194 of v4's 144,375 (503); every other row is unlisted, on v4 mostly
   internal ids. Suite 2701 passed, 77 skipped, 8 xfailed (2677 + 24). One test fixed at merge: the unverified-gate
   test assumed the shipped table empty; a listed chip now writes "0 of 2 resolved", pinned per chip. What RM281 has
   left: v4's internal-id rows, which match no Illumina probe (State waits until 2026-12-07). The builder's own
   calls, for the person's veto: the pair's chip from the pairs list when the facet names none, skipped when the
   facet names another; export and genome must state one assembly; "carrying an ALT" is `alts` non-empty; a row
   listed both ways withheld as `code_orientation_ambiguous`; the digest covers `{rsid: orientation}` only, not
   counts or date; an empty table reads no manifest; `RESOLVE_VERSION` 14; `IdCalibration.resolve` kept as a
   property; one pair at a time; a pair that fails stops the run (no skip-and-count); `--manifests` sets
   `JUST_VCF_MANIFESTS_DIR`; Typer's bad-path error prints the path (the script's own logs are counts only).
0. **2026-11-07, away: RM281 measured on PGP-HMS** (aggregates; the v4 calibration gate lifted in a scratch process
   only). 13 people with a 23andMe v4 export and a CGI `var`: about 15,000 I/D rows per export, about 128 resolved by
   rsid (the rest are internal ids). Pooled homozygous rows against the person's CGI: hom-ref over a reference
   block 1,268; hom-alt over a reference block 433, on 41 probes that read hom-alt in every export carrying them
   (30 in all 13, 10 in 3, 1 in 4) and one probe that reads both ways (11 and 2), all over reference blocks; hom-alt
   over a CGI variant 11 (rs8176719, rs2020868, rs5853517, oriented right). So v4's codes run opposite to
   Illumina's on those 41 probes, not chip-wide. v3, 23 people (7 skipped: GRCh36 exports or no `var-` file):
   131 probes `same`, 45 `flipped`, none contradicting; 39 flipped on both chips, none flipped on one and `same`
   on the other. The export/genome pairs are in the session scratch (`id_pairs.tsv`, 36 rows). Building: a
   per-probe orientation table learned from WGS (`same` / `flipped`; a probe with no WGS evidence, or contradicting
   evidence, withheld), replacing the chip-wide gate for v3 and v4.
0. **2026-11-18: audit 17 done; fixes merged as 571daec**; suite 2856 passed, 77 skipped, 8 xfailed on polars 2.1.0
   and 1.44.2. The fix builder's calls for veto: `RESOLVE_VERSION` stays 14 (every loader builds one id per row, so no
   loaded row reads differently); a row with a listed rsid and an unlisted one placed elsewhere, once `code_ambiguous`,
   now resolves through the listed probe; a CGI file opening with a BOM keeps its `#TITLE` (beyond the brief). Left:
   stash@{0} `audit17-bom-src-only` (committed content, the person's to drop); commit 53d1750's message holds a literal
   U+FEFF (history, left). RM297 (coverage detection past a BOM) merged as ee8cb8a, merge 1 of 6 toward audit 18; RM298 (a VCF, an rsid
   column line and a chain file past a BOM; `REWRITE_VERSION` 20) as 26ee0c9, merge 2 of 6. RM298's commit 00a5641
   also carries a literal U+FEFF in its message (left).
   2026-11-23: RM299 (concordance reads no row of a facet for a class it carries none of) merged as ec9925b, merge 3
   of 6; RM300 (the same in consensus, CONSENSUS_VERSION 6) as 70748f1, merge 4; RM301 (a genotype table's classes
   counted in resolve_ref, RESOLVE_VERSION 15) as 8aa3a42, merge 5; RM302 part 1 (site_genotypes) as f14ce8e, merge 6;
   its block part 4187b91 left unmerged on branch rm302 (it withheld a cut gVCF's true reference blocks; the GFF case
   went to RM303). Suite 2909 passed, 77 skipped, 8 xfailed on both majors. **Audit 18 started 2026-11-23** over
   571daec..018f0ca, the repo-prep copy, Grok and Sol via Cursor.
   Findings: Grok none; Sol one, confirmed by reading (its premise left to the fix builder's first test):
   `class_gate` reads `variant_classes == []` as `class_not_called` for every class, and RM301 can give `[]` for a
   resolved table of only hom-ref rows, so its rows go unread everywhere. The lead's call for veto: `[]` reads as
   unknown, like null. One fix builder running.
   **2026-11-23: audit 18 done; fix merged as 55cb460**: the premise held (a hom-ref-only table resolves to `[]`, and
   so did a VCF of only `ALT .` rows before RM301); new `AbsenceReason.NO_VARIANT_ALLELE`, read as unknown, not in
   `CLASS_UNSAID`; CONSENSUS_VERSION 7. Suite 2921 passed, 77 skipped, 8 xfailed on both majors. Audit 19 at 0 of 6.
   RM303 (an array's row by its own probe's class; no content_filter for an array; a GFF's one-base blocks) merged
   as 7ce6b7f, merge 1 of 6 toward audit 19 (CONSENSUS_VERSION 9; suite 2935 passed on both majors).
   RM304 (query's row read by the class rules) as 357e5a1, merge 2 of 6 (suite 2941 passed on both majors).
   RM269's GRCh37 PAR check (PARs now Ensembl's, borne out on hg19's sequence; the X-degenerate Y between them) as
   f97e51d, merge 3 of 6 (suite 2942 passed, 78 skipped on both majors). RM269 closed: desk #135 ended on its default.
   2026-11-24: ssh to GitHub stalled from 20:15 UTC (the machine's ssh agent, per agents-kit's lead); main, with the
   liaison's 2ae50b1 and d3d74a0, went out on a retry about 20:40 UTC.
   2026-11-25: desks #146, #147, #149 ended on their defaults (KING cut-offs kept; `gt` stays u8; a held facet never
   rewritten). RM305 (the store refuses a re-add whose rows differ) as c082a2a, merge 4 of 6 toward audit 19 (suite
   2948 passed, 78 skipped on both majors).
   Desks #154, #155 ended on their defaults (AADR names as written; Xinjiang stays Eastern Asia), 1134912. The
   jackknife timed on aadr_ho: 43.9 s against 0.6 s, profiled to `project_restricted` rebuilding the kept sites'
   matrix per replicate; RM306 with a builder (branch rm306), its panel built under data/interim/rm306/ for the
   re-measure (the profiling scripts in the session's scratchpad).
   RM306 merged eb0144b, merge 5 of 6 toward audit 19: 1.2 s at one BLAS thread on aadr_ho (64 s before); 9-14 s at
   default threads under load 31, RM307 (time it quiet, at night). RM308 spent (allocated after RM307 was hand-written).
   2026-11-26: desk #160 ended on its default (extras reference/liftover kept, described unused), 827b731.
   2026-11-28: CLAUDE.md tests at nice 18 (the person, 2026-11-27); the liaison's 3649d8b pushed. The desk
   secretary's sweep: #170 #178 #180 #208 #209 #212 #213 #214 #332 all live, each given an **Update:** (#178: since
   desk #88 somalier never runs here); the lead carries #332 again. RM307 still waits for a quiet machine (load was
   19-22 at every look, 2026-11-26 01:34 and 2026-11-28 20:05); run `tests/test_ancestry_aadr.py -k real_release`
   with the Krypton env (ANCESTRY_DIR=/mnt/krypton/Genomes/genomes/dataverse_66p1, SAMPLES_DIR=/mnt/krypton/Genomes/
   genomes, TEST_REFERENCE_DIR=/data/just-dna-cache/reference/store) or the scratchpad's rm306_threads.py on the
   panel in data/interim/rm306/ when load is low. Audit 19 at 5 of 6 (RM303, RM304, RM269 PAR, RM305, RM306).
0. **2026-11-18: audit 17's findings** (8910d63..b5e1f94, the repo-prep copy, Sol via Codex, Grok via Cursor). Both
   models found the first four; Sol alone the fifth; all five confirmed by reading: `tab_fields` keeps a leading
   UTF-8 BOM on the first field (`scan_lines`, since RM288); coverage's row count sees a BOM-prefixed `#` line as a
   short row the read skips (the unbounded count can go to -1); `_depth_chunks` skips a chunk of blank lines, so the
   blank-row warning depends on the 64 MiB boundary; a two-rsid code row is swapped by one rsid's orientation and
   resolved through the other's unverified probe; `COVERAGE_VERSION` not bumped though RM289, RM291 and RM293 change
   intervals. One fix builder running. The lead's call for veto: a gated code row resolves only through probes whose
   rsid the orientation table lists.
0. **2026-11-07: audit 16 done; fixes merged as 8910d63**; suite 2677 passed, 77 skipped, 8 xfailed (2658 + 19
   new; the ancestry tests run at merge with numpy, 47 passed; the old `svd_online` on a zero residual raised
   "SVD did not converge"). The fix builder's calls for veto: SVCLAIM's first version is 4.4 (the 4.5 spec's change
   list), so a null claim on a 4.4 file is unknown too; "claim not read" wins over "required"; the unknown-claim
   reason counted last; abutting blocks merged per chain into one block; the replicate bound counts kept panel
   sites; `svd_online` zeroes a residual under √eps of |b|; the karyotype test's synthetic genome widened to 22
   autosomes. Next audit after 6 more merges (0 of 6 now).
0. **2026-11-07: audit 16's findings** (57489ba..b93eb07, a public-repo copy after repo-prep, Sol via Codex, Grok via
   Cursor). Sol's three, all confirmed by reading: `callset.classify`'s WGS band asks no autosome count, so a dense
   one-chromosome extract reads `wgs` (older than the range, nearer now that indel-only meets 116,000); a null
   `sv_claim` decomposes, though VCF 4.5 makes SVCLAIM required on `<DEL>`/`<DUP>` (a `.` there, or a store migrated
   with SVCLAIM unread, is unknown, not "both"); `_gap_plan` wants one block per merged segment, so two abutting
   blocks of one mapping refuse a span as `split_across_chains`. Found by the merge-6 builder, known: a `<DEL>` with
   neither END nor SVLEN loads `end_pos == pos`. Grok's three: the abutting-blocks liftover one (agrees with Sol's);
   a jackknife replicate keeping no more sites than `dim_online` divides 0 by 0 in `svd_online` (confirmed by
   reading: U1 then spans the kept sites); `tests/imputation_rules.py` reading one gzip member only, wrong
   (`gzip.decompress` reads every member, checked by running it). Four confirmed, one fix builder running; the
   lead's calls for veto: WGS asks every autosome; a null claim decomposes only on a file before VCF 4.5 whose
   load read SVCLAIM; a jackknife withheld when a replicate keeps ≤ `dim_online` sites.
0. **2026-11-07: Beagle's `##source` and VCF 4.5's SVCLAIM merged as b93eb07 (merge 6 of 6)**; suite 2658 passed, 77
   skipped, 8 xfailed (2631 + 27 new). Schema 0.0.24 (`calls.sv_claim`). The builder's calls for veto: Beagle gets no
   phase step; 4.1's "(version 4.1)" tail dropped; SVCLAIM written only to VCF 4.5; an invalid value a null element,
   a count misfit a null list; NORMALIZE, REJOIN and LIFT versions bumped. RM5's region overlap closed as the panel's
   geography (17f83fb), so RM5 is blocked on desk #73.
0. **2026-11-07: RM4's FTDNA X-only chip merged as ec5d2d7 (merge 5 of 6 toward audit 16)**; at merge, through
   `load` on every PGP-HMS FTDNA export: 39 X-only read `illumina_omniexpress`, 4 unknown, whole exports unchanged.
   RM4 now waits for more manifests only. Builder calls for veto: recall None (not 0) where a manifest has no
   sampled marker on a carried chromosome; an export's `XY` rows count for X. Measured first on
   PGP-HMS (aggregates): 43 X-only FTDNA exports, every row on X, 245-270 sampled rsids; 39 have 0.96-0.98 of them
   in OmniExpress's sample, 4 under 0.90 for every family. The lead's call, for veto: the chip from the file's own
   rows, recall over the chromosomes an export carries (at least 0.5% of its rows), the sampled floor 1,000 → 200,
   `chip_markers.json` gains each marker's chromosome. Rejected: lending the chip of the same subject's autosomal
   export (writes another file's value into the facet; one person's FTDNA files can be two chips), an X-only branch.
   The karyotype's pairing of the two files stays RM269's (blocked on desk #135).
0. **2026-11-06, the lead's calls without a builder, for the person's veto**: RM6's quality filters are not built
   as a filter (charter invariant 7: no row-dropping cut-off; consumers threshold `genotype_evidence`; a `write_vcf`
   edge threshold is a new item on a consumer's ask); RM269's somalier point answered in the roadmap (somalier's
   sex rule is binary, reads no Y and only its own sites, so it is not the karyotype's source). Left unattended,
   each needing data or a design read first: RM5's `aadr_ho` overlapping regions, RM279's PGP pairs, RM281's
   WGS-learned I/D orientation (CGI `var` loads take about 25 min each from Krypton), RM4's FTDNA X-only export.
0. **2026-11-06, later**: RM278's quantizing pass measured on a 27 GB WGS BAM (12.5 min, 13.5 GB peak, as the plain
   pass), so RM278 waits on desk #209 only. RM287's opt-in run on a PGP-HMS 23andMe export: 51% of written records
   carry ALT `.` (added to desk #213). RM5's PCA uncertainty merged as e1b6600 (merge 4 of 6): the lead's call of method, a
   leave-one-autosome-out weighted block jackknife (SE per PC, vote stability, proportion SEs), on by default
   (4.8 s per target at `aadr_ho`'s shape); suite 2622 passed, 77 skipped, 8 xfailed. Its builder's calls for veto
   are in docs/SCHEMA.md "The PCA path's uncertainty" (the kept sites' SVD rebuilt from stored factors, the
   full panel's Procrustes target, blocks weighted by sites read, a minimum of 5 blocks). Not done: `consensus`
   could weight readings by 1/SE²; the vendored `svd_online` loops in Python per site.
0. **2026-11-06: the karyotype's `filtered_content` merged as 34e04e5 (merge 3 of 6 toward audit 16)**; suite 2610
   passed, 77 skipped, 8 xfailed. RM286's call, the lead's: store-chm13 stays its own opt-in store and `store`
   keeps GRCh37 and GRCh38 only (the default suite reads no store; a third collection in `store` would be
   considered by every `resolve_ref` for files that are rarely T2T); RM286 then waits for a T2T callset with DP.
0. **2026-11-06: RM4's indel-only genome merged as a merge of 406b728 (merge 2 of 6 toward audit 16)**; suite 2605
   passed, 77 skipped, 8 xfailed. The lead's call, for the person's veto: an indel-only half reads `wgs` at
   `MIN_WGS_INDEL_SITES` 116,000 (the ported floor's 0.233 ratio on 0.5M indels), absences still held by the
   filter. The builder also gated the panel reads (site genotypes, somalier `--unknown`) on the SNV class with
   `force=True`. Measured (counts): four of the five loadable PGP-HMS indel halves now read `wgs`. Building
   (merge 3 of 6): the karyotype withholds an indel-only facet (`filtered_content`), since its het share is not
   the calibrated quantity; SNV halves unchanged. Found, not fixed: panel reads of an SNV half lift the
   `content_filter_held` hold without the caller's `force` (existed before).
0. **2026-11-06: RM287's server-rules test merged as b18dd66 (merge 1 of 6 toward audit 16)**, tests only; suite
   2598 passed, 77 skipped, 8 xfailed. Of the eight rules a written chip fails (strict xfails), the lead keeps six
   as documented failures, for the person's veto: VCF 4.3 (no server code checks it), one contig per file (filter
   the calls), 20 samples (the input's), a two-non-reference call, duplicate probes (charter 8), `chr` names on
   GRCh38 (`contig_names="chr"`). Two to the desk: #213 hom-ref rows written ALT `.` (the servers drop most of a
   chip; default no change, recommended a writer option filling ALT from the manifest) and #214 code 25 as `XY`
   (refused; default no change, recommended X in the file). Also found: `contig_names="chr"` writes `chrM`, not the
   servers' `chrMT`; the servers count A/T and C/G and keep them unflipped (RM287's "refuse or flip" corrected).
0. **2026-11-05, RM6's A/T and C/G strand to desk #212** (default: left unread). F13's measurement already
   showed no manifest strand column predicts FTDNA's flips (each splits ~50/50), so only allele frequencies could
   settle them, a new data source. Not filed (the lead's reading): a flip confined to palindromic probes in a
   `forward` facet, which F13's check cannot see, since no reporting convention flips only those; 42 of 43
   measured exports read forward with at most one complement het. Building: RM287's server-rules test (merge 1
   of 6 toward audit 16). *Corrected 2026-11-06:* the stores are not empty; the lead had opened their parent folder. They are `/data/just-dna-cache/reference/store` (GRCh37, GRCh38), `store-chm13` (T2T-CHM13 too) and `store-ncbi36`.
0. **Audit 15 done 2026-11-05** (bf4b4f4..57489ba, a public-repo copy after repo-prep, Sol via Codex and Grok via
   Cursor): Grok found nothing; Sol two, both confirmed by reading: a partly duplicated chain makes `_segments`
   pick representatives from two chains, so a gap-spanning lift is refused as `split_across_chains` and depends on
   chain order (liftover.py); `consensus` refuses a parent made from another given parent but not two given
   facets sharing an ancestor (`normalize(c)` beside `i` imputed from `c`, or two derivations of `c`). Fixed and
   merged as 307e96e (suite 2586 passed, 76 skipped), with the stated pair's same-person check below and a
   TypeError the liftover test found (a shorter repeated block); `LIFT_VERSION` 15. The fix builder's calls for veto:
   the lowest common chain id taken; a stated pair checked only when its chip is given; `check_pedigree` gets no
   stated-pair row. Next audit after 6 more merges (0 of 6 now).
0. **Done 2026-11-05: RM282's decompose merged as 2b7c403 (merge 6 of 6: audit 15 is due)**: a symbolic
   `<DEL>`/`<DUP>`/`<INV>` meets another caller's breakends as truvari's default `decompose` does (key
   `decomposed`), a lone breakend near one reads `other_alleles`, and the mirror. The builder's ten calls for veto
   are in docs/SCHEMA.md "Symbolic alleles against breakends" (like meets like first; SVTYPE=CNV not decomposed;
   only `<DUP>`/`<DUP:TANDEM>`; an `<INV>` taken once; truvari's CI copying kept). Found, not fixed: `SVCLAIM`
   not kept, so a 4.5 `<DEL>` with `SVCLAIM=D` is still decomposed; the not-decomposed warning also counts a null
   `end_pos`. RM282 is blocked on desk #208 (a copy-number allele against `<DEL>`/`<DUP>`, default strict) and
   #89; #209 (a callset recording its BAM, default no change) holds RM278's last question.
0. **Done 2026-11-03, nothing running**: RM5's consensus merged as 6b5503c (merge 4 of 6): one panel's methods
   are one witness, averaged; only panels the caller declares disjoint multiply; its calls for veto in
   docs/SCHEMA.md "Combining ancestry estimates" (disjointness never inferred, every reading weighed alike,
   arithmetic mean). No decided buildable item is left that needs no person's data. RM6's lift across a
   gap of one chain merged as 855ab49 (merge 3 of 6; `GAP_LIMIT` 50 and "the gap does not follow the person",
   the gap's target bases written as context, are its calls for veto in docs/SCHEMA.md "Lifting" 2b). RM278's thresholds file and quantized
   runs merged (merge 2 of 6), its veto list in docs/SCHEMA.md "Coverage facets" (a contig's last base its own
   bin, unlike mosdepth; a headerless five-column BED ending in a whole number refused). RM269's person-level roll-up
   merged as 6bebc0c (merge 1 of 6 before audit 15); its builder's nine calls beyond the pinned ones (an X or
   Y line from a withheld callset still contradicts, a torn callset withholds the person, `x_copies` weighed
   too, the member saying most stands for a callset, and five more) are in its commit df943ad and in
   docs/LAYERS.md layer 4 for the person's veto; measured over estimated stays open.
0. **Imputation** (the person asked 2026-11-03 whether it belongs here or downstream): desk #180, default
   downstream, nothing built here. The read-back half is RM287 (per-site R2/DR2, an `imputed_from` link, the
   way out checked against a server's input rules), blocked on #180, yes after a present.
1. **The data cache holds whole private genomes** (RM268, shipped 731d38c): stale versions are swept on each
   step, and `clear_cache(source=...)` removes every copy of a deleted genome. Entries written before the
   index (REWRITE_VERSION 7) are swept as stale.
2. **The leak gate is on** (2026-10-18, the person's yes), installed by the kit's `bin/leak-gate`
   (v0.1.68): a hook in `.git/hooks/` that runs the pinned kit copy's gate, which `move-to-tag`
   re-points; `leak-gate status` says which copy. `.leak_words` (git-ignored, 4ff8393) holds the VCF sample names of the
   private genomes, read with `vcf_samples` and written without printing them; DeepVariant's
   `default` was dropped. Folder names are left out, as they are in tracked prose already. The kit
   built the install from agent-seat-blueprints#83, filed on the person's word. Not covered: a name in a file
   name rather than a VCF header.

## Tools, settled at the first seating (2026-10-18)

- **Kept**: `scripts/pgp_leech.py`, `pgp_participants.py`, `sniff_corpus.py`, the repo's data tools;
  nothing in the kit overlaps them. The lead runs no watcher of its own.
- **Taken up**: the kit's `bin/mutate`, run from the pinned kit copy, for every new check (the house
  rule as a tool). Nothing to install.
- **Declined for now**: `bin/merge-changelog`. Every seat here commits on `main` in one clone, so the
  changelog never meets a three-way merge; the driver line would also pin a path into the versioned
  plugin cache, which moves with every kit release. Take it up when build branches start merging
  back with changelog lines of their own: one `.gitattributes` line plus the local `git config` line
  in its docstring.

## In flight

The roadmap was read against the code on 2026-10-18 (da410cc): nothing open had shipped whole; the
status lines say what exists. Schema at 0.0.4.

- **RM270** (split multi-allelic rows) shipped 2026-10-19 and is in the roadmap history: B, the
  flags (1559215, e82e4af, the join placement fixed in 5f08965), and D, `rejoin_split` (2e84f1f), the
  person's choice on desk #45. Checked on a real genome split the bcftools way: all 88,713 sites with an
  ALT come back as the unsplit file has them. Not run: a file split by bcftools itself, Hail or GATK.
- **F8** resolved 2026-10-22 (desk #61's default): a sites-only VCF is refused with `NoSampleError`.
- **Desk #43**: the order of work; closed unanswered 2026-10-21, so its default (the roadmap pass first) stands, as followed.
- **RM269**: the person answered desk #61 in chat on 2026-10-22, "269c" = option 3, the full label
  (XX/XY/XXY/X0), which includes the facts and the X-copy estimate. Order: an RM4 slice (build from the
  header's contig lengths, as INFERRED) → facts on the facet → X evidence (diploid-written calls only;
  a haploid GT is the caller's assertion, its own line) → the Y region set (time-boxed to an hour; if
  nothing citable exists for GRCh38, back to the desk) → calibration on PGP-HMS with self-reported sex.
- **Builder run** (the person, 2026-10-22: "use opus subagent builders + worktrees pattern on decided items
  until I cancel"): Opus builders in worktrees, the lead reviews, merges, bumps the schema and pushes.
  Wave 1: RM3 (REF lookup, FASTA tier), RM4 + assembly label and seqcol, RM2 VCF side (source detector,
  dialects), RM2 array loaders. Next waves: RM269 build, RM6 writer, then the rest of Part 1 of
  docs/MVP_READINESS.md. Part 2 waits for the interview.
  Merged: RM4 (ee4d5d1, schema 0.0.5), RM2 arrays (53600af; 18 of 39 formats load). Wave 2 running: RM6
  writer, RM5 ancestry, RM269 evidence (handed the depth result: X/auto 0.42–0.50 vs 0.89–1.00, X-degenerate
  Y ALT DP/auto 0.56–0.82 vs 0.35–0.40). Open from the array builder: `dropped_fields` is `[]` for the new
  table formats and null for the rsid tables; aligning them changes values on files that already load.
  Merged next: RM2 VCF side (bd5c02e, 0.0.6), RM3 (db67f83, 0.0.7). Running: RM6 writer, RM5, RM269
  evidence, RM2 rest (CGI native, fbvs key=value). Held for the person or later, from RM3: a
  caller-asserted `assembly=` in `resolve_ref` (a label would stand in for evidence: declined for now);
  the `[reference]` extra's pysam backs nothing since RM3 (removing it is a surface change); UCSC
  `chr*_random`/`chrUn_*` names do not meet Ensembl accessions (1% of GRCh38 rows unread); one PGP
  VCF under 150 MB raised ValueError in `load` (not yet identified).
- **Desk #72** (who is who in felis, ksuhaster, newton; default: unknown, never paired) and **#73** (may
  Privé's ancestry files be redistributed; default: local only), filed 2026-10-22 when the person went
  unattended. `docs/ANCESTRY_PANELS.md` stays out of CLAUDE.md's read-first list (the lead's call: it
  matters only to ancestry work). Merged since: RM5 (4c6c9c1), RM6 writer (a1f3317), F10 + SV END
  (ec95596), RM6 normalize (9469c6b).
- **Wave 3** (2026-10-22): merged F9 (2ff9b00; strand finding renumbered F13), RM269 evidence layer
  (7384428: XY/XXY or unknown; XX and XO wait for a coverage facet), RM271 VRS ids (b41bda5; 19,000
  alleles equal vrs-python; `vrs_allele_ids` follows SCHEMA's `[ref] + alts` layout, not one per ALT).
  The lead decided RM268's outline (cache index, stale-version sweep, `clear_cache`, no LRU). Running:
  RM2 CGI loaders, RM6 follow-ups, RM268, RM6 liftover, RM4 chip detection + F13. Open from RM269:
  freeBayes males read an X het share of 0.38–0.40 (inside the unknown band; depth says one X);
  two Helix exomes read `wgs` (RM4); a starling upload fails in polars-bio ("invalid BGZF ISIZE").
- **Merged since wave 3:** RM6 follow-ups (16277e8: split tag read back, dedup on what a row states, ALT
  `-` anchored, `<*>` dropped on split), RM268 (731d38c). Running: RM2 CGI loaders, RM6 liftover, RM4 chip
  detection + F13. Open: should `ids` leave the dedup key (one upload keeps 9,213 same-allele pairs
  because of it); `resolve_ref`, `normalize` and `mint_vrs_ids` rewrite their spill, so running one twice
  on a facet breaks the first result's frame.
- **Wave 4** (2026-10-22): merged RM6 liftover (047f0f2, 0.0.8), filtered genomes (3dfeaad, 0.0.9), spill
  safety (59f2a58), RM2 rest: CGI native + key=value (aa095fd; 25 of 39 formats), RM4 chip + F13 (9d18bcb,
  0.0.10). Running: cache safety for load/liftover/CGI (also: the CGI and key=value work dirs were outside
  RM268's index, so `clear_cache` could not remove them), open loader findings F1–F4/F7 + Omni2.5 + the
  starling BGZF failure, RM6 remainder (tabix, gVCF output, minus-strand lift indels). Open for later:
  vcf_cgi's `absence_means` (vcfBeta's silence is a reference call: `blocks` understates it, a new enum
  member is a schema change); the empty allele is `""` in CGI and `-` in Genos; just-prs lists AncestryDNA v2
  as GSA v3, but the 16 stated V2.0 exports overlap OmniExpress (0.64–0.67) far more than GSA (0.26–0.28):
  a FEEDBACK item for just-prs once checked.
- **Wave 5** (2026-10-22/23): merged cache safety for load/liftover/CGI (6a68c5b), loader findings (602f27c:
  F2, F7, F15 fixed; F1 needs a dependency, desk #83; F3 and F4 surfaced), RM6 remainder (8ca6f40: tabix,
  gVCF output, minus-strand lift indels), follow-ups (6ce13b0: lifted rows realigned, DamagedBgzfError,
  F4 split against the reference; F16 resolved, F17 open). Running: F3 second facet + chip by marker
  overlap. Desk waiting: #72, #73, #80, #83. Part 2 of docs/MVP_READINESS.md waits for the interview.
- **Review of 76b0a2d..main** (2026-10-23, read-only Opus): queued for one fix builder once the consistency
  bundle merges (it touches the empty allele): (1) CGI native and key=value facets lack `variant_classes` /
  `content_filter` (merge seam; CGI's unanchored `""` alleles must count as indels first); (2) an fbvs merge
  record without INFO/SF lands in no facet, uncounted; (3) CHANGELOG still says F3 is open; (4) a non-damage
  BGZF read failure walks the file twice; (6) the appended-export facet takes the first export's build as
  stated; (8) CGI native `wgs` only by `#TITLE`, no `classify` fallback. Lead's decision on (5): the stale
  sweep removes only entries of an older version, never a newer one (two installs share the user cache).
  (7) REWRITE_VERSION: no stale copy reachable; bump on the next rewrite-rule change.
- **Builder run paused, 2026-10-23** (decided work done): merged consistency decisions (36dbecc, 0.0.11)
  and the review fixes (2aa5436). 1,046 passed. Desk #86 asks what next (interview Part 2, CLI, 0.1 prep,
  or stop; default stop). Also open: ruff is not a dev dependency (about 200 findings in the tree); the
  local `.env` samples dir has no PGP-HMS, so the opt-in PGP tests skip unless run with
  `JUST_VCF_SAMPLES_DIR=/mnt/krypton/Genomes/genomes`.
- **Standing rule (the person, 2026-10-23, approving a side agent's note):** a read-only merge audit after
  every six merged builder branches, because a hand merge once dropped a per-facet field from two loaders
  while every test passed. Last audits: 2aa5436 (after wave 5) and one running over 2aa5436..5b6ec3b. A
  guard test (every format's example loaded, no facet column null without a stated reason) is being built.
  Audit 2 (2aa5436..5b6ec3b) found: the CLI printed unredacted header text (a path in `##reference=` or a
  version line), `chip_absence` mixing facets, `links` dropped by `Person` and the CLI's facet pick,
  `rejoin_split` dropping SV columns, liftover swaps leaving per-ALT copy numbers, stale version notes.
  All seven fixes are with one builder, plus conftest defaulting the opt-in variables to empty (the
  auditor's own first test run read `.env` and could have opened local genomes for a few seconds; its
  output was never read and nothing left the machine).
- **Open, not started**: CLI (MVP row 18; not decided), the rest of Part 2 of docs/MVP_READINESS.md (the
  interview).
- **2026-10-24, the 7-day quota at 100% (resets 23:59 CEST):** no new builders until then. Two runs were
  left to finish: the consensus calibration builder (rates by confidence band, commit 78d6ede on its branch,
  its real-data check written) and merge audit 4 over 01fca0b..ad2f185 (report to the scratchpad's
  audit4.md). `tests/test_facet_gate.py` is gone from main; `tests/test_load_seams.py` is the one guard.
- **Audit 4 (01fca0b..ad2f185), done 2026-10-24:** no hunk lost in a hand merge. Fixed in 1a45d09: a
  consensus facet stood as an independent source in `Person`/`check_pedigree`; the consensus ploidy test
  built a pre-F22 atlas row and guarded nothing; SCHEMA.md history (orphan heading, stale bump wording).
  Calibration merged at 86daede; the rebuilt atlas is in main's `data/output/`. Next audit after six more
  merges.
- **2026-10-24 00:18 CEST, quota reset; building resumed** on layer 7 (82%), the one layer under 90%: one
  builder builds desk #94–#96 as non-default options (defaults unchanged, so an answer is a one-line
  change); one measures why the 60+ phred band is 2x overconfident and fixes it if no decision is needed.
- **Flaky test, 2026-10-24:** `tests/test_ancestry.py::test_prive_proportions_of_each_group[EUR]` failed once
  in a full run and passed alone and in the next full run. Its inputs are seeded (seed 11), so the
  nondeterminism is elsewhere (solver, thread order, or another test's state). Unexplained; a builder's.
- **2026-10-24 evening, paused on the person's word** ("pause after this item I restart"). All eight layers at or
  past 90% (docs/LAYERS.md); desk #100–#103 filed. Audit 5 (1a45d09..cc08843) done and its four findings fixed
  and merged. Open follow-ups from that fix, none started: HQ declared Integer with an unparseable value
  (`30.5,40`, `x,40`) still fails the whole 4.2 load (polars-bio sometimes names the field, so a retry dropping
  it is possible: a design choice); GQ declared Float under 4.2 truncates silently; PSO/PSQ declared
  `Number=1` with two values fail; FT declared Integer under 4.2 fails; CGI's `_number` nulls a non-integer
  score silently. Next audit after six more merges. The CGI var builder's worktree is kept for its
  `data/output` runs (copied to main's `data/output/`).
- **Flaky Privé test:** fixed in 71fe6fd (the inner join's row order); likely cause, failure message not kept.
   2026-11-28 20:15 CET: load 21-23 again (DeepVariant's call_variants at ~1000 % CPU). RM307 left to a watcher in
   the session (scratchpad rm307_watch.sh): waits for 1- and 5-min load under 2, then times the jackknife at default
   and at one BLAS thread, gives up after 12 h. Nothing else buildable; audit 19 still at 5 of 6.
   2026-11-29: the RM307 watcher gave up after 12 h (load never under 2). Timed under load 21: default 6-8 s,
   4 threads 1.6 s, 1 thread 1.8-2.3 s. Filed desk #501 (threadpoolctl in [ancestry], recommended; default on
   silence a doc line for OPENBLAS_NUM_THREADS=1). RM307 blocked: desk #501. Nothing buildable now.
   2026-12-05: desk #208/#209 ended on their defaults: RM278 done (73db18d); RM282 unattended, its `svlen` column
   with a builder (branch rm282-svlen; audit 19's 6th merge once it lands). Retro of 11-27..29 filed: epic #588,
   #589 (wait cap on machine conditions) and #590 (push peers' trunk commits each committing turn), both go ahead
   after 3 days; kit #960 (double term-end notice). Habits from it, no question needed: use $BLUEPRINTS_KIT (it
   follows the release now), never end a report with cleanup lines (/seats-cleanup lists them), ~8-line reports.
   RM282's `svlen` merged as deb9264, merge 6 of 6 toward audit 19 (suite 2980 passed, 79 skipped, 8 xfailed on both
   majors); RM282 waits until 2027-01-04 for a real second SV caller's file. Audit 19 (55cb460..deb9264) next.
   **2026-12-06: audit 19 done** (55cb460..deb9264, repo-prep copy, Grok and Sol via Cursor). Confirmed and fixed
   (merge 0b32220, suite 2986 passed, 79 skipped, 8 xfailed on both majors): concordance sized an allele with no SVLEN
   by a sibling's extent on a multi-ALT record (Grok); query read a probe-shaped one-base block for a non-SNV
   (Sol); svlen past 2^31-1 written unreadable (Sol). Rejected: an uncarried class's overlapping row in query
   (the row reaches the span; carried unknown either way). Pre-existing, filed as RM309: store readers during a
   migration's swap. Audit 20 at 0 of 6. Desk #212/#213/#214 ended on defaults: RM6 and RM287 done. RM286's T2T
   data found (1kGP on CHM13v2.0 carries DP); its calibration with a builder (branch rm286-calibrate).

**2026-12-06, later:** RM286 merged (e9e4469): T2T measured on 201 1kGP samples, X depth separates (gap 0.29),
the Y line has no two-X side in any T2T callset with DP, so T2T stays `uncalibrated_build`; F36 filed (the callset
unreadable as published); the polars-bio duplicate-ID header refusal handed to upstream-liaison. Desk #597 asks
whether T2T may answer `x_copies` from X depth alone (default no; then RM286 waits until 2027-03-06). RM309 merged
(e8f198e): the manifest names its facets directory, store layout 2, a reader during a migration sees one version.
Audit 20 at 2 of 6. 27 GB of RM286 data under /data/just-dna-cache/t2t-1kgp/ (`run/`, 16 GB, feeds the opt-in test).

**2026-12-07:** RM307 merged (3eecaf8) and RM4's manifests (444769d): ten GSA and OmniExpress versions in
`chip_markers.json` (1.45 MB), the chip still names the family; 0 of 108 PGP-HMS exports changed chip. The nine new
manifests sit in /data/just-dna-cache/manifests/, which `just_vcf.probes` reads whole wherever
`JUST_VCF_MANIFESTS_DIR` points there: GSA v3.0 A2 adds GRCh38-labelled probes, each probe keeps its own
`GenomeBuild`. Naming versions waits for more than one export that tells them apart. Audit 20 at 4 of 6.

**Practice, from desk #589 and #590 (the person's answers, 2026-12-08):** machine load never blocks a run (#589:
"Waiting on load was retired, keep the code, but remove it from decision tree as a blocker for execution unless it's
timing benchmarks, otherwise add cap"). Only a timing benchmark may wait for a quiet machine, at most 2 hours, then
it measures and records the load beside the figure as its noise; a wait on any other machine condition (a disk free,
a job finished) is capped at 2 hours too, then the item gets a state saying what it waits for. At every turn the lead
commits or merges, it lists `git log origin/main..main`, reads each peer commit there and pushes them with its own
(#590: "A: 1").

**The /data drive returns changed pages (desk #663, 2026-12-08):** files read-only since written now differ from
their sources in whole 4 KiB pages (the Ensembl GRCh38 FASTA under /data/just-dna-cache/reference/, a parquet lane).
Checked here: `git fsck` clean, every lead branch on origin (rm302 pushed, kept unmerged), the 13 manifests rehash
equal to PROVENANCE. Not checked: the just-vcf cache (refget store, spills, probes) and the RM286 `run/` cuts; until
the person decides #663, a strange opt-in failure is read as the drive first, and those caches are rebuilt
(`clear_cache`, re-run the cut script) rather than trusted once the drive is judged.

**Merge steps, from the retro of 2026-11-30 (desk #603):** after `git merge --no-ff`, run `uv sync --all-extras`
before the suite in a fresh merge worktree always, and in the clone when the merge changed `uv.lock` (RM307's extra
failed collection without it; RM312's first run in a plainly synced worktree collected 106 fewer tests and passed). Before
each push, `grep -n "merge pending" docs/ROADMAP.md` and rewrite each to its merge sha. A changelog conflict
between two same-day branches: keep both, the later merge's entry on top. A closing report names counts, never
an unmoved item, and has no "nothing to build" closer.

**Merge recipe (retro of 2026-12-11, desk #721):** `git worktree add -b merge-X .worktrees/merge-X origin/main`,
lock it, `git merge --no-ff BRANCH`, `uv sync --all-extras`; compare `uv run pytest --co -q | tail -1` with the main
clone's before the suite (a lower count is not green); the suite on both majors as one `run_in_background` call,
never `... && (suite) &`; archive the item and file residuals in the worktree (`item-next.py` from the main clone,
then `git checkout -- docs/ROADMAP.md` there, kit #1142); `grep "merge pending"`; push `HEAD:main`; remove the
merge worktree and the builder's, `git branch -d` each. Keep a review's report under `data/interim/`, never only in
the scratchpad (a reboot wiped audit 20's first run). **Builder brief template:** the item and the files to read
first; `uv sync --all-extras` first; touched tests on both majors, full suite once on the lock at `-n 4` (desk
#722, 2026-12-15); commit by path, one semantic block with its CHANGELOG line under `## Unreleased`, trailer
`Seat: just-vcf/lead (builder)` + Co-Authored-By; no ROADMAP edits; version/cache-key decisions said; a short
report (branch, commits, tests, veto calls, residuals).

**2026-12-11:** RM310 merged (a01ebd2; suite 3116 passed on both majors, run after the polars-bio repair); the
builder's calls for veto are in its commits 7a1d904..6d443fd (store refuses `extra`, `facet_id` unchanged by
`keep_fields`, list fields withheld where alleles move). RM312 filed for its residual. 0.1.0 built from a01ebd2 and
checked (dist/ in the clone, sdist src/README/pyproject/LICENSE only); the person uploads (`uv publish
dist/just_vcf-0.1.0*`, no token here), then cut `v0.1.0` at a01ebd2 and close RM311. Refget stores: GRCh37 chr7
(`store`, `store-ncbi36`) and GRCh38 chr8 (`store-ncbi36`) damaged, sources intact, rebuild is the person's. Desk
#332 withdrawn (svlen built). Kit #1108 (plan-state's default TEST): pass `-- TEST` here. Audit 20 at 5 of 6.

**2026-12-11, later:** RM312 merged (caa4b6f, archived 2aabf8f; suite 3131 passed, 85 skipped, 8 xfailed on both
majors): `Loaded.extra_declarations`, `write_vcf`/`write_vcf_zarr` write `extra` back, Number A/R follow their
alleles, `--keep-field` (exit 12 for a split-marker key). The builder's veto calls are in ROADMAP_HISTORY RM312.
RM313 filed `unattended` (G lists through a swap, a public-genome round trip). Merge 6 of 6: audit 20
(0b32220..2aabf8f) running as a tri-review over the repo-prep copy in the scratchpad. `item-next.py` run from a
worktree still reserves in the main clone's ROADMAP: revert that line there and write the entry in the worktree.

**2026-12-12:** audit 20 done (0b32220..2aabf8f, tri-review over the repo-prep copy; report kept in
`data/interim/audit20/`, git-ignored; the reboot had wiped the scratchpad's first run). Taken and fixed: eight on
audit20-fix (merge b5a5613: Zarr dimension sizes, sentinel per element, unknown Flag warned, writer-key collisions,
normalize dedup on schema columns, rejoin's A pad, two-caller declarations, Zarr test decoder) and the liftover
array-path routing on rm313 (merge fe6c2ba, `LIFT_VERSION` 19, every lifted facet id changes). Refused: the
REPEATED_ALLELE split_signal clearing (design), the BLAS cap under concurrent threads (speed), the CLI printing
kept field names (the user's own args). RM313 merged in fe6c2ba (G lists reordered on a swap; public DRAGEN round
trip, 5.06M calls equal; `JUST_VCF_PUBLIC_GENOMES_DIR`). Suite 3152 passed, 86 skipped, 8 xfailed on both majors.
RM314 filed `unattended` (non-VCF REF-stating formats lifted as array rows after normalize; needs a schema marker).
Audit 21 at 2 of 6. RM311: 0.1.0 not on PyPI at 2026-12-12 03:25 UTC, waits until 2026-12-13. Power cuts: october
shuts down Mon 2026-12-14 09:50 CET and Tue 2026-12-15 08:20 CET; no suite or builder may be mid-run then.
`JUST_VCF_RELATEDNESS_SITES_DIR` stays out of conftest's OPT_IN on purpose (public somalier sites, `.env` fallback).

**2026-12-12, 07:10 CET:** RM314 building (2f5a4d4): an Opus builder in `.worktrees/rm314` (branch rm314, locked).
The lead's calls in its brief, for veto: a per-row nullable `calls.source_ref_read` (site tables mix stated and
unreadable-REF rows in one facet, so a per-facet flag would misroute), carried through normalize/lift; null (a
migrated store) falls back to RM313's format routing, counted; schema 0.0.27 with a migration step; the builder also
checks `vcf_no_meta` in assembly inference (`sample_snv_rows` keeps only null-`source_ref` rows). Merge it with the
recipe above before the Mon 09:50 CET power cut. RM311's check is due 2026-12-13.

**2026-12-12, 09:10 CET:** RM314 merged (952e379, archived; suite 3200 passed, 86 skipped, 8 xfailed on both majors).
The builder's calls for veto: `consensus` and `rejoin_split` write `source_ref_read` True; the 0.0.27 migration proves
more than null (True where `source_ref` is set or the facet is a VCF loader's, False on genotype-table facets and on a
null-`source_ref` row of a facet read from a file; null, FilledUnknown, only on derived non-VCF facets); no
NORMALIZE/REJOIN/CONSENSUS/RESOLVE/MINT bump (spills keyed by SCHEMA_VERSION); `vcf_no_meta` now refused for the
right reason (it states neither lengths nor an assembly). The tqdm flake went to the liaison (P26, desk #723).
Local main had the liaison's two ledger commits beside the merge: joined by be063f8. Audit 21 at 3 of 6. No item is
unattended; the next date is 2026-12-13 (RM311, RM5's panel).

**2026-12-13, 02:50 CET:** RM311 moved to 2026-12-16 (0.1.0 not on PyPI at 2026-12-12 23:50 UTC); RM5 to 2027-01-13
(no 1000G/HGDP panel on Krypton or /data). Daily line posted. Nothing unattended; nothing running, so the power cuts
(Mon 09:50, Tue 08:20 CET) meet no builder or suite. The pane's draft line keeps the v0.1.369 reload from being typed.

**2026-12-14, 22:50 CET:** 0.1.0 on PyPI (20:30 UTC); v0.1.0 tagged at a01ebd2 and pushed; RM311 out (6e5c607);
just-dna-lite's lead told its build/RM15 swap can merge. RM286 waits until 2027-03-06 (desk #597 lapsed on its
default). Ordered the lead PyPI watcher (`[seat.lead.watch.pypi]`, kit L136/L137, with the post-publish branch
sweep) from agents-kit/builder in #agent-chat>builder (650139048), on the person's word; commit its handoff as handed;
no word back by 23:30 CET means look at its card. docs/DREAMS.md still untracked: the push to the public origin
waits on the person's yes.

**2026-12-15, 19:30 CET (before a reset):** the PyPI watcher came in as handed (6bd121a) and runs (baseline 0.1.0);
the sweep `[on_publish.sweep]` first acts at 0.1.1. Desk #722 lapsed on its default: pytest-xdist in the dev group,
merges and builders at `-n 4` (6c3a49c; 3200 passed, 86 skipped, 8 xfailed on both majors, about 4 min each).
RM1 waits until 2026-12-29. Retro of 2026-12-13/14 filed: epic desk #828, questions #829 (where docs/DREAMS.md and
other local-only files get a copy: default leave local) and #830 (say a draft-blocked reload once per release, in
#just-vcf>lead only; goes ahead after 2026-12-18), kit #1291 (plan-next.py crash) and #1292 (reload re-wakes per pin).
Retro mark at 2026-12-14. Plan: no item unattended or buildable; next dates RM1 2026-12-29, then the January waits.
Nothing in flight; no worktree of the lead's. 15 merged builder worktrees sit unlocked under .claude/worktrees.

**2026-12-15, 21:30 CET:** RM315 (S8): polars-bio's x86_64 wheels need AVX2. The person first suggested a workaround
here, then: "Ok then, submit upstream, wait for them to accept/reject, do not build WA". Filed as polars-bio #533 (P27,
upstream-liaison, who brings their answer); no code was written here. Looked at again 2026-12-29. A rejection puts the
workaround back to the person, never built on our own. Nothing in flight.

**2026-12-16, 00:15 CET:** the tooling seat retired to the lead (D2, ad91f8d): the lead holds `duties = "pin-mover
automode-rules"`, the watcher commands, the leak gate's install and the repo's `issues` watcher. On a kit release
announcement: `move-to-tag.py --take vN` from the pinned copy, then `--machine vN` and `watchdog.py follow --root .`,
then leak-gate status and `automode.py --check` (steps in `docs/seats/TOOLING_NOTES.md`, item 1). Correspondence sends
each new polars-bio filing's number for the `polars-bio-issues` skip; asked to reword three lines of its priming that
still name tooling. Seats: lead and correspondence.

**2026-12-16, 02:10 CET:** RM5 no longer waits on data: just-prs's `1000g` and `hgdp_1kg` panels are on Hugging Face
(`just-dna-seq/pgs-catalog`, `data/ancestry/`), copied to `data/input/ancestry_panels/` (git-ignored); an `aadr_ho` build
is in the session scratchpad (lost at reboot; rebuild from Krypton with `reference=` the store under
`/data/just-dna-cache/reference/store`). RM5 is `unattended`: the own-sample check as a rate over drawn samples, on
branch `rm5-own-sample` (pushed), with a critic pass on the floor first. P26: the suite runs with `TQDM_DISABLE=1`
(f826253; 3200 passed on both majors).

**2026-12-16, 12:30 CET (usage limit reached):** RM5 closed and merged (e58228b). S9's fork fix is on `main` (3202 passed on
both majors). **0.1.1 prepared, not released:** branch `release-0.1.1` (6dbc857, pushed), from v0.1.0 with S9 alone, since
`main` carries features and schema 0.0.27 and so is a minor release. Wheel and sdist in `.worktrees/release-0.1.1/dist/`,
the wheel checked in a clean environment (no pool thread after the import). Its full suite was started on both majors;
results in the session scratchpad's `r1.txt` and `r2.txt`, rerun if lost. Once green, ask the person to upload
(`uv publish`), then tag `v0.1.1` at 6dbc857 and bring its changelog section to `main`. RM317 and RM318: a builder on
branch `rm317-318` (`.worktrees/rm317-318`, locked), stopped or cut off by the limit; read its commits and
`git status` there before starting again. Decided: RM317 is a constructor returning a `Loaded`; both wait for the minor release.

**2026-12-16, 18:20 CET (usage limit reached):** 0.1.1 (6dbc857) is green on both majors (3118 passed, 85 skipped, 8 xfailed
each) and its files re-checked; the person is asked in chat to run `uv publish dist/just_vcf-0.1.1*` in the clone (builds go in the clone's `dist/`, the person, 2026-12-16). Once
PyPI has it: tag `v0.1.1` at 6dbc857, push the tag, bring its changelog section to `main`, tell just-prs's lead. RM317 (9695812) and
RM318 (5b17524) are committed on `rm317-318`, pushed, not merged: RM318 and the first draft of RM317 were read by the lead; left are
a read of 9695812, its three checks (person.py grouping, `facet_id` across polars majors, the facet through the other
steps) and the full suite on both majors. october shuts down Fri 2026-12-18 08:20 CET: nothing may be mid-run then.

**2026-12-16, 20:55 CET:** RM317 and RM318 merged (3307 passed on both majors), branch and worktree gone; just-prs told. 0.1.1 still
waits for the person's upload (PyPI has 0.1.0 only); then as the entry above says. Next unattended: RM319 (gtars floor 0.12.1).
`main` is a minor release (0.2.0) once the person wants one. Kit pin moved to v0.1.385 the same evening, so kit #1324
(no `automode.py --apply` on v0.1.384) is past.

**2026-12-16, 22:30 CET:** `/data` is reformatted at the person's next sitting (date in #agent-chat>disk first). Ours that goes
and is fetched or built again: `just-dna-cache/{just-vcf,reference,liftover,manifests,t2t-1kgp,zenodo}`; the two damaged refget stores
are then rebuilt from a fresh FASTA. `~/.cache/just-vcf` links to `/data/just-dna-cache/just-vcf`: check it resolves before the first
run. `/data/genomes` was in neither of the sysadmin's lists: all 44 files are on Krypton at the same size; told them.

**2026-12-19, 04:20 CET (before a reset):** october came back from the 12-18 power cut; `/data` was repaired by chkdsk and is
mounted again but still failing (keep writes small; reformat at the person's next sitting). Next shutdown **Mon 2026-12-21 08:50 CET**:
nothing mid-run then. Kit pin v0.1.386 (moved 12-19). Retro of 12-15/16 done: desk epic #876 (habit #877 report shape, habit #878
a person's step asked once, process #879 a control in test rules, goes ahead 12-22 unless refused; #829 carried under it), kit
#1347 to #1349 filed. Desk #830 closed on its default, so: a kit reload blocked by a pane draft is said once per release, in
#just-vcf>lead only, never in reports, and never "queued" while the watchdog says a draft blocks it.
Practices from the retro, for this seat: search published sources (Hugging Face, PyPI, the siblings' releases) before an item
says "none found"; compare the last tag with main before saying what a release would carry; on a request whose form is the
person's (a workaround or not), tell no other seat a plan before their word.
**In flight:** 0.1.1 waits for the person's upload (`cd /data/sources/just-vcf && uv publish dist/just_vcf-0.1.1*`; built from
6dbc857 on `release-0.1.1`, worktree `.worktrees/release-0.1.1` locked). Once on PyPI: tag `v0.1.1` at 6dbc857, push it, bring its
changelog section to main, tell just-prs's lead, unlock and remove that worktree. **Next to build:** RM319 (waits until today: the
gtars floor at 0.12.1, `_justify` reading the repeat unit from `normalize_allele`; full suite on both majors before the merge, and
finish before the Monday shutdown). `main` is a 0.2.0 whenever the person wants one.

**2026-12-19, 04:25 UTC (before a reset):** RM319 is built and committed on branch `rm319` (bf46152, pushed; worktree
`.worktrees/rm319`, locked), **not merged**: the oracle tests and the suite have not finished on it. `/data` read at about
2.6 MB/s with a dozen sessions' runs in disk wait, and `tests/test_vrs.py` sat 16 minutes in `submit_bio_wait`. Left, in
order: `tests/test_vrs.py` on both majors in the worktree; a mutation (force the repeat unit to 1 in `_justify`) to see the
oracle tests fail; the full suite on both majors; merge, push, close RM319 (`plan-state.sh`), and tell correspondence
that G1's mitigation in `docs/GTARS_PENDING_FIXES.md` is gone (its ledger, its edit). Shutdown Mon 2026-12-21 08:50 CET.
Kit v0.1.387 is out (plan watcher, abs-path check): no seat here waits on it, pin stays v0.1.386.

**2026-12-19, 05:20 UTC:** RM319 merged (4b7fecc) and closed, branch and worktree gone, correspondence told (G1's mitigation,
their ledger). Mutation check held: the repeat unit forced to 1 fails 3 oracle tests. The merge's suite showed 2 setup errors in
`test_reference_support.py`: module fixtures loaded into the user's real cache (set up before `isolated_cache`); fixed by a
session-scoped `session_cache` in conftest (6a14484, a test that fails on the old conftest). **Lesson:** a plain `uv sync` in the
main clone drops the extras; this clone runs `uv sync --all-extras` (a plain one made a full run skip the ancestry, liftover and
writer modules, 3139 passed against 3307). The sysadmin asks (#agent-chat>disk, 2026-12-19) that suites run off `/data`: `/tmp`
is a 65 GB ext4 on another disk, and `~/data/sources/just-vcf` is a copy on the system SSD.
**In flight:** 0.1.1 still waits for the person's upload (as the entry above says). Shutdown Mon 2026-12-21 08:50 CET.

**2026-12-19, 21:50 UTC:** D327's hand run (agents-kit/builder) read desk #877 to #879 as not forks; agreed, all three
withdrawn as moot. #879's rule landed (d4d6252, CLAUDE.md §6: a self-derived check carries a control that must fail).
Practices now in force for this seat: a report with nothing for the person is that line plus at most three lines, no
hashes or test counts (#877); a step only the person takes is asked once, in chat when present, on the desk as their move
when away, and never repeated in reports (#878). The 0.1.1 upload was asked in chat already, so it is not asked again.
Pin stays v0.1.387: no seat here waits on v0.1.388 or v0.1.389.

**2026-12-20 (before a reset):** kit pin moved v0.1.390 → v0.1.397 through the day as each batch said; leak gate on, machine
watchdog follows. Daily line posted 2026-12-20. Nothing in flight; no item unattended (next dates RM315 and RM1, 2026-12-29).
0.1.1 still waits on the person's upload, asked once (#878's practice: not asked again). Shutdown Mon 2026-12-21 08:50 CET.

**2026-12-22 (before the /sources move, october-mx RM5):** kit pin v0.1.398 → v0.1.403 through 12-21/22 as each batch
said; leak gate on, machine watchdog follows. This repository's GitHub issues are correspondence's from 2026-12-21 (D3,
amending D2; its `issues` watcher); the lead reads them only in correspondence's absence once the kit ships the duty
`issues`, and until then nothing covers that absence. polars-bio #534 and #536 are fixed on master (correspondence's
ledger): at the next lock move, retire their mitigations. Nothing in flight; no item unattended (next dates RM315 and
RM1, 2026-12-29). 0.1.1 still waits on the person's upload, asked once. After the move the clone is `/sources/just-vcf`:
check `git worktree list` (`.worktrees/release-0.1.1` keeps an absolute gitdir; `git worktree repair` if it breaks).

**2026-12-22, 21:10 UTC (after the /sources move):** the clone is `/sources/just-vcf` (ext4) since the sysadmin's move;
`/data/sources/just-vcf` is a symlink to it. Checked after the move: `main` clean and pushed, worktrees intact (none
prunable), leak gate on, `uv sync --all-extras` imports from the new path. `core.fileMode` is `true` again: 23 files the
NTFS copy left at 755 were set back to 644 on disk to match the index (none is tracked as 755). Pin v0.1.403. Nothing in
flight; next dates RM315 and RM1 on 2026-12-29; 0.1.1 still waits on the person's upload, asked once.

**2026-12-23, 04:40 UTC:** the pm seat arrived (cfdb15e, 484fb2b pushed) and opens 0.2.0's scope; milestones (the
#just-vcf>state post) handed to it, its source `LEAD_STATE.md` stale since 2026-11-25. Kit pin v0.1.405. **Audit 21 runs
before 0.2.0**: b5a5613..main (RM313, RM314, RM5 own-sample, RM317-318, RM319), a tri-review over the repo-prep copy in
`data/interim/audit21/` (brief, prep.txt, range.diff; reports land there). If the power cut (07:50 UTC) kills it, rerun
the same brief after. Then: fix its confirmed findings, full suite on both polars majors, tell pm. 0.1.1 still waits
on the person's upload, asked once.
**04:40 UTC:** the pm's facet grid filed as RM320-RM324 (6876e48), my calls in the items. RM321 (Strelka2) building on
branch `rm321-strelka2` by one builder; RM320 waits until 0.2.0 is cut (branch, merge after). Two runs now: audit 21
and RM321.
**Audit 21 done** (report `data/interim/audit21/report.md`): no high; eleven medium/low, mostly `load_rows` input checks
(Boolean/float gt cast to indices, content filter not inferred, end_pos shorter than REF, pos 0, empty chrom, REF
letters, u32 pos), `lift_positions` and a self-contradicting chain, `dropped_fields` null, SCHEMA's version line, and an
unchecked VRS cache question (RM319). All but one taken to branch `audit21-fix` (one builder); left as is: a
`load_rows` facet_id without the subject (documented, warned). Next audit after six more merges, counting from this fix.
**05:50 UTC:** RM321 merged (6700003) and pushed after the full suite on both majors (3313 passed each); its plan
item still to take out with `plan-state.sh RM321 --out` once main is pushed. Audit 21's fixes merged as 57a6606 on
local main (F37 clash: the audit's REF-letters gap renumbered F38); full suite both ways running
(`data/interim/suite/a21-*.txt`), then push and tell pm that main is 0.2.0-ready. The builder's call kept: a caller's
`end_pos` on an empty-REF insertion stays as given. Unlocked, for the person: the two builders' worktrees.
**06:55 UTC:** main pushed through ad3671e: audit 21's fixes and RM321 after the full suite on both majors (3335 passed
each), with the pm's three commits; RM321 taken out (39a83ab, residual F37). pm told main is 0.2.0-ready (the cut is
the person's). The pm's proposals filed: RM325 (snps layouts sniff refuses), RM326 (concordance's lift hint for two
GRCh38 editions, after 0.2.0), RM327 (atlas intervals when errors cluster); RM322 carries the counted masks and its first
trial. Nothing in flight before the 07:50 UTC power cut. After it: RM320 on a branch once 0.2.0 is cut; RM326 likewise.
**2026-12-23, 15:30 UTC (after the power cut):** pin v0.1.407 (clone and machine). RM328 filed (a6097ca), D4's liftover
in a `conversions` extra. Built on branches, waiting for the person's 0.2.0 cut, then merge + full suite both majors:
`rm326-editions-hint` (4a7c7f3, ef8ffef; touched tests 56 passed both majors) and `rm320-stated-facets` (4c2f067,
6a74270; schema 0.0.28, touched tests 526 + 233 passed both majors). RM320's calls kept: the statements stay out of
facet_id, so a facet already stored cannot gain statements in place (re-adding it with them is a StoreConflictError);
`query.FacetProvenance` and the CLI do not show them (`stated_library` can name a person, as `subject`). At merge, write
both into RM320's done note; the in-place amend is a new item if a user needs it.
**17:30 UTC:** pin v0.1.409. A lead watcher `trunk-ahead` (885a5c6) wakes the lead for any commit on local main origin
lacks (the pm's D5 sat 45 min). Held branches, merged after desk #961's term (2026-12-30) unless the person cuts 0.2.0
first: `rm320-stated-facets`, `rm324-shared-library-warning` (on rm320; 1b9711d; the unknown-library line only when one
parent states a library, labels compared exactly), `rm326-editions-hint`, `rm328-conversions-liftover` (building).
Order: 320, 324, 326, 328, one full suite both majors, push. Running: RM322 trials (public HG002 gVCFs under
/data/just-dna-cache/rm322, cap 120 GB), RM327 step 1 (docs only, merged when done). RM325 after the grid and RM328 (D5).
**21:00 UTC:** 0.2.0 cut and tagged (2bb92cb, `v0.2.0`), built in `dist/`, waiting for the person's upload
(`cd /sources/just-vcf && UV_CACHE_DIR=/tmp/uv-publish uv publish dist/just_vcf-0.2.0*`). Its notes name RM335's two
liftover faults as known. RM320, RM324, RM326 and RM328 merged on main (807c05e) after the full suite on both majors
(3385 each), and taken out; RM328's residual is RM336. **0.2.1** = v0.2.0 + RM335 on branch `release-0.2.1`
(`.worktrees/release-0.2.1`, locked; 39d9c00): full suite both majors running; then tag `v0.2.1`, build, give the
upload command, merge rm335 into main, take RM335 out with residuals filed (an indel at a chain's edge still lifts by
step 2; the target's REF as a third allele, 27 rows stay behind). /data writes crawl after the reformat (sysadmin
654422633): uv runs with a cache off /data. RM322 reruns once /data works. RM327 step 1 still with its builder.
**22:20 UTC:** `v0.2.1` tagged (39d9c00 on `release-0.2.1`, pushed; 3362 passed both majors); both uploads are the
person's, desk #967. Merge worktree `.worktrees/merge-0.2.1` (locked, branch merge-0.2.1, not pushed): 484e941 merges
release-0.2.1 into main (RM335 behind RM328's seam; LIFT_VERSION 22; the pyliftover lift gets neither RM335 fix, its
two tests xfail "RM336"), 54c53f4 merges RM330 (`one_assembly.shared_contigs`, CONSENSUS_VERSION 10). Next: merge
`rm329-deletion-span` when its builder reports, full suite both majors there (uv with UV_CACHE_DIR in the worktree's
data/interim), ff main, push; take RM335, RM329, RM330 out (RM335's residuals to file first: an indel at a chain's
edge still lifts by step 2; the target's REF as a third allele, 27 rows stay behind; RM336 gains "no step 2c").
Running: RM322 rerun (/data/just-dna-cache/rm322; /data slow under sustained writes), RM327 step 1.
**23:05 UTC:** main is b64ccd4 (pushed): release-0.2.1 (RM335), RM330 and RM329 merged (CONSENSUS_VERSION 11), full suite
on both majors 3422 passed each. RM335, RM329, RM330 taken out (b011b06, 694059b, d9114ce). Residuals filed (dbb1d24):
RM337 (an indel whose room ends at a chain's edge), RM339 (span_blocks: grade from the first block, `query` not rewired,
cost unmeasured); RM336 gains (5), RM335's two fixes; RM338 released (the third-allele route is the one step 2c
rejects). Worktrees merge-0.2.1 and release-0.2.1 unlocked, handed to the person with the seven merged builder
worktrees. Running: RM322 rerun (branch rm322-grid-trials), RM327 step 1. Waiting: the person's upload, desk #967.
Next unattended: RM331, then RM333, RM334, RM336, RM337, RM339.
**2026-12-24 ~02:40 UTC:** RM331 (assembly= fills reference; the builder ran tags through `##reference`'s withholding
rule, kept) and RM333 (chromosome 0 dropped alike, `;`-joined ids split, Final Report plus-strand pair read) on main,
c8fe7af, full suite both majors 3432 each; taken out, residuals RM340, RM341. RM337 measured genome-wide on HG002 GRCh37
(585,850 indels, none past a chain's edge): branch rm337-chain-edge (doc + opt-in test, JUST_VCF_GIAB_DIR) merges with
RM339's batch, then out as done with no fix. Building: RM339 (span grade, query onto span_blocks, cost), RM332 (masked
spans as no_call), RM322 rerun, RM327 step 1. RM334 after RM327 (same script). Unlocked for the person: merge-rm331-rm333
and the RM331/RM333/RM337 builder worktrees once merged.
**2026-12-24 ~07:50 UTC:** RM332 (masked GRCh38 spans as no_call), RM337 (measured, none past a chain's edge on chr1–22;
doc and opt-in test) and RM339 (weakest block grades a tiled span, CONSENSUS_VERSION 12; query on span_blocks) on main,
df93e57, full suite both majors 3464 each (the polars 1.x run was cut by a restart at 92% and rerun). Taken out
(c9fb014, 28027c1, d98ec95); residuals RM342 (write_vcf writes no ##reference), RM343 (masked editions unchecked),
RM344 (tiled-span carries, grade join) filed in 6517ca1 with twelve stale reservation lines dropped. Restarts killed
RM327's builder (2026-12-23 17:49, unnoticed 12 h: a "still running" notice is not proof; check the subagent jsonl's
last timestamp) and RM322's (05:39); both resumed by SendMessage. Kit pin v0.1.411. Building: RM322, RM327 step 1,
RM336 (pyliftover gaps), RM340 (assembly words; public headers only: a brief naming /data/genomes headers was refused
by the classifier), RM341. Worktree removal is the person's (classifier refused the lead removing its own merge
worktrees): merge-0.2.1, merge-rm331-rm333, merge-rm332-rm337 and the RM331/RM332/RM333/RM337/RM339 builder worktrees
are unlocked for them.
**Merge check (2026-12-24):** a fresh merge worktree's `uv run` syncs no extras, so the suite skips the `conversions` and
ancestry tests and still exits 0 (3332 passed, 133 skipped against 3464/93). Run `uv sync --all-extras` in a new merge
worktree before the suite, and compare the passed count with the last merge's.
**Merge suites (2026-12-24):** give each run `--basetemp=$PWD/data/interim/pytest-tmp`. With several pytest sessions on the
machine, pytest's rotation of `/tmp/pytest-of-mau` deleted a running suite's folder (2418 errors, `FileNotFoundError ...
popen-gw3`); the run was otherwise sound.
**2026-12-24 ~17:45 UTC:** on main and taken out today: RM336/RM340/RM341 (f7c8ccc, 3545 both majors), RM327 step 2 +
RM334 + RM346 (25d09b4, 3558 both majors). D8 (our liftover stays in the core): RM349 canceled, RM350 building (the
`conversions` extra leaves the package, pyliftover to dev, oracle beside the tests). D9 (a lifted ref call over a differing
base becomes a derived row): RM355, after RM351. Filed today: RM342–RM348, RM350–RM355 (RM351 the one-base chain gap,
building; RM352 target base as REF, RM353 dosage, RM354 `*`, all after RM351). Building: RM350, RM351, RM322 (rerun;
resumed after the 05:39 restart). Desk #994 taken (answered by D8). Data: /data/just-dna-cache/rm327 holds RM327's refget
store and GIAB BEDs; rm337 holds HG002 GIAB and GRCh37/38 references.
**At the release carrying them:** close winternewt/just-vcf#6 (RM358, PLINK 2 loader) and #7 (RM359, VCF Zarr loader); the
correspondence seat answered both and promised that.
**2026-12-25 ~01:55 UTC:** on main since the last entry: RM350 (4731f7c), RM351 (3fe3edc), RM322 findings (964ad29), RM357+RM358+RM359+RM323 (927f6d3, 3683 both majors). Filed RM360–RM368; RM365/RM366 are the person's (imputation, their own agent). Built, waiting to merge: RM352–RM354 (rm352-354-lift-recovery, 9e6b84a; merges after RM355), RM345+RM364 (rm345-364-header-sources, 18ce618). Building, all resumed after the 01:45 restart: RM355 (block ploidy column asked), RM363 (+RM348 item 1, HGDP+1kGP panel to /data/just-dna-cache/hgdp1kgp), RM325, RM342+RM343, RM344+RM361, RM360+RM362. Next: one merge batch of the six branches (RM355 first), then release 0.3.0 prep (the person uploads; issues #6, #7 close with it). Open with the person: plink2 trust (default: just-dna-lite hosts the fileset, asked), RM355's 0/0 path numbers (D9) once measured.
**2026-12-25 ~09:00 UTC:** on main since the last entry: RM355+RM352–354+RM345+RM364 (361d154, 3743 both majors), RM325+RM342–343+RM344+RM361+RM360+RM362 (5d371ee, 3992 both majors); charter edited per D14; test threads capped (conftest `STACKED_RUNS = 2`; polars floor 4 under polars 1.x, RM373). 0.2.2 (D15: 0.2.1 + RM346) tagged v0.2.2 and pushed, branch release-0.2.2; the pm uploads it (D16) from .worktrees/release-0.2.2/data/interim/dist (wheel a756cfce…, sdist e54c84d5…); after upload, check a clean install and unlock that worktree. Built, waiting to merge: RM363 (rm363-ancestry-no-group, c4b4fc2), RM347+RM368 (rm347-368-atlas-plink-names, f7cb6c7). Building: RM367+RM356 (rm367-356-lift-silence-gaps; RM367 measures first, stops for the person past a few % false), RM373 urgent (polars 1.x joint-sink deadlock), RM374 urgent (store verify; GRCh37 chr7 read back damaged from /data; rebuilt store goes to /cache/just-dna-cache/rm374). Open with the person: the plink2 trust question (default: just-dna-lite hosts), RM355's 0/0 path (1 of 12 agree; recommended dropping it), RM373 as a 0.2.3 (their call). /data is failing: write nothing there; new data on /cache. Root disk ~95%.
**2026-12-25 ~23:45 UTC:** on main since ~09:00: RM363+RM347+RM368 (42c6e13), RM367+RM356+RM374 (fcca315), RM373 (64070ba; the polars 1.x joint-sink deadlock, so no polars thread floor in conftest), RM375+RM370 (a86bd4a), RM372+RM369+RM376 (e7a1dcf), RM378 = D17 (20928c2), RM379 (ab9d4c7, docs), RM377 (2e42d01), RM382 (b2a5418), RM383 items 1–2 (5cbcd52). 0.2.2 on PyPI (D15/D16). Merging now: RM381 on .worktrees/merge-rm381 (store layout 3, per-file sha256, new hg19ToHg38 edition; I accepted layout 3 and verify-by-default). Building: RM380 then RM348 (agent a0801c4ae5b356230; panel reads one person at a time, detached). Waiting on the person's desk: #1291 (RM367 silence, shipped under default 1), #1318 (two rarer 0/0 cases, kept), #1323 (CGA caller line on write, left), #1336 (RM383 item 3 somalier; default 2, drop `--unknown` from extract; the builder's item-3 commits a7d05b2/5829a7a stay on rm383-gaps-cli-somalier unmerged). RM371 after RM348 (memory). Rules learned today: test threads 1 per worker (STACKED_RUNS); memory-heavy runs paced to fit RAM; builders' UV_CACHE_DIR=/cache/just-dna-cache/uv; long runs detached. /cache at 90% (6.4 GB free): rm374/reference is duplicated inside rm381/reference; once RM381 lands, point everything at rm381 and hand rm374's store to the person to delete.
- **imputation-extra (the person's branch, RM365/RM366):** its go-or-no-go decision is numbered D15 there, but main has D15–D17; at its merge it takes the next free D-number in DECISIONS and everywhere its code and docs cite it (the pm, 2026-12-26).
