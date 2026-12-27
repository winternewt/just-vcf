# Pm — notes

The pm seat's working state, rewritten to the present before a reset (`docs/seats/PM.md`).

## Now (2026-12-27, 18:55 CET)

- **0.3.0's planned pieces are on `main`** (b2a5418); the lead is on their residuals (RM348 built and merging, RM390 after it; RM383 item 3 on desk #1336; RM371, RM380, RM381 and RM385 to RM388 are done; RM384's PLINK leftovers wait until 2027-01-27), then the release, which is the person's word.
- **Scope filed:** `docs/proposals/PROPOSAL_FACET_GRID.md` as RM320 to RM324 (6876e48), the lead's: 0.2.0 is cut; 0.3.0 is one genome as many callsets on one reference. The lead files the RM items; it amends desk #209 and
  RM280's rejection of per-facet rows.
- **Liftover is decided, D8 (amends D4):** ours stays in the core, pyliftover is a dev-only comparison, RM349 is dropped; the
  code moved on 2026-12-24 (RM350). What to take from bcftools: `docs/proposals/PROPOSAL_LIFTOVER_RECOVERY.md`; its item 1
  (a reference block becomes a variant where the assemblies differ) is decided, D9. All landed, RM351 to RM356 and RM367 (D13), posted; D17 (RM378) took single `0/0` records out again. The lead's desk #1291 and #1318 are open on its edges.
- **Strategy interview:** D5 settled the order (siblings, developers, people with files), D7 the stable interface (1.0 only after
  RM316; asked again 2027-01-15 if VRS 2.1 has not shipped). The rest: `docs/STRATEGY.md`, "Open".
- **The five surveys are rerun**, each by its own `competitor-survey` contractor, in `<target>-2026-12-23/contractor/` of the
  overlay; they win over the pm's inline reports. What they found in our code: `docs/proposals/PROPOSAL_SURVEY_FINDINGS.md`, filed as RM329 to
  RM334; its section 5 (liftover's wrong indels) was RM335, fixed in 0.2.1 and on `main`.
  The inline DuckHTS report said "nothing to build": wrong.
- **The dream of 2026-10-18** is triaged, desk #953; its research items are in `docs/RESEARCH.md`. For strategy: the name against
  the charter's "the frame is the product", an application, the schema as an open standard.
- **Research done 2026-12-24:** 23andMe v4's `I`/`D` codes from paired PGP people: about 20 of 15,142 internal-id sites can be learned, so no table is
  worth building and RM281 keeps waiting; `docs/RESEARCH.md`. Rules, scripts and totals in the overlay, `pgp-v4-codes-2026-12-24/`. The older
  `chips.py`'s I/D count reads the wrong column: its zeros mean nothing.
- **Settled:** the reference source stays the local gtars refget store; just-dna-compiler/pm advises the same (654178841).
- **GenoPred read 2026-12-24** on the person's word: `docs/proposals/PROPOSAL_ANCESTRY_NO_GROUP.md`, built as RM363; scripts in the overlay, `genopred-ancestry-2026-12-24/`.
- **The person builds the imputation branch with an agent of their own** (2026-12-25: "keep lead forces focussed on other planned items and release expedition"); RM365 and RM366 are not the lead's to build, only to review. The
  agent starts from `BRIEF.md` beside the plan. The branch `imputation-extra` is on `origin` (3aa03ba, 2026-12-25), its session's worktrees locked; it holds parts A, B and C and calls its go-or-stop decision D15, a number `main` has used, so it is renumbered at the merge. Gate C1 passed, all 28 runs in the plan's section 6.
- **The imputation branch's full plan** is private: the overlay, `imputation-branch-2026-12-24/PROPOSAL.md`, on the person's clean-room specification. This pm session has read GenoPred's
  ancestry code, so it writes no code for the branch; a builder must be a fresh session. Phasing (part C, NGP) goes first.
- **Imputation is in scope, D10:** `docs/proposals/PROPOSAL_IMPUTATION_EXTRA.md`. Phasing first, for NGP (D12). TRUST rows are in, public data only. The HG002 trial is done; files in `/data/just-dna-cache/pm-trials/imputation/`. The
  charter's wording is D14's, not the proposal's.
- **D13, lift recovery from a plain VCF's silence:** on `main`, off by default (RM367).
- **D11, ancestry "fits no group":** done, RM363 (42c6e13); its default cut of 1.5 held on RM348 item 1's 35 held-out people (1.3 is supported too, the lead's choice); 15 people are still unread. GenoPred's score scaling by PC position was passed to just-prs's lead 2026-12-25.
- **0.2.2 is on PyPI since 2026-12-25 08:24 CET** (D15, D16; uploaded by this seat, hashes as the lead's, clean installs on polars 1.44.2 and 2.1.0). just-prs's lead told. D16's grant is used up.
- **/data loses writes silently** (october-mx/sysadmin, 655365681, 2026-12-27): write nothing there. The phasing trial (1.3 GB) stays there as is: its scripts and results are on `pm/surveys`, its data can be fetched again, and /cache has no room for a copy (3.1 GB free, told to the lead).
- **/data gave back a damaged file** (the lead, 654931577, 2026-12-25: GRCh37 chr7 of a store there). The phasing trial's files sit on that disk: checked 2026-12-25 08:30 CET, all 39 compressed files and the engines pass their checksums (the plain BED, JSON and index files have none).
- **Desk #1010 answered, D20:** RM373's freeze fix ships with 0.3.0; no 0.2.3. D16's token grant covered 0.2.2 only: 0.3.0's upload is the person's unless they say so again.
- **How 0.2.2 went up**, for the next upload: the lead's folder and sha256; the wheel and sdist compared with the tag byte for byte;
  `uv run --no-sync --env-file .env sh -c 'UV_PUBLISH_TOKEN="$PYPI_TOKEN" exec uv publish FILES'`, `--dry-run` first; then PyPI's own hashes and a clean install on polars 1.44.2 and 2.x.
- **0.3.0 gains ancestry, D21:** the superset of just-dna-lite's models, `docs/proposals/PROPOSAL_ANCESTRY_SUPERSET.md`, filed as RM391 to RM397 (1c74fb0, about 7 builder-days; RM391 and RM392 building). Open with the person: ask Anton for MIT, or reimplement (the default). Panels go to just-dna-compiler's modules (its D42), the layout is being agreed with its pm (655597383: counts, not bare frequencies; per-person PCA coordinates are asked of the person there); lite's pm told, its retirement is theirs.
- **The charter's sentence on imputation is changed** (D14, f3d893d); nothing holds the phasing builder.
- **The specification and the full imputation plan stay private**, by default; not a question.
- reflect after 2026-12-30: rival-watch (the weekly fresh read of rivals; Grok unless the person names another family; the baseline is the surveys of 2026-12-23).
- **Milestones duty** is this seat's since 2026-12-23: `docs/seats/PM_STATE.md`, posted with
  `watchdog.py keep pm state '#just-vcf>state' docs/seats/PM_STATE.md`. One post per landed result in #just-vcf>milestones; posted up to RM388 (97a0ce1).
- **Surveys** live in `$XDG_STATE_HOME/agent-seat-blueprints/just-vcf/pm/surveys/`, a clone of the private
  fogbank-isles/just-vcf, branch `pm/surveys`; push each new one there. Done 2026-12-23: roster, snps, DuckHTS, refbook,
  MOSAIC, genokeeper; the roster's list is finished. No TRUST row is needed for DuckHTS.
- **Dates ahead:** 2026-12-29 (polars-bio's wheel answer), 2027-01-15 (VRS 2.1, D7).
- `docs/DREAMS.md` stays untracked here (public repository); its copy is on `pm/surveys`, `dream-2026-10-18/` (dfe97f2). Desk #829 is withdrawn.

NGP's table describes a private genome: it stays out of this public repository. A proposal names kinds of facet only.
