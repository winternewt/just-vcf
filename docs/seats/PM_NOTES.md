# Pm — notes

The pm seat's working state, rewritten to the present before a reset (`docs/seats/PM.md`).

## Now (2027-01-01, 02:20 CET)

- **0.3.0's planned pieces are on `main`** (b2a5418); the lead is on their residuals (RM383 item 3 on desk #1336; RM348, RM371, RM380, RM381 and RM385 to RM388 are done; RM384's PLINK leftovers wait until 2027-01-27), then the release, which is the person's word.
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
- **The dream of 2027-01-01** is triaged, desk #1633, no question in it; four new research entries. Report and raw answers in the overlay, `dream-2027-01-01/`. Next one: a month on.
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
- **D11, ancestry "fits no group":** done, RM363 (42c6e13); its default cut is 1.3 since RM348 (8982327, 50 held-out people; it was 1.5). GenoPred's score scaling by PC position was passed to just-prs's lead 2026-12-25.
- **0.2.2 is on PyPI since 2026-12-25 08:24 CET** (D15, D16; uploaded by this seat, hashes as the lead's, clean installs on polars 1.44.2 and 2.1.0). just-prs's lead told. D16's grant is used up.
- **/data loses writes silently** (october-mx/sysadmin, 655365681, 2026-12-27): write nothing there. The phasing trial (1.3 GB) stays there as is: its scripts and results are on `pm/surveys`, its data can be fetched again, and /cache has no room for a copy (3.1 GB free, told to the lead).
- **/data gave back a damaged file** (the lead, 654931577, 2026-12-25: GRCh37 chr7 of a store there). The phasing trial's files sit on that disk: checked 2026-12-25 08:30 CET, all 39 compressed files and the engines pass their checksums (the plain BED, JSON and index files have none).
- **Desk #1010 answered, D20:** RM373's freeze fix ships with 0.3.0; no 0.2.3. D16's token grant covered 0.2.2 only: 0.3.0's upload is the person's unless they say so again.
- **How 0.2.2 went up**, for the next upload: the lead's folder and sha256; the wheel and sdist compared with the tag byte for byte;
  `uv run --no-sync --env-file .env sh -c 'UV_PUBLISH_TOKEN="$PYPI_TOKEN" exec uv publish FILES'`, `--dry-run` first; then PyPI's own hashes and a clean install on polars 1.44.2 and 2.x.
- **0.3.0 gains every ancestry method just-dna-lite has** (D21), ported under MIT (D22: the person is a co-author and has Anton Kulaga's approval; its `annotation/restoration.py` is no longer all the person's, so D22 is what licenses it). Scope: `docs/proposals/PROPOSAL_ANCESTRY_SUPERSET.md`, filed by the lead as RM391 to RM397 (1c74fb0); RM391, RM392 and RM393 (layout version 0) are on `main`. D24: the vote names the group, a distance cut says "fits none", the frequency likelihood tells close groups apart, even where that differs from lite, whose published answers only check a port. D23: no fallback to a broader group until after phasing (`docs/RESEARCH.md`).
- **The panel layout (RM393), settled with just-dna-compiler's pm** (655597383, 655600917, 655601658, 655603656; their probe `docs/probes/ANCESTRY_PANEL_LAYOUTS.md`): a panel keeps AC and AN wherever the source publishes them, since the frequency classifier's shrinkage and the ancient mixture's noise term read n itself and cannot run without it; each group carries its source spelling, a token and the broad group it folds onto (my call, so `ancestry.consensus.continental_of`'s keyword rule is not guessed again in every repository; their 0.16 will carry the three fields); a module is another grain, not a copy of our bytes, so a converter sits between (since 2026-12-28 their shape is one row per site too, their PROPOSAL_0_16; our builders write it, proposed for 0.4.0, the first item of that scope: settle it before they cut 0.16, or their panel tables leave 0.16, 655813965); Privé's reference is 122M rows in their shape, so a local file stays the way in for large panels. Open there, with the person: may a module carry rows about reference people (their PCA coordinates)? Our layout keeps those in a file of their own either way.
- **The PCA half of their module, read 2026-12-29** (656378668, their D43: the person allowed reference people, which answers the open point above): fits, with two changes to our layout before version 1, `source_group` and a unit-length check; in the proposal; both sides took them, ours is being built as version 1 on `rm393-layout-v1` (656386056), theirs is in their section 5 (656382463). They read AADR v66.p1 as CC0 by its DOI record, with citations asked; its Dataverse terms tab is still to be read before a module of it is published.
- **The charter's sentence on imputation is changed** (D14, f3d893d); nothing holds the phasing builder.
- **The specification and the full imputation plan stay private**, by default; not a question.
- reflect after 2027-01-04: rival-watch (the weekly fresh read of rivals; Grok unless the person names another family; the baseline is `rival-watch-2027-01-01/REPORT.md`).
- **Milestones duty** is this seat's since 2026-12-23: `docs/seats/PM_STATE.md`, posted with
  `watchdog.py keep pm state '#just-vcf>state' docs/seats/PM_STATE.md`. One post per landed result in #just-vcf>milestones; posted up to the 0.3.0 batch (291619b).
- **Surveys** live in `$XDG_STATE_HOME/agent-seat-blueprints/just-vcf/pm/surveys/`, a clone of the private
  fogbank-isles/just-vcf, branch `pm/surveys`; push each new one there. Done 2026-12-23: roster, snps, DuckHTS, refbook,
  MOSAIC, genokeeper; the roster's list is finished. No TRUST row is needed for DuckHTS.
- **The lead's landing estimates** (655611220, 2026-12-28; estimates, not commitments): landed: RM391 (5437421), RM392 (94ee88b), RM390 and RM393 (4b0e578), RM394, RM395, RM398 and RM400 (933ed10, a day early); RM399 is measured and blocked on desk #1505; RM402, RM404, RM405 and RM396's vote and gates are on `main` (2c596d6), RM396's calibration left; RM401 and RM403 building; RM396 2026-12-31; RM397, the end of the chain, 2027-01-01.
- **RM404, a fault in the released 0.2.2** (946eb61, urgent, the lead's): ancestry from a variants-only file of unstated silence leans to the wrong group; 0.2.2 gives no sign (no `within_panel` there), on real people cut to their variants 11 of 56 (`1000g`) and 7 of 56 (`hgdp_1kg`) changed broad group. On `main` (2c596d6), the 0.2.3 branch built. just-prs 0.12.11 refuses such files itself, so it needs no 0.2.3 for `infer_ancestry`; only its `infer_ancestry_prive` called alone waits on us, and it moves its `<0.3` pin once 0.3.0 is out (656337139, 656360774). just-dna-lite needs none. RM405, a second released fault (a reference row of another REF read as the panel's insertion), is on `main` too. When they ship is desk #1494 (default 0.3.0, the lead and this seat recommend 0.2.3, deadline 2026-12-31). An answer the person gives in chat is relayed there first.
- **RM396 is on `main`** (87501b8, 2026-12-30), with the one-base correction of RM405's guard: `main`'s known fault is gone. A 0.2.3 would first need that correction and RM404's new cut (0.85, was 0.75).
- **D25 and D26, the person, 2026-12-30**: a frequency fill for arrays by the person's own ancestry mix, and an exome told by its exon share with the spread confirming; proposed for 0.4.0 in `docs/proposals/PROPOSAL_EXOME_AND_ARRAY_FILL.md`, the trial in the overlay, `wes-detection-2026-12-30/`. The lead files the items.
- **0.4.0 takes the module reader** (this seat, 2026-12-30, answering just-dna-compiler/pm, 656570768; their 0.16.0 was cut 2027-01-01 at 701589e0, panel tables in, not on PyPI yet): in the superset proposal, with the one gap, their panels may hold indels and our layout version 1 may not. The rest of the scope opens when 0.3.0 is published. Filed as RM414 (a5a9281), state after RM397, four days by the lead's estimate; RM412 and RM413 do not depend on it, only rank below it.
- **Desk #1508** (the lead's, deadline 2027-01-02): two days on the lead's tooling before finishing 0.3.0; its recommendation puts 0.3.0 at about 2027-01-05, its default is half a day.
- **Roadmap check done 2026-12-30:** every item has an owner and an estimate (the lead, 656492942, not commitments): RM397 2027-01-01, the only ancestry step left; the 0.3.0 batch (RM393 version 1, RM401, RM403 to RM407) is on `main` (291619b).
- **Topics this seat follows** beyond the defaults (2026-12-30): `agent-chat>just-dna 0.16 ancestry tables`, `agent-chat>just-dna-lite ancestry through just-vcf`, `agent-chat>0.16 preview`.
- **RM397's landing is blocked, not stopped by the person** (desk #1615, the lead, 2027-01-01): october's bosun says its helper pressed Escape on 2026-12-30 to end a usage-limit wait; auto mode reads that as the person's stop and refuses the merge. Only a line typed by the person in the lead's own pane releases it, never a word relayed from here; then about 2 hours. `merge-0.3.0-rm397` is unpushed; 0.3.0 waits on it. Deadline 2027-01-03, default blocked.
- **Desk #1494 ended on its default** (2026-12-31): no 0.2.3, both fixes ship in 0.3.0. The lead is filing D25's and D26's items.
- **Rival-watch of 2027-01-01** is done: nothing replaces just-vcf; two lines of LANDSCAPE.md to correct, sent to the lead. Report in the overlay, `rival-watch-2027-01-01/`. Grok's leaf can search but not open pages, so its "checked" is rechecked here.
- **Dates ahead:** 2027-01-12 (polars-bio's wheel answer, RM315, and the charter draft, RM1; the lead looked at both 2026-12-29: open, still a draft), 2027-01-15 (VRS 2.1, D7).
- `docs/DREAMS.md` stays untracked here (public repository); its copy is on `pm/surveys`, `dream-2026-10-18/` (dfe97f2). Desk #829 is withdrawn.

NGP's table describes a private genome: it stays out of this public repository. A proposal names kinds of facet only.
