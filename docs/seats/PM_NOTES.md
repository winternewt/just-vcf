# Pm — notes

The pm seat's working state, rewritten to the present before a reset (`docs/seats/PM.md`).

## Now (2026-12-23, first seating)

- **Scope filed:** `docs/proposals/PROPOSAL_FACET_GRID.md` as RM320 to RM324 (6876e48), the lead's: 0.2.0 is `main` after merge
  audit 21; 0.3.0 is one genome as many callsets on one reference. The lead files the RM items; it amends desk #209 and
  RM280's rejection of per-facet rows.
- **Open with the person:** liftover, option A (keep the shipped one, recommended), B or C in the proposal, asked in chat
  2026-12-23. What would settle it: what a `conversions` lift must do that `liftover` and `lift_positions` do not. On
  their pick, write D4 in `docs/DECISIONS.md`, naming RM6 and desk #160 as amended (or kept).
- **Settled:** the reference source stays the local gtars refget store; just-dna-compiler/pm advises the same (654178841).
- **0.1.1** waits on the person's upload, asked once by the lead; not asked again.
- **Milestones duty** is this seat's since 2026-12-23: `docs/seats/PM_STATE.md`, posted with
  `watchdog.py keep pm state '#just-vcf>state' docs/seats/PM_STATE.md`. One post per landed result in #just-vcf>milestones.
- **Roster done 2026-12-23**, `docs/LANDSCAPE.md` corrected from it. The report: `$XDG_STATE_HOME/agent-seat-blueprints/just-vcf/pm/surveys/`,
  a git clone of the private fogbank-isles/just-vcf, branch `pm/surveys`; push each new survey there. Surveys next, in order
  (`unattended`, code reads): DuckHTS, refbook, snps at HEAD, genokeeper (AGPL: its method only), MOSAIC. Running DuckHTS on public samples
  needs a row in docs/TRUST.md, which only the person sets: asked if the code read shows it is worth it.
- **Answered:** ngp/lead sent a real Strelka2 2.9.10 header (654180565) and takes the long layout; the account is marked.
- **Next:** `docs/STRATEGY.md` with the person, one question at a time; the proposal's trials (public data only,
  `unattended`); the triage of `docs/DREAMS.md`, which is untracked and the person's: its push waits on their yes.
- **To file on the kit** (`report-to-kit`): `/seats:seat NAME` skips the ticket lookup when punch-in exits 4, which any
  undeclared seat gets in a clone that still lists retired seats as pending; so a waiting ticket goes unseen.

NGP's table describes a private genome: it stays out of this public repository. A proposal names kinds of facet only.
