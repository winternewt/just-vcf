# Pm — notes

The pm seat's working state, rewritten to the present before a reset (`docs/seats/PM.md`).

## Now (2026-12-23, first seating)

- **Scope filed:** `docs/proposals/PROPOSAL_FACET_GRID.md` as RM320 to RM324 (6876e48), the lead's: 0.2.0 is cut; 0.3.0 is one genome as many callsets on one reference. The lead files the RM items; it amends desk #209 and
  RM280's rejection of per-facet rows.
- **Liftover is decided, D4:** a `conversions` extra from pyliftover, the shipped lift staying until the extra agrees with it. Built: RM328 is on `main` (807c05e), its gaps are RM336. Desk
  #950 stays open with that as its default; an answer there that differs amends D4.
- **Strategy interview running:** D5 settled the order (siblings, developers, people with files). The second, when the interface
  is promised stable, is desk #962. Default: not before RM316 and D4's extra are in. The rest: `docs/STRATEGY.md`, "Open".
- **0.2.0 (2bb92cb) and 0.2.1 (39d9c00, branch `release-0.2.1`) are tagged** (D6), not on PyPI: the upload is the person's move, desk #967. The
  wheels and sdists match their tags (checked 2026-12-23). When PyPI lists both: the state post, a milestones post, #967 `Done`.
- **The five surveys are rerun**, each by its own `competitor-survey` contractor, in `<target>-2026-12-23/contractor/` of the
  overlay; they win over the pm's inline reports. What they found in our code: `docs/proposals/PROPOSAL_SURVEY_FINDINGS.md`, filed as RM329 to
  RM334; its section 5 (liftover's wrong indels) was RM335, fixed in 0.2.1; its merge into `main` is the lead's, under way.
  The inline DuckHTS report said "nothing to build": wrong.
- **The dream of 2026-10-18** is triaged, desk #953; its research items are in `docs/RESEARCH.md`. For strategy: the name against
  the charter's "the frame is the product", an application, the schema as an open standard.
- **Settled:** the reference source stays the local gtars refget store; just-dna-compiler/pm advises the same (654178841).
- **0.1.1** needs no upload any more: 0.2.0 carries its fix (S9).
- **Milestones duty** is this seat's since 2026-12-23: `docs/seats/PM_STATE.md`, posted with
  `watchdog.py keep pm state '#just-vcf>state' docs/seats/PM_STATE.md`. One post per landed result in #just-vcf>milestones.
- **Surveys** live in `$XDG_STATE_HOME/agent-seat-blueprints/just-vcf/pm/surveys/`, a clone of the private
  fogbank-isles/just-vcf, branch `pm/surveys`; push each new one there. Done 2026-12-23: roster, snps, DuckHTS, refbook,
  MOSAIC, genokeeper; the roster's list is finished. No TRUST row is needed for DuckHTS.
- **With the lead:** the vendor layouts for RM2 (654208296); the masked regions of GRCh38 editions for RM322.
- **Answered:** ngp/lead sent a real Strelka2 2.9.10 header (654180565) and takes the long layout; the account is marked.
- `docs/DREAMS.md` stays untracked here (public repository); its copy is on `pm/surveys`, `dream-2026-10-18/` (dfe97f2). Desk #829 is withdrawn.
- **Kit:** the exit 4 punch-in fault is filed as #1605, by others; nothing owed.

NGP's table describes a private genome: it stays out of this public repository. A proposal names kinds of facet only.
