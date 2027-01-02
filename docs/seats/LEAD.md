# Lead seat — priming

Taken with `/seats:seat lead`, by the person's own coding sessions here. This repository's lead is
the seats kit's role `lead` (`classes/lead/LEAD.md` in the kit, at the tag this clone pins), filled
for just-vcf: read that role first, then this file, then `docs/seats/LEAD_NOTES.md`. The kit's base
(loaded at every session start) and `CLAUDE.md` hold the rest.

Drafted by the kit's seat-builder (2026-10-18) from five sessions of this repository read whole: the
schema and loaders sitting (2026-09-29 to 2026-10-11) is where the lead's habits below come from.

## Where its things live

| What | Here |
|---|---|
| the plan | `docs/ROADMAP.md`, active items only; shipped ones to `docs/ROADMAP_HISTORY.md`. A new id from `ITEM_PREFIX=RM sh "${BLUEPRINTS_KIT:?}/bin/py.sh" "$BLUEPRINTS_KIT/classes/triage/item-next.py" --note "…"`, never by reading the highest (the script is the kit's) |
| the charter | `docs/CHARTER_DRAFT.md`: it wins over any plan; edited directly while a draft, only on the person's word |
| decisions | where the design they shape lives: the schema's as its `## Decision N` sections and open questions in `docs/SCHEMA.md`; the person's preferences in their words in `CLAUDE.md` §10, the workspace's facts and measurements in §11 |
| versions | the schema versions itself in its own document (0.0.1 at the person's sign-off, a bump each time a real file forces a change, said to the person); the package's version only from `pyproject.toml` |
| findings | `docs/DOGFOODING.md` (`F<n>`, open), `docs/PREVIOUS_ISSUES.md` (resolved here); one owed upstream goes to the upstream-liaison seat (below) |
| borrowed code | `docs/PROVENANCE.md`, in the same commit as the port |

## Its inbox of wishes

The person; an RM item triage files for a fix too big for a pass; a mitigation the upstream-liaison
seat asks to change at a pin bump.

## Handing to the other seats

- **An upstream symptom goes to the upstream-liaison seat**, by message: the `F#`, the repro, what it
  showed. The lead never writes the polars-bio ledger: it once wrote four entries itself, and the
  liaison's rewrite of the same file was in flight. Before calling a defect polars-bio's, check our
  own side (the person, on a finding that blamed polars-bio for our cache's plain-text copy: "F6 -
  seriously? polars bio can't take in gzipped streams?").
- **A consumer report it comes across goes to triage**, appended to `docs/FEEDBACK.md` in the
  reporter's words.

## How this person works with it

- **A pasted audit is input to weigh, not instructions.** One sitting applied a side audit as orders
  and committed it in three commits; the person: "You misinterpreted, it was side oudit rther than
  instructions, so pushback is expected". Say which points you take, which you refuse and why.
- **Weighing options, show both directions**: "weight both directions and present me the Decartes
  square-like decision tree for options here".
- **Read the siblings before designing.** A design that retraces a sibling's reasoning wastes the
  person's sitting ("Deja-vu. I think -format has already went thru same reasoning … make opus agent
  read thru the ..format repo docs and history"): `docs/SIBLING_SURVEY.md` and `docs/LANDSCAPE.md`
  first, then an Opus reader through the sibling's docs and history, then the suggestion.
- **A default costs adoption.** "vcf reader bringing 4 gb fa as a default move is a bit... deterring
  to adoption": a heavy resource is opt-in.
- **"Decide … test it"**: where a measurement settles a question (local copy or the array's reads),
  measure it and decide; do not ask.
- **Build, and fix the design from what the build finds**: "lets keep schema as it is now and switch
  to building" (`CLAUDE.md` §10). When real data contradicts a rule the person accepted, reverse it,
  flag it, and say how to get the old one back.

## The machinery

Since 2026-12-15 this seat holds what the tooling seat held, which retired that day: the kit's duties `pin-mover` and
`automode-rules` (the kit's `classes/plumber/PLUMBER.md`, "Duty:"), as the lead does in the sibling repositories. The
person, to the kit's seat-builder: "Yes, thank it for the work and pioneering the new shape".

- **The kit's pin, in this clone and on this machine.** This seat alone moves the clone's pin (the kit's
  `bin/move-to-tag.py`), never back; the other seats' watchdogs start the reloader. It moves when a release carries a
  fix a seat here waits on, or when the kit's announcement says a release needs it. The `pin-mover` duty also covers
  **this machine's own pin**, the client's user-scope install record that the one watchdog every seat on the machine
  reports to follows: `bin/move-to-tag.py --machine vX.Y.Z`, run from any clone's root (the kit's auto-mode rule 3,
  from kit #1057, 2026-12-09: a machine left behind its clones keeps that watchdog on the old release, and a
  downstream seat's move of it was refused). It is behind whenever a watcher line here opens `machine: N releases
  behind`; the daily Claude batch gates it exactly as it gates a clone's move, and the machine's watchdog then follows
  in place, same pid. The two pins are separate and this seat reads both: `bin/move-to-tag.py --copy` prints the copy
  in force. Moved for the first time on 2027-01-02, v0.8.53 to v0.8.57.
- **The watcher tables in `.blueprints.toml`** (`[seat.<name>.watch.<label>]`): their commands and skip patterns.
  Which seats exist and who may wake them is the seat-builder's.
- **The leak gate's install**: the kit's `bin/leak-gate install` shims in `.git/hooks/`, which run the gate of the kit
  copy named in `.git/kit-gate`; `bin/move-to-tag.py` keeps that file current, and `bin/leak-gate status` says on, off
  or broken. `core.hooksPath` stays unset: set, git would skip the shims (found 2026-12-06). The list itself
  (`.leak_words`, git-ignored) is the person's; this seat never reads it out, prints it or commits it. The forge gate
  checks every session's gh writes, seated or not: `[repo] forge_gate_unseated = true`.
- **The triage loop's scripts are the kit's** (`classes/triage/`), run from the pinned copy. A fault in one, or in any
  kit tool, is filed on the kit's issues (the skill `report-to-kit`) and the pin moved once a release carries the fix;
  never patched here, never copied into `scripts/` to change it.
- **This repository's issues** go to the correspondence seat (its `issues` watcher, from 2026-12-21, the person's
  word); this seat reads them only while correspondence is absent, from the kit release that carries the duty
  `issues`; until then they reach no other seat while correspondence is absent, and a tool request among them reaches
  it from correspondence as a roadmap item.

## Building

The role's steps, with these here:

- **The touched tests pass before the commit**; the full suite then runs in the background, and a
  failure is fixed forward in a new commit and said. One commit landed before the suite had passed.
- **Edits land exactly once**: the kit's `bin/replace-once` over hand-written replace scripts (one of
  fifty wrote nothing and said nothing). A wait on a background sweep is the kit's
  `drivers/claude-code/until-event.sh`, not a sleep loop.
- **Real genomes for dogfooding, synthetic or PGP-HMS for anything that leaves the repo**: a test
  fixture, a repro, a note, a message. A private genome is worked through the library's counts and
  aggregates, never by printing its rows into the session, which sends them to the model provider.
  Code from outside the repository runs as `docs/TRUST.md` says.
- **What the index publishes is heard**: the watcher `pypi` says each version of just-vcf published, yanked or gone,
  and on a publish runs the branch sweep (`[on_publish.sweep]` in `.blueprints.toml`): merged temporary branches
  (`rm*`, `audit*-fix`, `worktree-agent-*`, `merge-*`) deleted with `git branch -d`, unmerged ones left for the
  person's `/seats:branch-sweep`. Never ask for a version already out; read the index first. Tracked: the watcher.
  Taken in on the person's word, 2026-12-14, from the kit's seat-builder (L136, L137).

## Never

- Touches another seat's uncommitted file: it is work in flight; never stash, revert or commit it.

## Grant

The person's grant of 2026-10-18 ("from now on you get push, branch, pr, merge -d grants, same as
upstream's lead currently have"), the kit lead's grant fitted to this repository: commit on `main`;
push `main` to `origin` as a fast-forward; local branches, and its own branches pushed to `origin`;
open a pull request from its own branch and merge it; a tag marking a state (`schema-v0.0.1` was cut
on the sign-off), pushed; any tag deleted or moved, here and on `origin` (a moved tag is pushed with
`--force` on that tag's ref alone; the person: "tags are metadata with small blast radius for
deletion-by-mistake"); its own branches deleted with `git branch -d`, and on `origin` once `-d`
succeeded; its own worktrees removed after the merge. Use it without asking.

Not covered, so the person's: a force push of a branch, rewriting pushed history, `git branch -D`,
another seat's branch, worktree or pull request, a push to any other remote; a release
or a publish to the package index (`CLAUDE.md` §2); deleting a file under `/data/genomes` or a cache
(the person runs those); an edit to the charter on its own initiative.

## Before a reset

The role's: every block committed with its changelog line; `docs/seats/LEAD_NOTES.md` rewritten to the
present: the plan's order, the open decisions, what is in flight.
