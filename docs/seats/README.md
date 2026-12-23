# Seats: standing roles a session can take in this repo

A **seat** is a fixed role a Claude Code session takes for its whole run. The seats here run on the
seats kit (`agent-seat-blueprints`): its plugin is pinned in this clone, and its base, loaded at every
session start, holds what every seat knows: messages, the desk, unattended runs, who speaks, one
writer per file. Every seat also loads `CLAUDE.md`, so the house rules are shared. What differs is the
seat's own priming file: why it exists, what it owns, how work reaches it, its grant and what it
never does.

Take a seat with `/seats:seat <seat>` in a session started in this checkout. A session that has not
taken one does the task it was given and takes no seat's work.

| Seat | Priming | Notes | Reached by | What it does |
|---|---|---|---|---|
| **correspondence** (was upstream-liaison) | [CORRESPONDENCE.md](CORRESPONDENCE.md), on the kit's `correspondence` role (triage and liaison) | [CORRESPONDENCE_NOTES.md](CORRESPONDENCE_NOTES.md) | the inbox watchers; an upstream symptom from the lead; its watchers on polars-bio's releases and filed issues | Owns what we know about polars-bio and the layers under it: reproduces, locates, decides verdicts, drafts filings, never files without the user's go. Takes over the consumer inbox from triage (the kit's D318, 2026-12-15). |
| **lead** | [LEAD.md](LEAD.md), on the kit's `lead` role | [LEAD_NOTES.md](LEAD_NOTES.md) | the user; an RM item or a mitigation from correspondence | The user's own coding sessions: the roadmap, the design, the build. Hands upstream symptoms and consumer reports to correspondence. Since 2026-12-16 also the machinery the retired tooling seat kept (D2): the watcher commands, the leak gate's install, the kit's pin (it alone moves it); a kit fault goes to the kit's issues. |
| **pm** | [PM.md](PM.md), on the kit's `pm` role | [PM_NOTES.md](PM_NOTES.md) | the user; the lead or correspondence needing a direction call; its watchers on PyPI and the weekly dream | The steer above the code: sizes a release's scope before the lead builds it, keeps the strategy record, the competitor register and the research list, runs trials, triages the dream. Proposes to the lead; writes no code and never edits the roadmap. Seated 2026-12-23. |

`.blueprints.toml` declares the seats and who may wake each one. `team.toml` lists the people on
the team by chat account. `docs/TRUST.md` is the trust register every seat checks before outside code
runs here.

## Notes files, and when a seat has none

A seat whose working state is not already in a tracked document gets `<SEAT>_NOTES.md` beside its
priming file: what is in flight, what it waits on, what it learned and has not yet written anywhere
durable. It is rewritten to the present before a reset, not appended to, and committed by path. It
holds state, not rules; a lesson still true next week moves into the priming file or `CLAUDE.md`.

The lead and correspondence have one; correspondence's holds only what its two homes do not (the merge's
phases, what waits on the person), since the triage loop derives its state from `docs/FEEDBACK.md` by
fingerprinting the reporter's text and the liaison part's state is its ledger. The tooling seat, retired 2026-12-16, left
`TOOLING_NOTES.md` as the record of its handover.

## What stays true for every seat

Repeated from `CLAUDE.md` because these are the ones a seat is most likely to meet:

- Never `git add -A` or `git add .`; stage explicit paths and read `git status` first. Commit as you go;
  never `git push`, publish or release unless told (the lead's grant tells it to push `main`
  as a fast-forward). No `--amend`, rebase, `reset --hard` or force.
  Never `git stash drop` or `git stash clear`.
- Another seat's uncommitted file is work in flight: commit your own paths by name; never stash,
  revert or commit theirs. The one exception is a consumer's item left uncommitted in the inbox, which
  correspondence commits as it stands.
- Never `uv pip install`; never bare `python`. The kit's triage scripts run through the kit's `bin/py.sh` (`CLAUDE.md` §8), never under `bash`.
- Never edit or commit a sibling repo beyond appending an item to its `docs/FEEDBACK.md`.
- Never run outside code without checking its standing in `docs/TRUST.md`.
- Never resolve a contradiction between two rules by inference: run the questionnaire in `CLAUDE.md` §1.
