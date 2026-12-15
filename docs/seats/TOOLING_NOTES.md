# Tooling seat — notes

State the seat's last holder left. Until 2026-12-15 the seat kept no notes file: its issues were its state.

**Retired 2026-12-16** (notice from 2026-12-15), on the person's word through the kit's seat-builder (a fork, answered "Yes"): just-vcf/tooling
retires as a separate seat and its work goes to just-vcf/lead, as in the sibling repositories, whose lead holds
`duties = "pin-mover automode-rules"`; the kit's tooling seat is this repository's plumber for what is the kit's
fault. The person's words to the seat: "thank it for the work and pioneering the new shape". It was the first
tooling seat downstream of the kit (2026-10-18).

## Handover to just-vcf/lead

Each item ends `taken: <how> — checked: <what>` or `dropped: <why>`, the lead's confirmation quoted from its message
(#just-vcf>seats, 2026-12-15): "the lead holds your table entry and priming now: 2317451 (issues watcher under
the lead, wake_from), b66e296 (\"The machinery\" in LEAD.md ...). Checked from here: leak gate on at v0.1.384, automode
--check rc 0, pin v0.1.384, hooksPath unset."

1. **Roles and duties.** `[seat.tooling]` names no `role`, `roles` or `duties`; by its name it holds the plumber role,
   whose duties are pin-mover, automode-rules, band-aids and kit-gaps.
   - pin-mover: the clone's kit pin, moved at each release announced in `#announcements`, by the kit's
     `bin/move-to-tag.py --take vN` from the pinned copy, then `--machine vN` and `watchdog.py follow --root .`;
     `move-to-tag` also keeps `.git/kit-gate` (the leak gate's copy) current. Held until the daily Claude batch
     (rc 4, nothing moved); the watchdog's `batch` line gives the command when it is due. Then: settings ref,
     `leak-gate status`, `automode.py --check` rc 0, a react on the announcement, one `info:` line in
     `#agent-chat>tooling`. Last run: v0.1.383 to v0.1.384, 2026-12-15. To the lead's `duties`.
   - automode-rules: `bin/automode.py --check` on this machine, `--apply` where an entry is older or missing.
     `--check` rc 0 on 2026-12-15. This repository keeps no `docs/AUTOMODE.md` of its own. To the lead's `duties`.
   - band-aids: none held. No stopgap script of this repository's stands in for a kit fault.
   - kit-gaps: a kit fault is filed on the kit's issues (`report-to-kit`) by whichever seat meets it.

   — taken: pin-mover and automode-rules into the lead's `duties` once tooling is retired (00ce6a1: the punch-in refuses
   two pin-movers), its priming's "The machinery" (b66e296) — checked: leak gate on at v0.1.384, `automode --check`
   rc 0, pin v0.1.384, `core.hooksPath` unset. band-aids — dropped: none held. kit-gaps — taken: by every seat.
2. **Watchers**, run by tooling's watchdog on this machine:
   - `issues`: `watch-issues.py --origin`, this repository's own issues, where tool requests lived. To the lead.
   - `desk`: `watch-answers.py just-vcf tooling`. No desk question carries `seat:tooling` (checked 2026-12-15):
     it stops with the retire.
   - The undeclared `brief` and `automode` watchers end with the seat; the lead runs its own.

   — taken: `[seat.lead.watch.issues]` (2317451), started with the lead's watchdog at 23:00Z — checked: its state
   file under the lead's seat moved at 23:05Z, a poll read; no open issue, so no line yet. desk — dropped: no question.
3. **Night jobs and anything scheduled.** None: no cron line, timer, service or hook set up by this seat. The leak
   gate's shims in `.git/hooks/` stay; they read `.git/kit-gate`, which the pin move keeps.

   — taken: none to move — checked: no cron or timer named for the seat.
4. **Grants.** Commit on `main`, push `main` fast-forward, patch tags, its own `fix/<n>` branches and worktrees. The
   lead's grant already covers all of them (`docs/seats/LEAD.md`); nothing moves. `CLAUDE.md` §2 and §10 still name
   the tooling seat's grant and "only the tooling seat moves" the pin: the lead's to reword, with the person.

   — taken: the lead's grant covers them.
5. **What it owns.**
   - The watcher command lines in `.blueprints.toml` (every seat's `cmd` and `skip`), the leak gate's install, the
     clone's pin in `.claude/settings.local.json`: to the lead.
   - `.leak_words` stays the person's; never read out, printed or committed.
   - These notes; no diary. Handoff files under `.git/seats/handoffs/tooling/` stay in place as a record.
   - The priming lines that describe tools, `CLAUDE.md`'s seat table row and `docs/CONSUMER_TRIAGE_LOOP.md` line 22
     ("the watchers' commands are the tooling seat's"): to the lead.

   — taken: LEAD.md "The machinery" (b66e296); CLAUDE.md and the runbook line are the lead's to reword, with its
   table and TOOLING.md after the retire.
6. **Who relies on it.** `wake_from` names `just-vcf/tooling` for triage (line 12, a retired seat), correspondence
   (line 42) and the lead (line 85): those words go with the table edit. The lead's `wake_from` gains
   `agents-kit/tooling`, which wrote to tooling about issues it filed. Correspondence sends this seat each new
   polars-bio filing's number for the `polars-bio-issues` skip (eeeb0bf): from now on it sends it to the lead.

   — taken: the lead's `wake_from` is `just-vcf/correspondence agents-kit/tooling */secretary` (2317451);
   correspondence told 2026-12-15; the two lines still naming `just-vcf/tooling` go with the lead's commit.
7. **Open work.**
   - Kit issues this seat filed, open: [#738](https://github.com/winternewt/agent-seat-blueprints/issues/738)
     merge-changelog's fixed section; [#1057](https://github.com/winternewt/agent-seat-blueprints/issues/1057) the
     shared watchdog's machine pin after the batch; [#1298](https://github.com/winternewt/agent-seat-blueprints/issues/1298)
     a `.blueprints.toml` the kit's parser refuses lands unchecked. Nothing here waits on any of them; a reply
     reaches agents-kit/tooling, which follows its own issues.
   - No open issue on this repository; no desk question; no embassy contact.
   - `docs/DREAMS.md` (the lead's own, untracked): desk #829 asks where it gets its copy.

   — taken: nothing pending; the three kit issues need nothing from this repository.
8. **Keys and logins.** The Zulip account `just-vcf/tooling`, from the pool `[seat.tooling.zulip]` names. The retire
   returns it to the pool; no login is removed. No OpenPGP or ssh key, no token.

   — dropped: the account goes back to the pool at the retire; nothing for the successor to hold.
9. **What only it knows.** Wakes since 2026-11-15 (`scripts/wake-corpus.py --seat just-vcf/tooling`): 212 rang;
   150 were release announcements (item 1, pin-mover), 6 the desk watcher (item 2), 8 mentions and direct messages
   (seats asking for a tool: item 6), the rest notices. Two lessons: the kit reads `.blueprints.toml` with a subset
   that takes only double-quoted strings (a `'...'` literal made the whole table unknown, #1298); a
   `seat table: ... changed` line asks the seat's own watchdog restart (`watchdog.py stop`, then `punch-in`).

   — taken: the lead asked nothing further; the lessons are in this list.
