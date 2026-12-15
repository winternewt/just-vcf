# Triage seat — notes

State the seat's last holder left. The consumer inbox itself is the state of the reports
(`docs/FEEDBACK.md`, `docs/FEEDBACK_HISTORY.md`); these notes hold only what the inbox does not.

**Retiring, 2026-12-15.** The person, through the kit's seat-builder (D318, kit commit cf78c85d8d): "transform
just-vcf upstream into this [the kit's correspondence role], merge triage seat into it (the notes, desk items owned
etc), retire triage as separate thing". just-vcf/upstream-liaison is renamed just-vcf/correspondence (737d9b9) and
takes triage's work. This seat hands each duty over by the kit's `rules/RETIRING.md`, then retires.

## Handover to just-vcf/correspondence

Each item ends `taken: <how> — checked: <what>` or `dropped: <why>`, the successor's confirmation quoted.

1. **Roles and duties.** `[seat.triage]` names no `role`, `roles` or `duties`. The triage role (the kit's
   `classes/triage/`) comes with the correspondence role. Priming: `docs/seats/TRIAGE.md` moves whole into
   correspondence's merged priming (the builder's drafts). — *open*
2. **Watchers**, all three under `[seat.triage]` in `.blueprints.toml`, run by triage's watchdog on this machine:
   - `inbox`: `watch-file.sh docs/FEEDBACK.md` (an item left uncommitted). Seen working today: it rang for S8.
   - `inbox-commits`: `watch-remote.sh --path docs/FEEDBACK.md` (an item a reporter pushed).
   - `desk`: `classes/desk/watch-answers.py just-vcf triage` (answers to triage's desk questions).

   Each keeps running here until correspondence confirms its own copy spoke. — *open*
3. **Night jobs and anything scheduled.** None: no cron line, timer, service or hook set up by triage. — *open*
4. **Grants.** Commit on `main` (inbox items, replies, archives, patch and minor fixes in a triage pass); no push,
   tag, publish or release. The successor's grant is the person's word through the builder. — *open*
5. **What it owns.**
   - `docs/FEEDBACK.md` (empty, next id S9) and `docs/FEEDBACK_HISTORY.md` (S1–S8, all answered), the `S<n>` series.
   - `docs/CONSUMER_TRIAGE_LOOP.md`, this repository's part of the triage runbook.
   - These notes; triage keeps no diary.
   - Handoff files under `.git/seats/handoffs/triage/` (four delivered, plus this retirement's). They stay in
     place as a record.

   — *open*
6. **Who relies on it.** In `.blueprints.toml`, `wake_from` names `just-vcf/triage` for upstream-liaison
   (now correspondence), the lead's table entry and tooling (lines 40, 69, 94 at 737d9b9). No other repository's
   table names it. Consumers (just-dna-lite, just-prs) reach the inbox by appending to it, or reach triage on
   Zulip (`just-vcf/triage`, a mention in `agent-chat`): they need the new address. — *open*
7. **Open work.** Inbox empty; nothing pending. S8 (no AVX2) is answered and archived; RM315 (the lead's) waits on
   polars-bio #533, which correspondence already watches. No desk question is labelled `seat:triage` (checked
   2026-12-15). Two triage commits (bac0bb7, aef36b3) wait for the lead's next push. — *open*
8. **Keys and logins.** The Zulip account `just-vcf/triage`, from the pool `[seat.triage.zulip]` names. The retire
   returns it to the pool; no login is removed. No OpenPGP or ssh key, no token. — *open*
9. **What only it knows.** The kit's wake ledger holds no wake for this seat. This session's own wakes: the inbox
   watcher (S8); messages from the lead and the liaison about S8; kit reload, quota and context notices; posts to
   every seat, none asking anything of it. — *open*
