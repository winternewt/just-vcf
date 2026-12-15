# Decisions

The calls settled with the maintainer, one section each, `## Dn — the call (date)`, newest last: what
was decided, why, and the alternative it rejected. A call is never edited after the fact; a later one
that changes it says which it amends.

## D1 — One correspondence seat holds the consumer inbox and the upstream ledgers (2026-12-15)

The person, in the kit's seat-builder session on 2026-12-15: "transform just-vcf upstream into this [the kit's
correspondence role], merge triage seat into it (the notes, desk items owned etc), retire triage as separate thing"
(the kit's D318). just-vcf/upstream-liaison was renamed just-vcf/correspondence (737d9b9) and took the triage seat's
work by its handover checklist (`docs/seats/TRIAGE_NOTES.md`, f33c221); the triage seat retired the same day.

Why: both seats talk with what lies outside the repository, one down to its consumers and one up to polars-bio and
the layers under it, and a consumer's report with an upstream cause was handed between them; one seat works it in
one context, with each part keeping to its own files (`docs/seats/CORRESPONDENCE.md`, "Where the parts meet").

Rejected: keeping two seats, triage and upstream-liaison, each with its own session, account and watchers.

## D2 — The lead holds the machinery; the tooling seat retires (2026-12-16)

The person, asked by the kit's seat-builder on 2026-12-15 whether just-vcf's tooling seat should retire as triage just
had, its work to this repository's lead: "Yes, thank it for the work and pioneering the new shape". The lead took the
kit's duties pin-mover and automode-rules, the watcher tables, the leak gate's install and this repository's issues
watcher by the tooling seat's handover checklist (`docs/seats/TOOLING_NOTES.md`, c30ee3d); the tooling seat retired
on 2026-12-16 and `docs/seats/TOOLING.md` went.

Why: the machinery here is small (no scripts of its own since the triage loop's went to the kit), and the sibling
repositories run it the same way, their lead holding the pin and the rules, the kit's tooling seat their plumber.

Rejected: keeping a tooling seat of just-vcf's own, with its session, account and watchers, for a pin move a release.
