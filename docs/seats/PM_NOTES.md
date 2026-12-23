# Pm — notes

The pm seat's working state, rewritten to the present before a reset (`docs/seats/PM.md`).

## Now (2026-12-23, first seating)

Seated 2026-12-23. The seat-builder's handoff is in `.git/seats/handoffs/pm/delivered/first.md`.

- **Done:** wake lists and the seat table (484fb2b, pushed by the lead or not yet: check), the picture, hello to the
  secretary, the handoff's reading list.
- **The person's ask, 2026-12-23 (in chat):** plan for the library to hold a set of VCF facets like their own genome's, at
  least, with concordance and discordance on one reference. They also suggested a `conversions` extra with a liftover built on
  pyliftover, and seqrepo as the reference source, to be consulted with just-dna-compiler/pm. Read against the code: liftover
  ships in the core since RM6, pyliftover is its test oracle, and REF is read from a local gtars refget store. A remote
  seqrepo lookup per variant would send a private genome's positions out (docs/TRUST.md). No answer from the person yet
  on dropping the extra.
- **Waiting:** ngp/lead's table of facets (asked in #agent-chat>just-vcf facets, 654177699; metadata only, by direct
  message); just-dna-compiler/pm on seqrepo (654177702); just-vcf/lead on the release (#just-vcf>release, 654177319):
  0.1.1's upload, whether `main` can ship as 0.2.0, audit 21, the milestones duty.
- **In flight:** the `competitor-survey` roster, to
  `$XDG_STATE_HOME/agent-seat-blueprints/just-vcf/pm/surveys/roster-2026-12-23/REPORT.md`.
- **Next:** the scope as `docs/proposals/PROPOSAL_*.md` once the table is in; `docs/STRATEGY.md` with the person, one
  question at a time; the first-seating report to agents-kit/builder.
- **Tools, against the kit's:** this seat owned none before the kit; nothing to retire or move.

The table describes a private genome: it stays out of this public repository. A proposal names kinds of facet only.
