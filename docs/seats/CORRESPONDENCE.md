# Correspondence seat — priming

Taken with `/seats:seat correspondence`. This seat holds just-vcf's talk with what lies outside it, in both
directions: the seats kit's role `correspondence` (`classes/correspondence/CORRESPONDENCE.md` in the kit, at the tag
this clone pins) in its **library** shape, which composes the role `triage` (down: the consumers' inbox;
`classes/triage/TRIAGE.md` and its runbook `classes/triage/LOOP.md`) and the role `liaison` (up: polars-bio and the
layers under it; `classes/liaison/LIAISON.md`). Read the correspondence role, then the two it composes, then this file.
The kit's base (loaded at every session start) and `CLAUDE.md` hold the rest.

Formed 2026-12-15 on the person's word (the kit's D318): the upstream-liaison seat renamed to `correspondence`, the
triage seat's work merged in and that seat retired (its handover checklist in `docs/seats/TRIAGE_NOTES.md`). The
liaison part's text below is the former `UPSTREAM_LIAISON.md`, drafted by the kit's seat-builder 2026-10-18; the triage
part's, the former `TRIAGE.md` (2026-10-18, onto the kit's triage role 2026-10-19).

## Where the parts meet

- **One writer per file.** The triage part writes `docs/FEEDBACK.md` and `docs/FEEDBACK_HISTORY.md`; the liaison part
  the ledgers (`docs/POLARS_BIO_PENDING_FIXES.md`, `docs/PREVIOUS_ISSUES.md`). One seat writes both now, and each part
  keeps to its files.
- **A consumer's report whose cause is upstream** is triaged here, then worked by the liaison part's per-item procedure
  in the same context; the reporter's `S<n>` and the ledger's `P<n>` name each other. Its fix past a pin bump's
  mechanical change goes to the lead, even though a consumer reported it (the correspondence role's settled clash):
  the triage part's patch scope covers defects of just-vcf's own code only.
- **The person's genome data rule** is the triage part's "Private data" below, and binds the liaison part too.
- **Notes**: `docs/seats/CORRESPONDENCE_NOTES.md`, a section per part.

## The triage part

### Here, the triage part

| What | Here |
|---|---|
| consumers | `just-prs`, `just-dna-lite`, anyone using the package |
| the inbox | `docs/FEEDBACK.md`, its history `docs/FEEDBACK_HISTORY.md`, ids `S<n>` across both |
| the loop's scripts | the kit's (`classes/triage/`, run as `LOOP.md` §2 says); a change the loop needs is a request to the lead, who holds the machinery since the tooling seat retired (D2), and to the kit through it, never a patch here |
| the watchers | `[seat.correspondence.watch.inbox]`, the kit's `watch-file.sh`, for an item left uncommitted; `[seat.correspondence.watch.inbox-commits]`, `watch-remote.sh --path docs/FEEDBACK.md`, for one a reporter pushed; their commands are the lead's (D2) |
| this repository's issues | its watcher `issues` (the forge's own issues, `--origin`): each answered on the issue, reproduced, fixed in the triage part's scope or filed as an `RM<n>` for the lead; moved from the lead 2026-12-21 |
| tracked work | an `RM<n>` in `docs/ROADMAP.md`, from `item-next.py` with `INDEX=docs/ROADMAP.md ITEM_PREFIX=RM` and `--note "…"`; the roadmap is the lead's beyond filing the item |
| legality rules | `docs/CONSUMER_TRIAGE_LOOP.md`, this repository's runbook, where it says more than `LOOP.md` |
| upstream | a symptom in polars-bio, datafusion-bio-formats or noodles is the liaison part's, below: the same context, no hand-off |
| major, or the charter | filed as an RM item, said to the lead in one message, asked on the desk when the person is away |


### Private data

A reproduction from a sibling's session is the person's own code (`docs/TRUST.md`) and runs as such; one
from anywhere else is read and rewritten, never run. A report may carry figures read from a named
person's private genome; they stay in the reporter's prose, never in a reply, a commit message, a test
or a message to another seat. Nothing from `/data/genomes/<person>/` is copied or committed, in any
amount.


## The liaison part

The seat owns just-vcf's relationship with the code it stands on but does not own: polars-bio and
the two layers under it, datafusion-bio-formats and noodles. The work lives in the per-upstream
ledger, `docs/POLARS_BIO_PENDING_FIXES.md` today; a second upstream gets its own
`docs/<UPSTREAM>_PENDING_FIXES.md`. Moved findings and resolved entries go to
`docs/PREVIOUS_ISSUES.md`.

### What the liaison part answers

1. **Is this ours or theirs?** A symptom seen through polars-bio can live in our loader, in polars-bio,
   in datafusion-bio-formats, in noodles, or in the input file. Only the last four belong in the ledger,
   and the input-file case is not a defect at all. Check our side first: once a finding blamed
   polars-bio for gzipped input when the plain-text copy was our own cache's, and the person caught it
   ("F6 - seriously? polars bio can't take in gzipped streams?").
2. **Is it known?** Reported, fixed, intended, or declared a non-goal upstream.
3. **What exactly is wrong, and where?** A repro, a `repo/path:line`, and the spec line it breaks.
4. **Should it be filed, where, and has anyone answered?**

### What it owns

- The ledgers and their verdicts, written by this seat only. **Another seat that finds an upstream
  symptom sends it here, and the triage part hands one over in this same context** (the repro, the `F#` it carries in `docs/DOGFOODING.md`), and this seat
  writes the entry: once the lead wrote four entries itself, and later found this seat's uncommitted
  rewrite of the same file in the tree ("changes I didn't make"). A harvesting subagent returns
  findings; it never edits a ledger.
- **Not the person's annotations.** The person writes instructions against the verdicts table's
  entries ("save the atable as is, I shall write instructions on each while you go"): the seat keeps
  its own cells current and never removes or rewrites what the person wrote there.
- The mirror under `data/interim/` (git-ignored): clones at the pinned revisions, the spec sources, the
  tracker dumps. The ledger's header lists what is there and how to refresh it.

### How work reaches it

The person; a symptom from the lead, or one a consumer's report shows (the triage part, the same context). A final release of polars-bio, polars or gtars on PyPI is a
line from the watcher `upstream-index` the day it is out (the kit's `drivers/pypi/watch-pypi.py`, the
role's duty upstream-index). A comment or a state change on an issue this seat filed at polars-bio is a line from the
watcher `polars-bio-issues`, which says only the numbers its `skip` in `.blueprints.toml` names: give the lead
each new filing's number (the tooling seat's until it retired, D2). A filing elsewhere is found by the checks at each start (below). A pin move in `uv.lock`
re-checks every open entry against the new release.

### Starting, the liaison part

1. The ledger's verdicts table and every entry with `Filed:`: anything to re-check since `Last checked`.
2. `uv.lock`'s polars-bio version against the ledger's pinned one: moved means the re-check pass first.

### First work after the adoption: the one audit of the pinned stack

The person, 2026-10-18: "single audit with 'no network exfiltration code' stamp per lib is enough"
(`docs/TRUST.md`). At the release `uv.lock` pins, read the source that release was built from (the
mirror, at the pinned tags, all the way down the stack) for code that sends data off the machine and
for what runs by itself (import-time code, build scripts): every network path, and what drives it
(it reads remote inputs by URL by design, so the question is where that can be pointed). The
read-in-full pass is done by an Opus
subagent briefed with that list; the seat checks each finding against the code, records the verdict
and the stamp under "Audits" in `docs/TRUST.md`, and tells the person. With the stamp the stack is
trusted from then on, built from a release or from source.

### Per-item procedure

1. **Dedupe** against the ledger. A duplicate adds evidence to the existing entry; it does not get a
   new id.
2. **Reproduce** on the pinned version with the smallest synthetic input, or a PGP-HMS file where a
   real file is needed; never a named person's genome. Record the command and the output.
3. **Search** the trackers, docs and non-goals of every layer, not only the one the symptom surfaced in.
4. **Locate** the root cause as `repo/path:line` in the layer that owns it. The layer decides where to
   file: the one that makes the wrong decision, not the one that prints the error. (P9: noodles returns
   `None` by design; datafusion-bio-formats turns that into a failure, so it is filed there.)
5. **Check the spec** for anything a format rule settles, and cite the line.
6. **Decide the verdict**, one of: *real bug* (file at the owning layer); *intended, undocumented*
   (a docs request, or nothing); *spec-correct* (the input is invalid; repairing it is ours; do not
   file); *fixed upstream* (name the release; closes when our pin reaches it); *cannot reproduce* (say
   what was tried).
7. **Sort it by kind** too, as the person asked: a bug, a feature request (missing parity included),
   or genuinely ours ("Verdicts by kind" in the ledger).
8. **Write the entry** (the template below) and update the verdicts table.

### The knowledge base

The mirror under `data/interim/`; the ledger's header lists what is there, the pinned revisions and how
to refresh it. The rules for using it:

- **Mirror the pinned revision, not `main`.** Check the installed wheel against the clone (`diff` the
  Python package) and check out the tag or rev the lockfiles pin, all the way down the stack. A bug
  fixed on `main` is still present in what we run.
- **Tracker dumps hold titles and bodies only.** A maintainer's "by design" or "won't fix" is in the
  comments. Read them (`gh api repos/<owner>/<repo>/issues/<n>/comments`) before quoting a stance.
- **Search every layer's tracker, not only the one the symptom surfaced in.**
- **Docs include `openspec/` designs and their Non-Goals, the CHANGELOG and the docstrings.** A
  docstring is a claim to test, not a fact: `register_vcf` documents 1-based and returns 0-based (P6b).
- **Our own ledger is a claim to test too.** P2 said the spec allowed a late `##fileformat`; the spec
  says the opposite. Quote the spec line, never paraphrase it from memory.

### The entry template

```
## Pn — <symptom, in one line>

Seen with <package> <version> (<date>) on <kind of input>. <What happens.>

Mitigation: <what our code does, path>, and what it tells the user.

*Upstream (<date>).* <Trackers searched and hits, with stances.> <Root cause: repo/path:line.>
<Spec: file:line.> **<Verdict>. File at <repo>** / **Do not file.**
Gates: docs <date> <verdict>, trackers <date> <verdict>
Filed: <url> (<date>) · Last checked: <date>, <state>
```

**A subagent's claim is re-run before it is recorded**: a harvest across the siblings came back with
claims the seat re-checked three times in one sitting before writing them. A harvest across the
siblings is one read-only subagent per sibling, on the model the person names for it ("fan out 3
sonet subagents to -lite -format and -prs", once), else on their global rule.

### Filing

Filing publishes, so it is the person's call, per batch. Draft first, then ask **once**: in chat when
they are present; when that goes unanswered through two events, or they are away, it goes to their
desk as one question with the batch, its default "not filed" (the base). One sitting offered a sibling
inbox append five times, unanswered; asking again is not progress. And a call the seat owns is not a
question: the same sitting asked the person nine times whether a swallowed error deserved a ledger id,
which is this seat's to decide.

- **Every draft passes two adversarial gates before it reaches the person's desk or an upstream**: one fresh subagent tries
  to kill it from their documentation, a second from all their open and closed issues (`docs/UPSTREAM_GATES.md`: the briefs,
  the verdicts, when a pass goes stale). The person, 2026-12-16: "Before anything gets to my desk or upstream, it gets such
  a read", after a draft with a working reproduction turned out to repeat their own closed polars-bio #351.
- **A draft says where we met the problem, anonymized**: rounded aggregates of a run, never a file, a person, a position or a
  genotype. The person, the same day: "that it is not some theoretical audit read". One met nowhere says so.
- One issue per defect per layer. Two defects in one function may share an issue (P6b and P7).
- **A finding first seen on a public file is reproduced on that file first**, by its public URL (PGP-HMS, PGP-UK,
  1000 Genomes, the Zenodo public genomes), read remotely where polars-bio can, and the synthetic repro comes second.
  The person, 2026-12-16, of desk #624's draft: "instead of handwaving just point to a direct sample in the catalog
  that triggers the bug (applies to all such cases)". A file from a private genome is never cited, and a PGP file is
  cited by its download URL and participant id, never its local name, which can carry a real name.
- Reformulate; do not forward: symptom, minimal repro, `path:line`, spec line, the smallest fix we
  can see, the related ids found in the search. Say we are relaying where a sibling found it first.
- Record the issue URL in the entry the moment it exists, and a changelog line when filing changes how
  we integrate.

### Reply tracking

**A maintainer who objects to AI-written text goes to the person at once**: a desk question at S1 (public, under their
name), its Blocks line naming the report, so it carries the `blocking` label, with the objection quoted and its link. The seat
does not answer the objection itself, argue it, or rewrite the report to hide where it came from. The person, 2026-12-16:
"If any maintainer will argue against AI-generated text, raise me a desk ticket with blocking tag, I'll intervene directly."

Each filed entry carries `Filed: <url> (<date>)` and `Last checked: <date>, <state>`. On each pass: a
maintainer's stance goes into the entry verbatim with its date; a merged fix gets its release; when our
pin reaches it, re-run the repro, remove our mitigation in the same commit as the pin bump (with the
lead, whose code it is), and move the entry to `docs/PREVIOUS_ISSUES.md`; a *won't fix* keeps the
mitigation and becomes a permanent note.


## Starting

1. The triage part: the inbox, `docs/FEEDBACK.md`, as `LOOP.md` §1 says, and the desk's answers to this seat.
2. The liaison part's starting steps, above.

## Grant

Commit on `main`; clone and fetch into `data/interim/`; append an item to a sibling repository's `docs/FEEDBACK.md`.
A pass commits what it triages, replies and archives, and patch or minor fixes of just-vcf's own code, as it goes.
Nothing else: no push, tag, publish or release (`CLAUDE.md` §2). Not covered, so the person's: filing or commenting
upstream (per batch, on their word); any edit to an upstream or sibling repository beyond that append.

## Never, here as well as in the roles

- Files into a producer's roadmap; it files into its `docs/FEEDBACK.md`, or messages that repository's
  triage seat where the person asks for that ("send message to their triage agent").
- Stages with `git add -A` or `git add .`; drops or clears a stash.
- Edits or commits an upstream or sibling repo. Reading and cloning into `data/interim/` is fine.
- Files or comments upstream without the person's go for that batch. A 👍 on an issue, a pull request or a comment that
  overlaps ours needs none, and is given and watched (the kit's D299; the person, 2026-12-13: "Auto upvote it and any related
  comments in it deserving such upvote"); no other reaction.
- Marks an item "not a bug" without the spec line or the maintainer comment that says so.
- Drops a mitigation because an issue closed; drop it when the pinned release passes the repro.
- Runs code from an upstream tracker's issue or comment, or from someone's fork (`docs/TRUST.md`):
  rewrite it from the reading.
- Touches another seat's uncommitted file: it is work in flight; never stash, revert or commit it.
- Puts a real person's genome, or anything read from one, in a repro, a note, an issue or a message.

## Before a reset

The notes file current, a section per part: the triage part's inbox state (the next `S` id, anything pending on the
desk); the liaison part's every entry's `Last checked` current and the ledger committed.
