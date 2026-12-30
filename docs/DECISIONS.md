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

## D3 — This repository's issues go to correspondence; the lead reads them only in its absence (2026-12-21)

The person, to the kit's seat-builder on 2026-12-21: "correspondence/liaison is default and lead is acting in
absence. Adjust vcf and creator." The `issues` watcher (`watch-issues.py --origin`) moved from `[seat.lead]` to
`[seat.correspondence]` (a36bdb0): correspondence answers each issue on the forge, reproduces it, fixes what its
triage part covers and files the rest as an RM item for the lead. Amends D2, which gave the watcher to the lead.

Why: an issue is a report from outside the repository, the same kind of work as the consumer inbox correspondence
already holds (D1); the lead builds what comes out of it.

Rejected: the lead keeping the watcher as D2 left it, every issue waking the seat that builds.

## D4 — Liftover goes into a `conversions` extra, starting from pyliftover (2026-12-23)

The person, to the pm seat on 2026-12-23: "For liftover, I believe we need to add a "conversions" extra and build
liftover there, at least based on pyliftover as a start. The -just family already holds seqrepo in extensions (consult
with the compiler's pm), so that can be used as the reference source"; then, unprompted: "yes, the liftover amends
previous decisions, likely".

Amends RM6, which built liftover on our own chain reader in the core with no extra, and desk #160's default, which kept
an unused `[liftover]` extra naming pyliftover.

What it costs, said once: pyliftover lifts positions only. Two of the charter's invariants bind the new part as they
bind the old: REF is read from the target's sequence (10), and a position with several targets is not quietly given one
of them (8). So the extra adds both checks around pyliftover. The reference is read locally: the compiler's seqrepo is a REST
proxy, and a lookup there would send positions of a person's genome off the machine (docs/TRUST.md).

Rejected: keeping the shipped liftover in the core as the only one, which the pm seat had recommended.

Not decided here: when the shipped `liftover` and `lift_positions` leave the core. The pm's plan keeps them until the
extra gives the same answers on the same tests.

## D5 — Whom just-vcf serves first (2026-12-23)

The person, to the pm seat on 2026-12-23, asked who comes first when needs clash, with the three groups numbered: "Prioritize
as 1-3-2". So: the sibling projects (just-prs, just-dna-lite) first; developers building genomics tools second; people
with their own genome files third.

Why: not stated. The question gave each group's drawback; the one accepted here is that an outsider's need waits when it
clashes with the siblings', and a refused consumer file waits longest.

Rejected: the consumer first, and the pm's own unranked version of the sibling-first option, which left the other two level.

## D6 — 0.2.0 is cut now, from what is finished (2026-12-23)

The person, on desk #961, asked whether 0.2.0 is cut now or folded into 0.3.0: "1", the option "Cut 0.2.0 now, from what is
finished". The lead sets the version, writes the change notes and tags it; the built pieces of 0.3.0 waiting on branches are
merged after. The upload to PyPI stays the person's.

Why: not stated. The question recommended it because just-prs waits for two of its functions (`load_rows`,
`lift_positions`) and the siblings come first (D5). The cost it named: the siblings upgrade twice in a short time, and the
new names are public from now on.

Rejected: skipping 0.2.0 and releasing everything as one version when the 0.3.0 work is done.

## D7 — No promise of a stable interface before VRS 2.1 and the new liftover are in (2026-12-24)

The person, to the pm seat on 2026-12-24, of desk #962 and its default: "default sounds about right". So 1.0 comes only
once both known changes have landed: VRS 2.1's identifiers (RM316), and the `conversions` liftover replacing the shipped one
(D4, RM336). Until then versions start with 0, and each breaking change is named in the change notes.

Why: not stated. The question recommended it because the siblings (D5) can live with announced changes, and a promise broken
within months is worth less than a later one. The cost it named: the date hangs on another project's release, and outside
developers wait longer or choose something else.

Rejected: 1.0 right after 0.3.0. If VRS 2.1 has shipped nothing by 2027-01-15, the pm asks again with what is known then.

## D8 — Our own liftover stays in the core; pyliftover is for comparison only (2026-12-24)

The person, to the pm seat on 2026-12-24, first asking "I kinda missed the moment when we got our own liftover in core. Is it
better than pyliftover? Maybe keep the pyliftover extra as a comparison only item (bench)?", then: "keep our own, in core.
It's actually good for adoption. Extra code moves to dev group or bench group if you see fit separating dev and bench. And
look up picard/bcftools alt swaps/recovery. If we carefully bring bcftools logic over we will be better."

So `liftover` and `lift_positions` stay in the core and RM349, their removal, is dropped. The `conversions` extra and
`just_vcf.conversions`, never released, leave the package: their code goes beside the tests as the second opinion on our positions, and
pyliftover goes to the `dev` group. One group, not a `bench` beside it (the pm's choice, left to it): the agreement tests run
in the ordinary suite, so they need pyliftover wherever the suite runs. A separate group waits for a tool only a timing run needs.

Amends D4, which moved liftover into the extra, and D7's second condition: 1.0 no longer waits on a new liftover, only on VRS 2.1
(RM316). D7's reason, that no known break comes after the promise, still holds. The pm had not told the person plainly, when D4 was made, that a working liftover
had shipped in 0.1.0. Desk #994, the extra's speed, falls with it.

What it costs: the chain lookup and everything after it stay ours to maintain.

Rejected: D4's plan as built, about 50 times slower at placing rows for the same answers; and both side by side for users.

The survey of Picard's and bcftools' swap handling is the pm's; what is worth bringing over is proposed from it, with provenance.

## D9 — A lift turns a reference call into a variant where the assemblies differ, marked as derived (2026-12-24)

The person, to the pm seat on 2026-12-24, asked whether just-vcf should go beyond bcftools and recover variants from gVCF
reference blocks, with "Yes, marked as derived" as the pm's pick: "Yes".

So where a `ref` block, or a single `0/0` row with no ALT, covers a base the target assembly has otherwise, `liftover` writes a
row there: REF from the target (charter 10), ALT the source's base, the genotype the reference call implies. A row from a block is marked as
derived from it. A `no_call` block, and absence without a block, still give nothing.

Why: the lift lost true variants. On public GIAB HG002, chr21 and chr22, GRCh37 to GRCh38, 342 such sites are confident in both
benchmarks, and all 342 are variants in the GRCh38 one.

Amends RM335's choice, shipped in 0.2.1, to leave such a base behind because a row there "states a call no caller wrote".

The cost, named in the question: the output holds rows no caller wrote, and a tool that ignores the mark takes them for calls.

Rejected: leaving them behind, where every row traces to a caller's own row.

## D10 — Imputation is in just-vcf's scope, as an optional extra whose output carries a confidence to filter by (2026-12-24)

The person, to the pm seat on 2026-12-24: "I plan to have imputation extra for just vcf lib. Decision on imputation is amended to
core scope. Imputation output of this extra must have some phred-like confidence, so the produced output can be filtered by
confidence levels, i.e. by Bayesian inference or other stat methods".

So just-vcf will impute genotypes itself, through an extra a user installs, and not only write a chip out and read a server's
file back. Every imputed genotype carries a confidence on a PHRED-like scale, made by a statistical method, so a caller can keep only what
passes a level they choose. The engine, the reference panel and how the confidence is checked are not decided here.

Read by the pm, not said by the person: an imputed facet stays a facet of its own, marked `imputed` and linked to the one it was made
from, beside it and never merged into it (charter 5 and 6); and "extra" means the core still installs and runs without it.

Why: not stated.

Amends the default desk #180 ended on (2026-12-03, recorded under RM287 in `docs/ROADMAP_HISTORY.md`): imputation
downstream, in the app's engine or a package of its own. Three texts say the old thing and change with it: the charter's "Aligners, callers, phasers
and imputation servers make the facets, and just-vcf reads what they produced", which is the person's to edit; `CLAUDE.md`'s
"never described as ... imputing genotypes"; and the README's "does not impute genotypes", which stays true until the extra ships.

Rejected: that default, where just-vcf only prepares the input and reads the result.

## D11 — An ancestry estimate says when a person fits none of a panel's groups (2026-12-24)

The person, to the pm seat on 2026-12-24, on "Borrow one idea from GenoPred: say when a person fits none of the panel's
groups": "I accept, add to roadmap as proposed and build".

So `docs/proposals/PROPOSAL_ANCESTRY_NO_GROUP.md` is built as it stands (RM363): the estimate gains the distance to the panel's people and a
flag from it (within the panel's range, outside it, unknown), the group still named, and the consensus does not count a far placement
as full evidence. Written from the idea and our own measurements, with no GenoPred code (GPL-3.0).

Why: today a group is always named. Of 40 Middle Eastern people simulated on `1000g`, which has no such group, 16 got another group with a
vote of 0.95 or more.

Rejected: GenoPred's own two rules, which did worse in the same trial, and its classifier, no better than ours by a useful margin.

## D12 — GLIMPSE2 may be a dependency, Beagle only a program the user installs; phasing is what the extra is wanted for first (2026-12-24)

The person, to the pm seat on 2026-12-24, asked whether both engines may go into `docs/TRUST.md` for a trial on public data: "I'm
specifically interested in predictive phasing for NGP. Yes add both to registry. We can add glimpse to deps, beagle with its license can be a
binary dep only".

So the imputation extra (D10) may depend on GLIMPSE2 (MIT). Beagle 5.5 (GPL-3.0 or later) is only ever a separate program, found on the user's machine and
run as a subprocess. Both have rows in the trust register, for public data. The first use the extra is measured for is phasing: saying which
alleles of one person sit on the same chromosome copy, from a panel of phased people, with a confidence like the genotypes'.

Read by the pm: "predictive phasing" as phasing predicted from a population panel, as against phase read off the sequencing reads.

Known when written: GLIMPSE2 has no Python package (PyPI's `pyglimpse` is an unrelated tool for printing data frames), so a dependency on it means packaging
its binaries ourselves; publishing that package is the person's step.

## D13 — A lift may also recover a variant from a plain VCF's silence, off by default (2026-12-24)

Anton Kulaga, relayed by the person on 2026-12-24: the lift loses sites where the base is the reference on one assembly and not on the other, and in a
file that is not a gVCF they are simply lost. The person, asked whether to add an off-by-default option for it: "Yes, add."

So where a whole-genome VCF without reference blocks writes nothing at a base the two assemblies differ at, `liftover` may, when the caller asks for it, write
the row D9 writes from a block. The row says it was inferred from silence, not from a block or a call, is graded weaker, and can be filtered out.
Off, nothing is written, and the lift says how many such sites it passed over. Never for an array, an exome, a panel, a file filtered to one kind of
variant, or one whose silence is unknown.

Why: these are real variants on the target assembly, and most people's file is a plain VCF.

Amends D9, which gave nothing for absence without a block.

The cost, named in the question: silence may also mean the place was never read, so some recovered variants will be false; off, plain-VCF users still lose them.

Rejected: leaving plain VCFs out, and recovering by default.

## D14 — The charter allows imputation and phasing now, not when the extra ships (2026-12-25)

The person, on the desk (#1006), asked whether to change the draft charter now or when the extra is ready, answered: "1", now. The sentence they
were shown replaces "Aligners, callers, phasers and imputation servers make the facets, and just-vcf reads what they produced.":

> Aligners and callers make the facets, and just-vcf reads what they produced, as it reads the output of other phasers and imputation servers. As an
> optional extra it can also phase or impute with a reference panel. That result is its own facet, marked as such, and each genotype or join carries a
> confidence.

Why: D10 and D12 brought both into scope while the charter still said the opposite, and the charter wins over every other document, so whoever builds
or reviews the extra would read a rule against it.

Completes D10, which left this sentence to the person. The lead makes the edit in `docs/CHARTER_DRAFT.md`; the pm seat proposes charter edits and
makes none.

The cost, named in the question: the charter promises something not built yet, and is taken back if the extra is dropped.

Rejected: changing it only when the extra is ready to release.

## D15 — The ancestry fix goes out now as 0.2.2, alone (2026-12-25)

The person, in the pm's chat, asked whether the ancestry fix is released now as 0.2.2 or waits for 0.3.0 (desk #1005): "now".

0.2.2 is 0.2.1 plus RM346 (c180c30, beba4cb) and nothing else from `main`. The lead cuts it and runs the full suite on both polars majors; the upload
to PyPI is the person's.

Why: 0.2.1 fills the panel sites a file did not read with the panel's mean, so a file that misses many can be given the wrong population with nothing
saying so; just-prs uses that function, and its pin takes a 0.2.2 but not 0.3.0.

The cost, named in the question: the lead's time off 0.3.0, one more upload for the person, and ancestry results that change once now, apart from
0.3.0's changes.

Rejected: letting the fix wait for 0.3.0, which has no date.

## D16 — The pm seat uploads 0.2.2 to PyPI with the person's token (2026-12-25)

The person, in the pm's chat, of the 0.2.2 upload: "I shall be sleeping by the time. token is in .env as PYPI_TOKEN. Use it to publish."

So the pm seat uploads 0.2.2 once the lead has tagged it and both polars majors pass, with the token read by the command and never shown.

Read by the pm as this one release: a later one is the person's again, as before.

Amends D15, which left the upload to the person.

Rejected: holding 0.2.2 until the person is awake.

## D17 — A lifted single `0/0` record no longer becomes a variant; reference blocks still do (2026-12-25)

Amends D9. The person, asked whether to keep the path that turns a single `0/0` record lifted over a differing base into a
derived variant, after RM355 measured it on HG002 against GIAB: "drop it".

Why: for reference blocks the path is right where it can be checked (341 of 341 confident sites agree with GIAB's
benchmark), but for single `0/0` records it is mostly wrong: of 31 such rows GIAB could judge 12, and 1 agreed (1 of 5 PASS,
0 of 7 filtered). The caller's own `0/0` was usually the error. Rejected: keeping it as D9 had it (false variants in a
release), and keeping PASS rows only (1 of 5 is no better).

So: a lifted single `0/0` record over a base the target writes differently is not written as a variant; it is counted under
its own reason and the lift says so. Reference blocks keep D9's behaviour. Ships before 0.3.0.

## D18 — just-vcf runs seats: triage, liaison and a lead from the start (2026-10-18)

Backfilled on 2026-12-27 from the kit's seat-builder, which recorded the call in its own week (its B37 backfill). The
person, onboarding the repository in the seat-builder's session: "I'm planning to onboard just-vcf. For starters I need
triage and liaison seats plus maybe lead", then, asked whether the lead came now: "Yes, lead (Recommended)".

Why: the build needed a seat holding the roadmap and the design from the first day, beside the inbox and the upstream
ledgers. Rejected: two seats now and the lead later. Triage and liaison have since become one correspondence seat (D1).

## D19 — just-vcf gets a tooling seat of its own (2026-10-18)

Backfilled on 2026-12-27, as D18. The person, in the same session: "does the just-vcf need tooling? I'm thinking adding it
to see downstream-kit tooling seats interaction", then "yes, of course, do it, give me bootstrap".

Why: to watch how a downstream repository's tooling seat works with the kit's. Rejected: running the kit's tools with no
tooling seat here. Amended by D2: the tooling seat retired on 2026-12-16 and the lead holds the machinery.

## D20 — The fix for loads that freeze ships with 0.3.0, not as a 0.2.3 (2026-12-27)

The person, in the pm's chat, of desk #1010: "in 3.0" (read as 0.3.0). RM373's fix (f216d6f) is on `main` already; no 0.2.3 is cut for it.

The cost, named in the question: until 0.3.0, a load on polars 1.x with 1 or 2 threads can wait forever in 0.2.1 and 0.2.2;
`POLARS_MAX_THREADS=4` avoids it.

Rejected: 0.2.3 with that fix alone, which the pm had recommended.

## D21 — just-vcf 0.3.0 holds everything just-dna-lite's ancestry does, and lite retires its copy (2026-12-27)

The person, in the pm's chat: "we build complete superset of what -lite has for ancestry in 3.0", "we land it in 0.3.0", "we delegate the
models/declarative part to upstream (optional, discuss what and how)", "-lite then retires their duplicate".

So the ancestry methods live here, once. The scope is `docs/proposals/PROPOSAL_ANCESTRY_SUPERSET.md`.

Why: the same kind of panel and the same reading of a genome are kept in two places (just-dna-compiler's D42, the same day: "Same duplication
problem, haveing same panels logic in two places is excessive").

The cost: 0.3.0 had two open items left before this; what is on `main` now waits for the ancestry work too, D20's fix included.

Not decided here: how the code comes over (just-dna-lite is AGPL-3.0, just-vcf MIT), and what exactly goes upstream; both are in the proposal.
just-dna-lite's retirement is that repository's to schedule.

Rejected: leaving the methods in just-dna-lite and sharing only the panels.

## D22 — just-dna-lite's ancestry code is ported here under MIT, not rewritten (2026-12-27)

The person, in the pm's chat, asked whether to seek Anton Kulaga's licence or to reimplement (D21's open point): "Lite is dual-licensed. I'm the
co-author. I have Anton's approval, no need for clean rewrite."

So just-dna-lite's code may be copied into just-vcf under MIT, its ancestry package and today's `annotation/restoration.py` included, each port
with its row in `docs/PROVENANCE.md`. This amends the 2026-09-28 rule in `CLAUDE.md` section 3, which allowed only what the person wrote.

The ground is the person's word. just-dna-lite's `LICENSE` file at bdbfbfd2 is the AGPL-3.0 text.

It covers code. The derived panel files rest on the terms of their sources (gnomAD, the PGS Catalog), which are not reviewed.

Rejected: a rewrite from the published methods, slower and with differences in the numbers to explain.

## D23 — An ancestry answer that falls back to a broader group waits until after phasing (2026-12-28)

The person, in the pm's chat, asked whether an estimate should name the finest group that passes a cut (a population, else a region, else a
continent) in 0.3.0 or later: "2. After phasing as you said yourself".

So 0.3.0 names a group at the level the caller asks for, as today, and matches just-dna-lite (D21). The fallback is taken up with the
fine-structure work on shared DNA segments, which needs phased genomes: `docs/RESEARCH.md`.

The cost, named in the question: until then a close call still gets one fine label with a low probability.

Rejected: the fallback inside RM396, which needs a middle level of groups that someone has to define, and that is debatable.

## D24 — How an ancestry group is named, kept even where it differs from just-dna-lite (2026-12-28)

The person, in the pm's chat, of the pm's "keep the vote to name the group, a distance cut to say "fits none", and the likelihood for close
neighbours like Europeans": "that stays though. Even if it means different from lite, it's proper".

So in 0.3.0:
- the distance-weighted vote of the nearest reference people names the group;
- a distance cut says when a genome fits none of the panel's groups;
- the likelihood from allele frequencies tells close groups apart, Europeans first.

Matching just-dna-lite's published answers checks that a port is right; it is not the goal. Where this rule gives another answer, ours stands and
the difference is written down. Amends the "done when" of D21's proposal. D23 stands: no fallback to a broader group yet.

Why: on lite's held-out people the vote and a Gaussian on group centres were equally accurate (0.868 and 0.866 on 30 axes), and the vote's
probabilities were nearer the truth (calibration error 0.024 against 0.095).

Rejected: reproducing just-dna-lite exactly where its way is the weaker one.

## D25 — Missing array sites may be filled from population frequencies, weighted by the person's ancestry (2026-12-30)

The person, in the pm's chat: "For non-wgs maybe we add population-avg maf fill/restoration?", then, of the pm's options, "yes, arrays + (1)".

- For arrays only: not for exomes, nor for files that list only variants.
- The average is the person's own ancestry mix, each group's frequency weighted by its proportion.
- It is an expected dose with the chance of each genotype, marked as such, never a restored genotype.

The cost, named in the question: a wrong ancestry answer skews every filled site, and with an unknown ancestry it refuses.

Rejected: one group the caller names as the only way (wrong for mixed people); a world average (fits everyone poorly).

## D26 — An exome is told by its share of calls near exons; the spread of its calls confirms (2026-12-30)

The person, in the pm's chat, proposed counting calls in exons and introns, "with respective changes in restoration", and then: "Test both
detectors on them and either choose authority + confirmational vote (for a more falsy detector), or opt-in for both detectors to be in agreement for
confident detection if both work reliably".

Tested on 17 public exomes, 11 genome-wide files, 2 arrays and cuts of them: the exon share was right on every one of those whole files, while the existing
spread rule called thinned genomes exomes, 4 times of 4. So the exon share is the authority and the spread the confirming vote. The person's 95 to 99 % is
not the cut: no exome has more than 54 % of its calls in exons. Figures and rule: `docs/proposals/PROPOSAL_EXOME_AND_ARRAY_FILL.md`.

Rejected: requiring both to agree, which would lose exomes cut to their indels or to one chromosome.
