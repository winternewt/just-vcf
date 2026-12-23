# Proposal: one genome, many callsets, on one reference

From the pm seat to the lead, 2026-12-23. **State: filed** the same day as RM320 to RM324 (6876e48), with the lead's changes
there; the roadmap is what holds. Liftover waits on the person.

The person, 2026-12-23: "see plan for library to be able to hold such set of facets at least and do
concordance/discordance on the same reference". The set they mean is one person's genome as a grid: several sequencing
libraries, each aligned by several routes (a linear aligner, reads aligned to T2T-CHM13 and lifted back, a pangenome
graph projected onto GRCh38), each called by several small-variant callers. Dozens of cells, each a VCF and a gVCF,
all under one sample name, none stating its library or its route. SNVs and indels only.

## What the library does today

Read in the code at 13e60d0, and tried on five synthetic one-sample VCFs (three contigs, a few rows; not a real file).

| Need | Today |
|---|---|
| Load each cell, VCF or gVCF, under one subject | yes: `load(subject=...)`, `Person`, `Store` |
| Compare two cells on one reference, REF read once each | yes: `concordance`, by VRS id, then position |
| Tell "called reference" from "not looked at" | yes, from a gVCF's blocks (`concordance`'s `absence`, `reference_support`) |
| Keep caller-specific fields | in memory and in VCF export (`keep_fields`); **the store refuses them** |
| Tell the cells apart | **no**: two DeepVariant cells differed only in `source_sha256` and `source_path`; `aligner` is null and `load` takes no statement of library or route |
| Name every caller | **no**: a header with `##source=strelka` gave `caller` null. DeepVariant, Clair3 and GATK HaplotypeCaller were named |
| Compare N cells at once | **partly**: `concordance` takes two (39 cells are 741 runs). `consensus` already reads every facet at every stated allele (`stated`, `site`, `ref_block`, `absence`, or silent with its reason) but returns only counts (`supported`, `contradicted`, `silent`), never which facet said what |
| Know which cells share reads | **no**: `consensus` refuses facets made from one ancestor facet, but two callers on one alignment look independent to it |

## Proposed scope

**0.2.0 is what `main` holds**, once merge audit 21 is through and its findings are fixed: `load_rows`,
`lift_positions`, `keep_fields` written back, schema 0.0.27. The grid does not hold it up: just-prs asked for the first
two and pins `<0.2`.

**0.3.0 is the grid**, in this order:

1. **Provenance the caller states.** `load` takes the library (the read set), the aligner and the alignment route, each
   recorded as stated by the caller and never mixed with what a header says; a header that contradicts it is warned
   about, neither one chosen. Without this no result below can be labelled. Schema change, additive.
   This reopens desk #209 (should a callset record the alignment it was called from), which ended on its default, no
   change, on 2026-12-05: pairing by build was enough while one build meant one alignment. Here one build has three.
   A lift of the reads before calling is part of the route, not a `liftover_to` link: that relation is a lift of the calls.
2. **Strelka2 named**, with its version, and its gVCF blocks and per-sample filters checked on a real header.
3. **An N-way comparison**, on one reference: `consensus`'s own per-facet reading, given out as rows. One row per allele and
   facet, with the state there (carries it, called reference, called something else, no-call, filtered, not looked at),
   its genotype and confidence. A summary counts the patterns of agreement by library, route and caller. No winner is
   picked (charter 8), and no state is folded into a boolean (charter 7). This amends RM280, which rejected per-facet
   rows as a second copy of the parents' calls: here they are the answer asked for, computed on demand and not stored.
   One difference to settle: `consensus` meets indels by spelling, `concordance` by VRS id, and callers spell indels
   differently, so this meets them by VRS id. Its test is agreement with `concordance` on every pair.
4. **Shared reads known to `consensus`.** Facets of one stated library are not independent evidence. Until a model for
   that exists, `consensus` warns and names them.

**Sizes**, a builder's time with tests on both polars majors, estimated from RM314 (an added column with its migration,
2 hours from brief to merge on 2026-12-12): item 1, 2 to 3 hours; item 2, 1 hour once a real header is read (the one tried
here was made up); item 3, a day; item 4, 1 hour. A merge audit comes on top.

**Left for later:** kept fields in the store; a "golden" callset (it is `consensus`'s work and needs item 4 and an atlas
that has measured these callers); structural variants.

**Trials before item 3 is designed**, on public data only: the time, memory and disk of about ten whole-genome gVCFs of
one person, and how the reference those callers used differs from the store's. Counted on 2026-12-23 from refbook's
catalogue (abdenlab/refbook v0.2.0, CC-BY-4.0): against the no-alt GRCh38 analysis set, 18 of the 25 primary contigs of
Ensembl's primary assembly, the kind of file the store is built from, have another sequence. Two causes: 99 IUPAC codes on 15
contigs, which Ensembl, GENCODE and UCSC write as `N`; and hard masks in the analysis sets, 14,245,431 bases on chromosomes
5, 14, 19, 21, 22 and Y. hs38DH has the same primary sequences as the no-alt set. So every cell has to be read against one
collection, since `concordance` refuses two whose primary contigs differ; and in a masked region a caller could see nothing,
so its silence there is "not looked at", never reference. Whether our reading of absence gets that right is the first trial.

## Liftover, and the reference it reads

Comparing on one reference needs no lift. The native T2T-CHM13 and GRCh37 cells do.

The person, 2026-12-23: "For liftover, I believe we need to add a \"conversions\" extra and build liftover there, at least
based on pyliftover as a start", with seqrepo as the reference source; then: "the liftover amends previous decisions,
likely". The decisions it would amend are RM6's (our own chain reader, in the core, no extra) and desk #160's (the unused
`[liftover]` extra stays).

What is already there: `liftover` (whole facets, with REF read again on the target, swaps, indels, blocks, SVs) and
`lift_positions` (bare positions) are in the core and add no dependency. `lift_positions` was compared with pyliftover on 192,000
random positions through each of three chains with no difference (RM318). The `[liftover]` extra still names pyliftover,
which no code imports.

| Option | For | Against |
|---|---|---|
| A. Keep the shipped liftover in the core (**recommended**) | works today; a lifted row's REF is checked | the core carries about 2,000 lines of lift code that some users never call |
| B. Move the shipped code behind a `conversions` extra | the core's surface is smaller | the extra would install nothing, since the code needs no package; the public names move, `lift_positions` among them, which just-prs was told comes in the next minor |
| C. Rebuild on pyliftover in `conversions` | a small, known library | **conflicts with the charter** if it lifts calls by position alone: REF would not come from the target's sequence (10), and a position with several targets would silently get the first (8). Redoing both around pyliftover is what `liftover` already is |

**Decided (D4, 2026-12-23): the `conversions` extra, starting from pyliftover.** The table stays as the record of what was
weighed; the recommendation in it was not taken. The work, for the lead to file and size:

1. A `conversions` extra naming pyliftover, its import guarded; it replaces the unused `[liftover]` extra.
2. Positions come from pyliftover. A position with several targets, or none, stays behind with its reason, never one picked.
3. REF is read on the target from the local store, a swap re-indexes the genotype, and a lifted row whose REF fits no allele
   stays behind. A local seqrepo can be a second source later.
4. Its test is agreement with the shipped `liftover` and `lift_positions`, row by row and reason by reason, on public data.
   The shipped ones stay in the core until it passes; `lift_positions`, promised to just-prs, keeps its name meanwhile.

**Reference source.** REF is read from a local gtars refget store, addressed by the sequence's own digest. A seqrepo
served over REST must not be used for a person's variants: each lookup sends a position read from the genome to someone
else's server, the one threat docs/TRUST.md models. just-dna-compiler/pm confirmed on 2026-12-23 that theirs is that REST
proxy, with an optional local FASTA read by refget digest. A local seqrepo would be safe, as a second source.

## Charter check

Facets accumulate (5), provenance is part of every row (6), evidence stays graded (7), disagreement is data (8), unknown is
a value (9). Nothing here calls a variant. The four items conflict with nothing; liftover's option C does, as said there.

## Open

- The person: nothing; liftover is D4.
- The lead: whether item 1 is new `facets` columns or a struct; the N-way frame's shape and how it is spilled.
