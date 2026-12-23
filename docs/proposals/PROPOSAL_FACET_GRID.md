# Proposal: one genome, many callsets, on one reference

From the pm seat to the lead, 2026-12-23. **State: proposed**; nothing here is on the roadmap until the lead files it.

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
| Compare N cells at once | **no**: `concordance` takes two, so 39 cells are 741 runs, and no result says which cells agree at a site |
| Know which cells share reads | **no**: `consensus` refuses facets made from one ancestor facet, but two callers on one alignment look independent to it |

## Proposed scope

**0.2.0 is what `main` holds**, once merge audit 21 is through and its findings are fixed: `load_rows`,
`lift_positions`, `keep_fields` written back, schema 0.0.27. The grid does not hold it up: just-prs asked for the first
two and pins `<0.2`.

**0.3.0 is the grid**, in this order:

1. **Provenance the caller states.** `load` takes the library (the read set), the aligner and the alignment route, each
   recorded as stated by the caller and never mixed with what a header says; a header that contradicts it is warned
   about, neither one chosen. Without this no result below can be labelled. Schema change, additive.
   A lift of the reads before calling is part of the route, not a `liftover_to` link: that relation is a lift of the calls.
2. **Strelka2 named**, with its version, and its gVCF blocks and per-sample filters checked on a real header.
3. **An N-way comparison**, on one reference: one row per allele and facet, with the state there (carries it, called
   reference, called something else, no-call, filtered, not looked at), its genotype and confidence. A summary counts
   the patterns of agreement by library, route and caller. No winner is picked (charter 8), and no state is folded into
   a boolean (charter 7). It has to agree with `concordance` on every pair, which is its test.
4. **Shared reads known to `consensus`.** Facets of one stated library are not independent evidence. Until a model for
   that exists, `consensus` warns and names them.

**Left for later:** kept fields in the store; a "golden" callset (it is `consensus`'s work and needs item 4 and an atlas
that has measured these callers); structural variants.

**Trials before item 3 is designed**, on public data only: the time, memory and disk of about ten whole-genome gVCFs of
one person, and whether the reference those callers used matches the store contig by contig (the no-alt GRCh38 analysis
set masks part of chrY, which other GRCh38 files do not).

## Liftover, and the reference it reads

Comparing on one reference needs no lift. The native T2T-CHM13 and GRCh37 cells do.

The person, 2026-12-23: "For liftover, i believe we need to add \"conversions\" extra and build liftover there, at least
based on pyliftover as a start", with seqrepo as the reference source; then: "the liftover ammends previous decisions,
likelly".

What is already there: `liftover` (whole facets, with REF read again on the target, swaps, indels, blocks, SVs) and
`lift_positions` (bare positions) are in the core and add no dependency. `lift_positions` was compared with pyliftover on 192,000
random positions through each of three chains with no difference (RM318). The `[liftover]` extra still names pyliftover,
which no code imports.

| Option | For | Against |
|---|---|---|
| A. Keep the shipped liftover in the core (**recommended**) | works today; a lifted row's REF is checked | the core carries about 2,000 lines of lift code that some users never call |
| B. Move the shipped code behind a `conversions` extra | the core's surface is smaller | the extra would install nothing, since the code needs no package; callers of the public names break |
| C. Rebuild on pyliftover in `conversions` | a small, known library | positions only, one Python call each; it takes the first hit where a position has several targets; alleles, blocks and SVs would have to be redone around it |

**Reference source.** REF is read from a local gtars refget store, addressed by the sequence's own digest. A seqrepo
served over REST must not be used for a person's variants: each lookup sends a position to someone else's server
(docs/TRUST.md). A local seqrepo would be safe, as a second source beside the store. just-dna-compiler/pm has been asked
what theirs is; from their tree it is the REST proxy with an optional local FASTA.

## Charter check

Facets accumulate (5), provenance is part of every row (6), evidence stays graded (7), disagreement is data (8), unknown is
a value (9). Nothing here calls a variant. No conflict found.

## Open

- The person: option A, B or C for liftover.
- The lead: whether item 1 is new `facets` columns or a struct; the N-way frame's shape and how it is spilled.
