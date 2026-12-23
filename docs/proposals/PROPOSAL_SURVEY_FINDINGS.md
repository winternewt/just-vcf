# Proposal: what the 2026-12-23 surveys found in just-vcf

By just-vcf/pm, 2026-12-23, for the lead to file, order or decline. Five outside projects were surveyed a second time, each by
its own contractor. The surveys stay in the private overlay (branch `pm/surveys`); only what they say about our code is here.
**Checked** means the pm reproduced it or read the line; **survey** means the contractor ran it and the pm did not.

## 1. Before the N-way reading ships (RM323)

1. **A deletion is read against another facet's block at its first base only.** Checked, on made-up gVCFs: facet A calls
   `ACGTA>A`; facet B has a `ref` block over the first two bases and `./.`, or nothing, over the rest. `consensus` counts B as
   contradicting the deletion, and `concordance` labels B's silence `ref_block`, which the atlas counts as compared (survey).
   `query` reads the whole span and answers unknown. docs/SCHEMA.md ("One-sided alleles") says "over the position", and its
   reason (a caller that called the base looked for an insertion there) does not cover a deletion's later bases.
   *Proposed:* for a deletion or an MNV, a no-call or uncovered base anywhere in the REF span withholds `ref_block`; insertions
   stay as they are. *Cost:* it changes a written rule and values in both results, and an atlas counted before it is out of
   date. How often it happens on one person's real files is not measured; RM322's gVCFs can say.
2. **`consensus` compares collection digests, not contigs.** Checked at `consensus.py:666`. Two GRCh38 editions with the same
   primary chromosomes are refused, where `concordance` compares contig by contig. *Proposed:* the same contig check in both.
3. **The N-way rows exist already.** `consensus` builds one row per allele and facet internally, in seven states (survey).
   RM323 can publish those rather than compute them again, each `ref_block` row with its grade: in the slice tried, 18 % of
   the reference answers rated a heterozygote as likely as hom-ref.

## 2. Editions of GRCh38 (RM322, RM326)

1. **Ensembl's GRCh38 is two editions.** Chromosome Y of release 109 is hard-masked over both PARs, that of 116 is not
   (survey, by md5); file sizes put the change at release 110. A store built from 100 to 109 reads `N` there. *Proposed:* record the
   store's release, and read a grid against an unmasked edition: Ensembl 110 or later, GENCODE or UCSC hg38.
2. **A plain whole-genome VCF called on a masked reference reads as `reference` inside the mask** (survey, made-up files). It
   should read unknown. *Proposed:* once a facet's reference is known to be masked, its 49 masked spans are `no_call`. The
   spans come from NCBI's own file. Needs item 3.
3. **A header's `assembly=` tag is dropped.** GIAB's HG002 header names the no-alt analysis set there, and `reference` came back null
   (survey). *Proposed:* fill `reference` from it where `##reference` is absent.
4. **RM326's hint has a limit.** "Read both against one collection" is refused for a file whose header states md5s of another
   edition (survey). No such file among the grid's callers is known yet; nothing to build until one is.

## 3. Consumer tables (beside RM325)

Faults, each small; they do not wait for RM325's new layouts:

1. **A call on chromosome `0` is kept, with no warning,** by the rsid-table loader; `loaders/table.py` drops and counts it. Checked.
2. **Ids joined with `;` stay one string,** `["rs3;rs9"]`, so a lookup by either id misses the row. The SelfDecode format's own
   note says it joins them so. Checked, on a 23andMe-shaped file.
3. **A Final Report with one plus-strand allele per column is refused,** and the message says the alleles would have to come from the
   manifest, though they are in the file (survey).

For RM325 itself (survey, tried on another project's invented samples): one new format spec for an uncommented column row reads seven of
those layouts with no loader code; one changed condition in `_single_site`, with specs, reads the one-allele-per-column
ones; build hints on `rsid_table` read WeGene's and ADNTRO's stated build.

## 4. The error atlas (RM327)

1. **Clustered errors.** In a simulation, a Wilson interval at an effective size taken from our own `weighted_block_jackknife`
   covered 93 to 96 % at 1,000 expected errors, clustered or not, where today's covered 25 to 50 % when clustered. At about 30
   clustered errors or fewer nothing reached 95 %, so such a cell needs a mark (survey). RM327's step 1 decides whether real pairs cluster.
2. **`scripts/method_atlas.py:99` reuses a pair's counts by its place in the plan.** Checked in the code. *Proposed:* keep both
   facet ids and a digest of the regions beside the counts, and count again when they differ.
3. **Region sets pool by name.** Two different sets with one name pooled without a word (survey). *Proposed:* a digest of the
   set, and a version of the counting rules, in the key.
4. **`carried_pass` leaves out a variant the caller missed at a filtered `0/0` row** (survey). It follows the documented rule, but
   the rate then reads lower than the caller's full miss rate. *Proposed:* a count of such alleles.

## 5. Liftover states a wrong genotype for some indels (shipped in 0.1.0; RM328)

1. **An indel beside an assembly length difference lifts unchanged where it must swap.** Checked, on made-up assemblies: the
   source has `TTTT`, the target `TTTTT`, and the person is `G>GT`, `1/1`, five Ts on both copies. The lift returns `G>GT`, `1/1`, no
   reason given: six Ts. `0/1` goes wrong the same way, wherever in the run the chain puts its gap. An indel written
   compactly has its REF inside one chain block, so the "every place it could equally sit" test never runs on it;
   docs/SCHEMA.md records that as a decision ("Not changed: ...").
   *Size* (survey, public GIAB HG002 v4.2.1, chr21 and chr22, UCSC hg19ToHg38): of 16,402 records with an indel, 378 have
   such a gap in their repeat. 203 lifted, none swapped, 175 stayed behind. Of the 198 lifted ones inside GIAB's confident regions, none is in
   its GRCh38 benchmark; of the other lifted indels 14,555 of 14,561 are.
   *Proposed, first:* before the one-block path takes an indel, find every place it can sit against the source reference, and give
   `gap_in_change` when a chain gap touches that range. Wrong rows become withheld ones. *Cost:* a source read per indel, a new
   `LIFT_VERSION`, and that SCHEMA decision reversed.
   *Proposed, second:* lift them, by comparing the whole window's sequence with the target's: equal to REF keeps, equal to an ALT
   swaps, equal to none needs the target's REF added as an allele. The survey puts the 378 at 351 swaps, 27 additions and none kept.
2. **A lifted reference block says "reference" where the assemblies differ.** Checked: a `ref` block over a base that is `A` on the
   source and `C` on the target lifts whole. A hom-ref row there lifts to `C>A`, `1/1` (survey, on another base), so rows and blocks
   disagree. *Size* (survey): 2,670 differing bases in 68.8 million aligned on the same two chromosomes. *Proposed:* cut the block at each such base
   and count it. What to write there, nothing or the row a hom-ref call would give, is a choice for the design; the second
   makes rows and blocks agree, but writes a row no caller wrote.
3. **RM328's test needs its own truth.** Agreement with the shipped `liftover` passes with both faults on both sides. Add the case
   above, and GIAB's GRCh38 benchmark as the outside check.

## Order

Section 5's first item comes first: it is a wrong answer in a published function. Section 1's first two items go before RM323, since RM323 would publish both. Section 3's faults are quick. The rest follows its
RM item. By D5 none of it goes ahead of what a sibling waits for.
