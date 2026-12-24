# Proposal: what our liftover should take from bcftools and Picard

By the pm seat, 2026-12-24, on the person's word (D8): "look up picard/bcftools alt swaps/recovery. If we carefully bring
bcftools logic over we will be better." For the lead to file and size. Code read, not run: bcftools `+liftover`
(freeseek/score, `liftover.c`, `LIFTOVER_VERSION` 2026-02-06, commit e10b2e5) and Picard `LiftoverVcf` / `LiftoverUtils` (commit
40c3e2b). Both are MIT, so a port is allowed, with a `docs/PROVENANCE.md` row; every item below is small enough to write from the behaviour.

## Where we stand

**Picard has nothing to give.** `RECOVER_SWAPPED_REF_ALT` is off by default, takes two-allele SNPs only (`swapRefAlt` throws on
anything else), and mends GT, AD and PL. Ours swaps any allele count, indels in a repeat (0.2.1), SVs' fields and declared per-allele lists.

**bcftools does four things we do not**, each reproduced on our code of 305e648 with made-up assemblies:

| Case | bcftools | Ours today |
|---|---|---|
| SNV on a base the chain leaves out as a one-base gap on both sides | lifted, swapped where needed (`--max-snp-gap` 1) | left behind, `no_chain_block` |
| Target's base is none of the row's alleles | added as REF, genotype re-indexed (`SWAP=-1`) | left behind, `ref_mismatch_after_lift` |
| `DS` on a swapped row | ploidy minus `DS` | withheld |
| `*` beside an ALT | carried | left behind, `allele_not_sequence` |

## Measured

Public data: GIAB HG002 v4.2.1, chr21 and chr22, UCSC hg19ToHg38, sites confident in both benchmarks. The person's bases on
GRCh37 are carried as sequence and compared with GIAB's GRCh38 benchmark, a separate file (how GIAB derived the two was not checked).

| Where the two references differ by one base | HG002 on GRCh37 | Sites | Agree on GRCh38 |
|---|---|---|---|
| one-base gap in the chain | called variant | 69 | 69 |
| one-base gap in the chain | reference | 58 | 58 |
| inside a chain block | called variant (we swap these today) | 1,127 | 1,127 |
| inside a chain block | reference | 284 | 284 |
| equal gap of 2 to 5 bases | called variant | 16 | 16 |
| equal gap of 2 to 5 bases | reference | 4 | **1** |

The last row shows that the check can fail, and where to stop. The chain has 11,242 one-base gaps in all.

## Proposed, in order

1. **A reference call where the references differ becomes a variant on the target.** The largest gain, and beyond both tools: 342
   homozygous variants on two small chromosomes (284 + 58), all in GIAB's GRCh38 benchmark, all lost today. A gVCF block says the person
   has the source's base; where the target's differs, they are homozygous for a variant there. Write it as a row: REF from the target
   (charter 10), ALT the source's base, the genotype at the block's own ploidy, `evidence_basis = ref_block` (already in the
   schema for this), `gq` and `dp` the block's. RM335 rejected this because it "states a call no caller wrote". The caller did
   state the base; the mark says how; and the count above is the evidence RM335 did not have. The same holds for a
   single-site `0/0` row with no ALT, which keeps `assay`. A `no_call` block, and absence without a block, still give nothing.
2. **Read a gap of exactly one base on both sides as an aligned base.** REF is then compared as on any row, so nothing is assumed. For
   rows and blocks. Not for equal gaps of 2 bases or more: see the last table row. `lift_positions` keeps `chain_gap`, since it reads no
   sequence that could check the base. The comparison with pyliftover then has to expect these bases as ours alone.
3. **Add the target's base as REF where it matches no allele.** `G>C` 0/1 on a target `A` becomes `A>G,C` 1/2: the same two bases.
   Rare: 1 record of 104,967 in the survey's run, and 27 of the 378 indels in a repeat the assemblies differ in. `gl`, `gp` and `ad` stay over
   `source_alleles`, so nothing is invented for the added allele; `write_vcf` must write its slots as missing. RM335's objection was a
   genotype "over an allele the caller never weighed"; the genotype does not name that allele, and the missing slots say it was not weighed.
4. **Carry a swapped row's dosage** as ploidy minus dosage, for one ALT and a known ploidy; withheld otherwise. Ploidy is the genotype's
   length; bcftools assumes 2 where it is not stated, and we should not.
5. **Carry `*`** through a lift unchanged beside a sequence ALT, and never compare it with the target.

1 and 2 are worth 0.3.0; 3 to 5 can follow. Each changes values, so each bumps `LIFT_VERSION` and is named in the changelog.

**Tests.** The table above as an opt-in count over HG002, with the equal gaps of 2 to 5 as the control that must stay unlifted; for 1, also a
public HG002 gVCF, since the count here read "reference" from the benchmark's confident regions, not from real blocks.

## Not to take from bcftools

- **Realigning through a gap** (`clip_pad`, Needleman-Wunsch): picks one of several haplotypes. Already rejected (docs/SCHEMA.md, step 2b).
- **The last block wins** where a base has several targets, with a line on stderr. Ours refuses, `multiple_targets` (charter 8).
- **Passing MT through** when the lengths match. By sequence digest instead, if wanted: a contig whose digest is in both collections maps to itself.
- **A SNP in an unaligned stretch**, placed by padding to the next block and matching one side (`find_reference`'s special case).
- **`1 - AF`, `AN - AC` by tag name**: population figures about other people, guessed from a field's name.

Not looked into: chrX and chrY, other chains, minus-strand blocks (all sites above are on the plus strand), and speed.
