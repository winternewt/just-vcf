# Exome detection by exons, and a population-frequency fill for arrays

The pm, 2026-12-30, on the person's words of that day (D25, D26). Proposed for 0.4.0. The module reader goes first there by priority only: neither part needs it. The lead files the items.

## 1. Telling an exome from its exon share

Today `callset.classify` reads an exome from how its sites spread (10,000 to 400,000 sites, on every autosome, clustered). The person proposed
counting calls in exons. Both were run on public files only: PGP-HMS, GIAB HG002, Zenodo 18370498 and 19487816. The exon table was UCSC's
refGene; the share is of the variant sites on chromosomes 1 to 22.

| Files | Coding | In an exon | Within 100 bp | Within 500 bp | Today's answer |
|---|---|---|---|---|---|
| 16 exomes (13 GATK 2012, 3 Genos) | 15 to 46 % | 22 to 54 % | 53 to 90 % | 92 to 93 % | `wes`, all 16 |
| 1 exome with many off-target calls | 14 % | 20 % | 44 % | 63 % | `wes` |
| 11 genome-wide files (one of them indels only) | 1 % | 3 % | 4 to 5 % | 9 to 10 % | `wgs` 8, null 3 |
| 2 array exports | 6 % | 9 % | 11 % | 15 % | null |

- **A cut at 95 or 99 % of calls in exons would find no exome**: capture reaches past the exon, and more variants sit there than in it. The share
  within 500 bp of an exon separates every plain file above, with none between 15 and 63 %.
- **The spread detector is the falser one.** Genomes thinned at random to 20,000 and 100,000 sites read as `wes` in 4 of 4 cases; their exon
  share stays 9 %. It also misses an exome cut to its indels (3 of 4 null) or to one chromosome (3 null, 1 `panel`); the exon share there is 69 to 95 %.
- **Two public files fit neither**: one with 732,000 variants among 30.5 million sites, read as `wgs` today, 26 % within 500 bp; and one with 2 million
  variants, 90 % of them inside genes and 18 % within 500 bp, whose layout the trial could not put through the spread detector.
- A genome cut to exons reads as an exome by both, which is the right answer: nothing outside the exons was kept.

**Rule (D26): the exon share is the authority, the spread confirms.**

| Within 500 bp of an exon | Spread says | Answer |
|---|---|---|
| 50 % or more | `wes` | `wes`, confirmed |
| 50 % or more | anything else | `wes` or `panel` by the genome reached, marked unconfirmed |
| under 20 % | `wes` | null, never `wes` |
| under 20 % | anything else | as today |
| 20 to 50 % | anything | null, the share named in the reason |

The cuts of 20 and 50 % sit in the empty gap; they are chosen, and 17 exomes from few laboratories do not fix them. The last row changes a
`wgs` answer to null for files like the first of the two odd ones: check that against more genomes before it lands. With no build known, or on a build with
no exon table, the spread answers alone and is marked unconfirmed. Small files need a floor on sites, not measured here.

Open for the builder: the exon table must be one we may ship (NCBI RefSeq, its terms read first), for GRCh37 and GRCh38, versioned and hashed.
A gene panel is exon-rich too, so the reach still tells it from an exome.

## 2. What an exome's silence means

Today nothing is read from it. Five exomes were compared with the same person's whole genome: of the genome's SNVs, the share the exome does
not mention at all.

| Place | GATK 2012 (4 people), het / hom | Genos (1 person), het / hom |
|---|---|---|
| Coding | 11 to 14 % / 6 to 8 % | 30 % / 17 % |
| Rest of the exon and 100 bp around | 63 to 65 % / 59 to 61 % | 87 % / 84 % |
| 100 to 500 bp from an exon | 85 to 89 % / 76 to 83 % | 99 % / 99 % |
| Elsewhere | 99.8 % or more | 99.9 % |

The genome's own false calls are in these figures, so they are upper bounds. **Proposed:**

- **Coding positions**: silence may be read as reference only when the caller asks for it, as graded evidence weaker than a genome's, with its own
  reason. One figure for all kits would be wrong: the two kits differ by a factor of two.
- **Everywhere else**: unknown, as today. Exon plus 100 bp is not a safe target region, although most of an exome's calls lie there.
- **The kit's own target file, or a depth file**, given by the caller, replaces the guess wherever there is one. Blocks still win where the file has them.
- A confirmed `wes` is required; an unconfirmed one gets nothing restored.

## 3. A population-frequency fill, for arrays only

D25. For a site an array did not read (absent or a no-call), an expected dose from allele frequencies weighted by the person's own ancestry
proportions.

- **Never a genotype.** `p` is the sum over groups of proportion times frequency. The row carries `gp` = `(1-p)^2, 2p(1-p), p^2`, no GT, and a basis of
  its own, `population_prior`. It is a derived facet linked to the array, so the measured rows are untouched (charter 5, 6, 7).
- **Arrays only.** A missing probe says nothing of the genotype. In a variants-only file silence often means reference, and a plain average would add
  alleles the person does not have. Exomes are left out too.
- **Refuses when the ancestry is unknown** or fits no group, unless the caller names a group. It never falls back to a world average.
- **A group with no frequency at a site** leaves that site unfilled and counted.
- **The frequencies come from the caller**, a local panel or, from 0.4.0, a module; none is shipped. Scores need millions of sites, and our built panels
  hold about 250,000, so a denser table is needed first.
- **Refused as input** by ancestry (circular), relatedness, `concordance`, `consensus` and `query`'s presence answers.
- just-prs has the simple form (`maf_fill`, twice the score file's frequency). It would take ours as an alternative and keep counting what was filled.

**Test:** hide genotyped sites of held-out people of known ancestry; compare the squared error of the dose against a world average and one named
group, for mixed people apart. It ships only if the weighted mix is not worse than either. The same figures are the baseline RM366 must beat.

## Limits of these measurements

One run each. The exomes are from 2012 GATK calls and Genos, none from a current kit. `classify` was called on the trial's own read of each file, not
through `load`, and without the content filter for the indel-only genome. Three more files could not be read by the script. Scripts and the full table: the private overlay, branch `pm/surveys`, `wes-detection-2026-12-30/`.
