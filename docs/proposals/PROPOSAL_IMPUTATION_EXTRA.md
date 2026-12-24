# Proposal: an imputation extra whose genotypes carry a confidence to filter by

By the pm seat, 2026-12-24, on the person's word (D10). A scope for the lead to push back on; nothing is built before the trial below.
Outside facts are tagged: *checked* (read at its source on 2026-12-24), *unchecked* (from memory).

## What it does

One person's chip export or genome goes in, a public phased reference panel stands beside it, and a new facet comes out: the same person's
genotypes at the panel's sites, each with a probability per genotype and one PHRED-like confidence. Everything runs on the user's machine:
an imputation server would mean sending a private genome out, the one threat `docs/TRUST.md` models.

What exists already carries the result: `callset_type = imputed`, the lineage link `imputed_from`, `gp` graded first by
`genotype_evidence`, and an off-panel site reading as unknown, not reference (RM287).

## The confidence

1. **Per genotype.** The engine's hidden Markov model over the panel's haplotypes is Bayesian: it gives P(genotype | the sites read, the panel).
   The confidence is that posterior on the PHRED scale, `Q = -10 log10(1 - P(best genotype))`: Q10 is 90%, Q20 is 99%, Q30 is 99.9%.
2. **Calibrated, or said not to be.** An engine's posterior is its own opinion, and a panel that lacks the person's ancestry can make it too sure.
   So it is checked against truth: hide a share of the sites the chip did read, impute them, and count how often each Q was right, by
   allele frequency. Two values stay apart, the engine's and the calibrated one; where too few hidden sites back a level, the calibrated one is null.
   Hidden chip sites are common and easy, so they cannot vouch for rare variants: that takes the paired genomes below.
3. **Not the usual site quality.** Beagle's DR2 and minimac's R2 are estimated across the samples imputed together, so for one person they say
   little (*unchecked* against each engine's code; the trial looks). This is why the per-genotype value has to be ours to provide.
4. **Filtering keeps the evidence.** A filter by minimum Q returns fewer rows; it never turns a doubtful genotype into reference. A dropped site is unknown.
   The stored facet keeps every row, so another level can be picked later.

## The engine

| Engine | Licence (*checked*) | Fit |
|---|---|---|
| GLIMPSE2 | MIT, pushed 2026-12-16 | made for low-coverage reads; takes genotype likelihoods, phases and imputes together. Whether it does well on a chip is the trial's first question |
| Beagle 5.5 | GPL-3.0 or later | phases and imputes chips, the usual choice; needs Java |
| Minimac4 | GPL-3.0 | needs its input phased first by another tool |
| QUILT | GPL-3.0 | low-coverage reads, in R |
| Selphi | none stated by GitHub: its terms need reading | chips |
| Our own model | ours | no outside program, the confidence in our hands; the most work, and slowest to trust |

A GPL program may be run as a separate program the user installs, as somalier is, but none of its code may enter this MIT package or its
wheel (the usual reading; a lawyer's point if we ever ship one inside). GLIMPSE2 could be shipped.

**The pm's pick until the trial says otherwise:** one interface with the engine behind it, GLIMPSE2 first, Beagle as the comparison. Our own
model only if both fail, since the confidence can be calibrated whatever the engine.

## The panel

The 1000 Genomes high-coverage release, 3,202 people phased on GRCh38, is openly listed at EBI (*checked*: one file per chromosome with SNVs, indels and SVs, 425 MB for chromosome 22 and 2.2 GB for chromosome 1). The larger
panels, TOPMed and HRC, are reached through servers or access agreements (*unchecked*), so they are out. A panel is fetched by the user, once,
never shipped, its digest kept in the facet's provenance. Its size, and a GRCh37 chip's lift to GRCh38 first, are the running cost to measure.

## The trial, before anything is built

Neither engine has a row in `docs/TRUST.md`, so neither may be run here until the person adds one. Then: chromosome 22, public data only, one worker at low priority. PGP holds 77 people with both a 23andMe file and PGP's own sequencing
(`docs/RESEARCH.md`), each pair checkable as one person: impute from the chip, compare with the genome.

1. Both engines on the same 5 people: does each run on one sample, how long, how much memory, does it write genotype probabilities?
2. How often is a genotype at Q10, Q20 and Q30 right, by allele frequency and by ancestry, non-reference genotypes counted apart? Most sites are
   reference in everyone, so an overall share would flatter any method.
3. Controls that must fail: the answers compared with another person's genome, and the chip's genotypes shuffled between sites.

**Go** if some level of Q holds its promise on non-reference genotypes at common sites and says how many are left. The numbers go into this file.

## Pieces, in order, if it passes

1. The interface, the engine run, the panel's fetch and digest, the facet out (`[imputation]` extra, guarded import; core unchanged).
2. The confidence column and the filter; the calibration by hidden sites.
3. `consensus` and relatedness keep an imputed facet from counting as independent evidence of its chip (they do for a stated one).
4. The CLI, with counts only.

It fits after 0.3.0's grid, as its own minor: nothing in 0.3.0 waits on it. just-prs gains most, since a chip matches few of a score's sites.

Charter check: 5 and 6 (a facet of its own, its method recorded), 7 (graded, never yes or no), 9 (unknown stays unknown), 10 (REF from the reference). One
sentence stands against it and is the person's to change: "Aligners, callers, phasers and imputation servers make the facets, and just-vcf reads what
they produced." Proposed: "Aligners, callers and phasers make the facets, and just-vcf reads what they produced. The one kind of genotype it makes
itself is an imputed one, as an optional extra: its own facet, marked imputed, each genotype with a confidence."
