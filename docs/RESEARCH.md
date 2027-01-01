# Research list

Questions not yet worth building, kept by the pm seat: what is known, dated, and what would settle or reopen each.

## A graph over the alleles themselves (2026-12-23)

Facets are linked today; alleles are linked only through shared VRS ids and lifts. The charter leaves a sequence or variation
graph open, neither planned nor ruled out. **Reopens with** a real question the frames cannot answer.

## What changed between two versions of one callset (2026-12-23)

A re-called or re-delivered callset differs from its older self partly by expected pipeline drift and partly by loss. The N-way
reading (RM323) gives the rows; telling the two apart is the open part. **Settled by** trying it on two public callsets of
one person from two versions of one caller, once RM323 ships.

## Methylation, repeat counts and mixtures of cells as facets (2026-12-23)

VCF 4.5 has fields for modified bases and repeat units; the schema assumes one germline genotype per person. **Reopens with**
the first real file that carries them. The dream of 2027-01-01 adds a sample's date and tissue on the facet, so that a change in the
body is not read as a caller's error; it reopens with one person sampled twice.

## A chip's undocumented codes, learned from paired data (2026-12-23)

RM281 waits for a probe source nobody publishes. People with both an array and a whole genome could show what a code means. The
risk is a value filled from the source that checks it, so the people learned from and the people checked must differ.
**Counted 2026-12-24**, over the 880 uploads on disk, each read by `sniff`, not by its label: of the 231 people PGP itself
sequenced (123 with Complete Genomics files, 110 with a VCF), 76 also have a 23andMe file, 8 an AncestryDNA one, 8 a Family Tree DNA
one. A floor: a genome a person uploaded themselves, a file not public and a file over the 2.5 GB cap are not counted.
Enough to learn 23andMe's codes from some people and check them on others; too few for the other two vendors.
**By chip, 2026-12-24** (85 files of 77 people, one of them a CSV export; the version inferred by just-vcf, a person with two versions
counted in each): v1 or v2 16, v3 43, v4 20, v5 3, not told 2. So v4, the chip RM281 lacks probes for, has 20 people, ten to learn from and
ten to check on at most; 13 v4 and 23 v3 people were already compared with their Complete Genomics calls for RM281 (2026-11-07).
**Tried on v4, 2026-12-24: about 20 of 15,142 sites can be learned, so it is not worth a table.** All 20 people were read (13 Complete Genomics, 7
plain VCF). Each pair is one person: genotypes agree at 99.2% or more, 40 to 44% when paired wrongly. The evidence is nearly all the 13's: a plain VCF
says nothing where it has no row, and the 7 add 11 of the 305 observations.
- The 20 exports carry `I`/`D` codes at 15,142 internal-id sites, 3,400 to 14,300 in each. **At 14,942 of them every person has the same code**,
  so no pairing can show what the other code means. 200 vary; at 95 at least 3 people carry the rarer code.
- Of those 95, 33 have at least 3 sequenced carriers: 20 fit, 6 contradict, 7 show several lengths. In full: 20 have one inserted or deleted length, at least 3 sequenced carriers and codes that fit everyone, `I` the longer allele; 11 fit on
  fewer carriers (one of them reversed), 13 contradict, 7 show several lengths, and at 44 no sequenced indel lies within 10 bases.
- Learned on 11 people: 16 sites, and the other 9 people's codes came out right 61 times of 61, on sites already picked for agreeing among the 11.
  Paired wrongly, 1 site and 0 of 2.
- Of the one-code sites, a third were read (those near the 95, not a random draw): 1,697 have three people's reference or a carrier to go by, and at 1,650
  the sequenced people are all reference. The one code then most likely means "as the reference", but wrong pairs give the same count, so this
  rests on nobody varying there, not on the pairing; the other allele stays unknown.

Limits: lengths were compared within 10 bases, not sequences, which may be why some sites contradict (a guess, not looked into); haploid codes were left out. RM281 keeps waiting for a probe source. **Reopens with** many more
paired people, or a wish to read the one-code sites as "reference, other allele unknown".

## Ancestry finer than PCA shows, and a label that falls back when unsure (2026-12-28)

Decided for after phasing (D23). Three parts that belong together:
- **Fine structure from shared DNA segments** (fineSTRUCTURE, or clustering on a graph of who shares how much), which shows recent ancestry that
  single sites blur. It needs phased genomes, the person's and the panel's.
- **The fallback:** add the fine populations' probabilities up a tree of groups and name the finest level that passes a cut. Open: who defines
  the middle level, or whether the segment clusters give it.
- **Checking a panel's own labels** without them, by HDBSCAN: its leaf selection for fine groups, its excess-of-mass selection for stable
  broad ones. Families and lab effects also form leaves, so relatives go out first and a cluster that follows the project is no population.

**Reopens with** the phasing extra on `main` (RM365). **Settled by** held-out people: does the fallback give fewer wrong names than one fine label
does, at how many broader answers.

## The next best measurement (2027-01-01)

For a person's facets and a question (a set of alleles and the confidence wanted), which further test, sample or analysis would settle
the most of it, or that none would. The error atlas (RM279) and the posterior (RM280) hold what it needs. **Settled by** a trial on
public people with several facets: hide one facet, predict what adding it would settle, then add it and compare.

## Facets that share reads, weighed as such (2027-01-01)

`consensus` refuses facets derived from one another and warns on a shared stated library (RM324), yet still weighs them as independent,
so two callers on one alignment count as two witnesses. `docs/proposals/PROPOSAL_FACET_GRID.md` left the model for later. **Settled by**
measuring, on a public sample with a truth set, how often two callers on the same reads are wrong together against callers on different
reads: if the excess is small, the warning is enough.

## Probabilities over pairs of haplotypes (2027-01-01)

The posterior is per allele, so it cannot say whether two alleles sit on one copy, which star alleles and compound heterozygotes need.
**Reopens with** the phasing extra on `main` (RM365).

## A consumer states the certainty it needs (2027-01-01)

A small file naming the alleles and the confidence a score or a report requires, answered or refused item by item. `just_vcf.query`
(RM283) answers such questions one call at a time. **Reopens with** a sibling asking for it.
