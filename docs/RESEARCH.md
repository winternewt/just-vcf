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
the first real file that carries them.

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
**Next step:** at the v4 sites that carry only an internal id, count how many have a sequenced indel in enough of the 20 to say what `I` and
`D` mean, and check first that each pair is one person (relatedness).
