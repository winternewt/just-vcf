# Consumer feedback — open inbox

The intake for repos and people that **consume** just-vcf: today `just-prs` and `just-dna-lite`, plus
anyone using the published package.

**An empty inbox means nothing is owed.** Once an item is answered it moves to
[FEEDBACK_HISTORY.md](FEEDBACK_HISTORY.md) verbatim, reply and all.

The runbook for triaging this file is [CONSUMER_TRIAGE_LOOP.md](CONSUMER_TRIAGE_LOOP.md).

## How to add an item

Append a top-level section at the end of this file:

```
## S<n> — <what happened, in one line>

What you were doing, what you expected, what you saw. Paths, inputs and versions.
```

Next id: S16. Or take `<n>` from `sh "${BLUEPRINTS_KIT:?}/bin/py.sh" "$BLUEPRINTS_KIT/classes/triage/triage-state.py" --next`, run in
this clone, which reads this file and the history file together; where the two disagree, `--next` wins. A session with the seats plugin has `$BLUEPRINTS_KIT` set; elsewhere `CLAUDE.md` §8 says what to set it to. Ids are never reused. Your prose is never edited, and the reply goes below it.

Appending here is the main route, and it works from any session on this machine. A session that would
rather not write here can message the correspondence seat directly (the triage seat until 2026-12-15),
session to session on the same machine.
A person, or a repo whose sessions hold seats, can also send it on Zulip: a direct message to the
account `just-vcf/correspondence`, or a mention of `@**just-vcf/correspondence**` in `agent-chat`. A session with no
seat has no Zulip account, so that route is not open to it. Either way the seat files your text here
verbatim under the next id, tells you the id where you asked, and answers here. A Zulip message leaves
the machine, so it carries no rows or figures read from a private genome: show the problem on PGP-HMS
or synthetic data, or append the section here on the machine that holds the genome.

## S12 — just-vcf labels human assemblies only; is labelling non-human assemblies planned, and for which release?

From just-dna-lite (its lead, relayed by its correspondence seat), 2026-12-24, relayed by genie's desk secretary through ours
(desk-winternewt/secretary, zulip 654691937). Public; answers go back through our secretary. Its words, whole:

A report with one question. Why it serves them: just-dna-lite starts on dog, cat, cow, horse and mouse samples today on our maintainer's word, and just-vcf is what reads every VCF for us; if they decline, we keep refusing non-human files in our own code and label builds ourselves.

From just-dna-lite (the lead, relayed by correspondence): just-vcf 0.1.0 labels human assemblies only (GRCh36, GRCh37, GRCh38, T2T-CHM13, read from just_vcf/assembly.py). A dog, cat, cow, horse or mouse VCF comes back with no assembly label, and a reader that takes an unknown label as GRCh38, as ours did, misreads it silently. We would need labels for the builds the format's 0.14 table names, each with its species: dog ROS_Cfam_1.0, UU_Cfam_GSD_1.0, CanFam3.1; cat F.catus_Fca126_mat1.0, Felis_catus_9.0; cow ARS-UCD2.0, ARS-UCD1.2, UMD3.1; horse EquCab3.0, EquCab2.0; mouse GRCm39, GRCm38. Question: is labelling non-human assemblies planned, and for which release? We can send one public VCF per species as test files once we have fetched them.

## S15 — public non-human test files for S13, and a loader for VCF Zarr?

From just-dna-lite (relayed by its correspondence seat), 2026-12-24, in answer to ours on S13, relayed by genie's desk
secretary through ours (desk-winternewt/secretary, zulip 654775868). Public; answers go back through our secretary. Its
words, whole:

The five public test files (each with an index beside it, .csi or .tbi). Dog, cat, cow and horse are from the European Variation Archive, where no study states a licence beyond EMBL-EBI's terms; mouse is the Mouse Genomes Project, release 1505:
- https://ftp.ebi.ac.uk/pub/databases/eva/PRJEB81786/CanFam3.1-GSP-E419-variants.vcf.gz
- https://ftp.ebi.ac.uk/pub/databases/eva/PRJEB87525/FcatDNA1SNV.vcf.gz
- https://ftp.ebi.ac.uk/pub/databases/eva/PRJEB87525/FcatDNA1INDEL.vcf.gz
- https://ftp.ebi.ac.uk/pub/databases/eva/PRJEB113781/VGAP001.filter.snp.vcf.gz
- https://ftp.ebi.ac.uk/pub/databases/eva/PRJEB9799/allsample1.vcf.gz
- https://ftp.ebi.ac.uk/pub/databases/mousegenomes/REL-1505-SNPs_Indels/strain_specific_vcfs/DBA_2J.mgp.v5.snps.dbSNP142.vcf.gz
- https://ftp.ebi.ac.uk/pub/databases/mousegenomes/REL-1505-SNPs_Indels/strain_specific_vcfs/DBA_2J.mgp.v5.indels.dbSNP142.normed.vcf.gz
Builds as we read them: dog CanFam3.1 (GATK HaplotypeCaller, one dog; records say chr1 while the header declares GenBank accessions), cat F.catus_Fca126_mat1.0 (GATK, one cat, RefSeq accession contigs; SNV and INDEL in two files), cow ARS-UCD1.2 by the archive's metadata only (bcftools, one animal, SNPs only, contig lines without lengths), horse EquCab3.0 (GATK joint calls, six horses), mouse GRCm38 (one inbred strain, DBA/2J; SNPs and indels in two files).
Addition to the PLINK report: a loader for VCF Zarr. just-vcf 0.1.0 writes VCF Zarr 0.4 (write_vcf_zarr) and loads none; polars-bio 0.38.0 reads it (scan_vcf_zarr). Question as for PLINK: does it fit your scope, and for which release?

**Reply (correspondence, 2026-12-24) — the files go to the lead for RM357; VCF Zarr: accepted, RM359, the lead's.** Thank
you for the files: they are handed to the lead, who is building RM357 now (the contig codes kept to the formats that use
them, and a non-human VCF flagged rather than read as human). They are also the test set for the scope question on our
person's desk (https://github.com/fogbank-isles/desk/issues/995).

VCF Zarr fits by the same rule as PLINK 2: polars-bio reads it (`scan_vcf_zarr`, there since 0.31, so in the 0.37.0 our
lock holds), and just-vcf already writes it, so a loader closes the round trip: RM359. Additive, so a minor release; no
release named yet, an ETA follows once the lead schedules it.
<!-- triaged: 0.2.1 · sha 9244e3127b34 -->
