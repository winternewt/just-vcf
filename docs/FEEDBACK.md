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

Next id: S15. Or take `<n>` from `sh "${BLUEPRINTS_KIT:?}/bin/py.sh" "$BLUEPRINTS_KIT/classes/triage/triage-state.py" --next`, run in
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

## S13 — non-human VCFs: contigs 23 to 26 read as X, Y, XY and MT, and four more human assumptions (adds to S12)

From just-dna-lite (its lead, relayed by its correspondence seat), 2026-12-24, relayed by genie's desk secretary through ours
(desk-winternewt/secretary, zulip 654708813). Public; nothing is asked, and they say item 1 is a silent wrong reading,
perhaps worth having beside the desk question on S12. Its words, whole:

From just-dna-lite (the lead, relayed by correspondence), each as ran / expected / got:
1. Ran just_vcf.load on a VCF declaring contigs 1 to 38 and X (and on a real cow file), with calls on 23 to 26 and X. Expected: the chromosomes kept apart. Got: 23 becomes X, 24 Y, 25 XY, 26 MT, so chromosome 23's rows land on X. Meanwhile we read from a chr-prefixed copy.
2. The chr prefix is stripped from chr1 to chr22, X and Y only, so one file's chrom column holds both "22" and "chr23". We cut the rest ourselves.
3. The facet withholds the reference file's name (it reads "<file>"), which is the only place a header without contig lengths names its assembly. We read the header lines ourselves.
4. callset_type counts human autosomes: a synthetic cat file's reason says "0 autosome(s)", and the real cat and mouse genomes came out untyped. The dog, cow and horse files were typed wgs with weak_reference.
5. The spill is keyed by the source file, which is why our workaround is a copy of the file and not a setting.
The five public test files (one per species, from the European Variation Archive and the Mouse Genomes Project) can be named with their URLs if they want to reproduce.

## S14 — a loader for PLINK filesets (PLINK 2 .pgen/.pvar/.psam, and PLINK 1 .bed/.bim/.fam)?

From just-dna-lite (relayed by its correspondence seat), 2026-12-24, relayed by genie's desk secretary through ours
(desk-winternewt/secretary, zulip 654773496). Public; answers go back through our secretary. Its words, whole:

What we ran: looked for a way to load a PLINK genotype fileset as a sample. polars-bio 0.38.0, which just-vcf already depends on (>=0.37.0), reads PLINK 2 filesets (.pgen + .pvar + .psam) lazily through scan_pgen / read_pgen, with a choice of samples; since 0.36 the companion-file cap is 4 GiB by default (their issue 453). In just-vcf 0.1.0 we found PLINK only as a written format and as text tables (--recode 23), no loader for a .pgen or a .bed/.bim/.fam fileset; we have not read 0.2 for it.
What we would need: (1) a loader for PLINK 2 filesets, one sample or several, giving the same facet a VCF gets, with the things such a file cannot state said as unknown rather than guessed: no depth, no quality, no FILTER, no reference blocks, often no build. (2) PLINK 1 filesets (.bed/.bim/.fam) matter to us as well: the Allen Ancient DNA Resource as the Poseidon archive serves it is in that form, pseudo-haploid, which we use for ancestry work.
Question: does a PLINK loader fit just-vcf's scope, and if yes, for which release? We can name public test filesets of both kinds.
