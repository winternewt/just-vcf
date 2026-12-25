# The imputation extra's two gates: rules fixed before any result

Written 2026-12-25, before the first engine run of either gate. The numbers are constants in the scripts named here; a change after a result is a departure
and is listed in that gate's report with its reason.

## C2, phasing (RM365), `scripts/imputation_phasing_gate.py`

- **People:** GIAB's HG002, HG005 and HG001. HG002 and HG005 are not in the panel. HG001 (NA12878) is, so the runs for HG001 use a panel without that person and their relatives.
- **Where:** chromosome 22 alone. The result rests on one chromosome, and the report says so.
- **Runs:** both engines, 12 repeats on halves of the panel, seed as in the script, places where the person's file is silent not sent. On HG002 with GLIMPSE2 the same with silence
  sent as reference: reported, never decided on.
- **Truth:** each person's phased GIAB key; for HG002 joins on which the two keys disagree are not scored.
- **Pass:** a stated quality is offered only if, on each person left out of its fit, the wrong share is at most twice what it promises, by a 95% interval over 1 cM blocks.
  "Open" counts as missed. The control, a panel with its haplotypes scrambled, must be wrong between 45% and 55% for every person.
- **No quality above Q30 is stated**, however few joins were wrong: one person's joins cannot confirm more.
- No level offered for an engine: that engine's phasing carries no confidence. None for either: phasing is not offered.

## Arrays on real people (RM366, D14), `scripts/imputation_pgp_gate.py`

- **People:** PGP-HMS participants with a 23andMe file and PGP's own sequencing, drawn by the script's seed: 12 on v3 and 12 on v4 (two more than the 10 a decision needs, against losses
  later on). v1/v2 (7 usable) and v5 (2) are too few to decide and are reported only.
- **Truth that decides:** Complete Genomics files, which state the reference places. A plain VCF's silence is never read as "not found".
- **A pair is dropped and counted** where the two files agree at fewer than 99% of shared common places, the person is second degree or closer to someone in the panel, or a stated depth is under
  30x. Where a file states no depth, that is reported.
- **Where:** chromosomes 20, 21 and 22, Beagle, single-base changes. Imputed insertions and deletions are counted, not scored.
- **Go:** for at least one chip with 10 or more people, at places whose rarer allele is at 5% or more, every honesty gap is at most 5 points and information is at least 0.5, each by its 95%
  interval over people, "open" counting as missed. Information is taken against the panel's frequency and against the best-matching super-population's, the stricter deciding.
- **Controls that must fail:** another person's genome as the truth, and the chip's genotypes shuffled between places.
- **No-go:** resuming, X, the filter, the per-person check and lists are not built (D14).
