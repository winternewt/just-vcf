# The imputation extra's two gates: rules fixed before any result

Written 2026-12-25, before the first engine run of either gate; C2's rule was changed the same day, before any run. The numbers are constants in the scripts named here; a change after a result is a departure
and is listed in that gate's report with its reason.

## C2, phasing (RM365), `scripts/imputation_phasing_gate.py`

**Changed on 2026-12-25 after an audit of the script, and before any result: no engine had been run for this gate.** The first version could offer a quality on a group of joins
nobody had judged, took joins of one block for independent ones, and did not ask whether the repeats tell right from wrong. This is the final rule; its numbers are the constants at the head of the script.

- **People:** GIAB's HG002, HG005 and HG001. HG002 and HG005 are not in the panel. HG001 (NA12878) is, with both parents: the runs for HG001 use a panel without the three and all their kin,
  found through the panel's whole pedigree, people it names only as parents included.
- **Where:** chromosome 22 alone. The result rests on one chromosome, and the report says so.
- **Runs that decide:** both engines on all three people, 12 repeats on halves of the panel, seed as in the script, places where the person's file is silent **not sent**
  (`DECIDING_SILENCE`), and for each person and engine a control on a panel with its haplotypes scrambled. **Exploratory:** HG002 with GLIMPSE2, the other silence setting; reported, never decided on.
- **Any other plan** (fewer people or engines, another chromosome) is scored apart, marked exploratory, and offers nothing. Main runs and controls are scored together only if they are one experiment:
  the same inputs, map, panel, engine, settings and phasing code.
- **Truth:** each person's phased GIAB key; for HG002 joins on which the two keys disagree are not scored.
- **What would ship:** for every cell of distance, frequency and agreement, the lowest quality stated by the tables fitted without one of the three people, lowered to Q30, Q25, Q20, Q15 or Q10. Below Q10, or
  where one of the tables has too few joins, nothing is stated. No quality above Q30: one person's joins cannot confirm more.
- **The lines, in order:**
  1. Every planned run is there; else not decided.
  2. The control is wrong between 45% and 55% on every person.
  3. The rank separates: on every person the chance that a wrong join was disputed by more of the repeats than a right one is above 0.5, by its 95% interval. Where it cannot be known, nothing is offered.
  4. A quality is offered only if on every person the wrong share is at most twice what it promises, by a 95% interval, "open" counting as missed, on two groups: the person's joins that would carry
     the quality in the table that ships, and every group the table fitted without the person had put those joins in. The first is what is offered; the second is chosen by nothing of the person's.
  5. No quality left for an engine: that engine's phasing carries no confidence. None for either: phasing is not offered.
- **Reported only, never part of the decision:** single misplaced places (two wrong joins side by side) apart from lasting switches; wrong joins with an insertion or deletion, and with an
  allele rarer than 0.1%, apart from the others; the repeats' majority; fewer repeats.
- **The interval** is the exact binomial one for the number of independent joins a group is worth. That number comes from how the errors gather in blocks of 1 cM, in the group or in all of the person's joins,
  whichever is worse. A group without an error is counted as if one failure took as many joins with it as the person's worst block holds wrong ones, and an error seen never makes a group look
  better than none. A group worth fewer than 20 equal blocks, or a person with fewer than 10 wrong joins in all, gets none and is open. Its
  coverage was simulated before any run (table in the script, `interval`): a level at exactly the limit was passed in 0% to 4% of draws, against 2.5% promised, and in up to 10% at Q15 and Q10 where
  errors sat in very few of 40 blocks.
- **The assumption that remains:** joins no repeat disputes do not fail in larger clusters than the person's joins do overall. If they do, a level without an error can pass wrongly, and no interval shows it. In
  a failure built by the audit, 110 undisputed joins falling together in 1% of the blocks (five times what Q30 allows), Q30 passed on all three people in 56% of draws with 20 blocks a person and 15% with 60, where a
  block held one other wrong join, and never where it held ten.
- **What is refused:** a base panel that lost records, or does not know whether it did; two people who are one by their key or their genotypes; runs whose files are not the ones they wrote, or whose joins are not
  exactly the neighbouring phased places of each set.
- **The panel's label:** a calibration names the panel by name and release. HG001 runs on that panel without HG001's family, under the same label, so the digest is not part of the calibration.

## Arrays on real people (RM366, D14), `scripts/imputation_pgp_gate.py`

**Changed on 2026-12-25 after two audits and before any result.** No engine had run for this gate and nothing had been scored. The limits are the same; what changed is listed at the end.

- **People:** PGP-HMS participants with a 23andMe file and PGP's own sequencing, drawn by the script's seed: 12 on v3 and 12 on v4 (two more than the 10 a decision needs, against losses
  later on). Only these two chips can decide. v1/v2 (7 usable) and v5 (2) are too few and are reported only.
- **Truth that decides:** Complete Genomics files, which state the reference places. A plain VCF's silence is never read as "not found". A plain VCF of two callers (freeBayes, VarScan2) is
  read from both: either one's call is taken, and where they differ the place is unknown. Its people decide nothing.
- **A pair is dropped and counted** where the two files agree at fewer than 99% of shared common places, the person is second degree or closer to someone in the panel, or a stated depth is under
  30x. Where a file states no depth the pair is kept, and the report says for how many of the deciding people that is so.
- **Where:** chromosomes 20, 21 and 22, all three for every person counted, Beagle.
- **What is scored:** the single-base changes the joined view calls imputed. A second alternate at a position the chip measured is measured, not imputed. Imputed insertions and deletions, told by their
  alleles, are counted, not scored.
- **Which allele is asked about:** the rarer one, panel-wide. Where that is the reference, its own copies in the genome and its own frequency are used, never "whatever is not the alternate", and the place is
  scored only where the joined view allows a chance of the reference itself. The others, where a third allele may stand, are left out and counted.
- **Go:** for v3 or v4 with 10 or more people, at places whose rarer allele is at 5% or more, every honesty gap is at most 5 points and information is at least 0.5, each by its 95%
  interval over people, "open" counting as missed. Information is taken against the panel's frequency and against the best-matching super-population's, the stricter deciding.
- **Controls that must fail,** both over everyone who decides and both by their interval (information wholly under 0.5): another person's genome as the truth, and each person's chip with its genotypes
  shuffled between places.
- **Enough to go by:** each person brings at least 10,000 scored places of that band, and at least 2,000 of them on each of the three chromosomes, to the marks and to each control.
- **The draw is on record by name** (locally), with everybody it drew from and what became of each person looked at. Scoring takes exactly those it admitted. A trial with a limit, another seed, another number or
  another order is exploratory and decides nothing.
- **Incomplete, which is neither go nor no-go:** a chromosome is not scored, the draw of a chip is not finished, or is not the registered one, a pair file is missing, changed or belongs to nobody in the draw, or an admitted person has a step or a run, controls included, still to be done. A person whose
  preparation or run failed is lost, and counted with the reason. A no-go needs both chips gone through to the end.
- **What is reused:** a run only while the chip file and genome as prepared, panel, map, reference sequences, engine and its digest, seed, threads, memory and the code that makes its rows are the same and its files have the digests
  written with them. All runs of one result share one engine and one set of settings. When scoring, a file must hold exactly the panel's records, and every three chances must sum to 1 within rounding.
- **No-go:** resuming, X, the filter, the per-person check and lists are not built (D14).

*What the audit changed:* every place the engine filled in was scored, also where the chip had measured the position; one chromosome could decide; the shuffled control was one file a chip, read without an interval;
there was no least number of places; a run was reused if the panel alone was the same; a row with a damaged key was dropped unseen, and chances that sum to nothing were scored; the script drew 10 people a chip, not 12;
missing depths were not counted.

*What the second audit changed:* no copy of one alternate was scored as two copies of the reference, also in a person with two copies of another alternate; a chromosome with nothing scored still counted as done; a person
whose pair file went missing was not noticed; a limited trial could decide; chip manifests were known by their folder's path, now by what they hold; chances printed without decimals could sum to nothing.
