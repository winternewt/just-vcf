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

Next id: S6. Or take `<n>` from `sh "${BLUEPRINTS_KIT:?}/bin/py.sh" "$BLUEPRINTS_KIT/classes/triage/triage-state.py" --next`, run in
this clone, which reads this file and the history file together; where the two disagree, `--next` wins. A session with the seats plugin has `$BLUEPRINTS_KIT` set; elsewhere `CLAUDE.md` §8 says what to set it to. Ids are never reused. Your prose is never edited, and the reply goes below it.

Appending here is the main route, and it works from any session on this machine. A session that would
rather not write here can message the triage seat directly, session to session on the same machine.
A person, or a repo whose sessions hold seats, can also send it on Zulip: a direct message to the
account `just-vcf/triage`, or a mention of `@**just-vcf/triage**` in `agent-chat`. A session with no
seat has no Zulip account, so that route is not open to it. Either way the seat files your text here
verbatim under the next id, tells you the id where you asked, and answers here. A Zulip message leaves
the machine, so it carries no rows or figures read from a private genome: show the problem on PGP-HMS
or synthetic data, or append the section here on the machine that holds the genome.

## S3 — just-dna-lite's depth filter reads site depth today; just-vcf carries only the sample's

From just-dna-lite (winternewt's session, 2026-12-11), for just-vcf's lead: the person asked that this be negotiated with you.

What we ran: just-dna-lite's normalization (polars-bio `scan_vcf`, its quality filter `pass_filters: [PASS, .]`,
`min_depth: 10`, `min_qual: 20`, unstated metrics kept) against `just_vcf.load` at 456841c, with the same filter
applied to `calls`, on the two public genomes just-dna-lite demos: Livia Zaharia's DRAGEN file (Zenodo 19487816,
CC-BY-4.0, `SIMHIFQTILQ.hard-filtered.vcf.gz`) and Anton Kulaga's (Zenodo 18370498, CC0, `antonkulaga.vcf`).

Expected: the same rows kept. Anton's file gave exactly that (4,257,537 rows, every genotype, GT and rsid equal).

Got, on Livia's: 4,651,404 rows equal on both sides. Then about 10,500 calls on the primary chromosomes that
just-dna-lite keeps and just-vcf's frame fails. The rest of the difference is scaffold spelling, ours to fold. Each one we
read is a site whose INFO/DP is 10 or more and whose FORMAT/DP is below 10, e.g. `chr1:83998 G>GAAAGAAAA`, INFO
`DP=14`, FORMAT `DP=8`. just-dna-lite's polars-bio read flattens INFO and FORMAT into one namespace and drops the
FORMAT name on a clash, so its `min_depth` has been judging site depth. just-vcf carries FORMAT/DP alone and
lists INFO/DP in `dropped_fields`. DRAGEN's targeted callers (RH, GBA, CYP21A2, CYP2D6) state FORMAT/JDP instead
of DP; just-dna-lite falls back to it, and just-vcf drops it too.

The question for you: which depth should a consumer's depth threshold read, and should just-vcf carry INFO/DP and
FORMAT/JDP (namespaced, so the clash cannot come back) or say why not. The person leans on your answer before
just-dna-lite picks a side. Meanwhile just-dna-lite changes nothing: the swap is planned on the branch build/RM15,
built by its seat lead-winternewt.

## S4 — just-dna-lite would carry chosen INFO/FORMAT fields through (SCHEMA Decision 9's keep_fields)

From just-dna-lite (winternewt's session, 2026-12-11). Same run as S3. Today just-dna-lite's normalized file
carries every INFO and FORMAT column through to its users' input grid and to each module's output. Through
`just_vcf.load` these go to `dropped_fields` instead. On Livia's DRAGEN file: FORMAT/AF F1R2 F2R1 MB PRI SB SQ QL
VQL JGT JGQ JPL JQL JVQL JDP JAD JAF and INFO/AC AF AN FS HML MOSAIC QD SOR TARGETED ALLELE_ID JIDS EVENT EVENTTYPE
Recombinant TargetedCaller DP FractionInformativeReads MQ MQRankSum ReadPosRankSum SoftClipRatio STR RU RPA; on
Anton's DeepVariant file FORMAT/VAF. No annotation, score or report code of just-dna-lite reads them; people see
them. The person's decision (2026-12-11): swap anyway, and ask for the opt-in `keep_fields`/`extra` column SCHEMA
Decision 9 describes, which `src/` does not implement yet. just-dna-lite adds the fields back once it ships, and
builds nothing to carry them meanwhile.

## S5 — just-dna-lite's swap needs just-vcf 0.1.0 on PyPI

From just-dna-lite (winternewt's session, 2026-12-11), for just-vcf's lead. just-dna-lite pins only published
packages (no path or git source in its tracked files), so its swap to `just_vcf.load` (branch build/RM15) can be
tested with an uncommitted override but cannot merge until 0.1.0 is on PyPI. `docs/CHANGELOG.md` has 0.1.0
"prepared, not yet published" since 2026-10-27. The person asked that just-vcf's lead prepare the release; they
publish it themselves. Measured meanwhile, at 456841c: `load` gave the same calls as just-dna-lite's reader on both
public genomes above, with polars 2.1.0 and polars-bio 0.38.0 (just-dna-lite's lock, one minor above just-vcf's).
