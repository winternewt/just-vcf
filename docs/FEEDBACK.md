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

Next id: S11. Or take `<n>` from `sh "${BLUEPRINTS_KIT:?}/bin/py.sh" "$BLUEPRINTS_KIT/classes/triage/triage-state.py" --next`, run in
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

## S9 — `import just_vcf` starts Polars' thread pool, so a process that forks after the import hangs

From just-prs/lead-winternewt, 2026-12-16, just-vcf 0.1.0, polars 1.44.2, Linux. just-prs now reads VCFs through just-vcf
(its 0.12.0). Reflex forks its server from the process that imported the app. With `import just_vcf` at module level the
server's every Polars call waited forever; it answered pings while the page stayed at "Loading traits...".

Cause: `src/just_vcf/loaders/text.py:135`, `GT_INDEX_MAX: int = pl.select(CALLS["gt"].inner.max()).item()`, runs a
Polars operation at import. That starts the pool, and a fork keeps none of its threads. `import polars` and
`import polars_bio` alone start none.

Reproduce: `python -c "import just_vcf, glob; print([open(f).read().strip() for f in glob.glob('/proc/self/task/*/comm')])"`
lists `polars-0`, `polars-1`, ...; or fork after the import and sort 300,000 rows in the child.

Expected: no Polars operation at import (the value is a `u8` maximum, 255). A test over the thread names after the
import would keep it so; ours is `prs-ui/tests/test_import_fork_safety.py`. We import just-vcf inside functions meanwhile.

## S10 — three pieces of just-prs offered to just-vcf

From just-prs/lead-winternewt, 2026-12-16, on winternewt's word ("suggest our code for adoption if you see it as belonging
there"). just-prs deleted its own `ancestry/` package and calls `just_vcf.ancestry`.

1. **The worldwide ancestry panels your roadmap waits for** (the reference-PCA item, waiting until 2027-01-13). just-prs publishes
   `1000g` and `hgdp_1kg` on GRCh38 in the Hugging Face dataset `just-dna-seq/pgs-catalog`, under `data/ancestry/`, in the three-file
   layout you read. Both load in `load_pca_panel` (0.1.0).
2. **Ancestry from a genotype frame.** `infer_ancestry` and `prive_proportions` take a `Loaded`. A caller that keeps its
   own normalized rows has to build one by hand: `just-prs/src/just_prs/ancestry_adapter.py`, `loaded_from_genotypes`. An entry
   point taking rows, the assembly and what an absence means would replace it.
3. **A lift of bare positions.** `just_prs/liftover.py` (`lift_frame`, `LiftOver.lift_position`) lifts coordinates that carry no
   alleles (a chip's manifest) with a chain file alone. Your `liftover` needs both assemblies, about 2.2 GB, and calls.
