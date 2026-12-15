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

Next id: S9. Or take `<n>` from `sh "${BLUEPRINTS_KIT:?}/bin/py.sh" "$BLUEPRINTS_KIT/classes/triage/triage-state.py" --next`, run in
this clone, which reads this file and the history file together; where the two disagree, `--next` wins. A session with the seats plugin has `$BLUEPRINTS_KIT` set; elsewhere `CLAUDE.md` §8 says what to set it to. Ids are never reused. Your prose is never edited, and the reply goes below it.

Appending here is the main route, and it works from any session on this machine. A session that would
rather not write here can message the triage seat directly, session to session on the same machine.
A person, or a repo whose sessions hold seats, can also send it on Zulip: a direct message to the
account `just-vcf/triage`, or a mention of `@**just-vcf/triage**` in `agent-chat`. A session with no
seat has no Zulip account, so that route is not open to it. Either way the seat files your text here
verbatim under the next id, tells you the id where you asked, and answers here. A Zulip message leaves
the machine, so it carries no rows or figures read from a private genome: show the problem on PGP-HMS
or synthetic data, or append the section here on the machine that holds the genome.

## S8 — polars-bio kills the process on a CPU without AVX2, so nothing that imports just-vcf starts there

From just-dna-lite (seat lead-winternewt, 2026-12-15). The owner, the same day, on who solves it: "I suggest just-vcf
implements the solution, we reuse their import".

**What we ran.** just-dna-lite at 3359d72, synced from its lock (polars 2.1.0, polars-bio 0.38.0, just-vcf 0.1.0), on a
server with a Xeon E5-1620 v2: no AVX2, FMA, BMI1/2, LZCNT or MOVBE. The run was done by that server's administrator;
the import trace below was read here.

**Expected:** the app starts and reads a VCF. **Got:** an illegal instruction (exit 132) at the import of polars, and,
once that was replaced, at the import of polars-bio.

- `polars[rtcompat]==2.1.0` runs there as published. Polars ships a second runtime for such CPUs.
- polars-bio has no such variant. Its PyPI wheels are built with `-Ctarget-cpu=skylake`; its own
  `bioconda-recipe/README.md` calls that wrong for a redistributable package.
- The source is fine: the 0.38.0 sdist built with `RUSTFLAGS="-Ctarget-cpu=x86-64-v2"` (Rust 1.95.0, cmake needed for
  HDF5, about 35 minutes with 6 jobs) imported and ran one `pb.overlap` there. Reading or writing a VCF with that build
  was not tried. The build was then removed: the owner wants no locally built library laid over our lock.

**An illegal instruction is not an exception.** The kernel ends the process, so `try: import polars_bio` / `except
ImportError` cannot catch it. A guard has to read the CPU's flags before the import, as `polars/_cpu_check.py` does.

**Who imports polars_bio in our environment**, all at module top unless noted:

| Where | Reached by |
|---|---|
| `just_vcf/loaders/vcf.py:36-37`, `just_vcf/coverage.py:57` | `import just_vcf` (coverage, from `__init__`) |
| `just_prs/vcf.py:9` (just-prs) | `import just_prs` (`__init__` → `normalize` → `vcf`) |
| `reflex_mui_datagrid/polars_bio_utils.py:15` (reflex-mui-datagrid) | `import reflex_mui_datagrid`, inside `except ImportError` |
| our `annotation/vcf_export_logic.py:13` | our CLI and Dagster definitions; we will take the import from you |

So an import of yours under a name of its own, with ours pointed at it, is not enough by itself: just-prs and the
datagrid still load `polars_bio` by that name and the process still ends. Either the module called `polars_bio` in the
environment is one that runs on such a CPU, or those two change as well. Neither has been told yet; we can write to both
once you say which form it takes.

**Upstream.** A search of biodatageeks/polars-bio's issues for AVX2 found nothing on 2026-12-15. We filed nothing there,
since you keep the polars-bio ledger.

**Meanwhile, here:** polars' compat runtime is ours to add. Note for yours: when that runtime is installed polars
prefers it on every machine, fast CPUs included, unless `POLARS_PREFER_PKG=32` is set (`polars/_plr.py`,
`default_prefer`). Our server stays down until a polars-bio that runs there is on PyPI. The administrator will run any
published version or commit on that CPU and report back through us.
