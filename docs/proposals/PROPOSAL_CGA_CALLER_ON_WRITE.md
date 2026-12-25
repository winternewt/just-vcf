# Proposal: what a CGAPipeline VCF keeps when it is written out and loaded again

By the lead's builder for RM377 (4), 2026-12-25, for the lead to put to the person. Both fixes change the written
contract, and each has a real drawback, so this is a fork, not a build.

## What happens today

Reproduced on synthetic rows (the whole-genome CGAPipeline fixture of `tests/test_load_cgi_vcf.py`: 1,000,010 calls
over 22 autosomes and one no-called span), loaded, written with `write_vcf`, loaded again:

| | First load | Written with `blocks=False`, reloaded | Written with `blocks=True`, reloaded |
|---|---|---|---|
| `format_id` | `vcf_cgi` | `vcf` | `vcf` |
| `caller` | `CGAPipeline` | null | null |
| `callset_type` | `wgs` | `wgs` | `wgs` |
| `absence_means` | `reference` | `weak_reference` | `blocks` |
| blocks | 1 (`no_call`) | 0 | 1 |
| GL of a call | `-4.0,0,-4.0` (read as GL / 10) | `-4.0,0,-4.0` | `-4.0,0,-4.0` |

The `blocks=True` column is read from the code, not run (the block's REF base needs a resolved facet, and the fixture's
200 Mb contigs are too large for a test store): `write_vcf` writes the no-call span as a `./.` record with `END`, and
`callset.absence_means` gives `blocks` to any facet with blocks of its own whose caller is not CGAPipeline.

The written header carries `##source=just-vcf <version>`, `##just_vcf_format_id=vcf_cgi` and the other `##just_vcf_*`
lines, but `load` reads none of the `##just_vcf_*` lines, and `detect_source` finds no caller in `##source=just-vcf`.
So the reload loses what only the caller line switched on (`loading.py`): `REFERENCE_BY_OMISSION_CALLERS` (silence is a
reference call on a whole genome) and the GL ÷ 10 reading. The phase-set description (`source._CALLER_PHASE_SETS`)
only reads a `PS` declaration as the caller's own, which the written header no longer has anyway.

**What the status quo costs.** With `blocks=True` the reload is weaker, never false: every position outside the one
no-call block reads as unknown, so a whole genome reloads as knowing nothing but its variant rows. With `blocks=False`
the silence that was CGAPipeline's reference call reads as a whole genome's weak silence (weaker), but the no-called
span is not written, so its positions reload as weak reference where the first load read them as no call (stronger
than the caller said; any whole-genome VCF written with `blocks=False` has this, CGA's or not). The caller's name is
gone from the facet either way (charter 6).

## Option A: write CGAPipeline's caller line beside just-vcf's own

Write `##source=CGAPipeline_<caller_version>` after `##source=just-vcf …` when the facet's caller is CGAPipeline.
`detect_source` reads it as today, so the reload gets `caller = CGAPipeline` and, on whole-genome rows,
`absence_means = reference`.

Costs:

- **GL is divided by ten a second time.** The caller line turns on the GL ÷ 10 reading, and the written GL is already
  log10: `-4.0` reloads as `-0.4`, likelihoods ten times flatter than the caller wrote. That is a false value, so A
  needs one of two repairs, each with its own cost:
  - A1: write GL back in phred units (× 10) for such a facet. Every other reader of the file (bcftools, GATK, a
    consumer) then reads a GL that VCF says is log10 as log10: the file carries CGA's quirk on to tools that never
    knew it.
  - A2: skip the ÷ 10 when `##source=just-vcf` stands in the header too. The GL rule then depends on two lines and their
    combination, and a CGA file that a user ran through just-vcf and then through another tool that keeps headers
    would be read by the second rule wherever the line survived.
- **The written file says CGAPipeline wrote it.** Another tool that reads `##source` takes the export for CGA's own
  output, though rows may have been filtered, resolved, normalized or lifted on the way (`derived_from` is written,
  but no other tool reads it).
- **`format_id` stays `vcf`** unless `##center=Complete Genomics` is written too, which says more again about a file
  CGA never made.

## Option B: write a `##just_vcf_absence_means=` line, read by `load`

Write `##just_vcf_absence_means=reference` (and, for the facet's provenance, `##just_vcf_caller=CGAPipeline` with its
version) when the facet's `absence_means` is `reference`. `load` reads the absence line and sets `absence_means` from it
where its own rule would (whole-genome rows, RM4), and the caller line for the facet's `caller` alone, switching no
rule on.

Costs:

- **Any file can carry the line.** A hand-edited header, or another tool's, can claim that its silence is a reference
  call, and `load` would believe it on whole-genome rows. This is the first `##just_vcf_*` line `load` would read; today
  they are written for people only. (`##source=CGAPipeline_` is no harder to forge, and is trusted today: any VCF that
  writes it gets reference-by-omission and GL ÷ 10. The difference is that B's line names the semantics directly, for
  any producer, where CGA's line names one vendor's known behaviour.)
- **A new contract line**, written and read, which the format registry, SCHEMA and the writer's docs must state, and
  which a later change of `absence_means`' vocabulary must keep reading (add, never redefine).
- **No other tool reads it**: to bcftools or GATK the file is still a plain whole-genome VCF.

GL stays as written: log10, read as log10 on reload, by just-vcf and by every other tool.

## Conditions both options share

Either line may only be written where the written file's silence still is a reference call:

- **every block is written.** With `blocks=False` the no-called spans are not written, and a reload that reads silence as
  a reference call would read them as reference calls: false. So the line goes only with `blocks=True`, and only where
  no block is left out as `block_ref_unread`.
- **no row is left out.** `write_vcf(resolved_only=True)` skips unwritable rows, and their positions would reload as
  reference calls. A `Loaded` the user filtered before writing cannot be told from a whole one; the reload's own
  whole-genome test (RM4) catches a region cut away, not rows dropped inside it. That residue is the same for A and B,
  and is the strongest argument for leaving it as it is.

## Recommendation

**B, with both conditions**, if the person wants the reload to keep the claim. It keeps every value honest: the GL is
read as written, and the claim is just-vcf's own, about just-vcf's own export, in just-vcf's own namespace. A puts a
false GL or a non-conformant one into the round trip, and makes the export claim a vendor's authorship. Its forgery
risk is the one the CGA caller line already carries.

If a filtered `Loaded` written out and reloaded claiming reference calls over the rows the user dropped is not a risk
the person accepts, the status quo is the honest choice: weaker on reload, never stronger, once the `blocks=False`
case above is fixed apart (the no-called span reloading as weak reference, which is a separate, smaller item).
