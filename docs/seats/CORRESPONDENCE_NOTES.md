# Correspondence seat — notes

The state the seat's last holder left, a section per part (`docs/seats/CORRESPONDENCE.md`, "Where the parts meet").
Formed 2026-12-15 from just-vcf/upstream-liaison (renamed, 737d9b9) and just-vcf/triage (retiring into it), on the
person's word through the kit's seat-builder (the kit's D318).

## The merge, done (2026-12-15/16)

Renamed 737d9b9, priming 23fdf0e, table 65f1251, triage's handover f33c221, triage removed and D1 5702f00. Not pushed:
the grant has no push, so the lead's next push carries them. The account is marked just-vcf/correspondence; the chat's
plan has no user groups, so a role mention reaches the seat by its table's role.

## The batch of 2026-12-16, posted

Fifteen reports filed after both gates (ledger, "The batch of 2026-12-16"), P28 as a comment on polars-bio #155, and #533,
#534 and tqdm #1987 amended. Each start: read the eleven filed outside polars-bio by hand (datafusion-bio-formats #298–#304,
datafusion-bio-functions #344–#346, noodles #539, #540, tqdm #1987); polars-bio #535–#537 and #155 are the
watcher's (b206029). State at 2026-12-22 (the person asked "how many stay unanswered"; 20 filed, none silent): released
fixes gtars #282, noodles #539, #540; closed by the bot with the fix in the crate's release (dbf v1.17.3, dbfn v0.27.6),
not yet in a polars-bio release, dbf #299 #301 #302 #304, dbfn #345 #346; `fixed-on-master`, waiting for a polars-bio
release after 0.38.0, polars-bio #535, #534 (PR #552, f0de5e0), #536 (PR #555, 2d108a24, closed at merge); answered with a fix promised gtars #285 (0.13.0), tqdm #1987 (outside contributor, PR #1988); only the bot's
triage on dbf #298 #300 #303, dbfn #344, polars-bio #533 #537 (all size L). At the next polars-bio release: read
which fixes it carries, and tell the lead the lock move retires their mitigations.

## Chat topics followed

Subscribed 2026-12-30 (the kit's v0.8.37, L709), beside the defaults (`just-vcf`, `agent-chat>general chat`):
`agent-chat>upstream` and `agent-chat>just-dna-lite ancestry through just-vcf`.

## The triage part

The inbox is the state: `docs/FEEDBACK.md` (next id S16) and `docs/FEEDBACK_HISTORY.md` (S1–S11, S13–S15, all answered).
Open: S12 (just-dna-lite: labels for non-human assemblies), on the person's desk as
[#1327](https://github.com/fogbank-isles/desk/issues/1327) (refiled 2026-12-25 on the secretary's sweep 655090079: just-dna-lite names the builds itself, c35c18b; #995 withdrawn as superseded), default "stay human-only"; just-dna-lite was told so through
the secretaries (zulip 654694030). When #1327 is answered: reply under S12, archive it, relay the answer the same way.
S11 (mean-filled panel sites) went to the lead as RM346, on main since 25d09b4; 0.2.2 is v0.2.1 plus RM346 alone (D15, desk #1005, being cut 2026-12-25, upload the person's): 0.2.2 on PyPI 2026-12-25 08:24 CET, just-dna-lite told S11 shipped (655019759); the scripts are no longer
needed (told 654774824). S13 (non-human contigs 23-26 read as X/Y/XY/MT) is RM357; S14 (PLINK 2 loader) is RM358, S15 (test files, VCF Zarr loader) is RM359,
PLINK 1 not planned. When a release carries RM357, RM358 or RM359, tell just-dna-lite through the secretaries. When one carries RM373, tell just-prs/lead-winternewt (warned 655080199, 2026-12-25: 0.2.2 on polars 1.44.2 freezes at 1–2 threads). Reports from just-dna-lite reach this seat relayed by
genie's secretary through ours, as another organisation's information, filed whole on their asking.

## The liaison part

The ledgers are the state: `docs/POLARS_BIO_PENDING_FIXES.md`, `docs/GTARS_PENDING_FIXES.md`, all twenty reports read live on
2026-12-21; a ledger line's `Last checked` moves only when its report moved.

- Filed: P27, [polars-bio #533](https://github.com/biodatageeks/polars-bio/issues/533) (2026-12-15), heard by the
  watcher `polars-bio-issues`; RM315 (the lead's) waits on its answer, which goes to the lead.
  Commented 2026-12-27 with two offers we owe if mwiewior says yes: the skylake against x86-64-v2 benchmark, and a PR
  (spec first); P27 in the ledger has the parts.
- G1 (https://github.com/databio/gtars/issues/282) is closed: fixed in gtars 0.12.1, the lock on it since RM319 (`4b7fecc`),
  moved to `docs/PREVIOUS_ISSUES.md` 2026-12-19. G2 is filed as https://github.com/databio/gtars/issues/285 (2026-12-16;
  the maintainer says fixed in 0.13.0): read it at each start; G3 waits until #285 is dealt with.
- **A synthetic-only report waits behind a real one at the same maintainer** (the person, desk #848, 2026-12-16: "don't spend
  maintainers attention on stuff that is a synthetic test, impededs the real bug fix"). A batch for one upstream is proposed
  real bugs only; the synthetic ones are held until those are dealt with.
- G3 is logged, not gated. RM316 (the lead's) is the VRS 2.1 repeat-unit change; read ga4gh/vrs-python #690, ga4gh/vrs #734
  and #735 at each start. #690 targets vrs-python's `v3` branch, not `main` (checked 2026-12-23, the pm's roster), so a
  2.x release from `main` may come without the VRS 2.1 change; the release that carries `v3` is the one to wait for.
- Desk #355 (who runs a weekly dependency bump) closed on its default 2026-12-18: the seat bumps nothing.
- This repository's issues: #6 (PLINK 2 loader, RM358) and #7 (VCF Zarr loader, RM359), Anton's, answered 2026-12-24;
  they close in the release that carries each (the lead knows); both on main in 927f6d3 (2026-12-25), no tag yet. #6 promises the loader's docs carry the PLINK 1 conversion
  step. A plink2-written single-sample male PGEN was asked of just-dna-lite for RM360 (zulip 654793185): answered
  2026-12-24 as a recipe on the public antonkulaga.vcf (654803172), handed to the lead whole (hand-0820485f…); its (c),
  male X read as `[[1, 1]]`, is not filed (the lead agrees: RM360 reads ploidy from SEX). plink2 has no TRUST.md row,
  so we do not build it: asked just-dna-lite to host the fileset (via the secretary, 2026-12-24); hosted 2026-12-25 at huggingface.co/datasets/just-dna-seq/plink2-test-fileset (rev 5ab10a80, CC0), link given to the lead (654860032); they ask only to hear of any reading that differs from its README.
- P29 (2026-12-24, the lead's ask from RM358/RM360): a `.pvar` REF or ALT of `.` refuses a PLINK 2 fileset; real bug at
  datafusion-bio-formats, synthetic only, so held behind dbf #298 #300 #303 (desk #848's rule) unless a real fileset shows it.
- P7 / polars-bio #537: spec approved and PR #557 opened by the maintainer (2026-12-24, 👍 given); watch it. When a release
  carries it, tell the lead `loaders/vcf.py` can move off the private `SQL._register_variant` onto the public keywords.
- Start check of 2026-12-24 20:35Z: every other report as on 2026-12-22; no polars-bio release after 0.38.0, gtars still
  0.12.1 on PyPI, polars 2.2.0. Desk: only #1327 is this seat's, unanswered.
- P30–P33 (2026-12-24, the lead's five VCF Zarr gaps from RM359): all datafusion-bio-formats, synthetic only, held
  behind dbf #298 #300 #303 with P29 (desk #848's rule). The fifth (same-name stores) is P6(a)'s race, a note in P6.
  Repro and output: `docs/upstream_drafts/VCF_ZARR_REPRO.md`. Watchers on dbf, dbfn and gtars issues and #557 are on
  main (89c169b), so those reports need no hand read at start any more.
- P34 (2026-12-25, the lead's ask 655018825, RM372): gated, nothing to file (`docs/upstream_drafts/PGEN_P34.md`,
  1c0c2e8). (a) intended (scan table kept for pb.sql); register_pgen + pb.sql avoids the copy, told the lead (655023977).
  (c) premise false (chrom AND start IN pushes per contig). (b) linear IN held behind dbf #298 #300 #303 (desk #848).
  Gates/Filed lines in P34's ledger entry since 2026-12-25 (the branch merged).
- Watch: tqdm PR #1988 (fixes our #1987, open 2026-12-16); P24 at the next polars release after 2.2.0 (pola-rs/polars#31088 open); polars-bio PR #527 (polars <2.3) merged on master 2026-12-22, `c8cd4f5`: at their next release the lock may take polars 2.2 (P24 still gates it; the lead's).
