"""Lift a facet to another assembly through a chain file, as a derived facet (RM6, charter invariant 5).

`liftover(loaded, chain, reference)` returns a `Lifted`: the derived facet (`relation = liftover_to`,
the Cat-VRS term, `derived_from` the parent, which is never changed) and a report with one row per
parent row saying where it went or why it did not. The rules are in docs/SCHEMA.md ("Lifting"); in
short:

1. **The chain is checked against both assemblies first.** A chain header states each contig's size
   on both sides (`tSize`, `qSize`). The source sizes must equal the collection the parent's REF was
   read from, the target sizes the target collection, contig by contig through `canonical_chrom` and,
   for a GRCh37/38 scaffold, the names NCBI's assembly reports give it (`ReferenceStore.contigs_by_chrom`,
   F19: the chain's `chr1_KI270706v1_random` meets the store's `KI270706.1` where the sizes agree). A
   primary contig (1-22, X, Y) that differs refuses the lift: the chain is for another assembly. Any
   other contig that differs leaves its rows unlifted, counted (UCSC hg19's chrM, 16,571 bases,
   against GRCh37's rCRS MT).
2. **Positions.** A row's REF span must lie inside one ungapped block, and inside no block with
   another target (chains that overlap on the source side with different targets make a position's
   target ambiguous; blocks repeating one mapping count once, F14).
   Otherwise it is unlifted: no block at all, a span that crosses a block edge, or more than one
   target. **Across a gap of one chain** (2b) a sequence row still lifts where its first and last
   bases lie in blocks and one chain holds every piece of the span a block covers (whichever other
   chain repeats some of those blocks, F14), every gap between has fewer than `GAP_LIMIT` bases on each side,
   and each ALT's change (the bases it changes, or for an indel in a repeat every place it could
   equally sit) lies inside one block. Its lifted span runs from the image of its first base to the
   image of its last; REF is read there, and each allele is the target's sequence there with that
   allele's change put in, so the change against the source is the same change against the target
   and the gap's own bases are the target's in every allele. Otherwise `split_across_chains`,
   `gap_in_change` or `gap_too_large`.
   **An indel in a repeat the assemblies differ in** (2c, RM335) is judged by sequences, not carried:
   where a gap of one chain, read as a change of its own against the source and rolled through the
   repeat like any indel, shares a place to sit with the row's indel (source `TTTT`, target `TTTTT`,
   the person `G>GT`), carrying the change would add the person's extra `T` to the target's. Each
   allele's haplotype over a window holding both is compared with the target's bases there: equal to
   REF's keeps the row, equal to an ALT's swaps it (here: the person's five Ts are the target's REF),
   equal to none adds the target's sequence as REF before every allele (RM352), and a window no one chain
   maps, or holding an `N`, leaves it behind as `gap_in_change`; the lifted alleles are those haplotypes on
   the target, trimmed as `normalize` trims (`_place_repeat`).
3. **Alleles.** On a minus-strand block every allele is reverse-complemented. An indel whose alleles
   all start with one base (VCF's padding base) then has that base at their end instead, so it is
   re-anchored: the base is dropped from every allele and the target's base before the lifted span
   is put in front, which moves the row one base left. The indel is not left-aligned on the target
   here; `normalize` on the lifted facet does that.
   REF is then read from the target sequence over the lifted span (charter 10: never carried over).
   Where it equals the parent's REF the row keeps its alleles; where it equals one of the ALTs, REF
   and that ALT swap and the genotype indices follow (`bcftools +liftover`'s and Picard's swap);
   where it equals none, it is added as REF, the row's own REF and ALTs kept after it as ALTs and every genotype
   index one higher (RM352: `G>C` 0/1 on a target `A` is `A>G,C` 1/2), unless it holds an `N` or the row has no
   sequence ALT (`ref_mismatch_after_lift`). "The parent's REF" is
   `ref`, the bases read from the source assembly: a row whose source REF contradicts them
   (`ref_check = mismatch`) is not lifted at all (`source_ref_mismatch`), and one whose source REF
   states no base (`unstated`: a copy-number caller's `N`, F23) lifts as a `match` row does when no
   ALT is a sequence allele (a symbolic SV, a segment, no ALT). One with a sequence ALT stays behind
   (`source_ref_unstated`): that ALT was spelled against the `N`, so comparing the target's base with
   it, swapping and re-indexing the genotype would set an allele the source never placed against a
   base (`N` → `G`, `0/0`, over `A` where the target reads `G`, would lift as `G` → `A`, `1/1`).
   **A reference call over a base the target writes otherwise** (3a, RM355, D9): a single-base `0/0` record
   with no ALT left as `ref_mismatch_after_lift` is the variant the call implies on the target, REF the
   target's base, ALT the source's, every haplotype that ALT, marked `evidence_basis = ref_block`
   (`_derived_sites`); the report says `lift_derived`. A `0/0` naming an ALT the target's base is not gains the
   target's REF (RM352, above) and is marked `ref_block` alike, `lift_ref_added` and `lift_derived` both.
   **Silence over a base the target writes otherwise** (3b, RM367, D13): where a whole-genome VCF's silence reads as
   reference (`absence_support`, never forced), every base no row and no block covers is the source's base; where the
   target writes another, `from_silence=True` writes the variant a block there would give (`_silent_blocks`, lifted
   as `ref` blocks are by `_silence_derived`), at the ploidy of the calls either side, marked
   `evidence_basis = inferred_from_silence`, with no GQ or depth; off (the default) those bases are counted in
   `Lifted.silence` and one warning. A facet whose silence does not read as reference is refused when asked
   (`SilenceNotReferenceError`).
4. **Blocks.** A reference or no-call block's span is cut wherever the chain's mapping changes
   (the same axis as step 2): each piece inside one block with one target lifts, with the block's
   `kind`, `gq`, `dp_min` and `gl` unchanged; the pieces in no block, in more than one target, or on
   a target contig the collection lacks stay behind, counted in bases. A block that maps whole to one
   interval lifts whole; one crossing a chain gap or edge becomes several blocks, never one stretched
   over the gap. A `ref` piece is cut again at each base where the target's base (complemented on a
   minus strand) is not the source's: the block called the source's base there (RM335), so the person carries
   a variant on the target, written as a `calls` row, REF the target's base, ALT the source's, at the block's
   ploidy, `evidence_basis = ref_block` (RM355, D9); where the ploidy is unknown or a base is not ACGT the base
   stays behind as `ref_mismatch_after_lift`, counted. A `no_call` piece claims no base and lifts whole. A piece on a minus-strand block or another contig lifts like a row does (a block has
   no allele to complement). The frame keeps no block REF: an export reads it from the target
   (`write_vcf(..., blocks=True)` reads `ref_seqcol_digest`, which is the target's).
5. **Symbolic SVs** (`<DEL>`, `<DUP>`, `<INV>`, `<CNV>`, `<CNn>`, `<INS>`, subtypes included, every
   ALT of the row one of them) and copy-number segments (no ALT, an `end_pos` past REF): POS and
   `end_pos` are lifted as two points, independently, and the row is kept only where both land, on
   one target contig and strand, in their order, with a length (`end_pos - pos`) within
   `SV_LENGTH_TOLERANCE` of the source's (liftoverSV's rule). On a minus-strand block the event's
   image is reversed: a padded SV's new POS is the target's base before the image of END, a segment's
   the image of END itself. REF (one base) is read from the target there, and on a plus-strand block
   must equal the source's. The ALTs stay as written; `cipos` and `ciend` carry, mirrored and swapped
   on a minus-strand block. `svlen` carries on an `<INS>` (inserted bases, which no reference holds)
   and on every allele where the lifted extent kept its length; where the length changed (inside the
   tolerance) a deletion's, duplication's, inversion's or copy-number allele's stated length counted
   source reference bases the target does not span, and is withheld, counted, never recomputed from the
   lifted `end_pos`.
6. **Breakends** (`t[p[`, `t]p]`, `]p]t`, `[p[t`, single `t.`/`.t`): POS lifts as one base and the
   mate position inside each ALT through the same chain, on whatever contig it names; the ALT is
   rewritten with the mate as the target collection names it. An end landing on a minus-strand block
   flips the side it keeps (`breakends.turned`): the record's flip moves `t`, reverse-complemented,
   across the brackets, the mate's turns them. REF, the target's base at the new POS, must equal the
   source's (complemented on a minus block). A mate on the record's own source contig must land on
   its target contig, in the order the strand gives, at a distance within `SV_LENGTH_TOLERANCE`
   (liftoverSV's checks). `cipos` mirrors with POS's strand and `ciend` with the mate's; they never
   swap, since POS stays POS. A mate in angle brackets (`C[<ctg1>:7[`, VCF 4.3 §5.4.2) is a contig of
   the `##assembly` file, not of the reference: no chain moves it, so it is kept as written, and the
   form turns by POS's strand alone (`breakends.turned` with the mate on a plus strand), `ciend` as it was.
7. **Withheld in this slice**, each counted: a minus-strand indel or SV whose new anchor would be
   before the target contig's first base, breakend ALTs that are none of the forms or sit beside
   another kind of allele, other symbolic alleles, a `*` with no sequence ALT beside it, and rows
   flagged as one record of a pre-split site. A `*` beside a sequence ALT is carried in its slot as it
   is: never complemented, re-anchored or compared with the target, and no length or padding base of
   its own (RM354).

A lifted row's `source_ref`, `ref_check`, `source_gt` and VRS ids are null, and so are a sequence row's
`cipos` and `ciend`: they described the source's representation on the source assembly (an SV's
intervals are about its two ends, which step 5 places, so they carry). `gl`, `gp` and `ad` stay indexed over
`source_alleles`, never reordered (SCHEMA.md Decision 2), and give no value for a REF the lift added, whose slots
`write_vcf` writes missing; such a row's per-ALT columns gain a missing first slot and its dosage is withheld. A
swapped row's `dosage` counted the other allele,
so it is the ploidy its genotype shows less that count where the row has one ALT, and withheld otherwise (RM353:
no ploidy is assumed). Withheld too are its `alt_copy_numbers` (INFO CN, one per ALT), its `sv_claim`
(INFO SVCLAIM, one per ALT) and its `svlen` (INFO SVLEN, one per ALT): the swapped ALT's slot now holds
the old REF, whose copy number, claim and length the source did not state. Re-mint ids on the target with `mint_vrs_ids`.

Coordinates: `pos` is 1-based; chains and the store are 0-based half-open. `reference._span` converts
a row to the store's range and `_to_pos` converts a lifted start back, the only two places (charter 13).

Where positions come from is one seam (`_Positions`): here the chain's own blocks (`_ChainPositions`);
the test suite's second opinion (`tests/pyliftover_oracle.py`, D8) passes pyliftover's lookups instead (RM328),
and every step above after the placement is this module's code for both. Steps 2b and 2c and the cutting of
blocks read the chain's gaps from `Chain.blocks`, which `read_chain` fills here and pyliftover's own parse of
the file fills there (RM336).
"""

import gzip
import hashlib
import json
import logging
import math
import re
from collections import Counter
from collections.abc import Callable
from bisect import bisect_right
from itertools import accumulate, pairwise
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Protocol

import polars as pl
from pydantic import BaseModel, ConfigDict

from just_vcf import cache
from just_vcf.breakends import parse_breakend, turned
from just_vcf.callset import AbsenceReason, absence_support
from just_vcf.links import LIFTOVER_TO, derived_links
from just_vcf.loaders.vcf import FORMATS as VCF_FORMATS, _SV_LENGTH_TYPES
from just_vcf.loading import SPILL_ROW_GROUP, Loaded, cache_dir, canonical_batches, canonical_parts
from just_vcf.reference import PRIMARY, Contig, ReferenceMismatchError, ReferenceStore, _derive_array_alleles, _span, _store_for
from just_vcf.schema import (
    BLOCKS,
    BlockKind,
    CALLS,
    EXTRA,
    FACETS,
    SCHEMA_VERSION,
    AbsenceMeans,
    AssemblyLabelBasis,
    EvidenceBasis,
    ExtraDeclaration,
    RefCheck,
    VariantClass,
    array_row,
    array_row_unknown,
    calls_columns,
    calls_schema,
    canonical_chrom,
    empty,
    extra_declared,
    extra_lists_held,
    extra_lists_withheld,
    extra_per_allele,
    extra_per_genotype,
    extra_rebuilt,
    extra_unfit_warning,
    extra_withheld_warning,
    genotype_order,
    genotypes_shifted,
    unstated_sequence_alt,
)

logger = logging.getLogger(__name__)

LIFT_VERSION = 26
"""Part of the derived `facet_id`: bumped whenever the rule changes what `liftover` emits (3: a swapped
row's `alt_copy_numbers` withheld; 4: F19's scaffold aliases on the target; 5: schema 0.0.15's
`phase_set_ordinals` and `phase_set_qualities` carried, null with the phase on another contig;
6: the lifted facet's `reference` is null, since it named the source's file; 7: schema 0.0.19's `hq` carried;
8: the `blocks` frame lifted; 9: symbolic SVs and copy-number segments lifted by both ends; 10: on a
minus strand, a source SV with CIEND and no CIPOS gets `ciend = [0, 0]`, its precise POS, not null;
11: breakends lifted by both ends, the mate rewritten inside ALT and the brackets turned per strand;
12: a breakend whose mate is a contig of the `##assembly` file, `<ctg1>`, lifted by POS alone, the mate
kept as written; 13: a row whose source REF states no base, `ref_check = unstated`, with a sequence ALT
left behind as `source_ref_unstated`; 14: a sequence row whose REF span crosses a gap of one chain lifted,
REF read over the lifted span and each ALT's change carried into the target's sequence there; 15: such a
row judged by the chains that hold each piece of its span, not by the one block per mapping the axis kept,
so a chain repeating only part of another's blocks no longer leaves it `split_across_chains`; 16: schema
0.0.24's `sv_claim` carried, withheld on a swapped row as `alt_copy_numbers` is; 17: a chain holds a
span's piece when its abutting or overlapping blocks of the mapping cover it together, so blocks split
by a `size 0 0` gap line no longer leave a row `split_across_chains`, audit 16; 18: schema 0.0.25's
`svlen` carried on an `<INS>` and where the lift kept an SV's extent length, withheld on its other alleles
where it changed, and on a swapped row; 19: a row of a VCF facet with no `source_ref`, which `normalize`
or an earlier lift cleared, swaps and complements as a VCF row, no longer as an array row whose ALTs are
derived again from the genotype (audit 20: a no-call, or a hom-ref call on a minus strand, lost its ALT);
20: schema 0.0.27's `source_ref_read` routes a row as an array row or a stated one, so a moved row of a
non-VCF format that states its REF (Color, CGI, the CASAVA, SOAPsnp and Big Y tables, Nirvana, the
key=value table) swaps as stated, RM314); 21: an indel whose room in a repeat meets a gap of one chain judged
by its haplotypes against the target's sequence, swapped, or left behind as `gap_in_change`, where it was
carried across and stated the person's difference on top of the assemblies' own (RM335); 22: a lifted `ref`
block cut at each base the target writes otherwise than the source, that base left behind as
`ref_mismatch_after_lift` (RM335); 23: a single-base row, or a block's base, in a gap of exactly one base on both
sides of one chain read as aligned, at the offset of the blocks either side, and its REF compared as on any row,
where it was `no_chain_block` (RM351); 24: a `ref` block's base, or a single-base `0/0` record with no ALT,
where the target writes another base lifts as the variant the reference call implies there, REF the target's
base, ALT the source's, marked `evidence_basis = ref_block`, where it was left behind as `ref_mismatch_after_lift`
(RM355, D9); 25: a swapped row's dosage carried as the genotype's ploidy less it, for one
ALT, where it was withheld on every swapped row (RM353); a `*` beside a sequence ALT carried as it is, where the row was
`allele_not_sequence` (RM354); a target REF that is none of a row's alleles added as REF, every allele kept as an ALT,
where the row was `ref_mismatch_after_lift`, or `gap_in_change` for an indel in a repeat (RM352); each built as 24
beside RM355's 24, and merged after it, where a `0/0` naming an ALT that gains the target's REF is marked
`evidence_basis = ref_block`, as step 3a marks a reference call re-spelled; 26: a whole-genome VCF's silence
where the target writes another base is counted, passed over in a warning and `Lifted.silence`, or, asked for with
`from_silence=True`, written as the variant D9 writes from a block, marked `evidence_basis = inferred_from_silence`,
but never on a target base the chain reaches from two source regions (RM367, D13; schema 0.0.30).
How `liftover` carries `calls.extra` (keep_fields) is no bump: `keep_fields` does not enter `facet_id`,
so neither does what a step does with it (RM312's per-allele lists changed it without one); the spill's
key covers it instead (the declarations and `EXTRA_RULE` are in its key)."""

EXTRA_RULE = 2
"""How a swapped row carries `calls.extra`, in a lift spill's key wherever the input carries declared
fields, so a generation an earlier rule wrote for the same input is not reused (`LIFT_VERSION` stays, as
it names the derived facet): 1 (RM312, keyed by the declarations alone) carried Number A and R lists per
allele and withheld every G list; 2 (RM313) reorders a FORMAT G list by the swap's genotype permutation.
A lift without `extra` is keyed as before."""

RELATION = LIFTOVER_TO
"""The derived facet's `relation`: the Cat-VRS term, verbatim (charter, GA4GH from the start)."""

UNLIFTED_REASONS: frozenset[str] = frozenset(
    {
        # What the parent row is.
        "ref_unread",
        "source_ref_mismatch",
        "source_ref_unstated",
        "allele_not_sequence",
        "split_flagged",
        # What the chain says about its position.
        "contig_not_in_chain",
        "chain_contig_mismatch",
        "no_chain_block",
        "split_across_blocks",
        "multiple_targets",
        "target_contig_unmatched",
        # A span across a gap of one chain (step 2b).
        "split_across_chains",
        "gap_in_change",
        "gap_too_large",
        # What the target says about its alleles.
        "indel_minus_strand",
        "ref_mismatch_after_lift",
        # Symbolic SVs (step 5).
        "sv_end_unlifted",
        "sv_ends_apart",
        "sv_ends_reversed",
        "sv_length_changed",
        # Breakends (step 6).
        "breakend_not_lifted",
        "breakend_mate_not_lifted",
        "breakend_ends_apart",
        "breakend_ends_reversed",
        "breakend_distance_changed",
    }
)
"""Why a parent row is not in the lifted facet; the report's `lift_reason`. An open vocabulary (str)."""

REASON_TEXT: dict[str, str] = {
    "ref_unread": "REF was not read from the source assembly (resolve_ref left it unread)",
    "source_ref_mismatch": "the source REF disagrees with the source assembly (ref_check mismatch)",
    "source_ref_unstated": "the source REF states no base (ref_check unstated) and an ALT is a base sequence, spelled against that N",
    "allele_not_sequence": (
        "an allele that is not a base sequence and no symbolic SV the lift reads (`*` with no sequence ALT beside it, `<*>`, `<TRA>`, "
        "a symbolic SV beside a sequence ALT), "
        "or an SV or segment whose REF is longer than its one padding base"
    ),
    "split_flagged": "flagged as one record of a pre-split site (RM270); run rejoin_split first",
    "contig_not_in_chain": "a contig the chain does not cover",
    "chain_contig_mismatch": "a contig whose size in the chain differs from the source assembly's",
    "no_chain_block": (
        "no chain block covers it (a gap in the alignment; a single-base row or a block's base in a gap of exactly one base "
        "on both sides of one chain is read as aligned, RM351)"
    ),
    "split_across_blocks": "its REF span runs off a chain block: its first or last base is in no block (a gap's source-only bases, or past the chain's end)",
    "split_across_chains": "no one chain holds every block-covered piece of its REF span: its ends lie in blocks of different chains (another alignment, target contig or strand), or it crosses a block of another chain",
    "gap_in_change": (
        "its REF span crosses a gap of one chain inside the bases an allele changes, or where an indel in a repeat could equally be placed, "
        "so the change has no one place on the target; or an indel's repeat holds a gap of one chain where it could equally sit, "
        "and no one chain maps the window over the repeat, or the target's sequence there holds an N (RM335, RM352)"
    ),
    "gap_too_large": "its REF span crosses a gap of one chain of GAP_LIMIT bases or more on either side",
    "multiple_targets": "it lies in more than one chain block (overlapping chains), so its target is ambiguous",
    "target_contig_unmatched": "the chain's target contig is not in the target collection, or its size differs",
    "indel_minus_strand": "an indel or SV on a minus-strand block lifted to the target contig's first base, with no base before it to anchor on",
    "ref_mismatch_after_lift": (
        "the target's REF equals none of the row's alleles and cannot be added as REF (it holds an N, or the row has no "
        "sequence ALT, RM352) nor read as a reference call a variant is derived from (RM355), or an SV's or breakend's "
        "padding base differs; for a reference block's base, the target's base is not the source's base the block called "
        "(RM335) and no variant could be derived there (the block's ploidy unknown, or a base not ACGT; RM355)"
    ),
    "breakend_not_lifted": (
        "a breakend ALT that is none of VCF's four forms or a single breakend (brackets that do not pair, bases other than ACGTN), "
        "a breakend beside another kind of allele, or a breakend whose REF is not one base"
    ),
    "breakend_mate_not_lifted": "a breakend whose mate position has no single chain target (no block, several, or a contig the chain or the target lacks)",
    "breakend_ends_apart": "a breakend whose mate is on its own source contig but lands on another target contig",
    "breakend_ends_reversed": "a breakend whose mate is on its own source contig and on one strand with it, but lands on the other side of it",
    "breakend_distance_changed": "a breakend whose mate is on its own source contig and lands at a distance differing by more than SV_LENGTH_TOLERANCE",
    "sv_end_unlifted": "an SV whose end_pos has no single chain target (no block, several, or a target contig the collection lacks)",
    "sv_ends_apart": "an SV whose POS and end_pos land on different target contigs or strands",
    "sv_ends_reversed": "an SV whose POS and end_pos land in reversed order on the target",
    "sv_length_changed": "an SV whose lifted length differs from the source's by more than SV_LENGTH_TOLERANCE",
}

SV_LENGTH_TOLERANCE = 0.05
"""How far a lifted SV's length (`end_pos - pos`) may differ from the source's, as a fraction of the
source's: kept where `|lifted - source| <= SV_LENGTH_TOLERANCE * source`. liftoverSV's rule and default
(`-p/--percent 0.05`, "difference max between both SVLENs < 5%"); Picard LiftoverVcf has none (the
whole POS..END interval must lift, `LIFTOVER_MIN_MATCH` 1.0), CrossMap rewrites END from the REF span.
A point SV (`<INS>`, length 0) must stay a point, which lifting one position always gives."""

GAP_LIMIT = 50
"""A sequence row whose REF span crosses a gap of one chain lifts only where every gap it crosses has
fewer than `GAP_LIMIT` bases on each side (`dt`, the source's own bases, and `dq`, the target's), else
`gap_too_large` (step 2b). The rule never puts a gap inside the change, so no size is forced by the
spelling: the gap's `dq` target bases go into every allele as the target's reference context, and its
`dt` source bases drop out of every allele. What the size bounds is how much sequence a lifted record
states that its source record never covered. No tool or chain fixes that number, so this is the
conservative reading, at the indel/SV boundary of VCF practice (a change of 50 bases or more is an SV):
a gap below it is an indel-sized difference between the assemblies, and the lifted record stays a small
variant. Measured 2026-11-03 on the chains in hand: one-sided gaps under 50 bases are 95% (`dt`) and 96%
(`dq`) of UCSC hg19ToHg38's, 81% and 94% of hg38ToHg19's, 96% and 98% of Ensembl GRCh38_to_GRCh37's,
97% and 98% of hs1ToHg38's; two-sided gaps 20-68%. bcftools +liftover's `--max-indel-inc` (250) bounds
another thing, how far it lets an indel's anchors drift while it realigns the indel through a gap."""

PARENT_COLUMNS_KEPT = ("ids", "phased", "phase_sets", "phase_set_kinds", "phase_set_ordinals", "phase_set_qualities", "gl", "gp", "dosage", "imputation_r2", "imputation_empirical_r2", "evidence_basis", "gq", "hq", "dp", "ad", "qual", "filters", "sample_filters", "split_signal")
"""`calls` columns a lifted row carries from its parent as they were (phase sets and dosage aside, below).
An imputation r² is carried on a swapped row too: the squared correlation of a dosage and the truth is
the same whichever allele the dosage counts."""

REPORT = pl.Schema(
    {
        **CALLS,
        "lift_chrom": pl.String,
        "lift_pos": pl.UInt32,
        "lift_strand": pl.String,
        "lift_swapped": pl.Boolean,
        "lift_ref_added": pl.Boolean,
        "lift_reason": pl.String,
        "lift_derived": pl.Boolean,
    }
)
"""`Lifted.report`: the parent's `calls` row, then where it went (`lift_chrom`, 1-based `lift_pos`,
the block's strand `+`/`-`, whether REF and an ALT swapped, whether the target's REF was added before the row's
alleles, RM352) or why not (`lift_reason`, null when lifted), and `lift_derived`: True where the lifted row is a
variant derived from the parent's reference call, a single-base `0/0` record with no ALT over a base the target
writes otherwise (RM355, D9), or a `0/0` record naming an ALT whose target REF was added (then `lift_ref_added`
is True too: RM352 built its alleles, and D9 marks it), False on any other lifted row, null where it did not lift. A
row derived from a block has no parent row here: it is counted in the warnings, and marked in the facet
(`evidence_basis = ref_block`)."""

BLOCK_REPORT = pl.Schema({"lift_reason": pl.String, "pieces": pl.UInt64, "bases": pl.UInt64})
"""What a lift left behind of the `blocks` frame: per reason, the pieces and the bases in them."""

_SEQUENCE = r"^[ACGTN]+$"
_STAR = "*"
"""VCF's allele missing because of an overlapping deletion (VCF 4.3 §1.6.1). It has no bases: beside a sequence
ALT it is carried in its slot as it is, never complemented, re-anchored or compared with the target (RM354)."""
_SV_ALLELE = rf"^<({'|'.join((*_SV_LENGTH_TYPES, 'INS'))})(:[^>]*)?>$"
"""A symbolic SV allele the lift reads: the loader's length types (`<DEL>`, `<DUP>`, `<INV>`, `<CNV>`,
`<CNn>`, subtypes included), whose extent is `end_pos`, and `<INS>`, a point at its anchor."""
_BREAKEND = r"[\[\]]|^\.[ACGTN]+$|^[ACGTN]+\.$"
"""A breakend allele (`N[2:123[`, `]2:123]N`) or a single breakend (`.N`, `N.`), as the row's ALT shows it."""
_LIFTABLE_BREAKEND = (
    r"^[ACGTN]+\[[^\[\]]+:\d+\[$|^[ACGTN]+\][^\[\]]+:\d+\]$|^\[[^\[\]]+:\d+\[[ACGTN]+$|^\][^\[\]]+:\d+\][ACGTN]+$|^\.[ACGTN]+$|^[ACGTN]+\.$"
)
"""A breakend ALT the lift reads: one of the four forms with brackets that pair, or a single breakend,
its bases ACGTN (`breakends.parse_breakend` reads the same)."""
_COMPLEMENT = (["A", "C", "G", "T"], ["T", "G", "C", "A"])
_BASE_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
_FAR = 1 << 40
"""An end past every contig, closing the last gap segment of a chain's source contig."""


class Lifted(BaseModel):
    """What `liftover` returns: the derived facet, and the fate of every parent row."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    loaded: Loaded
    """The lifted facet (`relation = liftover_to`)."""
    report: pl.LazyFrame
    """One row per parent `calls` row, in the parent's order, with `REPORT`'s columns: CrossMap's
    `.unmap` (the rows with a `lift_reason`) and bcftools' `--write-src` (the rows without) in one frame."""
    reasons: dict[str, int]
    """Unlifted rows per reason, sorted by reason."""
    block_reasons: dict[str, int] = {}
    """Bases of the parent's `blocks` left behind, per reason (the `UNLIFTED_REASONS` a position can
    have), sorted by reason. A block partly lifted counts only its unlifted part here."""
    silence: "SilenceRead | None" = None
    """What the parent's silence gave where the target writes another base (RM367, D13): the bases counted, and
    whether they were written as variants (`from_silence=True`) or passed over."""


class SilenceRead(BaseModel):
    """What `liftover` read from a facet's silence where the two assemblies differ (RM367, D13; docs/SCHEMA.md
    "Lifting", step 3b).

    A base no row and no block of the parent covers, on a contig it wrote calls on, that the target writes
    otherwise than the source: where the facet's silence reads as reference, the person has the source's base
    there, a variant on the target. `sites`, `no_ploidy` and `two_images` are counted only where it reads so; under
    any other `reason` they are None, not looked for (a gVCF states its reference in blocks, whose bases D9 derives)."""

    model_config = ConfigDict(frozen=True)

    reason: AbsenceReason
    """What the facet's silence says for an SNV (`absence_support`, never forced): `whole_genome_silence` or
    `omitted_called_reference` where it reads as reference."""
    recovered: bool
    """Whether `sites` were written as rows (`from_silence=True`), or passed over (the default)."""
    sites: int | None = None
    """Such bases with a ploidy to write them at (the calls either side agree on one): one-base, A, C, G or T on
    both assemblies."""
    no_ploidy: int | None = None
    """Such bases never written: the calls either side of the silence give two ploidies."""
    two_images: int | None = None
    """Such bases never written: the chain sends another source base to the same target base (two source regions
    aligned to one place), so the silence of one region says nothing of the person's base there. Not in `sites`."""


class SilenceNotReferenceError(ValueError):
    """`liftover(..., from_silence=True)` on a facet whose silence does not read as reference (RM367, D13): an
    array, an exome or panel, imputed content, a file filtered to one kind of variant, a gVCF (its blocks state
    its reference), or silence whose meaning is unknown. `reason` is `absence_support`'s, never forced."""

    def __init__(self, facet_id: str, reason: AbsenceReason) -> None:
        self.reason = reason
        super().__init__(
            f"facet {facet_id}: its silence does not read as reference ({reason.value}), so no variant is inferred from it; "
            "from_silence takes a whole-genome VCF without reference blocks, and force does not open it"
        )


@dataclass(frozen=True)
class Chain:
    """A chain file read into blocks, with each side's contig sizes."""

    name: str
    """The file's name (not its path: a path is a label, and can carry a person's name)."""
    sha256: str
    blocks: pl.DataFrame
    """One row per ungapped block: `t_chrom` (canonical), `t_start`, `t_end` (0-based half-open on the
    source), `q_chrom` (the target's name as the chain writes it), `q_start` (0-based on the chain's
    target strand), `q_size`, `q_minus`, `chain` (the chain's index in the file)."""
    source_sizes: dict[str, set[int]]
    """Source contig sizes by canonical name; more than one size means the chain contradicts itself."""
    target_sizes: dict[str, set[int]]
    """Target contig sizes by the chain's own names."""
    segments: dict[str, pl.DataFrame] = field(default_factory=dict, compare=False, repr=False)
    """`_segments` per source contig, filled as a lift asks for them: breakend mates lie on any contig,
    so one contig's axis is read once per lift rather than once per contig whose breakends point at it."""
    contig_blocks: dict[str, pl.DataFrame] = field(default_factory=dict, compare=False, repr=False)
    """`blocks` per source contig, filled as a lift asks for them, as `segments` is."""
    gap_bases: dict[str, pl.DataFrame] = field(default_factory=dict, compare=False, repr=False)
    """`_gap_bases` per source contig, filled as a lift asks for them, as `segments` is."""


BLOCK_COLUMNS = pl.Schema(
    {"block": pl.UInt32, "t_chrom": pl.String, "t_start": pl.Int64, "t_end": pl.Int64, "q_chrom": pl.String, "q_start": pl.Int64, "q_size": pl.Int64, "q_minus": pl.Boolean, "chain": pl.Int64}
)
"""`Chain.blocks`' columns."""


def _contig_blocks(chain: Chain, chrom: str) -> pl.DataFrame:
    """The chain's blocks on source contig `chrom`, filtered once per chain."""
    if chrom not in chain.contig_blocks:
        chain.contig_blocks[chrom] = chain.blocks.filter(pl.col("t_chrom") == chrom)
    return chain.contig_blocks[chrom]


def _contig_segments(chain: Chain, chrom: str) -> pl.DataFrame:
    """The chain's axis on source contig `chrom` (`_segments`), computed once per chain."""
    if chrom not in chain.segments:
        chain.segments[chrom] = _segments(_contig_blocks(chain, chrom))
    return chain.segments[chrom]


def _contig_gap_bases(chain: Chain, chrom: str) -> pl.DataFrame:
    """The chain's one-base gaps on source contig `chrom` (`_gap_bases`), computed once per chain."""
    if chrom not in chain.gap_bases:
        chain.gap_bases[chrom] = _gap_bases(_contig_blocks(chain, chrom), _contig_segments(chain, chrom))
    return chain.gap_bases[chrom]


class _Positions(Protocol):
    """Where a lift's positions come from (RM328): the chain's own blocks (`_ChainPositions`, `liftover`), or
    another reading of the chain (pyliftover's, in the test suite's oracle, `tests/pyliftover_oracle.py`, D8).
    Everything after the placement (the REF read on the target, the swap, the reasons, the derived facet) is
    the same code for both."""

    keyed: dict[str, object]
    """What the derived `facet_id` and the spill key carry beside `LIFT_VERSION`; empty for the chain's own,
    so its ids stay as they were."""
    spill_keyed: dict[str, object]
    """What the spill key alone carries besides (a library version the warnings name, say), so a run of
    another version is not handed an earlier run's warnings; it names no different facet."""
    step: str
    step_version: str
    note: str
    """Said in the first warning, after the chain's name and digest."""

    def covers(self, chrom: str) -> bool:
        """Whether the chain places anything on source contig `chrom`."""
        ...

    def place(self, rows: pl.DataFrame, chrom: str) -> pl.DataFrame:
        """`rows` (`_row`, `_s0`, `_e0`: a 0-based half-open REF span on source contig `chrom`) with each
        span's canonical target contig (`_q_chrom`), 0-based forward target start (`_q0`) and strand
        (`_minus`), or why it has none (`_reason2`): `multiple_targets` where any base has more than one
        target, none where every base has the same one mapping, `split_across_blocks` where some base has
        another or none (steps 2b and 2c read those from the chain's blocks), `no_chain_block` where none has
        one. The target contig is checked against the collection after (`_target_checked`)."""
        ...


@dataclass(frozen=True)
class _ChainPositions:
    """The chain's own blocks, read by `read_chain`: `liftover`'s positions."""

    chain: Chain
    keyed: dict[str, object] = field(default_factory=dict)
    spill_keyed: dict[str, object] = field(default_factory=dict)
    step: str = "liftover"
    step_version: str = str(LIFT_VERSION)
    note: str = ""

    def covers(self, chrom: str) -> bool:
        return not _contig_blocks(self.chain, chrom).is_empty()

    def place(self, rows: pl.DataFrame, chrom: str) -> pl.DataFrame:
        return _place(rows, _contig_blocks(self.chain, chrom), _contig_segments(self.chain, chrom))


def read_chain(path: Path | str) -> Chain:
    """Read a UCSC chain file (plain or gzipped, by magic bytes) into blocks. A UTF-8 BOM opening the
    text is dropped (RM298).

    The format: a header `chain score tName tSize tStrand tStart tEnd qName qSize qStrand qStart qEnd
    id`, then lines `size dt dq` and a last `size`. `t` is the source, `q` the target; `tStrand` is
    always `+`, and on a `-` chain the q coordinates count on the reverse strand.
    """
    path = Path(path)
    data = path.read_bytes()
    text = (gzip.decompress(data) if data[:2] == b"\x1f\x8b" else data).decode("utf-8-sig")
    columns: dict[str, list] = {name: [] for name in ("t_chrom", "t_start", "t_end", "q_chrom", "q_start", "q_size", "q_minus", "chain")}
    source_sizes: dict[str, set[int]] = {}
    target_sizes: dict[str, set[int]] = {}
    chain = -1
    t = q = 0
    t_chrom = q_chrom = ""
    q_size = 0
    q_minus = False
    for line in text.splitlines():
        parts = line.split()
        if not parts:
            continue
        if parts[0] == "chain":
            if len(parts) < 12 or parts[4] != "+":
                raise ValueError(f"{path.name}: not a chain header (or a source strand other than +): {line[:80]}")
            chain += 1
            t_chrom, q_chrom = canonical_chrom(parts[2]), parts[7]
            source_sizes.setdefault(t_chrom, set()).add(int(parts[3]))
            target_sizes.setdefault(q_chrom, set()).add(int(parts[8]))
            q_size, q_minus = int(parts[8]), parts[9] == "-"
            t, q = int(parts[5]), int(parts[10])
            continue
        size = int(parts[0])
        for name, value in zip(columns, (t_chrom, t, t + size, q_chrom, q, q_size, q_minus, chain)):
            columns[name].append(value)
        if len(parts) == 3:
            t += size + int(parts[1])
            q += size + int(parts[2])
    blocks = pl.DataFrame(columns, schema={name: dtype for name, dtype in BLOCK_COLUMNS.items() if name != "block"}).with_row_index("block")
    return Chain(name=path.name, sha256=hashlib.sha256(data).hexdigest(), blocks=blocks, source_sizes=source_sizes, target_sizes=target_sizes)


def _segments(blocks: pl.DataFrame) -> pl.DataFrame:
    """One source contig's axis cut where the set of targets changes: `seg_start`, how many distinct
    targets cover the segment (`depth`), a block giving it when exactly one does, and running counts of
    covered and multiply-covered segments, so a span over several segments is judged by two lookups.
    That block stands for its mapping only: where several blocks repeat the mapping it is any one of
    them, of any chain, and need not cover the whole segment, so a reader takes its offset, never its
    chain or extent (`_gap_plan` reads the chains from every block of the mapping, merged into runs).

    A target is a mapping, not a block: blocks with the same target contig, strand and offset
    (`q_start - t_start`) send every shared base to the same place, so they count once. Ensembl's
    GRCh38_to_GRCh37 chain lists every block twice, in two chains (F14); counting blocks would make
    the whole genome ambiguous.
    """
    keys = list(zip(blocks["q_chrom"], blocks["q_minus"], (blocks["q_start"] - blocks["t_start"])))
    ids = blocks["block"].to_list()
    events = sorted([(s, 1, i) for i, s in enumerate(blocks["t_start"])] + [(e, -1, i) for i, e in enumerate(blocks["t_end"])])
    starts, depths, singles = [0], [0], [None]
    active: dict[int, tuple] = {}
    index = 0
    while index < len(events):
        at = events[index][0]
        while index < len(events) and events[index][0] == at:
            _, step, i = events[index]
            if step == 1:
                active[i] = keys[i]
            else:
                active.pop(i, None)
            index += 1
        targets = {key: i for i, key in sorted(active.items())}
        depth = len(targets)
        single = next(iter(targets.values())) if depth == 1 else None
        if at == starts[-1]:
            depths[-1], singles[-1] = depth, single
            continue
        # A cut where the one target stays the same (overlapping blocks of one mapping) is no edge.
        previous = singles[-1]
        if depth == depths[-1] and (depth == 0 or (depth == 1 and keys[previous] == keys[single])):
            continue
        starts.append(at)
        depths.append(depth)
        singles.append(single)
    blocks_of = [None if i is None else ids[i] for i in singles]
    frame = pl.DataFrame({"seg_start": starts, "depth": depths, "seg_block": blocks_of}, schema={"seg_start": pl.Int64, "depth": pl.Int64, "seg_block": pl.UInt32})
    return frame.with_row_index("seg").with_columns(
        (pl.col("depth") >= 1).cast(pl.Int64).cum_sum().alias("covered_cum"),
        (pl.col("depth") >= 2).cast(pl.Int64).cum_sum().alias("multi_cum"),
    )


GAP_BASE_SCHEMA = pl.Schema({"g": pl.Int64, "gap_block": pl.UInt32, "gap_targets": pl.UInt32})
"""`_gap_bases`' columns: the base's 0-based source position, the block before it, how many mappings read it."""


def _gap_bases(blocks: pl.DataFrame, segments: pl.DataFrame) -> pl.DataFrame:
    """One source contig's bases that a chain leaves out as a gap of exactly one base on both sides (a `size 1 1`
    line: one source base, one target base, the blocks either side at one offset), and that no block of any chain
    covers (RM351). Such a base reads as aligned at that offset: `g`, its 0-based source position; `gap_block`, the
    block before it, whose offset it takes; `gap_targets`, how many mappings read it so (blocks that repeat a
    mapping count once, F14, as `_segments` counts them; more than one is `multiple_targets`).

    A base another chain's block covers is left to that block: in a net a chain nested in a gap says the gap's
    bases align elsewhere. The axis (`_segments`) is not changed, so steps 2b and 2c still see the gap: merging the
    blocks would change which indels meet it. bcftools +liftover reads such a gap so (`--max-snp-gap`, default 1);
    a longer equal gap is not read (docs/PROVENANCE.md)."""
    if blocks.is_empty():
        return pl.DataFrame(schema=GAP_BASE_SCHEMA)
    length = pl.col("t_end") - pl.col("t_start")
    found = (
        blocks.sort("chain", "block")
        .with_columns(pl.col("t_start").shift(-1).over("chain").alias("_t_next"), pl.col("q_start").shift(-1).over("chain").alias("_q_next"))
        .filter((pl.col("_t_next") - pl.col("t_end") == 1) & (pl.col("_q_next") - (pl.col("q_start") + length) == 1) & (length > 0))
        .select(
            pl.col("t_end").alias("g"),
            pl.col("block").alias("gap_block"),
            pl.struct("q_chrom", "q_minus", (pl.col("q_start") - pl.col("t_start")).alias("_offset")).alias("_mapping"),
        )
    )
    if found.is_empty():
        return pl.DataFrame(schema=GAP_BASE_SCHEMA)
    # Only a base in no block: its segment on the axis has depth 0.
    found = found.sort("g").join_asof(segments.select("seg_start", "depth"), left_on="g", right_on="seg_start", strategy="backward")
    return (
        found.filter(pl.col("depth") == 0)
        .group_by("g")
        .agg(pl.col("gap_block").min(), pl.col("_mapping").n_unique().cast(pl.UInt32).alias("gap_targets"))
        .sort("g")
        .select(GAP_BASE_SCHEMA.names())
        .cast(dict(GAP_BASE_SCHEMA))
    )


def _single_base(alts: pl.Expr) -> pl.Expr:
    """A row whose REF and every ALT are one base: what a one-base gap may lift (RM351). An indel anchored there
    is not one: where it goes in beside the gap is a question of the gap's bases, as in steps 2b and 2c."""
    return (pl.col("ref").str.len_chars() == 1) & alts.list.eval(pl.element().str.len_chars() == 1).list.all()


def _gap_base_placed(placed: pl.DataFrame, chain: Chain, chrom: str, counts: Counter[str]) -> pl.DataFrame:
    """Placed rows (`_place`) left as `no_chain_block` that are single-base rows on a one-base gap's base
    (`_gap_bases`): placed there at the offset of the blocks either side (RM351), or `multiple_targets` where
    two mappings read it. The target's REF is then read and compared as on any row (`_read_target`)."""
    gaps = _contig_gap_bases(chain, chrom)
    alts = pl.col("alts").fill_null(pl.lit([], dtype=CALLS["alts"]))
    open_ = ((pl.col("_reason2") == "no_chain_block") & _single_base(alts)).fill_null(False)
    if gaps.is_empty() or placed.filter(open_).is_empty():
        return placed
    blocks = _contig_blocks(chain, chrom).select(pl.col("block").alias("gap_block"), "t_start", "q_chrom", "q_start", "q_size", "q_minus")
    hits = (
        placed.filter(open_)
        .select("_row", "_s0")
        .join(gaps, left_on="_s0", right_on="g", how="inner")
        .join(blocks, on="gap_block", how="left")
    )
    if hits.is_empty():
        return placed
    offset = pl.col("_s0") - pl.col("t_start")
    q0 = pl.when(pl.col("q_minus")).then(pl.col("q_size") - (pl.col("q_start") + offset + 1)).otherwise(pl.col("q_start") + offset)
    names = {name: canonical_chrom(name) for name in hits["q_chrom"].drop_nulls().unique().to_list()}
    one = pl.col("gap_targets") == 1
    hits = hits.select(
        "_row",
        pl.when(one).then(None).otherwise(pl.lit("multiple_targets")).alias("_g_reason"),
        pl.when(one).then(pl.col("q_chrom").replace_strict(names, default=None, return_dtype=pl.String)).alias("_g_chrom"),
        pl.when(one).then(q0).alias("_g_q0"),
        pl.when(one).then(pl.col("q_minus")).alias("_g_minus"),
    )
    counts["gap_base_rows"] += hits.filter(pl.col("_g_reason").is_null()).height
    hit = pl.col("_g_q0").is_not_null() | pl.col("_g_reason").is_not_null()
    return (
        placed.join(hits, on="_row", how="left", maintain_order="left")
        .with_columns(
            pl.when(hit).then(pl.col("_g_reason")).otherwise(pl.col("_reason2")).alias("_reason2"),
            pl.when(hit).then(pl.col("_g_chrom")).otherwise(pl.col("_q_chrom")).alias("_q_chrom"),
            pl.when(hit).then(pl.col("_g_q0")).otherwise(pl.col("_q0")).alias("_q0"),
            pl.when(hit).then(pl.col("_g_minus")).otherwise(pl.col("_minus")).alias("_minus"),
        )
        .drop("_g_reason", "_g_chrom", "_g_q0", "_g_minus")
    )


def _to_pos(start: pl.Expr) -> pl.Expr:
    """A lifted 0-based start as a 1-based `pos` (charter 13: the way back from `reference._span`)."""
    return (start + 1).cast(pl.UInt32)


def _complement(allele: pl.Expr, minus: pl.Expr) -> pl.Expr:
    """An allele on the target strand: uppercase, and reverse-complemented on a minus-strand block."""
    upper = allele.str.to_uppercase()
    return pl.when(minus).then(upper.str.reverse().str.replace_many(*_COMPLEMENT)).otherwise(upper)


def _complement_list(alleles: pl.Expr, minus: pl.Expr) -> pl.Expr:
    upper = alleles.list.eval(pl.element().str.to_uppercase())
    flipped = alleles.list.eval(pl.element().str.to_uppercase().str.reverse().str.replace_many(*_COMPLEMENT))
    return pl.when(minus).then(flipped).otherwise(upper)


def liftover(
    loaded: Loaded,
    chain: Path | str | Chain,
    reference: "ReferenceStore | Path | str | None" = None,
    *,
    target: str | None = None,
    from_silence: bool = False,
) -> Lifted:
    """The facet lifted to another assembly through `chain`, as a derived facet, and a report of every row.

    `loaded` holds one facet whose REF `resolve_ref` read; `reference` is a store (or its directory;
    default the store at `reference_dir()`) holding that collection and the target. `target` names the
    target collection's digest; without it, the one collection whose contig sizes match the chain's
    target side on every primary contig is used, and anything else is refused. The input is not changed.

    `from_silence` (off by default; RM367, D13; docs/SCHEMA.md "Lifting", step 3b): where a whole-genome VCF
    without reference blocks writes nothing at a base the target writes otherwise, write the variant a block there
    would give (D9): REF the target's base, ALT the source's, homozygous at the ploidy of the calls either side,
    `evidence_basis = inferred_from_silence`, no `gq` or `dp`. Off, those bases are counted in `Lifted.silence` and
    one warning. Only where `absence_support` reads the facet's silence as reference for an SNV; anything else
    (an array, an exome, a panel, imputed content, a filtered file, a gVCF, unknown silence) is refused with
    `SilenceNotReferenceError`, which `force` does not open. One base only: a gap between the assemblies is not
    filled. A base the chain reaches from two source regions is never written (`SilenceRead.two_images`): the
    silence of one says nothing of the other.

    Measured on public GIAB HG002 (Illumina's 2014 HiSeq run, GATK 1.6's plain VCF, chr21 and chr22, GRCh37 to
    GRCh38), before that refusal: 919 rows. Inside both builds' confident regions 11 of 353 are false (3.1%): 342
    agree with GIAB's GRCh38 benchmark, 11 do not. 566 of the 919 are unjudged, outside a confident region, and 160
    of those 566 lie on a no-call or filtered reference block of the run's own gVCF, against 7 of the 353 judged.
    The false rate outside the confident regions is likely higher, and it is not measured. The refusal of bases two
    source regions reach takes out 96 rows, all unjudged, 93 of them on such a no-call or filtered block: 823 rows
    remain, the 353 judged unchanged, 470 unjudged, 67 of those on such a block. A row inferred from silence is as
    right as the caller's silence: filter on `evidence_basis` (INFO `JUST_VCF_EVIDENCE` in a written VCF) where that
    is not enough.
    """

    def chain_positions() -> tuple[Chain, _Positions]:
        read = chain if isinstance(chain, Chain) else read_chain(chain)
        return read, _ChainPositions(read)

    return _lift(loaded, chain_positions, reference, target, from_silence)


def _lift(
    loaded: Loaded,
    chain_positions: Callable[[], "tuple[Chain, _Positions]"],
    reference: "ReferenceStore | Path | str | None",
    target: str | None,
    from_silence: bool = False,
) -> Lifted:
    """`liftover`'s body, its positions from `chain_positions()`: the chain (whose name, digest and contig
    sizes check it against both assemblies) and where its positions come from (`_Positions`). It is called
    after the facet and the store are checked, so a bad facet is refused before a chain is read."""
    cache.sweep_stale(cache.LIFT_SPILL, _VERSIONS)
    parent = loaded.facets.collect()
    if parent.height != 1:
        raise ValueError(f"liftover takes one facet; this Loaded has {parent.height}")
    facet = parent.row(0, named=True)
    source_digest = facet["ref_seqcol_digest"]
    if source_digest is None:
        raise ValueError(f"facet {facet['facet_id']}: REF has not been read; run resolve_ref first, then liftover")
    # What the facet's silence says, never forced (RM367): read as reference, its bases where the assemblies differ
    # are counted, and written where asked; otherwise not looked for, and asking for them is refused.
    silence_support = absence_support(facet, VariantClass.SNV)
    if from_silence and not silence_support:
        raise SilenceNotReferenceError(facet["facet_id"], silence_support.reason)
    silence = ("write" if from_silence else "count") if silence_support else None
    store, _ = _store_for(reference)
    if source_digest not in store.collections():
        raise ReferenceMismatchError(f"facet {facet['facet_id']}: the store does not hold collection {source_digest}, which REF was read from")
    chain, positions = chain_positions()
    source_ok = _check_source(chain, store, source_digest, facet["facet_id"])
    target_digest = _choose_target(chain, store, target, facet["facet_id"])
    target_contigs = _target_contigs(chain, store, target_digest)

    facet_id = _derived_id(facet["facet_id"], chain.sha256, target_digest, {**positions.keyed, **({"silence": "inferred"} if from_silence else {})})
    entry = cache_dir() / "frames" / f"{facet_id}-{SCHEMA_VERSION}"
    with cache.spilling(entry, cache.LIFT_SPILL, _VERSIONS, cache.derived_origin(facet, facet_id), _GROUPS) as spill:
        # Streamed to parquet once, so each group of contigs below is a filtered scan; its bytes key the result,
        # with what else the warnings name, so a run on the same input reuses what an earlier one wrote.
        staged = spill.stage / "input.parquet"
        loaded.calls.sink_parquet(staged, row_group_size=SPILL_ROW_GROUP)
        staged_blocks = spill.stage / "input-blocks.parquet"
        loaded.blocks.sink_parquet(staged_blocks, row_group_size=SPILL_ROW_GROUP)
        named = {"chain_name": chain.name, "labels": [store.assembly_label(source_digest), store.assembly_label(target_digest)]}
        # A kept `extra`'s declarations decide how a swapped row's lists follow their alleles (RM312): in the
        # key, so a generation written before they were carried (which withheld every list) is not found;
        # with the rule they are carried by (`EXTRA_RULE`), so neither is one an earlier rule wrote.
        declared = loaded.extra_declarations if EXTRA in loaded.calls.collect_schema() else ()
        carried = {"_extra_declarations": [d.model_dump() for d in declared], "_extra_rule": EXTRA_RULE} if declared else {}
        own = {**positions.keyed, **positions.spill_keyed}
        keyed = {**facet, "_lift": named, **carried, **({"_positions": own} if own else {}), **({"_silence": silence} if silence else {})}
        keyed["_reference_files"] = _check_reads(store, chain, staged, staged_blocks, source_digest, target_digest, target_contigs, facet["facet_id"])
        key = spill.key([staged, staged_blocks], keyed)
        done = spill.find(key)
        if done is None:
            done = _lift_into(
                spill, key, staged, staged_blocks, chain, source_ok, store, target_contigs, facet_id, source_digest, target_digest, declared,
                vcf=facet["format_id"] in VCF_FORMATS, positions=positions, silence=silence,
            )
    calls_parts = done.files("calls")
    report_parts = done.files("report")
    blocks_parts = done.files("blocks")
    block_report_parts = done.files("block_report")
    calls = pl.scan_parquet(calls_parts) if calls_parts else empty(calls_schema(loaded.calls.collect_schema()))
    report = pl.scan_parquet(report_parts) if report_parts else empty(REPORT)
    lifted_blocks = pl.scan_parquet(blocks_parts) if blocks_parts else empty(BLOCKS)
    # Read back from the reports, so a reused generation gives the same counts as the run that wrote it.
    found = dict(report.filter(pl.col("lift_reason").is_not_null()).group_by("lift_reason").len().collect().iter_rows())
    reasons = {reason: found[reason] for reason in sorted(found)}
    block_found = dict(pl.scan_parquet(block_report_parts).select("lift_reason", "bases").collect().iter_rows()) if block_report_parts else {}
    block_reasons = {reason: block_found[reason] for reason in sorted(block_found)}
    warnings = done.warnings
    for warning in warnings:
        logger.warning("%s: %s", facet_id, warning)
    silence_parts = done.files("silence")
    counted = pl.read_parquet(silence_parts).row(0, named=True) if silence_parts else {}
    silence_read = SilenceRead(
        reason=silence_support.reason, recovered=silence == "write", sites=counted.get("sites"), no_ploidy=counted.get("no_ploidy"),
        two_images=counted.get("two_images"),
    )

    present = pl.concat([calls.select("chrom"), lifted_blocks.select("chrom")]).unique().collect()["chrom"].to_list()
    names = {chrom: contig.name for chrom, contig in target_contigs.items()}
    # A lifted breakend names its mate's contig inside ALT, as the target collection names it: those
    # contigs are the rows' too, though no row may stand on one. The lift wrote them down beside the rows.
    mate_parts = done.files("mate_contigs")
    mates = pl.read_parquet(mate_parts)["chrom"].to_list() if mate_parts else []
    present = sorted({*present, *mates})
    label = store.assembly_label(target_digest)
    chain_input = [{"role": "chain", "name": chain.name, "sha256": chain.sha256}]
    facets = parent.lazy().with_columns(
        pl.lit(facet_id).alias("facet_id"),
        pl.lit(facet["facet_id"]).alias("derived_from"),
        pl.lit(RELATION).alias("relation"),
        pl.lit(label, dtype=pl.String).alias("assembly_label"),
        pl.lit(AssemblyLabelBasis.INFERRED.value if label else None, dtype=FACETS["assembly_label_basis"]).alias("assembly_label_basis"),
        pl.lit(None, dtype=pl.String).alias("seqcol_digest"),
        pl.lit(None, dtype=pl.String).alias("sorted_name_length_pairs_digest"),
        pl.lit(target_digest).alias("ref_seqcol_digest"),
        # The parent's header named the source assembly's file; the target is `ref_seqcol_digest`. The
        # aligner stays: the reads were aligned to the source, and that is still what happened.
        pl.lit(None, dtype=FACETS["reference"]).alias("reference"),
        pl.lit(AbsenceMeans.UNKNOWN.value, dtype=FACETS["absence_means"]).alias("absence_means"),
        pl.lit(None, dtype=FACETS["header_contigs"]).alias("header_contigs"),
        pl.lit(
            sorted(({"source": names.get(chrom, chrom), "chrom": chrom} for chrom in present), key=lambda entry: entry["source"]),
            dtype=FACETS["contig_map"],
        ).alias("contig_map"),
        pl.lit(chain_input, dtype=FACETS["derivation_inputs"]).alias("derivation_inputs"),
    )
    derived = Loaded(
        facets=facets.select(FACETS.names()),
        calls=calls,
        blocks=lifted_blocks,
        links=derived_links(
            loaded.links, facet["facet_id"], facet_id, RELATION, step=positions.step, step_version=positions.step_version, derivation_inputs=chain_input
        ),
        warnings=loaded.warnings + tuple(warnings),
        schema_version=loaded.schema_version,
        extra_declarations=loaded.extra_declarations,
    )
    return Lifted(loaded=derived, report=report, reasons=reasons, block_reasons=block_reasons, silence=silence_read)


LIFT_LAYOUT = 2
"""How a lift spill's files hold the rows, a key in its manifest and in its generation's key: 1 is the
lifted `calls` and `blocks` in canonical order in parts of whole target contigs (`loading.canonical_parts`)
and the report in parts of whole source contigs, both grouped up to `loading.SPILL_PART_ROWS` rows, so
contigs with a few rows share a file (F24). A spill without the key held one file per contig (942
report files for a decoy-heavy GRCh38 Manta file). Its generation key lacks the key, so no run of this
version finds it, and the sweep retires such an entry once it is unused past the grace period. Not a
`LIFT_VERSION` bump: the rows are the same, and that version is part of the derived `facet_id`. Not
`cache.SPILL_LAYOUT` either, which every other step's spill carries too.

2 since RM377: the same files, the generation keyed by the store's files too (`ReferenceStore.read_key`, RM375). A
generation of layout 1 was keyed without them, so no run since RM375 finds it; the bump lets the sweep retire an
entry no run has used since, once unused past the grace period. An entry a run of layout 2 wrote into keeps its
layout-1 generations beside the new one until `clear_cache` (the sweep retires entries, not generations)."""

_VERSIONS = {"SCHEMA_VERSION": SCHEMA_VERSION, "LIFT_VERSION": LIFT_VERSION, "SPILL_LAYOUT": cache.SPILL_LAYOUT, "LIFT_LAYOUT": LIFT_LAYOUT}
"""The version keys of a lift spill, in its cache manifest."""

_GROUPS = ("calls", "report", "blocks", "block_report", "mate_contigs", "silence")
"""The file groups of a lift's generation, which its key covers with `_VERSIONS` (`cache.Spill.key`)."""


def _lift_into(
    spill: cache.Spill,
    key: str,
    staged: Path,
    staged_blocks: Path,
    chain: Chain,
    source_ok: dict[str, bool],
    store: ReferenceStore,
    target_contigs: dict[str, Contig],
    facet_id: str,
    source_digest: str,
    target_digest: str,
    declarations: tuple[ExtraDeclaration, ...] = (),
    vcf: bool = False,
    positions: _Positions | None = None,
    silence: str | None = None,
) -> cache.Committed:
    """Lift the staged `calls` and `blocks` into the spill's stage, and commit it as the generation `key`.

    The source rows are read a group of whole contigs at a time (`canonical_batches`), each group one
    filtered scan, its report one file; the lifted rows are then written in canonical order in parts of
    whole target contigs (`canonical_parts`). Within a group a contig the chain covers is lifted on its
    own, through its own chain blocks; the rows of the group's other contigs take their reason together
    (`_lift_group`), with no pass of their own (F24). `positions` places them (default the chain's own blocks).

    `silence` (RM367): None, the facet's silence not read; `count`, the bases where it reads as the source's base
    and the target writes another counted (`_silence_derived`); `write`, those bases written as rows too."""
    positions = positions if positions is not None else _ChainPositions(chain)
    source = pl.scan_parquet(staged)
    sizes = dict(source.group_by("chrom").len().drop_nulls("chrom").collect().iter_rows())
    calls_shape = calls_schema(source.collect_schema())
    sources = _single(store, source_digest)
    silent_path = spill.stage / "silent.parquet"
    if silence is not None:
        # Read before the staged rows and blocks are consumed below: every base neither covers is silent.
        _silent_blocks(staged, staged_blocks, sources, facet_id).write_parquet(silent_path, row_group_size=SPILL_ROW_GROUP)
    counts: Counter[str] = Counter()
    lifted_parts: list[Path] = []
    report_parts: list[Path] = []
    for index, batch in enumerate(canonical_batches(sizes)):
        report, lifted = _lift_group(
            _by_contig(source, batch), batch, chain, source_ok, store, target_contigs, facet_id, counts, declarations, vcf, positions, sources
        )
        report_parts.append(spill.stage / f"report-{index:05d}.parquet")
        report.write_parquet(report_parts[-1], row_group_size=SPILL_ROW_GROUP)
        if lifted.height:
            lifted_parts.append(spill.stage / f"lifted-{index:05d}.parquet")
            lifted.write_parquet(lifted_parts[-1], row_group_size=SPILL_ROW_GROUP)
    staged.unlink()

    blocks_parts, block_report, derived = _lift_blocks_into(
        spill, staged_blocks, chain, source_ok, target_contigs, facet_id, counts, store, sources, gap_bases=isinstance(positions, _ChainPositions),
        calls_shape=calls_shape,
    )
    if derived.height:
        # The variants derived from `ref` blocks (RM355) go in with the lifted rows, sorted with them below.
        lifted_parts.append(spill.stage / "lifted-derived.parquet")
        derived.write_parquet(lifted_parts[-1], row_group_size=SPILL_ROW_GROUP)
    silence_parts: list[Path] = []
    silence_lines: list[str] = []
    if silence is not None:
        inferred, silence_counts = _silence_derived(
            silent_path, chain, source_ok, target_contigs, facet_id, store, sources, isinstance(positions, _ChainPositions), calls_shape
        )
        silent_path.unlink()
        if silence == "write" and inferred.height:
            lifted_parts.append(spill.stage / "lifted-silence.parquet")
            inferred.write_parquet(lifted_parts[-1], row_group_size=SPILL_ROW_GROUP)
        silence_parts.append(spill.stage / "silence.parquet")
        pl.DataFrame([silence_counts], schema={name: pl.UInt64 for name in silence_counts}).write_parquet(silence_parts[-1])
        silence_lines = _silence_warnings(silence_counts, silence == "write")
    calls_parts = _target_parts(lifted_parts, spill.stage / "lifted.parquet", "calls")
    block_report_parts: list[Path] = []
    if block_report.height:
        block_report_parts.append(spill.stage / "block-report.parquet")
        block_report.write_parquet(block_report_parts[-1])
    reasons = {reason: counts[f"reason:{reason}"] for reason in sorted(UNLIFTED_REASONS) if counts[f"reason:{reason}"]}
    warnings = _warnings(counts, reasons, block_report, chain, store, source_digest, target_digest, positions) + silence_lines
    # The canonical target contigs lifted breakends name as mates, for the facet's `contig_map`.
    mate_contigs = sorted(key.removeprefix("bnd_mate_chrom:") for key in counts if key.startswith("bnd_mate_chrom:"))
    mate_parts: list[Path] = []
    if mate_contigs:
        mate_parts.append(spill.stage / "mate-contigs.parquet")
        pl.DataFrame({"chrom": mate_contigs}, schema={"chrom": pl.String}).write_parquet(mate_parts[-1])
    groups = {
        "calls": calls_parts, "report": report_parts, "blocks": blocks_parts, "block_report": block_report_parts, "mate_contigs": mate_parts,
        "silence": silence_parts,
    }  # fmt: skip
    return spill.commit(key, groups, warnings)


def _by_contig(source: pl.LazyFrame, batch: list[str]) -> dict[str, pl.DataFrame]:
    """The rows of a group of contigs, read in one scan, by contig, each in the source's order. The
    callers take each contig's rows out as they go, so the group is not held twice."""
    rows = source.filter(pl.col("chrom").is_in(batch)).collect()
    return {chrom: frame for (chrom,), frame in rows.partition_by("chrom", as_dict=True, maintain_order=True).items()}


def _lift_group(
    rows: dict[str, pl.DataFrame],
    batch: list[str],
    chain: Chain,
    source_ok: dict[str, bool],
    store: ReferenceStore,
    targets: dict[str, Contig],
    facet_id: str,
    counts: Counter[str],
    declarations: tuple[ExtraDeclaration, ...] = (),
    vcf: bool = False,
    positions: _Positions | None = None,
    sources: dict[str, Contig] | None = None,
) -> tuple[pl.DataFrame, pl.DataFrame]:
    """The rows of a group of whole source contigs (`batch`, in canonical order; `rows` by contig,
    taken out as they are lifted): (the report rows,
    contig by contig in canonical order and in the parent's order within each, as `_lift_contig` gives
    them one contig at a time; the lifted rows, contig by contig likewise).

    A contig the chain covers at the source assembly's size is lifted on its own, through its own chain
    blocks, its breakends' mates placed for the whole group at once (`_mate_places`). The rows of the
    group's other contigs are passed to `_lift_contig` together, once for the contigs the chain does
    not name and once for those it names at another size: each of those rows takes its reason before
    any placement (`contig_not_in_chain`, `chain_contig_mismatch`, or the row's own, which comes
    first), so none is placed and the contig named is only the fitness's.
    """
    positions = positions if positions is not None else _ChainPositions(chain)
    sources = sources or {}
    reports: dict[str, pl.DataFrame] = {}
    lifted: list[pl.DataFrame] = []
    for fit in (None, False):
        unfit = [chrom for chrom in batch if source_ok.get(chrom) is fit]
        if unfit:
            unfit_rows = pl.concat([rows.pop(chrom) for chrom in unfit], how="vertical")
            report = _lift_contig(unfit_rows, unfit[0], chain, source_ok, store, targets, facet_id, counts, {}, declarations, vcf, positions)[0]
            # Contig by contig as they went in, each in the parent's order.
            reports |= {chrom: frame for (chrom,), frame in report.partition_by("chrom", as_dict=True, maintain_order=True).items()}
    covered = [chrom for chrom in batch if source_ok.get(chrom)]
    mates = _mate_places([rows[chrom] for chrom in covered], positions, source_ok, targets)
    for chrom in covered:
        reports[chrom], rows_lifted = _lift_contig(
            rows.pop(chrom), chrom, chain, source_ok, store, targets, facet_id, counts, mates, declarations, vcf, positions, sources.get(chrom)
        )
        lifted.append(rows_lifted)
    report = pl.concat([reports[chrom] for chrom in batch], how="vertical")
    return report, pl.concat(lifted, how="vertical") if lifted else pl.DataFrame()


def _target_parts(pieces: list[Path], staged: Path, name: str) -> list[Path]:
    """The lifted rows in `pieces` (in source order), written as `<name>-<n>.parquet` parts in canonical
    order, of whole target contigs (`canonical_parts`); none when nothing lifted."""
    if not pieces:
        return []
    pl.scan_parquet(pieces).sink_parquet(staged, row_group_size=SPILL_ROW_GROUP)
    for piece in pieces:
        piece.unlink()
    parts = canonical_parts(staged, name)
    staged.unlink()
    return parts


def _lift_blocks_into(
    spill: cache.Spill,
    staged: Path,
    chain: Chain,
    source_ok: dict[str, bool],
    targets: dict[str, Contig],
    facet_id: str,
    counts: Counter[str],
    store: ReferenceStore,
    sources: dict[str, Contig],
    gap_bases: bool = True,
    calls_shape: pl.Schema = CALLS,
) -> tuple[list[Path], pl.DataFrame, pl.DataFrame]:
    """Lift the staged `blocks` a group of whole source contigs at a time, as `_lift_into` lifts the
    calls: the lifted blocks' files, in canonical order in parts of whole target contigs, the
    `BLOCK_REPORT` of what stayed behind, and the `calls` rows derived from `ref` blocks where the target
    writes another base (RM355), in `calls_shape`. `gap_bases` reads a one-base gap's base as aligned (RM351): the
    chain's own positions do, another reading of them (pyliftover's) does not, as for the rows."""
    derived: list[pl.DataFrame] = []
    source = pl.scan_parquet(staged)
    sizes = dict(source.group_by("chrom").len().drop_nulls("chrom").collect().iter_rows())
    pieces: list[Path] = []
    left: list[pl.DataFrame] = []
    for index, batch in enumerate(canonical_batches(sizes)):
        rows = _by_contig(source, batch)
        # The blocks on contigs the chain does not cover, or covers at another size, all stay behind.
        for fit in (None, False):
            unfit = [chrom for chrom in batch if source_ok.get(chrom) is fit]
            if unfit:
                left.append(_lift_block_contig(pl.concat([rows.pop(chrom) for chrom in unfit], how="vertical"), unfit[0], chain, fit, targets, facet_id, counts)[1])
        lifted: list[pl.DataFrame] = []
        for chrom in batch:
            if source_ok.get(chrom):
                pieces_of, behind, derived_of = _lift_block_contig(
                    rows.pop(chrom), chrom, chain, True, targets, facet_id, counts, store, sources.get(chrom), gap_bases
                )
                left.append(behind)
                lifted.append(pieces_of)
                if derived_of.height:
                    derived.append(derived_of)
        if any(frame.height for frame in lifted):
            pieces.append(spill.stage / f"lifted-blocks-{index:05d}.parquet")
            pl.concat(lifted, how="vertical").write_parquet(pieces[-1], row_group_size=SPILL_ROW_GROUP)
    staged.unlink()
    parts = _target_parts(pieces, spill.stage / "lifted-blocks.parquet", "blocks")
    for part in parts:
        # Two source regions the chain sends to one place give overlapping blocks; both are kept (charter 8).
        overlaps = pl.scan_parquet(part).select((pl.col("pos") <= pl.col("end_pos").cum_max().shift(1).over("chrom")).sum()).collect().item()
        counts["block_overlaps"] += int(overlaps or 0)
    behind = pl.concat(left) if left else pl.DataFrame(schema={"lift_reason": pl.String, "_length": pl.Int64})
    report = (
        behind.group_by("lift_reason")
        .agg(pl.len().cast(pl.UInt64).alias("pieces"), pl.col("_length").sum().cast(pl.UInt64).alias("bases"))
        .sort("lift_reason")
        .select(BLOCK_REPORT.names())
    )
    return parts, report, _derived_calls(pl.concat(derived) if derived else pl.DataFrame(schema=_DERIVED), facet_id, calls_shape)


_DERIVED = pl.Schema(
    {
        "chrom": pl.String, "_q": pl.Int64, "ref": pl.String, "_alt": pl.String, "_ploidy": pl.Int64, "gq": BLOCKS["gq"], "dp_min": BLOCKS["dp_min"],
        "_src": pl.String, "_s": pl.Int64,
    }
)  # fmt: skip
"""A base of a `ref` block the target writes otherwise, as `_reference_differs` finds it: the target contig, the
0-based forward target position, the target's base (REF), the source's base on the target's strand (ALT), the
block's ploidy, GQ and MIN_DP, and the source contig and 0-based source position it came from."""


def _derived_calls(found: pl.DataFrame, facet_id: str, shape: pl.Schema, basis: EvidenceBasis = EvidenceBasis.REF_BLOCK) -> pl.DataFrame:
    """The `calls` rows derived from `ref` blocks' bases (RM355, D9), in `shape`: REF the target's base, ALT the
    source's, every haplotype at the block's ploidy that ALT, `gq` the block's and `dp` its MIN_DP (the least
    depth over the block, so at this base a floor), `evidence_basis = ref_block`; no likelihood (the block's
    are over `[REF, <*>]` of the source, no vector over these two alleles), no filter, no phase. From silence
    (RM367) the blocks are `_silent_blocks`', with no GQ or MIN_DP, and `basis` is `inferred_from_silence`."""
    rows = found.select(
        pl.lit(facet_id).alias("facet_id"),
        "chrom",
        _to_pos(pl.col("_q")).alias("pos"),
        _to_pos(pl.col("_q")).alias("end_pos"),
        "ref",
        pl.lit(True).alias("source_ref_read"),
        pl.concat_list(pl.col("_alt")).alias("alts"),
        pl.col("_alt").repeat_by(pl.col("_ploidy")).alias("gt_alleles"),
        pl.lit(1, dtype=pl.UInt8).repeat_by(pl.col("_ploidy")).alias("gt"),
        pl.lit(basis.value).alias("evidence_basis"),
        "gq",
        pl.col("dp_min").alias("dp"),
    )
    return rows.select(
        [pl.col(name).cast(dtype) if name in rows.columns else pl.lit(None, dtype=dtype).alias(name) for name, dtype in shape.items()]
    )


def _silent_blocks(calls_path: Path, blocks_path: Path, sources: dict[str, Contig], facet_id: str) -> pl.DataFrame:
    """The facet's silence as `ref` blocks, for `_silence_derived` (RM367): on each source contig the facet wrote
    calls on, every stretch no `calls` row (`pos` to `end_pos`) and no `blocks` row covers, from the contig's first
    base to its last. A stretch's `ploidy` is that of the last call before it and the first after it (each its GT's
    length) where they agree, the one there is at a contig's end, and null where they disagree: a male's X calls
    haploid beside its diploid PAR, and the silence between says neither. Never assumed (2 is bcftools' default), and
    never the contig's majority. No GQ, MIN_DP or likelihood: nobody measured the silence."""
    lengths = pl.LazyFrame({"chrom": list(sources), "_length": [contig.length for contig in sources.values()]}, schema={"chrom": pl.String, "_length": pl.Int64})
    calls = pl.scan_parquet(calls_path).select(
        "chrom",
        pl.col("pos").cast(pl.Int64),
        pl.coalesce("end_pos", "pos").cast(pl.Int64).alias("_end"),
        pl.when(pl.col("gt").list.len() > 0).then(pl.col("gt").list.len()).cast(pl.Int64).alias("_k"),
    )
    blocks = pl.scan_parquet(blocks_path).select("chrom", pl.col("pos").cast(pl.Int64), pl.col("end_pos").cast(pl.Int64).alias("_end"), pl.lit(None, dtype=pl.Int64).alias("_k"))
    called = calls.filter(pl.col("_k").is_not_null()).select("chrom").unique()
    spans = (
        pl.concat([calls, blocks])
        .join(called, on="chrom", how="semi")
        .join(lengths, on="chrom", how="inner")
        .sort("chrom", "pos", "_end")
        .with_columns(
            pl.col("_end").cum_max().over("chrom").alias("_reach"),
            pl.col("pos").shift(-1).over("chrom").alias("_next"),
            pl.col("_k").forward_fill().over("chrom").alias("_before"),
            pl.col("_k").shift(-1).backward_fill().over("chrom").alias("_after"),
            pl.col("_k").backward_fill().over("chrom").alias("_first"),
            pl.int_range(pl.len()).over("chrom").alias("_i"),
        )
    )
    after = spans.select(
        "chrom", (pl.col("_reach") + 1).alias("pos"), pl.coalesce(pl.col("_next") - 1, "_length").alias("end_pos"), "_before", "_after", "_length"
    )
    head = spans.filter(pl.col("_i") == 0).select(
        "chrom", pl.lit(1, dtype=pl.Int64).alias("pos"), (pl.col("pos") - 1).alias("end_pos"), pl.lit(None, dtype=pl.Int64).alias("_before"),
        pl.col("_first").alias("_after"), "_length",
    )  # fmt: skip
    before, later = pl.col("_before"), pl.col("_after")
    ploidy = pl.when(before.is_null()).then(later).when(later.is_null() | (later == before)).then(before)
    stretches = (
        pl.concat([head, after])
        .with_columns(pl.min_horizontal("end_pos", "_length").alias("end_pos"))
        .filter(pl.col("end_pos") >= pl.col("pos"))
        .sort("chrom", "pos")
        .select(
            pl.lit(facet_id).alias("facet_id"), "chrom", "pos", "end_pos", pl.lit(BlockKind.REF.value).alias("kind"), pl.lit(None).alias("gq"),
            pl.lit(None).alias("dp_min"), pl.lit(None).alias("gl"), ploidy.alias("ploidy"),
        )  # fmt: skip
    )
    return stretches.collect().cast(dict(BLOCKS))


SILENCE_COUNTS = ("sites", "no_ploidy", "not_base", "two_images")
"""What `_silence_derived` counts: the bases where a facet's silence reads as the source's base and the target
writes another, with a ploidy and both bases A, C, G or T (`sites`), with no ploidy (`no_ploidy`), with a base
that is not A, C, G or T (`not_base`), and, of the first kind, those whose target base the chain also reaches
from another source base (`two_images`, `_other_images`), which are not written and not in `sites`."""


def _other_images(found: pl.DataFrame, chain: Chain, gap_bases: bool) -> pl.Series:
    """Per `_DERIVED` row, whether the chain sends a source base other than the row's own (`_src`, `_s`) to its
    target base (`chrom`, `_q`): a block of any chain whose image covers it, or, with `gap_bases`, a one-base gap's
    base read as aligned there (RM351). Two source regions aligned to one target place (a stretch GRCh37 holds twice
    that GRCh38 holds once) leave the person's base there unsaid by the silence of either (RM367)."""
    if found.is_empty():
        return pl.Series("_other", [], dtype=pl.Boolean)
    rows = found.select("chrom", "_q", "_src", "_s").with_row_index("_row")
    length = pl.col("t_end") - pl.col("t_start")
    f0 = pl.when(pl.col("q_minus")).then(pl.col("q_size") - pl.col("q_start") - length).otherwise(pl.col("q_start"))
    names = {name: canonical_chrom(name) for name in chain.blocks["q_chrom"].unique().to_list()}
    blocks = chain.blocks.with_columns(
        pl.col("q_chrom").replace_strict(names, default=None, return_dtype=pl.String).alias("_qc"), f0.alias("_f0"), (f0 + length).alias("_f1")
    )
    other: set[int] = set()
    for (chrom,), mine in rows.partition_by("chrom", as_dict=True).items():
        held = blocks.filter(pl.col("_qc") == chrom)
        if held.height:
            hits = mine.join_where(held, pl.col("_q") >= pl.col("_f0"), pl.col("_q") < pl.col("_f1"))
            image = pl.when(pl.col("q_minus")).then(pl.col("t_start") + pl.col("_f1") - 1 - pl.col("_q")).otherwise(pl.col("t_start") + pl.col("_q") - pl.col("_f0"))
            other |= set(hits.filter((pl.col("t_chrom") != pl.col("_src")) | (image != pl.col("_s")))["_row"].to_list())
        if not gap_bases:
            continue
        for source in sorted(set(held["t_chrom"].to_list())):
            gaps = _contig_gap_bases(chain, source)
            if gaps.is_empty():
                continue
            placed = gaps.join(blocks.select(pl.col("block").alias("gap_block"), "t_start", "_qc", "q_start", "q_size", "q_minus"), on="gap_block").filter(
                pl.col("_qc") == chrom
            )
            q = pl.col("q_start") + pl.col("g") - pl.col("t_start")
            placed = placed.select(pl.when(pl.col("q_minus")).then(pl.col("q_size") - 1 - q).otherwise(q).alias("_q"), "g")
            met = mine.join(placed, on="_q").filter((pl.col("_src") != source) | (pl.col("g") != pl.col("_s")))
            other |= set(met["_row"].to_list())
    return pl.Series("_other", [index in other for index in range(found.height)], dtype=pl.Boolean)


def _silence_derived(
    silent_path: Path,
    chain: Chain,
    source_ok: dict[str, bool],
    targets: dict[str, Contig],
    facet_id: str,
    store: ReferenceStore,
    sources: dict[str, Contig],
    gap_bases: bool,
    calls_shape: pl.Schema,
) -> tuple[pl.DataFrame, dict[str, int]]:
    """The rows a facet's silence gives where the target writes another base (RM367), in `calls_shape`, and their
    counts (`SILENCE_COUNTS`). The silent stretches (`_silent_blocks`) are lifted as `ref` blocks are, through the
    same cut at every chain segment and the same comparison of the two assemblies (`_lift_block_contig`,
    `_reference_differs`), so a base in a one-base gap is read as aligned where a block's is (`gap_bases`) and a base
    the chain leaves out, sends to two places or to a contig the target lacks gives nothing; only the derived bases
    are kept, marked `inferred_from_silence`, with no GQ or depth. The pieces lifted and left behind are not the
    facet's and are dropped, their counts with them."""
    scratch: Counter[str] = Counter()
    source = pl.scan_parquet(silent_path)
    sizes = dict(source.group_by("chrom").len().drop_nulls("chrom").collect().iter_rows())
    found: list[pl.DataFrame] = []
    for batch in canonical_batches(sizes):
        rows = _by_contig(source, batch)
        for chrom in batch:
            frame = rows.pop(chrom)
            if source_ok.get(chrom):
                derived = _lift_block_contig(frame, chrom, chain, True, targets, facet_id, scratch, store, sources.get(chrom), gap_bases)[2]
                if derived.height:
                    found.append(derived)
    derived = pl.concat(found) if found else pl.DataFrame(schema=_DERIVED)
    # A target base the chain reaches from another source base too: the silence here says nothing of it (RM367).
    other = _other_images(derived, chain, gap_bases)
    two = int(other.sum())
    counts = {
        "sites": scratch["derived_block_rows"] - two, "no_ploidy": scratch["derived_block_no_ploidy"], "not_base": scratch["derived_block_not_base"],
        "two_images": two,
    }  # fmt: skip
    rows = _derived_calls(derived.filter(~other), facet_id, calls_shape, EvidenceBasis.INFERRED_FROM_SILENCE)
    return rows, counts


def _silence_warnings(counts: dict[str, int], written: bool) -> list[str]:
    """The lift's lines on what the facet's silence gave (RM367): one where it was passed over, one or more where written."""
    if not written:
        if not counts["sites"] and not counts["two_images"]:
            return []
        return [
            f"{counts['sites']} base(s) where the facet's silence reads as reference and the target writes another base passed over: no row "
            "or block covers them, so the variant the source's base makes on the target is not written; liftover(..., from_silence=True) "
            "writes each, marked evidence_basis inferred_from_silence (RM367)"
            + (
                f"; {counts['two_images']} more would be refused, the chain sending another source base to the same target base"
                if counts["two_images"]
                else ""
            )
        ]
    lines = []
    if counts["sites"]:
        lines.append(
            f"{counts['sites']} row(s) inferred from the facet's silence where the target writes another base: REF the target's base, ALT "
            "the source's, every haplotype that ALT at the ploidy of the calls either side, evidence_basis inferred_from_silence, no gq or "
            "dp; no caller called them, and silence may also mean the place was never read (RM367)"
        )
    if counts["no_ploidy"]:
        lines.append(
            f"{counts['no_ploidy']} silent base(s) the target writes otherwise not written: the calls either side give two ploidies (RM367)"
        )
    if counts["not_base"]:
        lines.append(f"{counts['not_base']} silent base(s) the target writes otherwise not written: a base on either assembly is not A, C, G or T (RM367)")
    if counts["two_images"]:
        lines.append(
            f"{counts['two_images']} silent base(s) the target writes otherwise not written: the chain sends another source base to the same "
            "target base, so the silence here says nothing of the person's base there (RM367)"
        )
    return lines


def _lift_block_contig(
    rows: pl.DataFrame,
    chrom: str,
    chain: Chain,
    contig_ok: bool | None,
    targets: dict[str, Contig],
    facet_id: str,
    counts: Counter[str],
    store: ReferenceStore | None = None,
    source: Contig | None = None,
    gap_bases: bool = False,
) -> tuple[pl.DataFrame, pl.DataFrame, pl.DataFrame]:
    """One source contig's blocks: (the lifted pieces as `blocks` rows, the pieces left behind as
    `lift_reason` and `_length` in bases, the bases a `ref` piece called where the target writes otherwise,
    as `_DERIVED` rows, RM355).

    Each block is cut at every segment of the chain's axis it overlaps (`_segments`: the axis is cut
    wherever the set of targets changes, so a gap, a block edge or a change of offset is a cut). A
    piece in one segment with one target lifts by that chain block's offset; the rest stays behind. With
    `gap_bases`, a piece on a one-base gap's base (`_gap_bases`, a piece of one base, since its segment is that
    base) lifts by the offset of the blocks either side (RM351), and is compared as below.
    A `ref` piece is then cut again at each base the target writes otherwise than the source (RM335,
    `_reference_differs`): the block called the source's base there, which is not the target's REF, so that
    base is the variant the call implies on the target (RM355), at the block's ploidy (`_block_ploidy`).
    """
    counts["blocks"] += rows.height
    start, end = _span(pl.col("pos"), pl.col("end_pos").cast(pl.Int64) - pl.col("pos").cast(pl.Int64) + 1)
    work = rows.with_row_index("_b").with_columns(start.alias("_s0"), end.alias("_e0"))
    chain_blocks = _contig_blocks(chain, chrom)
    if not contig_ok or chain_blocks.is_empty():
        reason = "contig_not_in_chain" if contig_ok is None else "chain_contig_mismatch" if contig_ok is False else "no_chain_block"
        counts["blocks_left"] += rows.height
        behind = work.select(pl.lit(reason).alias("lift_reason"), (pl.col("_e0") - pl.col("_s0")).alias("_length"))
        return pl.DataFrame(schema=BLOCKS), behind, pl.DataFrame(schema=_DERIVED)
    segments = _contig_segments(chain, chrom).with_columns(pl.col("seg_start").shift(-1).fill_null(_FAR).alias("seg_end"))
    first = (
        work.select("_b", "_s0")
        .sort("_s0")
        .join_asof(segments.select("seg_start", pl.col("seg").alias("_seg_s")), left_on="_s0", right_on="seg_start", strategy="backward")
    )
    last = (
        work.select("_b", (pl.col("_e0") - 1).alias("_last"))
        .sort("_last")
        .join_asof(segments.select("seg_start", pl.col("seg").alias("_seg_e")), left_on="_last", right_on="seg_start", strategy="backward")
    )
    cut = (
        work.join(first.select("_b", "_seg_s"), on="_b", how="left")
        .join(last.select("_b", "_seg_e"), on="_b", how="left")
        .with_columns(pl.int_ranges(pl.col("_seg_s"), pl.col("_seg_e") + 1, dtype=pl.UInt32).alias("seg"))
        .explode("seg", empty_as_null=False)
        .join(segments.select("seg", "seg_start", "seg_end", "depth", "seg_block"), on="seg", how="left")
        .with_columns(pl.max_horizontal("_s0", "seg_start").alias("_p0"), pl.min_horizontal("_e0", "seg_end").alias("_p1"))
    )
    if gap_bases:
        # A one-base gap's segment is that base: one mapping reads it as covered by the block before it, two as
        # doubly covered; the axis itself is not changed (`_gap_bases`).
        gaps = _contig_gap_bases(chain, chrom)
        cut = cut.join(gaps.rename({"g": "seg_start"}), on="seg_start", how="left", maintain_order="left").with_columns(
            pl.when(pl.col("gap_targets") == 1).then(pl.col("gap_block")).otherwise(pl.col("seg_block")).alias("seg_block"),
            pl.when(pl.col("gap_targets") >= 1).then(pl.min_horizontal(pl.col("gap_targets"), 2).cast(pl.Int64)).otherwise(pl.col("depth")).alias("depth"),
        )
        counts["gap_base_block_bases"] += cut.filter(pl.col("gap_targets") == 1).height
        cut = cut.drop("gap_block", "gap_targets")
    cut = cut.join(chain_blocks.select(pl.col("block").alias("seg_block"), "t_start", "q_chrom", "q_start", "q_size", "q_minus"), on="seg_block", how="left")
    names = {name: canonical_chrom(name) for name in cut["q_chrom"].drop_nulls().unique().to_list()}
    target = pl.col("q_chrom").replace_strict(names, default=None, return_dtype=pl.String)
    reason = (
        pl.when(pl.col("depth") == 0)
        .then(pl.lit("no_chain_block"))
        .when(pl.col("depth") >= 2)
        .then(pl.lit("multiple_targets"))
        .when(~target.is_in(list(targets)).fill_null(True))
        .then(pl.lit("target_contig_unmatched"))
    )
    length = pl.col("_p1") - pl.col("_p0")
    offset = pl.col("_p0") - pl.col("t_start")
    q0 = pl.when(pl.col("q_minus")).then(pl.col("q_size") - (pl.col("q_start") + offset + length)).otherwise(pl.col("q_start") + offset)
    cut = cut.with_columns(reason.alias("lift_reason"), length.alias("_length"), target.alias("_q_chrom"), q0.alias("_q0"))
    derived = pl.DataFrame(schema=_DERIVED)
    if store is not None and source is not None:
        cut, derived = _reference_differs(cut, store, source, targets, counts)
    ok = pl.col("lift_reason").is_null()
    per_block = cut.group_by("_b").agg(ok.sum().alias("lifted"), (~ok).sum().alias("left"))
    counts["blocks_whole"] += per_block.filter((pl.col("lifted") == 1) & (pl.col("left") == 0)).height
    counts["blocks_split"] += per_block.filter((pl.col("lifted") >= 1) & ((pl.col("lifted") > 1) | (pl.col("left") > 0))).height
    counts["blocks_left"] += per_block.filter(pl.col("lifted") == 0).height
    lifted = cut.filter(ok)
    counts["block_pieces"] += lifted.height
    counts["block_minus"] += int(lifted["q_minus"].sum() or 0)
    counts["block_other_contig"] += lifted.filter(pl.col("_q_chrom") != chrom).height
    out = lifted.sort("_b", "_p0").select(
        pl.lit(facet_id).alias("facet_id"),
        pl.col("_q_chrom").alias("chrom"),
        _to_pos(pl.col("_q0")).alias("pos"),
        (pl.col("_q0") + pl.col("_length")).cast(pl.UInt32).alias("end_pos"),
        *[pl.col(name) for name in BLOCKS.names() if name not in ("facet_id", "chrom", "pos", "end_pos")],
    )
    return out.cast(dict(BLOCKS)), cut.filter(~ok).select("lift_reason", "_length"), derived


DIFFER_READ = 1 << 24
"""Bases read from each assembly at a time while `_reference_differs` compares them under the lifted `ref` pieces."""


def _differing(a: str, b: str) -> list[int]:
    """The offsets where two texts of one length differ, found by halving the stretches that do: the
    assemblies differ at a few bases in millions, so most of the work is one comparison of equal text."""
    found: list[int] = []
    stack = [(0, len(a))]
    while stack:
        lo, hi = stack.pop()
        if (a == b) if (lo, hi) == (0, len(a)) else a[lo:hi] == b[lo:hi]:
            continue
        if hi - lo <= 64:
            found.extend(i for i in range(lo, hi) if a[i] != b[i])
            continue
        mid = (lo + hi) // 2
        stack += [(mid, hi), (lo, mid)]
    return sorted(found)


def _block_ploidy(ploidy: int | None, gl: list[float] | None) -> int | None:
    """A `ref` block's ploidy: the one its own GT was written with (`blocks.ploidy`, schema 0.0.29), else its
    likelihoods' (k + 1 values over `[REF, <*>]` for ploidy k), else unknown. Never assumed: not 2, as bcftools
    takes where nothing says (the proposal for RM353 rejects it too), and not the contig's calls' (the writer's
    choice when it writes a block back), since a caller writes a male's X calls haploid beside diploid blocks."""
    if ploidy:
        return ploidy
    if gl is not None and len(gl) >= 2:
        return len(gl) - 1
    return None


def _reference_differs(
    cut: pl.DataFrame, store: ReferenceStore, source: Contig, targets: dict[str, Contig], counts: Counter[str] | None = None
) -> tuple[pl.DataFrame, pl.DataFrame]:
    """`_lift_block_contig`'s pieces, each lifted `ref` piece cut at every base where the target's base
    (complemented on a minus strand) is not the source's, and the bases so cut out as `_DERIVED` rows. The
    block said the person has the source's base there, which on the target is no longer REF: the person
    carries a variant there, the source's base as ALT on the target's base as REF, at the block's ploidy
    (RM355, D9; `_derived_calls` writes it). Where the two bases are not both A, C, G or T, or the block's
    ploidy is unknown (`_block_ploidy`), the base stays behind as `ref_mismatch_after_lift`, a base long, as
    RM335 left every such base. Either way the bases either side lift as pieces of their own. A `no_call`
    piece claims no base and lifts whole.

    The two assemblies are compared once per axis segment the `ref` pieces lie in, from the first such
    piece's start to the last one's end, `DIFFER_READ` bases at a time; the pieces holding a differing
    base are found by a sorted search, and only they are cut."""
    counts = counts if counts is not None else Counter()
    none = pl.DataFrame(schema=_DERIVED)
    open_ref = cut.with_row_index("_piece").filter(pl.col("lift_reason").is_null() & (pl.col("kind") == BlockKind.REF.value))
    if open_ref.is_empty():
        return cut, none
    spans = (
        open_ref.group_by("seg")
        .agg(pl.col("_p0").min(), pl.col("_p1").max(), *(pl.col(name).first() for name in ("t_start", "q_start", "q_size", "q_minus", "_q_chrom")))
        .sort("_p0")
    )
    chunks: list[tuple[int, int, str, int, bool]] = []
    for p0, p1, t_start, q_start, q_size, minus, chrom in spans.select("_p0", "_p1", "t_start", "q_start", "q_size", "q_minus", "_q_chrom").iter_rows():
        for c0 in range(p0, p1, DIFFER_READ):
            c1 = min(p1, c0 + DIFFER_READ)
            q0 = q_size - (q_start + c0 - t_start + c1 - c0) if minus else q_start + c0 - t_start
            chunks.append((c0, c1, chrom, q0, minus))
    found: list[int] = []
    # Each differing source base: the target contig, its 0-based forward target position, the target's base
    # there and the source's base carried to the target's strand.
    bases: dict[int, tuple[str, int, str, str]] = {}
    batch: list[tuple[int, int, str, int, bool]] = []
    size = 0
    for index, chunk in enumerate(chunks):
        batch.append(chunk)
        size += chunk[1] - chunk[0]
        if size < DIFFER_READ and index + 1 < len(chunks):
            continue
        ours = store.fetch(source, [(c0, c1) for c0, c1, *_ in batch])
        for chrom in sorted({entry[2] for entry in batch}):
            mine = [(entry, text) for entry, text in zip(batch, ours) if entry[2] == chrom]
            theirs = store.fetch(targets[chrom], [(q0, q0 + c1 - c0) for (c0, c1, _, q0, _), _ in mine])
            for ((c0, c1, _, q0, minus), text), other in zip(mine, theirs):
                for offset in _differing(text, _revcomp(other) if minus else other):
                    found.append(c0 + offset)
                    back = c1 - c0 - 1 - offset
                    bases[c0 + offset] = (
                        (chrom, q0 + back, other[back], text[offset].translate(_BASE_COMPLEMENT)) if minus else (chrom, q0 + offset, other[offset], text[offset])
                    )
        batch, size = [], 0
    if not found:
        return cut, none
    differing = pl.Series(sorted(found), dtype=pl.Int64)
    first = differing.search_sorted(open_ref["_p0"], side="left")
    last = differing.search_sorted(open_ref["_p1"], side="left")
    hits = {piece: differing[lo:hi].to_list() for piece, lo, hi in zip(open_ref["_piece"], first, last) if hi > lo}
    split = open_ref.filter(pl.col("_piece").is_in(list(hits)))
    parts: list[dict] = []
    derived: list[dict] = []
    for piece in split.iter_rows(named=True):
        edges = [piece["_p0"] - 1, *hits[piece["_piece"]], piece["_p1"]]
        for left, right in pairwise(edges):
            if right > left + 1:
                p0, p1 = left + 1, right
                q0 = piece["_q0"] + (piece["_p1"] - p1 if piece["q_minus"] else p0 - piece["_p0"])
                parts.append({**piece, "_p0": p0, "_p1": p1, "_length": p1 - p0, "_q0": q0})
        k = _block_ploidy(piece["ploidy"], piece["gl"])
        for base in hits[piece["_piece"]]:
            chrom, q, target_base, source_base = bases[base]
            if k is not None and target_base in "ACGT" and source_base in "ACGT":
                derived.append(
                    {"chrom": chrom, "_q": q, "ref": target_base, "_alt": source_base, "_ploidy": k, "gq": piece["gq"], "dp_min": piece["dp_min"],
                     "_src": piece["chrom"], "_s": base}
                )  # fmt: skip
                continue
            counts["derived_block_no_ploidy" if k is None else "derived_block_not_base"] += 1
            # Left behind, a base long, at its own place on the target (`_q0` is never read for a piece left behind).
            parts.append({**piece, "_p0": base, "_p1": base + 1, "_length": 1, "_q0": q, "lift_reason": "ref_mismatch_after_lift"})
    counts["derived_block_rows"] += len(derived)
    pieces = pl.DataFrame(parts, schema=split.schema).drop("_piece")
    kept = cut.with_row_index("_piece").filter(~pl.col("_piece").is_in(list(hits))).drop("_piece")
    return pl.concat([kept, pieces], how="vertical").sort("_b", "_p0", maintain_order=True), pl.DataFrame(derived, schema=_DERIVED)


def _derived_id(parent_id: str, chain_sha256: str, target: str, positions: dict[str, object] | None = None) -> str:
    """The derived facet's id. `positions` (`_Positions.keyed`) is empty for the chain's own blocks, so
    `liftover`'s ids are what they were; another reading of the chain names itself, and gets its own."""
    key = json.dumps(
        {"chain": chain_sha256, "derived_from": parent_id, "operation": RELATION, "reference": target, "version": LIFT_VERSION, **(positions or {})},
        sort_keys=True,
    )
    return hashlib.sha256(key.encode()).hexdigest()[:32]


def _check_reads(
    store: ReferenceStore, chain: Chain, staged: Path, staged_blocks: Path, source_digest: str, target_digest: str, targets: dict[str, Contig], facet_id: str
) -> str:
    """Check intact what a lift reads, before it reads or reuses a spill, and name where those bytes are (RM375).

    The source contigs the rows and blocks stand on, and the target contigs the chain sends those contigs to, are
    checked (`ReferenceStore.require_intact`): a damaged one raises `DamagedReferenceError`. The source was checked
    by `resolve_ref` once, but not since. A read past these (a breakend's mate on a contig no row stands on) is
    checked by `ReferenceStore.fetch` itself. The returned `ReferenceStore.read_key` covers every contig of both
    collections the lift can read, so a store repaired under the same digests never finds a lift its damaged
    state wrote."""
    chroms = sorted(
        set(pl.concat([pl.scan_parquet(staged).select("chrom"), pl.scan_parquet(staged_blocks).select("chrom")]).drop_nulls().unique().collect()["chrom"].to_list())
    )
    sources = _single(store, source_digest)
    store.require_intact({chrom: sources[chrom] for chrom in chroms if chrom in sources}, f"facet {facet_id}: source collection {source_digest}")
    reached = sorted({canonical_chrom(name) for name in chain.blocks.filter(pl.col("t_chrom").is_in(chroms))["q_chrom"].unique().to_list()})
    store.require_intact({chrom: targets[chrom] for chrom in reached if chrom in targets}, f"facet {facet_id}: target collection {target_digest}")
    return store.read_key([*sources.values(), *targets.values()])


def _single(store: ReferenceStore, digest: str) -> dict[str, Contig]:
    """The collection's contigs by canonical name; a name it holds twice is left out."""
    return {chrom: contigs[0] for chrom, contigs in store.contigs_by_chrom(digest).items() if len(contigs) == 1}


def _check_source(chain: Chain, store: ReferenceStore, digest: str, facet_id: str) -> dict[str, bool]:
    """Per source contig the chain covers: whether its size there is the source collection's.

    Raises `ReferenceMismatchError` when a primary contig differs: the chain starts from another assembly.
    """
    contigs = _single(store, digest)
    result: dict[str, bool] = {}
    for chrom, sizes in chain.source_sizes.items():
        ok = chrom in contigs and sizes == {contigs[chrom].length}
        if not ok and chrom in PRIMARY and chrom in contigs:
            raise ReferenceMismatchError(
                f"facet {facet_id}: chain {chain.name} gives contig {chrom} {', '.join(map(str, sorted(sizes)))} bases on its source side, "
                f"the facet's assembly {contigs[chrom].length}: the chain starts from another assembly"
            )
        result[chrom] = ok
    return result


def _primary_fit(chain: Chain, store: ReferenceStore, digest: str) -> tuple[int, int]:
    """(primary contigs whose target size the collection matches, primary contigs where it differs)."""
    contigs = _single(store, digest)
    matched = differing = 0
    for name, sizes in chain.target_sizes.items():
        chrom = canonical_chrom(name)
        if chrom not in PRIMARY or chrom not in contigs:
            continue
        if sizes == {contigs[chrom].length}:
            matched += 1
        else:
            differing += 1
    return matched, differing


def _choose_target(chain: Chain, store: ReferenceStore, target: str | None, facet_id: str) -> str:
    if target is not None:
        if target not in store.collections():
            raise ReferenceMismatchError(f"facet {facet_id}: the store does not hold target collection {target}")
        matched, differing = _primary_fit(chain, store, target)
        if differing or not matched:
            raise ReferenceMismatchError(
                f"facet {facet_id}: chain {chain.name}'s target sizes do not fit collection {target} "
                f"({matched} primary contig(s) match, {differing} differ)"
            )
        return target
    fits = []
    for digest in store.collections():
        matched, differing = _primary_fit(chain, store, digest)
        if matched and not differing:
            fits.append(digest)
    if len(fits) != 1:
        found = ", ".join(fits) if fits else "none"
        raise ReferenceMismatchError(
            f"facet {facet_id}: {len(fits)} collection(s) in the store fit chain {chain.name}'s target side ({found}); pass target= to choose"
        )
    return fits[0]


def _target_contigs(chain: Chain, store: ReferenceStore, digest: str) -> dict[str, Contig]:
    """The target collection's contigs by canonical name, kept only where the chain's size for it agrees."""
    contigs = _single(store, digest)
    sizes: dict[str, set[int]] = {}
    for name, found in chain.target_sizes.items():
        sizes.setdefault(canonical_chrom(name), set()).update(found)
    return {chrom: contig for chrom, contig in contigs.items() if sizes.get(chrom) == {contig.length}}


def _lift_contig(
    rows: pl.DataFrame,
    chrom: str,
    chain: Chain,
    source_ok: dict[str, bool],
    store: ReferenceStore,
    targets: dict[str, Contig],
    facet_id: str,
    counts: Counter[str],
    mates: "dict[tuple[str, int], _MateFate]",
    declarations: tuple[ExtraDeclaration, ...] = (),
    vcf: bool = False,
    positions: _Positions | None = None,
    source_contig: Contig | None = None,
) -> tuple[pl.DataFrame, pl.DataFrame]:
    """One source contig's rows: (the report rows, the lifted `calls` rows). `source_contig` is the
    source collection's sequence of `chrom`, read for an indel's room in a repeat (`_place_repeat`). `source_ok` is every
    source contig's fitness (`_check_source`): a breakend's mate may lie on any of them. `mates` is
    where each breakend mate the rows name lands (`_mate_places`). `declarations` are a kept `extra`'s
    (`Loaded.extra_declarations`), which a swapped row's lists follow (`_swap`). `vcf` says the facet
    was read by the VCF loader: the fallback for a row whose `source_ref_read` is unknown (`_lifted_rows`).
    `positions` places every span and point (default the chain's own blocks, `_ChainPositions`)."""
    positions = positions if positions is not None else _ChainPositions(chain)
    contig_ok = source_ok.get(chrom)
    counts["rows"] += rows.height
    alts = pl.col("alts").fill_null(pl.lit([], dtype=CALLS["alts"]))
    # A `*` is no sequence, but beside a sequence ALT it is carried as it is (RM354); alone it says nothing to lift.
    star = alts.list.contains(_STAR)
    sequence_alt = alts.list.eval(pl.element().str.to_uppercase().str.contains(_SEQUENCE)).list.any()
    not_sequence = alts.list.eval(~pl.element().str.to_uppercase().str.contains(_SEQUENCE) & (pl.element() != _STAR)).list.any() | (star & ~sequence_alt)
    breakend = alts.list.eval(pl.element().str.to_uppercase().str.contains(_BREAKEND)).list.any()
    ref_length = pl.col("ref").str.len_chars().cast(pl.Int64)
    liftable_breakend = ((alts.list.len() > 0) & alts.list.eval(pl.element().str.to_uppercase().str.contains(_LIFTABLE_BREAKEND)).list.all() & (ref_length == 1)).fill_null(False)
    symbolic_sv = (alts.list.len() > 0) & alts.list.eval(pl.element().str.contains(_SV_ALLELE)).list.all()
    segment = (alts.list.len() == 0) & (pl.col("end_pos").cast(pl.Int64) > pl.col("pos").cast(pl.Int64) + ref_length - 1)
    extent = (symbolic_sv | segment).fill_null(False)
    reason = (
        pl.when(pl.col("ref").is_null())
        .then(pl.lit("ref_unread"))
        .when((pl.col("ref_check") == RefCheck.MISMATCH.value).fill_null(False))
        .then(pl.lit("source_ref_mismatch"))
        .when(unstated_sequence_alt())
        .then(pl.lit("source_ref_unstated"))
        .when(breakend & ~liftable_breakend)
        .then(pl.lit("breakend_not_lifted"))
        .when((not_sequence & ~symbolic_sv & ~liftable_breakend) | (extent & (ref_length != 1)))
        .then(pl.lit("allele_not_sequence"))
        .when(pl.col("split_signal").is_not_null())
        .then(pl.lit("split_flagged"))
    )
    if contig_ok is None:
        reason = reason.otherwise(pl.lit("contig_not_in_chain"))
    elif not contig_ok:
        reason = reason.otherwise(pl.lit("chain_contig_mismatch"))
    start, end = _span(pl.col("pos"), pl.col("ref").str.len_chars())
    work = rows.with_row_index("_row").with_columns(
        reason.alias("lift_reason"), start.alias("_s0"), end.alias("_e0"), extent.alias("_sv"), liftable_breakend.alias("_bnd")
    )

    candidates = work.filter(pl.col("lift_reason").is_null())
    placed_columns = ["_row", "_reason2", "_q_chrom", "_q0", "_minus", "_reanchor", "_t_ref", "_swap", "_add", "_new_end", *_BND_PLACED, *_GAP_PLACED]
    if candidates.height and positions.covers(chrom):

        def place(rows: pl.DataFrame) -> pl.DataFrame:
            return _target_checked(positions.place(rows, chrom), targets)

        sequence = positions.place(candidates.filter(~pl.col("_sv") & ~pl.col("_bnd")), chrom)
        if isinstance(positions, _ChainPositions):
            # A single-base row on a one-base gap's base reads as aligned (RM351): the chain's own reading of its
            # gaps. Another reading of the positions (pyliftover's lookups) has no place for that base.
            sequence = _gap_base_placed(sequence, chain, chrom, counts)
        sequence = _target_checked(sequence, targets)
        # An indel whose repeat holds a gap of the chain is judged by its haplotypes (RM335); of the rest, a
        # span crossing a block edge may lie across a gap of one chain (step 2b), and the others read as before.
        blocks, segments = _contig_blocks(chain, chrom), _contig_segments(chain, chrom)
        repeat = _place_repeat(sequence, blocks, segments, store, source_contig, targets)
        across = (pl.col("_reason2") == "split_across_blocks").fill_null(False)
        parts = [sequence.filter(~across), _place_gap(sequence.filter(across), blocks, segments, store, targets)]
        parts[0] = _with_nulls(_read_target(parts[0], store, targets), _GAP_PLACED)
        stepped = pl.concat([part.select(placed_columns[:9] + list(_GAP_PLACED)) for part in parts], how="vertical")
        # A repeat row's verdict stands where it lifts, and where step 2 would lift the row or finds its change in a
        # gap; a reason step 2 finds in the row's REF span itself (it runs off a block, crosses another chain, or a
        # gap too large) is kept, unless the target's sequence is one of the row's haplotypes. An added REF (RM352)
        # matches none of them, so it never overrides such a reason.
        verdict = repeat.join(stepped.select("_row", pl.col("_reason2").alias("_stepped")), on="_row", how="left")
        matched = pl.col("_reason2").is_null() & ~pl.col("_add").fill_null(False)
        stands = verdict.filter(matched | pl.col("_stepped").is_null() | (pl.col("_stepped") == "gap_in_change")).select(stepped.columns)
        stepped = pl.concat([stepped.filter(~pl.col("_row").is_in(stands["_row"].to_list())), stands], how="vertical")
        sequence = _with_nulls(
            stepped.with_columns(
                pl.lit(None, dtype=pl.Int64).alias("_new_end")
            ),
            _BND_PLACED,
        )
        svs = _with_nulls(_with_nulls(_place_sv(candidates.filter(pl.col("_sv")), place, store, targets), _BND_PLACED), {**_GAP_PLACED, "_add": pl.Boolean})
        bnds = _with_nulls(_place_bnd(candidates.filter(pl.col("_bnd")), chrom, place, store, targets, counts, mates), {**_GAP_PLACED, "_add": pl.Boolean})
        placed = pl.concat([part.select(placed_columns) for part in (sequence, svs, bnds)], how="vertical")
        work = work.join(placed, on="_row", how="left", maintain_order="left")
        work = work.with_columns(pl.coalesce("lift_reason", "_reason2").alias("lift_reason"))
        work = _derived_sites(work, vcf, counts)
    else:
        work = _with_nulls(
            work.with_columns(
                pl.lit(None, dtype=pl.String).alias("_q_chrom"),
                pl.lit(None, dtype=pl.Int64).alias("_q0"),
                pl.lit(None, dtype=pl.Boolean).alias("_minus"),
                pl.lit(None, dtype=pl.Boolean).alias("_reanchor"),
                pl.lit(None, dtype=pl.String).alias("_t_ref"),
                pl.lit(None, dtype=pl.Boolean).alias("_swap"),
                pl.lit(None, dtype=pl.Boolean).alias("_add"),
                pl.lit(None, dtype=pl.Int64).alias("_new_end"),
            ),
            {**_BND_PLACED, **_GAP_PLACED},
        ).with_columns(pl.lit(False).alias("_derive"), pl.lit(False).alias("_derive_added"))
        if candidates.height:
            work = work.with_columns(pl.col("lift_reason").fill_null(pl.lit("no_chain_block")))

    for name, count in work.filter(pl.col("lift_reason").is_not_null()).group_by("lift_reason").len().iter_rows():
        counts[f"reason:{name}"] += count
    ok = pl.col("lift_reason").is_null()
    report = work.select(
        *CALLS.names(),
        pl.when(ok).then(pl.col("_q_chrom")).alias("lift_chrom"),
        pl.when(ok).then(_to_pos(pl.col("_q0"))).alias("lift_pos"),
        pl.when(pl.col("_minus").is_not_null()).then(pl.when(pl.col("_minus")).then(pl.lit("-")).otherwise(pl.lit("+"))).alias("lift_strand"),
        pl.when(ok).then(pl.col("_swap")).alias("lift_swapped"),
        pl.when(ok).then(pl.col("_add").fill_null(False)).alias("lift_ref_added"),
        pl.col("lift_reason"),
        pl.when(ok).then(pl.col("_derive") | pl.col("_derive_added")).alias("lift_derived"),
    )
    lifted = pl.concat(
        [
            _lifted_rows(work.filter(ok & ~pl.col("_sv") & ~pl.col("_bnd")), facet_id, chrom, counts, declarations, vcf),
            _lifted_sv_rows(work.filter(ok & pl.col("_sv")), facet_id, chrom, counts),
            _lifted_bnd_rows(work.filter(ok & pl.col("_bnd")), facet_id, chrom, counts),
        ],
        how="vertical",
    )
    return report, lifted


def _derived_sites(work: pl.DataFrame, vcf: bool, counts: Counter[str]) -> pl.DataFrame:
    """Placed rows with `_derive`: a single-base `0/0` record with no ALT (a stated one, every haplotype called
    reference, its source REF a base it states) left as `ref_mismatch_after_lift` because the target writes
    another base there is a reference call of that base (RM355, D9). It lifts as the variant it implies on the
    target: REF the target's base, ALT the source's (complemented on a minus strand), every haplotype that
    ALT (`_lifted_rows`), marked `evidence_basis = ref_block`. Only where both bases are A, C, G or T. A
    half-called `0/.`, an array's letters (`source_ref_read` False: its row is the chip's genotype, not a reference
    call) and an `N` the source wrote for REF (`ref_check = unstated`, F23) stay behind as before.

    A `0/0` naming an ALT the target's base is not lifts by RM352's rule (`_add`: the target's REF added, the
    genotype `1/1` over the source's REF), and is the same reference call re-spelled against the target, so it is
    marked `ref_block` too (`_derive_added`, step 3a's decision: never `assay`, which would read as a caller's variant
    call). Its alleles are RM352's, never rewritten as `_derive`'s are: the two never hold on one row."""
    alts = pl.col("alts").fill_null(pl.lit([], dtype=CALLS["alts"]))
    gt = pl.col("gt")
    all_zero = gt.is_not_null() & (gt.list.len() > 0) & gt.list.eval(pl.element().is_not_null() & (pl.element() == 0)).list.all()
    bases = pl.col("ref").str.contains("^[ACGT]$") & pl.col("_t_ref").str.contains("^[ACGT]$")
    derive = (
        (pl.col("lift_reason") == "ref_mismatch_after_lift")
        & ~pl.col("_sv")
        & ~pl.col("_bnd")
        & ~pl.col("_gap").fill_null(False)
        & ~pl.col("_reanchor").fill_null(False)
        & (alts.list.len() == 0)
        & all_zero
        & bases
        & (pl.col("ref_check") != RefCheck.UNSTATED.value).fill_null(True)
        & ~array_row(vcf)
    ).fill_null(False)
    added = (
        pl.col("_add").fill_null(False)
        & pl.col("lift_reason").is_null()
        & ~pl.col("_sv")
        & ~pl.col("_bnd")
        & all_zero
        & ~array_row(vcf)
    ).fill_null(False)
    work = work.with_columns(derive.alias("_derive"), added.alias("_derive_added"))
    counts["derived_site_rows"] += int(work["_derive"].sum())
    counts["derived_added_rows"] += int(work["_derive_added"].sum())
    return work.with_columns(
        pl.when(pl.col("_derive")).then(None).otherwise(pl.col("lift_reason")).alias("lift_reason"),
        pl.when(pl.col("_derive")).then(False).otherwise(pl.col("_swap")).alias("_swap"),
    )


_BND_PLACED = {"_bnd_alts": CALLS["alts"], "_bnd_cipos": CALLS["cipos"], "_bnd_ciend": CALLS["ciend"]}
"""What `_place_bnd` adds to a placed breakend row: its rewritten ALTs and intervals (null elsewhere)."""

_GAP_PLACED = {
    "_gap": pl.Boolean,
    "_gap_reanchor": pl.Boolean,
    "_gap_ref": pl.String,
    "_gap_alts": CALLS["alts"],
    "_gap_gt_alleles": CALLS["gt_alleles"],
    "_gap_source_alleles": CALLS["source_alleles"],
    "_repeat": pl.Boolean,
}
"""What `_place_gap` adds to a row lifted across a gap of one chain, and `_place_repeat` to an indel
judged by its haplotypes (`_repeat`): its alleles already on the target (the parent's REF carried
across, the ALTs, `gt_alleles` and `source_alleles`), and whether it was re-anchored on a minus strand
(null elsewhere)."""


def _with_nulls(frame: pl.DataFrame, columns: dict[str, pl.DataType]) -> pl.DataFrame:
    return frame.with_columns(pl.lit(None, dtype=dtype).alias(name) for name, dtype in columns.items())


def _mirror_pairs(values: list[int | None] | None, flips: list[bool]) -> list[int | None] | None:
    """Confidence-interval pairs (two offsets per ALT), pair `i` mirrored (`[lo, hi]` to `[-hi, -lo]`)
    where `flips[i]` holds (the last flag standing for any pair past the ALTs)."""
    if values is None:
        return None
    out: list[int | None] = []
    for index in range(0, len(values) - 1, 2):
        low, high = values[index], values[index + 1]
        if flips[min(index // 2, len(flips) - 1)]:
            low, high = (None if high is None else -high), (None if low is None else -low)
        out += [low, high]
    return out


def _place_bnd(
    rows: pl.DataFrame,
    chrom: str,
    place: Callable[[pl.DataFrame], pl.DataFrame],
    store: ReferenceStore,
    targets: dict[str, Contig],
    counts: Counter[str],
    mates: "dict[tuple[str, int], _MateFate]",
) -> pl.DataFrame:
    """Each breakend row's target from its own position and every ALT's mate, or why it has none
    (`_reason2`), with the rewritten ALTs (`_bnd_alts`) and intervals.

    POS is placed as a one-base span, as an SNV's is (`place`, on the row's own contig, target checked), and the target's base there read: it must be
    the source's REF, complemented on a minus-strand block (the base at POS is part of the joined
    sequence, unlike a symbolic SV's padding base). Each mate is placed the same way through the
    chain blocks of the contig it names, as `mates` holds it (`_mate_places`; `breakend_mate_not_lifted`
    where any has no single target); a mate on a contig of the assembly file (`<ctg1>`) is placed by
    none and stays as written, on a plus strand.
    A mate on the row's own source contig is held to liftoverSV's checks on its two ends: one target
    contig (`breakend_ends_apart`), their order kept on a plus strand and reversed on a minus one when
    both share a strand (`breakend_ends_reversed`), and their distance within `SV_LENGTH_TOLERANCE`
    (`breakend_distance_changed`). The ALT is then `breakends.turned` by both ends' strands, the mate
    named as the target collection names it. Few rows, so the per-ALT work is plain Python.
    """
    if rows.is_empty():
        return _with_nulls(
            rows.select("_row").with_columns(
                pl.lit(None, dtype=pl.String).alias("_reason2"),
                pl.lit(None, dtype=pl.String).alias("_q_chrom"),
                pl.lit(None, dtype=pl.Int64).alias("_q0"),
                pl.lit(None, dtype=pl.Boolean).alias("_minus"),
                pl.lit(False).alias("_reanchor"),
                pl.lit(None, dtype=pl.String).alias("_t_ref"),
                pl.lit(False).alias("_swap"),
                pl.lit(None, dtype=pl.Int64).alias("_new_end"),
            ),
            _BND_PLACED,
        )
    own = place(rows.select("_row", "_s0", "_e0"))
    bases: dict[int, str] = {}
    readable = own.filter(pl.col("_reason2").is_null())
    for target in sorted(readable["_q_chrom"].unique().to_list()):
        part = readable.filter(pl.col("_q_chrom") == target)
        read = store.fetch(targets[target], [(start, start + 1) for start in part["_q0"].to_list()])
        bases.update(zip(part["_row"].to_list(), read, strict=True))

    # Every ALT's mate on a reference contig, where `_mate_places` put it. A mate on a contig of the
    # assembly file is placed by no chain: it stays where the ALT says, on the strand it was.
    parsed = {row: [parse_breakend(alt) for alt in alts] for row, alts in rows.select("_row", "alts").iter_rows()}
    placed_mates = {
        (row, k): mates[(canonical_chrom(b.mate_contig), b.mate_pos)]
        for row, found in parsed.items()
        for k, b in enumerate(found)
        if b.mate_contig is not None and not b.mate_in_assembly
    }

    out: dict[str, list] = {name: [] for name in ("_row", "_reason2", "_t_ref", "_bnd_alts", "_bnd_cipos", "_bnd_ciend")}
    for (row, pos, ref, cipos, ciend), (_, cause, target, q0, minus) in zip(
        rows.select("_row", "pos", "ref", "cipos", "ciend").iter_rows(), own.select("_row", "_reason2", "_q_chrom", "_q0", "_minus").iter_rows(), strict=True
    ):
        found = parsed[row]
        reason, alts, mate_minus = cause, None, [False] * len(found)
        if reason is None:
            anchor = ref.upper().translate(_BASE_COMPLEMENT) if minus else ref.upper()
            reason = "ref_mismatch_after_lift" if bases.get(row) != anchor else None
        if reason is None:
            failed = [placed_mates[(row, k)][0] for k in range(len(found)) if (row, k) in placed_mates and placed_mates[(row, k)][0] is not None]
            for mate_cause in failed:
                counts[f"bnd_mate:{mate_cause}"] += 1
            reason = "breakend_mate_not_lifted" if failed else None
        if reason is None:
            checks: set[str] = set()
            for k, b in enumerate(found):
                if (row, k) not in placed_mates:
                    continue
                _, mate_target, mate_q0, minus_k = placed_mates[(row, k)]
                mate_minus[k] = bool(minus_k)
                if canonical_chrom(b.mate_contig) != chrom:
                    continue
                source_gap, lifted_gap = b.mate_pos - pos, mate_q0 - q0
                if mate_target != target:
                    checks.add("breakend_ends_apart")
                elif minus_k == minus and (lifted_gap > 0) - (lifted_gap < 0) != ((source_gap > 0) - (source_gap < 0)) * (-1 if minus else 1):
                    checks.add("breakend_ends_reversed")
                elif abs(abs(lifted_gap) - abs(source_gap)) > SV_LENGTH_TOLERANCE * abs(source_gap):
                    checks.add("breakend_distance_changed")
            reason = next((check for check in ("breakend_ends_apart", "breakend_ends_reversed", "breakend_distance_changed") if check in checks), None)
        if reason is None:
            counts["bnd_mate_minus"] += sum(mate_minus)
            alts = []
            for k, b in enumerate(found):
                if b.mate_contig is None:
                    alts.append(turned(b, bool(minus), False, None, None))
                    continue
                if b.mate_in_assembly:
                    counts["bnd_mate_assembly"] += 1
                    alts.append(turned(b, bool(minus), False, b.mate_contig, b.mate_pos))
                    continue
                _, mate_target, mate_q0, _ = placed_mates[(row, k)]
                counts[f"bnd_mate_chrom:{mate_target}"] += 1
                alts.append(turned(b, bool(minus), mate_minus[k], targets[mate_target].name, mate_q0 + 1))
        out["_row"].append(row)
        out["_reason2"].append(reason)
        out["_t_ref"].append(bases.get(row) if reason is None else None)
        out["_bnd_alts"].append(alts)
        out["_bnd_cipos"].append(_mirror_pairs(cipos, [bool(minus)]) if reason is None else None)
        out["_bnd_ciend"].append(_mirror_pairs(ciend, mate_minus) if reason is None else None)
    result = pl.DataFrame(
        out,
        schema={"_row": rows.schema["_row"], "_reason2": pl.String, "_t_ref": pl.String, **_BND_PLACED},
    )
    placed = own.select("_row", "_q_chrom", "_q0", "_minus").join(result, on="_row", how="left", maintain_order="left")
    return placed.with_columns(
        pl.when(pl.col("_reason2").is_null()).then(pl.col(name)).alias(name) for name in ("_q_chrom", "_q0")
    ).with_columns(
        pl.lit(False).alias("_reanchor"),
        pl.lit(False).alias("_swap"),
        (pl.col("_q0") + 1).alias("_new_end"),
    )


_MateFate = tuple[str | None, str | None, int | None, bool | None]
"""Where a breakend mate lands: why it has no single target (None when it has one), the target contig,
the 0-based target position, and whether its chain block is on the minus strand."""


def _mate_places(frames: list[pl.DataFrame], placer: _Positions, source_ok: dict[str, bool], targets: dict[str, Contig]) -> dict[tuple[str, int], _MateFate]:
    """Where the mate of every breakend ALT among the rows of `frames` lands, keyed by its canonical
    contig and POS.

    The mates are gathered from every row of a group of source contigs and placed one mate contig at a
    time, each in one pass through its own chain blocks (`placer.place`, one base), whichever source contigs
    name them: a group costs one placement per mate contig, where it cost one per pair of a source
    contig and a mate contig (F24). A position's fate depends on that position alone, so a mate is
    placed the same in any company; rows that turn out not to be lifted only add positions nobody asks
    for. A mate on a contig the chain does not cover, or covers at another size than the source
    assembly's, has that as its cause.
    """
    bracket = pl.col("alts").list.eval(pl.element().str.contains(r"[\[\]]")).list.any().fill_null(False)
    positions: dict[str, set[int]] = {}
    for alts in (alts for frame in frames for alts in frame.filter(bracket)["alts"]):
        for alt in alts:
            found = parse_breakend(alt) if alt is not None else None
            if found is not None and found.mate_contig is not None and not found.mate_in_assembly:
                positions.setdefault(canonical_chrom(found.mate_contig), set()).add(found.mate_pos)
    fates: dict[tuple[str, int], _MateFate] = {}
    for mate_chrom in sorted(positions):
        at = sorted(positions[mate_chrom])
        ok = source_ok.get(mate_chrom)
        if not ok or not placer.covers(mate_chrom):
            cause = "contig_not_in_chain" if ok is None else "chain_contig_mismatch" if ok is False else "no_chain_block"
            fates.update({(mate_chrom, pos): (cause, None, None, None) for pos in at})
            continue
        s0, e0 = _span(pl.col("_mpos"), pl.lit(1))
        part = pl.DataFrame({"_mpos": at}, schema={"_mpos": pl.Int64}).with_row_index("_row")
        found = _target_checked(placer.place(part.select("_row", s0.alias("_s0"), e0.alias("_e0")), mate_chrom), targets)
        fates.update(zip(((mate_chrom, pos) for pos in at), found.select("_reason2", "_q_chrom", "_q0", "_minus").iter_rows(), strict=True))
    return fates


def _lifted_bnd_rows(work: pl.DataFrame, facet_id: str, source_chrom: str, counts: Counter[str]) -> pl.DataFrame:
    """The lifted `calls` rows of breakends: placed at their own position's image, REF the target's
    base, the ALTs as `_place_bnd` rewrote them, in `gt_alleles` and `source_alleles` too."""
    if work.is_empty():
        return pl.DataFrame(schema=calls_schema(work.schema))
    moved_contig = pl.col("_q_chrom") != source_chrom
    counts["lifted"] += work.height
    counts["bnd_lifted"] += work.height
    counts["bnd_minus"] += int(work["_minus"].sum())
    counts["other_contig"] += int(work.select(moved_contig.sum()).item())
    counts["phase_cleared"] += int(work.select((moved_contig & pl.col("phased").is_not_null()).sum()).item())
    columns: dict[str, list] = {"gt_alleles": [], "source_alleles": []}
    for ref, new_ref, alts, new_alts, gt_alleles, source_alleles in work.select("ref", "_t_ref", "alts", "_bnd_alts", "gt_alleles", "source_alleles").iter_rows():
        moved = {ref.upper(): new_ref, **{old.upper(): new for old, new in zip(alts, new_alts, strict=True)}}
        for name, alleles in (("gt_alleles", gt_alleles), ("source_alleles", source_alleles)):
            columns[name].append(None if alleles is None else [None if allele is None else moved.get(allele.upper(), allele) for allele in alleles])
    out = work.with_columns(
        pl.lit(facet_id).alias("facet_id"),
        pl.col("_q_chrom").alias("chrom"),
        _to_pos(pl.col("_q0")).alias("pos"),
        pl.col("_new_end").cast(pl.UInt32).alias("end_pos"),
        pl.col("_t_ref").alias("ref"),
        pl.col("_bnd_alts").alias("alts"),
        pl.col("_bnd_cipos").alias("cipos"),
        pl.col("_bnd_ciend").alias("ciend"),
        *[pl.Series(name, values, dtype=CALLS[name]) for name, values in columns.items()],
        pl.lit(None, dtype=CALLS["source_ref"]).alias("source_ref"),
        pl.lit(None, dtype=CALLS["ref_check"]).alias("ref_check"),
        pl.lit(None, dtype=CALLS["source_gt"]).alias("source_gt"),
        pl.lit(None, dtype=CALLS["vrs_allele_ids"]).alias("vrs_allele_ids"),
        pl.lit(None, dtype=CALLS["vrs_errors"]).alias("vrs_errors"),
        *[pl.when(moved_contig).then(None).otherwise(pl.col(name)).alias(name) for name in ("phased", "phase_sets", "phase_set_kinds", "phase_set_ordinals", "phase_set_qualities")],
    )
    return out.select(calls_columns(out))



def _place_sv(rows: pl.DataFrame, place: Callable[[pl.DataFrame], pl.DataFrame], store: ReferenceStore, targets: dict[str, Contig]) -> pl.DataFrame:
    """Each SV row's target from its two ends, lifted as points, or why it has none (`_reason2`); the
    new 0-based start (`_q0`), the new 1-based `end_pos` (`_new_end`) and the target's REF base.

    A padded SV (a symbolic ALT: POS is the base before the event `[POS+1, END]`) on a minus-strand
    block has its event's image at `[image(END), image(POS) - 1]`, so its new POS is the base before
    that, `image(END) - 1`, and its new END `image(POS) - 1`: the length is kept, and the anchor is the
    target's base before the event, as a re-anchored indel's is. A segment (no ALT, `[POS, END]`
    inclusive, as a block) maps to `[image(END), image(POS)]`. `place` puts a span on the target (on the
    rows' own contig, target checked).
    """
    if rows.is_empty():
        return rows.with_columns(
            pl.lit(None, dtype=pl.String).alias("_reason2"),
            pl.lit(None, dtype=pl.String).alias("_q_chrom"),
            pl.lit(None, dtype=pl.Int64).alias("_q0"),
            pl.lit(None, dtype=pl.Boolean).alias("_minus"),
            pl.lit(False).alias("_reanchor"),
            pl.lit(None, dtype=pl.String).alias("_t_ref"),
            pl.lit(False).alias("_swap"),
            pl.lit(None, dtype=pl.Int64).alias("_new_end"),
        )
    start_s0, start_e0 = _span(pl.col("pos"), pl.lit(1))
    end_s0, end_e0 = _span(pl.col("end_pos"), pl.lit(1))
    at_pos = place(rows.select("_row", start_s0.alias("_s0"), start_e0.alias("_e0")))
    at_end = place(rows.select("_row", end_s0.alias("_s0"), end_e0.alias("_e0"))).select(
        "_row", pl.col("_reason2").alias("_end_reason"), pl.col("_q_chrom").alias("_end_chrom"), pl.col("_q0").alias("_end_q0"), pl.col("_minus").alias("_end_minus")
    )
    rows = rows.join(at_pos.select("_row", "_reason2", "_q_chrom", pl.col("_q0").alias("_pos_q0"), "_minus"), on="_row", how="left", maintain_order="left")
    rows = rows.join(at_end, on="_row", how="left", maintain_order="left")
    padded = pl.col("alts").list.len() > 0
    minus = pl.col("_minus")
    # 0-based images of POS and END: a, b. New 0-based start and 1-based end per the docstring.
    a, b = pl.col("_pos_q0"), pl.col("_end_q0")
    q0 = pl.when(~minus).then(a).when(padded).then(b - 1).otherwise(b)
    new_end = pl.when(~minus).then(b + 1).when(padded).then(a).otherwise(a + 1)
    source_length = pl.col("end_pos").cast(pl.Int64) - pl.col("pos").cast(pl.Int64)
    lifted_length = new_end - (q0 + 1)
    reason = (
        pl.when(pl.col("_reason2").is_not_null())
        .then(pl.col("_reason2"))
        .when(pl.col("_end_reason").is_not_null())
        .then(pl.lit("sv_end_unlifted"))
        .when((pl.col("_end_chrom") != pl.col("_q_chrom")) | (pl.col("_end_minus") != minus))
        .then(pl.lit("sv_ends_apart"))
        .when(pl.when(minus).then(b > a).otherwise(b < a))
        .then(pl.lit("sv_ends_reversed"))
        .when((lifted_length - source_length).abs() > SV_LENGTH_TOLERANCE * source_length)
        .then(pl.lit("sv_length_changed"))
        .when(q0 < 0)
        .then(pl.lit("indel_minus_strand"))
    )
    rows = rows.with_columns(reason.alias("_reason2"), q0.alias("_q0"), new_end.alias("_new_end"), pl.lit(False).alias("_reanchor"), pl.lit(False).alias("_swap"))
    rows = rows.with_columns(
        pl.when(pl.col("_reason2").is_null()).then(pl.col(name)).alias(name) for name in ("_q_chrom", "_q0", "_new_end")
    )
    readable = rows.filter(pl.col("_reason2").is_null())
    bases: list[pl.DataFrame] = []
    for chrom in sorted(readable["_q_chrom"].unique().to_list()):
        part = readable.filter(pl.col("_q_chrom") == chrom)
        starts = part["_q0"].to_list()
        read = store.fetch(targets[chrom], [(start, start + 1) for start in starts])
        bases.append(part.select("_row", pl.Series("_t_ref", read, dtype=pl.String)))
    read_frame = pl.concat(bases) if bases else pl.DataFrame(schema={"_row": rows.schema["_row"], "_t_ref": pl.String})
    rows = rows.join(read_frame, on="_row", how="left", maintain_order="left")
    # On a plus-strand block the anchor is the source's own base, so the target's must equal it; on a
    # minus-strand block it is another base (the one before the event's image), read, never compared.
    mismatch = pl.col("_reason2").is_null() & ~minus & (pl.col("_t_ref") != pl.col("ref").str.to_uppercase())
    return rows.with_columns(pl.when(mismatch).then(pl.lit("ref_mismatch_after_lift")).otherwise(pl.col("_reason2")).alias("_reason2"))


def _mirrored(values: list[int | None] | None) -> list[int | None] | None:
    """Confidence-interval pairs (two offsets per ALT) about a position whose image runs the other way:
    each `[lo, hi]` becomes `[-hi, -lo]`."""
    if values is None:
        return None
    out: list[int | None] = []
    for index in range(0, len(values) - 1, 2):
        low, high = values[index], values[index + 1]
        out += [None if high is None else -high, None if low is None else -low]
    return out


_INSERTION = r"^<INS(:[^>]*)?>$"
"""An `<INS>`, any subtype: its SVLEN counts the inserted bases, which are the sample's, not the reference's."""


def _lifted_svlen(alts: list[str], svlen: list[int | None] | None, kept_length: bool, counts: Counter[str]) -> list[int | None] | None:
    """A lifted SV row's `svlen` (SCHEMA.md "Lifting symbolic SVs", step 4). An `<INS>`'s stated length
    counts inserted bases, which no reference holds, so it carries. A `<DEL>`, `<DUP>`, `<INV>`, `<CNV>`
    or `<CNn>`'s counts the source reference's bases the event spans: it carries where the lift kept the
    extent's length (`end_pos - pos`), and is withheld (null, counted) where the length changed inside
    `SV_LENGTH_TOLERANCE`, since it then states a span the target's reference does not have. It is never
    recomputed from the lifted `end_pos`, the value it would be checked against."""
    if svlen is None or kept_length:
        return svlen
    out = [value if value is None or re.match(_INSERTION, allele) else None for allele, value in zip(alts, svlen, strict=True)]
    if out != svlen:
        counts["svlen_withheld"] += 1
    return out if any(value is not None for value in out) else None


def _lifted_sv_rows(work: pl.DataFrame, facet_id: str, source_chrom: str, counts: Counter[str]) -> pl.DataFrame:
    """The lifted `calls` rows of SVs and segments: placed by both ends, REF read at the new POS, the
    ALTs as written. Few rows, so the per-row lists are rebuilt in plain Python."""
    if work.is_empty():
        return pl.DataFrame(schema=calls_schema(work.schema))
    moved_contig = pl.col("_q_chrom") != source_chrom
    counts["lifted"] += work.height
    counts["sv_lifted"] += work.height
    counts["sv_minus"] += int(work["_minus"].sum())
    counts["other_contig"] += int(work.select(moved_contig.sum()).item())
    counts["phase_cleared"] += int(work.select((moved_contig & pl.col("phased").is_not_null()).sum()).item())
    columns: dict[str, list] = {name: [] for name in ("gt_alleles", "source_alleles", "cipos", "ciend", "svlen")}
    source_length = pl.col("end_pos").cast(pl.Int64) - pl.col("pos").cast(pl.Int64)
    lifted_length = pl.col("_new_end").cast(pl.Int64) - (pl.col("_q0") + 1)
    for old, new, minus, gt_alleles, source_alleles, cipos, ciend, alts, svlen, kept_length in work.select(
        pl.col("ref").str.to_uppercase(), "_t_ref", "_minus", "gt_alleles", "source_alleles", "cipos", "ciend", "alts", "svlen",
        (lifted_length == source_length).alias("_kept_length"),
    ).iter_rows():
        # Every allele that is not one of the ALTs is the padding base REF, now the target's.
        for name, alleles in (("gt_alleles", gt_alleles), ("source_alleles", source_alleles)):
            columns[name].append(None if alleles is None else [new if allele is not None and allele.upper() == old else allele for allele in alleles])
        columns["svlen"].append(_lifted_svlen(alts, svlen, kept_length, counts))
        if minus:
            # The new POS is the image of the old END and the reverse: a missing CIEND is CIPOS (VCF 4.5).
            columns["cipos"].append(_mirrored(ciend if ciend is not None else cipos))
            # A source POS left precise (no CIPOS) beside an imprecise END becomes the new END, and a null
            # there would read as the new CIPOS: it is written precise, `[0, 0]` per ALT.
            columns["ciend"].append(_mirrored(cipos) if cipos is not None or ciend is None else [0] * len(ciend))
        else:
            columns["cipos"].append(cipos)
            columns["ciend"].append(ciend)
    out = work.with_columns(
        pl.lit(facet_id).alias("facet_id"),
        pl.col("_q_chrom").alias("chrom"),
        _to_pos(pl.col("_q0")).alias("pos"),
        pl.col("_new_end").cast(pl.UInt32).alias("end_pos"),
        pl.col("_t_ref").alias("ref"),
        *[pl.Series(name, values, dtype=CALLS[name]) for name, values in columns.items()],
        pl.lit(None, dtype=CALLS["source_ref"]).alias("source_ref"),
        pl.lit(None, dtype=CALLS["ref_check"]).alias("ref_check"),
        pl.lit(None, dtype=CALLS["source_gt"]).alias("source_gt"),
        pl.lit(None, dtype=CALLS["vrs_allele_ids"]).alias("vrs_allele_ids"),
        pl.lit(None, dtype=CALLS["vrs_errors"]).alias("vrs_errors"),
        *[pl.when(moved_contig).then(None).otherwise(pl.col(name)).alias(name) for name in ("phased", "phase_sets", "phase_set_kinds", "phase_set_ordinals", "phase_set_qualities")],
    )
    return out.select(calls_columns(out))


def _place(rows: pl.DataFrame, blocks: pl.DataFrame, segments: pl.DataFrame) -> pl.DataFrame:
    """Each row's block, target contig and 0-based target start, or why it has none (`_reason2`), by the
    chain's own blocks (`_ChainPositions.place`); the target contig is checked after (`_target_checked`).
    `segments` is `_segments(blocks)`, the contig's axis the chain holds once (`_contig_segments`)."""
    by_start = rows.select("_row", "_s0", "_e0").sort("_s0")
    first = by_start.join_asof(
        segments.rename({"seg": "seg_s", "depth": "depth_s", "seg_block": "block_s", "covered_cum": "cov_s", "multi_cum": "multi_s"}),
        left_on="_s0",
        right_on="seg_start",
        strategy="backward",
    )
    last = (
        rows.select("_row", (pl.col("_e0") - 1).alias("_last"))
        .sort("_last")
        .join_asof(segments.select(pl.col("seg_start"), pl.col("seg").alias("seg_e"), pl.col("covered_cum").alias("cov_e"), pl.col("multi_cum").alias("multi_e")), left_on="_last", right_on="seg_start", strategy="backward")
        .select("_row", "seg_e", "cov_e", "multi_e")
    )
    placed = first.join(last, on="_row", how="left").sort("_row")
    # Running counts include the segment itself, so a range [s, e] holds cum[e] - cum[s] + (s's own).
    own_cov = (pl.col("depth_s") >= 1).cast(pl.Int64)
    own_multi = (pl.col("depth_s") >= 2).cast(pl.Int64)
    multi = pl.col("multi_e") - pl.col("multi_s") + own_multi
    covered = pl.col("cov_e") - pl.col("cov_s") + own_cov
    one_segment = pl.col("seg_s") == pl.col("seg_e")
    reason = (
        pl.when(multi > 0)
        .then(pl.lit("multiple_targets"))
        .when(one_segment & (pl.col("depth_s") == 1))
        .then(None)
        .when(covered > 0)
        .then(pl.lit("split_across_blocks"))
        .otherwise(pl.lit("no_chain_block"))
    )
    placed = placed.with_columns(reason.alias("_reason2")).join(
        blocks.select(pl.col("block").alias("block_s"), "t_start", "q_chrom", "q_start", "q_size", "q_minus"), on="block_s", how="left"
    )
    length = pl.col("_e0") - pl.col("_s0")
    offset = pl.col("_s0") - pl.col("t_start")
    q0 = pl.when(pl.col("q_minus")).then(pl.col("q_size") - (pl.col("q_start") + offset + length)).otherwise(pl.col("q_start") + offset)
    target = pl.col("q_chrom").replace_strict({name: canonical_chrom(name) for name in placed["q_chrom"].drop_nulls().unique().to_list()}, default=None, return_dtype=pl.String)
    placed = placed.with_columns(
        pl.when(pl.col("_reason2").is_null()).then(target).alias("_q_chrom"),
        pl.when(pl.col("_reason2").is_null()).then(q0).alias("_q0"),
        pl.when(pl.col("_reason2").is_null()).then(pl.col("q_minus")).alias("_minus"),
    )
    return rows.join(placed.select("_row", "_reason2", "_q_chrom", "_q0", "_minus"), on="_row", how="left", maintain_order="left")


def _target_checked(placed: pl.DataFrame, targets: dict[str, Contig]) -> pl.DataFrame:
    """Placed rows (`_Positions.place`) whose target contig the target collection lacks, or holds at another
    size than the chain's, are `target_contig_unmatched`."""
    return placed.with_columns(
        pl.when(pl.col("_reason2").is_null() & ~pl.col("_q_chrom").is_in(list(targets))).then(pl.lit("target_contig_unmatched")).otherwise(pl.col("_reason2")).alias("_reason2")
    )


def _read_target(rows: pl.DataFrame, store: ReferenceStore, targets: dict[str, Contig]) -> pl.DataFrame:
    """The target's REF over each placed row's lifted span, and whether the row keeps or swaps its alleles.

    A minus-strand indel whose alleles share their first base is re-anchored (`_reanchor`): its span
    moves one base left on the target, so the base read first is the new padding base.
    """
    alts = pl.col("alts").fill_null(pl.lit([], dtype=CALLS["alts"]))
    # A `*` has no length or padding base of its own (RM354): the row is an indel, and padded, by its sequence alleles.
    sequences = _sequence_alts(alts)
    lengths = sequences.list.eval(pl.element().str.len_chars())
    ref_length = pl.col("ref").str.len_chars()
    indel = ((lengths.list.min() != ref_length) | (lengths.list.max() != ref_length)).fill_null(False)
    first_bases = pl.concat_list(pl.col("ref"), sequences).list.eval(pl.element().str.to_uppercase().str.slice(0, 1))
    padded = first_bases.list.n_unique() == 1
    reanchor = pl.col("_reason2").is_null() & pl.col("_minus") & indel & padded
    rows = rows.with_columns(
        pl.when(reanchor & (pl.col("_q0") == 0)).then(pl.lit("indel_minus_strand")).otherwise(pl.col("_reason2")).alias("_reason2"),
        (reanchor & (pl.col("_q0") > 0)).fill_null(False).alias("_reanchor"),
        pl.lit(None, dtype=pl.String).alias("_t_ref"),
    )
    rows = rows.with_columns(pl.when(pl.col("_reanchor")).then(pl.col("_q0") - 1).otherwise(pl.col("_q0")).alias("_q0"))
    readable = rows.filter(pl.col("_reason2").is_null())
    pieces = []
    for chrom in sorted(readable["_q_chrom"].unique().to_list()):
        part = readable.filter(pl.col("_q_chrom") == chrom).select("_row", "_q0", (pl.col("_q0") + pl.col("_e0") - pl.col("_s0")).alias("_q1"))
        spans = part.select("_q0", "_q1").unique().sort("_q0", "_q1")
        bases = store.fetch(targets[chrom], list(zip(spans["_q0"].to_list(), spans["_q1"].to_list())))
        table = spans.with_columns(pl.Series("_bases", bases, dtype=pl.String))
        pieces.append(part.join(table, on=["_q0", "_q1"], how="left").select("_row", "_bases"))
    if pieces:
        read = pl.concat(pieces)
        rows = rows.join(read, on="_row", how="left", maintain_order="left").with_columns(pl.col("_bases").alias("_t_ref")).drop("_bases")
    lifted_ref = _complement(pl.col("ref"), pl.col("_minus"))
    lifted_alts = _complement_list(alts, pl.col("_minus"))
    # A re-anchored row's alleles are the target's first base, then each complemented allele less its
    # last base (the old padding base). The first base read is that new padding base by construction,
    # so the alleles are compared without it.
    reanchored = pl.col("_reanchor")
    target = pl.when(reanchored).then(pl.col("_t_ref").str.slice(1)).otherwise(pl.col("_t_ref"))
    ref_body = pl.when(reanchored).then(_drop_last(lifted_ref)).otherwise(lifted_ref)
    alts_body = pl.when(reanchored).then(lifted_alts.list.eval(_drop_last(pl.element()))).otherwise(lifted_alts)
    keep = target == ref_body
    swap = ~keep & alts_body.list.contains(target)
    # Equal to none: the target's REF is added before the row's alleles, every one of them kept as an ALT (RM352),
    # where it states its bases and the row has a sequence ALT (a row with none is a reference call, D9).
    add = ~keep & ~swap & pl.col("_t_ref").str.contains(_ADDABLE) & (sequences.list.len() > 0)
    open_ = pl.col("_reason2").is_null()
    read = open_ & pl.col("_t_ref").is_not_null()
    reason = (
        pl.when(open_ & pl.col("_t_ref").is_null())
        .then(pl.lit("target_contig_unmatched"))
        .when(open_ & ~keep & ~swap & ~add.fill_null(False))
        .then(pl.lit("ref_mismatch_after_lift"))
        .otherwise(pl.col("_reason2"))
    )
    return rows.with_columns(reason.alias("_reason2"), pl.when(read).then(swap).alias("_swap"), pl.when(read).then(add.fill_null(False)).alias("_add"))


_ADDABLE = r"^[ACGT]+$"
"""A target REF that can be added before a row's alleles where it matches none of them (RM352): bases the target
states. An `N` says the target does not know its base there, so there is no allele to add."""


def _addable(target: str) -> bool:
    return re.fullmatch(_ADDABLE, target) is not None


def _sequence_alts(alts: pl.Expr) -> pl.Expr:
    """A row's ALTs less any `*` (`_STAR`), which has no bases to measure (RM354)."""
    return alts.list.eval(pl.element().filter(pl.element() != _STAR))


def _drop_last(allele: pl.Expr) -> pl.Expr:
    return allele.str.slice(0, allele.str.len_chars() - 1)


def _revcomp(text: str) -> str:
    return text.translate(_BASE_COMPLEMENT)[::-1]


def _common_prefix(a: str, b: str, limit: int) -> int:
    n = 0
    while n < limit and a[n] == b[n]:
        n += 1
    return n


def _common_suffix(a: str, b: str, limit: int) -> int:
    n = 0
    while n < limit and a[len(a) - 1 - n] == b[len(b) - 1 - n]:
        n += 1
    return n


def _placements(ref: str, allele: str) -> tuple[tuple[int, int, str], tuple[int, int]]:
    """Where `allele` changes `ref`, as offsets into the span: its left-most placement (start, REF
    bases replaced, the bases put in), trimming a common suffix first as `normalize` does, and its
    right-most (start, REF bases replaced), trimming a common prefix first. They differ only for an
    indel in a repeat, which could equally sit anywhere between them."""
    shortest = min(len(ref), len(allele))
    suffix = _common_suffix(ref, allele, shortest)
    prefix = _common_prefix(ref, allele, shortest - suffix)
    left = (prefix, len(ref) - suffix - prefix, allele[prefix : len(allele) - suffix])
    prefix = _common_prefix(ref, allele, shortest)
    suffix = _common_suffix(ref, allele, shortest - prefix)
    return left, (prefix, len(ref) - suffix - prefix)


def _footprint(start: int, replaced: int) -> tuple[int, int]:
    """The source bases a placement needs on one block: those it replaces, or for an insertion
    (nothing replaced) the bases on either side of the point it goes in at."""
    return (start, start + replaced) if replaced else (start - 1, start + 1)


@dataclass
class _GapPlan:
    """One row's lift across gaps of one chain, before the target's bases are read: its blocks in
    order (`t_start`, `t_end`, `q_start`), the chain-strand image of its span (`c0`, `c1`), the forward
    range read (`f0`, `f1`), and each gap's place in the span and on the chain's strand."""

    chrom: str
    minus: bool
    reanchor: bool
    blocks: list[tuple[int, int, int]]
    c0: int
    c1: int
    f0: int
    f1: int
    gaps: list[tuple[int, int, int]]
    """Per gap: the span offset of the last base before it, and the chain-strand range of its target bases."""


def _mapping(block: dict) -> tuple[str, bool, int]:
    """A block's mapping: target contig, strand and offset, what `_segments` counts once."""
    return block["q_chrom"], block["q_minus"], block["q_start"] - block["t_start"]


def _runs(blocks: list[dict]) -> list[dict]:
    """`blocks` of one mapping merged, chain by chain, where one ends at or past the next one's start:
    the stretches a chain covers without a hole. They share the mapping's offset, so a run's
    `(t_start, t_end, q_start)` is exact, and it keeps its first block's target contig, strand and size.
    `_segments` merges abutting or overlapping blocks of one mapping into one axis segment (a `size 0 0`
    gap line writes two such blocks), so a run, not a block, is what holds a segment's piece."""
    runs: list[dict] = []
    for block in sorted(blocks, key=lambda b: (b["chain"], b["t_start"], b["t_end"], b["block"])):
        last = runs[-1] if runs else None
        if last is not None and last["chain"] == block["chain"] and block["t_start"] <= last["t_end"]:
            last["t_end"] = max(last["t_end"], block["t_end"])
            continue
        runs.append(dict(block))
    return runs


def _gap_plan(
    s0: int, e0: int, segments: list[tuple[int | None, int, int]], info: dict[int, dict], same: dict[tuple, list[dict]], ref: str, alleles: list[str], targets: dict[str, Contig]
) -> "_GapPlan | str":
    """How a row whose REF span `[s0, e0)` crosses block edges lies across gaps of one chain, or why it
    cannot be lifted so. `segments` are the chain axis segments the span touches, in order, as (the
    block the axis kept for each or None, its start, its end); `info` those blocks by id; `same` the
    runs of every block of the contig by mapping (`_runs`); `alleles` every allele but REF.

    The axis keeps one block per mapping, whichever of the blocks repeating it (F14) came last, so
    which chain it names says nothing. The row lifts where one chain holds each piece of the span a
    segment covers, whole, in one run of that segment's mapping: its blocks there, abutting or
    overlapping, cover the piece without a hole. Any such chain gives the same plan (a piece that is
    not the span's first or last ends where its segment does, and so does every run holding it), and
    the lowest chain id is taken. The plan carries the runs, one merged block each."""
    path = _chain_path(s0, e0, segments, info, same, targets)
    if isinstance(path, str):
        return path
    chrom, blocks, first = path

    def block_of(x: int) -> int | None:
        return next((index for index, (start, end, _) in enumerate(blocks) if start <= x < end), None)

    for allele in alleles:
        (start, replaced, _), (right, right_replaced) = _placements(ref, allele)
        low, high = _footprint(start, replaced)
        low, high = min(low, _footprint(right, right_replaced)[0]), max(high, _footprint(right, right_replaced)[1])
        home = block_of(s0 + low)
        if home is None or home != block_of(s0 + high - 1):
            return "gap_in_change"
    pairs = list(pairwise(blocks))
    if any(b[0] - a[1] >= GAP_LIMIT or b[2] - (a[2] + a[1] - a[0]) >= GAP_LIMIT for a, b in pairs):
        return "gap_too_large"

    def image(x: int) -> int:
        start, _, q_start = blocks[block_of(x)]
        return q_start + x - start

    c0, c1 = image(s0), image(e0 - 1) + 1
    q_size, minus = first["q_size"], first["q_minus"]
    f0, f1 = (q_size - c1, q_size - c0) if minus else (c0, c1)
    every = [ref, *alleles]
    indel = any(len(allele) != len(ref) for allele in alleles)
    reanchor = minus and indel and len({allele[:1] for allele in every}) == 1
    if reanchor and f0 == 0:
        return "indel_minus_strand"
    gaps = [(a[1] - 1 - s0, a[2] + a[1] - a[0], b[2]) for a, b in pairs]
    return _GapPlan(chrom, minus, reanchor, blocks, c0, c1, f0 - reanchor, f1, gaps)


def _chain_path(
    s0: int, e0: int, segments: list[tuple[int | None, int, int]], info: dict[int, dict], same: dict[tuple, list[dict]], targets: dict[str, Contig]
) -> "tuple[str, list[tuple[int, int, int]], dict] | str":
    """The one chain whose runs hold every block-covered piece of source `[s0, e0)`, as (its target
    contig, its runs there in order as `(t_start, t_end, q_start)`, the first run), or why there is none
    (`_gap_plan` has the rule; `segments`, `info` and `same` are as it takes them)."""
    if segments[0][0] is None or segments[-1][0] is None:
        return "split_across_blocks"
    holders: list[dict[int, dict]] = []
    for block, start, end in segments:
        if block is None:
            continue
        p0, p1 = max(s0, start), min(e0, end)
        holders.append({run["chain"]: run for run in same[_mapping(info[block])] if run["t_start"] <= p0 and p1 <= run["t_end"]})
    common = set.intersection(*(set(held) for held in holders))
    if not common:
        return "split_across_chains"
    chain = min(common)
    chosen: list[dict] = []
    for held in holders:
        # The same run object where two segments' pieces lie in one stretch of the chain.
        if not chosen or chosen[-1] is not held[chain]:
            chosen.append(held[chain])
    first = chosen[0]
    chrom = canonical_chrom(first["q_chrom"])
    if chrom not in targets:
        return "target_contig_unmatched"
    return chrom, [(block["t_start"], block["t_end"], block["q_start"]) for block in chosen], first


def _gap_alleles(plan: _GapPlan, s0: int, ref: str, read: str) -> Callable[[str], str]:
    """The function giving each allele on the target, from the row's plan and the target bases read
    over `[plan.f0, plan.f1)`: the parent's REF carried across (each base on a block at its image, the
    gap's own target bases where the chain puts them, the gap's source-only bases dropped) with the
    allele's change put in at its left-most placement; reverse-complemented on a minus strand, and
    re-anchored there when it is a padded indel, as step 3 re-anchors any."""
    main = read[1:] if plan.reanchor else read
    chain_strand = _revcomp(main) if plan.minus else main
    mapped = [any(start <= s0 + i < end for start, end, _ in plan.blocks) for i in range(len(ref))]
    after = {offset: chain_strand[q0 - plan.c0 : q1 - plan.c0] for offset, q0, q1 in plan.gaps}

    def lifted(allele: str) -> str:
        if allele == ref:
            start, replaced, inserted = 0, 0, ""
        else:
            (start, replaced, inserted), _ = _placements(ref, allele)
        out: list[str] = []
        for i in range(len(ref)):
            if i == start:
                out.append(inserted)
            if mapped[i] and not start <= i < start + replaced:
                out.append(ref[i])
            out.append(after.get(i, ""))
        if start == len(ref):
            out.append(inserted)
        text = "".join(out)
        if plan.minus:
            text = _revcomp(text)
        return read[0] + text[:-1] if plan.reanchor else text

    return lifted


def _place_gap(rows: pl.DataFrame, blocks: pl.DataFrame, segments: pl.DataFrame, store: ReferenceStore, targets: dict[str, Contig]) -> pl.DataFrame:
    """Rows whose REF span crosses a block edge (`_place` said `split_across_blocks`), lifted across
    gaps of one chain where that is well defined (step 2b), or why not (`_reason2`). Few rows, so the
    per-row work is plain Python: the target's REF (`_t_ref`), whether it swaps, and every allele on
    the target (`_GAP_PLACED`)."""
    columns = {"_reason2": pl.String, "_q_chrom": pl.String, "_q0": pl.Int64, "_minus": pl.Boolean, "_reanchor": pl.Boolean, "_t_ref": pl.String, "_swap": pl.Boolean, "_add": pl.Boolean, **_GAP_PLACED}
    rows = rows.drop([name for name in columns if name in rows.columns])
    if rows.is_empty():
        return _with_nulls(rows, columns)
    axis = segments.with_columns(pl.col("seg_start").shift(-1).fill_null(_FAR).alias("seg_end"))
    first = rows.select("_row", "_s0").sort("_s0").join_asof(axis.select("seg_start", pl.col("seg").alias("_seg_s")), left_on="_s0", right_on="seg_start", strategy="backward")
    last = (
        rows.select("_row", (pl.col("_e0") - 1).alias("_last"))
        .sort("_last")
        .join_asof(axis.select("seg_start", pl.col("seg").alias("_seg_e")), left_on="_last", right_on="seg_start", strategy="backward")
    )
    touched = (
        first.select("_row", "_seg_s")
        .join(last.select("_row", "_seg_e"), on="_row")
        .with_columns(pl.int_ranges(pl.col("_seg_s"), pl.col("_seg_e") + 1, dtype=pl.UInt32).alias("seg"))
        .explode("seg", empty_as_null=False)
        .join(axis.select("seg", "seg_start", "seg_end", "seg_block"), on="seg", how="left")
        .sort("_row", "seg")
        .group_by("_row", maintain_order=True)
        .agg("seg_block", "seg_start", "seg_end")
    )
    spans = {row: list(zip(block_ids, starts, ends)) for row, block_ids, starts, ends in touched.iter_rows()}
    ids = {block for span in spans.values() for block, _, _ in span if block is not None}
    info = {row["block"]: row for row in blocks.filter(pl.col("block").is_in(list(ids))).iter_rows(named=True)}
    # Every block repeating a mapping the axis kept, so a span is judged by the chains, not by which block was kept.
    kept = pl.DataFrame(sorted({_mapping(block) for block in info.values()}), schema={"q_chrom": pl.String, "q_minus": pl.Boolean, "_offset": pl.Int64}, orient="row")
    repeating = blocks.with_columns((pl.col("q_start") - pl.col("t_start")).alias("_offset")).join(kept, on=["q_chrom", "q_minus", "_offset"], how="semi")
    by_mapping: dict[tuple, list[dict]] = {}
    for block in repeating.sort("block").iter_rows(named=True):
        by_mapping.setdefault(_mapping(block), []).append(block)
    same = {mapping: _runs(group) for mapping, group in by_mapping.items()}

    plans: dict[int, _GapPlan | str] = {}
    for row, s0, e0, ref, alts in rows.select("_row", "_s0", "_e0", pl.col("ref").str.to_uppercase(), "alts").iter_rows():
        alleles = sorted({allele.upper() for allele in alts or []} - {ref, _STAR})
        plans[row] = _gap_plan(s0, e0, spans[row], info, same, ref, alleles, targets)
    reads: dict[int, str] = {}
    for chrom in sorted({plan.chrom for plan in plans.values() if isinstance(plan, _GapPlan)}):
        wanted = [(row, plan) for row, plan in plans.items() if isinstance(plan, _GapPlan) and plan.chrom == chrom]
        bases = store.fetch(targets[chrom], [(plan.f0, plan.f1) for _, plan in wanted])
        reads |= {row: text for (row, _), text in zip(wanted, bases)}

    out: dict[str, list] = {name: [] for name in ("_row", *columns)}
    for row, s0, ref, alts, gt_alleles, source_alleles in rows.select("_row", "_s0", pl.col("ref").str.to_uppercase(), "alts", "gt_alleles", "source_alleles").iter_rows():
        plan = plans[row]
        out["_row"].append(row)
        if not isinstance(plan, _GapPlan):
            for name in columns:
                out[name].append(plan if name == "_reason2" else None)
            continue
        target = reads[row][:-1] if plan.reanchor else reads[row]
        carried = _gap_alleles(plan, s0, ref, reads[row])

        def lifted(allele: str) -> str:
            return allele if allele == _STAR else carried(allele)

        old_ref = lifted(ref)
        new_alts = [lifted(allele.upper()) for allele in alts or []]
        gt_lifted, source_lifted = (
            None if alleles is None else [None if allele is None else lifted(allele.upper()) for allele in alleles] for alleles in (gt_alleles, source_alleles)
        )
        keep = target == old_ref
        swap = not keep and target in new_alts
        # Equal to none: the target's REF is added before the alleles (RM352), as on a row inside one block.
        add = not keep and not swap and _addable(target) and any(allele != _STAR for allele in new_alts)
        reason = None if keep or swap or add else "ref_mismatch_after_lift"
        values = {
            "_reason2": reason,
            "_q_chrom": plan.chrom,
            "_q0": plan.f0,
            "_minus": plan.minus,
            "_reanchor": False,
            "_t_ref": target,
            "_swap": swap,
            "_add": add,
            "_gap": True,
            "_gap_reanchor": plan.reanchor,
            "_gap_ref": old_ref,
            "_gap_alts": new_alts,
            "_gap_gt_alleles": gt_lifted,
            "_gap_source_alleles": source_lifted,
            "_repeat": False,
        }
        for name in columns:
            out[name].append(values[name])
    placed = pl.DataFrame(out, schema={"_row": rows.schema["_row"], **columns})
    return rows.join(placed, on="_row", how="left", maintain_order="left")


@dataclass(frozen=True)
class _Room:
    """One change against the source at every place it could equally sit: the source bases it needs,
    a base of flank either side of a length change included (`lo`, `hi`, 0-based half-open), and the
    junctions it may sit at, inside its stretch (`j0`..`j1`, a junction `j` being the point before
    source base `j`; none when `j0 > j1`). An insertion may sit at every junction of its room; a
    deletion's ends sit at its room's two outer junctions, which are not inside it, and a substitution
    or a deletion of one base with no room to move has no junction inside."""

    lo: int
    hi: int
    j0: int
    j1: int
    chain: int | None = None
    """For a gap of the chain, the chain it is a gap of."""


def _room(seq: str, w0: int, length: int, a: int, b: int, inserted: str) -> "_Room | None":
    """The room of the change putting `inserted` in place of source `[a, b)`, against the source bases
    `seq` read from `w0` on a contig of `length` bases; None when it runs to the edge of `seq` short of
    the contig's, so more must be read. A pure insertion or deletion rolls through the repeat it sits
    in as `normalize` aligns it, to the left and to the right; any other change stays where it is."""
    w1 = w0 + len(seq)

    def short(at: int) -> bool:
        return (at < w0 and w0 > 0) or (at >= w1 and w1 < length)

    if a == b:
        p, text = a, inserted
        while p - 1 >= w0 and seq[p - 1 - w0] == text[-1]:
            p, text = p - 1, text[-1] + text[:-1]
        left = p
        p, text = a, inserted
        while p < w1 and seq[p - w0] == text[0]:
            p, text = p + 1, text[1:] + text[0]
        right = p
        if short(left - 1) or short(right):
            return None
        return _Room(max(left - 1, 0), min(right + 1, length), left, right)
    if not inserted:
        lo, hi = a, b
        while lo - 1 >= w0 and seq[lo - 1 - w0] == seq[hi - 1 - w0]:
            lo, hi = lo - 1, hi - 1
        left = lo
        lo, hi = a, b
        while hi < w1 and seq[hi - w0] == seq[lo - w0]:
            lo, hi = lo + 1, hi + 1
        right = hi
        if short(left - 1) or short(right):
            return None
        return _Room(max(left - 1, 0), min(right + 1, length), left + 1, right - 1)
    flank = int(len(inserted) != b - a)
    return _Room(max(a - flank, 0), min(b + flank, length), a + 1, b - 1)


def _rooms(seq: str, w0: int, length: int, s0: int, ref: str, alts: list[str]) -> "list[_Room] | None":
    """The room of each ALT's change (`_placements`' left-most one, rolled from there), or None when
    one runs past `seq`. An ALT equal to REF changes nothing and has none."""
    out = []
    for allele in dict.fromkeys(alts):
        if allele == ref:
            continue
        (start, replaced, inserted), _ = _placements(ref, allele)
        room = _room(seq, w0, length, s0 + start, s0 + start + replaced, inserted)
        if room is None:
            return None
        out.append(room)
    return out


def _meet(a: _Room, b: _Room) -> bool:
    """Whether two changes share a junction inside both: the one change could be read as the other, or
    the order of the two would change the sequence they spell."""
    return max(a.j0, b.j0) <= min(a.j1, b.j1) and a.j0 <= a.j1 and b.j0 <= b.j1


REPEAT_READ = 64
"""Source bases read either side of an indel's REF span to find its room (`_room`), four times as many
again wherever the room runs past them, until it ends or the contig does."""


def _trimmed(texts: list[str]) -> tuple[int, int]:
    """How many first and last bases every one of `texts` shares and can lose with one base left in
    each, the last ones counted first: `normalize`'s trim, on the sequences of one window."""
    shortest = min(len(text) for text in texts)
    last = 0
    while last < shortest - 1 and len({text[len(text) - 1 - last] for text in texts}) == 1:
        last += 1
    first = 0
    while first < shortest - last - 1 and len({text[first] for text in texts}) == 1:
        first += 1
    return first, last


class _Axis:
    """A source contig's chain axis as plain lists (`_segments`), and its blocks by id and runs by
    mapping (`_runs`), for the few rows judged one at a time."""

    def __init__(self, blocks: pl.DataFrame, segments: pl.DataFrame) -> None:
        self.starts = segments["seg_start"].to_list()
        self.ends = [*self.starts[1:], _FAR]
        self.blocks = segments["seg_block"].to_list()
        self.depths = segments["depth"].to_list()
        self.info = {block["block"]: block for block in blocks.iter_rows(named=True)}
        by_mapping: dict[tuple, list[dict]] = {}
        for block in sorted(self.info.values(), key=lambda block: block["block"]):
            by_mapping.setdefault(_mapping(block), []).append(block)
        self.same = {mapping: _runs(group) for mapping, group in by_mapping.items()}

    def touched(self, s0: int, e0: int) -> tuple[int, int]:
        """The first and last segment source `[s0, e0)` touches."""
        return bisect_right(self.starts, s0) - 1, bisect_right(self.starts, e0 - 1) - 1

    def path(self, s0: int, e0: int, targets: dict[str, Contig]) -> "tuple[str, list[tuple[int, int, int]], dict] | str":
        """`_chain_path` over `[s0, e0)`; a stretch mapped twice is `multiple_targets`."""
        first, last = self.touched(s0, e0)
        if any(self.depths[seg] >= 2 for seg in range(first, last + 1)):
            return "multiple_targets"
        segments = [(self.blocks[seg], self.starts[seg], self.ends[seg]) for seg in range(first, last + 1)]
        return _chain_path(s0, e0, segments, self.info, self.same, targets)


def _chain_read(
    store: ReferenceStore, targets: dict[str, Contig], path: tuple[str, list[tuple[int, int, int]], dict], s0: int, e0: int
) -> tuple[int, str]:
    """The target's bases over the image of source `[s0, e0)` through `path`, from the image of its
    first base to that of its last: (the forward start, the bases on the chain's strand)."""
    chrom, blocks, first = path

    def image(x: int) -> int:
        start, _, q_start = next(block for block in blocks if block[0] <= x < block[1])
        return q_start + x - start

    c0, c1 = image(s0), image(e0 - 1) + 1
    f0, f1 = (first["q_size"] - c1, first["q_size"] - c0) if first["q_minus"] else (c0, c1)
    read = store.fetch(targets[chrom], [(f0, f1)])[0]
    return f0, _revcomp(read) if first["q_minus"] else read


ROLLED_GAP = 1000
"""A gap of the chain with more source-only or target-only bases than this is not rolled through the
source (`_gap_rooms`): it stays where the chain puts it, so a row reads it as one fixed change. Such a gap
is no repeat's contraction or expansion, and rolling it would read its whole span."""


def _gap_rooms(
    blocks: pl.DataFrame, store: ReferenceStore, source: Contig, targets: dict[str, Contig]
) -> tuple[list[_Room], dict[int, list[tuple[int, int]]]]:
    """Every gap of one chain on a source contig, read as a change against the source (its source-only
    bases replaced by its target-only ones, a shared first or last base set aside, `_placements`), at
    its room (`_room`), sorted, each naming its chain; the ones with no junction inside are left out,
    since they meet nothing. A gap whose target contig the collection lacks is left out too: no row
    lifts through it. With them, each chain's runs on the source (`t_start`, `t_end`), in order."""
    length = source.length
    gaps: list[tuple[int, int, str, int, int, bool, int]] = []
    """Per gap: its source-only bases `[a, b)`, and its target-only ones as (contig, forward range, strand)."""
    chains: dict[int, list[dict]] = {}
    for block in blocks.sort("chain", "t_start", "t_end", "block").iter_rows(named=True):
        runs = chains.setdefault(block["chain"], [])
        if runs and _mapping(runs[-1]) == _mapping(block) and block["t_start"] <= runs[-1]["t_end"]:
            runs[-1]["t_end"] = max(runs[-1]["t_end"], block["t_end"])
        else:
            runs.append(dict(block))
    for runs in chains.values():
        for before, after in pairwise(runs):
            chrom = canonical_chrom(before["q_chrom"])
            q0, q1 = before["q_start"] + before["t_end"] - before["t_start"], after["q_start"]
            if chrom not in targets or after["t_start"] < before["t_end"] or q1 < q0 or (after["t_start"] == before["t_end"] and q1 == q0):
                continue
            f0, f1 = (before["q_size"] - q1, before["q_size"] - q0) if before["q_minus"] else (q0, q1)
            gaps.append((before["t_end"], after["t_start"], chrom, f0, f1, before["q_minus"], before["chain"]))
    rooms: list[_Room] = []
    small = []
    for gap in gaps:
        a, b, _, f0, f1, _, chain = gap
        if b - a <= ROLLED_GAP and f1 - f0 <= ROLLED_GAP:
            small.append(gap)
        else:
            rooms.append(_Room(max(a - 1, 0), a + 1, a, a, chain) if a == b else _Room(a, b, a + 1, b - 1, chain))
    inserted: dict[int, str] = {}
    for chrom in sorted({gap[2] for gap in small}):
        mine = [index for index, gap in enumerate(small) if gap[2] == chrom]
        reads = store.fetch(targets[chrom], [(small[index][3], small[index][4]) for index in mine])
        inserted |= {index: _revcomp(read) if small[index][5] else read for index, read in zip(mine, reads)}
    flank, pending = REPEAT_READ, list(range(len(small)))
    while pending:
        ranges = [(max(0, small[index][0] - flank), min(length, small[index][1] + flank)) for index in pending]
        again = []
        for index, (w0, _), seq in zip(pending, ranges, store.fetch(source, ranges)):
            a, b = small[index][:2]
            removed, put = seq[a - w0 : b - w0], inserted[index]
            if removed == put:
                continue
            (start, replaced, text), _ = _placements(removed, put)
            room = _room(seq, w0, length, a + start, a + start + replaced, text)
            if room is None:
                again.append(index)
            else:
                rooms.append(replace(room, chain=small[index][6]))
        pending, flank = again, flank * 4
    held = {chain: [(run["t_start"], run["t_end"]) for run in runs] for chain, runs in chains.items()}
    return sorted((room for room in rooms if room.j0 <= room.j1), key=lambda room: (room.j0, room.j1, room.lo, room.hi, room.chain)), held


def _holds(runs: list[tuple[int, int]], x: int) -> bool:
    """Whether source base `x` lies in one of a chain's runs (`_gap_rooms`)."""
    index = bisect_right(runs, x, key=lambda run: run[0]) - 1
    return index >= 0 and x < runs[index][1]


def _meeting(rooms: list[_Room], gaps: list[_Room], reach: list[int]) -> list[_Room]:
    """The gaps (`_gap_rooms`, sorted; `reach` the running maximum of their `j1`) meeting any of `rooms`."""
    found: dict[_Room, None] = {}
    for room in rooms:
        if room.j0 > room.j1:
            continue
        index = bisect_right(gaps, room.j1, key=lambda gap: gap.j0) - 1
        while index >= 0 and reach[index] >= room.j0:
            if _meet(room, gaps[index]):
                found[gaps[index]] = None
            index -= 1
    return list(found)


def _place_repeat(
    rows: pl.DataFrame, blocks: pl.DataFrame, segments: pl.DataFrame, store: ReferenceStore, source: Contig | None, targets: dict[str, Contig]
) -> pl.DataFrame:
    """Indel rows whose room in a repeat meets a gap of the chain (RM335), lifted by comparing
    haplotypes, or why not (`_reason2`); every other row is left to `_read_target` and `_place_gap`.

    `rows` are placed sequence rows (`_place`). An indel's room is every place its change could equally
    sit against the source (`_room`). A gap of one chain is a change too, the assemblies' own: its
    source-only bases taken out and its target-only ones put in, rolled through the source alike
    (`_gap_rooms`). Where the two share a junction inside both rooms (`_meet`), the gap being one of a
    chain that holds the row's first or last base (not of a chain whose gap a nested chain fills), the assemblies differ in
    the very repeat the person's indel is about, and carrying the change across (step 2) would add the
    person's difference to the assemblies' own (source `TTTT`, target `TTTTT`, `G>GT` lifting as six Ts).
    Such a row is judged by sequences instead: over a window holding its rooms, the gaps' and its REF
    span, a mapped base either side, each allele's haplotype is the source there with that allele in
    place of REF, and the target's bases over the window's image through one chain are compared with
    them. Equal to REF's keeps the row, equal to an ALT's swaps it; equal to none adds the target's
    sequence as REF before every allele of the row (RM352: the genotype names only the person's own copies);
    a window no one chain maps, or one whose target bases hold an `N`, leaves it behind as `gap_in_change`.
    The alleles, the target's REF and the carried `gt_alleles` and `source_alleles` are the
    window's sequences on the target's forward strand, their shared first and last bases trimmed as
    `normalize` trims."""
    columns = {"_reason2": pl.String, "_q_chrom": pl.String, "_q0": pl.Int64, "_minus": pl.Boolean, "_reanchor": pl.Boolean, "_t_ref": pl.String, "_swap": pl.Boolean, "_add": pl.Boolean, **_GAP_PLACED}
    out: dict[str, list] = {name: [] for name in ("_row", *columns)}
    if source is None or rows.is_empty():
        return pl.DataFrame(out, schema={"_row": rows.schema["_row"], **columns})
    alts = pl.col("alts").fill_null(pl.lit([], dtype=CALLS["alts"]))
    lengths = _sequence_alts(alts).list.eval(pl.element().str.len_chars())
    ref_length = pl.col("ref").str.len_chars()
    indel = ((lengths.list.min() != ref_length) | (lengths.list.max() != ref_length)).fill_null(False)
    open_ = pl.col("_reason2").is_null() | (pl.col("_reason2") == "split_across_blocks")
    wanted = rows.filter(open_ & indel).select(
        "_row", "_s0", "_e0", pl.col("ref").str.to_uppercase(), alts.list.eval(pl.element().str.to_uppercase()).alias("alts"), "gt_alleles", "source_alleles"
    )
    gaps, held = _gap_rooms(blocks, store, source, targets) if wanted.height else ([], {})
    if not gaps:
        return pl.DataFrame(out, schema={"_row": rows.schema["_row"], **columns})
    reach = list(accumulate((gap.j1 for gap in gaps), max))
    axis = _Axis(blocks, segments)
    length = source.length
    # Each indel's room, read in one fetch per round, four times as wide for the rows whose room ran past it.
    flank, pending = REPEAT_READ, list(wanted.iter_rows())
    while pending:
        ranges = [(max(0, item[1] - flank), min(length, item[2] + flank)) for item in pending]
        again = []
        for item, (w0, _), seq in zip(pending, ranges, store.fetch(source, ranges)):
            row, s0, e0, ref, row_alts, gt_alleles, source_alleles = item
            rooms = _rooms(seq, w0, length, s0, ref, [allele for allele in row_alts if allele != _STAR])
            if rooms is None:
                again.append(item)
                continue
            # A gap meets a row only through its own chain: one holding the row's first or last base (a chain
            # nested in another's gap lifts its rows through its own blocks, whatever the outer gap is).
            met = [gap for gap in _meeting(rooms, gaps, reach) if _holds(held[gap.chain], s0) or _holds(held[gap.chain], e0 - 1)]
            if not met:
                continue
            values = _repeat_lift(store, source, targets, axis, s0, e0, ref, row_alts, gt_alleles, source_alleles, [*rooms, *met])
            out["_row"].append(row)
            for name in columns:
                out[name].append(values.get(name))
        pending, flank = again, flank * 4
    return pl.DataFrame(out, schema={"_row": rows.schema["_row"], **columns})


def _repeat_lift(
    store: ReferenceStore,
    source: Contig,
    targets: dict[str, Contig],
    axis: _Axis,
    s0: int,
    e0: int,
    ref: str,
    alts: list[str],
    gt_alleles: list[str | None] | None,
    source_alleles: list[str | None] | None,
    rooms: list[_Room],
) -> dict:
    """One indel row whose room meets a gap of the chain (`_place_repeat`): its placed columns, judged
    over the window holding `rooms` (its own and the gaps') and its REF span."""
    h0, h1 = min(s0, *(room.lo for room in rooms)), max(e0, *(room.hi for room in rooms))
    path = axis.path(h0, h1, targets)
    if isinstance(path, str):
        return {"_reason2": "gap_in_change", "_repeat": True}
    chrom, _, first = path
    minus = first["q_minus"]
    f0, target = _chain_read(store, targets, path, h0, h1)
    window = store.fetch(source, [(h0, h1)])[0]

    def haplotype(allele: str) -> str:
        # A `*` has no bases to put in: it stays as it is, compared with nothing (RM354).
        return allele if allele == _STAR else window[: s0 - h0] + allele + window[e0 - h0 :]

    old_ref, new_alts = haplotype(ref), [haplotype(allele) for allele in alts]
    keep = target == old_ref
    swap = not keep and target in new_alts
    # Equal to none: the target's sequence is added as REF, every allele of the row kept as an ALT (RM352). The
    # genotype names only the person's own copies; a window holding an `N` states no sequence to add.
    add = not keep and not swap and _addable(target)
    if not (keep or swap or add):
        return {"_reason2": "gap_in_change", "_q_chrom": chrom, "_minus": minus, "_repeat": True}

    def forward(text: str) -> str:
        return _revcomp(text) if minus else text

    def sequence(allele: str | None) -> bool:
        return allele is not None and re.fullmatch(_SEQUENCE, allele.upper()) is not None

    carried = [forward(haplotype(allele.upper())) for alleles in (gt_alleles, source_alleles) for allele in alleles or [] if sequence(allele)]
    first_cut, last_cut = _trimmed([forward(target), forward(old_ref), *(forward(allele) for allele in new_alts if allele != _STAR), *carried])

    def cut(text: str) -> str:
        if text == _STAR:
            return text
        text = forward(text)
        return text[first_cut : len(text) - last_cut]

    def lifted(alleles: list[str | None] | None) -> list[str | None] | None:
        return None if alleles is None else [cut(haplotype(allele.upper())) if sequence(allele) else allele for allele in alleles]

    return {
        "_reason2": None,
        "_q_chrom": chrom,
        "_q0": f0 + first_cut,
        "_minus": minus,
        "_reanchor": False,
        "_t_ref": cut(target),
        "_swap": swap,
        "_add": add,
        "_gap": True,
        "_gap_reanchor": False,
        "_gap_ref": cut(old_ref),
        "_gap_alts": [cut(allele) for allele in new_alts],
        "_gap_gt_alleles": lifted(gt_alleles),
        "_gap_source_alleles": lifted(source_alleles),
        "_repeat": True,
    }


def _reanchored(rows: pl.DataFrame) -> pl.DataFrame:
    """Re-anchored rows' alleles on the target: the new padding base (REF's first, read from the
    target), then each complemented allele less its old padding base. Few rows, so plain Python."""

    def moved(anchor: str, allele: str | None) -> str | None:
        return allele if allele is None or allele == _STAR else anchor + allele[:-1]

    columns: dict[str, list] = {name: [] for name in ("_lifted_ref", "alts", "gt_alleles", "source_alleles")}
    for ref, lifted_ref, alts, gt_alleles, source_alleles in rows.select("ref", "_lifted_ref", "alts", "gt_alleles", "source_alleles").iter_rows():
        anchor = ref[0]
        columns["_lifted_ref"].append(moved(anchor, lifted_ref))
        columns["alts"].append([moved(anchor, allele) for allele in alts])
        for name, alleles in (("gt_alleles", gt_alleles), ("source_alleles", source_alleles)):
            columns[name].append(None if alleles is None else [moved(anchor, allele) for allele in alleles])
    return rows.with_columns(
        pl.Series("_lifted_ref", columns["_lifted_ref"], dtype=pl.String),
        *[pl.Series(name, columns[name], dtype=CALLS[name]) for name in ("alts", "gt_alleles", "source_alleles")],
    )


def _lifted_rows(
    work: pl.DataFrame, facet_id: str, source_chrom: str, counts: Counter[str], declarations: tuple[ExtraDeclaration, ...] = (), vcf: bool = False
) -> pl.DataFrame:
    """The lifted `calls` rows from placed, read, kept-or-swapped parent rows.

    An array row (`source_ref_read` False: its loader read no REF, so its alleles were derived from its
    genotype) takes its ALTs from its genotype again where it swaps or lies on a minus strand, as
    `resolve_ref` derives them. Every other row swaps by `_swap`, keeping every ALT, though `normalize`
    and `liftover` cleared its `source_ref` (RM314). A row whose marker is null (a store migrated from
    before schema 0.0.27 could not prove it) is read by the rule before the marker (`schema.array_row`:
    none in a facet the VCF loader read, `vcf`, audit 20; else no `source_ref`), counted where it decides
    the row (a swap or a minus strand)."""
    if work.is_empty():
        return pl.DataFrame(schema=calls_schema(work.schema))
    minus = pl.col("_minus")
    alts = pl.col("alts").fill_null(pl.lit([], dtype=CALLS["alts"]))
    # A row lifted across a gap of one chain has its alleles on the target already (`_place_gap`).
    gap = pl.col("_gap").fill_null(False)
    lifted_ref = pl.when(gap).then(pl.col("_gap_ref")).otherwise(_complement(pl.col("ref"), minus))
    moved_contig = pl.col("_q_chrom") != source_chrom
    array = array_row(vcf)
    counts["array_unknown"] += int(work.select((array_row_unknown() & (pl.col("_swap") | minus)).sum()).item())
    # An array row's ALTs derived again are sorted and only the observed ones: no declaration maps a kept
    # list onto them, so every list is withheld there, counted; a scalar and a fixed count (`Number=2`)
    # stand, as on a swap.
    added = pl.col("_add").fill_null(False)
    rederived = array & (pl.col("_swap") | minus | added)
    fixed = {name for name, declaration in extra_declared(work.schema, declarations).items() if declaration.number.isdigit()}
    lists = [field.name for field in work.schema[EXTRA].fields if isinstance(field.dtype, pl.List) and field.name not in fixed] if EXTRA in work.schema else []
    if lists:
        held = pl.any_horizontal(pl.col(EXTRA).struct.field(name).is_not_null() for name in lists).fill_null(False)
        counts["extra_lists_rederived"] += int(work.select((rederived & held).sum()).item())
        work = work.with_columns(*extra_rebuilt(work.schema, {name: pl.when(rederived).then(None).otherwise(pl.col(EXTRA).struct.field(name)) for name in lists}))
    counts["lifted"] += work.height
    counts["minus"] += int(work["_minus"].sum())
    counts["reanchored"] += int(work["_reanchor"].sum()) + int(work["_gap_reanchor"].fill_null(False).sum())
    repeat = pl.col("_repeat").fill_null(False)
    counts["gap_lifted"] += int(work.select((gap & ~repeat).sum()).item())
    counts["repeat_lifted"] += int(work.select(repeat.sum()).item())
    counts["repeat_swapped"] += int(work.select((repeat & pl.col("_swap")).sum()).item())
    counts["repeat_added"] += int(work.select((repeat & added).sum()).item())
    counts["swapped"] += int(work["_swap"].sum())
    counts["ref_added"] += int(work.select(added.sum()).item())
    counts["other_contig"] += int(work.select(moved_contig.sum()).item())
    # A swapped row's dosage counted the old ALT, now REF: with one ALT and the ploidy its genotype shows, the new
    # ALT's count is the ploidy less it (RM353). bcftools assumes a ploidy of 2 where none is shown; no ploidy is
    # assumed here. A dosage past the ploidy contradicts the genotype, and an array row's ALTs are derived again.
    ploidy = pl.col("gt").list.len().cast(pl.Float32)
    swapped_dosage = pl.col("_swap") & pl.col("dosage").is_not_null()
    flippable = (alts.list.len() == 1) & (ploidy > 0) & (pl.col("dosage") >= 0) & (pl.col("dosage") <= ploidy) & ~array
    flipped = swapped_dosage & flippable.fill_null(False)
    counts["dosage_flipped"] += int(work.select(flipped.sum()).item())
    counts["dosage_withheld"] += int(work.select((swapped_dosage & ~flipped).sum()).item())
    # A row with the target's REF added has one more ALT than its dosage counted one of (RM352).
    counts["dosage_added_withheld"] += int(work.select((added & pl.col("dosage").is_not_null()).sum()).item())
    counts["copy_numbers_withheld"] += int(work.select((pl.col("_swap") & pl.col("alt_copy_numbers").is_not_null()).sum()).item())
    counts["sv_claims_withheld"] += int(work.select((pl.col("_swap") & pl.col("sv_claim").is_not_null()).sum()).item())
    counts["svlen_swapped"] += int(work.select((pl.col("_swap") & pl.col("svlen").is_not_null()).sum()).item())
    reordered = (pl.col("_swap") | added) & ~array
    counts["extra_lists_withheld"] += int(work.select((reordered & extra_lists_held(work.schema, declarations, genotypes=True)).sum()).item())
    counts["phase_cleared"] += int(work.select((moved_contig & pl.col("phased").is_not_null()).sum()).item())
    out = work.with_columns(
        pl.lit(facet_id).alias("facet_id"),
        pl.col("_q_chrom").alias("chrom"),
        _to_pos(pl.col("_q0")).alias("pos"),
        (pl.col("_q0") + pl.when(gap).then(pl.col("_t_ref")).otherwise(pl.col("ref")).str.len_chars()).cast(pl.UInt32).alias("end_pos"),
        pl.col("_t_ref").alias("ref"),
        lifted_ref.alias("_lifted_ref"),
        pl.when(gap).then(pl.col("_gap_alts")).otherwise(_complement_list(alts, minus)).alias("alts"),
        pl.when(gap).then(pl.col("_gap_gt_alleles")).when(pl.col("gt_alleles").is_not_null()).then(_complement_list(pl.col("gt_alleles"), minus)).alias("gt_alleles"),
        pl.when(gap)
        .then(pl.col("_gap_source_alleles"))
        .when(pl.col("source_alleles").is_not_null())
        .then(_complement_list(pl.col("source_alleles"), minus))
        .alias("source_alleles"),
        pl.lit(None, dtype=CALLS["source_ref"]).alias("source_ref"),
        pl.lit(None, dtype=CALLS["ref_check"]).alias("ref_check"),
        pl.lit(None, dtype=CALLS["source_gt"]).alias("source_gt"),
        pl.lit(None, dtype=CALLS["vrs_allele_ids"]).alias("vrs_allele_ids"),
        pl.lit(None, dtype=CALLS["vrs_errors"]).alias("vrs_errors"),
        # Offsets from the source's POS and END, which a minus-strand block reverses.
        pl.lit(None, dtype=CALLS["cipos"]).alias("cipos"),
        pl.lit(None, dtype=CALLS["ciend"]).alias("ciend"),
        pl.when(flipped).then(ploidy - pl.col("dosage")).when(pl.col("_swap") | added).then(None).otherwise(pl.col("dosage")).cast(CALLS["dosage"]).alias("dosage"),
        pl.when(pl.col("_swap")).then(None).otherwise(pl.col("alt_copy_numbers")).alias("alt_copy_numbers"),
        pl.when(pl.col("_swap")).then(None).otherwise(pl.col("sv_claim")).alias("sv_claim"),
        pl.when(pl.col("_swap")).then(None).otherwise(pl.col("svlen")).alias("svlen"),
        # A kept list (keep_fields) that may run over the alleles a swap reorders, or an added REF shifts, but not
        # as its declaration says it does (an INFO G, `.`, undeclared), is withheld there, as dosage is; a
        # per-allele one and a FORMAT per-genotype one follow (`_swap`, `_added`).
        *extra_lists_withheld(work.schema, reordered, declarations, genotypes=True),
        *[pl.when(moved_contig).then(None).otherwise(pl.col(name)).alias(name) for name in ("phased", "phase_sets", "phase_set_kinds", "phase_set_ordinals", "phase_set_qualities")],
        array.alias("_array"),
    )
    derive = pl.col("_derive").fill_null(False)
    if out.select(derive.any()).item():
        # A reference call over a base the target writes otherwise (`_derived_sites`, RM355): REF is the target's
        # base, already read; the source's base, carried to the target's strand, is the one ALT every haplotype holds.
        out = out.with_columns(
            pl.when(derive).then(pl.concat_list(pl.col("_lifted_ref"))).otherwise(pl.col("alts")).alias("alts"),
            pl.when(derive).then(pl.col("gt").list.eval(pl.element() + 1)).otherwise(pl.col("gt")).alias("gt"),
            pl.when(derive).then(pl.col("_lifted_ref").repeat_by(pl.col("gt").list.len())).otherwise(pl.col("gt_alleles")).alias("gt_alleles"),
            pl.when(derive).then(pl.lit(EvidenceBasis.REF_BLOCK.value)).otherwise(pl.col("evidence_basis").cast(pl.String)).cast(CALLS["evidence_basis"]).alias("evidence_basis"),
        )
    derive_added = pl.col("_derive_added").fill_null(False)
    if out.select(derive_added.any()).item():
        # A `0/0` naming an ALT, its target REF added (`_derived_sites`): RM352's alleles, D9's mark.
        out = out.with_columns(
            pl.when(derive_added).then(pl.lit(EvidenceBasis.REF_BLOCK.value)).otherwise(pl.col("evidence_basis").cast(pl.String)).cast(CALLS["evidence_basis"]).alias("evidence_basis"),
        )
    if out["_reanchor"].any():
        out = pl.concat([out.filter(~pl.col("_reanchor")), _reanchored(out.filter(pl.col("_reanchor")))], how="vertical")
    swapped = out.filter(pl.col("_swap") & ~pl.col("_array"))
    if swapped.height:
        out = pl.concat([out.filter(~(pl.col("_swap") & ~pl.col("_array"))), _swap(swapped, declarations, counts)], how="vertical")
    grown = pl.col("_add").fill_null(False) & ~pl.col("_array")
    if out.select(grown.any()).item():
        out = pl.concat([out.filter(~grown), _added(out.filter(grown), declarations, counts)], how="vertical")
    # Array rows (no REF read from the source) take their ALTs from the genotype against the new REF, as
    # resolve_ref derives them: the observed alleles other than REF, sorted, with `gt` indexing `[ref] + alts`.
    redo = pl.col("_array") & (pl.col("_swap") | pl.col("_minus") | pl.col("_add").fill_null(False))
    if out.select(redo.any()).item():
        out = _derive_array_alleles(out.with_columns(redo.alias("_array")), Counter())
    return out.select(calls_columns(out))


def _swap(rows: pl.DataFrame, declarations: tuple[ExtraDeclaration, ...] = (), counts: Counter[str] | None = None) -> pl.DataFrame:
    """VCF rows whose target REF is one of their ALTs: that ALT becomes REF and the old REF takes its
    place among the ALTs; the genotype's indices follow. Few rows, so plain Python.

    A kept per-allele list (`extra_per_allele`, SCHEMA.md Decision 9 B) follows: a Number R list swaps
    REF's value with that ALT's; a Number A list, which holds no value for REF, keeps every other ALT's
    and is missing at that ALT, now the old REF, whose value it never held (the swapped ALT's own value
    has no place in a list over the ALTs). A FORMAT list over the genotypes (`extra_per_genotype`, RM313)
    is reordered by the genotype permutation the swap implies, at the ploidy the call's GT shows
    (`_swapped_genotypes`). A list that does not hold its declared count is withheld, and a G list on a
    call with no genotype to show its ploidy (no GT, or `.`, which reads as none). Each is counted in `counts` (`extra_a_swapped`,
    `extra_lists_unfit`, `extra_g_no_ploidy`)."""
    per_allele = extra_per_allele(rows.schema, declarations)
    per_genotype = extra_per_genotype(rows.schema, declarations)
    kept = rows[EXTRA].to_list() if per_allele or per_genotype else []
    alts_out: list[list[str]] = []
    gts_out: list[list[int | None] | None] = []
    for index, (old_ref, alts, gt, new_ref) in enumerate(rows.select("_lifted_ref", "alts", "gt", "ref").iter_rows()):
        k = alts.index(new_ref) + 1
        swapped = list(alts)
        swapped[k - 1] = old_ref
        alts_out.append(swapped)
        gts_out.append(None if gt is None else [None if g is None else k if g == 0 else 0 if g == k else g for g in gt])
        if kept and kept[index] is not None:
            kept[index] = _swapped_extra(
                kept[index], per_allele, per_genotype, k, len(alts), None if gt is None else len(gt), counts if counts is not None else Counter()
            )
    swapped_rows = rows.with_columns(pl.Series("alts", alts_out, dtype=CALLS["alts"]), pl.Series("gt", gts_out, dtype=CALLS["gt"]))
    if kept:
        swapped_rows = swapped_rows.with_columns(pl.Series(EXTRA, kept, dtype=rows.schema[EXTRA]))
    return swapped_rows


def _added(rows: pl.DataFrame, declarations: tuple[ExtraDeclaration, ...] = (), counts: Counter[str] | None = None) -> pl.DataFrame:
    """Stated rows whose target REF is none of their alleles (RM352): the target's REF stays REF, the row's own
    REF, as lifted, becomes the first ALT before its ALTs in their order, and every genotype index moves up one.
    `gt_alleles`, `source_alleles` and the vectors over them (`gl`, `gp`, `ad`) are unchanged: the vectors give no
    value for the added allele, so `write_vcf` writes its slots missing. A per-ALT column (`alt_copy_numbers`,
    `sv_claim`, `svlen`) gains a missing first slot, for the old REF, whose value the source did not state. A kept
    per-allele list (Number R or A) gains a missing value there too, and a FORMAT per-genotype list is re-placed at
    the ploidy the call's GT shows, every genotype holding the added allele missing (`schema.genotypes_shifted`);
    one that does not hold its declared count is withheld, as on a swap. Few rows, so plain Python."""
    counts = counts if counts is not None else Counter()
    per_allele = extra_per_allele(rows.schema, declarations)
    per_genotype = extra_per_genotype(rows.schema, declarations)
    kept = rows[EXTRA].to_list() if per_allele or per_genotype else []
    columns: dict[str, list] = {name: [] for name in ("alts", "gt", "alt_copy_numbers", "sv_claim", "svlen")}
    for index, (old_ref, alts, gt, *per_alt) in enumerate(rows.select("_lifted_ref", "alts", "gt", "alt_copy_numbers", "sv_claim", "svlen").iter_rows()):
        columns["alts"].append([old_ref, *alts])
        columns["gt"].append(None if gt is None else [None if g is None else g + 1 for g in gt])
        for name, values in zip(("alt_copy_numbers", "sv_claim", "svlen"), per_alt):
            columns[name].append(None if values is None else [None, *values])
        if kept and kept[index] is not None:
            kept[index] = _added_extra(kept[index], per_allele, per_genotype, len(alts), None if gt is None else len(gt), counts)
    added = rows.with_columns(*[pl.Series(name, values, dtype=rows.schema[name]) for name, values in columns.items()])
    if kept:
        added = added.with_columns(pl.Series(EXTRA, kept, dtype=rows.schema[EXTRA]))
    return added


def _added_extra(extra: dict, per_allele: dict[str, str], per_genotype: list[str], n: int, ploidy: int | None, counts: Counter[str]) -> dict:
    """One added row's `extra` (`_added`): over its `n` ALTs before the REF was added, a per-allele list gains a
    missing first value for the old REF (its ALT slot is now first), and a per-genotype list is re-placed at
    `ploidy`; a list that does not hold its declared count, or a G list with no ploidy to show, is withheld."""
    out = dict(extra)
    unfit = no_ploidy = False
    for name, number in per_allele.items():
        values = extra[name]
        if values is None:
            continue
        if len(values) != (n if number == "A" else n + 1):
            out[name], unfit = None, True
            continue
        out[name] = [None, *values]
    for name in per_genotype:
        values = extra[name]
        if values is None:
            continue
        if not ploidy:
            out[name], no_ploidy = None, True
            continue
        if len(values) != math.comb(n + ploidy, ploidy):
            out[name], unfit = None, True
            continue
        out[name] = genotypes_shifted(values, n + 1, ploidy)
    counts["extra_lists_unfit"] += unfit
    counts["extra_g_no_ploidy"] += no_ploidy
    return out


def _swapped_extra(
    extra: dict, per_allele: dict[str, str], per_genotype: list[str], k: int, n: int, ploidy: int | None, counts: Counter[str]
) -> dict:
    """One swapped row's `extra` with its per-allele lists following REF and ALT `k` of its `n` ALTs and
    its per-genotype lists reordered at `ploidy` (`_swap`), a list left with no value missing whole, as a
    source writing `.` reads."""
    out = dict(extra)
    unfit = dropped = no_ploidy = False
    for name, number in per_allele.items():
        values = extra[name]
        if values is None:
            continue
        if len(values) != (n if number == "A" else n + 1):
            out[name], unfit = None, True
            continue
        moved = list(values)
        if number == "R":
            moved[0], moved[k] = values[k], values[0]
        else:
            dropped = dropped or values[k - 1] is not None
            moved[k - 1] = None
        out[name] = moved if any(value is not None for value in moved) else None
    for name in per_genotype:
        values = extra[name]
        if values is None:
            continue
        if not ploidy:
            out[name], no_ploidy = None, True
            continue
        if len(values) != math.comb(n + ploidy, ploidy):
            out[name], unfit = None, True
            continue
        out[name] = _swapped_genotypes(values, k, n + 1, ploidy)
    counts["extra_lists_unfit"] += unfit
    counts["extra_a_swapped"] += dropped
    counts["extra_g_no_ploidy"] += no_ploidy
    return out


def _swapped_genotypes(values: list, k: int, alleles: int, ploidy: int) -> list:
    """A per-genotype list over `alleles` alleles at `ploidy`, reordered for REF and ALT `k` changing
    places: the value of each genotype moves to the genotype its alleles name once 0 and `k` swap."""
    order = genotype_order(alleles, ploidy)
    index = {genotype: position for position, genotype in enumerate(order)}
    moved = list(values)
    for position, genotype in enumerate(order):
        renamed = tuple(sorted(k if a == 0 else 0 if a == k else a for a in genotype))
        moved[index[renamed]] = values[position]
    return moved


def _warnings(
    counts: Counter[str],
    reasons: dict[str, int],
    block_report: pl.DataFrame,
    chain: Chain,
    store: ReferenceStore,
    source: str,
    target: str,
    positions: _Positions | None = None,
) -> list[str]:
    positions = positions if positions is not None else _ChainPositions(chain)
    texts = REASON_TEXT
    source_label = store.assembly_label(source) or source
    target_label = store.assembly_label(target) or target
    lines = [
        f"{counts['lifted']} of {counts['rows']} row(s) lifted from {source_label} to {target_label} through chain {chain.name} "
        f"(sha256 {chain.sha256}){positions.note}; REF read from collection {target}"
    ]
    if counts["swapped"]:
        lines.append(f"{counts['swapped']} lifted row(s) had the target's REF as an ALT: REF and that ALT swapped, the genotype re-indexed")
    if counts["ref_added"]:
        lines.append(
            f"{counts['ref_added']} lifted row(s) had a target REF that is none of their alleles: it was added as REF, the row's own REF "
            f"and ALTs kept after it as ALTs, the genotype re-indexed ({counts['repeat_added']} of them indels in a repeat); gl, gp and ad "
            "stay over source_alleles, which give no value for the added allele"
        )
    if counts["extra_lists_withheld"]:
        lines.append(extra_withheld_warning(counts["extra_lists_withheld"], "a swapped row's REF and ALT changed places, or the target's REF was added"))
    if counts["extra_lists_unfit"]:
        lines.append(extra_unfit_warning(counts["extra_lists_unfit"], "a swapped row's REF and ALT changed places, or the target's REF was added"))
    if counts["extra_a_swapped"]:
        lines.append(
            f"{counts['extra_a_swapped']} swapped row(s) had a kept per-ALT list in extra (keep_fields, Number=A) lose the value of "
            "the ALT that became REF, which a list over the ALTs has no place for; the old REF, now that ALT, has no value "
            "there either: missing"
        )
    if counts["extra_g_no_ploidy"]:
        lines.append(
            f"{counts['extra_g_no_ploidy']} swapped or added row(s) had a kept per-genotype list in extra (keep_fields, FORMAT Number=G) "
            "withheld: the call has no genotype to show the ploidy its genotypes are ordered at (no GT, or a GT of `.`)"
        )
    if counts["array_unknown"]:
        lines.append(
            f"{counts['array_unknown']} swapped or minus-strand row(s) had source_ref_read unknown (a store migrated from before "
            "schema 0.0.27 could not tell whether the source stated their REF): routed by the rule before it, a facet read "
            "by the VCF loader as stated, any other row with no source_ref as an array row whose ALTs are derived again from "
            "its genotype; load the source again to route them by the marker"
        )
    if counts["extra_lists_rederived"]:
        lines.append(
            f"{counts['extra_lists_rederived']} row(s) had kept list field(s) in extra (keep_fields) withheld: an array row's ALTs "
            "were derived again from its genotype on the target (a swap or a minus strand), sorted, and no declaration maps a list onto them"
        )
    if counts["minus"]:
        lines.append(f"{counts['minus']} lifted row(s) on minus-strand chain blocks: alleles reverse-complemented")
    if counts["sv_lifted"]:
        lines.append(
            f"{counts['sv_lifted']} lifted row(s) were symbolic SVs or copy-number segments, placed by both ends (length within "
            f"{SV_LENGTH_TOLERANCE:.0%}), {counts['sv_minus']} of them on minus-strand blocks (cipos and ciend mirrored and swapped)"
        )
    if counts["bnd_lifted"]:
        lines.append(
            f"{counts['bnd_lifted']} lifted row(s) were breakends, each mate lifted through the chain and named inside ALT as the target "
            f"collection names it; {counts['bnd_minus']} with POS on a minus-strand block (t reverse-complemented to the brackets' other "
            f"side, cipos mirrored), {counts['bnd_mate_minus']} mate(s) on one (brackets turned, ciend mirrored)"
        )
    if counts["bnd_mate_assembly"]:
        lines.append(
            f"{counts['bnd_mate_assembly']} breakend mate(s) on a contig of the ##assembly file kept as written (no chain moves it; "
            "the brackets turned by POS's strand alone)"
        )
    mate_causes = sorted(key for key in counts if key.startswith("bnd_mate:"))
    if mate_causes:
        lines.append(
            "breakend mate(s) not lifted, by the mate position's reason: " + ", ".join(f"{counts[key]} {key.removeprefix('bnd_mate:')}" for key in mate_causes)
        )
    if counts["reanchored"]:
        lines.append(
            f"{counts['reanchored']} of them indels re-anchored on the target's base before the lifted span (one base left); "
            "run normalize on the lifted facet to left-align them on the target"
        )
    if counts["gap_lifted"]:
        lines.append(
            f"{counts['gap_lifted']} lifted row(s) crossed a gap of one chain (under {GAP_LIMIT} bases each side) outside the bases "
            "they change: REF read over the lifted span, each allele's change put into the target's sequence there"
        )
    if counts["repeat_lifted"]:
        lines.append(
            f"{counts['repeat_lifted']} lifted indel(s) sat in a repeat whose length differs between the assemblies (a gap of the chain "
            "where they could equally sit): each allele's haplotype over the repeat compared with the target's sequence there, "
            f"{counts['repeat_swapped']} of them swapped, alleles trimmed as normalize trims"
        )
    if counts["gap_base_rows"] or counts["gap_base_block_bases"]:
        lines.append(
            f"{counts['gap_base_rows']} single-base row(s) and {counts['gap_base_block_bases']} block base(s) in a gap of exactly one base on "
            "both sides of one chain read as aligned, at the offset of the blocks either side; REF compared on the target as on any row"
        )
    if counts["derived_site_rows"] or counts["derived_block_rows"]:
        lines.append(
            f"{counts['derived_block_rows'] + counts['derived_site_rows']} row(s) derived from a reference call where the target writes "
            f"another base ({counts['derived_block_rows']} from ref blocks' bases, {counts['derived_site_rows']} from single-base 0/0 records "
            "with no ALT): REF the target's base, ALT the source's, every haplotype that ALT, evidence_basis ref_block; no caller called "
            "them variants (RM355)"
        )
    if counts["derived_added_rows"]:
        lines.append(
            f"{counts['derived_added_rows']} 0/0 record(s) naming an ALT lifted with the target's REF added, every haplotype the source's "
            "REF, now an ALT: a reference call re-spelled against the target, marked evidence_basis ref_block (RM352, RM355)"
        )
    if counts["derived_block_no_ploidy"]:
        lines.append(
            f"{counts['derived_block_no_ploidy']} ref block base(s) the target writes otherwise not derived: the block states no "
            "ploidy (no GT kept, schema before 0.0.29, or none written) and no likelihoods, so the genotype it implies is unknown; "
            "left behind [ref_mismatch_after_lift]"
        )
    if counts["derived_block_not_base"]:
        lines.append(
            f"{counts['derived_block_not_base']} ref block base(s) the target writes otherwise not derived: a base on either "
            "assembly is not A, C, G or T; left behind [ref_mismatch_after_lift]"
        )
    if counts["dosage_flipped"]:
        lines.append(
            f"{counts['dosage_flipped']} swapped row(s): dosage carried as ploidy minus dosage (it counted the old ALT, now REF; "
            "the ploidy is the genotype's length)"
        )
    if counts["dosage_withheld"]:
        lines.append(
            f"{counts['dosage_withheld']} swapped row(s): dosage withheld (it counted the other allele, and the row has more than one ALT, "
            "no genotype to show its ploidy, a dosage past that ploidy, or ALTs derived again from an array genotype)"
        )
    if counts["dosage_added_withheld"]:
        lines.append(f"{counts['dosage_added_withheld']} row(s) with the target's REF added: dosage withheld (it counted one ALT of what are now several)")
    if counts["copy_numbers_withheld"]:
        lines.append(f"{counts['copy_numbers_withheld']} swapped row(s): alt_copy_numbers withheld (the swapped ALT's slot now holds the old REF)")
    if counts["sv_claims_withheld"]:
        lines.append(f"{counts['sv_claims_withheld']} swapped row(s): sv_claim withheld (the swapped ALT's slot now holds the old REF)")
    if counts["svlen_withheld"]:
        lines.append(
            f"{counts['svlen_withheld']} lifted row(s): svlen withheld on their deletions, duplications, inversions and copy-number "
            "alleles, whose extent changed length in the lift (the stated length counted the source reference's bases); "
            "an <INS>'s carries"
        )
    if counts["svlen_swapped"]:
        lines.append(f"{counts['svlen_swapped']} swapped row(s): svlen withheld (the swapped ALT's slot now holds the old REF)")
    if counts["other_contig"]:
        lines.append(f"{counts['other_contig']} row(s) lifted to another contig than their source's; phase sets cleared on {counts['phase_cleared']}")
    for reason, count in reasons.items():
        lines.append(f"{count} row(s) not lifted: {texts[reason]} [{reason}]")
    if counts["blocks"]:
        lines.append(
            f"{counts['blocks']} block(s): {counts['blocks_whole']} lifted whole, {counts['blocks_split']} lifted in part or cut at a chain "
            f"gap or edge, {counts['blocks_left']} left behind; {counts['block_pieces']} lifted block(s) written, kind, GQ, MIN_DP and GL "
            "unchanged; the lifted facet's absence_means is unknown"
        )
    if counts["block_minus"] or counts["block_other_contig"]:
        lines.append(
            f"{counts['block_minus']} lifted block(s) on minus-strand chain blocks, {counts['block_other_contig']} on another contig than their source's"
        )
    for reason, pieces, bases in block_report.iter_rows():
        lines.append(f"{bases} block base(s) in {pieces} piece(s) not lifted: {texts[reason]} [{reason}]")
    if counts["block_overlaps"]:
        lines.append(
            f"{counts['block_overlaps']} lifted block(s) overlap another on the target (two source regions the chain sends to one place); both kept"
        )
    return lines
