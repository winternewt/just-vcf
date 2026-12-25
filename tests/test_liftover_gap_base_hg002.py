"""RM351 on real data: HG002's bases in a gap of one chain, carried to GRCh38 and checked against GIAB's benchmark.

Opt-in. GIAB HG002 v4.2.1's GRCh37 and GRCh38 benchmark VCFs and their confident regions
(`*_benchmark_noinconsistent.bed`) in `JUST_VCF_GIAB_DIR` (a VCF may be a cut of the contigs used), a store
holding GRCh37 and GRCh38 (`JUST_VCF_TEST_REFERENCE_DIR`, any autosomes it holds once in both) and UCSC's
hg19ToHg38 chain (`JUST_VCF_TEST_CHAIN_DIR`). Public data only; counts only, no record is printed.

The sites are the bases where the two references differ by one base, as the chain aligns them: a base in a gap
of exactly `k` bases on both sides of one chain (`k` from 1 to 5) that no block of any chain covers, and a base inside
a block, each where the two references write it differently (the pm's count; a gap's base both write alike would
agree wherever the benchmark has no record). At each site confident in both benchmarks, HG002's GRCh37 genotype
(the benchmark's SNV record there, or the source's base twice where it has none) is carried to the base the
aligned reading gives on GRCh38 (the offset of the block before the gap, or the block's own) and compared with
the GRCh38 benchmark there (its SNV record, or the target's base twice). A site an indel record overlaps on
either side is not compared.

What it shows (docs/proposals/PROPOSAL_LIFTOVER_RECOVERY.md, measured by the pm on chr21 and chr22): every
one-base gap's site agrees, called and reference, so `liftover` reads a single-base row there as aligned; a
longer equal gap's reference sites do not all agree, which is why those stay unlifted, and which shows the check
can fail. Then `liftover` itself: every called site in a one-base gap lifts to that base with the person's bases,
swapped where GRCh38's base is their ALT; every one in a longer gap stays `no_chain_block`; a one-base gap's
reference base, as a one-base block, lifts where the target writes the source's base, and where it does not is the
variant the reference call implies on GRCh38 (RM355, D9: the person's base as ALT on GRCh38's, which agrees with
the benchmark there), and a longer gap's stays `no_chain_block`.
"""

import gzip
from bisect import bisect_right
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

import polars as pl
import pytest

from just_vcf import ReferenceStore, liftover, load, read_chain, resolve_ref

CHAIN = "hg19ToHg38.over.chain.gz"
VCF37, VCF38 = "HG002_GRCh37_*v4.2.1*benchmark*.vcf.gz", "HG002_GRCh38_*v4.2.1*benchmark*.vcf.gz"
BED37, BED38 = "HG002_GRCh37_*v4.2.1*benchmark*.bed", "HG002_GRCh38_*v4.2.1*benchmark*.bed"
LONGEST = 5
"""The longest equal gap counted: the control, gaps of 2 to `LONGEST` bases on both sides."""
_COMP = str.maketrans("ACGT", "TGCA")


@dataclass(frozen=True)
class Site:
    chrom: str
    g: int
    """0-based GRCh37 position."""
    q: int
    """0-based forward GRCh38 position the aligned reading gives."""
    minus: bool
    case: str
    """`gap1`, `gap2_5` or `block`."""


@dataclass(frozen=True)
class Inputs:
    store: ReferenceStore
    source: str
    target: str
    chain: Path
    contigs: list[str]
    """The autosomes the store holds once in both assemblies and both VCFs have records on."""
    sequences: dict[tuple[str, str], str]
    """(assembly, chrom) to the contig's upper-case sequence."""
    records37: "dict[str, dict[int, list[Record]]]"
    records38: "dict[str, dict[int, list[Record]]]"
    bed37: Path
    bed38: Path


def _one(directory: Path, pattern: str) -> Path:
    found = sorted(directory.glob(pattern))
    if not found:
        pytest.skip(f"{directory} holds no {pattern}")
    return found[0]


@pytest.fixture(scope="module")
def inputs(giab_dir: Path, test_reference_dir: Path, test_chain_dir: Path) -> Inputs:
    vcf37, vcf38, bed37, bed38 = (_one(giab_dir, pattern) for pattern in (VCF37, VCF38, BED37, BED38))
    chain = test_chain_dir / CHAIN
    if not chain.is_file():
        pytest.skip(f"{chain} is absent")
    store = ReferenceStore.open(test_reference_dir)
    by_label = {store.assembly_label(digest): digest for digest in store.collections()}
    if not {"GRCh37", "GRCh38"} <= set(by_label):
        pytest.skip(f"{test_reference_dir} holds no GRCh37 and GRCh38 collections")
    held = [{chrom: one[0] for chrom, one in store.contigs_by_chrom(by_label[label]).items() if len(one) == 1} for label in ("GRCh37", "GRCh38")]
    autosomes = [chrom for chrom in (str(n) for n in range(1, 23)) if chrom in held[0] and chrom in held[1]]
    records37, records38 = read_vcf(vcf37, autosomes), read_vcf(vcf38, autosomes)
    # A VCF may be a cut: a contig it has no record on would read as reference everywhere.
    contigs = [chrom for chrom in autosomes if records37[chrom] and records38[chrom]]
    if not contigs:
        pytest.skip("no autosome is held in both assemblies by the store and has records in both VCFs")
    sequences = {
        (label, chrom): store.fetch(one[chrom], [(0, one[chrom].length)])[0].upper() for label, one in zip(("GRCh37", "GRCh38"), held) for chrom in contigs
    }
    return Inputs(store, by_label["GRCh37"], by_label["GRCh38"], chain, contigs, sequences, records37, records38, bed37, bed38)


class Regions:
    """A BED's intervals on one contig, for membership."""

    def __init__(self, intervals: list[tuple[int, int]]) -> None:
        self.starts = [start for start, _ in intervals]
        self.ends = [end for _, end in intervals]

    def __contains__(self, x: int) -> bool:
        index = bisect_right(self.starts, x) - 1
        return index >= 0 and x < self.ends[index]


def read_bed(path: Path, contigs: list[str]) -> dict[str, Regions]:
    found: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for line in path.read_text().splitlines():
        chrom, start, end = line.split("\t")[:3]
        chrom = chrom.removeprefix("chr")
        if chrom in contigs:
            found[chrom].append((int(start), int(end)))
    return {chrom: Regions(sorted(found[chrom])) for chrom in contigs}


@dataclass(frozen=True)
class Record:
    pos: int
    """0-based."""
    ref: str
    alts: list[str]
    gt: list[int]

    @property
    def snv(self) -> bool:
        return len(self.ref) == 1 and all(len(alt) == 1 for alt in self.alts)

    def bases(self) -> list[str]:
        alleles = [self.ref, *self.alts]
        return sorted(alleles[index] for index in self.gt)


def read_vcf(path: Path, contigs: list[str]) -> dict[str, dict[int, list[Record]]]:
    """Each record by every 0-based position its REF covers, per contig."""
    found: dict[str, dict[int, list[Record]]] = {chrom: defaultdict(list) for chrom in contigs}
    wanted = {*contigs, *(f"chr{chrom}" for chrom in contigs)}
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if fields[0] not in wanted:
                continue
            gt = fields[9].split(":")[fields[8].split(":").index("GT")]
            record = Record(int(fields[1]) - 1, fields[3].upper(), [alt.upper() for alt in fields[4].split(",")], [int(i) for i in gt.replace("|", "/").split("/")])
            for at in range(record.pos, record.pos + len(record.ref)):
                found[fields[0].removeprefix("chr")][at].append(record)
    return found


def genotype(records: dict[int, list[Record]], regions: Regions, at: int, base: str) -> list[str] | None:
    """The benchmark's bases at `at`: its SNV record's, or `base` twice where it has none and `at` is confident.
    None where it cannot say: outside the confident regions, or a record other than one SNV at `at` overlaps it."""
    if at not in regions:
        return None
    here = records.get(at, [])
    if not here:
        return [base, base]
    if len(here) == 1 and here[0].snv and here[0].pos == at:
        return here[0].bases()
    return None


class Depth:
    """How many blocks of any chain cover each base of one source contig, as runs between breakpoints."""

    def __init__(self, intervals: list[tuple[int, int]]) -> None:
        events = sorted([(start, 1) for start, _ in intervals] + [(end, -1) for _, end in intervals])
        self.at, self.depth = [0], [0]
        for x, step in events:
            if x != self.at[-1]:
                self.at.append(x)
                self.depth.append(self.depth[-1])
            self.depth[-1] += step

    def __call__(self, x: int) -> int:
        return self.depth[bisect_right(self.at, x) - 1]


def differing(a: str, b: str) -> list[int]:
    """Offsets where two texts of one length differ, found by halving the stretches that do."""
    found, stack = [], [(0, len(a))]
    while stack:
        lo, hi = stack.pop()
        if a[lo:hi] == b[lo:hi]:
            continue
        if hi - lo <= 64:
            found += [i for i in range(lo, hi) if a[i] != b[i]]
            continue
        stack += [((lo + hi) // 2, hi), (lo, (lo + hi) // 2)]
    return sorted(found)


def sites(inputs: Inputs) -> list[Site]:
    """Every base where the chain says the references differ by one base, read from the chain's lines here
    (not from `liftover`'s own reading of them), with its aligned position on GRCh38."""
    blocks = read_chain(inputs.chain).blocks
    found: list[Site] = []
    for chrom in inputs.contigs:
        mine = blocks.filter(pl.col("t_chrom") == chrom).sort("chain", "block")
        if mine.is_empty():
            continue
        source, target = inputs.sequences[("GRCh37", chrom)], inputs.sequences[("GRCh38", chrom)]
        depth = Depth(list(zip(mine["t_start"], mine["t_end"])))
        rows = mine.select("chain", "t_start", "t_end", "q_chrom", "q_start", "q_size", "q_minus").rows()
        for (chain, t0, t1, q_chrom, q0, q_size, minus), nxt in zip(rows, [*rows[1:], None]):
            if q_chrom.removeprefix("chr") != chrom:
                continue

            def forward(t: int, t0: int = t0, q0: int = q0, q_size: int = q_size, minus: bool = minus) -> int:
                q = q0 + (t - t0)
                return q_size - 1 - q if minus else q

            # Inside the block: bases the two references write differently, covered by this block alone.
            lo, hi = sorted((forward(t0), forward(t1 - 1)))
            image = target[lo : hi + 1]
            image = image[::-1].translate(_COMP) if minus else image
            for offset in differing(source[t0:t1], image):
                t = t0 + offset
                if "N" not in (source[t], image[offset]) and depth(t) == 1:
                    found.append(Site(chrom, t, forward(t), minus, "block"))
            if nxt is None or nxt[0] != chain:
                continue
            dt, dq = nxt[1] - t1, nxt[4] - (q0 + t1 - t0)
            if dt == dq and 1 <= dt <= LONGEST and all(depth(t) == 0 for t in range(t1, t1 + dt)):
                for t in range(t1, t1 + dt):
                    base = target[forward(t)].translate(_COMP) if minus else target[forward(t)]
                    if source[t] != base and "N" not in (source[t], base):
                        found.append(Site(chrom, t, forward(t), minus, "gap1" if dt == 1 else "gap2_5"))
    return found


@dataclass(frozen=True)
class Compared:
    site: Site
    kind: str
    """`called` or `reference`."""
    person: list[str]
    """HG002's GRCh37 bases, as the target's strand reads them."""
    record: Record | None
    agree: bool
    source: str
    """GRCh37's base at the site."""


def compare(inputs: Inputs, found: list[Site]) -> list[Compared]:
    """Each site confident in both benchmarks, HG002's GRCh37 bases carried to the aligned position and compared."""
    v37, v38 = inputs.records37, inputs.records38
    b37, b38 = read_bed(inputs.bed37, inputs.contigs), read_bed(inputs.bed38, inputs.contigs)
    out: list[Compared] = []
    for site in found:
        source, target = inputs.sequences[("GRCh37", site.chrom)], inputs.sequences[("GRCh38", site.chrom)]
        before = genotype(v37[site.chrom], b37[site.chrom], site.g, source[site.g])
        after = genotype(v38[site.chrom], b38[site.chrom], site.q, target[site.q])
        if before is None or after is None:
            continue
        person = sorted(base.translate(_COMP) for base in before) if site.minus else before
        here = v37[site.chrom].get(site.g, [])
        out.append(Compared(site, "called" if here else "reference", person, here[0] if here else None, person == after, source[site.g]))
    return out


def table(compared: list[Compared]) -> dict[tuple[str, str], tuple[int, int]]:
    """(case, kind) to (sites, sites that agree on GRCh38)."""
    sites_, agree = Counter(), Counter()
    for one in compared:
        sites_[(one.site.case, one.kind)] += 1
        agree[(one.site.case, one.kind)] += one.agree
    return {key: (sites_[key], agree[key]) for key in sorted(sites_)}


def gap_vcf(path: Path, compared: list[Compared], inputs: Inputs) -> Path:
    """The gap sites as rows: a called site as the benchmark's own SNV (its bases and genotype only), a reference
    site as a one-base reference block."""
    lines = [
        "##fileformat=VCFv4.2",
        *(f"##contig=<ID={chrom},length={len(inputs.sequences[('GRCh37', chrom)])}>" for chrom in inputs.contigs),
        '##ALT=<ID=NON_REF,Description="Any other allele">',
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002",
    ]
    body = []
    for index, one in enumerate(compared):
        site = one.site
        if one.record is not None:
            gt = "/".join(str(i) for i in one.record.gt)
            body.append((site.chrom, site.g, f"{site.chrom}\t{site.g + 1}\tc{index}\t{one.record.ref}\t{','.join(one.record.alts)}\t50\tPASS\t.\tGT\t{gt}"))
        else:
            body.append((site.chrom, site.g, f"{site.chrom}\t{site.g + 1}\tr{index}\t{one.source}\t<NON_REF>\t.\t.\tEND={site.g + 1}\tGT\t0/0"))
    body.sort(key=lambda entry: (inputs.contigs.index(entry[0]), entry[1]))
    path.write_text("\n".join([*lines, *(line for *_, line in body)]) + "\n")
    return path


def test_hg002_bases_in_a_one_base_gap_agree_on_grch38_and_lift(inputs: Inputs, tmp_path: Path) -> None:
    compared = compare(inputs, sites(inputs))
    counts = table(compared)
    # One-base gaps: every site agrees, called and reference. Longer equal gaps: some reference site does not,
    # the control showing the check can fail; the called ones all agree here too.
    for kind in ("called", "reference"):
        n, agree = counts.get(("gap1", kind), (0, 0))
        assert n > 0 and agree == n, (kind, counts)
    n, agree = counts.get(("gap2_5", "reference"), (0, 0))
    assert agree < n, counts
    n, agree = counts.get(("block", "called"), (0, 0))
    assert n > 0 and agree == n, counts

    gaps = [one for one in compared if one.site.case != "block"]
    vcf = gap_vcf(tmp_path / "gaps.g.vcf", gaps, inputs)
    resolved = resolve_ref(load(vcf), inputs.store, collection=inputs.source)
    lifted = liftover(resolved, inputs.chain, inputs.store, target=inputs.target)
    report = {r["ids"][0]: r for r in lifted.report.collect().iter_rows(named=True)}
    rows = lifted.loaded.calls.collect()
    calls = {r["ids"][0]: r for r in rows.iter_rows(named=True) if r["ids"]}
    # The rows derived from the one-base reference blocks where GRCh38 writes another base (RM355), by position.
    derived = {(r["chrom"], r["pos"] - 1): r for r in rows.iter_rows(named=True) if r["evidence_basis"] == "ref_block"}
    pieces = {(r["chrom"], r["pos"] - 1) for r in lifted.loaded.blocks.collect().iter_rows(named=True) if r["end_pos"] == r["pos"]}
    # Each site's fate, by case and kind; one that is not what the aligned reading says is counted as wrong, so a
    # failure names counts, never a site.
    fates: Counter[tuple[str, str, str]] = Counter()
    for index, one in enumerate(gaps):
        site = one.site
        target_base = inputs.sequences[("GRCh38", site.chrom)][site.q]
        if one.record is not None:
            fate = report[f"c{index}"]
            if site.case == "gap1":
                call = calls.get(f"c{index}")
                right = (fate["lift_reason"], fate["lift_chrom"], fate["lift_pos"]) == (None, site.chrom, site.q + 1)
                right = right and call is not None and call["ref"] == target_base
                right = right and sorted([call["ref"], *call["alts"]][i] for i in call["gt"]) == one.person
                outcome = ("swapped" if fate["lift_swapped"] else "kept") if right else f"wrong: {fate['lift_reason']}"
            else:
                outcome = "no_chain_block" if fate["lift_reason"] == "no_chain_block" else f"wrong: {fate['lift_reason']}"
            fates[(site.case, "called", outcome)] += 1
        else:
            lifted_here = (site.chrom, site.q) in pieces
            if site.case == "gap1":
                # The person's base differs from the target's at every site counted, so the block's base leaves the
                # block and is a derived row there (RM355): GRCh38's base as REF, the person's as ALT, hom-ALT at the
                # contig's calls' ploidy (the blocks state no likelihoods), which is the benchmark's genotype.
                row = derived.get((site.chrom, site.q))
                right = not lifted_here and one.person[0] != target_base and row is not None
                right = right and row["ref"] == target_base and sorted(row["alts"][0] for _ in row["gt"]) == one.person
                outcome = "derived" if right else "wrong"
            else:
                outcome = "no_chain_block" if not lifted_here else "wrong"
            fates[(site.case, "reference", outcome)] += 1
    assert not [key for key in fates if key[2].startswith("wrong")], dict(fates)
    # Every site counted is one where the references differ, so each called one lifts swapped: the target's base is
    # one of the person's alleles at every such site, as the pm found.
    assert fates[("gap1", "called", "swapped")] == counts[("gap1", "called")][0], dict(fates)
    left = Counter()
    for (_, kind, outcome), n in fates.items():
        if kind == "reference" and outcome != "derived":
            left[outcome] += n
    assert lifted.block_reasons == dict(sorted(left.items()))
    assert len(derived) == fates[("gap1", "reference", "derived")] == counts[("gap1", "reference")][0], dict(fates)


def test_rm356s_cases_on_a_one_base_gap_are_counted(inputs: Inputs) -> None:
    """RM356, counted before building: HG002's benchmark records on the contigs held that reach a one-base gap's base
    other than as a single-base row (RM351's case), and the gap bases both references write alike.

    Cases (1) an indel anchored on the gap base, (2) an indel or MNV whose REF span runs over it beyond its first
    base, and (4) a gap base the two references write alike, whose branch (step 3 keeping the row) the synthetic
    tests alone reach. Case (3), SV ends and breakend mates, needs SV calls, which the benchmark has none of. Read off
    the chain's lines and the benchmark's records here, not off `liftover`. docs/SCHEMA.md ("Lifting", step 2a)
    gives the genome-wide counts: none of these was worth building."""
    blocks = read_chain(inputs.chain).blocks
    gaps: dict[str, dict[int, bool]] = {}
    for chrom in inputs.contigs:
        mine = blocks.filter(pl.col("t_chrom") == chrom).sort("chain", "block")
        depth = Depth(list(zip(mine["t_start"], mine["t_end"])))
        source, target = inputs.sequences[("GRCh37", chrom)], inputs.sequences[("GRCh38", chrom)]
        found: dict[int, bool] = {}
        rows = mine.select("chain", "t_start", "t_end", "q_chrom", "q_start", "q_size", "q_minus").rows()
        for (chain, t0, t1, q_chrom, q0, q_size, minus), nxt in zip(rows, [*rows[1:], None]):
            if nxt is None or nxt[0] != chain or q_chrom.removeprefix("chr") != chrom:
                continue
            if nxt[1] - t1 == 1 and nxt[4] - (q0 + t1 - t0) == 1 and depth(t1) == 0:
                q = q0 + (t1 - t0)
                base = target[q_size - 1 - q].translate(_COMP) if minus else target[q]
                found[t1] = source[t1] == base
        gaps[chrom] = found
    cases: Counter[str] = Counter()
    for chrom, found in gaps.items():
        for g, same in found.items():
            cases["gap_bases"] += 1
            cases["references_agree"] += same
            for record in inputs.records37[chrom].get(g, []):
                if record.snv:
                    cases["single_base"] += 1
                elif record.pos == g:
                    cases["anchored_on_gap"] += 1
                else:
                    cases["span_over_gap"] += 1
    print(f"\nRM356 HG002 benchmark on chr{', chr'.join(inputs.contigs)}: {dict(sorted(cases.items()))}")
    assert cases["gap_bases"] > 0 and cases["single_base"] > 0, cases
    # A tripwire: should a chain write a one-base gap whose base both references write alike, the branch can be
    # checked on real data at last, and this test is the place to do it.
    assert cases["references_agree"] == 0, "a one-base gap's base both references write alike: check RM356 (4) against GIAB here"
