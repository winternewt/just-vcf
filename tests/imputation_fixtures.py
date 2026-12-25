"""Synthetic people, a synthetic panel and stub engines for the imputation extra's tests. Nothing here is real data.

`make_panel` writes an engine-ready panel (`contract.Panel`) whose haplotypes are mosaics of a few founders, so
neighbouring places travel together as they do in a real one. `StubEngine` answers from the panel's own frequencies
without running a program; its switches break one promise each, for the tests that must see the break.
"""

import hashlib
import random
from pathlib import Path

import polars as pl
import pysam

from just_vcf.imputation.contract import (
    ENGINE_ROWS, PANEL_PEOPLE, PANEL_SITES, SUPER_POPULATIONS, EngineJob, EngineResult, Panel, PanelContig, ProgramRun,
)

CONTIG = "22"
FIRST_POS, STEP = 20_000_000, 5_000


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def make_panel(folder: Path, *, seed: int = 1, people: int = 40, places: int = 200, founders: int = 6) -> tuple[Panel, dict[str, list[list[int]]]]:
    """A panel on one contig and, per person, their two haplotypes (0 or 1 at each site). Every eighth place is an
    insertion or deletion, every tenth holds a second alternate, and the last person is the child of the first two."""
    draw = random.Random(seed)
    folder.mkdir(parents=True, exist_ok=True)
    sites: list[tuple[int, str, str]] = []
    for i in range(places):
        pos, ref = FIRST_POS + i * STEP, draw.choice("ACGT")
        others = [base for base in "ACGT" if base != ref]
        draw.shuffle(others)
        if i % 8 == 7:
            sites.append((pos, ref, ref + others[0]) if i % 16 == 7 else (pos, ref + others[0], ref))
        else:
            sites.append((pos, ref, others[0]))
            if i % 10 == 0:
                sites.append((pos, ref, others[1]))
    share = [draw.choice((0.1, 0.3, 0.5)) for _ in sites]
    ancestors = [[int(draw.random() < p) for p in share] for _ in range(founders)]
    for one in ancestors:
        for i in range(1, len(sites)):
            if sites[i][0] == sites[i - 1][0] and one[i - 1]:
                one[i] = 0

    def mosaic() -> list[int]:
        out, at = [], draw.randrange(founders)
        for i, site in enumerate(sites):
            if (i == 0 or site[0] != sites[i - 1][0]) and draw.random() < 0.02:
                at = draw.randrange(founders)
            out.append(ancestors[at][i])
        return out

    names = [f"P{i:03d}" for i in range(people)]
    haplotypes = {name: [mosaic(), mosaic()] for name in names}
    haplotypes[names[-1]] = [list(haplotypes[names[0]][0]), list(haplotypes[names[1]][1])]
    table = pl.DataFrame(
        [
            {
                "sample": name, "population": f"POP{i % 5}", "super_population": SUPER_POPULATIONS[i % 5], "family": f"F{i:03d}",
                "father": names[0] if i == people - 1 else None, "mother": names[1] if i == people - 1 else None, "sex": 1 + i % 2,
            }
            for i, name in enumerate(names)
        ],
        schema=PANEL_PEOPLE,
    )
    groups = dict(zip(names, table["super_population"], strict=True))
    header = ["##fileformat=VCFv4.2", f"##contig=<ID=chr{CONTIG},length=50818468>", '##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count">',
              '##INFO=<ID=AN,Number=1,Type=Integer,Description="Allele number">', '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
              "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *names])]
    lines, rows = [], []
    for i, (pos, ref, alt) in enumerate(sites):
        counts = {name: haplotypes[name][0][i] + haplotypes[name][1][i] for name in names}
        ac = sum(counts.values())
        genotypes = [f"{haplotypes[name][0][i]}|{haplotypes[name][1][i]}" for name in names]
        lines.append("\t".join([f"chr{CONTIG}", str(pos), ".", ref, alt, ".", "PASS", f"AC={ac};AN={2 * people}", "GT", *genotypes]))
        row = {"chrom": CONTIG, "pos": pos, "ref": ref, "alt": alt, "kind": "snv" if len(ref) == len(alt) == 1 else "indel", "ac": ac, "an": 2 * people}
        for group in SUPER_POPULATIONS:
            members = [name for name in names if groups[name] == group]
            row |= {f"ac_{group}": sum(counts[name] for name in members), f"an_{group}": 2 * len(members)}
        rows.append(row)
    raw = folder / f"chr{CONTIG}.vcf"
    raw.write_text("\n".join(header + lines) + "\n")
    path = Path(pysam.tabix_index(str(raw), preset="vcf", force=True))
    pl.DataFrame(rows, schema=PANEL_SITES).write_parquet(folder / "sites.parquet")
    table.write_parquet(folder / "people.parquet")
    contig = PanelContig(chrom=CONTIG, path=path, index=Path(f"{path}.tbi"), sha256=digest(path), contig_name=f"chr{CONTIG}", records=len(rows), dropped={})
    panel = Panel(
        name="synthetic", release="1", assembly_label="GRCh38", folder=folder, sites=folder / "sites.parquet", people=folder / "people.parquet",
        contigs={CONTIG: contig}, digest=contig.sha256,
    )
    return panel, haplotypes


class StubEngine:
    """Answers as an engine would, without running one. `truth`: the person's two haplotypes in the panel's record order,
    returned as the phase; without it the first copy takes every alternate it has room for: of two alternates at one base, the second is on the other copy. `leave_out_probabilities`, `wrong_genotype`
    (every nth sent heterozygote comes back homozygous) and `unmarked` (filled places not marked imputed) each break one promise."""

    name, version, map_format = "stub", "1", "plink"
    gives_haplotype_probabilities = True

    def __init__(self, sites: pl.DataFrame, truth: list[list[int]] | None = None, *, leave_out_probabilities: bool = False, wrong_genotype: int = 0, unmarked: bool = False) -> None:
        self.sites, self.truth = sites, truth
        self.leave_out_probabilities, self.wrong_genotype, self.unmarked = leave_out_probabilities, wrong_genotype, unmarked
        self.jobs: list[EngineJob] = []
        # A result is cached by the engine's digest: two stubs that answer otherwise are two programs.
        self.sha256 = hashlib.sha256(repr((truth, leave_out_probabilities, wrong_genotype, unmarked)).encode()).hexdigest()

    def run(self, job: EngineJob) -> EngineResult:
        self.jobs.append(job)
        sent = {(row["pos"], row["ref"], row["alt"]): row["copies"] for row in job.target.iter_rows(named=True)}
        rows, hets, taken = [], 0, None
        for i, site in enumerate(self.sites.iter_rows(named=True)):
            key = (site["pos"], site["ref"], site["alt"])
            was_sent = key in sent
            if site["chrom"] != job.panel.chrom or not (was_sent or job.impute):
                continue
            p = site["ac"] / site["an"]
            if was_sent:
                copies = sent[key]
                hets += copies == 1
                if copies == 1 and self.wrong_genotype and hets % self.wrong_genotype == 0:
                    copies = 0
                first = self.truth[0][i] if self.truth and copies == 1 else int(copies > 0 and not (copies == 1 and (site["pos"], site["kind"], 1) == taken))
                taken = (site["pos"], site["kind"], first)
                pair, ap = (first, copies - first), (float(first), float(copies - first))
            else:
                pair, ap = (int(p > 0.5), int(p > 0.5)), (round(p, 2), round(p, 2))
            gp = (round((1 - ap[0]) * (1 - ap[1]), 2), round(ap[0] * (1 - ap[1]) + ap[1] * (1 - ap[0]), 2), round(ap[0] * ap[1], 2))
            keep = not self.leave_out_probabilities
            rows.append(
                {
                    **{name: site[name] for name in ("chrom", "pos", "ref", "alt")}, "sent": was_sent, "imputed": not was_sent and not self.unmarked,
                    "hap1": pair[0], "hap2": pair[1], "phased": True, "starts_set": False,
                    "gp0": gp[0] if keep else None, "gp1": gp[1] if keep else None, "gp2": gp[2] if keep else None,
                    "ap1": ap[0] if keep else None, "ap2": ap[1] if keep else None, "dosage": round(sum(ap), 2), "engine_r2": 0.5,
                }
            )
        run = ProgramRun(argv=("stub",), exit_code=0, seconds=0.0, peak_memory_mb=None, offline=True, stderr_tail="")
        out = job.folder / "stub.vcf.gz"
        return EngineResult(rows=pl.DataFrame(rows, schema=ENGINE_ROWS), vcf=out, decimals=2, run=run, settings={"seed": str(job.seed)})
