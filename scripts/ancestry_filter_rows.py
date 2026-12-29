"""What a row whose FILTER is not PASS does to an ancestry estimate: kept as written, dropped, or only `RefCall` believed.

The numbers docs/ANCESTRY_PANELS.md gives for RM399 ("Rows whose FILTER is not PASS"). `just_vcf.site_genotypes` reads such a
row as written; just-dna-lite drops it. Nothing in `src/` changes here: the readings differ in the rows handed to the
library's own `infer_ancestry` and `prive_proportions`.

`cut` loads a genome once, keeps its rows at the panels' sites (a few columns, no sample name) and writes them. A panel on
the genome's assembly is read at its own sites. One on the other assembly is read at its sites lifted there by
`lift_positions`: a site that does not lift, lifts to a minus-strand block or a contig off the autosomes, or whose panel
REF is not what the genome's assembly holds there, is left unread in every reading. The rows found go back under the
panel's own positions, so the library places the genome on the panel as it is.

`read` takes one cut and one panel through:

- `keep`: rows as written, today's reading;
- `drop`: every haplotype of a non-PASS row null, so the row is there and says nothing: its site is unknown, not absent;
- `refcall`: a `RefCall` row, a no-call one included, homozygous for its own REF; every other non-PASS row as in `drop`;
- `silence` (control): non-PASS rows removed, so the site falls to the facet's silence, reference on a whole genome;
- `alt` (control): non-PASS rows homozygous for their first ALT. If this moves nothing, the sites weigh nothing.

A row is non-PASS where FILTER names anything but `PASS`; a missing FILTER (`.`) is no verdict and is kept.

`truth` compares the rows of an HG002 cut with GIAB's benchmark at the panels' sites inside its confident regions: a site
there with no benchmark row is homozygous reference. A site whose benchmark row is not of the panel's two alleles is
counted apart. Everything printed or written by `read` and `truth` is a count, a share or an estimate, never a row.

    uv run python scripts/ancestry_filter_rows.py cut GENOME.vcf OUT/name --pca-dir A --pca-dir B --prive-dir P \\
        --chain hg19ToHg38.over.chain.gz --chain hg38ToHg19.over.chain.gz --store GRCh37_STORE --store GRCh38_STORE
    uv run python scripts/ancestry_filter_rows.py read OUT/name 1000g PANEL_DIR OUT/name.1000g.json
    uv run python scripts/ancestry_filter_rows.py truth OUT/name BENCHMARK.vcf.gz CONFIDENT.bed OUT/name.truth.json
"""

import json
import resource
from pathlib import Path

import numpy as np
import polars as pl
import typer

from just_vcf import load
from just_vcf.ancestry import AncestryEstimate, infer_ancestry, load_pca_panel, panel_assemblies, prive_proportions
from just_vcf.ancestry.prive import REFERENCE_FILE
from just_vcf.liftover import read_chain
from just_vcf.loading import Loaded
from just_vcf.positions import lift_positions
from just_vcf.reference import ReferenceStore
from just_vcf.schema import BLOCKS, empty
from just_vcf.site_genotypes import AUTOSOMES, SiteBasis, facet_of, panel_sites, read_site_genotypes

app = typer.Typer(add_completion=False)

PCA_PANELS = ("1000g", "hgdp_1kg", "aadr_ho")
PRIVE = "prive"
READINGS = ("keep", "drop", "refcall", "silence", "alt")
ROW_COLUMNS = ("facet_id", "chrom", "pos", "ref", "source_ref", "alts", "gt_alleles", "split_signal", "ref_check", "source_gt", "filters")
MIN_MOVE = 0.001
"""A proportion's move smaller than this is not counted: a group at 0 has a standard error of 0, and four decimals are kept."""

FAILED = (pl.col("filters").list.len() > 0).fill_null(False) & (pl.col("filters") != pl.lit(["PASS"], dtype=pl.List(pl.String))).fill_null(False)
REFCALL = FAILED & pl.col("filters").list.contains("RefCall").fill_null(False)
OWN_REF = pl.coalesce("ref", "source_ref")


def _panel_sites_of(panel: str, pca_dirs: list[Path], prive_dir: Path) -> tuple[str, pl.DataFrame]:
    """The panel's assembly and its site table, in its own order."""
    if panel == PRIVE:
        keys = pl.read_parquet(prive_dir / REFERENCE_FILE, columns=["chr", "pos", "a0", "a1"])
        return "GRCh37", panel_sites(keys.rename({"chr": "chrom", "a0": "ref_allele", "a1": "effect_allele"}))
    for directory in pca_dirs:
        for assembly in panel_assemblies(directory, panel):
            return assembly, load_pca_panel(directory, panel, assembly).sites
    raise ValueError(f"no panel {panel!r} under the directories given")


def _bases_of(store: ReferenceStore, digest: str, sites: pl.DataFrame) -> pl.DataFrame:
    """`_site, _base`: the assembly's bases over each site's REF, all of them (Privé's sites hold indels)."""
    contigs = store.contigs_by_chrom(digest)
    parts = []
    for (chrom,), rows in sites.sort("at_chrom", "at_pos").group_by("at_chrom", maintain_order=True):
        spans = rows.select("_site", start=pl.col("at_pos").cast(pl.Int64) - 1, size=pl.col("ref_allele").str.len_chars().cast(pl.Int64))
        ranges = [(start, start + size) for start, size in spans.select("start", "size").iter_rows()]
        parts.append(spans.select("_site", _base=pl.Series(store.fetch(contigs[chrom][0], ranges), dtype=pl.String)))
    return pl.concat(parts)


def _on_assembly(sites: pl.DataFrame, source: str, target: str, chains: dict[tuple[str, str], Path], stores: list[Path]) -> pl.DataFrame:
    """`sites` with `at_chrom`, `at_pos` on `target` and `placed`, null where the site is there, else why it is left unread."""
    if source == target:
        return sites.with_columns(at_chrom="chrom", at_pos="pos", placed=pl.lit(None, dtype=pl.String))
    lifted = lift_positions(sites, read_chain(chains[(source, target)])).positions
    placed = lifted.select(*sites.columns, at_chrom="lift_chrom", at_pos="lift_pos", placed=(
        pl.when(pl.col("lift_reason").is_not_null()).then(pl.lit("not_lifted"))
        .when(~pl.col("lift_chrom").is_in(list(AUTOSOMES))).then(pl.lit("off_autosomes"))
        .when(pl.col("lift_strand") == "-").then(pl.lit("minus_strand"))
    ))
    for path in stores:
        store = ReferenceStore.open(path)
        for digest in store.collections():
            if store.assembly_label(digest) != target:
                continue
            here = _bases_of(store, digest, placed.with_row_index("_site").filter(pl.col("placed").is_null()))
            return placed.with_row_index("_site").join(here, on="_site", how="left", maintain_order="left").with_columns(
                placed=pl.when(pl.col("placed").is_null() & (pl.col("_base") != pl.col("ref_allele")).fill_null(True))
                .then(pl.lit("ref_differs")).otherwise("placed")
            ).drop("_site", "_base")
    raise ValueError(f"no store given holds {target}")


@app.command()
def cut(
    genome: Path, out: Path, pca_dir: list[Path] = typer.Option(...), prive_dir: Path = typer.Option(...),
    chain: list[Path] = typer.Option(...), store: list[Path] = typer.Option(...),
) -> None:
    """Load `genome` once and write its rows at every panel's sites under `out`."""
    if (out / "facet.parquet").exists():
        print(f"{out}: already cut")
        return
    out.mkdir(parents=True, exist_ok=True)
    chains = {("GRCh37", "GRCh38"): next(c for c in chain if "hg19ToHg38" in c.name), ("GRCh38", "GRCh37"): next(c for c in chain if "hg38ToHg19" in c.name)}
    loaded = load(genome)
    facet = facet_of(loaded)
    print(facet.assembly_label, facet.absence_means, facet.silent_snv_is_reference, facet.snv_not_carried)
    at = []
    for panel in (*PCA_PANELS, PRIVE):
        assembly, sites = _panel_sites_of(panel, pca_dir, prive_dir)
        placed = _on_assembly(sites, assembly, facet.assembly_label, chains, store)
        print(panel, assembly, placed.height, placed["placed"].value_counts(sort=True).rows())
        placed.write_parquet(out / f"sites.{panel}.parquet")
        (out / f"sites.{panel}.assembly").write_text(assembly)
        at.append(placed.filter(pl.col("at_pos").is_not_null()).select(chrom="at_chrom", pos="at_pos"))
    positions = pl.concat(at).unique()
    (
        loaded.calls.select(ROW_COLUMNS)
        .join(positions.lazy(), on=["chrom", "pos"], how="semi")
        .collect(engine="streaming")
        .sort("chrom", "pos", "alts", "source_gt", nulls_last=True)
        .write_parquet(out / "calls.parquet")
    )
    loaded.blocks.collect(engine="streaming").write_parquet(out / "blocks.parquet")
    # The facet last: its presence says the cut is whole.
    loaded.facets.collect().write_parquet(out / "facet.parquet")
    print("peak GB", round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024**2, 1))
    print("rows", pl.scan_parquet(out / "calls.parquet").select(pl.len()).collect().item(), "blocks", pl.scan_parquet(out / "blocks.parquet").select(pl.len()).collect().item())


def _cut_loaded(directory: Path) -> Loaded:
    return Loaded(
        facets=pl.scan_parquet(directory / "facet.parquet"),
        calls=pl.scan_parquet(directory / "calls.parquet"),
        blocks=pl.scan_parquet(directory / "blocks.parquet"),
    )


def _as_reading(calls: pl.DataFrame, reading: str) -> pl.DataFrame:
    """`calls` with its non-PASS rows changed as `reading` says (module docstring)."""
    nothing = pl.lit([None, None], dtype=pl.List(pl.String))
    if reading == "keep":
        return calls
    if reading == "silence":
        return calls.filter(~FAILED)
    first_alt = pl.col("alts").list.get(0, null_on_oob=True)
    alleles = {
        "drop": pl.when(FAILED).then(nothing),
        "refcall": pl.when(REFCALL).then(pl.concat_list(OWN_REF, OWN_REF)).when(FAILED).then(nothing),
        "alt": pl.when(FAILED).then(pl.concat_list(first_alt, first_alt)),
    }[reading]
    return calls.with_columns(gt_alleles=alleles.otherwise(pl.col("gt_alleles")))


def _on_panel(cut_loaded: Loaded, sites: pl.DataFrame, assembly: str) -> Loaded:
    """The cut under the panel's own positions. A site not placed, or one whose silence is not reference on the genome's own
    assembly, gets a no-call row, so the library reads it as unknown there too; no block is needed after that."""
    facet = facet_of(cut_loaded)
    placed = sites.with_row_index("_site").filter(pl.col("placed").is_null())
    read = read_site_genotypes(cut_loaded, facet, placed.select(chrom="at_chrom", pos="at_pos", ref_allele="ref_allele", effect_allele="effect_allele"))
    silent = placed.filter((read["basis"] == SiteBasis.ABSENT.value)).select("chrom", "pos")
    unread = pl.concat([silent, sites.filter(pl.col("placed").is_not_null()).select("chrom", "pos")])
    key = placed.select("chrom", "pos", "at_chrom", "at_pos").unique()
    calls = cut_loaded.calls.collect()
    moved = calls.rename({"chrom": "at_chrom", "pos": "at_pos"}).join(key, on=["at_chrom", "at_pos"], how="inner").select(calls.columns)
    blank = unread.unique().select(
        *(
            pl.lit(facet.facet_id).alias(name) if name == "facet_id"
            else pl.col(name).cast(dtype) if name in ("chrom", "pos")
            else pl.lit([None, None], dtype=pl.List(pl.String)).alias(name) if name == "gt_alleles"
            else pl.lit(None, dtype=dtype).alias(name)
            for name, dtype in calls.schema.items()
        )
    )
    facets = cut_loaded.facets.with_columns(assembly_label=pl.lit(assembly).cast(cut_loaded.facets.collect_schema()["assembly_label"]))
    return Loaded(facets=facets, calls=pl.concat([moved, blank]).lazy(), blocks=empty(BLOCKS))


def _reads(loaded: Loaded, sites: pl.DataFrame) -> pl.DataFrame:
    return read_site_genotypes(loaded, facet_of(loaded), sites.select("chrom", "pos", "ref_allele", "effect_allele"))


def _rows_at(calls: pl.DataFrame, sites: pl.DataFrame) -> pl.DataFrame:
    """Each row at a site with what it alone reads there: `0`, `1`, `2` copies of the effect allele, `no_call` where a
    haplotype is null, else `other` (another allele, an indel, not two haplotypes)."""
    a, b = pl.col("gt_alleles").list.get(0, null_on_oob=True), pl.col("gt_alleles").list.get(1, null_on_oob=True)
    effect = pl.col("effect_allele")
    paired = ((a == effect) | (a == pl.col("ref_allele"))) & ((b == effect) | (b == pl.col("ref_allele"))) & (pl.col("gt_alleles").list.len() == 2)
    return sites.with_row_index("site").select("site", "chrom", "pos", "ref_allele", "effect_allele").join(calls, on=["chrom", "pos"], how="inner").select(
        "site",
        indel_site=(pl.col("ref_allele").str.len_chars() > 1) | (pl.col("effect_allele").str.len_chars() > 1),
        other_ref=OWN_REF != pl.col("ref_allele"),
        verdict=pl.when(FAILED).then(pl.col("filters").list.sort().list.join(";")).when(pl.col("filters").list.len().fill_null(0) == 0).then(pl.lit(".")).otherwise(pl.lit("PASS")),
        failed=FAILED,
        genotype=pl.when(a.is_null() | b.is_null()).then(pl.lit("no_call"))
        .when(paired.fill_null(False)).then(((a == effect).cast(pl.Int8) + (b == effect).cast(pl.Int8)).cast(pl.String))
        .otherwise(pl.lit("other")),
        snv=(OWN_REF.str.len_chars() == 1) & pl.col("alts").list.eval(pl.element().str.contains("^[ACGT]$")).list.all(),
    )


def _estimate(loaded: Loaded, panel: str, panel_dir: Path, resolution: str) -> AncestryEstimate:
    if panel == PRIVE:
        return prive_proportions(loaded, panel_dir)
    return infer_ancestry(loaded, panel_dir, panel, resolution=resolution)


def _move(before: AncestryEstimate, after: AncestryEstimate) -> dict:
    """How far `after` lies from `before`, against `before`'s own stated errors."""
    out: dict = {"leader": after.estimate, "leader_changed": after.estimate != before.estimate, "n_used": after.n_sites_used}
    if before.pc_coords is not None and before.pc_errors is not None and after.pc_coords is not None:
        moves = np.abs(np.asarray(after.pc_coords) - np.asarray(before.pc_coords)) / np.asarray(before.pc_errors)
        out |= {"pc_max_se": float(moves.max()), "pc_median_se": float(np.median(moves)), "pc_past_1se": int((moves > 1).sum()), "pc_past_1.96se": int((moves > 1.96).sum()), "n_pc": moves.size}
        out |= {"ratio": after.neighbour_distance_ratio, "within_panel": after.within_panel, "vote": after.probabilities.get(before.estimate, 0.0)}
        out |= {"pc_coords": list(after.pc_coords), "pc_errors": list(before.pc_errors)}
        out |= {"votes_moved": sum(abs(after.probabilities.get(g, 0.0) - before.probabilities.get(g, 0.0)) for g in {*after.probabilities, *before.probabilities}) / 2}
    out["vote_stability"] = after.vote_stability
    if before.proportions and before.proportion_errors and after.proportions:
        moves = {g: abs(after.proportions[g] - before.proportions[g]) for g in before.proportions}
        widest = max(moves, key=moves.get)
        out |= {
            "prop_max_move": moves[widest], "prop_max_group": widest, "prop_its_se": before.proportion_errors[widest],
            "prop_past_se": {g: [before.proportions[g], after.proportions[g], before.proportion_errors[g]] for g, m in sorted(moves.items()) if m >= MIN_MOVE and m > before.proportion_errors[g]},
            "prop_max_se_ratio": max((m / before.proportion_errors[g] for g, m in moves.items() if m >= MIN_MOVE and before.proportion_errors[g] > 0), default=0.0),
        }
    return out


@app.command()
def read(directory: Path, panel: str, panel_dir: Path, out: Path, snv_sites: bool = False) -> None:
    """Place one cut on one panel under every reading; write the counts and the moves as JSON. `--snv-sites` leaves a
    panel's indel sites (Privé's) unread in every reading."""
    sites = pl.read_parquet(directory / f"sites.{panel}.parquet")
    indel_site = (pl.col("ref_allele").str.len_chars() > 1) | (pl.col("effect_allele").str.len_chars() > 1)
    if snv_sites:
        sites = sites.with_columns(placed=pl.when(indel_site).then(pl.lit("indel_site")).otherwise("placed"))
    assembly = (directory / f"sites.{panel}.assembly").read_text()
    cut_loaded = _cut_loaded(directory)
    base = _on_panel(cut_loaded, sites, assembly)
    calls = base.calls.collect()
    rows = _rows_at(calls.filter(pl.col("filters").is_not_null() | pl.col("source_gt").is_not_null()), sites)
    failed = rows.filter("failed")
    result: dict = {
        "panel_sites": sites.height,
        "unplaced": dict(sites["placed"].drop_nulls().value_counts(sort=True).iter_rows()),
        "sites_with_failed_row": failed["site"].n_unique(),
        "sites_with_failed_snv_row": failed.filter("snv")["site"].n_unique(),
        "failed_rows": [list(r) for r in failed.group_by("verdict", "genotype").agg(pl.len().alias("n"), pl.col("snv").sum().alias("snv")).sort("n", "verdict", "genotype", descending=[True, False, False]).iter_rows()],
        "missing_filter_rows": rows.filter(pl.col("verdict") == ".").height,
        "rows_read_on_another_ref": [list(r) for r in rows.filter(pl.col("other_ref") & pl.col("genotype").is_in(["0", "1", "2"])).group_by("indel_site", "failed", "genotype").len().sort("indel_site", "failed", "genotype").iter_rows()],
        "readings": {},
        "site_changes": {},
    }
    variants = {name: Loaded(facets=base.facets, calls=_as_reading(calls, name).lazy(), blocks=base.blocks) for name in READINGS}
    kept = _reads(variants["keep"], sites)
    for name in READINGS[1:]:
        other = _reads(variants[name], sites)
        pair = pl.DataFrame({"before": kept["count"], "after": other["count"]}).with_columns(pl.all().cast(pl.String).fill_null("unknown"))
        changed = pair.filter(pl.col("before") != pl.col("after")).group_by("before", "after").len().sort("before", "after")
        result["site_changes"][name] = {f"{b}->{a}": n for b, a, n in changed.iter_rows()}
    for resolution in ("superpop",) if panel == PRIVE else ("superpop", "population"):
        estimates = {name: _estimate(loaded, panel, panel_dir, resolution) for name, loaded in variants.items()}
        first = estimates["keep"]
        if first.estimate is None:
            raise ValueError(f"{panel}: {first.reason}: {first.detail}")
        result["readings"][resolution] = {name: _move(first, estimate) for name, estimate in estimates.items()}
        result["readings"][resolution]["keep"] |= {"coverage": first.coverage, "margin": first.margin, "observed": first.n_sites_observed, "absent": first.n_sites_absent_as_reference, "unusable": first.n_sites_unusable}
        if sites["placed"].null_count() == sites.height and assembly == facet_of(cut_loaded).assembly_label:
            # The cut read by the library with nothing of this script between them.
            direct = _estimate(cut_loaded, panel, panel_dir, resolution)
            result["equals_library"] = result.get("equals_library", True) and direct.proportions == first.proportions and direct.estimate == first.estimate and direct.pc_coords == first.pc_coords
    out.write_text(json.dumps(result, indent=1))
    print(json.dumps(result, indent=1))


@app.command()
def truth(directory: Path, benchmark: Path, confident: Path, out: Path) -> None:
    """How often an HG002 cut's rows agree with GIAB's benchmark at the panels' sites, by FILTER value and genotype."""
    bench = load(benchmark)
    facet = facet_of(bench)
    if facet.assembly_label != facet_of(_cut_loaded(directory)).assembly_label:
        raise ValueError("the benchmark is on another assembly than the genome")
    calls = pl.read_parquet(directory / "calls.parquet")
    result = {}
    for panel in (*PCA_PANELS, PRIVE):
        sites = pl.read_parquet(directory / f"sites.{panel}.parquet").filter(pl.col("placed").is_null())
        sites = sites.select(chrom="at_chrom", pos="at_pos", ref_allele="ref_allele", effect_allele="effect_allele")
        plain = read_site_genotypes(bench, facet, sites)
        inside = read_site_genotypes(bench, facet, sites, exclude_regions=confident)["basis"] == SiteBasis.EXCLUDED_REGION.value
        silent = plain["basis"].is_in([SiteBasis.ABSENT.value, SiteBasis.ABSENT_AS_REFERENCE.value])
        true = sites.with_row_index("site").select(
            "site",
            truth=pl.when(silent).then(pl.lit("0")).otherwise(plain["count"].cast(pl.String).fill_null("other")),
            inside=inside,
        )
        rows = _rows_at(calls, sites).join(true, on="site", how="left")
        counted = rows.group_by("verdict", "genotype", "indel_site", "inside", "truth").len().sort("verdict", "genotype", "indel_site", "inside", "truth")
        absent = true.join(rows.select("site").unique(), on="site", how="anti").group_by("inside", "truth").len().sort("inside", "truth")
        result[panel] = {"sites": sites.height, "sites_inside": int(inside.sum()), "rows": counted.rows(), "no_row": absent.rows()}
    out.write_text(json.dumps(result, indent=1))
    print(json.dumps(result))


if __name__ == "__main__":
    app()
