"""F26: every plan `load` spills runs in polars' streaming engine, with no node falling back to the
in-memory engine.

polars 1.44 runs `replace` with a mapping (the canonical `chrom`) as a columnar function the streaming
engine cannot split into batches, an in-memory fallback, and holds every other column of the plan
beside it until that function has the whole column. On PGP-HMS hu416394's gVCF (9,651,143 calls) the
`calls` sink alone held 8.0 GB for an output of 2.6 GB. The fallback is read off the plan's physical
graph, as polars draws it, so the test does not depend on a measurement of memory.
"""

import os
import re
import subprocess
import sys
from collections.abc import Callable
from pathlib import Path

import polars as pl
import pytest
from test_callset import COLUMNS, HEADER, exome_shaped
from test_load_cgi import LOCI, var_text
from test_load_cgi import write as write_cgi
from test_load_keyvalue import ROWS as KEYVALUE_ROWS
from test_load_keyvalue import write as write_keyvalue
from test_load_nirvana import POSITIONS
from test_load_nirvana import _write as write_nirvana
from test_spill_order import decoy_vcf

from just_vcf import load
from just_vcf import loading as loading_module
from just_vcf.schema import CONTIG_ALIASES, PLINK_CONTIG_CODES, canonical_chrom, canonical_chrom_expr

FALLBACK_COLOUR = '"0.0 0.3 1.0"'
"""The fill colour polars' physical graph gives a node its legend calls "in-memory engine fallback"."""


def fallback_nodes(frame: pl.LazyFrame) -> list[str]:
    """The kinds of the nodes in `frame`'s streaming plan that fall back to the in-memory engine."""
    graph = frame.show_graph(engine="streaming", plan_stage="physical", raw_output=True, show=False)
    assert "in-memory engine fallback" in graph, "polars' graph no longer names its fallback colour: read the legend again"
    # A label can hold escaped quotes (`col(\"pos\")`), so it is read up to its first unescaped quote.
    labels = re.findall(r'label="((?:[^"\\]|\\.)*)",style=filled,fillcolor=' + re.escape(FALLBACK_COLOUR), graph)
    assert len(labels) == graph.count("fillcolor=" + FALLBACK_COLOUR), "a fallback node's label was not read: read polars' graph again"
    return [label.split("\\n", 1)[0] for label in labels]


SOURCES: dict[str, Callable[[Path], Path]] = {
    "gvcf": decoy_vcf,
    "cgi": lambda tmp_path: write_cgi(tmp_path, var_text(LOCI), "var-GS000000001-ASM.tsv.bz2"),
    "keyvalue": lambda tmp_path: write_keyvalue(tmp_path, KEYVALUE_ROWS),
    "nirvana": lambda tmp_path: write_nirvana(tmp_path / "s1.json", POSITIONS),
}


@pytest.mark.parametrize("name", SOURCES)
def test_every_spilled_plan_streams_without_an_in_memory_fallback(name: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    spill_files = loading_module._spill_files
    plans: list[tuple[str, pl.LazyFrame]] = []

    def watched(facet_id: str, calls: pl.LazyFrame, blocks: pl.LazyFrame, origin) -> tuple[list[Path], list[Path]]:
        plans.extend([("calls", calls), ("blocks", blocks)])
        return spill_files(facet_id, calls, blocks, origin)

    monkeypatch.setattr(loading_module, "_spill_files", watched)
    load(SOURCES[name](tmp_path))
    assert plans, "the loader spilled nothing"
    assert {frame: nodes for frame, plan in plans if (nodes := fallback_nodes(plan))} == {}


NAMES = [*CONTIG_ALIASES, *CONTIG_ALIASES.values(), *PLINK_CONTIG_CODES, "chrUn_KI270302v1", "GL000192.1", "chr1_KI270706v1_random", "", "chrm", "M "]


@pytest.mark.parametrize("plink_codes", [False, True])
@pytest.mark.parametrize("engine", ["streaming", "in-memory"])
def test_the_canonical_chrom_is_the_mapping_row_for_row(engine: str, plink_codes: bool) -> None:
    """Every listed spelling, every canonical name, PLINK's codes, names the list leaves alone, and nulls:
    the same value `canonical_chrom` gives, and the value `replace` over the whole column gave, with and
    without the codes (RM357)."""
    names = pl.LazyFrame({"chrom": [*NAMES, None, *reversed(NAMES)]}, schema={"chrom": pl.String})
    got = names.select(canonical_chrom_expr("chrom", plink_codes=plink_codes)).collect(engine=engine)["chrom"]
    expected = [None if name is None else canonical_chrom(name, plink_codes=plink_codes) for name in names.collect()["chrom"]]
    table = {**CONTIG_ALIASES, **PLINK_CONTIG_CODES} if plink_codes else CONTIG_ALIASES
    assert got.dtype == pl.String
    assert got.to_list() == expected
    assert got.equals(names.select(pl.col("chrom").replace(table)).collect()["chrom"])


def test_the_canonical_chrom_streams_beside_other_columns() -> None:
    frame = pl.LazyFrame({"chrom": ["chr1", "2"], "pos": [1, 2]}).select(canonical_chrom_expr("chrom"), "pos")
    assert fallback_nodes(frame) == []
    coded = pl.LazyFrame({"chrom": ["23", "2"], "pos": [1, 2]}).select(canonical_chrom_expr("chrom", plink_codes=True), "pos")
    assert fallback_nodes(coded) == [], "the coded read streams as the plain one does"
    assert fallback_nodes(pl.LazyFrame({"chrom": ["chr1"], "pos": [1]}).select(pl.col("chrom").replace(CONTIG_ALIASES), "pos")) == [
        "columnar-function"
    ], "polars streams `replace` now: canonical_chrom_expr can be the plain expression again"


SMALL_POOL_LOAD = """
import sys
from pathlib import Path

import polars as pl

from just_vcf import Store, load
from just_vcf.schema import canonical_chrom_expr

print(pl.__version__, flush=True)
loaded = load(Path(sys.argv[1]), subject="person-a")
Store.open(Path(sys.argv[2]) / "spilled", subject="person-a").add(loaded)
# Frames whose plans still run the canonical chrom, as a step that hands out unspilled frames would: the
# store's four sinks waited forever on them at 1 and 2 threads when they ran together (RM373).
unspilled = {name: getattr(loaded, name).with_columns(canonical_chrom_expr("chrom")) for name in ("calls", "blocks")}
Store.open(Path(sys.argv[2]) / "unspilled", subject="person-a").add(loaded.model_copy(update=unspilled))
print(loaded.calls.select(pl.len()).collect().item(), loaded.blocks.select(pl.len()).collect().item())
"""
"""A gVCF load and two store adds in a fresh process, which reads POLARS_MAX_THREADS as polars starts: the
pool cannot change once polars is imported, so the small pool needs a process of its own."""


@pytest.mark.skipif(not pl.__version__.startswith("1."), reason="the joint sink's wait is polars 1.x's; polars 2 sinks together")
def test_a_gvcf_loads_on_one_polars_thread(tmp_path: Path) -> None:
    """RM373: on polars 1.44 with one thread, `_spill_files`' joint sink of calls and blocks waited forever in a
    futex (the calls' canonical `chrom` runs the engine inside `map_batches`), and so did the store's joint
    sink of a facet's frames whose plans run it. The gVCF is the one `test_callset` types as an exome with
    blocks, which hung there; the timeout is the failure."""
    meta = ('##INFO=<ID=END,Number=1,Type=Integer,Description="End">', '##ALT=<ID=*,Description="Any other allele">')
    calls = [f"{chrom}\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT:DP\t0/1:30" for chrom, pos in exome_shaped()]
    block = "1\t10\t.\tA\t<*>\t.\t.\tEND=500\tGT:DP\t0/0:20"
    path = tmp_path / "calls.g.vcf"
    path.write_text("\n".join([*HEADER, *meta, COLUMNS, block, *calls]) + "\n")
    env = {**os.environ, "POLARS_MAX_THREADS": "1", "JUST_VCF_CACHE_DIR": str(tmp_path / "cache")}
    try:
        done = subprocess.run(
            [sys.executable, "-c", SMALL_POOL_LOAD, str(path), str(tmp_path / "store")], env=env, capture_output=True, text=True, timeout=120, check=False
        )
    except subprocess.TimeoutExpired:
        pytest.fail("a gVCF load on one polars thread did not finish in 120 s: a sink waits forever again (RM373)")
    assert done.returncode == 0, done.stderr
    version, counts = done.stdout.splitlines()
    assert version == pl.__version__, "the child ran another polars than this run's"
    assert counts == f"{len(calls)} 1", "every call and the one block were spilled"
