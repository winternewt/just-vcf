"""Carrying a counts panel to another assembly (RM402, `just_vcf.ancestry.panel_lift`).

Two short made-up assemblies, a chain between them written here, and a counts panel of four groups: the test
knows where every site must land, which allele pair must change places, and which sites the lift must lose.
"""

from pathlib import Path

import numpy as np
import polars as pl
import pytest

from just_vcf.ancestry.panel_lift import lift_counts_panel
from just_vcf.ancestry.panels import GroupData, PanelAxis, PanelGroup, PanelSource, load_panel, write_panel
from just_vcf.reference import ReferenceStore

SHIFT = 40
"""The chain moves chromosome 1's first block this many bases along."""
LENGTH = 400
GROUPS = ("alpha", "beta")
SOURCE = PanelSource(name="a made-up panel", version="test", url=None, sha256=None, licence=None, licence_reviewed=False)


def _sequence(seed: int) -> str:
    return "".join(np.random.default_rng(seed).choice(list("ACGT"), LENGTH))


@pytest.fixture(scope="module")
def world(tmp_path_factory: pytest.TempPathFactory) -> dict:
    """The two assemblies, the chain, and the panel on the first of them."""
    root = tmp_path_factory.mktemp("lift")
    old = {"1": _sequence(1), "2": _sequence(2)}
    # The target is the source moved along by SHIFT on chromosome 1, and the same sequence on chromosome 2.
    shifted = _sequence(3)[:SHIFT] + old["1"][: LENGTH - SHIFT]
    # One base of the target differs from the source's, as a real pair of assemblies differs here and there.
    swap_at = 200
    swap_to = next(letter for letter in "ACGT" if letter != old["1"][swap_at - 1])
    shifted = shifted[: swap_at - 1 + SHIFT] + swap_to + shifted[swap_at + SHIFT :]
    new = {"1": shifted, "2": old["2"]}
    paths = {}
    for name, seqs in (("old", old), ("new", new)):
        path = root / f"{name}.fa"
        path.write_text("".join(f">{chrom}\n" + "\n".join(seq[i : i + 60] for i in range(0, len(seq), 60)) + "\n" for chrom, seq in seqs.items()))
        paths[name] = path
    store = ReferenceStore.open(root / "store")
    store.add_fasta(paths["old"], assembly_label="GRCh37")
    store.add_fasta(paths["new"], assembly_label="GRCh38")

    # Chromosome 1: one block, source 0..300 to target SHIFT..SHIFT+300, so a site past 300 does not lift.
    # Chromosome 2: a minus-strand chain, so every one of its sites is dropped.
    chain = root / "old_to_new.chain"
    chain.write_text(
        "\n".join(
            [
                f"chain 1000 1 {LENGTH} + 0 300 1 {LENGTH} + {SHIFT} {SHIFT + 300} 1",
                "300",
                "",
                f"chain 900 2 {LENGTH} + 0 100 2 {LENGTH} - 0 100 2",
                "100",
                "",
            ]
        )
    )

    rows = []
    for position in (10, 50, 120, 250, 350):  # 350 is past the block: it cannot lift
        base = old["1"][position - 1]
        other = next(letter for letter in "ACGT" if letter != base and letter != new["1"][position - 1 + SHIFT])
        rows.append(("1", position, base, other))
    # A site whose target base is the panel's alt: the two must change places and the counts turn over.
    rows.append(("1", swap_at, old["1"][swap_at - 1], swap_to))
    rows.append(("2", 30, old["2"][29], next(letter for letter in "ACGT" if letter != old["2"][29])))

    sites = pl.DataFrame(
        {"chrom": [r[0] for r in rows], "pos": [r[1] for r in rows], "ref": [r[2] for r in rows], "alt": [r[3] for r in rows]},
        schema={"chrom": pl.String, "pos": pl.Int64, "ref": pl.String, "alt": pl.String},
    ).with_columns(
        [pl.Series(f"ac_{group}", [3 + index for index in range(len(rows))], dtype=pl.Int32) for group in GROUPS]
        + [pl.Series(f"an_{group}", [20] * len(rows), dtype=pl.Int32) for group in GROUPS]
    )
    panels = root / "panels"
    panel = write_panel(
        panels,
        sites,
        panel="made_up",
        version="0.0.1",
        assembly="GRCh37",
        method="allele_counts",
        method_version="1",
        parameters={"made": "here"},
        sources=[SOURCE],
        group_data=GroupData.COUNTS,
        groups=[PanelGroup(population_index=index, population=group, source_label=group, ancestry=None, n_people=10) for index, group in enumerate(GROUPS, start=1)],
        reference=store,
    )
    return {"panel": panel, "chain": chain, "store": store, "panels": panels, "old": old, "new": new, "swap_at": swap_at}


@pytest.fixture(scope="module")
def lifted(world: dict) -> object:
    return lift_counts_panel(world["panel"], world["chain"], "GRCh38", world["panels"], reference=world["store"])


def test_every_site_that_lifts_moves_by_the_chains_offset(world: dict, lifted) -> None:
    before = world["panel"].table.filter((pl.col("chrom") == "1") & (pl.col("pos") <= 300))
    after = lifted.panel.table
    assert after.height == before.height
    assert after["pos"].to_list() == sorted(position + SHIFT for position in before["pos"].to_list())
    assert set(after["chrom"].to_list()) == {"1"}


def test_what_the_lift_lost_is_named(lifted) -> None:
    assert lifted.dropped["did not lift"] == 1  # the site past the chain's block
    assert lifted.dropped["lifts to the minus strand"] == 1  # chromosome 2's only site
    assert lifted.dropped["neither allele is the reference base there"] == 0
    assert sum(lifted.dropped.values()) == 2


def test_a_site_whose_target_base_is_the_old_alt_changes_places_and_turns_its_counts_over(world: dict, lifted) -> None:
    assert lifted.swapped == 1
    was = world["panel"].table.filter((pl.col("chrom") == "1") & (pl.col("pos") == world["swap_at"])).to_dicts()[0]
    now = lifted.panel.table.filter(pl.col("pos") == world["swap_at"] + SHIFT).to_dicts()[0]
    assert (now["ref"], now["alt"]) == (was["alt"], was["ref"])
    for group in GROUPS:
        assert now[f"ac_{group}"] == was[f"an_{group}"] - was[f"ac_{group}"]
        assert now[f"an_{group}"] == was[f"an_{group}"]


def test_a_site_the_lift_leaves_alone_keeps_its_counts(world: dict, lifted) -> None:
    unswapped = lifted.panel.table.filter(pl.col("pos") != world["swap_at"] + SHIFT)
    for row in unswapped.iter_rows(named=True):
        was = world["panel"].table.filter((pl.col("chrom") == "1") & (pl.col("pos") == row["pos"] - SHIFT)).to_dicts()[0]
        assert (row["ref"], row["alt"]) == (was["ref"], was["alt"])
        for group in GROUPS:
            assert row[f"ac_{group}"] == was[f"ac_{group}"] and row[f"an_{group}"] == was[f"an_{group}"]


def test_every_ref_is_the_target_assemblys_base(world: dict, lifted) -> None:
    for row in lifted.panel.table.iter_rows(named=True):
        assert row["ref"] == world["new"][row["chrom"]][row["pos"] - 1]
    assert lifted.panel.metadata.ref_collection == world["store"].collection_for("GRCh38")


def test_the_new_panel_says_where_it_came_from_and_loads_back(world: dict, lifted) -> None:
    parameters = lifted.panel.metadata.parameters
    assert parameters["lifted_from"] == "GRCh37" and parameters["lift_chain"] == world["chain"].name
    assert parameters["lift_swapped"] == 1 and parameters["made"] == "here"
    assert set(parameters["lift_dropped"]) == {"did not lift", "lifts to the minus strand"}
    read = load_panel(world["panels"], "made_up", "GRCh38")
    assert read.metadata.content_sha256 == lifted.panel.metadata.content_sha256
    # The panel it came from is still there, on its own assembly.
    assert load_panel(world["panels"], "made_up", "GRCh37").table.height == world["panel"].table.height


def test_a_panel_without_counts_is_refused(world: dict, tmp_path: Path) -> None:
    loadings = world["panel"].table.select("chrom", "pos", "ref", "alt").with_columns(
        mean=pl.lit(1.0), std=pl.lit(0.5), load_1=pl.lit(0.1)
    )
    panel = write_panel(
        tmp_path,
        loadings,
        panel="loadings_only",
        version="0.0.1",
        assembly="GRCh37",
        method="pca",
        method_version="1",
        parameters={},
        sources=[SOURCE],
        axes=[PanelAxis(axis_index=1, singular_value=2.0, correction=None)],
    )
    with pytest.raises(ValueError, match="no_group_data"):
        lift_counts_panel(panel, world["chain"], "GRCh38", tmp_path, reference=world["store"])


def test_a_panel_with_axes_beside_its_counts_is_refused_by_name(world: dict, tmp_path: Path) -> None:
    panel = write_panel(
        tmp_path,
        world["panel"].table.with_columns(mean=pl.lit(1.0), std=pl.lit(0.5), load_1=pl.lit(0.1)),
        panel="both",
        version="0.0.1",
        assembly="GRCh37",
        method="pca",
        method_version="1",
        parameters={},
        sources=[SOURCE],
        group_data=GroupData.COUNTS,
        groups=world["panel"].metadata.groups,
        axes=[PanelAxis(axis_index=1, singular_value=2.0, correction=None)],
    )
    with pytest.raises(ValueError, match="1 PCA axes"):
        lift_counts_panel(panel, world["chain"], "GRCh38", tmp_path, reference=world["store"])
