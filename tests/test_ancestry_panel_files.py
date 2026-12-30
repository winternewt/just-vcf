"""The panel layout the frequency methods share (RM393): write, load, count, and refuse what does not hold.

Every panel here is made up: seeded random genotypes for invented people at invented sites.

A refusal is tested on a panel that loads, broken in one way. Two kinds of break are told apart. A file changed after it
was written no longer hashes to what its metadata says. A file that was wrong when it was hashed still agrees with its
hash, so `_rehash` writes the broken table with a correct hash and the check under test is the only thing left to
notice. `test_an_untouched_rehash_loads` is that helper's control.
"""

import hashlib
import json
import struct
from collections.abc import Callable
from pathlib import Path

import polars as pl
import pytest

pytest.importorskip("numpy")
pytest.importorskip("threadpoolctl")

import numpy as np  # noqa: E402

from just_vcf.ancestry import (  # noqa: E402
    PANEL_ANSWER_REASONS,
    PANEL_REFUSALS,
    AncestryPanel,
    FittedNumbers,
    GroupData,
    PanelAxis,
    PanelGroup,
    PanelRefused,
    PanelSource,
    broad_groups,
    build_counts_panel,
    build_pca_panel,
    build_reference_pca,
    continental_of,
    load_panel,
    load_pca_panel,
    metadata_sha256,
    panel_files,
    population_token,
    table_sha256,
    write_panel,
)
from just_vcf.assembly import ASSEMBLY_LENGTHS  # noqa: E402
from just_vcf.reference import ReferenceStore  # noqa: E402

PANEL, ASSEMBLY = "synthetic", "GRCh37"
SOURCE = PanelSource(name="made up for this test", version=None, url=None, sha256=None, licence=None, licence_reviewed=False)
GROUPS = pl.DataFrame(
    {
        "population": ["africa_west", "japan", "middle_east"],
        "source_label": ["Africa (West)", "Japan", "Middle East"],
        "ancestry": ["AFR", "EAS", None],
    }
)
CONTIG_LENGTH = 4_000


class Made:
    """Invented people and sites, and the reference sequence the sites' `ref` is read from."""

    def __init__(self, n_sites: int = 60, n_people: int = 21, seed: int = 393) -> None:
        rng = np.random.default_rng(seed)
        self.sequences = {c: "".join(rng.choice(list("ACGT"), CONTIG_LENGTH)) for c in ("1", "2", "10")}
        rows = []
        for i in range(n_sites):
            chrom = ("1", "2", "10")[i % 3]
            pos = 50 + 60 * i
            ref = self.sequences[chrom][pos - 1]
            rows.append((chrom, pos, ref, str(rng.choice([b for b in "ACGT" if b != ref]))))
        self.people = pl.DataFrame(
            {
                "iid": [f"person{i:02d}" for i in range(n_people)],
                "population": [GROUPS["population"][i % 3] for i in range(n_people)],
                "pseudo_haploid": [i % 5 == 0 for i in range(n_people)],
            }
        )
        copies = rng.integers(0, 3, size=(n_sites, n_people))
        haploid = self.people["pseudo_haploid"].to_numpy()
        copies[:, haploid] = 2 * (copies[:, haploid] > 0)
        copies = np.where(rng.random(copies.shape) < 0.1, -1, copies)
        copies[4, [i % 3 == 1 for i in range(n_people)]] = -1  # nobody of the second group was read at the fifth site
        self.genotypes = pl.DataFrame(rows, schema=["chrom", "pos", "ref", "alt"], orient="row").with_columns(
            pl.Series(iid, copies[:, i], dtype=pl.Int8).replace(-1, None) for i, iid in enumerate(self.people["iid"])
        )

    def build(self, panel_dir: Path, **changed: object) -> AncestryPanel:
        given = {"genotypes": self.genotypes, "people": self.people, "groups": GROUPS} | changed
        frames = [given.pop(name) for name in ("genotypes", "people", "groups")]
        return build_counts_panel(*frames, **({"panel": PANEL, "version": "1", "assembly": ASSEMBLY, "panel_dir": panel_dir, "sources": [SOURCE]} | given))

    def store(self, root: Path) -> ReferenceStore:
        fasta = root / "made.fa"
        fasta.write_text("".join(f">{c}\n{s}\n" for c, s in self.sequences.items()))
        store = ReferenceStore.open(root / "store")
        store.add_fasta(fasta, assembly_label=ASSEMBLY)
        return store


@pytest.fixture(scope="module")
def made() -> Made:
    return Made()


def _refused(reason: str, call: Callable[[], object]) -> PanelRefused:
    with pytest.raises(PanelRefused) as caught:
        call()
    assert caught.value.reason == reason, caught.value
    assert reason in PANEL_REFUSALS
    return caught.value


def _load(panel_dir: Path, **given: object) -> AncestryPanel:
    return load_panel(panel_dir, PANEL, ASSEMBLY, **given)


def _edit_metadata(panel_dir: Path, change: Callable[[dict], object], *, rehash: bool = True) -> None:
    path = panel_files(panel_dir, PANEL, ASSEMBLY)["metadata"]
    raw = json.loads(path.read_text(encoding="utf-8"))
    change(raw)
    if rehash:
        raw["content_sha256"] = metadata_sha256(raw)
    path.write_text(json.dumps(raw), encoding="utf-8")


def _rehash(panel_dir: Path, change: Callable[[pl.DataFrame], pl.DataFrame], name: str = "sites") -> None:
    """Change a table and make every hash agree with it, as a builder with a fault would have written it."""
    path = panel_files(panel_dir, PANEL, ASSEMBLY)[name]
    table = change(pl.read_parquet(path))
    table.write_parquet(path)
    _edit_metadata(panel_dir, lambda raw: raw.update({name: {"rows": table.height, "sha256": table_sha256(table)}}))


def _at(column: str, value: object, row: int = 0) -> Callable[[pl.DataFrame], pl.DataFrame]:
    """The table with one cell changed."""
    return lambda t: t.with_columns(pl.when(pl.int_range(pl.len()) == row).then(pl.lit(value, dtype=t.schema[column])).otherwise(column).alias(column))


# --- counting and the round trip -------------------------------------------------------------------------------------


def test_counts_are_those_of_the_genotypes(made: Made, tmp_path: Path) -> None:
    """Counted again one cell at a time, without the builder's arithmetic."""
    panel = made.build(tmp_path)
    who = {row["iid"]: row for row in made.people.iter_rows(named=True)}
    expected = {}
    for row in made.genotypes.iter_rows(named=True):
        counts = {g: [0, 0] for g in GROUPS["population"]}
        for iid, person in who.items():
            if row[iid] is None:
                continue
            alleles = [row[iid] // 2] if person["pseudo_haploid"] else [1] * row[iid] + [0] * (2 - row[iid])
            counts[person["population"]][0] += sum(alleles)
            counts[person["population"]][1] += len(alleles)
        expected[(row["chrom"], row["pos"], row["ref"], row["alt"])] = counts
    counted = panel.counts()
    keys = panel.table.select("chrom", "pos", "ref", "alt").rows()
    assert set(keys) == set(expected)
    for i, key in enumerate(keys):
        for k, group in enumerate(panel.groups):
            assert [counted.ac[i, k], counted.an[i, k]] == expected[key][group]
    assert (counted.an == 0).any(), "the site nobody of one group was read at is in the panel"
    np.testing.assert_array_equal(np.isnan(panel.frequencies()), counted.an == 0)


def test_what_was_written_is_what_loads(made: Made, tmp_path: Path) -> None:
    fitted = [FittedNumbers(method="frequency_classifier", parameters={"prior_alleles": 60}, basis="chosen for this test")]
    written = made.build(tmp_path, fitted=fitted, parameters={"min_call_rate": 0.9})
    loaded = _load(tmp_path)
    assert loaded.metadata == written.metadata
    assert loaded.table.equals(written.table)
    assert loaded.table["chrom"].unique(maintain_order=True).to_list() == ["1", "2", "10"]
    assert loaded.metadata.parameters["min_call_rate"] == 0.9
    assert loaded.metadata.parameters["n_pseudo_haploid"] == made.people["pseudo_haploid"].sum()
    assert loaded.fitted_for("frequency_classifier") == fitted[0]
    assert loaded.fitted_for("another") is None
    assert loaded.sites.columns == ["chrom", "pos", "ref_allele", "effect_allele"]
    assert loaded.sites["effect_allele"].equals(loaded.table["alt"].alias("effect_allele"))
    assert sorted(p.name for p in tmp_path.iterdir()) == sorted(panel_files(tmp_path, PANEL, ASSEMBLY)[n].name for n in ("metadata", "sites"))


def test_the_order_of_the_input_changes_no_byte(made: Made, tmp_path: Path) -> None:
    made.build(tmp_path / "a")
    made.build(
        tmp_path / "b",
        genotypes=made.genotypes.select("alt", "ref", "pos", "chrom", *reversed(made.people["iid"].to_list())).sample(fraction=1, shuffle=True, seed=5),
        people=made.people.reverse(),
        groups=GROUPS.reverse(),
    )
    for name in ("metadata", "sites"):
        first, second = (panel_files(tmp_path / side, PANEL, ASSEMBLY)[name].read_bytes() for side in "ab")
        assert first == second


def test_the_content_hash_is_the_same_on_every_polars(tmp_path: Path) -> None:
    """Pinned: both polars majors have to reach these two values. The table's is also computed here from the bytes
    docs/ANCESTRY_PANELS.md lists, with the standard library alone, as another program would."""
    genotypes = pl.DataFrame({"chrom": ["2", "1"], "pos": [500, 90], "ref": ["C", "A"], "alt": ["T", "G"], "p1": [1, 2], "p2": [None, 0]})
    people = pl.DataFrame({"iid": ["p1", "p2"], "population": ["africa_west", "japan"], "pseudo_haploid": [False, False]})
    panel = build_counts_panel(genotypes, people, GROUPS.head(2), panel=PANEL, version="1", assembly=ASSEMBLY, panel_dir=tmp_path, sources=[SOURCE])
    assert panel.table.rows() == [("1", 90, "A", "G", 2, 2, 0, 2), ("2", 500, "C", "T", 1, 2, 0, 0)]
    listed = b""
    for name, kind, code, values in (
        ("chrom", "string", "", ["1", "2"]), ("pos", "int64", "q", [90, 500]), ("ref", "string", "", ["A", "C"]), ("alt", "string", "", ["G", "T"]),
        ("ac_africa_west", "int32", "i", [2, 1]), ("an_africa_west", "int32", "i", [2, 2]),
        ("ac_japan", "int32", "i", [0, 0]), ("an_japan", "int32", "i", [2, 0]),
    ):
        listed += f"{name}\t{kind}\t2\n".encode() + b"\x01\x01"
        listed += struct.pack("<II", *map(len, values)) + "".join(values).encode() if kind == "string" else struct.pack(f"<2{code}", *values)
    assert panel.metadata.sites.sha256 == hashlib.sha256(listed).hexdigest() == "1c23f2b9bf70fd1c9e6fb2b8867faa1aab140ff45782eb1000a9b4361e88aa49"
    assert panel.metadata.content_sha256 == "713fed825268e62ef596ea8d3ed08cd51621455a01b2bc1f6e4f762b376c369e"


def test_the_table_hash_tells_apart_what_differs() -> None:
    base = pl.DataFrame({"a": ["x", "yz"], "n": pl.Series([0, 1], dtype=pl.Int32)})
    others = [
        base.with_columns(a=pl.Series(["xy", "z"])),
        base.with_columns(n=pl.Series([None, 1], dtype=pl.Int32)),
        base.with_columns(pl.col("n").cast(pl.Int64)),
        base.rename({"n": "m"}),
        base.reverse(),
    ]
    hashes = [table_sha256(t) for t in (base, *others)]
    assert len(set(hashes)) == len(hashes)
    assert table_sha256(pl.concat([base.head(1), base.tail(1)], rechunk=False)) == hashes[0]


# --- what a panel can be asked ---------------------------------------------------------------------------------------


def _frequency_panel(made: Made, counted: AncestryPanel, panel_dir: Path) -> AncestryPanel:
    frequencies = counted.frequencies()
    sites = counted.table.select("chrom", "pos", "ref", "alt").with_columns(
        pl.Series(f"af_{g}", frequencies[:, k]).fill_nan(None) for k, g in enumerate(counted.groups)
    )
    groups = [g.model_copy(update={"n_people": None}) for g in counted.metadata.groups]
    return write_panel(
        panel_dir, sites, panel=PANEL, version="1", assembly=ASSEMBLY, method="published_frequencies", method_version="1",
        parameters={}, sources=[SOURCE], group_data=GroupData.FREQUENCIES, groups=groups,
    )


def test_a_frequency_panel_has_no_counts_and_says_why(made: Made, tmp_path: Path) -> None:
    counted = made.build(tmp_path / "counts")
    assert bool(counted.carries_counts()) is True
    bare = _frequency_panel(made, counted, tmp_path / "bare")
    answer = bare.carries_counts()
    assert not answer
    assert answer.reason == "frequencies_only"
    assert answer.reason in PANEL_ANSWER_REASONS
    with pytest.raises(ValueError, match="frequencies_only"):
        bare.counts()
    np.testing.assert_array_equal(bare.frequencies(), counted.frequencies())


def _loadings_panel(panel_dir: Path) -> tuple[AncestryPanel, np.ndarray, pl.DataFrame]:
    """A PCA panel made from invented genotypes; its matrix and its people."""
    rng = np.random.default_rng(7)
    frequency = rng.uniform(0.1, 0.9, size=(300, 3))
    member = np.arange(45) % 3
    genotypes = rng.binomial(2, frequency[:, member]).astype(np.int8)
    sites = pl.DataFrame({"chrom": ["1"] * 300, "pos": list(range(100, 400)), "ref": ["A"] * 300, "alt": ["C"] * 300})
    model = build_reference_pca(genotypes, dim_ref=2)
    labels = pl.DataFrame({"iid": [f"q{i:02d}" for i in range(45)], "population": [GROUPS["population"][int(m)] for m in member]})
    n_axes = model.dim_online
    panel = write_panel(
        panel_dir,
        sites.with_columns(mean=pl.Series(model.mean.flatten()), std=pl.Series(model.std.flatten()), **{f"load_{j + 1}": pl.Series(model.U[:, j]) for j in range(n_axes)}),
        panel=PANEL, version="1", assembly=ASSEMBLY, method="reference_pca", method_version="1", parameters={"dim_ref": 2}, sources=[SOURCE],
        groups=[PanelGroup(population_index=i + 1, **row) for i, row in enumerate(GROUPS.iter_rows(named=True))],
        axes=[PanelAxis(axis_index=j + 1, singular_value=float(model.s[j]), correction=None) for j in range(n_axes)],
        people=labels.with_columns(**{f"v_{j + 1}": pl.Series(model.V[:, j]) for j in range(n_axes)}),
    )
    return panel, genotypes, labels


def test_loadings_and_people_give_the_genotypes_back(tmp_path: Path) -> None:
    """The stated convention, `(copies - mean) / std = U diag(s) V'`, holds for what the files carry: with the axes
    a panel keeps it is the best approximation of that rank, so the residual is what the dropped axes held."""
    panel, genotypes, _ = _loadings_panel(tmp_path)
    axes = [a.axis_index for a in panel.metadata.axes]
    u = panel.table.select(f"load_{j}" for j in axes).to_numpy()
    v = panel.people.select(f"v_{j}" for j in axes).to_numpy()
    s = np.array([a.singular_value for a in panel.metadata.axes])
    standardized = (genotypes - panel.table["mean"].to_numpy()[:, None]) / panel.table["std"].to_numpy()[:, None]
    singular = np.linalg.svd(standardized, compute_uv=False)
    np.testing.assert_allclose(np.linalg.norm(standardized - u @ np.diag(s) @ v.T), np.sqrt((singular[len(s):] ** 2).sum()), rtol=1e-6)
    assert panel.carries_counts().reason == "no_group_data"
    with pytest.raises(ValueError, match="no_group_data"):
        panel.frequencies()


def test_a_panel_without_its_people_file_loads_and_says_so(made: Made, tmp_path: Path) -> None:
    panel, *_ = _loadings_panel(tmp_path / "pca")
    assert panel.carries_people()
    panel_files(tmp_path / "pca", PANEL, ASSEMBLY)["people"].unlink()
    left = _load(tmp_path / "pca")
    assert left.people is None
    assert left.carries_people().reason == "people_file_absent"
    assert made.build(tmp_path / "counts").carries_people().reason == "no_people"


def test_an_empty_broad_group_is_not_guessed(made: Made, tmp_path: Path) -> None:
    """A group whose name the keyword rule would fold keeps the panel's own empty answer; a panel of the old layout,
    which has no groups table, still goes through the rule."""
    unfolded = GROUPS.with_columns(ancestry=pl.lit(None, dtype=pl.String))
    assert continental_of("Japan") == "EAS"
    assert broad_groups(made.build(tmp_path / "a", groups=unfolded)) == dict.fromkeys(GROUPS["population"])
    assert broad_groups(made.build(tmp_path / "b")) == {"africa_west": "AFR", "japan": "EAS", "middle_east": None}

    rng = np.random.default_rng(1)
    member = np.arange(45) % 3
    genotypes = rng.binomial(2, rng.uniform(0.1, 0.9, size=(300, 3))[:, member]).astype(np.int8)
    sites = pl.DataFrame({"chrom": ["1"] * 300, "pos": list(range(1, 301)), "ref": ["A"] * 300, "alt": ["C"] * 300})
    labels = pl.DataFrame({"iid": [str(i) for i in range(45)], "superpop": [("AFR", "CSA", "MID")[m] for m in member], "population": ["p"] * 45})
    build_pca_panel(genotypes, sites, labels, panel="old", assembly=ASSEMBLY, panel_dir=tmp_path, dim_ref=2)
    assert broad_groups(load_pca_panel(tmp_path, "old", ASSEMBLY)) == {"AFR": "AFR", "CSA": "SAS", "MID": None}


def test_tokens() -> None:
    assert population_token("Africa (West)") == "africa_west"
    assert population_token("Europe (South East)") == "europe_south_east"
    assert population_token("Italian_North-1") == "italian_north_1"
    with pytest.raises(ValueError):
        population_token("(-)")


# --- refusals: files changed after they were written -----------------------------------------------------------------


def test_an_untouched_rehash_loads(made: Made, tmp_path: Path) -> None:
    before = made.build(tmp_path)
    _rehash(tmp_path, lambda t: t)
    assert _load(tmp_path).metadata == before.metadata


def test_a_changed_value_or_swapped_alleles_fail_the_hash(made: Made, tmp_path: Path) -> None:
    made.build(tmp_path)
    path = panel_files(tmp_path, PANEL, ASSEMBLY)["sites"]
    whole = pl.read_parquet(path)
    whole.with_columns(pl.col("an_japan") + 1).write_parquet(path)
    _refused("table_hash_mismatch", lambda: _load(tmp_path))
    whole.rename({"ref": "alt", "alt": "ref"}).select(whole.columns).write_parquet(path)
    _refused("table_hash_mismatch", lambda: _load(tmp_path))
    whole.head(10).write_parquet(path)
    _refused("row_count_mismatch", lambda: _load(tmp_path))
    whole.drop("an_japan").write_parquet(path)
    assert "an_japan" in _refused("columns_mismatch", lambda: _load(tmp_path)).detail
    whole.with_columns(pl.col("pos").cast(pl.UInt32)).write_parquet(path)
    assert "pos" in _refused("dtype_mismatch", lambda: _load(tmp_path)).detail
    path.write_bytes(b"not parquet")
    _refused("not_readable", lambda: _load(tmp_path))
    path.unlink()
    _refused("file_missing", lambda: _load(tmp_path))


def test_changed_metadata_is_refused(made: Made, tmp_path: Path) -> None:
    def broken(reason: str, change: Callable[[dict], object], *, rehash: bool = True) -> PanelRefused:
        made.build(tmp_path)
        _edit_metadata(tmp_path, change, rehash=rehash)
        return _refused(reason, lambda: _load(tmp_path))

    # A label changed with every table intact is caught by the metadata's own hash alone.
    broken("metadata_hash_mismatch", lambda raw: raw["groups"][0].update(ancestry="EUR"), rehash=False)
    broken("layout_version_unknown", lambda raw: raw.update(layout_version=0))
    broken("layout_version_unknown", lambda raw: raw.update(layout_version=False))
    broken("metadata_invalid", lambda raw: raw.update(another_key=1))
    broken("metadata_invalid", lambda raw: raw.pop("sources"))
    broken("metadata_invalid", lambda raw: raw.update(sources=[]))
    broken("metadata_invalid", lambda raw: raw["groups"][0].update(ancestry="MID"))
    broken("metadata_invalid", lambda raw: raw["groups"][0].update(population="Africa (West)"))
    broken("metadata_invalid", lambda raw: raw["groups"].reverse())
    broken("metadata_invalid", lambda raw: raw["groups"][0].update(population="japan"))
    broken("name_mismatch", lambda raw: raw.update(assembly="GRCh38"))
    assert "hg19" in broken("assembly_unknown", lambda raw: raw.update(assembly="hg19")).detail
    panel_files(tmp_path, PANEL, ASSEMBLY)["metadata"].write_text("{")
    _refused("not_readable", lambda: _load(tmp_path))
    _refused("assembly_unknown", lambda: load_panel(tmp_path, PANEL, "hg19"))


# --- refusals: a table wrong when it was hashed ----------------------------------------------------------------------

BROKEN_SITES: list[tuple[str, Callable[[pl.DataFrame], pl.DataFrame]]] = [
    ("count_over_number", lambda t: t.with_columns(ac_japan=pl.col("an_japan") + 1)),
    ("count_negative", _at("ac_japan", -1)),
    ("count_half_unknown", _at("an_japan", None)),
    ("number_over_people", _at("an_japan", 2 * 7 + 1)),
    ("duplicate_site", lambda t: pl.concat([t.head(1), t])),
    # A second ALT at one position is a duplicate too: an absence there would be read as reference twice.
    ("duplicate_site", lambda t: pl.concat([t.head(1).with_columns(alt=pl.col("ref"), ref=pl.col("alt")), t])),
    ("unsorted", lambda t: t.reverse()),
    ("null_value", _at("ref", None)),
    ("allele_not_a_base", _at("alt", "AT")),
    ("allele_not_a_base", lambda t: t.with_columns(alt="ref")),
    ("not_an_autosome", lambda t: t.with_columns(chrom=pl.lit("chr") + pl.col("chrom"))),
    ("position_outside_assembly", _at("pos", 0)),
    ("position_outside_assembly", _at("pos", max(ASSEMBLY_LENGTHS[ASSEMBLY]["1"]) + 1)),
]


@pytest.mark.parametrize(("reason", "change"), BROKEN_SITES, ids=[f"{i}-{reason}" for i, (reason, _) in enumerate(BROKEN_SITES)])
def test_a_table_wrong_when_hashed_is_refused(made: Made, tmp_path: Path, reason: str, change: Callable[[pl.DataFrame], pl.DataFrame]) -> None:
    made.build(tmp_path)
    _rehash(tmp_path, change)
    _refused(reason, lambda: _load(tmp_path))


def test_broken_frequencies_loadings_and_people_are_refused(made: Made, tmp_path: Path) -> None:
    counted = made.build(tmp_path / "counts")
    for value in (1.5, -0.1, float("nan")):
        _frequency_panel(made, counted, tmp_path / "bare")
        _rehash(tmp_path / "bare", _at("af_japan", value))
        _refused("frequency_out_of_range", lambda: _load(tmp_path / "bare"))
    for name, reason, change in (
        ("sites", "scale_not_positive", _at("std", 0.0)),
        ("sites", "loading_not_finite", _at("load_1", None)),
        ("people", "loading_not_finite", _at("v_1", float("inf"))),
        ("people", "group_unknown", _at("population", "atlantis")),
        ("people", "duplicate_person", lambda t: pl.concat([t.head(1), t])),
        ("people", "unsorted", lambda t: t.reverse()),
        ("people", "null_value", _at("population", None)),
    ):
        _loadings_panel(tmp_path / "pca")
        _rehash(tmp_path / "pca", change, name)
        _refused(reason, lambda: _load(tmp_path / "pca"))


def _squared_length(column: str, total: float) -> Callable[[pl.DataFrame], pl.DataFrame]:
    """The table with one column scaled so that its squares sum to `total` times what they did."""
    return lambda t: t.with_columns(pl.col(column) * total**0.5)


def test_loadings_with_people_that_are_not_of_unit_length_are_refused(tmp_path: Path) -> None:
    """A panel that lost rows after its decomposition, or was scaled otherwise, places people wrongly and nothing else in
    it shows that. The same scale inside the tolerance loads, so the refusal is the size of the error and not the edit."""
    pca = tmp_path / "pca"
    within, beyond = 1 + 5e-7, 1 + 2e-6  # around the agreed 1e-6, written out so that a changed tolerance fails here
    for name, column in (("sites", "load_2"), ("people", "v_2")):
        for total in (within, 2 - within):
            _loadings_panel(pca)
            _rehash(pca, _squared_length(column, total), name)
            assert _load(pca).carries_people()
        lost = lambda t: t.filter(pl.int_range(pl.len()) != t[column].abs().arg_max())  # noqa: E731
        for change in (_squared_length(column, beyond), _squared_length(column, 2 - beyond), _squared_length(column, 0.0), lost):
            _loadings_panel(pca)
            _rehash(pca, change, name)
            _refused("not_unit_length", lambda: _load(pca))


def test_the_loadings_are_checked_where_the_people_were_left_behind(tmp_path: Path) -> None:
    """The metadata names the people, so the loadings are still one factor of that decomposition."""
    _loadings_panel(tmp_path)
    panel_files(tmp_path, PANEL, ASSEMBLY)["people"].unlink()
    _rehash(tmp_path, _squared_length("load_1", 1.01))
    _refused("not_unit_length", lambda: _load(tmp_path))


def test_loadings_without_people_are_held_to_no_scale(tmp_path: Path) -> None:
    """Published loadings alone (Privé's) carry their maker's scale."""
    panel, *_ = _loadings_panel(tmp_path / "pca")
    alone = write_panel(
        tmp_path / "alone", panel.table.with_columns(pl.col("^load_.*$") * 7), panel=PANEL, version="1", assembly=ASSEMBLY,
        method="published_loadings", method_version="1", parameters={}, sources=[SOURCE], axes=panel.metadata.axes,
    )
    assert _load(tmp_path / "alone").table.equals(alone.table)


def test_the_writer_refuses_what_is_not_of_unit_length(tmp_path: Path) -> None:
    panel, *_ = _loadings_panel(tmp_path / "pca")
    metadata = panel.metadata
    for table, people in ((panel.table.tail(-20), panel.people), (panel.table, panel.people.tail(-5))):
        _refused(
            "not_unit_length",
            lambda: write_panel(
                tmp_path / "out", table, panel=PANEL, version="1", assembly=ASSEMBLY, method="reference_pca", method_version="1",
                parameters={}, sources=[SOURCE], groups=metadata.groups, axes=metadata.axes, people=people,
            ),
        )
    assert not (tmp_path / "out").exists()


def test_a_source_group_is_for_every_group_or_for_none(made: Made, tmp_path: Path) -> None:
    """`MID` is a group the source names and `ancestry` cannot: it is kept in the source's words, and it changes nothing
    about the fold."""
    source_groups = ["AFR", "EAS", "MID"]
    whole = made.build(tmp_path, groups=GROUPS.with_columns(source_group=pl.Series(source_groups)))
    assert [g.source_group for g in _load(tmp_path).metadata.groups] == source_groups
    assert broad_groups(whole)["middle_east"] is None
    assert [g.source_group for g in made.build(tmp_path).metadata.groups] == [None] * 3
    for half in (["AFR", None, "MID"], [None, None, "MID"]):
        _refused("metadata_invalid", lambda: made.build(tmp_path / "half", groups=GROUPS.with_columns(source_group=pl.Series(half))))
    made.build(tmp_path)
    _edit_metadata(tmp_path, lambda raw: raw["groups"][0].update(source_group="AFR"))
    assert "source_group" in _refused("metadata_invalid", lambda: _load(tmp_path)).detail


def test_swapped_alleles_need_a_reference_to_be_seen(made: Made, tmp_path: Path) -> None:
    """Hashed after the swap, a panel looks whole: only the reference base tells. Without one it loads, which is what
    `ref_collection` null warns of."""
    store = made.store(tmp_path)
    panel = made.build(tmp_path / "p", reference=store)
    assert panel.metadata.ref_collection == store.collection_for(ASSEMBLY)
    assert _load(tmp_path / "p", reference=store).table.equals(panel.table)
    _rehash(tmp_path / "p", lambda t: t.with_columns(ref="alt", alt="ref"))
    assert _load(tmp_path / "p").metadata.sites.rows == panel.table.height
    _refused("ref_not_reference", lambda: _load(tmp_path / "p", reference=store))
    swapped = made.genotypes.with_columns(ref="alt", alt="ref")
    _refused("ref_not_reference", lambda: made.build(tmp_path / "q", genotypes=swapped, reference=store))
    assert not (tmp_path / "q").exists()
    assert made.build(tmp_path / "r").metadata.ref_collection is None


# --- refusals: what the builder is given -----------------------------------------------------------------------------


def test_the_builder_refuses_what_it_cannot_count(made: Made, tmp_path: Path) -> None:
    out = tmp_path / "out"
    genotypes, people = made.genotypes, made.people
    diploid = people.filter(~pl.col("pseudo_haploid"))["iid"][0]
    haploid = people.filter("pseudo_haploid")["iid"][0]
    for reason, given in (
        ("genotype_unreadable", {"genotypes": _at(diploid, -1)(genotypes)}),
        ("genotype_unreadable", {"genotypes": _at(diploid, 3)(genotypes)}),
        ("genotype_unreadable", {"genotypes": _at(haploid, 1)(genotypes)}),
        ("dtype_mismatch", {"genotypes": genotypes.with_columns(pl.col(diploid).cast(pl.Float64))}),
        ("columns_mismatch", {"genotypes": genotypes.drop(diploid)}),
        ("columns_mismatch", {"people": people.head(5)}),
        ("columns_mismatch", {"people": people.drop("pseudo_haploid")}),
        ("null_value", {"people": _at("pseudo_haploid", None)(people)}),
        ("duplicate_person", {"people": pl.concat([people, people.head(1)])}),
        ("group_unknown", {"groups": GROUPS.head(2)}),
        ("group_unknown", {"groups": pl.concat([GROUPS, GROUPS.head(1)])}),
        ("duplicate_site", {"genotypes": pl.concat([genotypes, genotypes.head(1)])}),
        ("assembly_unknown", {"assembly": "hg19"}),
        ("metadata_invalid", {"parameters": {"floor": float("nan")}}),
        ("metadata_invalid", {"panel": "Not a token"}),
    ):
        _refused(reason, lambda: made.build(out, **given))
    with pytest.raises(ValueError, match="n_people"):
        made.build(out, parameters={"n_people": 3})
    assert not out.exists(), "a refused build writes nothing"


def test_a_refused_rebuild_leaves_the_panel_there_whole(made: Made, tmp_path: Path) -> None:
    before = made.build(tmp_path)
    _refused("duplicate_site", lambda: made.build(tmp_path, version="2", genotypes=pl.concat([made.genotypes, made.genotypes.head(1)])))
    assert _load(tmp_path).metadata == before.metadata
