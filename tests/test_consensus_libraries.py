"""RM324: `consensus` warns on parents that share a stated library (RM320's `facets.stated_library`).

Two callers over one library's reads are not independent evidence, yet the posterior weighs every
parent as independent. Until a model for that exists, `consensus` names such facets, one warning line
per shared library with a count, and, where some parent states a library, counts the parents that
state none: their independence is unknown, never assumed. Labels compare exactly, as recorded. Nothing is refused and no row changes. The library label is the caller's own
and may identify a person, so no warning prints it. Every fixture is synthetic, under `tmp_path`.
"""

from pathlib import Path

import polars as pl

from just_vcf.consensus import Consensus, consensus
from just_vcf.loading import Loaded
from test_consensus import TRIANGLE, facet, snv
from test_consensus import store as store  # noqa: F401 (a fixture)

SHARED = "share one stated library"
UNKNOWN = "state no library"
LABELS = ("LIB-A", "LIB-B", "LIB-C", "lib-a")


def _facets(tmp_path: Path, store, n: int) -> list[Loaded]:  # noqa: F811
    """`n` facets of three callers over the same alleles, each its own file, stating no library."""
    callers = ("X", "Y", "Z")
    records = [snv("1", 100, "0/1"), snv("1", 200, "1/1"), snv("1", 300, "0/0")]
    return [facet(tmp_path, f"f{i}", callers[i % 3], "1", records, store) for i in range(n)]


def _stating(parents: list[Loaded], libraries: list[str | None]) -> list[Loaded]:
    """The same parents, each stating the library given for it (None: not stated)."""
    return [
        Loaded(facets=p.facets.with_columns(pl.lit(lib, dtype=pl.String).alias("stated_library")), calls=p.calls, blocks=p.blocks, links=p.links)
        for p, lib in zip(parents, libraries, strict=True)
    ]


def _id(parent: Loaded) -> str:
    return parent.facets.collect()["facet_id"].item()


def _lines(result: Consensus, marker: str) -> list[str]:
    return [line for line in result.warnings if marker in line]


def _no_label(result: Consensus) -> None:
    assert not any(label.lower() in line.lower() for line in result.warnings for label in LABELS)


def test_two_facets_sharing_a_library_are_named_with_a_count(tmp_path: Path, store) -> None:  # noqa: F811
    parents = _stating(_facets(tmp_path, store, 2), ["LIB-A", "LIB-A"])
    result = consensus(parents, atlas=TRIANGLE)
    (line,) = _lines(result, SHARED)
    assert line.startswith("2 facet(s) ") and all(_id(p) in line for p in parents)
    assert _lines(result, UNKNOWN) == []
    _no_label(result)


def test_distinct_libraries_give_no_warning_and_one_library_does(tmp_path: Path, store) -> None:  # noqa: F811
    parents = _facets(tmp_path, store, 3)
    distinct = consensus(_stating(parents, ["LIB-A", "LIB-B", "LIB-C"]), atlas=TRIANGLE)
    assert _lines(distinct, SHARED) == [] and _lines(distinct, UNKNOWN) == []
    # The control: the same parents stating one library are warned about, all three named.
    one = consensus(_stating(parents, ["LIB-A", "LIB-A", "LIB-A"]), atlas=TRIANGLE)
    (line,) = _lines(one, SHARED)
    assert line.startswith("3 facet(s) ") and all(_id(p) in line for p in parents)
    # Labels compare as recorded: one told apart only by case is another library, as the consensus row's
    # `stated_library` reads it (null where its parents differ).
    spelled = consensus(_stating(parents, ["LIB-A", "lib-a", "LIB-A"]), atlas=TRIANGLE)
    (line,) = _lines(spelled, SHARED)
    assert line.startswith("2 facet(s) ") and _id(parents[0]) in line and _id(parents[2]) in line and _id(parents[1]) not in line
    assert spelled.facets.collect()["stated_library"].item() is None
    for result in (distinct, one, spelled):
        _no_label(result)


def test_facets_stating_no_library_are_counted_as_unknown(tmp_path: Path, store) -> None:  # noqa: F811
    parents = _facets(tmp_path, store, 2)
    # No parent states a library, as in every store of unstated facets: all are unknown alike, no line.
    none = consensus(_stating(parents, [None, None]), atlas=TRIANGLE)
    assert _lines(none, UNKNOWN) == [] and _lines(none, SHARED) == []
    # One stated library beside one unstated is not two independent facets: still unknown.
    half = consensus(_stating(parents, ["LIB-A", None]), atlas=TRIANGLE)
    assert [line.split(" facet(s)")[0] for line in _lines(half, UNKNOWN)] == ["1 of 2"]
    assert _lines(half, SHARED) == []
    _no_label(half)


def test_a_mixture_names_each_shared_library_and_counts_the_unknown(tmp_path: Path, store) -> None:  # noqa: F811
    # In facet id order, so LIB-B's group holds the smallest id and comes first: label order would not.
    parents = sorted(_facets(tmp_path, store, 6), key=_id)
    libraries = ["LIB-B", "LIB-A", "LIB-B", "LIB-A", "LIB-C", None]
    result = consensus(_stating(parents, libraries), atlas=TRIANGLE)
    groups = [sorted(_id(p) for p, lib in zip(parents, libraries) if lib == label) for label in ("LIB-A", "LIB-B")]
    groups.sort()  # ordered by their first facet id, never by the label
    lines = _lines(result, SHARED)
    assert len(lines) == 2
    for line, ids, k in zip(lines, groups, (1, 2)):
        assert line.startswith("2 facet(s) ") and f"({k} of 2 shared)" in line
        assert line.endswith(": " + ", ".join(ids))
    assert [line.split(" facet(s)")[0] for line in _lines(result, UNKNOWN)] == ["1 of 6"]
    _no_label(result)


def test_the_posterior_is_the_same_whatever_the_libraries(tmp_path: Path, store) -> None:  # noqa: F811
    parents = _facets(tmp_path, store, 3)
    results = [consensus(_stating(parents, libs), atlas=TRIANGLE) for libs in (["LIB-A"] * 3, [None] * 3, ["LIB-A", "LIB-B", "LIB-C"])]
    first = results[0]
    for other in results[1:]:
        assert other.facets.collect()["facet_id"].item() == first.facets.collect()["facet_id"].item()
        assert other.calls.collect().equals(first.calls.collect())
        assert other.support.collect().equals(first.support.collect())
