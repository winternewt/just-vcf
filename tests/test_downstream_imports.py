"""The names just-dna-lite imports from just-vcf stay where they are, as the kind of object it uses (RM391).

just-dna-lite asks for `just-vcf>=0.2.2` with no upper bound, so every release reaches it. The tables below are
written out by hand from its code (read at just-dna-lite bdbfbfd2; docs/ROADMAP.md RM391), never derived from our own
`__all__`, so a refactor that moves, renames or retypes one of them fails here before it fails there. A name leaves a table only in a release after just-dna-lite has moved off it
(docs/CHANGELOG.md).

`LITE_IMPORTS` is RM391's list: the `from just_vcf.<module> import <name>` lines of its shipped code, tests and scripts.
`LITE_ATTRIBUTES` is what it reaches as an attribute after `import just_vcf` or `from just_vcf import schema`, which an
import line does not show. Each is pinned by kind, and a constant by its value where lite reads it as data.
`LITE_FIELDS` and `LITE_CALLS` come from its shipped code itself (D22, 2026-12-27, let us read it): the fields it reads
off a result, and how many arguments it passes by position and which by keyword.

`PUBLIC_PROJECTION` is what RM391 made public in `just_vcf.ancestry` from the private `_projection`: the same objects,
so code on either name sees one function.
"""

import enum
import importlib
import inspect
from types import ModuleType

import polars as pl
import pytest

import just_vcf

#: (module, name, kind). A kind is "function", "class" (not an enum), "enum", or the type a constant must be.
LITE_IMPORTS: list[tuple[str, str, str | type]] = [
    # shipped code
    ("just_vcf.ancestry.pca", "PcaPanel", "class"),
    ("just_vcf.ancestry.pca", "load_pca_panel", "function"),
    ("just_vcf.ancestry.pca", "panel_paths", "function"),
    ("just_vcf.ancestry.pca", "project_restricted", "function"),
    ("just_vcf.ancestry.sites", "facet_of", "function"),
    ("just_vcf.ancestry.sites", "site_dosages", "function"),
    ("just_vcf.ancestry._projection", "DEFAULT_MISSING", float),
    ("just_vcf.ancestry._projection", "ReferencePCA", "class"),
    ("just_vcf.ancestry._projection", "project_samples", "function"),
    ("just_vcf.ancestry._projection", "standardize", "function"),
    ("just_vcf.formats", "get_spec", "function"),
    ("just_vcf.formats.spec", "Family", "enum"),
    ("just_vcf.schema", "CallsetType", "enum"),
    ("just_vcf.schema", "ContentFilter", "enum"),
    ("just_vcf.karyotype", "DEPTH_REFERENCE_CHROM", str),
    ("just_vcf.karyotype", "XCopies", "enum"),
    ("just_vcf.karyotype", "estimate", "function"),
    ("just_vcf.karyotype", "measure", "function"),
    ("just_vcf.loaders.vcf", "FORMATS", frozenset),
    # its tests and scripts
    ("just_vcf.ancestry._projection", "oadp", "function"),
    ("just_vcf.ancestry._projection", "svd_eigcov", "function"),
    ("just_vcf.ancestry._projection", "ref_aug_procrustes", "function"),
    ("just_vcf.ancestry._projection", "svd_online_from_projection", "function"),
    ("just_vcf.ancestry._projection", "build_reference_pca", "function"),
    ("just_vcf.ancestry.pca", "build_pca_panel", "function"),
    ("just_vcf.assembly", "infer_assembly", "function"),
    ("just_vcf.assembly", "ASSEMBLY_LENGTHS", dict),
    ("just_vcf.bgzf", "compress_block", "function"),
]

#: Reached as attributes, not imported by name: (module, dotted attribute path, kind).
LITE_ATTRIBUTES: list[tuple[str, str, str | type]] = [
    ("just_vcf", "load", "function"),
    ("just_vcf", "rejoin_split", "function"),
    ("just_vcf", "read_chain", "function"),
    ("just_vcf", "lift_positions", "function"),
    ("just_vcf", "liftover", "function"),
    ("just_vcf", "reference_dir", "function"),
    ("just_vcf", "resolve_ref", "function"),
    ("just_vcf", "vcf_samples", "function"),
    ("just_vcf", "sniff", "function"),
    ("just_vcf", "Chain", "class"),
    ("just_vcf", "Loaded", "class"),
    ("just_vcf", "Sniffed", "class"),
    ("just_vcf", "ReferenceStore", "class"),
    ("just_vcf", "ReferenceStore.open", "callable"),
    ("just_vcf", "ReferenceStore.add_fasta", "callable"),
    ("just_vcf", "ReferenceStore.collection_for", "callable"),
    ("just_vcf", "MultiSampleError", "exception"),
    ("just_vcf", "ReferenceMismatchError", "exception"),
    ("just_vcf", "UnsupportedFormatError", "exception"),
    ("just_vcf", "SniffOutcome", "enum"),
    ("just_vcf", "SniffOutcome.DETECTED", "member"),
    ("just_vcf", "SniffOutcome.NOT_VARIANT_DATA", "member"),
    ("just_vcf", "SniffOutcome.UNREADABLE", "member"),
    ("just_vcf", "CallsetType", "enum"),
    ("just_vcf", "CallsetType.ARRAY", "member"),
    ("just_vcf", "LOADABLE_FORMATS", frozenset),
    ("just_vcf.formats.spec", "Family.GENOTYPE_TABLE", "member"),
    ("just_vcf.schema", "FACETS", pl.Schema),
    ("just_vcf.schema", "canonical_chrom", "function"),
    ("just_vcf.schema", "contig_map", "function"),
]

#: The `_projection` names lite's shipped code imports, public in `just_vcf.ancestry` since RM391, plus the
#: constructor of the model they work on. The rest of `_projection` lite reaches (`oadp`, `svd_eigcov`,
#: `ref_aug_procrustes`, `svd_online_from_projection`) is the algebra beneath, kept private and pinned above.
PUBLIC_PROJECTION = ("DEFAULT_MISSING", "ReferencePCA", "build_reference_pca", "project_samples", "standardize")

#: Fields of `Loaded` lite reads (`loaded.facets`, `result.warnings`, `loaded.schema_version`).
LOADED_FIELDS = ("facets", "warnings", "schema_version")


def _module(name: str) -> ModuleType:
    """The module, skipping where it is behind the `ancestry` extra and numpy is absent."""
    if name.startswith("just_vcf.ancestry"):
        pytest.importorskip("numpy")
    return importlib.import_module(name)


def _resolve(module: str, path: str) -> object:
    found: object = _module(module)
    for part in path.split("."):
        found = getattr(found, part)
    return found


def _is_kind(found: object, kind: str | type) -> bool:
    if isinstance(kind, type):
        return isinstance(found, kind)
    if kind == "function":
        return inspect.isfunction(found)
    if kind == "callable":
        return callable(found)
    if kind == "enum":
        return isinstance(found, type) and issubclass(found, enum.Enum)
    if kind == "member":
        return isinstance(found, enum.Enum)
    if kind == "exception":
        return isinstance(found, type) and issubclass(found, Exception)
    if kind == "class":
        return isinstance(found, type) and not issubclass(found, enum.Enum)
    raise AssertionError(f"unknown kind {kind!r}")


@pytest.mark.parametrize(("module", "name", "kind"), LITE_IMPORTS, ids=[f"{m}.{n}" for m, n, _ in LITE_IMPORTS])
def test_a_name_lite_imports_is_where_it_imports_it_from(module: str, name: str, kind: str | type) -> None:
    found = _resolve(module, name)
    assert _is_kind(found, kind), f"{module}.{name} is {type(found).__name__}, lite uses it as {kind}"


@pytest.mark.parametrize(("module", "path", "kind"), LITE_ATTRIBUTES, ids=[f"{m}.{p}" for m, p, _ in LITE_ATTRIBUTES])
def test_an_attribute_lite_reaches_is_there(module: str, path: str, kind: str | type) -> None:
    found = _resolve(module, path)
    assert _is_kind(found, kind), f"{module}.{path} is {type(found).__name__}, lite uses it as {kind}"


def test_the_top_level_names_lite_reaches_are_public() -> None:
    """A top-level name lite reads is in `just_vcf.__all__`, the contract, not merely importable."""
    top = {path.split(".")[0] for module, path, _ in LITE_ATTRIBUTES if module == "just_vcf"}
    assert top - set(just_vcf.__all__) == set()


def test_loaded_keeps_the_fields_lite_reads() -> None:
    assert set(LOADED_FIELDS) <= set(just_vcf.Loaded.model_fields)


def test_constants_lite_reads_as_data_keep_their_values_and_shape() -> None:
    """The values lite stores or compares against: the missing-dosage sentinel it writes into its own matrices, the
    chromosome its depth ratio divides by, the format set it intersects with `LOADABLE_FORMATS`, the length table
    keyed by assembly then contig, and a facet column it casts to."""
    formats = _resolve("just_vcf.loaders.vcf", "FORMATS")
    lengths_by_assembly = _resolve("just_vcf.assembly", "ASSEMBLY_LENGTHS")
    assert _resolve("just_vcf.karyotype", "DEPTH_REFERENCE_CHROM") == "20"
    assert formats & just_vcf.LOADABLE_FORMATS == formats, "every VCF layout is loadable"
    assert all(isinstance(name, str) for name in formats)
    assert {"GRCh37", "GRCh38"} <= set(lengths_by_assembly)
    assert all(isinstance(lengths, dict) for lengths in lengths_by_assembly.values())
    assert "assembly_label_basis" in _resolve("just_vcf.schema", "FACETS")
    assert just_vcf.CallsetType.ARRAY.value == "array"
    assert _resolve("just_vcf.ancestry._projection", "DEFAULT_MISSING") == -9.0


@pytest.mark.parametrize("name", PUBLIC_PROJECTION)
def test_a_public_projection_name_is_the_private_object(name: str) -> None:
    """`just_vcf.ancestry.<name>` is `just_vcf.ancestry._projection.<name>` itself, and in the curated `__all__`."""
    ancestry = _module("just_vcf.ancestry")
    private = _module("just_vcf.ancestry._projection")
    assert name in ancestry.__all__
    assert getattr(ancestry, name) is getattr(private, name)


#: What lite's shipped code reads off the objects (D22 let us read its code, 2026-12-27): fields of a result or
#: model, (class, field names). A class is named by where it lives here; lite reaches it through a function's result.
LITE_FIELDS: list[tuple[str, str, tuple[str, ...]]] = [
    ("just_vcf.ancestry.pca", "PcaPanel", ("name", "pca", "sites", "superpops", "populations")),
    ("just_vcf.ancestry.sites", "SiteDosages", ("dosage", "n_observed")),
    ("just_vcf.karyotype", "SexChromosomeEvidence", ("x_heterozygosity", "x_copies", "x_copies_reason")),
]

#: How lite calls them: (module, function, the leading positional parameters it passes, the keywords it passes). Only
#: the count and order of the positional ones and the keywords' names are pinned; lite passes them by position, so a
#: parameter renamed in place does not reach it, one moved or inserted does.
LITE_CALLS: list[tuple[str, str, int, tuple[str, ...]]] = [
    ("just_vcf.ancestry._projection", "ReferencePCA", 8, ()),
    ("just_vcf.ancestry._projection", "standardize", 3, ("miss",)),
    ("just_vcf.ancestry._projection", "project_samples", 2, ()),
    ("just_vcf.ancestry.pca", "project_restricted", 3, ()),
    ("just_vcf.ancestry.pca", "panel_paths", 3, ()),
    ("just_vcf.ancestry.pca", "load_pca_panel", 3, ()),
    ("just_vcf.ancestry.sites", "site_dosages", 3, ()),
    ("just_vcf.ancestry.sites", "facet_of", 1, ()),
    ("just_vcf.karyotype", "measure", 2, ()),
    ("just_vcf.karyotype", "estimate", 4, ("content_filter",)),
]


def _field_names(cls: type) -> set[str]:
    fields = getattr(cls, "model_fields", None)
    if fields is not None:
        return set(fields)
    return {*getattr(cls, "__slots__", ()), *getattr(cls, "__dataclass_fields__", {})}


@pytest.mark.parametrize(("module", "name", "fields"), LITE_FIELDS, ids=[f"{m}.{n}" for m, n, _ in LITE_FIELDS])
def test_a_result_lite_reads_keeps_its_fields(module: str, name: str, fields: tuple[str, ...]) -> None:
    assert set(fields) - _field_names(_resolve(module, name)) == set()


def test_reference_pca_keeps_its_constructor_order_and_slots() -> None:
    """lite rebuilds a `ReferencePCA` positionally from a panel's (`ReferencePCA(mean, std, s, V, U, dim_ref, dim_stu,
    dim_online)`) and reads `mean`, `std`, `s`, `V` and `U` off it."""
    reference_pca = _resolve("just_vcf.ancestry._projection", "ReferencePCA")
    order = ("mean", "std", "s", "V", "U", "dim_ref", "dim_stu", "dim_online")
    assert tuple(inspect.signature(reference_pca).parameters) == order
    assert set(order) <= _field_names(reference_pca)


def test_estimate_answers_with_the_result_lite_reads() -> None:
    estimate = _resolve("just_vcf.karyotype", "estimate")
    assert inspect.signature(estimate, eval_str=True).return_annotation is _resolve(
        "just_vcf.karyotype", "SexChromosomeEvidence"
    )


@pytest.mark.parametrize(
    ("module", "name", "positional", "keywords"), LITE_CALLS, ids=[f"{m}.{n}" for m, n, _, _ in LITE_CALLS]
)
def test_a_function_lite_calls_takes_what_it_passes(
    module: str, name: str, positional: int, keywords: tuple[str, ...]
) -> None:
    parameters = list(inspect.signature(_resolve(module, name)).parameters.values())
    leading = parameters[:positional]
    assert len(leading) == positional and all(
        p.kind in (p.POSITIONAL_ONLY, p.POSITIONAL_OR_KEYWORD) for p in leading
    ), f"{module}.{name} no longer takes {positional} leading positional parameters"
    variadic = (inspect.Parameter.VAR_POSITIONAL, inspect.Parameter.VAR_KEYWORD)
    rest = parameters[positional:]
    required = [p.name for p in rest if p.default is p.empty and p.kind not in variadic and p.name not in keywords]
    assert required == [], f"{module}.{name} now requires {required}, which lite does not pass"
    named = {p.name for p in parameters if p.kind in (p.POSITIONAL_OR_KEYWORD, p.KEYWORD_ONLY)}
    assert set(keywords) <= named
