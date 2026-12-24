"""RM350: pyliftover is a dev dependency, the tests' second opinion on liftover (D8), never the library's.

The package must import without it, no module under `src/just_vcf` may import it, and `just_vcf.conversions`, the
unreleased extra's module it once served (RM328), is gone. Apart from tests/test_pyliftover_oracle.py, which needs
pyliftover: this one must pass where it is absent.
"""

import ast
import subprocess
import sys
from pathlib import Path

import just_vcf

PACKAGE = Path(just_vcf.__file__).resolve().parent


def test_the_package_imports_without_pyliftover() -> None:
    script = (
        "import importlib.util, sys\n"
        "sys.modules['pyliftover'] = None\n"  # an import of it now raises ImportError, as if not installed
        "import just_vcf\n"
        "assert 'pyliftover' not in [name for name, module in sys.modules.items() if module is not None]\n"
        "assert importlib.util.find_spec('just_vcf.conversions') is None, 'just_vcf.conversions is back'\n"
    )
    done = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, check=False)
    assert done.returncode == 0, done.stderr


def pyliftover_imports(source: str) -> list[int]:
    """The lines of `source` that import pyliftover or a module under it."""
    lines = []
    for node in ast.walk(ast.parse(source)):
        if isinstance(node, ast.Import):
            names = [alias.name for alias in node.names]
        elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
            names = [node.module]
        else:
            continue
        if any(name == "pyliftover" or name.startswith("pyliftover.") for name in names):
            lines.append(node.lineno)
    return lines


def test_the_import_check_finds_an_import_of_pyliftover() -> None:
    """The control: each form of the import is found, and a name that only starts alike is not."""
    assert pyliftover_imports("import pyliftover\nfrom pyliftover import LiftOver\nimport os, pyliftover.chainfile\n") == [1, 2, 3]
    assert pyliftover_imports("import pyliftover_oracle\nfrom pyliftovers import x\nimport os\n") == []


def test_no_module_of_the_package_imports_pyliftover() -> None:
    found = {str(path.relative_to(PACKAGE)): lines for path in sorted(PACKAGE.rglob("*.py")) if (lines := pyliftover_imports(path.read_text(encoding="utf-8")))}
    assert found == {}
