"""RM328: the core imports without pyliftover, and `just_vcf.conversions` names the extra it needs.

Apart from tests/test_conversions.py, which skips whole where pyliftover is absent: this one must run there.
"""

import subprocess
import sys


def test_the_core_imports_without_pyliftover_and_the_extra_names_itself() -> None:
    script = (
        "import sys\n"
        "sys.modules['pyliftover'] = None\n"  # an import of it now raises ImportError, as if not installed
        "import just_vcf\n"
        "assert 'just_vcf.conversions' not in sys.modules\n"
        "try:\n"
        "    import just_vcf.conversions\n"
        "except ImportError as error:\n"
        "    print(error)\n"
        "else:\n"
        "    raise SystemExit('just_vcf.conversions imported without pyliftover')\n"
    )
    done = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, check=False)
    assert done.returncode == 0, done.stderr
    assert "pip install 'just-vcf[conversions]'" in done.stdout
