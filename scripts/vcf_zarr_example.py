"""Write `assets/vcf_zarr/example.vcz`, the `vcf_zarr` format's synthetic example (RM359).

A VCF Zarr store is a directory, so its example cannot be a text head in its `FormatSpec` as every
other format's is. It is the `vcf` spec's own example, loaded and written by `write_vcf_zarr`, so the
facet guard (`tests/test_load_seams.py`) loads it beside the `vcf` example and their facets can be read
side by side. The store is a few hundred bytes: one site, one sample, no person's genotype.

    uv run python scripts/vcf_zarr_example.py

The store is written whole into a temporary directory and moved over the old one. Its root attributes
name the just-vcf version that wrote it, so a run under another version changes that one file.
`tests/test_load_vcf_zarr.py` checks that the committed store loads as the `vcf` example does.
"""

import logging
import shutil
import tempfile
from pathlib import Path

import typer

from just_vcf import load, write_vcf_zarr
from just_vcf.formats import get_spec

logger = logging.getLogger("vcf_zarr_example")

TARGET = Path(__file__).resolve().parent.parent / "assets" / "vcf_zarr" / "example.vcz"


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    with tempfile.TemporaryDirectory() as scratch:
        source = Path(scratch) / "example.vcf"
        source.write_text(get_spec("vcf").example)
        written = write_vcf_zarr(load(source), Path(scratch) / "example.vcz")
        TARGET.parent.mkdir(parents=True, exist_ok=True)
        shutil.rmtree(TARGET, ignore_errors=True)
        shutil.copytree(written.path, TARGET)
    logger.info("wrote %s: %d row(s), arrays %s", TARGET.relative_to(TARGET.parents[2]), written.rows_written, ", ".join(written.arrays))


if __name__ == "__main__":
    typer.run(main)
