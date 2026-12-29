#!/usr/bin/env python
"""Build the AADR counts panels on this machine (RM402, `just_vcf.ancestry.aadr_sources`).

    uv run python scripts/ancestry_aadr_counts_panels.py --aadr DIR --panels DIR --reference DIR [--which both]

`--aadr` holds AADR v66.p1's 1240K files (`v66.p1_1240K.aadr.patch.PUB.{geno,snp,ind}` and
`v66.p1_1240K.aadr.PUB.anno`), read and never written. The library holds every rule; this script holds the
paths, the source record and the report. No panel it writes is committed or shipped: AADR's terms are
unreviewed, so each panel's one source says so with `licence_reviewed` false.
"""

import argparse
import json
import logging
import resource
import sys
import time
from pathlib import Path

from just_vcf.ancestry.aadr_sources import build_ancient_panel, build_archaic_panel
from just_vcf.ancestry.panels import PanelSource

PREFIX = "v66.p1_1240K.aadr.patch.PUB"
ANNO = "v66.p1_1240K.aadr.PUB.anno"
SOURCE = PanelSource(
    name="Allen Ancient DNA Resource (AADR) v66.p1, 1240K",
    version="v66.p1",
    url="https://dataverse.harvard.edu/dataverse/reich_lab",
    sha256=None,
    licence=None,
    licence_reviewed=False,
)

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger("rm402")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--aadr", type=Path, required=True)
    parser.add_argument("--panels", type=Path, required=True)
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--work", type=Path, required=True, help="where the report and the held-out people go")
    parser.add_argument("--which", choices=["ancient", "archaic", "both"], default="both")
    parser.add_argument("--version", default="0.1.0")
    args = parser.parse_args()
    args.panels.mkdir(parents=True, exist_ok=True)
    args.work.mkdir(parents=True, exist_ok=True)
    prefix, anno = args.aadr / PREFIX, args.aadr / ANNO

    report: dict[str, object] = {}
    builders = {"ancient": build_ancient_panel, "archaic": build_archaic_panel}
    for name, builder in builders.items():
        if args.which not in (name, "both"):
            continue
        started = time.time()
        built = builder(prefix, anno, args.panels, source=SOURCE, version=args.version, reference=args.reference)
        built.people.write_parquet(args.work / f"{name}_people.parquet")
        built.held_out.write_parquet(args.work / f"{name}_held_out.parquet")
        report[name] = {
            "panel": built.panel.metadata.panel,
            "assembly": built.panel.metadata.assembly,
            "sites": built.panel.table.height,
            "groups": {group.source_label: group.n_people for group in built.panel.metadata.groups},
            "pseudo_haploid": built.panel.metadata.parameters.get("n_pseudo_haploid"),
            "held_out": sorted(built.held_out["genetic_id"].to_list()),
            "counts": built.counts,
            "seconds": round(time.time() - started, 1),
            "peak_rss_gb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6, 2),
        }
        logger.info("%s: %s", name, json.dumps(report[name], default=str)[:600])
    (args.work / "aadr_panels.json").write_text(json.dumps(report, indent=1, default=str) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
