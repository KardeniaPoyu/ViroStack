"""Run a projection of saved summary artifacts."""

import argparse
import json
import sys
from pathlib import Path

from build import build_taxonomy

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "workflow/scripts"))
from lib.states import COMPLETED, DISABLED, EMPTY_CANDIDATES, NO_HITS, public_state  # noqa: E402
from lib.tables import read_tsv  # noqa: E402
from summary.source_extensions import abundance_index, annotation_index  # noqa: E402

OBSERVED = (COMPLETED, NO_HITS, EMPTY_CANDIDATES)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("annotation", "abundance", "summary-status", "sources", "output"):
        parser.add_argument(f"--{name}", required=True, type=Path)
    args = parser.parse_args(argv)
    summary = json.loads(args.summary_status.read_text())
    _, source_rows = read_tsv(args.sources, ("source", "state"))
    sources = {row["source"]: public_state(row["state"] or DISABLED) for row in source_rows}
    if public_state(summary.get("abundance") or DISABLED) != COMPLETED:
        raise ValueError("Selected branch requires observed abundance")
    if not any(sources.get(tool) in OBSERVED for tool in ("genomad", "phabox", "imgvr")):
        raise ValueError("Taxonomy composition requires a selected taxonomy source")
    annotation = annotation_index(read_tsv(args.annotation)[1])
    abundance = abundance_index(read_tsv(args.abundance)[1], annotation)
    args.output.mkdir(parents=True, exist_ok=True)
    build_taxonomy(annotation, abundance, args.output)
    state = public_state(summary.get("state") or DISABLED)
    (args.output / "taxonomy_status.json").write_text(
        json.dumps(
            {
                "state": EMPTY_CANDIDATES if state == EMPTY_CANDIDATES else COMPLETED,
                "source_states": sources,
                "interpretation": "descriptive computational evidence; no infection, expression or activity established",
            },
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
