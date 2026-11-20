"""Run a projection of saved summary artifacts."""

import argparse
import json
import sys
from pathlib import Path

from build import build_novelty

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "workflow/scripts"))
from lib.states import COMPLETED, DISABLED, EMPTY_CANDIDATES, NO_HITS, public_state  # noqa: E402
from lib.tables import read_tsv  # noqa: E402
from summary.source_extensions import abundance_index, annotation_index, write_tsv  # noqa: E402

OBSERVED = (COMPLETED, NO_HITS, EMPTY_CANDIDATES)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("annotation", "abundance", "summary-status", "sources", "output"):
        parser.add_argument(f"--{name}", required=True, type=Path)
    parser.add_argument("--identity", type=float, default=95.0)
    parser.add_argument("--coverage", type=float, default=85.0)
    args = parser.parse_args(argv)
    summary = json.loads(args.summary_status.read_text())
    _, source_rows = read_tsv(args.sources, ("source", "state"))
    sources = {row["source"]: public_state(row["state"] or DISABLED) for row in source_rows}
    if public_state(summary.get("abundance") or DISABLED) != COMPLETED:
        raise ValueError("Selected branch requires observed abundance")
    if sources.get("imgvr") not in OBSERVED:
        raise ValueError("IMG/VR comparison requires an observed IMG/VR search")
    if not (0 < args.identity <= 100 and 0 < args.coverage <= 100):
        raise ValueError("IMG/VR thresholds must be in (0,100]")
    annotation = annotation_index(read_tsv(args.annotation)[1])
    abundance = abundance_index(read_tsv(args.abundance)[1], annotation)
    args.output.mkdir(parents=True, exist_ok=True)
    build_novelty(annotation, abundance, args.output, args.identity, args.coverage / 100)
    path = args.output / "novelty_threshold_manifest.tsv"
    fields, records = read_tsv(path)
    records[0]["search_status"] = (
        "uses best upstream IMG/VR hit retained at >=70 percent identity by the source master table"
    )
    write_tsv(path, records, fields)
    state = public_state(summary.get("state") or DISABLED)
    (args.output / "imgvr_status.json").write_text(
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
