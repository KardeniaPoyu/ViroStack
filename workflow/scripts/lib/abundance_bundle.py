"""Read policy labels shipped alongside imported ViroStack abundance matrices."""

import json
from pathlib import Path

MATRIX_NAMES = {
    "counts": "votu_counts_breadth_filtered.tsv",
    "tpm": "votu_tpm.tsv",
    "rpkm": "votu_rpkm.tsv",
    "mean_depth": "votu_mean_depth.tsv",
}
POLICIES = {"primary", "strict", "breadth_filtered"}


def check_external_policies(paths: dict) -> None:
    """Reject conflicting known policies. A shared label alone cannot verify a shared origin."""
    known = {}
    for name, raw in paths.items():
        path = Path(raw).resolve()
        sidecar = path.parent / "status.json"
        if path.name != MATRIX_NAMES[name] or not sidecar.is_file():
            continue
        try:
            record = json.loads(sidecar.read_text())
        except (UnicodeError, json.JSONDecodeError):
            continue  # It could be an unrelated file beside an older external table.
        if isinstance(record, dict):
            label = record.get("policy") or record.get("default_policy")
            if isinstance(label, str) and label.removeprefix("coverm_") in POLICIES:
                known[name] = (label.removeprefix("coverm_"), sidecar)
    if len({policy for policy, _ in known.values()}) > 1:
        details = ", ".join(f"{name}: {policy} ({sidecar})" for name, (policy, sidecar) in known.items())
        raise ValueError(f"Imported abundance matrices have conflicting policies: {details}")
