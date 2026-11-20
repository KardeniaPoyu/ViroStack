"""Build the same versioned input selection as the normal result-summary rule."""

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "modules/result_summary/scripts"))
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from retained_inputs import encode_retained_inputs  # noqa: E402


def retained_input_args(sources, statuses=None, *, readers=()):
    """Return a CLI argument pair for an already selected set of fixture files."""
    return (
        "--retained-inputs",
        encode_retained_inputs(sources, list(readers), {} if statuses is None else statuses),
    )
