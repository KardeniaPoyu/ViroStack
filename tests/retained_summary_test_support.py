"""Build the same versioned input selection as the normal result-summary rule."""

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "modules/result_summary/scripts"))
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from lib.abundance_bundle import ABUNDANCE_METRICS, external_abundance_markers  # noqa: E402
from retained_inputs import available_adapters, encode_retained_inputs  # noqa: E402


def retained_input_args(sources, statuses=None, *, readers=None, abundance_status=None):
    """Return a CLI argument pair for an already selected set of fixture files.

    By default the readers are chosen as the rule chooses them (``CTX.summary_adapters``, which
    calls ``available_adapters``): every source with complete reader inputs goes through its typed
    reader. The abundance reader then gets the provenance the rule gives it
    (``CTX.summary_abundance_markers``): ``abundance_status`` for this run's own policy folder, else
    the policy records found next to imported matrices. ``readers`` binds an explicit, possibly empty,
    selection instead; ``readers=()`` is the direct-table route, kept for equivalence tests.
    """
    selected = available_adapters(sources) if readers is None else list(readers)
    markers = None
    if "abundance" in selected and abundance_status is None:
        markers = external_abundance_markers({metric: sources[metric] for metric in ABUNDANCE_METRICS})
    return (
        "--retained-inputs",
        encode_retained_inputs(
            sources,
            selected,
            {} if statuses is None else statuses,
            abundance_status=abundance_status,
            abundance_markers=markers or None,
        ),
    )
