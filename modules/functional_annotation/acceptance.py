"""Completion evidence for functional_annotation when a succeeded run records no standard module status."""

from pathlib import Path

from control.acceptance_helpers import checked_output
from control.status import read_json, recorded_state
from functional_summary.summarize import status_row
from lib.states import COMPLETED, EMPTY_CANDIDATES


def functional_evidence(run):
    root = run.results / "functional_annotation"
    manifest = root / "files.json"
    checked_output(run, manifest)
    record = read_json(manifest)
    if (
        recorded_state(record) != COMPLETED
        or not isinstance(record.get("files"), list)
        or not record["files"]
    ):
        raise ValueError("functional delivery has no completed file list")
    delivered = set()
    for entry in record["files"]:
        if not isinstance(entry, dict) or not isinstance(entry.get("path"), str):
            raise ValueError("functional delivery has a malformed file entry")
        path = Path(entry["path"])
        relative = path.relative_to(root)
        if relative in delivered:
            raise ValueError(f"duplicate functional output: {relative}")
        checked_output(run, path, entry)
        delivered.add(relative)
    params = run.effective["modules"]["functional_annotation"]["parameters"]
    states = []
    required = set()
    for kind, key, suffix in (("diamond", "diamond_databases", ".tsv"), ("hmm", "hmm_profiles", ".tbl")):
        for panel in params.get(key, []):
            status = Path(kind) / f"{panel}.status.tsv"
            if status not in delivered:
                raise ValueError(f"missing status for configured panel {panel}")
            states.append(status_row(root / status, panel)["status"])
            required.add(Path(kind) / f"{panel}{suffix}")
    if params.get("amrfinder"):
        required.update(Path("amrfinderplus") / name for name in ("hits.tsv", "summary.tsv"))
    if params.get("resfinder"):
        required.add(Path("resfinder/hits.tsv"))
    missing = required - delivered
    if missing:
        raise ValueError(f"missing configured functional output: {min(missing)}")
    only_empty_panels = states and set(states) == {"no_query_sequences"}
    other_searches = params.get("amrfinder") or params.get("resfinder")
    state = EMPTY_CANDIDATES if only_empty_panels and not other_searches else COMPLETED
    return state, f"verified functional delivery and {len(states)} configured panel status record(s)"


NATIVE_EVIDENCE = {"functional_annotation": functional_evidence}
LEGACY_EXPORTS = {"functional_evidence": functional_evidence}
