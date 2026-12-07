"""Completion evidence for host_prediction when a succeeded run records no standard module status."""

from pathlib import Path

from control.acceptance_helpers import checked_output
from control.status import read_json
from lib.states import COMPLETED, EMPTY_CANDIDATES


def host_evidence(run):
    params = run.effective["modules"]["host_prediction"]["parameters"]
    modes = ("prediction", "custom_prediction") if params.get("mode") == "both" else ("prediction",)
    states = set()
    tables = {f"Host_prediction_to_{rank}_m90.tsv" for rank in ("genus", "genome")}
    for mode in modes:
        root = run.results / "host_prediction" / mode
        receipt = root / "predictions.json"
        checked_output(run, receipt)
        record = read_json(receipt) or {}
        state = record.get("status")
        files = record.get("files")
        if state == "no_viral_sequences" and files == []:
            states.add(EMPTY_CANDIDATES)
            continue
        if state != COMPLETED or not isinstance(files, list) or len(files) != len(tables):
            raise ValueError(f"{mode}: invalid iPHoP prediction receipt")
        found = set()
        for entry in files:
            if not isinstance(entry, dict) or not isinstance(entry.get("path"), str):
                raise ValueError(f"{mode}: malformed iPHoP table receipt")
            path = Path(entry["path"])
            if path.parent != root / "native" or path.name not in tables or path.name in found:
                raise ValueError(f"{mode}: unexpected iPHoP prediction table")
            checked = checked_output(run, path)
            if not checked["bytes"] or checked["receipt_sha256"] != entry.get("sha256"):
                raise ValueError(f"{mode}: {path.name} differs from the iPHoP prediction receipt")
            found.add(path.name)
        states.add(COMPLETED)
    state = COMPLETED if COMPLETED in states else EMPTY_CANDIDATES
    return state, f"verified iPHoP evidence for {', '.join(modes)} ({', '.join(sorted(states))})"


NATIVE_EVIDENCE = {"host_prediction": host_evidence}
LEGACY_EXPORTS = {"host_evidence": host_evidence}
