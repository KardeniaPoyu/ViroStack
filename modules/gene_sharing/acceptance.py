"""Completion evidence for gene_sharing when a succeeded run records no standard module status."""

from control.acceptance_helpers import checked_output
from control.identity import file_hash
from control.status import read_json
from lib.states import COMPLETED, EMPTY_CANDIDATES


def gene_sharing_evidence(run):
    root = run.results / "gene_sharing/summary"
    for name in (
        "query_assignments.tsv",
        "reference_assignments.tsv",
        "prediction_evidence.tsv",
        "summary.json",
    ):
        if not checked_output(run, root / name)["bytes"]:
            raise ValueError(f"empty vConTACT3 summary product: {name}")
    summary = read_json(root / "summary.json") or {}
    receipt = run.run / "work/gene_sharing/accepted/vcontact3_accepted.json"
    checked_output(run, receipt)
    record = read_json(receipt) or {}
    state = record.get("status")
    if state not in ("computed", "no_candidates") or summary.get("status") != state:
        raise ValueError("vConTACT3 completion receipt and summary have inconsistent or missing states")
    if summary.get("manifest_sha256") != file_hash(receipt):
        raise ValueError("vConTACT3 summary does not match its completion receipt")
    return (
        COMPLETED if state == "computed" else EMPTY_CANDIDATES,
        f"verified vConTACT3 receipt and summary ({state})",
    )


NATIVE_EVIDENCE = {"gene_sharing": gene_sharing_evidence}
LEGACY_EXPORTS = {"gene_sharing_evidence": gene_sharing_evidence}
