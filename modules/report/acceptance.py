"""Completion evidence for report when a succeeded run records no standard module status."""

from control.acceptance_helpers import checked_output
from control.stage_acceptance import NO_STATUS


def report_evidence(run):
    if not checked_output(run, run.run / "report/index.html")["bytes"]:
        raise ValueError("report/index.html is empty")
    return NO_STATUS, "verified non-empty report/index.html (file only, no producer status)"


NATIVE_EVIDENCE = {"report": report_evidence}
LEGACY_EXPORTS = {"report_evidence": report_evidence}
