"""Acceptance checks for the host_summary output tables."""

from control.acceptance_helpers import FAIL, PASS, SKIP, result, rows_of
from summary.source_branches import is_host_prediction


def check_host_consensus(run):
    name = "host_consensus_is_a_prediction"
    path = run.results / "result_summary/extensions/host_consensus.tsv"
    if not run.enabled("result_summary"):
        return [result(name, "result_summary", SKIP, "result_summary is not enabled")]
    if not path.is_file():
        return [result(name, "result_summary", SKIP, f"no {path.relative_to(run.run)} in this run")]
    rows, fields = rows_of(path)
    if "candidate_host_consensus" not in fields:
        return [result(name, "result_summary", FAIL, "host_consensus.tsv has no candidate_host_consensus")]
    # An empty consensus means "sources disagree or none"; any other value must be a real prediction.
    bad = [
        f"{row.get('votu')}: {row['candidate_host_consensus']!r}"
        for row in rows
        if row["candidate_host_consensus"] and not is_host_prediction(row["candidate_host_consensus"])
    ]
    resolved = sum(1 for row in rows if row["candidate_host_consensus"])
    detail = f"{len(rows)} rows, {resolved} with a consensus"
    return [result(name, "result_summary", FAIL if bad else PASS, detail, bad)]


CHECKS = ((40, check_host_consensus),)
LEGACY_EXPORTS = {
    "is_host_prediction": is_host_prediction,
}
