"""Risk R22 follow-up of audit V17: the promotion table carries dRep's ``filter_reason`` too.

``candidate_to_representative.tsv`` (dRep membership) names why dRep's own filter removed a selected
MAG (``length``, ``completeness``, ``contamination`` or ``completeness;contamination``). The candidate
audit ``candidate_to_representative_all.tsv`` written by promotion had the ``dRep_filtered`` status
without the reason. It now has the same ``filter_reason`` values (empty for every other status), and
promotion refuses a membership table whose reason does not fit its status. The dRep tables come from
the V17 fixture shaped like dRep 3.7.1's; no dRep is run.
"""

import csv
import importlib.util
from pathlib import Path
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts/mag"))


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, ROOT / path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


promotion = load("mag_promotion_r22", "workflow/scripts/mag/promotion.py")
v17 = load("mag_v17_fixtures_r22", "tests/test_mag_empty_focus_drep_filters.py")
LONG = v17.LONG


def rows(path):
    with Path(path).open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def promotion_inputs(tmp_path, selected, rejected=()):
    names = [*selected, *rejected]
    v17.write_table(
        tmp_path / "sources.tsv",
        ["source_sample", "original_mag_id", "new_mag_id", "sequence_sha256"],
        [{"source_sample": "f", "original_mag_id": n, "new_mag_id": n, "sequence_sha256": ""} for n in names],
    )
    v17.write_table(
        tmp_path / "contigs.tsv",
        ["contig_id", "mag_id", "dastool_bin", "source_sample"],
        [{"contig_id": f"{n}_contig", "mag_id": n, "dastool_bin": n, "source_sample": "f"} for n in names],
    )
    v17.write_table(
        tmp_path / "quality.tsv",
        ["mag_id", "selected"],
        [{"mag_id": n, "selected": str(n in selected)} for n in names],
    )


def promote(tmp_path, membership):
    promotion.promote(
        tmp_path / "sources.tsv",
        tmp_path / "contigs.tsv",
        tmp_path / "quality.tsv",
        membership,
        tmp_path / "all.tsv",
        tmp_path / "all_contigs.tsv",
    )
    return {r["candidate_mag_id"]: r for r in rows(tmp_path / "all.tsv")}


def test_promotion_table_has_the_membership_filter_reason(tmp_path):
    quality = {
        "rep": (LONG, 95, 2),
        "member": (LONG, 90, 1),
        "low_completeness": (LONG, 60, 2),
        "high_contamination": (LONG, 95, 8),
        "both": (LONG, 60, 8),
        "short": (4000, 95, 2),
    }
    run, out, _ = v17.drep_case(
        tmp_path, quality, ["rep", "member"], dereplication={"min_completeness": 75, "max_contamination": 5}
    )
    run.drep(out)
    membership = {r["candidate_id"]: r for r in rows(out / "candidate_to_representative.tsv")}
    promotion_inputs(tmp_path, list(quality), rejected=["qc_rejected"])
    promoted = promote(tmp_path, out / "candidate_to_representative.tsv")
    assert list(rows(tmp_path / "all.tsv")[0])[-1] == "filter_reason"
    for name in quality:
        assert promoted[name]["filter_reason"] == membership[name]["filter_reason"], name
    assert {n: (r["status"], r["filter_reason"]) for n, r in promoted.items()} == {
        "rep": ("representative", ""),
        "member": ("redundant", ""),
        "low_completeness": ("dRep_filtered", "completeness"),
        "high_contamination": ("dRep_filtered", "contamination"),
        "both": ("dRep_filtered", "completeness;contamination"),
        "short": ("dRep_filtered", "length"),
        "qc_rejected": ("QC_rejected", ""),
    }


def test_empty_pool_promotion_table_has_the_column(tmp_path):
    promotion_inputs(tmp_path, [])
    membership = tmp_path / "membership.tsv"
    v17.write_table(
        membership, ["candidate_id", "cluster_id", "representative_id", "status", "filter_reason"], []
    )
    promote(tmp_path, membership)
    assert (tmp_path / "all.tsv").read_text().splitlines()[0].split("\t")[-1] == "filter_reason"


@pytest.mark.parametrize(
    "status,reason",
    [("dRep_filtered", ""), ("dRep_filtered", "unknown"), ("representative", "length")],
    ids=["filtered_without_reason", "unknown_reason", "reason_on_a_kept_genome"],
)
def test_a_reason_that_does_not_fit_its_status_is_refused(tmp_path, status, reason):
    promotion_inputs(tmp_path, ["rep", "x"])
    membership = tmp_path / "membership.tsv"
    x = (
        {"cluster_id": "", "representative_id": ""}
        if status == "dRep_filtered"
        else {"cluster_id": "2", "representative_id": "x"}
    )
    v17.write_table(
        membership,
        ["candidate_id", "cluster_id", "representative_id", "status", "filter_reason"],
        [
            {
                "candidate_id": "rep",
                "cluster_id": "1",
                "representative_id": "rep",
                "status": "representative",
            },
            {"candidate_id": "x", **x, "status": status, "filter_reason": reason},
        ],
    )
    with pytest.raises(ValueError, match="Invalid dRep membership for x"):
        promote(tmp_path, membership)


def test_a_membership_table_without_filter_reason_is_refused(tmp_path):
    promotion_inputs(tmp_path, ["rep"])
    membership = tmp_path / "membership.tsv"
    v17.write_table(
        membership,
        ["candidate_id", "cluster_id", "representative_id", "status"],
        [{"candidate_id": "rep", "cluster_id": "1", "representative_id": "rep", "status": "representative"}],
    )
    with pytest.raises(ValueError, match="Invalid table schema"):
        promote(tmp_path, membership)
