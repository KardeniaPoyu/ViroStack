"""`pipeline.py audit`: read-only checks over a finished run's product tables."""

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control import audit  # noqa: E402


def make_run(tmp_path, assay="metagenome", samples=("S1", "S2"), abundance=None):
    run = tmp_path / "run"
    attempt = run / "provenance/attempts/a1"
    attempt.mkdir(parents=True)
    identity = {"assay": assay, "samples": {name: {} for name in samples}}
    (run / "provenance/run.json").write_text(json.dumps({"scientific_identity": identity}))
    (attempt / "record.json").write_text(
        json.dumps({"attempt": "a1", "state": "succeeded", "started": "2026-01-01T00:00:00Z"})
    )
    # Default: a run configured with breadth_filtered, whose consumers read the unprefixed matrices.
    parameters = abundance or {"default_policy": "breadth_filtered", "coverm_policies": []}
    modules = {"viral_abundance": {"enabled": True, "parameters": parameters}}
    (attempt / "effective-config.json").write_text(json.dumps({"modules": modules}))
    return run


def write(run, relative, text):
    path = run / relative
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def by_id(findings):
    return {item.id: item for item in findings}


def test_missing_products_are_not_assessed_never_ok(tmp_path):
    found = by_id(audit.audit(make_run(tmp_path), ROOT))
    for name in ("non_viral_votus", "prophage_reads", "read_proportion", "unclassified_fraction"):
        assert found[name].state == "not_assessed", name
    assert found["replicate_count"].state == "flag"  # two samples


def test_flagged_votus_and_their_abundance_share(tmp_path):
    run = make_run(tmp_path)
    write(
        run,
        "results/contamination_flags/votu_flags.tsv",
        "votu\tgenomad_chromosome_score\tribosomal_protein_genes\tlikely_bacterial\tplasmid_like\treason\n"
        "v1\t0.9\t2\ttrue\tfalse\tx\nv2\t0.1\t0\tfalse\tfalse\t\nv3\t\t\tunresolved\tfalse\t\n",
    )
    write(run, "results/viral_abundance/votu_tpm.tsv", "vOTU\tS1\tS2\nv1\t250000\t0\nv2\t750000\t1000000\n")
    finding = by_id(audit.audit(run, ROOT))["non_viral_votus"]
    assert finding.state == "flag"
    assert finding.evidence["likely_bacterial"] == 1 and finding.evidence["unresolved"] == 1
    assert finding.evidence["tpm_share_of_flagged_by_sample"] == {"S1": 0.25, "S2": 0.0}
    assert "with and without" in finding.wording


def test_unflagged_catalog_is_ok(tmp_path):
    run = make_run(tmp_path)
    write(
        run,
        "results/contamination_flags/votu_flags.tsv",
        "votu\tgenomad_chromosome_score\tribosomal_protein_genes\tlikely_bacterial\tplasmid_like\treason\n"
        "v1\t0.1\t0\tfalse\tfalse\t\n",
    )
    assert by_id(audit.audit(run, ROOT))["non_viral_votus"].state == "ok"


def test_proviruses_from_catalog_quality_in_total_dna_data(tmp_path):
    run = make_run(tmp_path)
    write(run, "results/catalog_quality/quality_summary.tsv", "contig_id\tprovirus\nv1\tYes\nv2\tNo\n")
    finding = by_id(audit.audit(run, ROOT))["prophage_reads"]
    assert finding.state == "flag" and finding.evidence["provirus_votus"] == 1
    assert (
        by_id(audit.audit(make_run(tmp_path / "virome", assay="virome"), ROOT))["prophage_reads"].state
        == "ok"
    )


def test_proviruses_traced_through_catalog_members(tmp_path):
    run = make_run(tmp_path)
    write(run, "results/viral_catalog/membership.tsv", "representative_id\tmember_id\nj1\tj1\nj2\tj2\n")
    write(
        run, "results/viral_catalog/members.tsv", "joint_id\tsample_id\toriginal_id\nj1\tS1\tc1\nj2\tS2\tc9\n"
    )
    write(run, "results/viral_quality/S1/quality_summary.tsv", "contig_id\tprovirus\nc1\tYes\n")
    finding = by_id(audit.audit(run, ROOT))["prophage_reads"]
    assert finding.evidence["votus_assessed"] == 1 and finding.evidence["provirus_votus"] == 1


def test_read_proportion_uses_reads_after_qc(tmp_path):
    run = make_run(tmp_path)
    write(
        run,
        "results/viral_abundance/sample_mapping_summary.tsv",
        "sample_id\traw_mapped_reads_to_catalog\tretained_mapped_reads\traw_detected_votu\tretained_votu\t"
        "min_reference_coverage_percent\nS1\t50\t40\t2\t1\t90\n",
    )
    write(
        run, "results/qc/S1/fastp.json", json.dumps({"summary": {"after_filtering": {"total_reads": 1000}}})
    )
    finding = by_id(audit.audit(run, ROOT))["read_proportion"]
    assert finding.state == "caveat"
    assert finding.evidence["mapped_read_proportion_by_sample"] == {"S1": 0.05}


def test_unclassified_share_flags_at_half(tmp_path):
    run = make_run(tmp_path)
    write(
        run,
        "results/result_summary/annotation.tsv",
        "votu\tgenomad_lineage\tgenomad_state\nv1\t\tcompleted\nv2\tUnclassified\tcompleted\nv3\tCaudoviricetes\tcompleted\n",
    )
    finding = by_id(audit.audit(run, ROOT))["unclassified_fraction"]
    assert finding.state == "flag" and finding.evidence["unclassified"] == 2


def test_written_report_and_claims_exist(tmp_path):
    run = make_run(tmp_path, samples=("S1", "S2", "S3"))
    written = audit.write_audit(run, tmp_path / "out", ROOT)
    data = json.loads(written[0].read_text())
    assert {item["id"] for item in data["findings"]} == {check.__name__ for check in audit.CHECKS}
    assert by_id(audit.audit(run, ROOT))["replicate_count"].state == "caveat"
    assert all(set(item["claims"]) <= audit.claim_ids(ROOT) for item in data["findings"])
    assert not (run / "results").exists()  # nothing written into the run
