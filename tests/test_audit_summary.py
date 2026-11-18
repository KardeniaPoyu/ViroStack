"""Second-pass audit of the result summary: placeholders and ranks that were counted as data."""

import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts/summary"))

import source_branches as branch  # noqa: E402


def read(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_host_named_above_genus_is_not_compared_as_a_genus(tmp_path):
    lineage = "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae"
    assert branch.host_genus("family:Enterobacteriaceae") == ""
    assert branch.host_genus(lineage) == ""
    assert branch.host_genus("genus:Escherichia") == "Escherichia"
    assert branch.host_genus("Escherichia") == "Escherichia"
    annotation = [
        {
            "votu": "v1",
            "iphop_host_lineage": lineage + ";g__Escherichia",
            "phabox_host": "family:Enterobacteriaceae",
        }
    ]
    branch.write_evidence_tables(annotation, [], tmp_path)
    consensus = read(tmp_path / "host_consensus.tsv")[0]
    assert consensus["consensus_status"] == "supported"
    assert consensus["candidate_host_consensus"] == "Escherichia"
    assert consensus["source_count"] == "1"
    evidence = {row["source"]: row for row in read(tmp_path / "host_evidence.tsv")}
    assert evidence["phabox2"]["candidate_host"] == "family:Enterobacteriaceae"
    assert evidence["phabox2"]["counted_in_consensus"] == "false"


def test_lifestyle_placeholder_is_unresolved_not_a_lifestyle(tmp_path):
    annotation = [
        {"votu": "v1", "phabox_lifestyle": "temperate"},
        {"votu": "v2", "phabox_lifestyle": "-"},
        {"votu": "v3", "phabox_lifestyle": "NA"},
        {"votu": "v4", "phabox_lifestyle": ""},
    ]
    abundance = [{"sample_id": "S1", "votu": votu, "tpm": "10"} for votu in ("v1", "v2", "v3", "v4")]
    branch.summarize_lifestyle(annotation, abundance, tmp_path)
    summary = {row["lifestyle"]: row for row in read(tmp_path / "lifestyle_summary.tsv")}
    assert set(summary) == {"temperate", "Unresolved"}
    assert summary["Unresolved"]["votu_count"] == "3"
    assert summary["Unresolved"]["sum_tpm_across_samples"] == "30"
    assert summary["Unresolved"]["evidence"] == "unresolved"
    branch.write_evidence_tables(annotation, abundance, tmp_path)
    sankey = {row["votu"]: row["lifestyle"] for row in read(tmp_path / "host_sankey.tsv")}
    assert sankey == {"v1": "temperate", "v2": "Unresolved", "v3": "Unresolved", "v4": "Unresolved"}
    rules = {row["votu"]: row["consensus_rule"] for row in read(tmp_path / "lifestyle_consensus.tsv")}
    assert rules["v1"] == "single_source_phabox2"
    assert rules["v2"] == rules["v3"] == rules["v4"] == "no_supported_source"


def test_ko_positive_samples_are_the_union_over_carriers(tmp_path):
    amg = [
        {"scaffold": "vA", "evidence_tier": "review", "ko_id": "K00001", "amg_flags": "M"},
        {"scaffold": "vB", "evidence_tier": "review", "ko_id": "K00001", "amg_flags": "M"},
    ]
    abundance = [
        {"sample_id": "S1", "votu": "vA", "tpm": "5"},
        {"sample_id": "S2", "votu": "vA", "tpm": "0"},
        {"sample_id": "S1", "votu": "vB", "tpm": "0"},
        {"sample_id": "S2", "votu": "vB", "tpm": "7"},
    ]
    branch.summarize_amg(amg, abundance, [{"votu": "vA"}, {"votu": "vB"}], tmp_path)
    row = read(tmp_path / "amg_ko_summary.tsv")[0]
    assert row["ko_id"] == "K00001" and row["scaffold_count"] == "2"
    assert row["positive_sample_count"] == "2"
