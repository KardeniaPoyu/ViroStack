"""Host consensus: tools, records and native genus names apart (audit V14).

``source_count`` counted candidate records, so one tool's host written two ways (IMG/VR's
``imgvr_host`` and ``imgvr_host_taxonomy``) counted twice and looked like two agreeing sources. It
now counts tools; ``candidate_count`` counts records. Genera are compared after the GTDB suffix and
``Candidatus`` are dropped, so two different GTDB genera (``Pseudomonas_E``, ``Pseudomonas``) agree;
the tables now give the native names and say when agreement needed that step.
"""

import csv
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow/scripts"
sys.path.insert(0, str(SCRIPTS))
from summary import source_branches as branch  # noqa: E402

GTDB = "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Pseudomonadales;f__Pseudomonadaceae"
ANNOTATION = [
    # Two different GTDB genera that collapse after the suffix is dropped.
    {
        "votu": "gtdb",
        "iphop_host_lineage": f"{GTDB};g__Pseudomonas_E",
        "imgvr_host": f"{GTDB};g__Pseudomonas",
    },
    # One tool (IMG/VR) naming the same genus in two representations.
    {
        "votu": "twice",
        "imgvr_host": "d__Bacteria;p__Proteobacteria;g__Escherichia;s__",
        "imgvr_host_taxonomy": "g__Escherichia",
    },
    # No prediction from any tool.
    {"votu": "none", "phabox_host": "-", "imgvr_host": ";;;;;;"},
    # Identical names from two tools, Candidatus in one.
    {"votu": "same", "iphop_host_lineage": f"{GTDB};g__Azotobacter", "phabox_host": "genus:Azotobacter"},
    {"votu": "cand", "phabox_host": "species:Candidatus Pelagibacter ubique"},
]


def read(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def tables(tmp_path):
    branch.write_evidence_tables(ANNOTATION, [], tmp_path)
    consensus = {row["votu"]: row for row in read(tmp_path / "host_consensus.tsv")}
    evidence = read(tmp_path / "host_evidence.tsv")
    return consensus, evidence


def test_different_gtdb_genera_agree_only_after_normalisation_and_say_so(tmp_path):
    consensus, evidence = tables(tmp_path)
    row = consensus["gtdb"]
    assert (row["consensus_status"], row["candidate_host_consensus"]) == ("supported", "Pseudomonas")
    assert row["native_genera"] == "imgvr:Pseudomonas;iphop:Pseudomonas_E"
    assert row["native_genus_agreement"] == "after_normalisation"
    iphop = next(r for r in evidence if r["votu"] == "gtdb" and r["source"] == "iphop")
    assert (iphop["native_genus"], iphop["candidate_genus"]) == ("Pseudomonas_E", "Pseudomonas")
    assert iphop["genus_normalisation"] == "gtdb_suffix_removed"
    assert consensus["same"]["native_genus_agreement"] == "identical"
    cand = next(r for r in evidence if r["votu"] == "cand")
    assert (cand["native_genus"], cand["genus_normalisation"]) == (
        "Candidatus Pelagibacter",
        "candidatus_removed",
    )


def test_one_source_in_two_representations_is_one_source_and_two_candidates(tmp_path):
    consensus, _ = tables(tmp_path)
    row = consensus["twice"]
    # Before: source_count 2, read as two agreeing sources.
    assert (row["source_count"], row["candidate_count"]) == ("1", "2")
    assert row["native_genera"] == "imgvr:Escherichia"
    assert (consensus["gtdb"]["source_count"], consensus["gtdb"]["candidate_count"]) == ("2", "2")


def test_no_prediction_has_no_source_no_candidate_and_no_name(tmp_path):
    consensus, evidence = tables(tmp_path)
    row = consensus["none"]
    assert row["consensus_status"] == "insufficient_evidence"
    assert (row["source_count"], row["candidate_count"], row["native_genera"]) == ("0", "0", "")
    assert row["native_genus_agreement"] == ""
    assert not [r for r in evidence if r["votu"] == "none"]


def test_support_scope_counts_tools(tmp_path):
    annotation = tmp_path / "annotation.tsv"
    fields = ["votu", "iphop_host_lineage", "phabox_host", "imgvr_host", "imgvr_host_taxonomy"]
    with annotation.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", restval="")
        writer.writeheader()
        writer.writerows(ANNOTATION)
    abundance = tmp_path / "abundance.tsv"
    abundance.write_text("sample_id\tvotu\ttpm\n" + "".join(f"S1\t{r['votu']}\t1\n" for r in ANNOTATION))
    status = tmp_path / "status.json"
    status.write_text(json.dumps({"state": "succeeded", "abundance": "provided"}))
    sources = tmp_path / "sources.tsv"
    sources.write_text("source\tstate\nimgvr\tsucceeded\niphop\tsucceeded\nphabox\tsucceeded\n")
    out = tmp_path / "out"
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "summary/extensions.py"),
            "--mode",
            "host",
            "--annotation",
            str(annotation),
            "--abundance",
            str(abundance),
            "--summary-status",
            str(status),
            "--sources",
            str(sources),
            "--output",
            str(out),
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    scope = {row["votu"]: row["support_scope"] for row in read(out / "host_consensus.tsv")}
    # Before: "twice" was "multiple_candidates", from one tool.
    assert scope == {
        "gtdb": "multiple_sources",
        "twice": "single_source",
        "none": "no_candidate",
        "same": "multiple_sources",
        "cand": "single_source",
    }
