"""An AMG gene table is compared with result_summary's abundance sample by sample (audit V44, goal
audit-batch5 A5).

Audit case: two carriers of one KO. In the matrix the gene table was built from, c1 is detected in S1
and c2 in S2; another matrix puts both in S1. Each carrier has max_tpm 10, mean_tpm 5 and one positive
sample in both, so the summary's check (these three numbers) passed both times, while the KO's
positive-sample count went from 2 to 1 under the gene table's same policy label.

Now amg_evidence also writes each carrier's positive samples (`positive_samples`); the summary checks
them sample by sample against its abundance and refuses a mismatch. A gene table without them (an
earlier release, another workflow) is compared by the three numbers only, and every AMG table says so in
`abundance_check` (`per_sample` or `aggregate_only`).
"""

import csv
import json
import subprocess
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow/scripts"
AMG = yaml.safe_load((ROOT / "modules/amg_evidence/config.yaml").read_text())
EXACT = "exact_sequence_verified"
# TPM per carrier and sample: the matrix the gene table read, and another one with the same aggregates.
GENE_MATRIX = {"c1": {"S1": 10, "S2": 0}, "c2": {"S1": 0, "S2": 10}}
OTHER_MATRIX = {"c1": {"S1": 10, "S2": 0}, "c2": {"S1": 10, "S2": 0}}


def write(path, fields, rows):
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(fields)
        writer.writerows(rows)
    return path


def read(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def gene_table(tmp_path):
    """amg_evidence's wrapper, as rule evidence_amg calls it, on two carriers of K00001."""
    annotations = write(
        tmp_path / "annotations.tsv",
        ["", "scaffold", "gene_position", "start_position", "end_position", "amg_flags"]
        + ["auxiliary_score", "ko_id", "context_status"],
        [[f"{c}_1", c, "1", "100", "900", "M", "2", "K00001", EXACT] for c in GENE_MATRIX],
    )
    quality = write(
        tmp_path / "quality_summary.tsv",
        ["contig_id", "checkv_quality", "completeness", "contamination"],
        [[c, "High-quality", "95", "0"] for c in GENE_MATRIX],
    )
    tpm = write(
        tmp_path / "gene_tpm.tsv",
        ["vOTU", "S1", "S2"],
        [[c, v["S1"], v["S2"]] for c, v in GENE_MATRIX.items()],
    )
    out = tmp_path / "amg"
    command = [sys.executable, str(SCRIPTS / "evidence/guarded_evidence.py"), "amg"]
    command += ["--script", str(SCRIPTS / "evidence/build_joint_amg_evidence.py")]
    command += ["--annotations", str(annotations), "--checkv", str(quality), "--abundance", str(tpm)]
    command += ["--abundance-policy", "strict", "--output", str(out / "genes.tsv")]
    command += ["--votu-summary", str(out / "votu_summary.tsv"), "--qc-summary", str(out / "qc_summary.tsv")]
    command += ["--carriers", str(out / "carrier_selection.tsv"), "--status", str(out / "status.json")]
    command += ["--max-contamination", str(AMG["max_contamination"]), "--catalog=", "--checkv-regions="]
    command += ["--flags=", "--end-window", str(AMG["contig_end_window_bp"])]
    command += [
        "--mobile-window",
        str(AMG["mobile_gene_window"]),
        "--mobile-pattern",
        AMG["mobile_gene_pattern"],
    ]
    command += ["--demote-likely-bacterial", "false", "--likely-bacterial-carriers", "keep"]
    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    return out / "genes.tsv"


def summary(tmp_path, matrix, genes, mode="amg-summary"):
    """result_summary's extension entry, as the rule calls it, with the long abundance of ``matrix``."""
    folder = tmp_path / f"summary_{mode}"
    folder.mkdir(exist_ok=True)
    annotation = write(
        folder / "annotation.tsv", ["votu", "iphop_host_lineage"], [[c, "g__Vibrio"] for c in matrix]
    )
    abundance = write(
        folder / "abundance.tsv",
        ["sample_id", "sample", "votu", "count", "tpm", "rpkm", "mean_depth"],
        [[s, s, c, v, v, v, v] for c, values in matrix.items() for s, v in values.items()],
    )
    status = folder / "status.json"
    status.write_text(json.dumps({"state": "completed", "abundance": "completed"}))
    sources = write(
        folder / "sources.tsv",
        ["source", "state", "path", "origin"],
        [["iphop", "completed", "", "imported"]],
    )
    out = tmp_path / f"out_{mode}"
    script = {"amg-summary": "tiers.py", "amg-host": "hosts.py"}[mode]
    command = [sys.executable, str(ROOT / "modules/amg_summary/scripts" / script)]
    command += [
        "--annotation",
        str(annotation),
        "--abundance",
        str(abundance),
        "--summary-status",
        str(status),
    ]
    command += ["--sources", str(sources), "--amg", str(genes), "--output", str(out)]
    return subprocess.run(command, capture_output=True, text=True), out


def test_the_gene_table_names_each_carriers_positive_samples(tmp_path):
    genes = read(gene_table(tmp_path))
    # Independent expectation from GENE_MATRIX: c1 only in S1, c2 only in S2.
    assert {(g["scaffold"], g["positive_samples"], g["sample_count"]) for g in genes} == {
        ("c1", "S1", "1"),
        ("c2", "S2", "1"),
    }


def test_the_summary_on_the_same_matrix_checks_per_sample(tmp_path):
    result, out = summary(tmp_path, GENE_MATRIX, gene_table(tmp_path))
    assert result.returncode == 0, result.stderr
    (ko,) = read(out / "amg_ko_summary.tsv")
    # Independent expectation: K00001 is carried in S1 (c1) and S2 (c2).
    assert (ko["ko_id"], ko["positive_sample_count"], ko["abundance_policy"]) == ("K00001", "2", "strict")
    assert ko["abundance_check"] == "per_sample"
    assert {r["abundance_check"] for r in read(out / "amg_tier_summary.tsv")} == {"per_sample"}
    assert json.loads((out / "amg-summary_status.json").read_text())["abundance_check"] == "per_sample"


def test_another_matrix_with_the_same_aggregates_is_refused(tmp_path):
    genes = gene_table(tmp_path)
    for mode in ("amg-summary", "amg-host"):
        result, out = summary(tmp_path, OTHER_MATRIX, genes, mode)
        assert result.returncode != 0, mode
        assert "has TPM above 0 in S2, result_summary's abundance in S1" in result.stderr, result.stderr
        assert not (out / f"{mode}_status.json").exists()


def test_a_gene_table_without_positive_samples_is_checked_in_aggregate_only(tmp_path):
    path = gene_table(tmp_path)
    rows = read(path)
    columns = [c for c in rows[0] if c != "positive_samples"]
    write(path, columns, [[row[c] for c in columns] for row in rows])
    result, out = summary(tmp_path, OTHER_MATRIX, path)
    assert result.returncode == 0, result.stderr
    (ko,) = read(out / "amg_ko_summary.tsv")
    # The three numbers agree, so the check passes; the table says it could not compare samples.
    assert (ko["positive_sample_count"], ko["abundance_check"]) == ("1", "aggregate_only")
    result, out = summary(tmp_path, OTHER_MATRIX, path, "amg-host")
    assert result.returncode == 0, result.stderr
    assert {r["abundance_check"] for r in read(out / "amg_host_summary.tsv")} == {"aggregate_only"}
