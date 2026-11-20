"""Every AMG deliverable takes detection from the abundance amg_evidence reads (decision B4-D6, audit V30).

``amg_evidence.abundance`` and result_summary's TPM matrix (``imports.tpm`` or viral_abundance's
default) were bound separately. ``genes.tsv`` took detection from the first; the KO, carrier and host
tables of result_summary recomputed it from the second, and no table said which matrix it used.

Audit case: two samples, one catalog (vOTU v1 with one high-confidence AMG gene, K00001), two TPM
matrices. Matrix A (the one amg_evidence read): v1 has TPM 0 in S1 and S2. Matrix B: S1 100, S2 50.
Before, the gene table said ``detected_in_samples`` false, 0 positive samples, maximum TPM 0, and the KO
table said 2 positive samples and maximum TPM 100.

Now every AMG table names the policy of the matrix (``abundance_policy``); a configuration that binds
result_summary to another matrix stops with CFG020, and the summary refuses a gene table whose
recorded detection differs from its abundance (an imported gene table).
"""

import csv
import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow/scripts"
sys.path.insert(0, str(SCRIPTS))
from control import errors  # noqa: E402
from control.config import ConfigError, load_context  # noqa: E402

AMG = yaml.safe_load((ROOT / "modules/amg_evidence/config.yaml").read_text())
MATRIX_A = {"S1": 0, "S2": 0}
MATRIX_B = {"S1": 100, "S2": 50}
EXACT = "exact_sequence_verified"


def write(path, fields, rows):
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(fields)
        writer.writerows(rows)
    return path


def read(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def evidence(tmp_path, matrix, policy):
    """amg_evidence's wrapper, as rule evidence_amg calls it, on a one-vOTU catalog."""
    annotations = write(
        tmp_path / "annotations.tsv",
        ["", "scaffold", "gene_position", "start_position", "end_position", "amg_flags"]
        + ["auxiliary_score", "ko_id", "context_status"],
        [["g1", "v1", "1", "100", "900", "M", "2", "K00001", EXACT]],
    )
    quality = write(
        tmp_path / "quality_summary.tsv",
        ["contig_id", "checkv_quality", "completeness", "contamination"],
        [["v1", "High-quality", "95", "0"]],
    )
    tpm = write(tmp_path / "evidence_tpm.tsv", ["vOTU", "S1", "S2"], [["v1", matrix["S1"], matrix["S2"]]])
    out = tmp_path / "amg"
    command = [
        sys.executable,
        str(SCRIPTS / "evidence/guarded_evidence.py"),
        "amg",
        "--script",
        str(SCRIPTS / "evidence/build_joint_amg_evidence.py"),
        "--annotations",
        str(annotations),
        "--checkv",
        str(quality),
        "--abundance",
        str(tpm),
        "--abundance-policy",
        policy,
        "--output",
        str(out / "genes.tsv"),
        "--votu-summary",
        str(out / "votu_summary.tsv"),
        "--qc-summary",
        str(out / "qc_summary.tsv"),
        "--carriers",
        str(out / "carrier_selection.tsv"),
        "--status",
        str(out / "status.json"),
        "--max-contamination",
        str(AMG["max_contamination"]),
        "--catalog=",
        "--checkv-regions=",
        "--flags=",
        "--end-window",
        str(AMG["contig_end_window_bp"]),
        "--mobile-window",
        str(AMG["mobile_gene_window"]),
        "--mobile-pattern",
        AMG["mobile_gene_pattern"],
        "--demote-likely-bacterial",
        "false",
        "--likely-bacterial-carriers",
        "keep",
    ]
    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    return out, annotations


def summary_inputs(tmp_path, matrix):
    """result_summary's annotation, long abundance (from ``matrix``), status and sources."""
    folder = tmp_path / "summary"
    folder.mkdir(exist_ok=True)
    annotation = write(folder / "annotation.tsv", ["votu", "iphop_host_lineage"], [["v1", "g__Vibrio"]])
    abundance = write(
        folder / "abundance.tsv",
        ["sample_id", "sample", "votu", "count", "tpm", "rpkm", "mean_depth"],
        [[sample, sample, "v1", value, value, value, value] for sample, value in matrix.items()],
    )
    status = folder / "status.json"
    status.write_text(json.dumps({"state": "succeeded", "abundance": "provided"}))
    sources = write(folder / "sources.tsv", ["source", "state", "path"], [["iphop", "provided", ""]])
    return annotation, abundance, status, sources


def extension(tmp_path, mode, genes, inputs, dramv=None):
    annotation, abundance, status, sources = inputs
    out = tmp_path / ("out_" + mode)
    script = {"amg-context": "context.py", "amg-host": "hosts.py", "amg-summary": "tiers.py"}[mode]
    command = [
        sys.executable,
        str(ROOT / "modules/amg_summary/scripts" / script),
        "--annotation",
        str(annotation),
        "--abundance",
        str(abundance),
        "--summary-status",
        str(status),
        "--sources",
        str(sources),
        "--amg",
        str(genes),
        "--output",
        str(out),
    ]
    if dramv:
        command += ["--dramv", str(dramv)]
    return subprocess.run(command, capture_output=True, text=True), out


def test_gene_ko_carrier_and_host_tables_report_one_matrix_and_name_its_policy(tmp_path):
    amg, dramv = evidence(tmp_path, MATRIX_A, "primary")
    gene = read(amg / "genes.tsv")[0]
    assert (gene["evidence_tier"], gene["detected_in_samples"], gene["sample_count"], gene["max_tpm"]) == (
        "high_confidence",
        "false",
        "0",
        "0",
    )
    assert gene["abundance_policy"] == "primary"
    assert read(amg / "votu_summary.tsv")[0]["abundance_policy"] == "primary"
    status = json.loads((amg / "status.json").read_text())
    assert status["abundance_policy"] == "primary" and status["abundance"].endswith("evidence_tpm.tsv")

    inputs = summary_inputs(tmp_path, MATRIX_A)
    result, out = extension(tmp_path, "amg-summary", amg / "genes.tsv", inputs)
    assert result.returncode == 0, result.stderr
    ko = read(out / "amg_ko_summary.tsv")[0]
    got = (
        ko["evidence_tier"],
        ko["positive_sample_count"],
        ko["max_tpm_across_samples"],
        ko["abundance_policy"],
    )
    assert got == ("high_confidence", "0", "0", "primary")  # before (matrix B): 2 samples, TPM 100
    carrier = read(out / "amg_tier_summary.tsv")[0]
    assert (carrier["positive_sample_count"], carrier["max_tpm_across_samples"]) == ("0", "0")
    assert carrier["abundance_policy"] == "primary"
    assert json.loads((out / "amg-summary_status.json").read_text())["abundance_policy"] == "primary"

    result, out = extension(tmp_path, "amg-host", amg / "genes.tsv", inputs)
    assert result.returncode == 0, result.stderr
    host = read(out / "amg_host_summary.tsv")[0]
    got = (host["detected_in_samples"], host["positive_sample_count"], host["max_tpm_across_samples"])
    assert got == ("false", "0", "0") and host["abundance_policy"] == "primary"

    result, out = extension(tmp_path, "amg-context", amg / "genes.tsv", inputs, dramv)
    assert result.returncode == 0, result.stderr
    rows = read(out / "amg_carrier_abundance.tsv")
    assert {(row["sample_id"], row["tpm"], row["abundance_policy"]) for row in rows} == {
        ("S1", "0", "primary"),
        ("S2", "0", "primary"),
    }


def amg_genes_from_matrix_a(tmp_path):
    """genes.tsv as amg_evidence writes it from matrix A (columns of every release since batch 2)."""
    return write(
        tmp_path / "genes.tsv",
        ["scaffold", "gene_position", "start_position", "end_position", "amg_flags", "evidence_tier"]
        + ["review_reason", "ko_id", "max_tpm", "mean_tpm", "sample_count", "detected_in_samples"]
        + ["counted_as_amg_gene"],
        [["v1", "1", "100", "900", "M", "high_confidence", "", "K00001", "0", "0", "0", "false", "true"]],
    )


@pytest.mark.parametrize("mode", ["amg-summary", "amg-host", "amg-context"])
def test_summary_bound_to_another_matrix_stops_instead_of_recomputing_detection(tmp_path, mode):
    genes = amg_genes_from_matrix_a(tmp_path)
    dramv = write(
        tmp_path / "dramv.tsv",
        ["scaffold", "gene_position", "start_position", "end_position", "amg_flags"],
        [["v1", "1", "100", "900", "M"]],
    )
    result, out = extension(tmp_path, mode, genes, summary_inputs(tmp_path, MATRIX_B), dramv)
    # Before: the KO table took 2 positive samples and TPM 100 from matrix B, next to a gene table
    # saying 0 and 0.
    assert result.returncode != 0, "summary accepted a second abundance matrix"
    assert "disagree for v1" in result.stderr and "CFG020" in result.stderr
    assert not (out / (mode + "_status.json")).exists()
    # The same gene table with result_summary on matrix A is accepted.
    result, _ = extension(tmp_path, mode, genes, summary_inputs(tmp_path, MATRIX_A), dramv)
    assert result.returncode == 0, result.stderr


def config(tmp_path, summary_tpm, amg_tpm="a_tpm.tsv", viral_abundance=False):
    """amg_evidence plus result_summary's AMG tables; matrices named or from viral_abundance."""
    files = {
        "catalog.fna": ">v1\nACGT\n",
        "dram.tsv": "\tscaffold\tstart_position\tend_position\tamg_flags\tauxiliary_score\tcontext_status\n"
        "g1\tv1\t1\t3\tM\t2\texact_sequence_verified\n",
        "quality.tsv": "contig_id\tcheckv_quality\tcontamination\nv1\tHigh-quality\t0\n",
        "reads_1.fq": "@r\nACGT\n+\nIIII\n",
        "reads_2.fq": "@r\nACGT\n+\nIIII\n",
        "samples.tsv": "sample\tread1\tread2\nS1\treads_1.fq\treads_2.fq\nS2\treads_1.fq\treads_2.fq\n",
    }
    for side in ("a", "b"):
        for metric in ("counts", "tpm", "rpkm", "mean_depth"):
            files[f"{side}_{metric}.tsv"] = "vOTU\tS1\tS2\nv1\t0\t0\n"
    for name, data in files.items():
        (tmp_path / name).write_text(data)
    (tmp_path / "databases.yaml").write_text(yaml.safe_dump({}))
    amg = {"annotations": "dram.tsv", "quality_summary": "quality.tsv", "abundance": amg_tpm}
    summary = {"extensions": {"amg_summary": True}}
    if summary_tpm:
        prefix = summary_tpm.split("_")[0]
        summary["imports"] = {m: f"{prefix}_{m}.tsv" for m in ("counts", "tpm", "rpkm", "mean_depth")}
    modules = {
        "amg_evidence": {"enabled": True, "parameters": amg},
        "result_summary": {"enabled": True, "parameters": summary},
        "host_prediction": {"enabled": False},
    }
    if viral_abundance:
        modules["viral_abundance"] = {"enabled": True}
    cfg = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "run": {"directory": "runs/a"},
        "databases": "databases.yaml",
        "inputs": {"viral_catalog": "catalog.fna"},
        "modules": modules,
    }
    path = tmp_path / "config.yaml"
    path.write_text(yaml.safe_dump(cfg))
    return path


def test_control_names_the_policy_and_refuses_a_second_matrix(tmp_path):
    ctx = load_context(config(tmp_path, "b_tpm.tsv"), ROOT)
    matrix, policy = ctx.amg_abundance()
    assert Path(matrix).name == "a_tpm.tsv" and policy == "explicit"
    with pytest.raises(ConfigError, match="must come from one matrix") as caught:
        ctx.amg_summary_abundance(ctx.data_path("b_tpm.tsv"))
    assert caught.value.code == "CFG020"
    assert ctx.amg_summary_abundance(ctx.data_path("a_tpm.tsv")) == "explicit"
    assert ctx.amg_summary_abundance(None) == "explicit"  # no summary abundance: nothing to disagree with

    (tmp_path / "default").mkdir()
    ctx = load_context(config(tmp_path / "default", None, amg_tpm=None, viral_abundance=True), ROOT)
    matrix, policy = ctx.amg_abundance()
    assert policy == ctx.viral_abundance_default() and matrix == ctx.viral_abundance("tpm")
    assert ctx.amg_summary_abundance(ctx.viral_abundance("tpm")) == policy


def test_cfg019_names_the_fix():
    info = errors.REGISTRY["CFG020"]
    assert "amg_evidence.abundance" in info.next_step and "default_policy" in info.next_step
    assert "## CFG020" in (ROOT / "docs/usage/errors.md").read_text()


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake is not installed")
def test_check_stops_a_summary_bound_to_another_matrix(tmp_path):
    def check(path):
        return subprocess.run(
            [sys.executable, str(ROOT / "scripts/pipeline.py"), "check", "--config", str(path)],
            capture_output=True,
            text=True,
        )

    result = check(config(tmp_path, "b_tpm.tsv"))
    assert result.returncode == 2, result.stdout + result.stderr
    assert "ERROR [CFG020]" in result.stderr and "must come from one matrix" in result.stderr
    (tmp_path / "same").mkdir()
    result = check(config(tmp_path / "same", "a_tpm.tsv"))
    assert result.returncode == 0, result.stdout + result.stderr


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake is not installed")
def test_rule_passes_the_policy_amg_evidence_reads(tmp_path):
    def dry_run(path):
        return subprocess.run(
            [
                shutil.which("snakemake"),
                "-s",
                str(ROOT / "workflow/Snakefile"),
                "--configfile",
                str(path),
                "--directory",
                str(path.parent / "runs/a"),
                "--runtime-source-cache-path",
                str(path.parent / "cache"),
                "--cores",
                "1",
                "--rerun-triggers",
                "mtime",
                "--dry-run",
                "--printshellcmds",
            ],
            capture_output=True,
            text=True,
        )

    result = dry_run(config(tmp_path, "a_tpm.tsv"))
    assert result.returncode == 0, result.stdout + result.stderr
    assert "--abundance-policy explicit" in result.stdout
    (tmp_path / "default").mkdir()
    result = dry_run(config(tmp_path / "default", None, amg_tpm=None, viral_abundance=True))
    assert result.returncode == 0, result.stdout + result.stderr
    policy = yaml.safe_load((ROOT / "modules/viral_abundance/config.yaml").read_text())["default_policy"]
    assert f"--abundance-policy {policy}" in result.stdout
