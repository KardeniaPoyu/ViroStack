"""sample_summary: hand-computed fixtures for each table and native Snakemake selection tests."""

import importlib.util
import json
import shutil
import subprocess
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "workflow/scripts/sample_summary/build.py"
SPEC = importlib.util.spec_from_file_location("sample_summary_build", SCRIPT)
build = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(build)


def write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def fasta(path, lengths):
    return write(path, "".join(f">c{i}\n{'A' * n}\n" for i, n in enumerate(lengths)))


def status(path, state, **details):
    return write(path, json.dumps({"output_schema_version": 1, "state": state, **details}))


def fastp(path, before, after, q20=0.9, q30=0.8, gc=0.4):
    summary = {
        "before_filtering": {"total_reads": before},
        "after_filtering": {"total_reads": after, "q20_rate": q20, "q30_rate": q30, "gc_content": gc},
    }
    return write(path, json.dumps({"summary": summary}))


def table(path):
    lines = Path(path).read_text().splitlines()
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"))) for line in lines[1:]]


def run_build(tmp, *extra, samples=("s1",), tables=(), skipped=None):
    skipped = skipped if skipped is not None else {t: "disabled" for t in build.TABLES if t not in tables}
    out = tmp / "results/sample_summary"
    argv = [
        "--samples",
        json.dumps(list(samples)),
        "--results",
        str(tmp / "results"),
        "--output",
        str(out),
        "--tables",
        *tables,
        "--skipped",
        json.dumps(skipped),
        *extra,
    ]
    build.main(argv)
    return out


def test_n50_hand_computed_and_empty_assembly(tmp_path):
    fasta(tmp_path / "a.fna", [10, 8, 5, 3, 2])
    (tmp_path / "e.fna").write_text("")
    status(tmp_path / "results/assembly/s1/status.json", "succeeded")
    status(tmp_path / "results/assembly/s2/status.json", "succeeded")
    contigs = json.dumps({"s1": str(tmp_path / "a.fna"), "s2": str(tmp_path / "e.fna")})
    out = run_build(
        tmp_path,
        "--contigs",
        contigs,
        "--assembly-origin",
        "produced",
        samples=("s1", "s2"),
        tables=("assembly",),
    )
    first, second = table(out / "assembly.tsv")
    stats = (first["contigs"], first["total_bases"], first["n50"], first["max_length"])
    assert stats == ("5", "28", "8", "10")
    assert (first["origin"], first["state"]) == ("produced", "completed")
    empty = (second["contigs"], second["total_bases"], second["n50"], second["max_length"])
    assert empty == ("0", "0", "NA", "NA")
    assert second["state"] == "empty_candidates"
    recorded = json.loads((out / "status.json").read_text())["tables"]
    assert recorded["assembly"] == "completed" and recorded["qc"] == "disabled"
    assert not (out / "qc.tsv").exists()


def test_qc_retention_and_zero_reads_are_na(tmp_path):
    fastp(tmp_path / "results/qc/s1/fastp.json", 1000, 900, 0.95, 0.9, 0.42)
    fastp(tmp_path / "results/qc/s2/fastp.json", 0, 0)
    status(tmp_path / "results/qc/s1/status.json", "succeeded")
    status(tmp_path / "results/qc/s2/status.json", "succeeded")
    out = run_build(tmp_path, samples=("s1", "s2"), tables=("qc",))
    first, second = table(out / "qc.tsv")
    assert float(first["retention_percent"]) == pytest.approx(90.0)
    assert float(first["q20_percent"]) == pytest.approx(95.0)
    assert float(first["gc_percent"]) == pytest.approx(42.0)
    assert (second["reads_before"], second["reads_after"]) == ("0", "0")
    assert {second[k] for k in ("retention_percent", "q20_percent", "q30_percent", "gc_percent")} == {"NA"}


def test_qc_missing_input_is_an_error(tmp_path):
    status(tmp_path / "results/qc/s1/status.json", "succeeded")
    with pytest.raises(FileNotFoundError):
        run_build(tmp_path, tables=("qc",))


def test_candidate_support_long_table_and_empty_sample(tmp_path):
    rows = ["candidate_id\tsource_tools", "a\tA", "b\tA,B", "c\tB"]
    write(tmp_path / "results/viral_detection/s1/sources.tsv", "\n".join(rows) + "\n")
    status(tmp_path / "results/viral_detection/s1/status.json", "succeeded", tools=["A", "B"])
    write(tmp_path / "results/viral_detection/s2/sources.tsv", "candidate_id\tsource_tools\n")
    status(tmp_path / "results/viral_detection/s2/status.json", "no_candidates", tools=["A", "B"])
    out = run_build(tmp_path, samples=("s1", "s2"), tables=("candidate_support",))
    found = {
        (r["sample"], r["support"]): (r["candidates"], r["state"])
        for r in table(out / "candidate_support.tsv")
    }
    first = {k: v[0] for k, v in found.items() if k[0] == "s1"}
    assert first == {("s1", "any"): "3", ("s1", "multi_tool"): "1", ("s1", "A"): "2", ("s1", "B"): "2"}
    assert found[("s2", "any")] == ("0", "empty_candidates")
    assert found[("s2", "B")] == ("0", "empty_candidates")


def test_viral_quality_zero_fill_and_blank_label(tmp_path):
    # decisions.tsv writes CheckV's classes in lower case; the table keeps CheckV's spelling
    body = "contig_id\tcheckv_quality\nx\tcomplete\ny\tcomplete\nz\t\nw\tlow-quality\n"
    write(tmp_path / "results/viral_quality/s1/decisions.tsv", body)
    status(tmp_path / "results/viral_quality/s1/status.json", "succeeded")
    write(tmp_path / "results/viral_quality/s2/decisions.tsv", "contig_id\tcheckv_quality\n")
    status(tmp_path / "results/viral_quality/s2/status.json", "no_candidates")
    out = run_build(tmp_path, samples=("s1", "s2"), tables=("viral_quality",))
    found = {
        (r["sample"], r["checkv_quality"]): (r["count"], r["state"]) for r in table(out / "viral_quality.tsv")
    }
    assert found[("s1", "Complete")] == ("2", "completed")
    assert found[("s1", "Unresolved")][0] == "1"
    assert found[("s1", "High-quality")][0] == "0"
    assert {found[("s2", c)] for c in build.CHECKV_CATEGORIES} == {("0", "empty_candidates")}


def test_viral_quality_counts_final_candidates_not_parents(tmp_path):
    """B4-D16 item 6: a CheckV parent split into two regions counts as two candidates, each in the
    class its own decision read; the parent's row in quality_summary.tsv is not counted."""
    parents = "contig_id\tcheckv_quality\tprovirus\np\tMedium-quality\tYes\nv\tComplete\tNo\n"
    write(tmp_path / "results/viral_quality/s1/quality_summary.tsv", parents)
    decisions = "contig_id\tparent_contig_id\tcheckv_quality\np_1\tp\thigh-quality\np_2\tp\tlow-quality\nv\tv\tcomplete\n"
    write(tmp_path / "results/viral_quality/s1/decisions.tsv", decisions)
    status(tmp_path / "results/viral_quality/s1/status.json", "succeeded")
    out = run_build(tmp_path, tables=("viral_quality",))
    counts = {r["checkv_quality"]: r["count"] for r in table(out / "viral_quality.tsv")}
    assert (counts["High-quality"], counts["Low-quality"], counts["Complete"]) == ("1", "1", "1")
    assert counts["Medium-quality"] == "0"
    assert sum(int(value) for value in counts.values()) == 3


def test_catalog_statistics_use_true_median(tmp_path):
    fasta(tmp_path / "results/viral_catalog/representatives.fna", [10, 20, 30, 40])
    write(tmp_path / "results/viral_catalog/clusters.tsv", "c0\tc0,m1,m2\nc1\tc1\nc2\tc2\nc3\tc3,m3\n")
    status(tmp_path / "results/viral_catalog/status.json", "succeeded")
    out = run_build(
        tmp_path,
        "--catalog",
        str(tmp_path / "results/viral_catalog/representatives.fna"),
        tables=("catalog",),
    )
    (row,) = table(out / "catalog.tsv")
    sizes = (row["votus"], row["total_bases"], row["min_length"], row["max_length"])
    assert sizes == ("4", "100", "10", "40")
    assert row["median_length"] == "25"
    assert (row["clustered_members"], row["singleton_votus"], row["state"]) == ("7", "2", "completed")


def test_empty_catalog_has_na_lengths_and_real_zero_counts(tmp_path):
    write(tmp_path / "results/viral_catalog/representatives.fna", "")
    write(tmp_path / "results/viral_catalog/clusters.tsv", "")
    status(tmp_path / "results/viral_catalog/status.json", "no_candidates")
    out = run_build(
        tmp_path,
        "--catalog",
        str(tmp_path / "results/viral_catalog/representatives.fna"),
        tables=("catalog",),
    )
    (row,) = table(out / "catalog.tsv")
    assert (row["votus"], row["clustered_members"], row["singleton_votus"]) == ("0", "0", "0")
    assert {row["min_length"], row["median_length"], row["max_length"]} == {"NA"}
    assert row["state"] == "empty_candidates"


def test_catalog_cluster_mismatch_is_an_error(tmp_path):
    fasta(tmp_path / "results/viral_catalog/representatives.fna", [10, 20])
    write(tmp_path / "results/viral_catalog/clusters.tsv", "c0\tc0\n")
    status(tmp_path / "results/viral_catalog/status.json", "succeeded")
    with pytest.raises(ValueError, match="clusters"):
        run_build(
            tmp_path,
            "--catalog",
            str(tmp_path / "results/viral_catalog/representatives.fna"),
            tables=("catalog",),
        )


def test_tables_and_skipped_must_partition(tmp_path):
    with pytest.raises(ValueError, match="partition"):
        run_build(tmp_path, tables=("qc",), skipped={"catalog": "disabled"})


SNAKEMAKE = shutil.which("snakemake")


def run_dag(tmp_path, modules, *, samples="sample\tread1\tread2\tcontigs\ns1\tr1.fq\tr2.fq\t\n", name="p"):
    root = tmp_path / name
    root.mkdir()
    (root / "samples.tsv").write_text(samples)
    for fixture in ("r1.fq", "r2.fq"):
        (root / fixture).write_text("@read\nACGT\n+\nIIII\n")
    for fixture in ("a.fna", "b.fna"):
        (root / fixture).write_text(">v1\nACGT\n")
    config = {
        "schema_version": 1,
        "project": {"id": name, "root": str(root)},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "run": {"directory": "runs/a"},
        "modules": modules,
    }
    path = root / "config.yaml"
    path.write_text(yaml.safe_dump(config))
    command = [
        SNAKEMAKE,
        "-s",
        str(ROOT / "workflow/Snakefile"),
        "--configfile",
        str(path),
        "--directory",
        str(root / "runs/a"),
        "--runtime-source-cache-path",
        str(root / "cache"),
        "--cores",
        "1",
        "--rerun-triggers",
        "mtime",
        "--dry-run",
    ]
    return subprocess.run(command, capture_output=True, text=True), root


@pytest.mark.skipif(not SNAKEMAKE, reason="Snakemake unavailable")
def test_only_qc_enabled_pulls_no_assembly_or_viral_rules(tmp_path):
    result, _ = run_dag(tmp_path, {"qc": {"enabled": True}, "sample_summary": {"enabled": True}})
    assert result.returncode == 0, result.stdout + result.stderr
    assert "rule sample_summary_tables" in result.stdout
    assert "rule qc_reads" in result.stdout
    for forbidden in (
        "rule assemble_reads",
        "rule viral_caller",
        "rule assess_viral_quality",
        "rule build_viral_catalog",
        "results/assembly",
        "results/viral_detection",
    ):
        assert forbidden not in result.stdout
    assert "sample_summary/qc.tsv" in result.stdout
    assert "sample_summary/assembly.tsv" not in result.stdout


@pytest.mark.skipif(not SNAKEMAKE, reason="Snakemake unavailable")
def test_supplied_contigs_give_assembly_table_without_assembly_rule(tmp_path):
    samples = "sample\tcontigs\ns1\ta.fna\n"
    result, _ = run_dag(tmp_path, {"sample_summary": {"enabled": True}}, samples=samples)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "sample_summary/assembly.tsv" in result.stdout
    assert "rule assemble_reads" not in result.stdout


@pytest.mark.skipif(not SNAKEMAKE, reason="Snakemake unavailable")
def test_partial_contigs_are_an_error(tmp_path):
    samples = "sample\tcontigs\ns1\ta.fna\ns2\t\n"
    result, _ = run_dag(tmp_path, {"sample_summary": {"enabled": True}}, samples=samples)
    assert result.returncode != 0
    assert "only some samples" in result.stdout + result.stderr


@pytest.mark.skipif(not SNAKEMAKE, reason="Snakemake unavailable")
def test_same_sample_name_in_two_projects_keeps_paths_apart(tmp_path):
    modules = {"qc": {"enabled": True}, "sample_summary": {"enabled": True}}
    first, root_one = run_dag(tmp_path, modules, name="one")
    second, root_two = run_dag(tmp_path, modules, name="two")
    assert first.returncode == 0 and second.returncode == 0, first.stderr + second.stderr
    assert str(root_one / "runs/a/results/qc/s1/fastp.json") in first.stdout
    assert str(root_two) not in first.stdout
    assert str(root_one) not in second.stdout
