"""Source metadata and rule wiring fixtures; no scientific tool execution."""

import csv
import importlib.util
import shutil
import subprocess
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location(
    "phrog_metadata", ROOT / "workflow/scripts/extensions/phrog_metadata.py"
)
phrog = importlib.util.module_from_spec(spec)
spec.loader.exec_module(phrog)


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def test_phrog_normalization_and_explicit_metadata_scope(tmp_path):
    source = tmp_path / "phrog.tsv"
    source.write_text(
        "id\tcategory\tannotations\tmore\nphrog_1\tlysis\thol\t-\nphrog_2\tunknown\t-\tprotein\n"
    )
    hhm = tmp_path / "hhm"
    hhm.mkdir()
    (hhm / "one.hhm").write_text("profile")
    (hhm / "ignore.hmm").write_text("other")
    table, manifest = tmp_path / "out" / "table.tsv", tmp_path / "out" / "manifest.tsv"
    phrog.normalize(source, table, manifest, hhm)
    assert read(table) == [
        {"phrog_id": "phrog_1", "category": "lysis", "annotations": "hol"},
        {"phrog_id": "phrog_2", "category": "unknown", "annotations": "protein"},
    ]
    meta = {r["field"]: r["value"] for r in read(manifest)}
    assert (
        meta["annotation_rows"] == "2"
        and meta["hhm_profile_count"] == "1"
        and meta["similarity_search"].startswith("NOT_WIRED")
    )
    source.write_text("id\tcategory\n")
    with pytest.raises(ValueError, match="no data rows"):
        phrog.normalize(source, table, manifest)
    with pytest.raises(ValueError, match="directory is missing"):
        phrog.normalize(source, table, manifest, tmp_path / "missing")


SNAKEMAKE = shutil.which("snakemake")


@pytest.mark.skipif(not SNAKEMAKE, reason="Snakemake unavailable")
@pytest.mark.parametrize("kind", ["phrog", "euk", "euk_silva"])
def test_independent_native_dag(tmp_path, kind):
    (tmp_path / "samples.tsv").write_text("sample\tcontigs\ns\tcontigs.fa\n")
    (tmp_path / "contigs.fa").write_text(">c\nACGT\n")
    (tmp_path / "phrog.tsv").write_text("id\tcategory\nx\ttest\n")
    (tmp_path / "silva.fasta.gz").write_bytes(b"fixture")
    (tmp_path / "db.yaml").write_text(
        yaml.safe_dump({"silva_ssu": {"path": "silva.fasta.gz", "version": "fixture"}})
    )
    if kind == "phrog":
        modules = {
            "reference_annotation": {
                "enabled": True,
                "parameters": {"phrog_metadata": {"enabled": True, "annotation_table": "phrog.tsv"}},
            }
        }
    else:
        modules = {"euk_rrna": {"enabled": True, "parameters": {"classify": kind == "euk_silva"}}}
    cfg = {
        "schema_version": 1,
        "defaults_contract": 2,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "run": {"directory": "runs/one"},
        "databases": "db.yaml",
        "modules": modules,
    }
    config = tmp_path / "config.yaml"
    config.write_text(yaml.safe_dump(cfg))
    cmd = [
        SNAKEMAKE,
        "-s",
        str(ROOT / "workflow/Snakefile"),
        "--configfile",
        str(config),
        "--directory",
        str(tmp_path),
        "--runtime-source-cache-path",
        str(tmp_path / "cache"),
        "--cores",
        "2",
        "--dry-run",
        "--printshellcmds",
        "--rerun-triggers",
        "mtime",
    ]
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=90)
    assert result.returncode == 0, result.stdout + result.stderr
    if kind == "phrog":
        assert "rule reference_phrog_metadata:" in result.stdout
        assert "rule euk_rrna_extract:" not in result.stdout and "hhsearch" not in result.stdout
    else:
        assert "rule euk_rrna_extract:" in result.stdout and "barrnap --kingdom fun" in result.stdout
        assert ("rule euk_rrna_silva_similarity:" in result.stdout) == (kind == "euk_silva")
        assert "reference_phrog_metadata:" not in result.stdout
        if kind == "euk_silva":
            assert (
                "blastn -task megablast" in result.stdout
                and "-evalue 1e-20 -max_target_seqs 10" in result.stdout
            )


@pytest.mark.skipif(not SNAKEMAKE, reason="Snakemake unavailable")
def test_euk_classification_does_not_guess_silva_and_disabled_rule_absent(tmp_path):
    (tmp_path / "samples.tsv").write_text("sample\tcontigs\ns\tcontigs.fa\n")
    (tmp_path / "contigs.fa").write_text(">c\nACGT\n")
    cfg = {
        "schema_version": 1,
        "defaults_contract": 2,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "run": {"directory": "runs/one"},
        "modules": {"euk_rrna": {"enabled": True, "parameters": {"classify": True}}},
    }
    config = tmp_path / "config.yaml"
    config.write_text(yaml.safe_dump(cfg))
    cmd = [
        SNAKEMAKE,
        "-s",
        str(ROOT / "workflow/Snakefile"),
        "--configfile",
        str(config),
        "--directory",
        str(tmp_path),
        "--runtime-source-cache-path",
        str(tmp_path / "cache"),
        "--cores",
        "2",
        "--dry-run",
        "--rerun-triggers",
        "mtime",
    ]
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=90)
    assert result.returncode != 0 and "databases.silva_ssu.path is required" in result.stdout + result.stderr


@pytest.mark.skipif(not SNAKEMAKE, reason="Snakemake unavailable")
def test_disabled_euk_and_phrog_rules_are_not_declared(tmp_path):
    (tmp_path / "samples.tsv").write_text("sample\tread1\tread2\ns\tr1.fq\tr2.fq\n")
    for name in ("r1.fq", "r2.fq"):
        (tmp_path / name).write_text("@r\nACGT\n+\nIIII\n")
    cfg = {
        "schema_version": 1,
        "defaults_contract": 2,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "run": {"directory": "runs/one"},
        "modules": {
            "qc": {"enabled": True},
            "euk_rrna": {"enabled": False},
            "reference_annotation": {"enabled": False, "parameters": {"phrog_metadata": {"enabled": True}}},
        },
    }
    config = tmp_path / "config.yaml"
    config.write_text(yaml.safe_dump(cfg))
    cmd = [
        SNAKEMAKE,
        "-s",
        str(ROOT / "workflow/Snakefile"),
        "--configfile",
        str(config),
        "--directory",
        str(tmp_path),
        "--runtime-source-cache-path",
        str(tmp_path / "cache"),
        "--list-rules",
    ]
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=90)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "euk_rrna_extract" not in result.stdout and "reference_phrog_metadata" not in result.stdout
