"""The summary DAG and its generated commands share the typed import binding."""

import hashlib
import json
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

REPO = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize("with_bundle", [False, True])
def test_summary_runs_the_generic_merge_for_an_imported_product(tmp_path, with_bundle):
    snakemake = shutil.which("snakemake")
    if not snakemake:
        pytest.skip("Snakemake unavailable")
    catalog = tmp_path / "catalog.fna"
    catalog.write_text(">record\nACGT\n")
    table = tmp_path / "observations.tsv"
    table.write_text("votu\tscore\nrecord\t0\n")
    status = tmp_path / "observations.json"
    status.write_text(
        json.dumps(
            {
                "output_schema_version": 1,
                "state": "completed",
                "catalog_sha256": hashlib.sha256(catalog.read_bytes()).hexdigest(),
                "table_sha256": hashlib.sha256(table.read_bytes()).hexdigest(),
            }
        )
    )
    config = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "metagenome",
        "run": {"directory": "run"},
        "inputs": {
            "viral_catalog": catalog.name,
            "products": {
                "observations": {
                    "type": "votu_features@1",
                    "table": table.name,
                    "status": status.name,
                    "fields": {
                        "score": {
                            "type": "integer",
                            "unit": "records",
                            "compatibility_name": "cluster_member_count",
                        }
                    },
                }
            },
        },
        "modules": {"result_summary": {"enabled": True}},
    }
    if with_bundle:
        ratios = {"counts": "0.000000", "tpm": "1e+3", "rpkm": "2.50", "mean_depth": "-0.0"}
        paths = {}
        for role, value in ratios.items():
            path = tmp_path / f"{role}.tsv"
            path.write_text(f"vOTU\tA\nrecord\t{value}\n")
            paths[role] = path
        bundle = tmp_path / "bundle.json"
        bundle.write_text(
            json.dumps(
                {
                    "metadata": {
                        "policy": "strict",
                        "sample_ids": ["A"],
                        "file_sha256": {
                            key: hashlib.sha256(path.read_bytes()).hexdigest() for key, path in paths.items()
                        },
                    },
                    "files": {key: path.name for key, path in paths.items()},
                }
            )
        )
        config["inputs"]["products"]["saved_counts"] = {
            "type": "abundance_set@1",
            "files": {"manifest": bundle.name},
        }
    config_path = tmp_path / "project.yaml"
    config_path.write_text(yaml.safe_dump(config))
    run_path = tmp_path / "run"
    run_path.mkdir()
    result_dir = run_path.resolve() / "results/result_summary"
    result = subprocess.run(
        [
            snakemake,
            "-s",
            str(REPO / "workflow/Snakefile"),
            "--configfile",
            str(config_path),
            "--directory",
            str(run_path),
            "--runtime-source-cache-path",
            str(tmp_path / "cache"),
            "--cores",
            "1",
            str(result_dir / "features.tsv"),
            str(result_dir / "annotation.tsv"),
            str(result_dir / "status.json"),
            "--rerun-triggers",
            "mtime",
            "--dry-run",
            "--printshellcmds",
        ],
        check=False,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    commands = [
        shlex.split(line.removeprefix("Shell command: "))
        for line in result.stdout.splitlines()
        if line.startswith("Shell command: python ")
    ]
    assert [Path(argv[1]).name for argv in commands] == [
        "project_abundance_set.py",
        "publish_summary.py",
        "publish_summary_reports.py",
    ]
    for argv in commands:
        redirect = argv.index(">")
        executed = subprocess.run(argv[:redirect], capture_output=True, text=True, cwd=run_path)
        assert executed.returncode == 0, executed.stdout + executed.stderr
    assert (result_dir / "features.tsv").read_text() == "votu\timport.observations.score\nrecord\t0\n"
    receipt = json.loads((result_dir / "feature_status.json").read_text())
    assert receipt["feature_sources"][0]["origin"] == "imported"
    assert "\nrecord\t4\t0\t" in (result_dir / "annotation.tsv").read_text()

    if with_bundle:
        assert b"A\tA\trecord\t0.000000\t1e+3\t2.50\t-0.0\r\n" in (result_dir / "abundance.tsv").read_bytes()
        summary = json.loads((result_dir / "status.json").read_text())
        assert (summary["abundance_origin"], summary["abundance_policy"]) == ("imported", "explicit")


def test_retired_reader_option_has_configuration_fix(tmp_path):
    (tmp_path / "catalog.fna").write_text(">record\nACGT\n")
    cfg = tmp_path / "old.yaml"
    cfg.write_text(
        yaml.safe_dump(
            {
                "schema_version": 1,
                "project": {"id": "fixture", "root": str(tmp_path)},
                "assay": "metagenome",
                "run": {"directory": "run"},
                "inputs": {"viral_catalog": "catalog.fna"},
                "modules": {"result_summary": {"enabled": True, "parameters": {"table_adapters": []}}},
            }
        )
    )
    result = subprocess.run(
        [sys.executable, str(REPO / "scripts/pipeline.py"), "check", "--config", str(cfg)],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 2, result.stdout + result.stderr
    assert "ERROR [CFG006]" in result.stderr
    assert "NEXT: Remove `table_adapters`" in result.stderr
