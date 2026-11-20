"""Run the frozen summary DAG through the legacy and named result readers."""

import json
import platform
import subprocess

import pytest
import yaml

from test_control_native import ROOT, SNAKEMAKE
from control.config import load_context
from control.products import receipt_issues
from control.release import create_release
from control.snapshot import freeze_configuration


@pytest.mark.skipif(not SNAKEMAKE, reason="Snakemake controller is not installed")
@pytest.mark.skipif(
    platform.system() != "Linux" or platform.machine().lower() not in {"x86_64", "amd64"},
    reason="native scientific execution requires Linux x86_64",
)
@pytest.mark.parametrize("empty", [False, True], ids=["populated", "empty"])
def test_named_result_readers_publish_same_products_through_snakemake(tmp_path, empty):
    project = tmp_path / "summary project"
    project.mkdir()
    catalog = project / "representatives.fna"
    catalog.write_text("" if empty else ">v1\nACGT\n>v2\nAGCT\n")
    samples = project / "samples.tsv"
    samples.write_text("sample\nS1\nS2\n")
    tables = {
        "genomad": "seq_name\tlineage\n" + ("" if empty else "v1\tViruses;R;K;P;Class\n"),
        "phabox": "Accession\tLineage\tTYPE\n" + ("" if empty else "v1\tclass:Class;family:F\ttemperate\n"),
        "counts": "vOTU\tS1\tS2\n" + ("" if empty else "v1\t1\t0\nv2\t0\t1\n"),
        "tpm": "vOTU\tS1\tS2\n" + ("" if empty else "v1\t1000000\t0\nv2\t0\t1000000\n"),
        "rpkm": "vOTU\tS1\tS2\n" + ("" if empty else "v1\t4\t0\nv2\t0\t4\n"),
        "mean_depth": "vOTU\tS1\tS2\n" + ("" if empty else "v1\t2\t0\nv2\t0\t3\n"),
    }
    imports = {}
    for name, contents in tables.items():
        path = project / f"{name} = table.tsv"
        path.write_text(contents)
        imports[name] = path.name
    release = create_release(ROOT, tmp_path / "releases")
    config = {
        "schema_version": 1,
        "project": {"id": "study", "root": str(project)},
        "assay": "metagenome",
        "samples": samples.name,
        "inputs": {"viral_catalog": catalog.name},
        "modules": {
            "result_summary": {
                "enabled": True,
                "parameters": {
                    "imports": imports,
                    "extensions": {"lifestyle_evidence": True, "taxonomy_composition": True},
                },
            }
        },
    }

    outcome = []
    for name, adapters in (("legacy", []), ("adapters", ["phabox", "genomad"])):
        config["run"] = {"directory": f"runs/{name}"}
        config["modules"]["result_summary"]["parameters"]["table_adapters"] = adapters
        source = project / f"{name}.yaml"
        source.write_text(yaml.safe_dump(config))
        run = project / "runs" / name
        frozen = freeze_configuration(load_context(source, release))
        command = [
            SNAKEMAKE,
            "-s",
            str(release / "workflow/Snakefile"),
            "--configfile",
            str(frozen),
            "--runtime-source-cache-path",
            str(tmp_path / "cache"),
            "--directory",
            str(run),
            "--cores",
            "1",
            "--printshellcmds",
        ]
        result = subprocess.run(command, capture_output=True, text=True)
        assert result.returncode == 0, result.stdout + result.stderr
        output = result.stdout + result.stderr
        assert ("--table" in output) == bool(adapters)
        assert json.loads((run / "provenance/latest-attempt.json").read_text())["state"] == "succeeded"
        folder = run / "results/result_summary"
        products = sorted(path for path in folder.rglob("*") if path.is_file())
        assert receipt_issues(run, [path.relative_to(run).as_posix() for path in products]) == []
        outcome.append({path.relative_to(folder): path.read_bytes() for path in products})
    assert outcome[0] == outcome[1]
