"""Run the frozen summary DAG through the legacy and named result readers."""

import json
import platform
import subprocess

import pytest
import yaml

from test_control_native import ROOT, SNAKEMAKE
from test_summary_bundle_routing import inputs_for_summary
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
    imports = inputs_for_summary(project, empty=empty)
    catalog = project / "catalog.fna"
    samples = project / "samples.tsv"
    samples.write_text("sample\nS1\nS2\n")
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
                    "extensions": {
                        "lifestyle_evidence": True,
                        "taxonomy_composition": True,
                        "imgvr_comparison": True,
                        "host_evidence": True,
                    },
                },
            }
        },
    }

    outcome = []
    all_adapters = ["phabox", "genomad", "iphop", "imgvr", "dramv", "abundance"]
    for name, adapters in (("legacy", []), ("adapters", all_adapters)):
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
        assert ("--adapter iphop" in output) == bool(adapters)
        assert ("--adapter abundance" in output) == bool(adapters)
        assert json.loads((run / "provenance/latest-attempt.json").read_text())["state"] == "succeeded"
        folder = run / "results/result_summary"
        products = sorted(path for path in folder.rglob("*") if path.is_file())
        assert receipt_issues(run, [path.relative_to(run).as_posix() for path in products]) == []
        outcome.append({path.relative_to(folder): path.read_bytes() for path in products})
    assert outcome[0] == outcome[1]
