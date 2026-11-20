"""Run the frozen summary DAG through the legacy and named result readers."""

import json
import os
import platform
import subprocess
from pathlib import Path

import pytest
import yaml

from test_control_native import ROOT, SNAKEMAKE
from test_summary_bundle_routing import inputs_for_summary, planned_retained_binding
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
    env_root = os.environ.get("VIROME_TEST_CONDA_PREFIX")
    if not env_root:
        pytest.skip(
            "Set VIROME_TEST_CONDA_PREFIX to a cache with completed core-python and dramv environments"
        )
    prefix = Path(env_root).resolve()
    assert prefix.is_dir(), f"Conda prefix is missing: {prefix}"
    offline = dict(os.environ, CONDA_OFFLINE="true")
    inspection = tmp_path / "env-inspection"
    inspection.mkdir()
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
    orderings = (("first", list(imports.items())), ("second", list(reversed(imports.items()))))
    for name, retained in orderings:
        config["run"] = {"directory": f"runs/{name}"}
        config["modules"]["result_summary"]["parameters"]["imports"] = dict(retained)
        source = project / f"{name}.yaml"
        source.write_text(yaml.safe_dump(config, sort_keys=False))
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
            "--profile",
            "none",
            "--workflow-profile",
            "none",
            "--cores",
            "1",
            "--printshellcmds",
            "--software-deployment-method",
            "conda",
            "--conda-prefix",
            str(prefix),
        ]
        listing = subprocess.run(
            [*command, "--directory", str(inspection), "--list-conda-envs"],
            capture_output=True,
            text=True,
            env=offline,
            timeout=90,
        )
        assert listing.returncode == 0, listing.stdout + listing.stderr
        header, *rows = listing.stdout.strip().splitlines()
        assert header == "environment\tcontainer\tlocation"
        expected = {release / "workflow/envs" / name for name in ("core-python.yaml", "dramv.yaml")}
        for row in rows:
            source_yaml, container, location = row.split("\t")
            assert not container
            env_file = (inspection / source_yaml).resolve()
            assert env_file in expected, f"Unexpected Conda environment: {env_file}"
            expected.remove(env_file)
            # Keep the cache alias itself when checking the marker next to it.
            address = Path(os.path.abspath(inspection / location))
            assert address.parent == prefix
            assert (address / "conda-meta/history").is_file(), f"Conda environment is missing: {address}"
            assert address.with_suffix(
                ".env_setup_done"
            ).is_file(), f"Conda environment is incomplete: {address}"
        assert not expected, f"Conda listing is missing: {expected}"
        result = subprocess.run(
            [*command, "--directory", str(run)], capture_output=True, text=True, env=offline, timeout=90
        )
        assert result.returncode == 0, result.stdout + result.stderr
        output = result.stdout + result.stderr
        binding, argv = planned_retained_binding(output)
        assert {"--sources", "--table", "--adapter", "--statuses"}.isdisjoint(argv)
        assert "iphop" in binding["bundles"]
        assert "abundance" in binding["bundles"]
        assert any(entry["reader"] == "native" for entry in binding["tables"].values())
        assert json.loads((run / "provenance/latest-attempt.json").read_text())["state"] == "succeeded"
        folder = run / "results/result_summary"
        products = sorted(path for path in folder.rglob("*") if path.is_file())
        assert receipt_issues(run, [path.relative_to(run).as_posix() for path in products]) == []
        bundle = {path.relative_to(folder): path.read_bytes() for path in products}
        # Check the run-specific provenance path before making it relative for comparison.
        sources = Path("sources.tsv")
        lines = bundle[sources].splitlines(keepends=True)
        (dramv_index,) = [index for index, line in enumerate(lines) if line.startswith(b"dramv\t")]
        fields = lines[dramv_index].split(b"\t")
        corrected = run / "work/dramv_import/annotations.tsv"
        assert fields[2] == os.fsencode(corrected) and corrected.is_file()
        correction = json.loads((corrected.parent / "flag_correction/status.json").read_text())
        assert correction["state"] == ("no_hits" if empty else "completed")
        fields[2] = os.fsencode(corrected.relative_to(run))
        lines[dramv_index] = b"\t".join(fields)
        bundle[sources] = b"".join(lines)
        outcome.append(bundle)
    assert outcome[0] == outcome[1]
