"""Check declarative retained quality routes using inert files and dry-run only."""

import json
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from lib.retained_feature_receipt import verify_retained_feature  # noqa: E402


def test_native_projection_receipt_binds_both_original_files(tmp_path):
    catalog = tmp_path / "catalog.fna"
    catalog.write_text(">record\nACGT\n")
    quality = tmp_path / "original table.tsv"
    quality.write_bytes(b"contig_id\tcheckv_quality\tcontamination\r\nrecord\tExample\t0.000\r\n")
    regions = tmp_path / "original regions.tsv"
    regions.write_bytes(b"id\ttext\r\nrecord\tretained cell\r\n")
    source_status = tmp_path / "original.status.json"
    source_status.write_text('{"state":"succeeded"}')
    table = tmp_path / "feature.tsv"
    status = tmp_path / "feature.status.json"
    before = {path: path.read_bytes() for path in (quality, regions, source_status)}
    command = [
        sys.executable,
        "-B",
        str(ROOT / "modules/catalog_quality/scripts/products.py"),
        "--catalog",
        str(catalog),
        "--source",
        str(quality),
        "--regions",
        str(regions),
        "--source-status",
        str(source_status),
        "--table",
        str(table),
        "--status",
        str(status),
    ]
    completed = subprocess.run(command, capture_output=True, text=True)
    assert completed.returncode == 0, completed.stderr
    binding = {
        "table": str(table),
        "status": str(status),
        "files": {"quality": str(quality), "regions": str(regions)},
    }
    paths = {"quality": quality, "regions": regions}
    verify_retained_feature(binding, paths, required=("quality",))
    assert {path: path.read_bytes() for path in before} == before
    marker = tmp_path / "verified.json"
    guard = [
        sys.executable,
        "-B",
        str(ROOT / "workflow/scripts/lib/retained_feature_receipt.py"),
        "--binding",
        json.dumps(binding),
        "--out",
    ]
    verified = subprocess.run([*guard, str(marker)], capture_output=True, text=True)
    assert verified.returncode == 0, verified.stderr
    assert json.loads(marker.read_text())["retained_roles"] == ["quality", "regions"]
    blocked = subprocess.run([*guard, str(quality)], capture_output=True, text=True)
    assert blocked.returncode == 2 and "separate from all inputs" in blocked.stderr
    assert quality.read_bytes() == before[quality]
    alternate = tmp_path / "unselected.tsv"
    alternate.write_bytes(quality.read_bytes())
    with pytest.raises(ValueError, match="differs from the selected input"):
        verify_retained_feature(binding, {**paths, "quality": alternate}, required=("quality",))
    regions.write_bytes(before[regions] + b"\n")
    with pytest.raises(ValueError, match="retained input digest differs"):
        verify_retained_feature(binding, paths, required=("quality",))
    table.write_bytes(table.read_bytes() + b"\n")
    with pytest.raises(ValueError, match="feature table digest differs"):
        verify_retained_feature(binding, paths, required=("quality",))


def _job(text, rule):
    block = text.split(f"rule {rule}:", 1)[1]
    command = next(
        line.removeprefix("Shell command: ")
        for line in block.splitlines()
        if line.startswith("Shell command: ")
    )
    paths = next(line for line in block.splitlines() if line.startswith("    input: "))
    return shlex.split(command), paths


def write_quality_consumer_config(tmp_path, route="producer"):
    files = {
        "catalog.fna": ">v1\nACGT\n",
        "proteins.faa": ">p\nAAAA\n",
        "saved references.faa": ">ref\nAAAA\n",
        "saved mapping.tsv": "protein_id\tvotu\tfamily\thomology_status\n",
        "annotations.tsv": "scaffold\texample\n",
        "tpm.tsv": "vOTU\tS1\nv1\t0\n",
        "saved quality.tsv": "contig_id\tcheckv_quality\nv1\tExample\n",
        "saved regions.tsv": "id\ttext\n",
        "databases.yaml": yaml.safe_dump({"checkv": {"path": "db", "version": "fixture"}}),
    }
    for name, value in files.items():
        (tmp_path / name).write_text(value)
    (tmp_path / "db").mkdir()
    marker = {
        "proteins": "proteins.faa",
        "families": [
            {
                "family": "example",
                "references": "saved references.faa",
                "mapping": "saved mapping.tsv",
                "reference_version": "fixture",
            }
        ],
    }
    evidence = {"annotations": "annotations.tsv", "abundance": "tpm.tsv"}
    if route == "explicit_quality":
        marker["quality_summary"] = "saved quality.tsv"
        evidence["quality_summary"] = "saved quality.tsv"
    if route == "explicit_regions":
        evidence["checkv_contamination"] = "saved regions.tsv"
    config = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "virome",
        "inputs": {"viral_catalog": "catalog.fna"},
        "run": {"directory": "run"},
        "databases": "databases.yaml",
        "modules": {
            "catalog_quality": {"enabled": True},
            "amg_evidence": {"enabled": True, "parameters": evidence},
            "marker_tree": {"enabled": True, "parameters": marker},
        },
    }
    config_file = tmp_path / "project.yaml"
    config_file.write_text(yaml.safe_dump(config))
    return config_file


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake controller unavailable")
@pytest.mark.parametrize("route", ["producer", "explicit_quality", "explicit_regions"])
def test_consumer_plans_preserve_the_original_quality_and_region_paths(tmp_path, route):
    config_file = write_quality_consumer_config(tmp_path, route)
    result = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/pipeline.py"),
            "plan",
            "--cores",
            "1",
            "--config",
            str(config_file),
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    for module, rule, flag in (
        ("marker_tree", "infer_marker_tree", "--quality"),
        ("amg_evidence", "evidence_amg", "--checkv"),
    ):
        argv, paths = _job(result.stdout, rule)
        selected = argv[argv.index(flag) + 1]
        guard_rule = f"verify_quality_feature_for_{module}"
        if route == "explicit_quality":
            assert selected == str(tmp_path / "saved quality.tsv")
            assert f"rule {guard_rule}:" not in result.stdout
            assert "quality_feature.verified.json" not in paths
        else:
            assert selected.endswith("/results/catalog_quality/quality_summary.tsv")
            assert f"/{module}/quality_feature.verified.json" in paths
            guard_argv, guard_paths = _job(result.stdout, guard_rule)
            assert "products/quality.status.json" in guard_paths and "products/quality.tsv" in guard_paths
            bound = json.loads(guard_argv[guard_argv.index("--binding") + 1])
            assert bound["files"]["quality"] == selected
            expected = (
                {"quality", "regions"} if rule == "evidence_amg" and route == "producer" else {"quality"}
            )
            assert set(bound["files"]) == expected
        if rule == "evidence_amg":
            regions = next(value for value in argv if value.startswith("--checkv-regions="))
            if route == "explicit_quality":
                assert regions == "--checkv-regions="
            elif route == "explicit_regions":
                assert regions == f"--checkv-regions={tmp_path / 'saved regions.tsv'}"
            else:
                assert regions.endswith("/results/catalog_quality/contamination.tsv")
