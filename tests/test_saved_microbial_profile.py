"""Saved microbial profile routing. Only checksum fixtures and Snakemake plans run here."""

import hashlib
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
from lib.saved_table_receipt import publish_saved_table, saved_table_binding, verify_saved_table  # noqa: E402

KIND = "kraken2_taxonomy"


def test_profile_receipt_ties_exact_lexical_bytes_to_selected_file(tmp_path):
    table = tmp_path / "saved profile.tsv"
    table.write_bytes(b"taxonomy\tS\r\nexample\t0.000\r\n")
    receipt = table.with_name(table.name + ".table.json")
    marker = tmp_path / "work" / "verified.json"
    original = table.read_bytes()
    publish_saved_table(table, receipt, KIND)
    assert saved_table_binding(receipt, KIND) == (table, hashlib.sha256(original).hexdigest())
    verify_saved_table(table, receipt, KIND, marker)
    assert table.read_bytes() == original
    assert json.loads(marker.read_text())["file_sha256"] == hashlib.sha256(original).hexdigest()

    alternate = tmp_path / "same bytes.tsv"
    alternate.write_bytes(original)
    with pytest.raises(ValueError, match="planned path differs"):
        verify_saved_table(alternate, receipt, KIND, marker)
    with pytest.raises(ValueError, match="separate"):
        verify_saved_table(table, receipt, KIND, table)
    assert table.read_bytes() == original

    table.write_bytes(original + b"\n")
    old_marker = marker.read_bytes()
    with pytest.raises(ValueError, match="digest differs"):
        verify_saved_table(table, receipt, KIND, marker)
    assert marker.read_bytes() == old_marker


def test_archived_profile_relative_path_cannot_leave_its_saved_directory(tmp_path):
    receipt = tmp_path / "saved.json"
    receipt.write_text(
        json.dumps(
            {
                "output_schema_version": 1,
                "state": "completed",
                "origin": "imported",
                "table_kind": KIND,
                "file": "../other.tsv",
                "file_sha256": "0" * 64,
            }
        )
    )
    with pytest.raises(ValueError, match="leaves its directory"):
        saved_table_binding(receipt, KIND)


def fixture(root, route):
    (root / "samples.tsv").write_text("sample\tread1\tread2\nS\tr1.fq\tr2.fq\n")
    (root / "r1.fq").write_text("@fixture\nAAAA\n+\nIIII\n")
    (root / "r2.fq").write_text("@fixture\nAAAA\n+\nIIII\n")
    for name in ("kraken2", "faprotax"):
        (root / name).mkdir()
    (root / "databases.yaml").write_text(
        yaml.safe_dump({name: {"path": name, "version": "fixture"} for name in ("kraken2", "faprotax")})
    )
    config = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(root)},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "run": {"directory": "run"},
        "databases": "databases.yaml",
        "modules": {
            "reference_annotation": {
                "enabled": True,
                "parameters": {"faprotax": {"enabled": True, "taxonomy_source": "kraken2"}},
            },
        },
    }
    if route == "native":
        config["modules"]["microbial_profiles"] = {
            "enabled": True,
            "parameters": {"tools": {"kraken2": True}},
        }
        table = root / "run/results/microbial_profiles/kraken2/kraken2_taxonomy_table.tsv"
        receipt = table.with_name(table.name + ".table.json")
    else:
        saved = root / "old profile"
        table = saved / "tables" / "taxonomy.tsv"
        table.parent.mkdir(parents=True)
        table.write_bytes(b"taxonomy\tS\r\nexample\t1\r\n")
        receipt = saved / "recorded status.json"
        if route == "imported":
            receipt.write_text(
                json.dumps(
                    {
                        "output_schema_version": 1,
                        "state": "completed",
                        "origin": "this_run",
                        "table_kind": KIND,
                        "file": "tables/taxonomy.tsv",
                        "file_sha256": hashlib.sha256(table.read_bytes()).hexdigest(),
                    }
                )
            )
            config["inputs"] = {
                "products": {
                    "previous_catalog": {
                        "type": "status@1",
                        "files": {"microbial_taxonomy": str(receipt.relative_to(root))},
                    },
                },
            }
        else:
            faprotax = config["modules"]["reference_annotation"]["parameters"]["faprotax"]
            faprotax.update(taxonomy_source="external", taxonomy_table=str(table.relative_to(root)))
    config_path = root / "project.yaml"
    config_path.write_text(yaml.safe_dump(config))
    return config_path, table, receipt


def _job(output, rule):
    block = output.split(f"rule {rule}:", 1)[1]
    lines = block.splitlines()
    command = next(
        line.removeprefix("Shell command: ") for line in lines if line.startswith("Shell command: ")
    )
    inputs = next(line for line in lines if line.startswith("    input: "))
    return shlex.split(command), inputs


@pytest.mark.parametrize("route", ["native", "imported", "external"])
@pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake controller unavailable")
def test_reference_plan_registers_the_table_and_selected_receipt(tmp_path, route):
    config, table, receipt = fixture(tmp_path, route)
    result = subprocess.run(
        [sys.executable, str(ROOT / "scripts/pipeline.py"), "plan", "--cores", "1", "--config", str(config)],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    argv, inputs = _job(result.stdout, "reference_faprotax")
    assert argv[2] == "faprotax"
    assert argv[argv.index("--taxonomy") + 1] == str(table)
    assert ("/faprotax_profile.verified.json" in inputs) == (route != "external")
    assert ("rule publish_microbial_taxonomy_receipt:" in result.stdout) == (route == "native")
    assert ("rule microbial_kraken2:" in result.stdout) == (route == "native")
    if route != "external":
        check, guard_inputs = _job(result.stdout, "verify_reference_taxonomy_receipt")
        assert str(table) in guard_inputs and str(receipt) in guard_inputs
        assert check[check.index("--table") + 1] == str(table)
        assert check[check.index("--receipt") + 1] == str(receipt)
