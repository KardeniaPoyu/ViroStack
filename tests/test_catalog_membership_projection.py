"""Publish typed catalog bookkeeping from the exact native membership records."""

from test_catalog_compatibility_features import ROOT

import hashlib
import json
import shutil
import subprocess
import sys

import pytest
import yaml

MODULE = ROOT / "modules/viral_catalog"


def run_script(name, **paths):
    arguments = [arg for key, path in paths.items() for arg in (f"--{key.replace('_', '-')}", str(path))]
    return subprocess.run(
        [sys.executable, "-B", str(MODULE / "scripts" / name), *arguments],
        capture_output=True,
        text=True,
    )


@pytest.mark.parametrize("empty", [False, True])
def test_native_catalog_projection_keeps_all_recorded_cells(tmp_path, empty):
    folder = tmp_path / "results/viral_catalog"
    folder.mkdir(parents=True)
    sequence = folder / "representatives.fna"
    ledger = folder / "members.tsv"
    clusters = folder / "clusters.tsv"
    edges = folder / "membership.tsv"
    status = folder / "status.json"
    sequence.write_text("" if empty else ">z-rep\nACGTA\n>a-rep\nAAC\n")
    ledger_rows = [("z-rep", "NA"), ("m1", "S2"), ("m2", "S2"), ("a-rep", "")]
    ledger.write_text(
        "joint_id\tsample_id\tsequence_sha256\n"
        + ("" if empty else "".join(f"{ident}\t{sample}\t{'1' * 64}\n" for ident, sample in ledger_rows))
    )
    clusters.write_text("" if empty else "z-rep\tz-rep,m1,m2\na-rep\ta-rep\n")
    edges.write_text(
        "representative_id\tmember_id\n"
        + ("" if empty else "z-rep\tz-rep\nz-rep\tm1\nz-rep\tm2\na-rep\ta-rep\n")
    )
    status.write_text(
        json.dumps(
            {
                "state": "no_candidates" if empty else "succeeded",
                "candidate_count": 0 if empty else 4,
                "representative_count": 0 if empty else 2,
            }
        )
    )
    native = {path: path.read_bytes() for path in (sequence, ledger, clusters, edges, status)}
    parent = run_script(
        "publish_products.py",
        sequence_file=sequence,
        members=ledger,
        clusters=clusters,
        membership=edges,
        status=status,
        output=folder,
    )
    assert parent.returncode == 0, parent.stderr
    typed_catalog = folder / "catalog.product.json"
    products = folder / "products"
    declaration = yaml.safe_load((MODULE / "module.yaml").read_text())["provides"]["membership"]
    fields = declaration["fields"]
    table, receipt = (folder / declaration[key] for key in ("table", "status"))
    arguments = {
        "manifest": typed_catalog,
        "member_ledger": ledger,
        "source_status": products / "catalog_status.json",
        "table": table,
        "status": receipt,
    }
    projection = run_script("compatibility_features.py", **arguments)
    assert projection.returncode == 0, projection.stderr
    assert {path: path.read_bytes() for path in native} == native
    expected = "votu\t" + "\t".join(fields) + "\n"
    if not empty:
        expected += "z-rep\t5\t3\t2\tNA;S2\na-rep\t3\t1\t0\t\n"
    assert table.read_bytes() == expected.encode()
    recorded = json.loads(receipt.read_text())
    expected_state = "empty_candidates" if empty else "completed"
    assert recorded["state"] == expected_state == recorded["source_state"]
    assert recorded["catalog_sha256"] == hashlib.sha256(native[sequence]).hexdigest()
    assert recorded["table_sha256"] == hashlib.sha256(table.read_bytes()).hexdigest()
    assert recorded["observed_fields"] == ({} if empty else {"z-rep": list(fields), "a-rep": list(fields)})
    prior = table.read_bytes(), receipt.read_bytes()
    ledger.write_bytes(native[ledger] + b"\n")
    rejected = run_script("compatibility_features.py", **arguments)
    assert rejected.returncode and "ledger digest differs" in rejected.stderr
    assert (table.read_bytes(), receipt.read_bytes()) == prior


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake controller unavailable")
def test_catalog_product_projection_is_reachable_in_a_catalog_only_plan(tmp_path):
    (tmp_path / "samples.tsv").write_text("sample\tviral_candidates\nS1\tcandidates.fna\n")
    (tmp_path / "candidates.fna").write_text(">r\nACGT\n")
    config = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "virome",
        "samples": "samples.tsv",
        "run": {"directory": "run"},
        "modules": {"viral_catalog": {"enabled": True, "parameters": {"query_shards": 1}}},
    }
    config_path = tmp_path / "project.yaml"
    config_path.write_text(yaml.safe_dump(config))
    result = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/pipeline.py"),
            "plan",
            "--cores",
            "1",
            "--config",
            str(config_path),
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert "rule publish_catalog_products:" in result.stdout
    jobs = result.stdout.split("rule publish_catalog_membership_features:", 1)
    assert len(jobs) == 2
    inputs = next(line for line in jobs[1].splitlines() if line.startswith("    input: "))
    outputs = next(line for line in jobs[1].splitlines() if line.startswith("    output: "))
    for path in (
        "catalog.product.json",
        "products/representatives.tsv",
        "products/members.tsv",
        "products/clusters.tsv",
        "representatives.fna",
        "members.tsv",
        "products/catalog_status.json",
        "module.yaml",
    ):
        assert path in inputs
    assert "products/membership_features.tsv" in outputs
    assert "products/membership_features.status.json" in outputs
