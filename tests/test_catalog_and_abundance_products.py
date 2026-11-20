"""Typed projections of synthetic native ledgers and already supplied matrices."""

import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.product_bindings import produced_products, select_product  # noqa: E402
from lib.contracts import schema_registry, validate_product  # noqa: E402


def text(path, contents):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(contents)
    return path


def native_record(path, **fields):
    return text(path, json.dumps(fields, indent=2) + "\n")


def call(module, *arguments, script="publish_products.py"):
    program = ROOT / "modules" / module / "scripts" / script
    return subprocess.run(
        [sys.executable, str(program), *map(str, arguments)], capture_output=True, text=True
    )


def verify(path, kind, *, references=None):
    return validate_product(path, schema_registry(ROOT / "schemas")[kind], references=references)


def require(result):
    assert result.returncode == 0, result.stderr


@pytest.mark.parametrize("empty", [False, True])
def test_catalog_product_projects_the_existing_membership_and_hashes(tmp_path, empty):
    sample_digest = hashlib.sha256(b"ACGT").hexdigest()
    sequences = text(tmp_path / "representatives.fna", "" if empty else ">r1\nACGT\n")
    members = text(
        tmp_path / "members.tsv",
        "joint_id\tsample_id\tsequence_sha256\n"
        + ("" if empty else f"r1\tS1\t{sample_digest}\nm2\tS2\t{'1' * 64}\n"),
    )
    clusters = text(tmp_path / "clusters.tsv", "" if empty else "r1\tr1,m2\n")
    membership = text(
        tmp_path / "membership.tsv", "representative_id\tmember_id\n" + ("" if empty else "r1\tr1\nr1\tm2\n")
    )
    status = native_record(
        tmp_path / "status.json",
        state="no_candidates" if empty else "succeeded",
        candidate_count=0 if empty else 2,
        representative_count=0 if empty else 1,
    )
    native = {path: path.read_bytes() for path in (sequences, members, clusters, membership, status)}
    arguments = [
        "--sequence-file",
        sequences,
        "--members",
        members,
        "--clusters",
        clusters,
        "--membership",
        membership,
        "--status",
        status,
        "--output",
        tmp_path,
    ]
    require(call("viral_catalog", *arguments))
    assert {path: path.read_bytes() for path in native} == native
    manifest = tmp_path / "catalog.product.json"
    identity = verify(tmp_path / "products/sequence_identity.tsv", "sequence_identity@1")
    catalog = verify(manifest, "votu_catalog@1", references={"sequence_identity@1": identity})
    sidecar = verify(tmp_path / "products/catalog_status.json", "status@1")[""][0]
    record = json.loads(manifest.read_text())
    assert record["files"]["sequence_file"] == sequences.name
    assert record["metadata"]["catalog_sha256"] == hashlib.sha256(native[sequences]).hexdigest()
    assert sidecar["state"] == ("empty_candidates" if empty else "completed")
    assert sidecar["origin"] == "this_run"
    if empty:
        assert all(not rows for rows in catalog.values())
    else:
        assert identity[""][0]["sequence_sha256"] == sample_digest
        assert catalog["representatives"] == [{"votu": "r1", "sequence_id": "r1"}]
        assert catalog["clusters"] == [{"votu": "r1", "member_count": 2}]
        assert catalog["members"][1] == {"votu": "r1", "sequence_id": "m2", "sample_id": "S2"}
        membership.write_text("representative_id\tmember_id\nr1\tr1\n")
        rejected = call("viral_catalog", *arguments)
        assert rejected.returncode and "membership, cluster and member records disagree" in rejected.stderr


def abundance_fixture(folder, policy):
    files = {
        role: text(folder / f"{role}.tsv", "vOTU\tS1\tS2\nr1\t3.000000\t0.000000\n")
        for role in ("counts", "tpm", "rpkm", "mean_depth")
    }
    label = policy if policy == "breadth_filtered" else f"coverm_{policy}"
    status = native_record(
        folder / "status.json", state="succeeded", policy=label, samples=["S1", "S2"], reference_sequences=1
    )
    return files, status


def abundance(folder, policy, files, status, catalog, *, product=None):
    arguments = [
        "--policy",
        policy,
        "--catalog",
        catalog,
        "--source-status",
        status,
        "--manifest",
        folder / "abundance-set.product.json",
        "--status",
        folder / "abundance-status.product.json",
    ]
    for role, path in files.items():
        arguments.extend(("--" + role.replace("_", "-"), path))
    if product:
        arguments.extend(("--source-product", product))
    return call("viral_abundance", *arguments)


@pytest.mark.parametrize("policy", ["breadth_filtered", "primary", "strict"])
def test_abundance_binds_the_four_unchanged_matrices_and_refuses_default_drift(tmp_path, policy):
    base = tmp_path / policy
    files, old_status = abundance_fixture(base, policy)
    catalog = text(tmp_path / "catalog.fna", ">r1\nACGT\n")
    native = {path: path.read_bytes() for path in (*files.values(), old_status, catalog)}
    require(abundance(base, policy, files, old_status, catalog))
    assert {path: path.read_bytes() for path in native} == native
    manifest = base / "abundance-set.product.json"
    references = {"votu_catalog@1": {"representatives": [{"votu": "r1"}]}}
    original = verify(manifest, "abundance_set@1", references=references)
    assert original["counts"] == [{"vOTU": "r1", "S1": 3, "S2": 0}]
    assert json.loads(manifest.read_text())["metadata"]["policy"] == policy

    default = tmp_path / "default"
    default.mkdir()
    copies = {role: Path(shutil.copyfile(path, default / path.name)) for role, path in files.items()}
    copied_status = native_record(default / "status.json", state="completed", default_policy=policy)
    require(abundance(default, policy, copies, copied_status, catalog, product=manifest))
    observed = verify(default / manifest.name, "abundance_set@1", references=references)
    assert observed == original
    copies["tpm"].write_text("vOTU\tS1\tS2\nr1\t4\t0\n")
    rejected = abundance(default, policy, copies, copied_status, catalog, product=manifest)
    assert rejected.returncode and "Default matrix bytes differ" in rejected.stderr


def test_abundance_refuses_a_cross_directory_matrix(tmp_path):
    files, status = abundance_fixture(tmp_path / "primary", "primary")
    foreign, _ = abundance_fixture(tmp_path / "strict", "strict")
    catalog = text(tmp_path / "catalog.fna", ">r1\nACGT\n")
    mixed = {**files, "tpm": foreign["tpm"]}
    result = abundance(tmp_path / "primary", "primary", mixed, status, catalog)
    assert result.returncode and "same policy directory" in result.stderr
    assert not (tmp_path / "primary/abundance-set.product.json").exists()


def test_abundance_accepts_a_bound_empty_catalog_and_checks_integral_count_values(tmp_path):
    folder = tmp_path / "primary"
    files, status = abundance_fixture(folder, "primary")
    catalog = text(tmp_path / "catalog.fna", ">r1\nACGT\n")
    files["counts"].write_text("vOTU\tS1\tS2\nr1\t3.500000\t0.000000\n")
    result = abundance(folder, "primary", files, status, catalog)
    assert result.returncode and not (folder / "abundance-set.product.json").exists()
    catalog.write_text("")
    for matrix in files.values():
        matrix.write_text("vOTU\tS1\tS2\n")
    native_record(
        status, state="no_candidates", policy="coverm_primary", samples=["S1", "S2"], reference_sequences=0
    )
    require(abundance(folder, "primary", files, status, catalog))
    record = verify(folder / "abundance-status.product.json", "status@1")[""][0]
    assert record["state"] == "empty_candidates"


def test_only_enabled_abundance_products_are_listed_and_default_is_preferred():
    description = yaml.safe_load((ROOT / "modules/viral_abundance/module.yaml").read_text())
    products = produced_products(
        [description],
        lambda module: True,
        lambda module, path: f"results/{module}/{path}",
        schemas=schema_registry(ROOT / "schemas"),
        settings=lambda module: {"coverm_policies": ["strict"]},
    )
    abundance_sets = {product.name for product in products if product.kind == "abundance_set@1"}
    assert abundance_sets == {
        "viral_abundance.default",
        "viral_abundance.breadth_filtered",
        "viral_abundance.strict",
    }
    assert select_product(products, "abundance_set@1").name == "viral_abundance.default"
    assert (
        select_product(products, "abundance_set@1", name="viral_abundance.strict")
        .files["manifest"]
        .endswith("coverm_strict/abundance-set.product.json")
    )


def test_candidate_identities_require_recorded_hash_and_count_without_reading_sequence_files(tmp_path):
    valid = "2" * 64
    fields = "candidate_id\tsequence_sha256\tparent_id\tregion_start\tregion_end\n"
    sources = [
        text(tmp_path / "S1/sources.tsv", fields + f"candidate\t{valid}\tp1;p2\t1;2\t10;11\n"),
        text(tmp_path / "S2/sources.tsv", fields + f"candidate\t{valid}\tNA\tNA\tNA\n"),
        text(tmp_path / "S3/sources.tsv", fields + "unknown\tNA\tNA\tNA\tNA\n"),
        text(tmp_path / "S4/sources.tsv", fields + f"unknown_count\t{valid}\tNA\tNA\tNA\n"),
    ]
    statuses = [
        native_record(tmp_path / f"{sample}/status.json", state="succeeded", candidate_count=count)
        for sample, count in zip(("S1", "S2", "S3", "S4"), (1, 1, 1, 2), strict=True)
    ]
    native = {path: path.read_bytes() for path in (*sources, *statuses)}
    table = tmp_path / "products/sequence_identity.tsv"
    status = tmp_path / "products/identity_status.json"
    require(
        call(
            "viral_detection",
            "--samples",
            '["S1","S2","S3","S4"]',
            "--sources",
            *sources,
            "--statuses",
            *statuses,
            "--table",
            table,
            "--status",
            status,
            script="publish_identity.py",
        )
    )
    assert {path: path.read_bytes() for path in native} == native
    rows = verify(table, "sequence_identity@1")[""]
    assert [row["sequence_id"] for row in rows] == ["S1:candidate", "S2:candidate"]
    assert all(row["parent_id"] is None and row["sequence_sha256"] == valid for row in rows)
    record = verify(status, "status@1")[""][0]
    assert record["state"] == "unavailable" and record["origin"] == "this_run"
    evidence = json.loads(status.read_text())["samples"]
    assert evidence[0]["unbound_parent_rows"] == 1
    assert evidence[2]["sha_unverified_rows"] == 1
    assert evidence[3]["count_unverified_rows"] == 1
