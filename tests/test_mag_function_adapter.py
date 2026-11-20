"""The typed MAG adapter is a DAG option and retains native and imported result semantics."""

import csv
import json
import shutil
import subprocess
import sys

import pytest

from test_mag_virus_function_counts import MAGS, ROOT, SCRIPT, join_inputs, load, produced, read


def run_join(tmp_path, function, status, selection=None):
    paths = join_inputs(tmp_path)
    out = tmp_path / "join"
    command = [sys.executable, str(SCRIPT), "hosts"]
    for key, path in paths.items():
        command += ["--" + key.replace("_", "-"), str(path)]
    command += ["--function", str(function), "--output", str(out)]
    command += ["--provenance", str(out / "join.provenance.json")]
    if status is not None:
        command += ["--function-status", str(status)]
    if selection is not None:
        command += ["--function-adapter", selection]
    return subprocess.run(command, capture_output=True, text=True), out


def write_rows(path, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


@pytest.mark.parametrize("source", ["native", "legacy-import", "paired-import"])
def test_typed_function_adapter_matches_legacy_bytes(tmp_path, source):
    function, status = produced(tmp_path)
    if source != "native":
        compact = tmp_path / "compacted archive.tsv"
        compact.write_text("mag_id\tdatabase\tannotation\tannotation_type\n")
        with compact.open("a") as handle:
            for row in read(function):
                handle.write(
                    "\t".join(row[key] for key in ("mag_id", "database", "annotation", "annotation_type"))
                    + "\n"
                )
        function = compact
    if source == "legacy-import":
        status = None

    first, out = run_join(tmp_path, function, status)
    assert first.returncode == 0, first.stderr
    expected = {path.name: path.read_bytes() for path in out.iterdir()}
    second, out = run_join(tmp_path, function, status, "typed")
    assert second.returncode == 0, second.stderr
    assert {path.name: path.read_bytes() for path in out.iterdir()} == expected

    observed = {row["mag_id"]: row["function_status"] for row in read(out / "virus_mag_by_sample.tsv")}
    unknown = "no_annotations_or_not_assessed"
    assert observed["mag_nohit"] == ("run_no_hit" if status else unknown)
    assert observed["mag_medium"] == ("not_run" if status else unknown)
    paths = [record["path"] for record in json.loads((out / "join.provenance.json").read_text())["inputs"]]
    assert str(function.resolve()) in paths
    if status is not None:
        assert str(status.resolve()) in paths


def test_typed_status_rejects_a_database_swap_that_legacy_accepts(tmp_path):
    function, status = produced(tmp_path)
    rows = read(status)
    for row in rows:
        if row["mag_id"] == "mag_seed":
            row["database"] = "KOfam" if row["database"] == "eggNOG" else "eggNOG"
    write_rows(status, rows)

    baseline, _ = run_join(tmp_path, function, status)
    assert baseline.returncode == 0, baseline.stderr
    separate = tmp_path / "typed"
    separate.mkdir()
    result, out = run_join(separate, function, status, "typed")
    assert result.returncode != 0
    assert "mag_seed" in result.stderr and "KOfam" in result.stderr
    assert not (out / "join.provenance.json").exists()


@pytest.mark.parametrize(
    ("corruption", "message"),
    [
        ("annotation_type", "Unknown annotation_type"),
        ("database", "blank database or annotation"),
        ("ko_count", "KO count"),
        ("missing_database", "same databases"),
    ],
)
def test_typed_function_adapter_rejects_malformed_pairs(tmp_path, corruption, message):
    function, status = produced(tmp_path)
    if corruption in {"annotation_type", "database"}:
        rows = read(function)
        rows[0][corruption] = "unknown_type" if corruption == "annotation_type" else ""
        write_rows(function, rows)
    else:
        rows = read(status)
        if corruption == "ko_count":
            for row in rows:
                if (row["mag_id"], row["database"]) == ("mag_ko", "eggNOG"):
                    row["ko_count"] = "1"
        else:
            rows = [row for row in rows if (row["mag_id"], row["database"]) != ("mag_medium", "eggNOG")]
        write_rows(status, rows)
    result, out = run_join(tmp_path, function, status, "typed")
    assert result.returncode != 0 and message in result.stderr
    assert not (out / "join.provenance.json").exists()


def test_typed_function_adapter_preserves_a_genuine_no_hit(tmp_path):
    function = tmp_path / "function.tsv"
    function.write_text("mag_id\tdatabase\tannotation\tannotation_type\n")
    status = tmp_path / "status.tsv"
    status.write_text("mag_id\tdatabase\tstate\n" + "".join(f"{m}\tKOfam\trun_no_hit\n" for m in MAGS))
    result, out = run_join(tmp_path, function, status, "typed")
    assert result.returncode == 0, result.stderr
    assert {row["function_status"] for row in read(out / "virus_mag_by_sample.tsv")} == {"run_no_hit"}
    assert not read(out / "mag_function_evidence.tsv")


def test_typed_function_adapter_rejects_a_status_header_with_no_mag_rows(tmp_path):
    function = tmp_path / "function.tsv"
    function.write_text("mag_id\tdatabase\tannotation\tannotation_type\n")
    status = tmp_path / "status.tsv"
    status.write_text("mag_id\tdatabase\tstate\n")
    result, out = run_join(tmp_path, function, status, "typed")
    assert result.returncode != 0 and "has no row for MAG" in result.stderr
    assert not (out / "join.provenance.json").exists()


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake is not installed")
def test_mag_function_adapter_dag_uses_only_the_selected_source_pair():
    pf = load("mag_adapter_plan", ROOT / "scripts/plan_fingerprint.py")
    params = {**pf.ALONE_PARAMETERS["mag_virus_integration"], "function_adapter": "typed"}
    modules = {
        "mag_virus_integration": {"enabled": True, "parameters": params},
        "mag_annotation": {"enabled": True, "parameters": pf.ALONE_PARAMETERS["mag_annotation"]},
    }

    explicit_no_status = pf.fingerprint("mag_adapter_no_status", modules)
    assert explicit_no_status["status"] == "ok", explicit_no_status
    job = next(job for job in explicit_no_status["jobs"] if job["rule"] == "mag_virus_join")
    assert "--function-adapter typed" in job["command"]
    assert "--function-status" not in job["command"]

    params["mag_function_status"] = "mapping.tsv"
    explicit_pair = pf.fingerprint("mag_adapter_explicit_pair", modules)
    assert explicit_pair["status"] == "ok", explicit_pair
    job = next(job for job in explicit_pair["jobs"] if job["rule"] == "mag_virus_join")
    assert "--function-status <PROJECT>/mapping.tsv" in job["command"]
    assert "<PROJECT>/mapping.tsv" in job["input"]
    assert not any(path.endswith("mag_function_status.tsv") for path in job["input"])

    del params["mag_function"]
    refused = pf.fingerprint("mag_adapter_native_mixed", modules)
    assert refused["status"] == "error"
    assert "mag_function_status" in refused["error"]

    del params["mag_function_status"]
    native_pair = pf.fingerprint("mag_adapter_native_pair", modules)
    assert native_pair["status"] == "ok", native_pair
    job = next(job for job in native_pair["jobs"] if job["rule"] == "mag_virus_join")
    assert "--function-adapter typed" in job["command"]
    assert any(path.endswith("mag_function_status.tsv") for path in job["input"])
