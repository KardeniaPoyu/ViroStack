"""Synthetic MAG/host delivery checks; no real bioinformatics tools are run."""

import csv
import importlib.util
import json
import hashlib
import sys
from pathlib import Path
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts/integration"))
sys.path.insert(0, str(ROOT / "workflow/scripts/host"))


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


m = load("mag_deliver", ROOT / "workflow/scripts/integration/mag_deliver.py")
j = load("mag_join", ROOT / "workflow/scripts/integration/integrate_mag_virome.py")
t = load("tool_evidence", ROOT / "workflow/scripts/host/tool_evidence.py")


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def test_long_evidence_and_project_mag_only_join(tmp_path):
    meta = tmp_path / "metadata"
    meta.write_text("sample_id\ns1\n")
    tax = tmp_path / "taxonomy"
    tax.write_text("mag_id\ttaxonomy\ng1\td__Bacteria\n")
    a = tmp_path / "s1" / "abundance.tsv"
    a.parent.mkdir()
    a.write_text("Genome\tRelative Abundance (%)\tMean\ng1.fa\t12\t4\nunmapped\t88\t0\n")
    long = tmp_path / "long.tsv"
    m.abundance([a], long)
    assert rows(long)[0] == {
        "sample_id": "s1",
        "mag_id": "g1.fa",
        "native_metric": "Relative Abundance (%)",
        "value": "12",
    }
    mp = tmp_path / "proteins"
    mp.write_text("protein_id\tmag_id\np1\tg1\n")
    panel = tmp_path / "panel"
    panel.write_text("p1\tK1\t99\t1e-9\n")
    f = tmp_path / "function"
    mags = tmp_path / "orf_mag_set"
    mags.write_text("mag_id\thq_marker_candidate\tannotated\tproteins\ng1\tTrue\ttrue\t1\n")
    orf = tmp_path / "orf_status"
    orf.write_text(
        "status\tproteins\tinterpretation\tmag_set\tmags_in_set\trepresentatives\n"
        "computed\t1\tmarker_quality_candidates_only\trepresentatives_hq_marker_candidate\t1\t1\n"
    )
    m.functions(
        mp, {"panels": {"panel": str(panel)}}, f, mags, orf, tmp_path / "status", tmp_path / "summary"
    )
    assert rows(f)[0]["evidence"] == "protein_similarity"
    native = tmp_path / "native"
    native.mkdir()
    (native / "Host_prediction_to_genus_m90.tsv").write_text("Virus\tHost genus\nv1\tGenusA\n")
    (native / "Host_prediction_to_genome_m90.tsv").write_text("Virus\tHost genome\nv1\tg1.fa\nv1\tother.fa\n")
    record = tmp_path / "record.json"
    record.write_text(
        json.dumps(
            {
                "status": "completed",
                "files": [
                    {"path": str(p), "sha256": hashlib.sha256(p.read_bytes()).hexdigest()}
                    for p in native.iterdir()
                ],
            }
        )
    )
    e = tmp_path / "host.tsv"
    m.hosts([("default", native, record), ("custom", native, record)], e)
    matrix = tmp_path / "matrix.tsv"
    j.mag_matrix(meta, tax, [a], matrix)
    v = tmp_path / "virus"
    v.write_text("sample_id\tvotu\ttpm\ns1\tv1\t8\n")
    out = tmp_path / "join"
    j.host_join(e, matrix, v, tax, f, out)
    assert len(rows(out / "virus_mag_by_sample.tsv")) == 1
    assert len(rows(out / "host_predictions_not_MAG_specific.tsv")) == 3
    assert rows(out / "virus_mag_by_sample.tsv")[0]["mag_id"] == "g1"
    v.write_text("sample_id\tvotu\ttpm\nwrong\tv1\t8\n")
    with pytest.raises(ValueError, match="sample mismatch"):
        j.host_join(e, matrix, v, tax, f, out)


def test_tool_evidence_requires_native_files_and_keeps_best_rank(tmp_path):
    native = tmp_path / "native"
    native.mkdir()
    record = tmp_path / "record"
    record.write_text('{"status":"completed"}')
    with pytest.raises(ValueError, match="missing native"):
        t.collect(native, record, tmp_path / "o", tmp_path / "p")
    w = native / "Wdir"
    w.mkdir()
    (w / "wishparsed.csv").write_text("Virus,Host,WiSHrank,Ll,P-value\nv1,old,2,-9,0.1\nv1,best,1,-3,0.01\n")
    (w / "rafahparsed.csv").write_text(
        "Virus,Host_genus,RaFAH_rank,RaFAH_score,Translated_genus\nv1,h,1,0.9,H\n"
    )
    t.collect(native, record, tmp_path / "o", tmp_path / "p")
    assert rows(tmp_path / "o")[0]["wish_host"] == "best"
    assert len(json.loads((tmp_path / "p").read_text())["inputs"]) == 2


def test_both_host_modes_native_dag(tmp_path):
    import os, shutil, subprocess, yaml

    exe = shutil.which("snakemake")
    if not exe:
        pytest.skip("Snakemake unavailable")
    fixtures = load("dag_fixtures", ROOT / "tests/test_extensions_dag.py")
    cfg = fixtures.make_config(
        tmp_path,
        "host_prediction",
        {"mode": "both", "gtdb_trees": "trees", "tree_manifest": "tree.json", "tool_evidence": True},
    )
    (tmp_path / "trees").mkdir()
    (tmp_path / "tree.json").write_text("{}")
    (tmp_path / "base.json").write_text("{}")
    db = tmp_path / "databases.yaml"
    data = yaml.safe_load(db.read_text())
    data["iphop"]["manifest"] = "base.json"
    db.write_text(yaml.safe_dump(data))
    cmd = [
        exe,
        "-s",
        str(ROOT / "workflow/Snakefile"),
        "--configfile",
        str(cfg),
        "--directory",
        str(tmp_path),
        "--runtime-source-cache-path",
        str(tmp_path / ".cache"),
        "--cores",
        "4",
        "--dry-run",
        "--rerun-triggers",
        "mtime",
    ]
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=90)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "rule host_prediction:" in result.stdout and "rule host_prediction_custom:" in result.stdout
    assert "rule host_tool_evidence:" in result.stdout and "rule host_evidence_long:" in result.stdout


def test_integration_from_external_tables_native_dag(tmp_path):
    import shutil, subprocess

    exe = shutil.which("snakemake")
    if not exe:
        pytest.skip("Snakemake unavailable")
    fixtures = load("dag_fixtures_integration", ROOT / "tests/test_extensions_dag.py")
    a = tmp_path / "s1"
    a.mkdir()
    (a / "abundance.tsv").write_text("Genome\tRelative Abundance (%)\n")
    for name in ("metadata.tsv", "taxonomy.tsv", "virus.tsv", "host.tsv", "function.tsv"):
        (tmp_path / name).write_text("header\n")
    params = {
        "metadata": "metadata.tsv",
        "taxonomy": "taxonomy.tsv",
        "virus_abundance": "virus.tsv",
        "host_evidence": "host.tsv",
        "mag_function": "function.tsv",
        "mag_abundance": ["s1/abundance.tsv"],
    }
    cfg = fixtures.make_config(tmp_path, "mag_virus_integration", params)
    cmd = [
        exe,
        "-s",
        str(ROOT / "workflow/Snakefile"),
        "--configfile",
        str(cfg),
        "--directory",
        str(tmp_path),
        "--runtime-source-cache-path",
        str(tmp_path / ".cache"),
        "--cores",
        "4",
        "--dry-run",
        "--rerun-triggers",
        "mtime",
    ]
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=90)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "rule mag_virus_matrix:" in result.stdout and "rule mag_virus_join:" in result.stdout
    assert "rule host_prediction:" not in result.stdout and "rule mag_abundance_sample:" not in result.stdout


def test_integration_cli_records_input_hashes(tmp_path):
    import subprocess

    meta = tmp_path / "meta"
    meta.write_text("sample_id\ns1\n")
    tax = tmp_path / "tax"
    tax.write_text("mag_id\ttaxonomy\ng1\tbacteria\n")
    ab = tmp_path / "s1/abundance.tsv"
    ab.parent.mkdir()
    ab.write_text("Genome\tRelative Abundance (%)\ng1\t10\n")
    output = tmp_path / "mag_matrix.tsv"
    prov = tmp_path / "matrix.provenance.json"
    result = subprocess.run(
        [
            sys.executable,
            str(ROOT / "workflow/scripts/integration/integrate_mag_virome.py"),
            "matrix",
            "--metadata",
            str(meta),
            "--taxonomy",
            str(tax),
            "--abundance",
            str(ab),
            "--output",
            str(output),
            "--provenance",
            str(prov),
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    assert len(json.loads(prov.read_text())["inputs"]) == 3
    assert rows(output)[0]["s1"] == "10.0"


def test_integration_native_dag_executes_with_external_fixture(tmp_path):
    """Run the tiny external-table integration with a prebuilt core environment."""
    import os, platform, shutil, subprocess

    if platform.system() != "Linux" or platform.machine() not in ("x86_64", "AMD64"):
        pytest.skip("Scientific DAG execution is restricted to Linux x86_64")
    exe = shutil.which("snakemake")
    if not exe:
        pytest.skip("Snakemake unavailable")
    env_root = os.environ.get("VIROME_TEST_CONDA_PREFIX")
    if not env_root:
        pytest.skip(
            "Linux integration requires explicit VIROME_TEST_CONDA_PREFIX with a completed core-python environment"
        )
    env_root = Path(env_root).resolve()
    assert env_root.is_dir(), f"Conda prefix is missing: {env_root}"
    fixtures = load("dag_fixtures_execute", ROOT / "tests/test_extensions_dag.py")
    a = tmp_path / "s1"
    a.mkdir()
    (a / "abundance.tsv").write_text("Genome\tRelative Abundance (%)\ng1\t10\n")
    (tmp_path / "metadata.tsv").write_text("sample_id\ns1\n")
    (tmp_path / "taxonomy.tsv").write_text("mag_id\ttaxonomy\ng1\tbacteria\n")
    (tmp_path / "virus.tsv").write_text("sample_id\tvotu\ttpm\ns1\tv1\t3\n")
    (tmp_path / "host.tsv").write_text(
        'virus_id\tdatabase_mode\tnative_prediction\nv1\tcustom_MAG_genome\t{"Host genome":"g1"}\n'
    )
    (tmp_path / "function.tsv").write_text(
        "mag_id\tdatabase\tannotation\tannotation_type\ng1\teggNOG\tK00001\tKEGG_KO\n"
    )
    params = {
        "metadata": "metadata.tsv",
        "taxonomy": "taxonomy.tsv",
        "virus_abundance": "virus.tsv",
        "host_evidence": "host.tsv",
        "mag_function": "function.tsv",
        "mag_abundance": ["s1/abundance.tsv"],
    }
    cfg = fixtures.make_config(tmp_path, "mag_virus_integration", params)
    release_result = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/pipeline.py"),
            "release",
            "--output",
            str(tmp_path / "releases"),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    release = Path(release_result.stdout.strip()).resolve()
    assert (release / "release.json").is_file()
    snapshot_result = subprocess.run(
        [sys.executable, str(release / "scripts/pipeline.py"), "snapshot", "--config", str(cfg)],
        capture_output=True,
        text=True,
        check=True,
    )
    snapshot = Path(snapshot_result.stdout.strip()).resolve()
    assert snapshot.is_file()
    inspection = tmp_path / "env-inspection"
    inspection.mkdir()
    native = [
        exe,
        "-s",
        str(release / "workflow/Snakefile"),
        "--configfile",
        str(snapshot),
        "--cores",
        "1",
        "--software-deployment-method",
        "conda",
        "--conda-prefix",
        str(env_root),
    ]
    listed = subprocess.run(
        [
            *native,
            "--directory",
            str(inspection),
            "--runtime-source-cache-path",
            str(inspection / ".cache"),
            "--list-conda-envs",
        ],
        capture_output=True,
        text=True,
        timeout=90,
    )
    assert listed.returncode == 0, listed.stdout + listed.stderr
    lines = [line.split("\t") for line in listed.stdout.splitlines() if line]
    assert len(lines) == 2 and lines[0] == ["environment", "container", "location"], listed.stdout
    source_yaml, container, location = lines[1]

    def listed_path(value):
        path = Path(value)
        return (path if path.is_absolute() else inspection / path).resolve()

    selected = listed_path(location)
    assert not container and listed_path(source_yaml) == release / "workflow/envs/core-python.yaml"
    assert selected.parent == env_root and selected.is_dir() and not selected.is_symlink()
    sidecar = env_root / (selected.name + ".yaml")
    marker = env_root / (selected.name + ".env_setup_done")
    assert (
        sidecar.is_file()
        and not sidecar.is_symlink()
        and sidecar.read_bytes() == (release / "workflow/envs/core-python.yaml").read_bytes()
    )
    assert marker.is_file() and not marker.is_symlink() and marker.stat().st_size == 0
    run = tmp_path / "runs/one"
    cmd = [
        *native,
        "--directory",
        str(run),
        "--runtime-source-cache-path",
        str(run / ".snakemake/source-cache"),
        "--rerun-triggers",
        "mtime",
    ]
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=90)
    assert result.returncode == 0, result.stdout + result.stderr
    matches = list(run.glob("**/virus_mag_by_sample.tsv"))
    assert len(matches) == 1 and rows(matches[0])[0]["mag_id"] == "g1"
    assert (matches[0].parent / "join.provenance.json").is_file()
