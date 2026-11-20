"""Adapter behavior and native DAG tests using synthetic inputs, not tool acceptance."""

import csv
import importlib.util
import os
import shutil
import subprocess
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "reference_tools", ROOT / "workflow/scripts/extensions/reference_tools.py"
)
ref = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(ref)


def test_ictv_left_join_uses_explicit_keys_and_lists_every_match(tmp_path):
    left, right, out = (tmp_path / x for x in ("left.tsv", "right.tsv", "out.tsv"))
    left.write_text("name\tvalue\na\t1\nb\t2\n")
    right.write_text("accession\ttaxon\na\tone\na\ttwo\n")
    ref.join(left, right, "name", "accession", out)
    with out.open() as f:
        rows = list(csv.reader(f, delimiter="\t"))
    assert rows == [
        [
            "name",
            "value",
            "ictv__accession",
            "ictv__taxon",
            "ictv_match",
            "ictv_match_count",
            "ictv_matched_accession",
        ],
        ["a", "1", "a", "one", "exact", "2", "a"],
        ["a", "1", "a", "two", "exact", "2", "a"],
        ["b", "2", "", "", "none", "0", ""],
    ]
    with pytest.raises(ValueError):
        ref.join(left, right, "missing", "accession", out)


def test_faprotax_invokes_declared_inputs(tmp_path, monkeypatch):
    db = tmp_path / "db"
    db.mkdir()
    (db / "collapse_table.py").write_text("")
    (db / "FAPROTAX.txt").write_text("")
    taxonomy = tmp_path / "table.tsv"
    taxonomy.write_text("taxonomy\tsample\na\t1\n")
    calls = []

    def run(cmd, **kwargs):
        calls.append(cmd)
        Path(cmd[cmd.index("-o") + 1]).write_text("guild\tvalue\n")
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(ref.subprocess, "run", run)
    output = tmp_path / "out.tsv"
    ref.faprotax(taxonomy, db, "taxonomy", output, db / "collapse_table.py")
    assert output.read_text() == "guild\tvalue\n"
    assert calls[0][:5] == [
        "python",
        str(db / "collapse_table.py"),
        "-i",
        str(taxonomy),
        "-o",
    ]
    assert calls[0][6:] == [
        "-g",
        str(db / "FAPROTAX.txt"),
        "-d",
        "taxonomy",
    ]
    assert Path(calls[0][5]) != output


def test_faprotax_retry_does_not_accept_a_previous_attempts_table(tmp_path, monkeypatch):
    taxonomy = tmp_path / "taxonomy.tsv"
    taxonomy.write_text("taxonomy\tsample\na\t1\n")
    (tmp_path / "FAPROTAX.txt").write_text("demo\n")
    script = tmp_path / "collapse_table.py"
    script.touch()
    output = tmp_path / "guilds.tsv"
    output.write_text("old table\n")
    monkeypatch.setattr(ref.subprocess, "run", lambda *args, **kwargs: None)
    with pytest.raises(ValueError, match="produced no table"):
        ref.faprotax(taxonomy, tmp_path, "taxonomy", output, script)
    assert output.read_text() == "old table\n"


def test_refseq_empty_query_reports_no_sequences(tmp_path):
    # Existing migrated DIAMOND helper differs from the source, which failed on empty input.
    query = tmp_path / "empty.faa"
    query.write_text("")
    output = tmp_path / "hits.tsv"
    status = tmp_path / "status.tsv"
    script = ROOT / "workflow/scripts/extensions/run_diamond_panel.py"
    result = subprocess.run(
        [
            os.sys.executable,
            str(script),
            "--query",
            str(query),
            "--database",
            str(tmp_path / "absent"),
            "--output",
            str(output),
            "--status",
            str(status),
            "--database-id",
            "refseq_viral",
            "--threads",
            "1",
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    assert output.is_file() and not output.read_text()
    assert status.read_text().splitlines()[1].split("\t")[2] == "no_query_sequences"


SNAKEMAKE = shutil.which("snakemake")


@pytest.mark.skipif(not SNAKEMAKE, reason="Snakemake unavailable")
@pytest.mark.parametrize(
    "tool,extra",
    [
        ("envhogdb_mmseqs", {}),
        ("refseq_viral", {}),
        ("ictv_join", {"taxonomy_table": "taxonomy.tsv", "join_key_left": "name", "join_key_right": "name"}),
        ("faprotax", {"taxonomy_table": "taxonomy.tsv"}),
    ],
)
def test_isolated_native_dryrun(tmp_path, tool, extra):
    (tmp_path / "samples.tsv").write_text("sample\ns\n")
    (tmp_path / "proteins.faa").write_text(">v\nMAA\n")
    (tmp_path / "taxonomy.tsv").write_text("name\na\n")
    (tmp_path / "report.tsv").write_text("report\n")
    (tmp_path / "reports.tsv").write_text("sample\treport\ns\treport.tsv\n")
    names = ["envhogdb_mmseqs", "refseq_viral", "ictv_tsv", "faprotax"]
    db = {n: {"path": "taxonomy.tsv" if n == "ictv_tsv" else n, "version": "fixture"} for n in names}
    (tmp_path / "databases.yaml").write_text(yaml.safe_dump(db))
    config = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "run": {"directory": "runs/one"},
        "databases": "databases.yaml",
        "inputs": {"proteins": "proteins.faa"},
        "modules": {
            "reference_annotation": {"enabled": True, "parameters": {tool: {"enabled": True, **extra}}}
        },
    }
    path = tmp_path / "config.yaml"
    path.write_text(yaml.safe_dump(config))
    command = [
        SNAKEMAKE,
        "-s",
        str(ROOT / "workflow/Snakefile"),
        "--configfile",
        str(path),
        "--directory",
        str(tmp_path),
        "--runtime-source-cache-path",
        str(tmp_path / "cache"),
        "--cores",
        "2",
        "--dry-run",
        "--rerun-triggers",
        "mtime",
    ]
    result = subprocess.run(command, capture_output=True, text=True, env=os.environ.copy(), timeout=90)
    assert result.returncode == 0, result.stdout + result.stderr
    expected = {
        "envhogdb_mmseqs": "envhog",
        "refseq_viral": "refseq",
        "ictv_join": "ictv_join",
        "faprotax": "faprotax",
    }
    assert "reference_" + expected[tool] in result.stdout
    for other in set(expected.values()) - {expected[tool]}:
        assert "rule reference_" + other + ":" not in result.stdout


@pytest.mark.skipif(not SNAKEMAKE, reason="Snakemake unavailable")
def test_disabled_module_exposes_no_runnable_rules(tmp_path):
    (tmp_path / "samples.tsv").write_text("sample\tread1\tread2\ns\tr1.fq\tr2.fq\n")
    for name in ("r1.fq", "r2.fq"):
        (tmp_path / name).write_text("@r\nACGT\n+\nIIII\n")
    config = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "run": {"directory": "runs/one"},
        "modules": {
            "qc": {"enabled": True},
            "reference_annotation": {"enabled": False, "parameters": {"envhogdb_mmseqs": {"enabled": True}}},
        },
    }
    path = tmp_path / "config.yaml"
    path.write_text(yaml.safe_dump(config))
    command = [
        SNAKEMAKE,
        "-s",
        str(ROOT / "workflow/Snakefile"),
        "--configfile",
        str(path),
        "--directory",
        str(tmp_path),
        "--runtime-source-cache-path",
        str(tmp_path / "cache"),
        "--list-rules",
    ]
    result = subprocess.run(command, capture_output=True, text=True, timeout=90)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "reference_envhog" not in result.stdout


def test_faprotax_rejects_biom_before_invoking_tool(tmp_path, monkeypatch):
    db = tmp_path / "db"
    db.mkdir()
    (db / "FAPROTAX.txt").write_text("x")
    called = []
    monkeypatch.setattr(ref.subprocess, "run", lambda *a, **k: called.append(a))
    for name, content in [
        ("input.biom", b"{}"),
        ("input.tsv", b"\x89HDF\r\n\x1a\n"),
        ("json.tsv", b'{"rows":[]}'),
    ]:
        path = tmp_path / name
        path.write_bytes(content)
        with pytest.raises(ValueError, match="TSV"):
            ref.faprotax(path, db, "taxonomy", tmp_path / "out.tsv")
    assert called == []
