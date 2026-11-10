"""Explicit sample bindings and native tool join contracts with synthetic fixtures."""

import importlib.util
import json
import shutil
import subprocess
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location(
    "profile_merge", ROOT / "workflow/scripts/microbial/profile_merge.py"
)
merge = importlib.util.module_from_spec(spec)
spec.loader.exec_module(merge)


def status(path, sample, state="completed"):
    path.write_text(json.dumps({"schema_version": 1, "sample": sample, "status": state}))
    return path


def test_metaphlan_merge_passes_only_declared_profiles(tmp_path, monkeypatch):
    a, b = tmp_path / "A.tsv", tmp_path / "B.tsv"
    a.write_text("clade\t1\n")
    b.write_text("clade\t2\n")
    stale = tmp_path / "stale.profile.tsv"
    stale.write_text("unrelated\n")
    statuses = [status(tmp_path / "a.json", "A"), status(tmp_path / "b.json", "B", "no_species_detected")]
    commands = []

    def run(cmd, **kw):
        commands.append(cmd)
        Path(cmd[cmd.index("-o") + 1]).write_text("clade\tA\tB\nclade\t1\t2\n")
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(merge.subprocess, "run", run)
    output = tmp_path / "out" / "merged.tsv"
    merge.metaphlan(["B", "A"], [b, a], statuses[::-1], output)
    assert commands[0][0] == "merge_metaphlan_tables.py"
    assert commands[0][-2:] == [str(a), str(b)] and str(stale) not in commands[0]
    assert output.read_text().endswith("clade\t1\t2\n")
    statuses[0].write_text(json.dumps({"status": "failed", "sample": "A"}))
    with pytest.raises(ValueError, match="Invalid completed status"):
        merge.metaphlan(["A", "B"], [a, b], statuses, output)


def make_humann(tmp_path):
    mapping = {
        "genefamilies": ("# Gene Family", "_Abundance-RPKs"),
        "pathabundance": ("# Pathway", "_Abundance"),
        "pathcoverage": ("# Pathway", "_Coverage"),
    }
    results = {k: [] for k in mapping}
    statuses = []
    for sample in ("B", "A"):
        d = tmp_path / sample
        d.mkdir()
        statuses.append(status(d / "status.json", sample))
        for kind, (header, suffix) in mapping.items():
            p = d / f"{sample}_{kind}.tsv"
            p.write_text(f"{header}\t{sample}{suffix}\nfeature|taxon\t1.25\n")
            results[kind].append(p)
    return mapping, statuses, results


def test_humann_join_isolated_selected_sources_and_no_renormalization(tmp_path, monkeypatch):
    mapping, statuses, sources = make_humann(tmp_path)
    calls = []

    def run(cmd, **kw):
        calls.append(cmd)
        kind = cmd[cmd.index("--file_name") + 1]
        stage = Path(cmd[cmd.index("--input") + 1])
        assert sorted(p.name for p in stage.iterdir()) == ["A", "B"]
        assert all((stage / s / f"{s}_{kind}.tsv").is_symlink() for s in ("A", "B"))
        header, suffix = mapping[kind]
        Path(cmd[cmd.index("--output") + 1]).write_text(
            f"{header}\tA{suffix}\tB{suffix}\nfeature|taxon\t1.25\t1.25\n"
        )
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(merge.subprocess, "run", run)
    out = tmp_path / "out"
    merge.humann(
        ["B", "A"], statuses, sources["genefamilies"], sources["pathabundance"], sources["pathcoverage"], out
    )
    assert len(calls) == 3 and all(
        c[0] == "humann_join_tables" and "--search-subdirectories" in c for c in calls
    )
    assert (out / "genefamilies_joined.tsv").read_text().endswith("feature|taxon\t1.25\t1.25\n")
    with pytest.raises(FileExistsError):
        merge.humann(
            ["B", "A"],
            statuses,
            sources["genefamilies"],
            sources["pathabundance"],
            sources["pathcoverage"],
            out,
        )


def test_humann_rejects_wrong_sample_header_and_incomplete_join(tmp_path, monkeypatch):
    mapping, statuses, sources = make_humann(tmp_path)
    out = tmp_path / "out"
    sources["pathcoverage"][0].write_text("# Pathway\twrong_Coverage\nfeature\t1\n")
    with pytest.raises(ValueError, match="source header"):
        merge.humann(
            ["B", "A"],
            statuses,
            sources["genefamilies"],
            sources["pathabundance"],
            sources["pathcoverage"],
            out,
        )
    assert not (out / "pathcoverage_joined.tsv").exists()
    sources["pathcoverage"][0].write_text("# Pathway\tB_Coverage\nfeature\t1\n")

    def run(cmd, **kw):
        kind = cmd[cmd.index("--file_name") + 1]
        header, suffix = mapping[kind]
        Path(cmd[cmd.index("--output") + 1]).write_text(f"{header}\tA{suffix}\tB{suffix}\nfeature\t1\n")
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(merge.subprocess, "run", run)
    with pytest.raises(ValueError, match="Malformed HUMAnN joined"):
        merge.humann(
            ["B", "A"],
            statuses,
            sources["genefamilies"],
            sources["pathabundance"],
            sources["pathcoverage"],
            out,
        )
    assert not list(out.glob("*_joined.tsv"))


SNAKEMAKE = shutil.which("snakemake")


@pytest.mark.skipif(not SNAKEMAKE, reason="Snakemake unavailable")
@pytest.mark.parametrize("tool", ["metaphlan", "humann"])
def test_merge_dag_only_for_selected_tool(tmp_path, tool):
    (tmp_path / "samples.tsv").write_text("sample\tread1\tread2\na\ta1.fq\ta2.fq\nb\tb1.fq\tb2.fq\n")
    for sample in ("a", "b"):
        for mate in (1, 2):
            (tmp_path / f"{sample}{mate}.fq").write_text("@r\nACGT\n+\nIIII\n")
    db = {}
    for name in ("metaphlan", "humann_nucleotide", "humann_protein"):
        (tmp_path / name).mkdir()
        db[name] = {"path": name, "version": "fixture"}
    (tmp_path / "db.yaml").write_text(yaml.safe_dump(db))
    cfg = {
        "schema_version": 1,
        "defaults_contract": 2,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "run": {"directory": "runs/one"},
        "databases": "db.yaml",
        "modules": {
            "microbial_profiles": {
                "enabled": True,
                "parameters": {"tools": {tool: True}, "metaphlan_index": "fixture"},
            }
        },
    }
    c = tmp_path / "config.yaml"
    c.write_text(yaml.safe_dump(cfg))
    cmd = [
        SNAKEMAKE,
        "-s",
        str(ROOT / "workflow/Snakefile"),
        "--configfile",
        str(c),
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
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=90)
    assert result.returncode == 0, result.stdout + result.stderr
    assert f"rule microbial_{tool}_merge:" in result.stdout
    other = "humann" if tool == "metaphlan" else "metaphlan"
    assert f"rule microbial_{other}_merge:" not in result.stdout
