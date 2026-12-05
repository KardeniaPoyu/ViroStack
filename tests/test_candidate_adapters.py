"""The named input adapter keeps the legacy merge contract for the existing FASTA and TSV inputs."""

import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

import pytest
import yaml
from planned_shell import execute

SCRIPT = Path(__file__).resolve().parents[1] / "workflow/scripts/catalogs/merge_candidates.py"
FILES = ("candidates.fna", "sources.tsv", "status.json")
FULL = "ACGTACAG"
PART = "CGTACA"


def invoke(out, assembly, options):
    return subprocess.run(
        [
            sys.executable,
            SCRIPT,
            "--assembly",
            assembly,
            "--min-length",
            "8",
            *options,
            "--output-fasta",
            out / FILES[0],
            "--provenance",
            out / FILES[1],
            "--status",
            out / FILES[2],
        ],
        capture_output=True,
        text=True,
    )


def read_report(out):
    with (out / "sources.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    return rows, json.loads((out / "status.json").read_text())


@pytest.mark.parametrize("shape", ["same", "trimmed", "empty"])
def test_legacy_and_named_callers_write_the_same_bytes(tmp_path, shape):
    assembly = tmp_path / "assembly.fna"
    assembly.write_text(f">a\n{FULL}\n>b\nGAATCCGA\n")
    vibrant = tmp_path / "caller a.fna"
    virsorter = tmp_path / "caller=b.fna"
    dvf = tmp_path / "scores.tsv"
    vibrant.write_text({"same": f">a\n{FULL}\n", "trimmed": ">b_fragment_1\nAATCC\n", "empty": ""}[shape])
    virsorter.write_text(
        {"same": f">a||full\n{FULL}\n", "trimmed": f">a||full\n{PART}\n", "empty": ""}[shape]
    )
    hit = "" if shape == "empty" else "a\t8\t0.7\t0.05\n"
    dvf.write_text("name\tlen\tscore\tpvalue\n" + hit)
    before, after = tmp_path / "legacy", tmp_path / "named"
    legacy = invoke(
        before, assembly, ["--vibrant", vibrant, "--virsorter2", virsorter, "--dvf-predictions", dvf]
    )
    assert legacy.returncode == 0, legacy.stderr
    named = invoke(
        after,
        assembly,
        [
            "--caller",
            f"deepvirfinder={dvf}",
            "--caller",
            f"virsorter2={virsorter}",
            "--caller",
            f"vibrant={vibrant}",
        ],
    )
    assert named.returncode == 0, named.stderr
    assert all((before / name).read_bytes() == (after / name).read_bytes() for name in FILES)

    rows, status = read_report(after)
    assert status["tools"] == ["VIBRANT", "VirSorter2", "DeepVirFinder"]
    if shape == "same":
        (row,) = rows
        assert status["candidate_count"] == 1
        assert row["source_tools"] == "VIBRANT,VirSorter2,DeepVirFinder"
        assert (row["exact_tool_count"], row["overlap_tool_count"]) == ("3", "3")
        assert (row["parent_id"], row["region_start"], row["region_end"]) == ("a", "1", "8")
        assert row["sequence_sha256"] == hashlib.sha256(FULL.encode()).hexdigest()
    elif shape == "trimmed":
        assert status["candidate_count"] == 3
        assert [(r["parent_id"], r["region_start"], r["region_end"]) for r in rows] == [
            ("b", "2", "6"),
            ("a", "2", "7"),
            ("a", "1", "8"),
        ]
        assert [r["exact_tool_count"] for r in rows] == ["1", "1", "1"]
        assert [r["overlap_tool_count"] for r in rows] == ["1", "2", "2"]
    else:
        assert rows == [] and status["candidate_count"] == 0 and status["state"] == "empty_candidates"


def test_an_explicit_genomad_fasta_adds_one_vote_to_the_same_sequence(tmp_path):
    assembly = tmp_path / "assembly.fna"
    assembly.write_text(f">a\n{FULL}\n")
    out = tmp_path / "result"
    cp = invoke(out, assembly, ["--caller", f"genomad={assembly}", "--caller", f"vibrant={assembly}"])
    assert cp.returncode == 0, cp.stderr
    rows, status = read_report(out)
    (row,) = rows
    assert status["candidate_count"] == 1 and status["tools"] == ["VIBRANT", "geNomad"]
    assert row["source_tools"] == "VIBRANT,geNomad"
    assert (row["exact_tool_count"], row["overlap_tool_count"]) == ("2", "2")
    assert (row["parent_id"], row["region_start"], row["region_end"]) == ("a", "1", "8")
    assert row["sequence_sha256"] == hashlib.sha256(FULL.encode()).hexdigest()


@pytest.mark.parametrize(
    "options, message",
    [
        (["--caller", "unknown=x"], "unknown caller"),
        (["--caller", "vibrant=x", "--caller", "vibrant=y"], "caller listed twice"),
        (["--caller", "vibrant"], "NAME=PATH"),
        (["--caller", "vibrant="], "NAME=PATH"),
        (["--caller", "vibrant=x", "--virsorter2", "other"], "legacy caller flags"),
    ],
)
def test_invalid_named_input_fails_before_publishing(tmp_path, options, message):
    out = tmp_path / "result"
    cp = invoke(out, tmp_path / "unused.fna", options)
    assert cp.returncode == 2 and message in cp.stderr
    assert not out.exists()


def imported_source(project, sequence=FULL, state="completed"):
    assembly = project / "sample contigs.fna"
    assembly.write_text(f">a\n{FULL}\n")
    calls = project / "called contigs.fa"
    calls.write_text(f">a\n{sequence}\n" if sequence else "")
    manifest = project / "source.json"
    manifest.write_text(
        json.dumps(
            {
                "schema_version": 1,
                "tool_version": "fixture",
                "samples": {
                    "S1": {
                        "assembly_sha256": hashlib.sha256(assembly.read_bytes()).hexdigest(),
                        "path": calls.name,
                        "sha256": hashlib.sha256(calls.read_bytes()).hexdigest(),
                        "state": state,
                    }
                },
            }
        )
    )
    return assembly, calls, manifest


@pytest.mark.parametrize(
    "sequence,state,pattern",
    [("ACGT", "completed", "differs from its assembly"), ("", "completed", "recorded result state")],
)
def test_geNomad_import_rejects_same_id_region_and_false_success(tmp_path, sequence, state, pattern):
    assembly, calls, manifest = imported_source(tmp_path, sequence, state)
    out = tmp_path / "result"
    result = invoke(
        out, assembly, ["--caller", f"genomad={calls}", "--genomad-receipt", str(manifest), "--sample", "S1"]
    )
    assert result.returncode and pattern in result.stderr
    assert not out.exists()


def test_dvf_missing_passing_assembly_record_is_an_error(tmp_path):
    assembly, _, _ = imported_source(tmp_path)
    scores = tmp_path / "scores.tsv"
    scores.write_text("name\tlen\tscore\tpvalue\nmissing\t8\t0.7\t0.05\n")
    out = tmp_path / "result"
    result = invoke(out, assembly, ["--caller", f"deepvirfinder={scores}"])
    assert result.returncode and "absent from assembly" in result.stderr
    assert not out.exists()


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake controller unavailable")
def test_geNomad_import_runs_from_normal_config_without_tool_database(tmp_path):
    assembly, calls, manifest = imported_source(tmp_path)
    (tmp_path / "samples.tsv").write_text(f"sample\tcontigs\nS1\t{assembly.name}\n")
    config = tmp_path / "config.yaml"
    config.write_text(
        yaml.safe_dump(
            {
                "schema_version": 1,
                "project": {"root": str(tmp_path), "id": "candidate-fixture"},
                "assay": "metagenome",
                "samples": "samples.tsv",
                "run": {"directory": "runs/one"},
                "modules": {
                    "viral_detection": {
                        "enabled": True,
                        "parameters": {"genomad_candidate_import": manifest.name},
                    }
                },
            }
        )
    )
    root = SCRIPT.parents[3]
    command = [sys.executable, str(root / "scripts/pipeline.py")]
    for step in ("check", "plan"):
        cp = subprocess.run(
            [*command, step, "--config", str(config), *(["--cores", "1"] if step != "check" else [])],
            capture_output=True,
            text=True,
            timeout=90,
        )
        assert cp.returncode == 0, cp.stdout + cp.stderr
        if step == "plan":
            assert "merge_viral_candidates" in cp.stdout and "rule viral_caller:" not in cp.stdout
            assert calls.name in cp.stdout and manifest.name in cp.stdout
            execute(cp.stdout, "merge_viral_candidates", tmp_path)
    rows, evidence = read_report(tmp_path / "runs/one/results/viral_detection/S1")
    assert evidence["imported_callers"]["genomad"]["tool_version"] == "fixture"
    assert rows[0]["source_tools"] == "geNomad" and rows[0]["exact_tool_count"] == "1"
