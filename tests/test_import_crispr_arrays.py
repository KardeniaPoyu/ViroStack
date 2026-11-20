"""Reuse archived MinCED data only for the recorded sample, assembly and method."""

import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow/scripts"
IMPORT = SCRIPTS / "extensions/import_crispr_arrays.py"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fixture(tmp_path, *, style="minced_raw", empty=False):
    assembly = tmp_path / "contigs.fa"
    spacers = tmp_path / "archive.fa"
    arrays = tmp_path / "archive.gff"
    assembly.write_text(">contig\nACGTACGT\n")
    prefix = "S1|" if style == "sample_prefix" else ""
    spacers.write_text("" if empty else f">{prefix}contig_spacer_1\nACGT\n")
    arrays.write_text("##gff-version 3\n")
    manifest = tmp_path / "arrays.json"
    manifest.write_text(
        json.dumps(
            {
                "schema_version": 1,
                "samples": {
                    "S1": {
                        "assembly_sha256": digest(assembly),
                        "minced_version": "fixture",
                        "min_repeats": 3,
                        "spacer_id_style": style,
                        "spacers": {"path": spacers.name, "sha256": digest(spacers)},
                        "arrays": {"path": arrays.name, "sha256": digest(arrays)},
                    }
                },
            }
        )
    )
    return assembly, spacers, arrays, manifest


def invoke(root, files, *, repeats=3):
    assembly, spacers, arrays, manifest = files
    return subprocess.run(
        [
            sys.executable,
            str(IMPORT),
            "--assembly",
            str(assembly),
            "--spacers",
            str(spacers),
            "--arrays",
            str(arrays),
            "--manifest",
            str(manifest),
            "--sample",
            "S1",
            "--min-repeats",
            str(repeats),
            "--output",
            str(root),
        ],
        capture_output=True,
        text=True,
    )


@pytest.mark.parametrize(
    "style,empty", [("minced_raw", False), ("sample_prefix", False), ("minced_raw", True)]
)
def test_archived_arrays_publish_count_and_correct_spacer_ids(tmp_path, style, empty):
    files = fixture(tmp_path, style=style, empty=empty)
    out = tmp_path / "out"
    result = invoke(out, files)
    assert result.returncode == 0, result.stderr
    assert (out / "spacers.fna").read_text() == ("" if empty else ">S1|contig_spacer_1\nACGT\n")
    assert (out / "arrays.gff").read_bytes() == files[2].read_bytes()
    status = json.loads((out / "status.json").read_text())
    assert status["spacers"] == (0 if empty else 1)
    assert status["assembly_sha256"] == digest(files[0])
    assert status["origin"] == "imported_minced"


@pytest.mark.parametrize(
    "case, message",
    [
        ("assembly", "Assembly SHA-256"),
        ("spacers", "recorded output SHA-256"),
        ("repeats", "min_repeats differs"),
        ("other-path", "paths differ"),
    ],
)
def test_hash_or_method_change_leaves_no_imported_state(tmp_path, case, message):
    files = list(fixture(tmp_path))
    repeats = 3
    if case == "assembly":
        files[0].write_text(">contig\nTCGTACGT\n")
    elif case == "spacers":
        files[1].write_text(">contig_spacer_1\nTCGT\n")
    elif case == "other-path":
        copy = tmp_path / "different-path.fa"
        copy.write_bytes(files[1].read_bytes())
        files[1] = copy
    else:
        repeats = 4
    out = tmp_path / "out"
    result = invoke(out, files, repeats=repeats)
    assert result.returncode == 2 and message in result.stderr
    assert not out.exists()


def test_two_archived_roles_must_be_distinct_and_gff_must_match_its_format(tmp_path):
    files = list(fixture(tmp_path))
    manifest = files[3]
    snapshot = json.loads(manifest.read_text())
    record = snapshot["samples"]["S1"]
    gff_record = record["arrays"].copy()
    record["arrays"] = record["spacers"]
    manifest.write_text(json.dumps(snapshot))
    result = invoke(tmp_path / "out", (files[0], files[1], files[1], manifest))
    assert result.returncode == 2 and "distinct" in result.stderr

    files[2].write_text(files[1].read_text())
    record["arrays"] = {**gff_record, "sha256": digest(files[2])}
    manifest.write_text(json.dumps(snapshot))
    result = invoke(tmp_path / "out", files)
    assert result.returncode == 2 and "GFF" in result.stderr
    assert not (tmp_path / "out").exists()


def test_output_cannot_overlap_archive_or_follow_symlinks(tmp_path):
    files = fixture(tmp_path)
    before = files[1].read_bytes()
    result = invoke(tmp_path, files)
    assert result.returncode == 2 and "overlaps" in result.stderr
    output = tmp_path / "out"
    output.mkdir()
    (output / "spacers.fna").symlink_to(files[1])
    result = invoke(output, files)
    assert result.returncode == 2 and "Symlinks" in result.stderr
    assert files[1].read_bytes() == before
    assert not (output / "status.json").exists()


def write_plan_fixture(tmp_path, imported):
    assembly, spacers, arrays, manifest = fixture(tmp_path)
    (tmp_path / "samples.tsv").write_text(f"sample\tcontigs\nS1\t{assembly.name}\n")
    (tmp_path / "catalog.fna").write_text(">v1\nACGT\n")
    cfg = tmp_path / "config.yaml"
    cfg.write_text(
        yaml.safe_dump(
            {
                "schema_version": 1,
                "project": {"id": "arrays", "root": str(tmp_path)},
                "assay": "metagenome",
                "samples": "samples.tsv",
                "run": {"directory": "runs/arrays"},
                "inputs": {"viral_catalog": "catalog.fna"},
                "modules": {
                    "crispr": {
                        "enabled": True,
                        "parameters": {
                            "import_arrays": manifest.name if imported else None,
                        },
                    }
                },
            }
        )
    )
    return cfg, (manifest, assembly, spacers, arrays)


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake not installed")
@pytest.mark.parametrize("imported", [True, False])
def test_plan_selects_archived_arrays_or_minced_and_then_rematches(tmp_path, imported):
    cfg, dependencies = write_plan_fixture(tmp_path, imported)
    result = subprocess.run(
        [sys.executable, str(ROOT / "scripts/pipeline.py"), "plan", "--config", str(cfg), "--cores", "1"],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert ("rule crispr_import_arrays:" in result.stdout) == imported
    assert ("rule crispr_arrays:" in result.stdout) != imported
    assert "rule crispr_viral_matches:" in result.stdout
    if imported:
        assert all(str(path) in result.stdout for path in dependencies)
