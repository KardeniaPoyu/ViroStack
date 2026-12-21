"""A selected summary source whose reading module is not installed stops the summary (CFG024).

Audit of 2775f66: with modules/phabox moved out, a PhaBOX table from viral_annotation or an import
was published as `completed` with every PhaBOX column empty, the lifestyle report called every vOTU
Unresolved and the PhaBOX family fallback vanished, all without an error.
"""

import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

from retained_summary_test_support import module_reports

ROOT = Path(__file__).resolve().parents[1]
SUMMARY = Path("modules/result_summary/scripts/retained_build.py")
IGNORED = shutil.ignore_patterns(".git", ".ruff_cache", ".pytest_cache", ".snakemake", "__pycache__")


@pytest.fixture(scope="module")
def without_phabox(tmp_path_factory):
    """A copy of this checkout whose module discovery no longer finds modules/phabox."""
    base = tmp_path_factory.mktemp("missing-reader")
    checkout = base / "checkout"
    shutil.copytree(ROOT, checkout, ignore=IGNORED)
    (checkout / "modules/phabox").rename(base / "phabox")
    return checkout


def binding(checkout, sources, statuses):
    """Encode the selection with the copy's own reader declarations, as its rule would."""
    code = (
        "import json, sys\n"
        "sys.path[:0] = ['modules/result_summary/scripts', 'workflow/scripts']\n"
        "from retained_inputs import available_adapters, encode_retained_inputs\n"
        "sources, statuses = json.loads(sys.argv[1]), json.loads(sys.argv[2])\n"
        "print(encode_retained_inputs(sources, available_adapters(sources), statuses))\n"
    )
    result = subprocess.run(
        [sys.executable, "-c", code, json.dumps(sources), json.dumps(statuses)],
        cwd=checkout,
        capture_output=True,
        text=True,
    )
    return result


def fixture_files(tmp_path):
    (tmp_path / "catalog.fna").write_text(">v1\nACGT\n>v2\nAAAA\n")
    phabox = tmp_path / "phabox.tsv"
    phabox.write_text("Accession\tLineage\tTYPE\nv1\tclass:Caudoviricetes;family:Fam\ttemperate\n")
    status = tmp_path / "phabox_status.json"
    status.write_text('{"state":"completed"}\n')
    tpm = "vOTU\tS1\nv1\t5\nv2\t0\n"
    matrices = {}
    for name in ("counts", "tpm", "rpkm", "mean_depth"):
        matrices[name] = tmp_path / f"{name}.tsv"
        matrices[name].write_text(tpm)
    return {"phabox": str(phabox), **{k: str(v) for k, v in matrices.items()}}, {"phabox": str(status)}


def test_binding_without_the_phabox_reader_is_refused(without_phabox, tmp_path):
    sources, statuses = fixture_files(tmp_path)
    result = binding(without_phabox, sources, statuses)
    assert result.returncode != 0
    assert "CFG024" in result.stderr and "phabox" in result.stderr


def test_summary_without_the_phabox_reader_fails_instead_of_completing(without_phabox, tmp_path):
    sources, statuses = fixture_files(tmp_path)
    selection = {
        "schema_version": 1,
        "tables": {name: {"path": path, "reader": "saved"} for name, path in sources.items()},
        "bundles": {},
        "statuses": statuses,
    }
    out = tmp_path / "out"
    result = subprocess.run(
        [
            sys.executable,
            str(without_phabox / SUMMARY),
            "--catalog",
            str(tmp_path / "catalog.fna"),
            "--retained-inputs",
            json.dumps(selection),
            "--metadata",
            "",
            "--out",
            str(out),
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode != 0, (out / "annotation.tsv").read_text()
    assert "CFG024" in result.stderr and "phabox" in result.stderr
    assert not (out / "annotation.tsv").exists() and not (out / "sources.tsv").exists()
    assert not (out / "lifestyle_summary.tsv").exists()


def test_summary_with_the_phabox_reader_still_reads_phabox(tmp_path):
    sources, statuses = fixture_files(tmp_path)
    selected = binding(ROOT, sources, statuses)
    assert selected.returncode == 0, selected.stderr
    out = tmp_path / "out"
    result = subprocess.run(
        [
            sys.executable,
            str(ROOT / SUMMARY),
            "--catalog",
            str(tmp_path / "catalog.fna"),
            "--retained-inputs",
            selected.stdout.strip(),
            "--metadata",
            "",
            "--out",
            str(out),
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    header, first, _ = (out / "annotation.tsv").read_text().splitlines()
    row = dict(zip(header.split("\t"), first.split("\t")))
    assert row["phabox_lifestyle"] == "temperate" and row["phabox_family"] == "Fam"
    copies = module_reports(out, tmp_path / "modules")
    assert "temperate\t1\t" in Path(copies["lifestyle"]["lifestyle_summary.tsv"]).read_text()


@pytest.mark.skipif(not shutil.which("snakemake"), reason="Snakemake unavailable")
def test_plan_without_the_phabox_reader_stops_with_cfg023(without_phabox, tmp_path):
    project = tmp_path / "project"
    project.mkdir()
    (project / "catalog.fna").write_text(">v1\nACGT\n")
    (project / "phabox.tsv").write_text("Accession\tLineage\nv1\tfamily:Fam\n")
    config = project / "config.yaml"
    config.write_text(
        yaml.safe_dump(
            {
                "schema_version": 1,
                "project": {"id": "fixture", "root": str(project)},
                "assay": "metagenome",
                "run": {"directory": "run"},
                "inputs": {"viral_catalog": "catalog.fna"},
                "modules": {
                    "result_summary": {"enabled": True, "parameters": {"imports": {"phabox": "phabox.tsv"}}}
                },
            }
        )
    )
    result = subprocess.run(
        [sys.executable, str(without_phabox / "scripts/pipeline.py"), "plan", "--config", str(config)],
        cwd=without_phabox,
        capture_output=True,
        text=True,
    )
    output = result.stdout + result.stderr
    assert result.returncode != 0, output
    assert "CFG024" in output and "phabox" in output
