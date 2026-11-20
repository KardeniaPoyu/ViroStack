"""QC publishes the retained read metrics as a typed sample feature product."""

import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[3]
SCRIPT = ROOT / "modules/qc/scripts/project_sample_features.py"
LEGACY = ROOT / "workflow/scripts/sample_summary/build.py"
sys.path.insert(0, str(SCRIPT.parent))
from project_sample_features import publish_qc_features  # noqa: E402


def reports(root, sample, before, after, **rates):
    directory = root / "qc" / sample
    directory.mkdir(parents=True)
    source = directory / "fastp.json"
    source.write_text(
        json.dumps(
            {
                "summary": {
                    "before_filtering": {"total_reads": before},
                    "after_filtering": {"total_reads": after, **rates},
                }
            }
        ),
        encoding="utf-8",
    )
    status = directory / "status.json"
    status.write_text('{"state":"succeeded"}', encoding="utf-8")
    return source, status


def test_qc_projection_preserves_saved_cells_and_sample_order(tmp_path):
    results = tmp_path / "results"
    samples = ["second", "first"]
    report, status = reports(results, "second", 9, 7, q20_rate=0.968, q30_rate=0.91, gc_content=0.416)
    zero_report, zero_status = reports(results, "first", 0, 0)
    outdir = tmp_path / "products"
    publish_qc_features(samples, [report, zero_report], [status, zero_status], outdir)
    table = outdir / "sample_features.tsv"
    expected = (
        "sample_id\treads_before\treads_after\tretention_percent\tq20_percent\tq30_percent\tgc_percent\tstate\n"
        "second\t9\t7\t77.77777777777777\t96.8\t91.0\t41.6\tcompleted\n"
        "first\t0\t0\tNA\tNA\tNA\tNA\tcompleted\n"
    ).encode()
    assert table.read_bytes() == expected
    receipt = json.loads((outdir / "sample_features.status.json").read_text())
    assert receipt["origin"] == "this_run" and receipt["state"] == "completed"
    assert receipt["sample_ids"] == samples
    assert receipt["table_sha256"] == hashlib.sha256(expected).hexdigest()
    assert [field["name"] for field in receipt["columns"]] == expected.decode().splitlines()[0].split("\t")[
        1:
    ]
    legacy_output = tmp_path / "legacy"
    subprocess.run(
        [
            sys.executable,
            "-B",
            str(LEGACY),
            "--samples",
            json.dumps(samples),
            "--results",
            str(results),
            "--output",
            str(legacy_output),
            "--tables",
            "qc",
            "--skipped",
            '{"assembly":"disabled","candidate_support":"disabled","viral_quality":"disabled","catalog":"disabled"}',
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    assert (legacy_output / "qc.tsv").read_bytes() == expected.replace(b"sample_id\t", b"sample\t", 1)


def test_invalid_source_keeps_an_existing_output_pair(tmp_path):
    source, status = reports(tmp_path, "record", 8, 0)
    output = tmp_path / "products"
    publish_qc_features(["record"], [source], [status], output)
    old = {path.name: path.read_bytes() for path in output.iterdir()}
    source.write_text('{"summary":{}}', encoding="utf-8")
    with pytest.raises(ValueError, match=r"fastp summary\.before_filtering\.total_reads"):
        publish_qc_features(["record"], [source], [status], output)
    assert {path.name: path.read_bytes() for path in output.iterdir()} == old


@pytest.mark.parametrize("samples", [["record", "record"], ["record", "other"]])
def test_repeated_or_unbound_samples_are_rejected(tmp_path, samples):
    source, status = reports(tmp_path, "record", 8, 0)
    with pytest.raises(ValueError, match="distinct nonempty IDs|one QC report"):
        publish_qc_features(samples, [source], [status], tmp_path / "products")
    assert not (tmp_path / "products").exists()


def test_qc_owns_the_typed_product_and_plans_all_native_reports(tmp_path):
    snakemake = shutil.which("snakemake")
    if snakemake is None:
        pytest.skip("Snakemake unavailable")
    for name in ("second-1.fq.gz", "second-2.fq.gz", "first-1.fq.gz", "first-2.fq.gz"):
        (tmp_path / name).touch()
    (tmp_path / "samples.tsv").write_text(
        "sample\tread1\tread2\n"
        "second\tsecond-1.fq.gz\tsecond-2.fq.gz\n"
        "first\tfirst-1.fq.gz\tfirst-2.fq.gz\n",
        encoding="utf-8",
    )
    run = tmp_path / "run"
    config = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "metagenome",
        "run": {"directory": "run"},
        "samples": "samples.tsv",
        "modules": {"qc": {"enabled": True}},
    }
    config_path = tmp_path / "project.yaml"
    config_path.write_text(yaml.safe_dump(config), encoding="utf-8")
    result = subprocess.run(
        [
            snakemake,
            "-s",
            str(ROOT / "workflow/Snakefile"),
            "--configfile",
            str(config_path),
            "--directory",
            str(run),
            "--runtime-source-cache-path",
            str(tmp_path / "cache"),
            "--cores",
            "1",
            "--rerun-triggers",
            "mtime",
            "--dry-run",
            "--printshellcmds",
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    declared = yaml.safe_load((ROOT / "modules/qc/module.yaml").read_text())
    product = declared["provides"]["sample_features"]
    job = result.stdout.split("rule publish_qc_sample_features:", 1)[1].split("Shell command:", 1)[0]
    assert product["type"] == "sample_features@1"
    for sample in ("second", "first"):
        for suffix in ("fastp.json", "status.json"):
            assert str(run / "results/qc" / sample / suffix) in job
    assert all(str(run / "results/qc" / path) in job for path in product["files"].values())
    assert "rule sample_summary_tables:" not in result.stdout
