"""The lifestyle calculation keeps its historical tables across both input forms."""

import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[3]
PROGRAM = ROOT / "modules/lifestyle_summary/scripts/run.py"
BY_SAMPLE_HEADER = (
    "sample_id\tlifestyle\ttpm_sum\tvotu_count\tdenominator_votu_count\tunresolved_denominator\tevidence\r\n"
)
SUMMARY_HEADER = "lifestyle\tvotu_count\tsum_tpm_across_samples\tpositive_sample_links\tevidence\r\n"
LABEL = "PhaBOX2_lifestyle_prediction"


def text(path, contents):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(contents)
    return path


def document(path, obj):
    return text(path, json.dumps(obj, indent=2) + "\n")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(outdir, *arguments):
    return subprocess.run(
        [sys.executable, str(PROGRAM), "--outdir", str(outdir), *map(str, arguments)],
        capture_output=True,
        text=True,
    )


def legacy(tmp_path):
    annotation = text(
        tmp_path / "annotation.tsv",
        "votu\tphabox_lifestyle\tphabox_state\n"
        "v1\ttemperate\tcompleted\nv2\tNA\tcompleted\nv3\tlytic\tcompleted\nv4\ttemperate\tcompleted\n",
    )
    abundance = text(
        tmp_path / "abundance.tsv",
        "sample_id\tvotu\ttpm\nS1\tv1\t3\nS1\tv2\t1\nS1\tv3\t0\n" "S2\tv1\t0\nS2\tv2\t0\nS2\tv3\t8\n",
    )
    return annotation, abundance


def typed(tmp_path):
    sequences = text(tmp_path / "representatives.fna", "".join(f">v{i}\nACGT\n" for i in range(1, 5)))
    files = {
        "sequence_file": sequences,
        "representatives": text(
            tmp_path / "representatives.tsv",
            "votu\tsequence_id\n" + "".join(f"v{i}\tv{i}\n" for i in range(1, 5)),
        ),
        "members": text(
            tmp_path / "members.tsv",
            "votu\tsequence_id\tsample_id\n" + "".join(f"v{i}\tv{i}\tS1\n" for i in range(1, 5)),
        ),
        "clusters": text(
            tmp_path / "clusters.tsv", "votu\tmember_count\n" + "".join(f"v{i}\t1\n" for i in range(1, 5))
        ),
    }
    catalog = document(
        tmp_path / "catalog.json",
        {
            "metadata": {"catalog_sha256": sha(sequences)},
            "files": {name: path.name for name, path in files.items()},
        },
    )
    matrices = {
        name: text(
            tmp_path / f"{name}.tsv", "vOTU\tS2\tS1\nv1\t0.000000\t3.000000\nv2\t0\t1\nv3\t8\t0\nv4\t0\t0\n"
        )
        for name in ("counts", "tpm", "rpkm", "mean_depth")
    }
    abundance = document(
        tmp_path / "abundance.json",
        {
            "metadata": {
                "policy": "primary",
                "sample_ids": ["S2", "S1"],
                "file_sha256": {key: sha(path) for key, path in matrices.items()},
            },
            "files": {name: path.name for name, path in matrices.items()},
        },
    )
    table = text(tmp_path / "features.tsv", "votu\tlifestyle\nv1\ttemperate\nv3\tlytic\nv4\ttemperate\n")
    status = document(
        tmp_path / "feature-status.json",
        {
            "output_schema_version": 1,
            "state": "completed",
            "table_sha256": sha(table),
            "catalog_sha256": sha(sequences),
        },
    )
    feature = {
        "import.lifestyle": {
            "type": "votu_features@1",
            "table": str(table),
            "status": str(status),
            "fields": {
                "lifestyle": {"type": "string", "unit": "label", "compatibility_name": "phabox_lifestyle"}
            },
        }
    }
    return catalog, feature, abundance


def test_typed_and_legacy_tables_match_retained_denominators_and_raw_bytes(tmp_path):
    annotation, abundance = legacy(tmp_path / "old")
    old = tmp_path / "legacy-output"
    result = run(old, "--annotation", annotation, "--abundance", abundance)
    assert result.returncode == 0, result.stderr
    catalog, features, abundance_set = typed(tmp_path / "typed")
    new = tmp_path / "typed-output"
    result = run(
        new, "--catalog", catalog, "--features", json.dumps(features), "--abundance-set", abundance_set
    )
    assert result.returncode == 0, result.stderr
    expected = {
        "lifestyle_by_sample.tsv": (
            BY_SAMPLE_HEADER
            + "S1\tUnresolved\t1\t1\t1\tyes\tunresolved\r\n"
            + f"S1\tlytic\t0\t0\t1\tno\t{LABEL}\r\n"
            + f"S1\ttemperate\t3\t1\t2\tno\t{LABEL}\r\n"
            + "S2\tUnresolved\t0\t0\t1\tyes\tunresolved\r\n"
            + f"S2\tlytic\t8\t1\t1\tno\t{LABEL}\r\n"
            + f"S2\ttemperate\t0\t0\t2\tno\t{LABEL}\r\n"
        ).encode(),
        "lifestyle_summary.tsv": (
            SUMMARY_HEADER
            + "Unresolved\t1\t1\t1\tunresolved\r\n"
            + f"lytic\t1\t8\t1\t{LABEL}\r\ntemperate\t2\t3\t1\t{LABEL}\r\n"
        ).encode(),
    }
    for filename, raw in expected.items():
        assert (old / filename).read_bytes() == raw == (new / filename).read_bytes()
    assert json.loads((new / "status.json").read_text())["state"] == "completed"


@pytest.mark.parametrize("mode", ["disabled", "empty"])
def test_state_distinguishes_unselected_and_empty_tables(tmp_path, mode):
    annotation, abundance = legacy(tmp_path)
    if mode == "disabled":
        annotation.write_text(annotation.read_text().replace("completed", "not_run"))
    else:
        abundance.write_text("sample_id\tvotu\ttpm\n")
    out = tmp_path / "out"
    result = run(out, "--annotation", annotation, "--abundance", abundance)
    assert result.returncode == 0, result.stderr
    assert (out / "lifestyle_by_sample.tsv").read_bytes() == BY_SAMPLE_HEADER.encode()
    assert (out / "lifestyle_summary.tsv").read_bytes() == SUMMARY_HEADER.encode()
    state = json.loads((out / "status.json").read_text())["state"]
    assert state == ("disabled" if mode == "disabled" else "empty_candidates")


def test_observed_missing_tpm_is_never_zeroed(tmp_path):
    annotation, abundance = legacy(tmp_path)
    abundance.write_text("sample_id\tvotu\ttpm\nS1\tv1\tNA\n")
    out = tmp_path / "out"
    result = run(out, "--annotation", annotation, "--abundance", abundance)
    assert result.returncode
    assert not (out / "lifestyle_by_sample.tsv").exists()
    assert not (out / "status.json").exists()


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake is unavailable")
@pytest.mark.parametrize("route", ["legacy", "typed"])
def test_standalone_module_plans_from_bound_inputs(tmp_path, route):
    parameters, inputs = {}, {}
    if route == "legacy":
        annotation, abundance = legacy(tmp_path)
        parameters = {"annotation": str(annotation), "abundance": str(abundance)}
        expected = (annotation, abundance)
    else:
        catalog, features, abundance = typed(tmp_path)
        inputs["products"] = {
            "catalog": {"type": "votu_catalog@1", "files": {"manifest": str(catalog)}},
            "abundance": {"type": "abundance_set@1", "files": {"manifest": str(abundance)}},
            "lifestyle": features["import.lifestyle"],
        }
        expected = (catalog, abundance, tmp_path / "representatives.tsv", tmp_path / "tpm.tsv")
    text(tmp_path / "samples.tsv", "sample\nS1\nS2\n")
    config = text(
        tmp_path / "config.yaml",
        yaml.safe_dump(
            {
                "schema_version": 1,
                "project": {"id": "lifestyle-test", "root": str(tmp_path)},
                "assay": "metagenome",
                "run": {"directory": "run"},
                "samples": "samples.tsv",
                "inputs": inputs,
                "modules": {
                    "lifestyle_summary": {
                        "enabled": True,
                        "parameters": parameters,
                    },
                },
            }
        ),
    )
    command = [
        sys.executable,
        str(ROOT / "scripts/pipeline.py"),
        "plan",
        "--config",
        str(config),
        "--cores",
        "1",
    ]
    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr + result.stdout
    assert "rule summarize_lifestyle_products:" in result.stdout
    assert all(str(path) in result.stdout for path in expected)
    assert "rule build_result_summary:" not in result.stdout

    if route == "typed":
        missing = yaml.safe_load(config.read_text())
        del missing["inputs"]["products"]["lifestyle"]
        config.write_text(yaml.safe_dump(missing))
        result = subprocess.run(command, capture_output=True, text=True)
        assert result.returncode != 0
        assert "CFG015" in result.stderr and "votu_features@1" in result.stderr and "NEXT:" in result.stderr
