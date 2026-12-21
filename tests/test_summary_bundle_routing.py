"""Route complete source groups through the same result-summary rule and output contracts."""

import json
import shlex
import shutil
import subprocess
import sys

import pytest
import yaml

from test_result_summary import ROOT, read, run_summary


def planned_retained_binding(output):
    line = next(
        line
        for line in output.splitlines()
        if line.startswith("Shell command: ") and "--retained-inputs " in line
    )
    argv = shlex.split(line.removeprefix("Shell command: "))
    return json.loads(argv[argv.index("--retained-inputs") + 1]), argv


def inputs_for_summary(tmp_path, *, empty=False):
    """Native-format inputs with distinct sequence, ORF, hit and sample keys."""
    tables = {
        "genomad": "seq_name\tlineage\n",
        "phabox": "Accession\tLineage\tTYPE\n",
        "iphop": "Virus\tHost genus\tConfidence score\tList of methods\n",
        "imgvr": "",
        "imgvr_metadata": "UVIG\tTaxonomic classification\tHost taxonomy prediction\n",
        "dramv": "gene\tscaffold\tkegg_hit\tauxiliary_score\tamg_flags\n",
    }
    if not empty:
        tables["genomad"] += "v1\tViruses;Realm;Kingdom;Phylum;Class\n"
        tables["phabox"] += "v1\tfamily:Family\ttemperate\n"
        tables["iphop"] += "v1\td__Bacteria;g__HostA\t94\tblast\n"
        tables["imgvr"] += "v1\tu1|ref\t96\t4\t0\t0\t1\t4\t1\t4\t1e-20\t200\t4\t4\n"
        tables["imgvr_metadata"] += "u1\tr__Realm;p__Phylum\td__Bacteria;g__HostB\n"
        tables["dramv"] += "v1_1\tv1\tK00001\t2\tM\n"
    for metric in ("counts", "tpm", "rpkm", "mean_depth"):
        tables[metric] = "vOTU\tS1\tS2\n" + ("" if empty else "v1\t3\t0\nv2\t0\t5\n")
    inputs = {}
    for name, text in tables.items():
        path = tmp_path / f"{name} = input.tsv"
        path.write_text(text)
        inputs[name] = str(path)
    (tmp_path / "catalog.fna").write_text("" if empty else ">v1\nACGT\n>v2\nAAAA\n")
    return inputs


@pytest.mark.parametrize("empty", [False, True])
def test_complete_source_groups_preserve_every_summary_product(tmp_path, empty):
    inputs = inputs_for_summary(tmp_path, empty=empty)
    # The direct-table route (b0d1969's default, `table_adapters: []`) against the default readers.
    result, baseline = run_summary(tmp_path, inputs, readers=())
    assert result.returncode == 0, result.stderr
    upgraded = tmp_path / "upgraded"
    result, _ = run_summary(tmp_path, inputs, extra=("--out", str(upgraded)))
    assert result.returncode == 0, result.stderr
    assert {p.name: p.read_bytes() for p in upgraded.iterdir()} == {
        p.name: p.read_bytes() for p in baseline.iterdir()
    }
    states = {row["source"]: row for row in read(upgraded / "sources.tsv")}
    assert states["iphop"]["state"] == "completed"
    assert states["imgvr_metadata"]["origin"] == "imported"


@pytest.mark.parametrize(
    "inputs,flag,message",
    [
        ({"imgvr": "hits.tsv"}, "imgvr", "imgvr_metadata"),
        ({"iphop": "genus.tsv", "iphop_record": "predictions.json"}, "iphop", "one"),
        ({"counts": "c.tsv", "tpm": "t.tsv"}, "abundance", "rpkm"),
    ],
)
def test_incomplete_or_ambiguous_groups_refuse_before_publishing(tmp_path, inputs, flag, message):
    binding = {
        "schema_version": 1,
        "tables": {},
        "bundles": {flag: {"files": {role: str(tmp_path / path) for role, path in inputs.items()}}},
        "statuses": {},
    }
    result, out = run_summary(tmp_path, {}, binding=json.dumps(binding))
    assert result.returncode == 2 and message in result.stderr
    assert not out.exists()


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake is unavailable")
def test_plan_declares_input_files_and_routes_all_selected_adapters(tmp_path):
    inputs = inputs_for_summary(tmp_path)
    (tmp_path / "samples.tsv").write_text("sample\nS1\nS2\n")
    project = {
        "schema_version": 1,
        "project": {"id": "reader-pilot", "root": str(tmp_path)},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "inputs": {"viral_catalog": "catalog.fna"},
        "run": {"directory": "runs/adapter"},
        "modules": {
            "result_summary": {
                "enabled": True,
                "parameters": {
                    "imports": inputs,
                },
            },
        },
    }
    config = tmp_path / "config.yaml"
    config.write_text(yaml.safe_dump(project))
    result = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/pipeline.py"),
            "plan",
            "--cores",
            "1",
            "--config",
            str(config),
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    job_block = result.stdout.split("rule build_result_summary:", 1)[1]
    binding, argv = planned_retained_binding(job_block)
    assert set(binding["bundles"]) == {"iphop", "imgvr", "dramv", "abundance"}
    assert {name for name, entry in binding["tables"].items() if entry["reader"] == "native"} == {
        "genomad",
        "phabox",
    }
    assert {"--sources", "--table", "--adapter", "--statuses"}.isdisjoint(argv)
    assert all(str(path) in job_block for name, path in inputs.items() if name != "dramv")
    assert "work/dramv_import/annotations.tsv" in job_block
    correction = result.stdout.split("rule dramv_flag_correction:", 1)[1].split("Shell command:", 1)[0]
    assert inputs["dramv"] in correction


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake is unavailable")
@pytest.mark.parametrize("blank_import", [False, True])
def test_plan_binds_native_iphop_directory_and_abundance_status(tmp_path, blank_import):
    (tmp_path / "catalog.fna").write_text(">v1\nACGT\n")
    (tmp_path / "samples.tsv").write_text("sample\tread1\tread2\nS1\tr1.fq\tr2.fq\n")
    for name in ("r1.fq", "r2.fq"):
        (tmp_path / name).write_text("@r\nACGT\n+\nIIII\n")
    (tmp_path / "database").mkdir()
    (tmp_path / "databases.yaml").write_text(
        yaml.safe_dump({"iphop": {"path": str(tmp_path / "database"), "version": "fixture"}})
    )
    config = tmp_path / "native.yaml"
    config.write_text(
        yaml.safe_dump(
            {
                "schema_version": 1,
                "project": {"id": "native-readers", "root": str(tmp_path)},
                "assay": "metagenome",
                "samples": "samples.tsv",
                "databases": "databases.yaml",
                "run": {"directory": "runs/native"},
                "inputs": {"viral_catalog": "catalog.fna"},
                "modules": {
                    "host_prediction": {"enabled": True},
                    "viral_abundance": {"enabled": True},
                    # The old host report is a copy of host_summary's products (CFG025).
                    "host_summary": {"enabled": True},
                    "result_summary": {
                        "enabled": True,
                        "parameters": {
                            "imports": {"counts": ""} if blank_import else {},
                        },
                    },
                },
            }
        )
    )
    result = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/pipeline.py"),
            "plan",
            "--cores",
            "1",
            "--config",
            str(config),
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr

    # The summary reads iPHoP through host_prediction's product, which binds the native directory and
    # the prediction record; the abundance set comes with its product record.
    def planned(rule):
        block = result.stdout.split(f"rule {rule}:", 1)[1].split("\n\n", 1)[0]
        return block, next(line for line in block.splitlines() if line.startswith("    input: "))

    _, products = planned("publish_host_prediction_products")
    for key in ("host_prediction/prediction/native", "host_prediction/prediction/predictions.json"):
        assert key in products
    block, inputs = planned("publish_typed_summary")
    for key in (
        "host_prediction/products/features.tsv",
        "viral_abundance/coverm_primary/abundance-set.product.json",
    ):
        assert key in inputs
    argv = shlex.split(
        next(line for line in block.splitlines() if "Shell command:" in line).split(": ", 1)[1]
    )
    history = json.loads(argv[argv.index("--history-json") + 1])
    assert history["native_source_paths"]["iphop"].endswith("host_prediction/prediction/predictions.json")
    assert "--abundance-json" in argv and "--retained-inputs" not in argv


def test_no_source_stays_disabled_with_bundle_adapter_selected(tmp_path):
    result, out = run_summary(tmp_path, {}, readers=("iphop", "dramv"))
    assert result.returncode == 0, result.stderr
    rows = {row["source"]: row for row in read(out / "sources.tsv")}
    for name in ("iphop", "dramv"):
        assert rows[name]["state"] == "disabled" and not rows[name]["path"] and not rows[name]["origin"]


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake is unavailable")
def test_check_declares_external_abundance_marker_as_a_real_input(tmp_path):
    filenames = {
        "counts": "votu_counts_breadth_filtered.tsv",
        "tpm": "votu_tpm.tsv",
        "rpkm": "votu_rpkm.tsv",
        "mean_depth": "votu_mean_depth.tsv",
    }

    (tmp_path / "catalog.fna").write_text(">v1\nACGT\n")
    imported = tmp_path / "archived policy"
    imported.mkdir()
    for name in filenames.values():
        (imported / name).write_text("vOTU\tS1\nv1\t3\n")
    status = imported / "status.json"
    status.write_text(json.dumps({"policy": "coverm_primary", "state": "completed"}))
    config = tmp_path / "imported.yaml"
    config.write_text(
        yaml.safe_dump(
            {
                "schema_version": 1,
                "project": {"id": "archived-abundance", "root": str(tmp_path)},
                "assay": "metagenome",
                "run": {"directory": "runs/imported"},
                "inputs": {"viral_catalog": "catalog.fna"},
                "modules": {
                    "result_summary": {
                        "enabled": True,
                        "parameters": {
                            "imports": {key: str(imported / name) for key, name in filenames.items()},
                        },
                    },
                },
            }
        )
    )
    command = [
        sys.executable,
        str(ROOT / "scripts/pipeline.py"),
        "check",
        "--config",
        str(config),
    ]
    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    assert str(status) in json.loads(result.stdout)["input_paths"]


def test_status_cannot_turn_an_unbound_source_into_an_observation(tmp_path):
    producer = tmp_path / "status.json"
    producer.write_text(json.dumps({"state": "no_hits"}))
    binding = {
        "schema_version": 1,
        "tables": {},
        "bundles": {},
        "statuses": {"imgvr": str(producer)},
    }
    result, out = run_summary(tmp_path, {}, binding=json.dumps(binding))
    assert result.returncode == 2 and "no selected source" in result.stderr
    assert not out.exists()


def test_empty_typed_dramv_cannot_mask_stale_gene_rows(tmp_path):
    path = tmp_path / "annotations.tsv"
    path.write_text("gene\tscaffold\tkegg_hit\nv1_1\tv1\tK00001\n")
    status = tmp_path / "status.json"
    status.write_text(json.dumps({"state": "empty_candidates"}))
    result, out = run_summary(tmp_path, {"dramv": str(path)}, statuses={"dramv": str(status)})
    assert result.returncode != 0 and "empty_candidates" in result.stderr
    assert not (out / "status.json").exists()
