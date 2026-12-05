"""Verify saved MAG report compatibility using inert identifier and measurement tables."""

import csv
import json
import runpy
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "workflow/scripts"))
from control.config import ConfigError, load_context  # noqa: E402
from control.module_hooks import load_hooks  # noqa: E402
from lib.content_hash import file_sha256  # noqa: E402
from lib.states import write_status  # noqa: E402

ADAPTER = REPO / "modules/mag_virus_integration/scripts/check_saved_inputs.py"
WRITER = REPO / "workflow/scripts/integration/integrate_mag_virome.py"


def put(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(data)
    return path


def write_saved_report_fixture(tmp_path):
    saved = tmp_path / "saved"
    meta = put(saved / "metadata.tsv", "sample_id\nsB\nsA\n")
    tax = put(saved / "tax.tsv", "mag_id\ttaxonomy\nlabel-g\tgroup label\n")
    function = put(saved / "function.tsv", "mag_id\tdatabase\tannotation\tannotation_type\n")
    hosts = put(
        saved / "hosts.tsv",
        "virus_id\tdatabase_mode\tnative_prediction\nlabel-v\tunspecified\t{}\n",
    )
    virus = put(
        saved / "virus.tsv",
        "sample_id\tvotu\ttpm\nsB\tlabel-v\t4.0000\nsA\tlabel-v\t0.0000\n",
    )
    mags = [
        put(
            saved / sample / "abundance.tsv",
            f"Genome\tRelative Abundance (%)\nlabel-g.fa\t{value}\nunmapped\t{100 - value}\n",
        )
        for sample, value in (("sA", 9), ("sB", 30))
    ]
    tables = {
        "mag_set@1": put(saved / "mag_set.tsv", "mag_id\tsample_id\tgenome_sha256\nlabel-g\tsA\tNA\n"),
        "mag_features@1": put(saved / "mag_features.tsv", "mag_id\tstate\nlabel-g\tcompleted\n"),
        "host_links@1": put(saved / "host_links.tsv", "votu\thost_id\thost_rank\tsource\tmethod\tscore\n"),
    }
    artifacts = {
        "mag_set@1": {"taxonomy": tax, "mag_abundance": mags},
        "mag_features@1": {"mag_function": function},
        "host_links@1": {"host_evidence": hosts},
    }

    def entry(path):
        return {"path": str(path.relative_to(saved)), "sha256": file_sha256(path)}

    products = {}
    for kind, table in tables.items():
        status = table.with_suffix(".status.json")
        write_status(
            status,
            "completed",
            origin="imported",
            table_sha256=file_sha256(table),
            retained_artifacts={
                role: [entry(path) for path in paths] if isinstance(paths, list) else entry(paths)
                for role, paths in artifacts[kind].items()
            },
        )
        products[table.stem] = {"type": kind, "files": {"table": str(table), "status": str(status)}}
    matrices = {
        role: put(saved / f"{role}.tsv", "vOTU\tsB\tsA\nlabel-v\t4.0000\t0.0000\n")
        for role in ("counts", "tpm", "rpkm", "mean_depth")
    }
    manifest = put(
        saved / "abundance.json",
        json.dumps(
            {
                "metadata": {
                    "file_sha256": {role: file_sha256(path) for role, path in matrices.items()},
                    "policy": "fixture",
                    "sample_ids": ["sB", "sA"],
                },
                "files": {role: path.name for role, path in matrices.items()},
            }
        ),
    )
    status = saved / "abundance.status.json"
    write_status(
        status,
        "completed",
        origin="imported",
        bundle_sha256=file_sha256(manifest),
        retained_artifacts={"virus_abundance": entry(virus)},
    )
    products["bundle"] = {"type": "abundance_set@1", "files": {"manifest": str(manifest)}}
    products["bundle_receipt"] = {"type": "status@1", "files": {"record": str(status)}}
    put(
        tmp_path / "samples.tsv",
        "sample\tread1\tread2\nsB\trB1.fq\trB2.fq\nsA\trA1.fq\trA2.fq\n",
    )
    for path in ("rB1.fq", "rB2.fq", "rA1.fq", "rA2.fq"):
        put(tmp_path / path, "@toy\nACGT\n+\nIIII\n")
    config = put(
        tmp_path / "config.yaml",
        yaml.safe_dump(
            {
                "schema_version": 1,
                "project": {"root": str(tmp_path), "id": "fixture"},
                "assay": "metagenome",
                "samples": "samples.tsv",
                "run": {"directory": "run"},
                "inputs": {"products": products},
                "modules": {
                    "mag_virus_integration": {"enabled": True, "parameters": {"metadata": str(meta)}}
                },
            }
        ),
    )
    ctx = load_context(config, REPO)
    choices, plan, files = ctx.mag_report_saved_bindings(ctx.module("mag_virus_integration"))
    return config, meta, choices, plan, files


@pytest.fixture
def archived(tmp_path):
    return write_saved_report_fixture(tmp_path)


@pytest.mark.parametrize("flaw", ("archive_digest", "bundle_digest", "mag_features_axis"))
def test_saved_report_guard_rejects_changed_or_mismatched_inputs(tmp_path, archived, flaw):
    _, _, choices, plan, _ = archived
    if flaw == "archive_digest":
        Path(choices["host_evidence"]).write_text("changed")
        message = "digest differs for host_evidence"
    elif flaw == "bundle_digest":
        item = next(item for item in plan["products"] if item["kind"] == "status@1")
        status = Path(item["status"])
        data = json.loads(status.read_text())
        data["bundle_sha256"] = "0" * 64
        status.write_text(json.dumps(data))
        message = "different bundle digest"
    else:
        item = next(item for item in plan["products"] if item["kind"] == "mag_features@1")
        table = Path(item["table"])
        table.write_text("mag_id\tstate\nforeign-label\tcompleted\n")
        status = Path(item["status"])
        data = json.loads(status.read_text())
        data["table_sha256"] = file_sha256(table)
        status.write_text(json.dumps(data))
        message = "IDs outside the selected MAG set"
    marker = tmp_path / "verified.json"
    with pytest.raises(ValueError, match=message):
        load_hooks(ADAPTER).verify_saved_inputs(plan, marker)
    assert not marker.exists()


def select_abundance_bundle(config):
    settings = yaml.safe_load(config.read_text())
    settings["inputs"]["products"].pop("bundle_receipt")
    settings["inputs"]["viral_catalog"] = str(put(config.parent / "catalog.fna", ">label-v\nACGT\n"))
    config.write_text(yaml.safe_dump(settings))


@pytest.mark.skipif(not shutil.which("snakemake"), reason="Snakemake unavailable")
@pytest.mark.parametrize("route", ("standalone", "typed", "retained", "empty"))
def test_report_projects_selected_abundance(tmp_path, archived, route):
    config, _, _, _, _ = archived
    select_abundance_bundle(config)
    with_summary = route != "standalone"
    if with_summary:
        settings = yaml.safe_load(config.read_text())
        summary = {"enabled": True}
        settings["modules"]["result_summary"] = summary
        if route in {"retained", "empty"}:
            settings["inputs"]["products"].pop("bundle")
        if route == "retained":
            samples = tmp_path / "samples.tsv"
            header, rows = samples.read_text().split("\n", 1)
            samples.write_text(f"{header}\n\n{rows}")
            summary["parameters"] = {
                "imports": {name: f"saved/{name}.tsv" for name in ("counts", "tpm", "rpkm", "mean_depth")}
            }
        config.write_text(yaml.safe_dump(settings))
    run = tmp_path / "run"
    plan = subprocess.run(
        [
            sys.executable,
            str(REPO / "scripts/pipeline.py"),
            "plan",
            "--config",
            str(config),
            "--cores",
            "1",
        ],
        capture_output=True,
        text=True,
    )
    assert plan.returncode == 0, plan.stdout + plan.stderr
    assert plan.stdout.count("rule publish_abundance_projection:") == 1
    if with_summary:
        target = run / "results/result_summary/abundance.tsv"
        join = plan.stdout.split("rule mag_virus_join:", 1)[1].split("\n\n", 1)[0]
        assert str(target) in join
    else:
        target = run / "work/mag_virus_integration/virus_abundance.tsv"
        assert "results/result_summary" not in plan.stdout
    [command] = [
        shlex.split(line.removeprefix("Shell command: "))
        for line in plan.stdout.splitlines()
        if line.startswith("Shell command: ") and "project_abundance_set.py" in line
    ]
    subprocess.run([sys.executable, *command[1 : command.index(">")]], check=True)
    if with_summary:
        [summary] = [
            shlex.split(line.removeprefix("Shell command: "))
            for line in plan.stdout.splitlines()
            if line.startswith("Shell command: ") and "publish_summary.py" in line
        ]
        args = summary[1 : summary.index(">")]
        assert "--published-abundance" in args
        subprocess.run([sys.executable, *args], check=True)
        [reports] = [
            shlex.split(line.removeprefix("Shell command: "))
            for line in plan.stdout.splitlines()
            if line.startswith("Shell command: ") and "publish_summary_reports.py" in line
        ]
        subprocess.run([sys.executable, *reports[1 : reports.index(">")]], check=True)
        baseline = tmp_path / "previous-layout"
        direct = [part for part in args if part != "--published-abundance"]
        handoff = direct.index("--report-handoff")
        del direct[handoff : handoff + 2]
        out_flag = "--outdir" if "--outdir" in direct else "--out"
        direct[direct.index(out_flag) + 1] = str(baseline)
        subprocess.run([sys.executable, *direct], check=True)
        assert target.read_bytes() == (baseline / "abundance.tsv").read_bytes()
        for name in (
            "annotation.tsv",
            "status.json",
            "lifestyle_by_sample.tsv",
            "lifestyle_summary.tsv",
            "host_coupling.tsv",
            "host_coupling_aggregates.tsv",
        ):
            assert (target.parent / name).read_bytes() == (baseline / name).read_bytes(), name
    with target.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    expected = [] if route == "empty" else [("sB", "label-v", "4.0000"), ("sA", "label-v", "0.0000")]
    assert [(row["sample_id"], row["votu"], row["tpm"]) for row in rows] == expected


@pytest.mark.skipif(not shutil.which("snakemake"), reason="Snakemake unavailable")
def test_saved_report_dag_preserves_all_original_published_bytes(tmp_path, archived):
    config, metadata, chosen, _, files = archived
    run = tmp_path / "run"
    output = run / "results/mag_virus_integration"
    plan = subprocess.run(
        [
            "snakemake",
            "-s",
            str(REPO / "workflow/Snakefile"),
            "--configfile",
            str(config),
            "--directory",
            str(run),
            "--runtime-source-cache-path",
            str(tmp_path / "cache"),
            "--cores",
            "1",
            "--dry-run",
            "--printshellcmds",
        ],
        capture_output=True,
        text=True,
    )
    assert plan.returncode == 0, plan.stdout + plan.stderr
    (tmp_path / "plan.log").write_text(plan.stdout + plan.stderr)
    validation = plan.stdout.split("rule mag_virus_validate_saved_inputs:", 1)[1].split("\n\n", 1)[0]
    assert all(path in validation for path in files)
    assert "results/result_summary" not in plan.stdout
    assert "rule all" in plan.stdout
    (run / "logs/mag_virus_integration/shared").mkdir(parents=True)
    for argument in (
        "check_saved_inputs.py",
        "integrate_mag_virome.py matrix",
        "integrate_mag_virome.py hosts",
    ):
        commands = [
            line.removeprefix("Shell command: ")
            for line in plan.stdout.splitlines()
            # A path with non-ASCII characters is quoted, which splits "script.py subcommand".
            if line.startswith("Shell command: ") and argument in line.replace("'", "")
        ]
        assert len(commands) == 1
        # The planned command says `python`; the provenance records the interpreter version, so the
        # baseline below and this command must run with the same interpreter, not whatever `python` is on PATH.
        assert commands[0].startswith("python ")
        planned = shlex.quote(sys.executable) + commands[0][len("python") :]
        subprocess.run(["bash", "-c", planned], cwd=run, check=True)

    baseline = tmp_path / "historical"
    baseline.mkdir()
    runner = [sys.executable, str(WRITER)]
    subprocess.run(
        [
            *runner,
            "matrix",
            "--metadata",
            str(metadata),
            "--taxonomy",
            chosen["taxonomy"],
            "--abundance",
            *chosen["mag_abundance"],
            "--output",
            str(baseline / "mag_matrix.tsv"),
            "--provenance",
            str(baseline / "matrix.provenance.json"),
        ],
        check=True,
    )
    subprocess.run(
        [
            *runner,
            "hosts",
            "--evidence",
            chosen["host_evidence"],
            "--mag-abundance",
            str(output / "mag_matrix.tsv"),
            "--virus-abundance",
            chosen["virus_abundance"],
            "--taxonomy",
            chosen["taxonomy"],
            "--function",
            chosen["mag_function"],
            "--output",
            str(baseline),
            "--provenance",
            str(baseline / "join.provenance.json"),
            "--status",
            str(baseline / "status.json"),
        ],
        check=True,
    )
    actual = {p.name: p.read_bytes() for p in output.iterdir()}
    expected = {p.name: p.read_bytes() for p in baseline.iterdir()}
    assert len(expected) == 10 and actual == expected


def test_explicit_legacy_inputs_take_precedence_over_saved_bindings(archived):
    config, _, earlier, _, _ = archived
    settings = yaml.safe_load(config.read_text())
    settings["modules"]["mag_virus_integration"]["parameters"].update(
        {"virus_abundance": earlier["virus_abundance"], "host_evidence": earlier["host_evidence"]}
    )
    config.write_text(yaml.safe_dump(settings))
    ctx = load_context(config, REPO)
    chosen, plan, _ = ctx.mag_report_saved_bindings(ctx.module("mag_virus_integration"))
    assert "virus_abundance" not in chosen and "host_evidence" not in chosen
    assert plan["abundance"] is None
    assert chosen["taxonomy"] == earlier["taxonomy"]


def test_saved_long_table_requires_its_bound_abundance_bundle(archived):
    config, *_ = archived
    settings = yaml.safe_load(config.read_text())
    del settings["inputs"]["products"]["bundle"]
    config.write_text(yaml.safe_dump(settings))
    ctx = load_context(config, REPO)
    with pytest.raises(ConfigError, match="requires an imported abundance_set"):
        ctx.mag_report_saved_bindings(ctx.module("mag_virus_integration"))


def write_native_mag_report_plan(directory):
    api = runpy.run_path(str(REPO / "scripts/plan_fingerprint.py"))
    config = api["make_project"](directory, api["scenarios"]()["combo/all_modules"])
    document = yaml.safe_load(config.read_text())
    document["modules"]["mag_catalog"].setdefault("parameters", {})["taxonomy"] = True
    integration = document["modules"]["mag_virus_integration"].setdefault("parameters", {})
    integration.update(taxonomy=None, mag_function=None, mag_function_status=None, host_evidence=None)
    integration["mag_abundance"] = []
    config.write_text(yaml.safe_dump(document))
    return config


@pytest.mark.skipif(not shutil.which("snakemake"), reason="Snakemake unavailable")
def test_report_dag_binds_native_catalog_receipt(tmp_path):
    config = write_native_mag_report_plan(tmp_path)
    plan = subprocess.run(
        [sys.executable, str(REPO / "scripts/pipeline.py"), "plan", "--config", str(config), "--cores", "1"],
        capture_output=True,
        text=True,
    )
    assert plan.returncode == 0, plan.stdout + plan.stderr
    assert "rule publish_mag_catalog_set:" in plan.stdout
    assert "rule publish_mag_annotation_features:" in plan.stdout
    assert "rule publish_mag_abundance_sample_receipt:" in plan.stdout
    assert "results/mag_abundance/mag_abundance.status.json" in plan.stdout
    published = (
        "results/mag_catalog/mag_set.tsv",
        "results/mag_catalog/mag_set.status.json",
        "results/mag_catalog/taxonomy/mag_taxonomy.tsv",
        "results/mag_annotation/mag_features.tsv",
        "results/mag_annotation/mag_features.status.json",
        "results/host_prediction/products/host_links.tsv",
        "results/host_prediction/products/host_links.status.json",
    )
    assert all(name in plan.stdout for name in published)
    matrix = plan.stdout.split("rule mag_virus_matrix:", 1)[1].split("\n\n", 1)[0]
    join = plan.stdout.split("rule mag_virus_join:", 1)[1].split("\n\n", 1)[0]
    assert "verified_taxonomy.json" in matrix
    assert "verified_inputs.json" in matrix
    assert "verified_function.json" not in matrix
    assert "verified_function.json" in join
    assert "verified_host.json" in join and "verified_host.json" not in matrix


def test_native_mag_set_checks_exact_taxonomy_and_genome_files(tmp_path):
    from lib.retained_feature_receipt import verify_retained_feature

    genomes = tmp_path / "genomes"
    sample = put(genomes / "mag1.fa", ">label\nACGT\n")
    quality = put(tmp_path / "quality.tsv", f"mag_id\tgenome_sha256\nmag1\t{file_sha256(sample)}\n")
    membership = put(tmp_path / "membership.tsv", "mag_id\tsource_sample\nmag1\tsA\n")
    taxonomy = put(tmp_path / "taxonomy.tsv", "mag_id\ttaxonomy\nmag1\trecorded label\n")
    table = tmp_path / "mag_set.tsv"
    status = tmp_path / "mag_set.status.json"
    command = [
        sys.executable,
        str(REPO / "modules/mag_catalog/scripts/publish_mag_set.py"),
        "--genomes",
        str(genomes),
        "--quality",
        str(quality),
        "--table",
        str(table),
        "--status",
        str(status),
        "--taxonomy",
        str(taxonomy),
        "--membership",
        str(membership),
    ]
    completed = subprocess.run(command, capture_output=True, text=True)
    assert completed.returncode == 0, completed.stderr
    assert table.read_text().splitlines()[1] == f"mag1\tsA\t{file_sha256(sample)}"
    files = {"taxonomy": str(taxonomy)}
    binding = {"table": str(table), "status": str(status), "files": files}
    verify_retained_feature(binding, files)
    taxonomy.write_text("mag_id\ttaxonomy\nmag1\tchanged\n")
    with pytest.raises(ValueError, match="retained input digest differs"):
        verify_retained_feature(binding, files)
    taxonomy.write_text("mag_id\ttaxonomy\nforeign\trecorded label\n")
    rejected = subprocess.run(command, capture_output=True, text=True)
    assert rejected.returncode != 0 and "foreign MAG IDs" in rejected.stderr


def test_native_function_product_preserves_states_and_retained_hashes(tmp_path):
    from lib.contracts import read_json, read_product, schema_registry
    from lib.retained_feature_receipt import verify_retained_feature

    members = put(tmp_path / "orf_mag_set.tsv", "mag_id\nm1\nm2\nm3\n")
    function = put(
        tmp_path / "mag_function.tsv",
        "mag_id\tdatabase\tannotation\tannotation_type\nm1\tpanel\tfixture\tsubject_id\n",
    )
    observations = put(
        tmp_path / "mag_function_status.tsv",
        "mag_id\tdatabase\tstate\n"
        "m1\tpanel\tsimilarity_hit\nm1\tother\trun_no_hit\n"
        "m2\tpanel\trun_no_hit\nm2\tother\trun_no_hit\n"
        "m3\tpanel\tnot_run\nm3\tother\tnot_run\n",
    )
    table = tmp_path / "mag_features.tsv"
    receipt = tmp_path / "mag_features.status.json"
    command = [
        sys.executable,
        str(REPO / "modules/mag_annotation/scripts/publish_mag_features.py"),
        "--mag-set",
        str(members),
        "--function",
        str(function),
        "--function-status",
        str(observations),
        "--table",
        str(table),
        "--status",
        str(receipt),
    ]
    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    columns = read_json(receipt)["columns"]
    schema = schema_registry(REPO / "schemas")["mag_features@1"]
    tables, _ = read_product(table, schema, columns=columns)
    assert [(row["mag_id"], row["state"], row["mag_other_annotation_count"]) for row in tables[""]] == [
        ("m1", "completed", 1),
        ("m2", "no_hits", 0),
        ("m3", "disabled", 0),
    ]
    files = {"mag_function": str(function), "mag_function_status": str(observations)}
    binding = {"table": str(table), "status": str(receipt), "files": files}
    verify_retained_feature(binding, files)
    observations.write_text(
        observations.read_text()
        .replace("m1\tpanel\tsimilarity_hit", "m1\tpanel\trun_no_hit")
        .replace("m1\tother\trun_no_hit", "m1\tother\tsimilarity_hit")
    )
    with pytest.raises(ValueError, match="retained input digest differs"):
        verify_retained_feature(binding, files)
    rejected = subprocess.run(command, capture_output=True, text=True)
    assert rejected.returncode != 0 and "status disagree" in rejected.stderr


def test_mag_sample_receipt_preserves_order_and_can_be_reimported(tmp_path, archived):
    config, _, chosen, _, _ = archived
    settings = yaml.safe_load(config.read_text())
    products = settings["inputs"]["products"]
    saved_set = Path(products["mag_set"]["files"]["status"])
    set_record = json.loads(saved_set.read_text())
    del set_record["retained_artifacts"]["mag_abundance"]
    saved_set.write_text(json.dumps(set_record))

    tables = chosen["mag_abundance"]
    receipt = tmp_path / "saved/mag_abundance.status.json"
    writer = REPO / "modules/mag_abundance/scripts/publish_sample_receipt.py"
    subprocess.run(
        [sys.executable, str(writer), "--tables", *tables, "--status", str(receipt)],
        check=True,
    )
    native = {"record": str(receipt), "files": tables}
    reader = load_hooks(ADAPTER)
    reader.verify_saved_inputs(
        {"products": [], "abundance": None, "native_mag_abundance": native},
        tmp_path / "verified_native.json",
    )
    with pytest.raises(ValueError, match="differs from the planned MAG abundance files"):
        reader.verify_saved_inputs(
            {
                "products": [],
                "abundance": None,
                "native_mag_abundance": {**native, "files": list(reversed(tables))},
            },
            tmp_path / "invalid.json",
        )

    products["sample_receipt"] = {"type": "status@1", "files": {"record": str(receipt)}}
    config.write_text(yaml.safe_dump(settings))
    ctx = load_context(config, REPO)
    selected, plan, _ = ctx.mag_report_saved_bindings(ctx.module("mag_virus_integration"))
    assert selected["mag_abundance"] == tables
    assert "native_mag_abundance" not in plan
    reader.verify_saved_inputs(plan, tmp_path / "verified_import.json")
    original = receipt.read_text()
    incomplete = json.loads(original)
    incomplete["state"] = "no_hits"
    receipt.write_text(json.dumps(incomplete))
    with pytest.raises(ValueError, match="sample abundance receipt must be completed"):
        reader.verify_saved_inputs(plan, tmp_path / "invalid.json")
    receipt.write_text(original)
    Path(tables[0]).write_text("changed")
    with pytest.raises(ValueError, match="retained input digest differs"):
        reader.verify_saved_inputs(
            {"products": [], "abundance": None, "native_mag_abundance": native},
            tmp_path / "invalid.json",
        )
