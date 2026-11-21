"""A DRAM-v path left under a disabled feature takes no part in the choice of DRAM-v (audit V49, goal
audit-batch5 A5).

Audit case: viral_annotation runs DRAM-v, and `functional_summary.mge.annotations` (MGE off) or
`result_summary.extensions.dramv_annotations` (amg_context off) still names an old DRAM-v table.
`Context.dramv_native()` checked only that the outer module was enabled, so the old table won: the flag
correction, the summary and the KEGG branch read it, while the summary paired it with the run's own
DRAM-v status. With the run's table at K00002 and the old one at K00001, annotation.tsv delivered
K00001 with `dramv_state=succeeded` and KEGG put 2 TPM into map00001; without the old path, K00002 and
map00002.

Here the plan of each audit configuration reads the run's own DRAM-v, and the planned summary and KEGG
commands give K00002 and map00002. With the feature on, its import keeps its priority (the positive
control), and the summary state comes from the table read: no producer status for an import.
"""

import csv
import json
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
PIPELINE = ROOT / "scripts/pipeline.py"
pytestmark = pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake is not installed")
DRAMV_HEADER = "scaffold\tgene_position\tstart_position\tend_position\tamg_flags\tko_id\tkegg_hit\n"
RUN_NATIVE = "results/viral_annotation/dramv/native.tsv"
RUN_TABLE = "results/viral_annotation/dramv/annotations.tsv"
RUN_STATUS = "results/viral_annotation/dramv/status.json"
IMPORT_TABLE = "work/dramv_import/annotations.tsv"


def project(tmp_path: Path, modules: dict) -> Path:
    (tmp_path / "samples.tsv").write_text("sample\nS1\n")
    (tmp_path / "catalog.fna").write_text(">v1\n" + "ACGT" * 100 + "\n")
    # The old DRAM-v table left in the configuration: K00001 on v1.
    (tmp_path / "old_dramv.tsv").write_text(DRAMV_HEADER + "v1\t1\t1\t300\tM\tK00001\told\n")
    (tmp_path / "tpm.tsv").write_text("vOTU\tS1\nv1\t2\n")
    (tmp_path / "kegg_abundance.tsv").write_text("sample_id\tvotu\ttpm\tmapped_reads\nS1\tv1\t2\t4\n")
    (tmp_path / "kegg_metadata.tsv").write_text("sample_id\nS1\n")
    mapping = tmp_path / "db/kegg"
    mapping.mkdir(parents=True)
    for layer, prefix in (("pathway", "map0000"), ("module", "M0000"), ("brite", "br0000")):
        (mapping / f"ko_to_{layer}.tsv").write_text(f"K00001\t{prefix}1\nK00002\t{prefix}2\n")
        (mapping / f"{layer}_list.tsv").write_text(f"{prefix}1\tone\n{prefix}2\ttwo\n")
    (tmp_path / "db/dramv").mkdir()
    databases = {
        "dramv": {"path": "db/dramv", "version": "x"},
        "kegg_mapping": {"path": "db/kegg", "version": "x"},
    }
    (tmp_path / "databases.yaml").write_text(yaml.safe_dump(databases))
    kegg = {"enabled": True, "abundance": "kegg_abundance.tsv", "metadata": "kegg_metadata.tsv"}
    base = {
        "viral_annotation": {"enabled": True, "parameters": {"tools": {"dramv": True}}},
        "result_summary": {"enabled": True},
        "functional_summary": {"enabled": True, "parameters": {"kegg": kegg}},
    }
    for name, entry in modules.items():
        merged = dict(base.get(name, {"enabled": True}))
        parameters = dict(merged.get("parameters", {}))
        for key, value in entry.items():
            parameters[key] = {**parameters.get(key, {}), **value} if isinstance(value, dict) else value
        merged["parameters"] = parameters
        base[name] = merged
    config = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "run": {"directory": "runs/a"},
        "databases": "databases.yaml",
        "inputs": {"viral_catalog": "catalog.fna"},
        "modules": base,
    }
    path = tmp_path / "config.yaml"
    path.write_text(yaml.safe_dump(config))
    return path


def plan(config: Path) -> str:
    for command in ("check", "plan"):
        done = subprocess.run(
            [sys.executable, str(PIPELINE), command, "--config", str(config)], capture_output=True, text=True
        )
        assert done.returncode == 0, (command, done.stdout + done.stderr)
    return done.stdout


def command(stdout: str, rule: str, script: str) -> str:
    """The rule's planned shell command, run with this interpreter."""
    block = stdout.split(f"rule {rule}:")[1]
    line = next(line.strip() for line in block.splitlines() if script in line)
    line = line.removeprefix("Shell command:").strip()
    assert line.startswith("python "), line
    return shlex.quote(sys.executable) + line.removeprefix("python")


def run(text: str) -> None:
    args = shlex.split(text)
    log = Path(args[args.index(">") + 1])
    log.parent.mkdir(parents=True, exist_ok=True)
    done = subprocess.run(["bash", "-c", text], capture_output=True, text=True)
    assert done.returncode == 0, text + done.stdout + done.stderr + (log.read_text() if log.is_file() else "")


def publish_summary_inputs(stdout, table, *, native):
    projection = command(stdout, "publish_annotation_features", "viral_annotation/scripts/publish.py")
    argv = shlex.split(projection)
    assert argv[argv.index("--native") + 1] == str(table)
    assert ("--source-status" in argv) is native
    run(projection)
    run(command(stdout, "publish_abundance_projection", "project_abundance_set.py"))


def retained_summary_paths(command):
    argv = shlex.split(command)
    binding = json.loads(argv[argv.index("--retained-inputs") + 1])
    sources = {name: table["path"] for name, table in binding["tables"].items()}
    for bundle in binding["bundles"].values():
        sources.update(bundle["files"])
    return sources, binding["statuses"]


def read(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


LEFTOVERS = {
    "mge_off": {"functional_summary": {"mge": {"enabled": False, "annotations": "old_dramv.tsv"}}},
    "amg_context_off": {
        "result_summary": {"extensions": {"amg_context": False, "dramv_annotations": "old_dramv.tsv"}}
    },
}


@pytest.mark.parametrize("case", sorted(LEFTOVERS))
def test_a_path_under_a_disabled_feature_does_not_replace_the_runs_dramv(tmp_path, case):
    config = project(tmp_path, LEFTOVERS[case])
    run_dir = tmp_path / "runs/a"
    stdout = plan(config)
    flags = command(stdout, "dramv_flag_correction", "dramv_flags.py")
    assert str(run_dir / RUN_NATIVE) in flags and "old_dramv.tsv" not in flags
    summary = command(stdout, "build_result_summary", "result_summary/scripts/publish_summary.py")
    sources, statuses = retained_summary_paths(summary)
    assert sources["dramv"] == str(run_dir / RUN_TABLE)
    assert statuses["dramv"] == str(run_dir / RUN_STATUS)
    assert IMPORT_TABLE not in stdout

    # The planned summary and KEGG commands on the run's own flag-corrected DRAM-v table (K00002).
    table = run_dir / RUN_TABLE
    table.parent.mkdir(parents=True)
    table.write_text(DRAMV_HEADER + "v1\t1\t1\t300\tM\tK00002\tnew\n")
    (run_dir / RUN_STATUS).write_text(json.dumps({"state": "completed"}))
    for folder in ("logs/result_summary/shared", "logs/functional_summary/shared"):
        (run_dir / folder).mkdir(parents=True, exist_ok=True)
    publish_summary_inputs(stdout, table, native=True)
    run(summary)
    (row,) = read(run_dir / "results/result_summary/annotation.tsv")
    assert (row["dramv_ko_ids"], row["dramv_state"]) == ("K00002", "completed")
    run(command(stdout, "evidence_kegg", "guarded_evidence.py"))
    pathways = {
        r["pathway"]: r["S1"] for r in read(run_dir / "results/functional_summary/kegg/kegg_pathway_tpm.tsv")
    }
    assert pathways == {"map00002": "2.0"}


def test_an_active_feature_keeps_its_import_and_the_state_follows_the_table(tmp_path):
    feature = {"mge": {"enabled": True, "annotations": "old_dramv.tsv", "abundance": "tpm.tsv"}}
    config = project(tmp_path, {"functional_summary": feature})
    run_dir = tmp_path / "runs/a"
    stdout = plan(config)
    flags = command(stdout, "dramv_flag_correction", "dramv_flags.py")
    assert str(tmp_path / "old_dramv.tsv") in flags and "--producer-status" not in flags
    summary = command(stdout, "build_result_summary", "result_summary/scripts/publish_summary.py")
    sources, statuses = retained_summary_paths(summary)
    assert sources["dramv"] == str(run_dir / IMPORT_TABLE)
    # Before the fix the summary paired this imported table with the run's own DRAM-v status.
    assert "dramv" not in statuses
    table = run_dir / IMPORT_TABLE
    table.parent.mkdir(parents=True)
    table.write_text(DRAMV_HEADER + "v1\t1\t1\t300\tM\tK00001\told\n")
    (run_dir / "logs/result_summary/shared").mkdir(parents=True)
    publish_summary_inputs(stdout, table, native=False)
    run(summary)
    (row,) = read(run_dir / "results/result_summary/annotation.tsv")
    assert (row["dramv_ko_ids"], row["dramv_state"]) == ("K00001", "completed")
    origin = {r["source"]: r["origin"] for r in read(run_dir / "results/result_summary/sources.tsv")}
    assert origin["dramv"] == "imported"
