"""result_summary's long abundance table holds one abundance set (audit V48, goal audit-batch5 A5).

Audit case: viral_abundance enabled with its default policy (CoverM primary) and only
`result_summary.imports.tpm` set to a strict TPM matrix. `check` and `plan` accepted it, the rule filled
the three missing matrices from viral_abundance one by one, and one abundance.tsv row read count 50,
TPM 0, RPKM 100, mean depth 5, with the state `succeeded` / `abundance=provided`.
mag_virus_integration reads this table's TPM by default.

Now: no import gives the run's own four matrices; four imported matrices give those four; some imported
and not the others stop `check` and `plan` with CFG022 and a NEXT line, and the summary script refuses
such a mix itself. status.json and sources.tsv say which set (origin) and which policy.
"""

import csv
import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

from retained_summary_test_support import retained_input_args

ROOT = Path(__file__).resolve().parents[1]
PIPELINE = ROOT / "scripts/pipeline.py"
SUMMARY = ROOT / "modules/result_summary/scripts/retained_build.py"
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control import errors  # noqa: E402

MATRICES = {
    "counts": "votu_counts_breadth_filtered.tsv",
    "tpm": "votu_tpm.tsv",
    "rpkm": "votu_rpkm.tsv",
    "mean_depth": "votu_mean_depth.tsv",
}
# The run's own primary set and an imported strict set: different values in every matrix.
OWN = {"counts": 50, "tpm": 7, "rpkm": 100, "mean_depth": 5}
STRICT = {"counts": 8, "tpm": 0, "rpkm": 3, "mean_depth": 1}
needs_snakemake = pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake is not installed")


def write_set(folder: Path, values: dict) -> dict:
    folder.mkdir(parents=True, exist_ok=True)
    paths = {}
    for name, filename in MATRICES.items():
        (folder / filename).write_text(f"vOTU\tS1\nv1\t{values[name]}\n")
        paths[name] = str(folder / filename)
    return paths


def project(tmp_path: Path, imports: dict) -> Path:
    (tmp_path / "samples.tsv").write_text("sample\tread1\tread2\nS1\tr1.fq\tr2.fq\n")
    for name in ("r1.fq", "r2.fq"):
        (tmp_path / name).write_text("@read\nACGT\n+\nIIII\n")
    (tmp_path / "catalog.fna").write_text(">v1\nACGTACGT\n")
    (tmp_path / "databases.yaml").write_text("{}\n")
    config = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "run": {"directory": "runs/a"},
        "databases": "databases.yaml",
        "inputs": {"viral_catalog": "catalog.fna"},
        "modules": {
            "viral_abundance": {"enabled": True},
            "result_summary": {"enabled": True, "parameters": {"imports": imports}},
        },
    }
    path = tmp_path / "config.yaml"
    path.write_text(yaml.safe_dump(config))
    return path


def pipeline(command: str, config: Path) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(PIPELINE), command, "--config", str(config)],
        capture_output=True,
        text=True,
    )


def summary_command(plan: str) -> str:
    return next(
        line
        for line in plan.splitlines()
        if line.startswith("Shell command: ") and "result_summary/scripts/publish_summary.py" in line
    )


def refused(result: subprocess.CompletedProcess, *words: str) -> None:
    assert result.returncode == 2, result.stdout + result.stderr
    lines = result.stderr.splitlines()
    error = next(i for i, line in enumerate(lines) if line.startswith("ERROR [CFG022]"))
    assert lines[error + 1].startswith("NEXT: "), lines
    for word in words:
        assert word in result.stderr, (word, result.stderr)


@needs_snakemake
@pytest.mark.parametrize("named", [["tpm"], ["counts", "tpm", "rpkm"]])
def test_check_and_plan_stop_a_partial_import_with_cfg022(tmp_path, named):
    strict = write_set(tmp_path / "strict", STRICT)
    config = project(tmp_path, {name: strict[name] for name in named})
    for command in ("check", "plan"):
        refused(
            pipeline(command, config),
            "result_summary.imports sets " + ", ".join(named),
            "primary",
        )


@needs_snakemake
def test_plan_binds_one_set_whole(tmp_path):
    (tmp_path / "own").mkdir()
    plan = pipeline("plan", project(tmp_path / "own", {}))
    assert plan.returncode == 0, plan.stdout + plan.stderr
    command = summary_command(plan.stdout)
    for filename in MATRICES.values():
        assert f"results/viral_abundance/coverm_primary/{filename}" in command
    (tmp_path / "imported").mkdir()
    strict = write_set(tmp_path / "strict", STRICT)
    plan = pipeline("plan", project(tmp_path / "imported", strict))
    assert plan.returncode == 0, plan.stdout + plan.stderr
    command = summary_command(plan.stdout)
    assert "results/viral_abundance" not in command
    for path in strict.values():
        assert path in command


def run_summary(tmp_path: Path, sources: dict, status=None) -> tuple[subprocess.CompletedProcess, Path]:
    (tmp_path / "catalog.fna").write_text(">v1\nACGTACGT\n")
    out = tmp_path / "run/results/result_summary"
    command = [sys.executable, str(SUMMARY), "--catalog", str(tmp_path / "catalog.fna")]
    selection = retained_input_args(sources, abundance_status=status)
    command += [*selection, "--metadata", "", "--out", str(out)]
    return subprocess.run(command, capture_output=True, text=True), out


def own_set(tmp_path: Path) -> dict:
    """The run's own primary set, where viral_abundance writes it, with the folder's status record."""
    folder = tmp_path / "run/results/viral_abundance/coverm_primary"
    paths = write_set(folder, OWN)
    (folder / "status.json").write_text(json.dumps({"state": "succeeded", "policy": "coverm_primary"}))
    return paths


def read(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_the_summary_refuses_the_audit_mix_of_two_sets(tmp_path):
    sources = own_set(tmp_path)
    sources["tpm"] = write_set(tmp_path / "strict", STRICT)["tpm"]
    result, out = run_summary(tmp_path, sources)
    assert result.returncode != 0
    assert "not one set" in result.stderr and "CFG022" in result.stderr
    assert not (out / "abundance.tsv").exists()


@pytest.mark.parametrize(
    "case, values, origin, policy",
    [("own", OWN, "this_run", "primary"), ("imported", STRICT, "imported", "explicit")],
)
def test_one_row_carries_one_set_and_says_which(tmp_path, case, values, origin, policy):
    sources = own_set(tmp_path) if case == "own" else write_set(tmp_path / "strict", STRICT)
    # The rule gives this run's own set its policy folder's status (CTX.summary_abundance_markers).
    status = str(Path(sources["tpm"]).parent / "status.json") if case == "own" else None
    result, out = run_summary(tmp_path, sources, status)
    assert result.returncode == 0, result.stderr
    (row,) = read(out / "abundance.tsv")
    # Every value of the row comes from the set's own matrices (the values written above).
    assert {name: float(row[name if name != "counts" else "count"]) for name in MATRICES} == values
    status = json.loads((out / "status.json").read_text())
    assert (
        status["abundance"],
        status["abundance_origin"],
        status["abundance_policy"],
    ) == (
        "completed",
        origin,
        policy,
    )
    rows = {r["source"]: r for r in read(out / "sources.tsv")}
    for name in MATRICES:
        assert (rows[name]["state"], rows[name]["origin"]) == ("completed", origin)
        assert rows[name]["path"] == str(Path(sources[name]).resolve())


def test_without_abundance_the_set_is_disabled(tmp_path):
    result, out = run_summary(tmp_path, {})
    assert result.returncode == 0, result.stderr
    status = json.loads((out / "status.json").read_text())
    assert (
        status["abundance"],
        status["abundance_origin"],
        status["abundance_policy"],
    ) == (
        "disabled",
        "",
        "",
    )
    assert read(out / "abundance.tsv") == []


def test_cfg022_is_documented_with_a_next_step():
    info = errors.REGISTRY["CFG022"]
    assert "all four" in info.next_step and "default_policy" in info.next_step
    assert "## CFG022" in (ROOT / "docs/usage/errors.md").read_text()


@needs_snakemake
def test_known_external_policies_cannot_be_mixed(tmp_path):
    primary = write_set(tmp_path / "primary", OWN)
    strict = write_set(tmp_path / "strict", STRICT)
    for policy in ("primary", "strict"):
        (tmp_path / policy / "status.json").write_text(
            json.dumps({"state": "completed", "policy": f"coverm_{policy}"})
        )
    mixed = {**primary, "tpm": strict["tpm"]}
    config = project(tmp_path, mixed)
    for action in ("check", "plan"):
        refused(pipeline(action, config), "primary", "strict")
    result, out = run_summary(tmp_path, mixed)
    assert result.returncode != 0 and "primary" in result.stderr and "strict" in result.stderr
    assert not (out / "abundance.tsv").exists()
