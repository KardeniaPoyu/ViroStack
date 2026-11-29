"""Every planned script command must parse with that script's own argparse.

Snakemake renders an empty ``{x:q}`` as nothing, not as ``''`` (``QuotedFormatter`` skips quoting
an empty field). A shell line ``--flag {params.x:q}`` with an empty value therefore leaves ``--flag``
without its argument, and the script stops with "expected one argument" when the job starts. An
optional option is built whole (``shlex.join(["--flag", value])`` or ``""``) instead.

The fingerprint scenarios record each planned command but only compare it with the baseline, and a
dry run never starts the script, so a command no script accepts went unnoticed (pilot of the
route-2 paper release: viral_annotation_tool for phabox and imgvr). These tests hand the rendered
commands to the scripts' own parsers; nothing after argument parsing runs.
"""

import concurrent.futures
import importlib.util
import json
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
BASELINES = ROOT / "tests/fingerprints"


def load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / f"scripts/{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


pf = load("plan_fingerprint")

# Runs a script up to its first successful parse_args, prints the parsed options as JSON and stops.
HARNESS = r"""
import argparse, json, runpy, sys
from pathlib import Path
script = sys.argv[1]
sys.argv = [script, *sys.argv[2:]]
sys.path.insert(0, str(Path(script).parent))
original = argparse.ArgumentParser.parse_args
def parse_args(self, args=None, namespace=None):
    parsed = original(self, args, namespace)
    print(json.dumps(vars(parsed), default=str))
    raise SystemExit(0)
argparse.ArgumentParser.parse_args = parse_args
runpy.run_path(script, run_name="__main__")
raise SystemExit("the script finished without calling parse_args")
"""
SEPARATORS = {"|", "||", "&&", ";", "<", ">", ">>", "2>", "&>", "2>&1"}


def script_calls(command: str, repo: Path) -> list[list[str]]:
    """``[script, *arguments]`` of every repository Python script the command starts."""
    calls, segment = [], []
    for token in [*shlex.split(command), ";"]:
        if token in SEPARATORS or token.startswith((">", "2>")):
            for index, word in enumerate(segment):
                path = Path(word)
                if word.endswith(".py") and path.is_absolute() and path.is_relative_to(repo):
                    calls.append(segment[index:])
                    break
            segment = []
        else:
            segment.append(token)
    return calls


def uses_argparse(script: str) -> bool:
    return "parse_args(" in Path(script).read_text()


def parse(call: list[str]) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, "-c", HARNESS, *call], capture_output=True, text=True, timeout=120)


def parse_all(calls: list[tuple[str, list[str]]]) -> dict[int, subprocess.CompletedProcess]:
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
        return dict(enumerate(pool.map(lambda item: parse(item[1]), calls)))


def failures(calls: list[tuple[str, list[str]]]) -> list[str]:
    results = parse_all(calls)
    return [
        f"{label}: {shlex.join(Path(c).name if i == 0 else c for i, c in enumerate(call))}\n"
        f"    {(results[n].stderr.strip().splitlines() or ['?'])[-1]}"
        for n, (label, call) in enumerate(calls)
        if results[n].returncode != 0
    ]


def test_snakemake_renders_an_empty_quoted_field_as_nothing():
    utils = pytest.importorskip("snakemake.utils")
    assert utils.format("x --flag {value:q} --next", value="") == "x --flag  --next"
    assert utils.format("x --flag {value:q} --next", value="a b") == "x --flag 'a b' --next"


def test_every_command_of_the_fingerprint_scenarios_parses():
    """scripts/plan_fingerprint.py check keeps these records equal to the current plan."""
    calls = []
    for path in sorted(BASELINES.glob("*.json")):
        if path.name.startswith("_"):
            continue
        record = json.loads(path.read_text())
        for job in record.get("jobs", []):
            command = job.get("command")
            if not command:
                continue
            command = command.replace("<REPO>", str(ROOT)).replace("<PROJECT>", "/fixture/project")
            for call in script_calls(command, ROOT):
                if uses_argparse(call[0]):
                    calls.append((f"{path.stem} {job['rule']}", call))
    unique = list({json.dumps(call): (label, call) for label, call in calls}.values())
    assert len(unique) > 100, "the fingerprint records name fewer script commands than expected"
    problems = failures(unique)
    assert not problems, "planned commands the script refuses:\n" + "\n".join(problems)


def plan(tmp_path: Path, modules: dict, adjust=None) -> list[dict]:
    """Jobs (with their real commands) of a dry run of the fingerprint fixture project."""
    if not shutil.which("snakemake"):
        pytest.skip("Snakemake is not installed")
    project = tmp_path / "project"
    config = pf.make_project(project, modules)
    if adjust:
        adjust(project)
    completed = pf.dry_run(config, project)
    assert completed.returncode == 0, completed.stdout + completed.stderr
    return pf.parse_jobs(completed.stdout, lambda line: line)


def rule_calls(jobs: list[dict], rules: set[str]) -> list[tuple[str, list[str]]]:
    calls = []
    for job in jobs:
        if job["rule"] in rules:
            for call in script_calls(job["command"], ROOT):
                calls.append((f"{job['rule']} {job['wildcards']}", call))
    return calls


def parsed_options(calls):
    results = parse_all(calls)
    problems = [
        f"{label}: {results[n].stderr.strip()}" for n, (label, _) in enumerate(calls) if results[n].returncode
    ]
    assert not problems, "\n".join(problems)
    return [json.loads(results[n].stdout) for n in range(len(calls))]


@pytest.mark.parametrize("dramv_context", [False, True])
def test_viral_annotation_commands_parse_with_run_tool_for_every_tool(tmp_path, dramv_context):
    tools = {"genomad": True, "phabox": True, "imgvr": True, "eggnog": True, "dramv": True}
    jobs = plan(
        tmp_path,
        {
            "viral_annotation": {
                "enabled": True,
                "parameters": {"tools": tools, "dramv_context": dramv_context},
            }
        },
    )
    calls = rule_calls(jobs, {"viral_annotation_tool", "viral_annotation_genomad"})
    options = {item["tool"]: item for item in parsed_options(calls)}
    assert set(options) == set(tools)
    project = tmp_path / "project"
    assert options["eggnog"]["proteins"] == str(project / "proteins.faa")
    for tool in ("genomad", "phabox", "imgvr", "dramv"):
        assert options[tool]["proteins"] == "", tool
    for tool, item in options.items():
        assert item["database"] == str(project / "db"), tool
        assert item["input"] == str(project / "catalog.fna"), tool
    assert (options["dramv"]["context_fasta"] is not None) is dramv_context
    assert (options["dramv"]["affi"] is not None) is dramv_context


def test_viral_detection_commands_parse_for_every_caller(tmp_path):
    jobs = plan(
        tmp_path,
        {
            "viral_detection": {
                "enabled": True,
                "parameters": {"tools": {"vibrant": True, "virsorter2": True, "deepvirfinder": True}},
            }
        },
    )
    options = parsed_options(rule_calls(jobs, {"viral_caller"}))
    by_tool = {item["tool"]: item for item in options}
    assert set(by_tool) == {"vibrant", "virsorter2", "deepvirfinder"}
    assert by_tool["virsorter2"]["models"] == "" and by_tool["virsorter2"]["script"] == ""
    assert by_tool["vibrant"]["models"] and by_tool["vibrant"]["script"] == ""
    assert by_tool["deepvirfinder"]["models"] and by_tool["deepvirfinder"]["script"]


def test_sample_summary_without_a_catalog_parses(tmp_path):
    jobs = plan(tmp_path, {"sample_summary": {"enabled": True}})
    (options,) = parsed_options(rule_calls(jobs, {"sample_summary_tables"}))
    assert options["catalog"] is None
    assert "catalog" not in options["tables"]


def test_host_tree_build_with_one_outgroup_parses(tmp_path):
    def manifests(project):
        databases = yaml.safe_load((project / "databases.yaml").read_text())
        databases["iphop"]["manifest"] = str(project / "table.tsv")
        databases["gtdb"]["manifest"] = str(project / "table.tsv")
        (project / "databases.yaml").write_text(yaml.safe_dump(databases))

    parameters = {
        "mode": "custom",
        "build_trees": True,
        "taxonomy": "table.tsv",
        "gtdb_release": "r220",
        "compatibility_evidence": "table.tsv",
        "bacteria_outgroup": "p__Patescibacteria",
    }
    jobs = plan(
        tmp_path,
        {"host_prediction": {"enabled": True, "parameters": parameters}},
        adjust=manifests,
    )
    (options,) = parsed_options(rule_calls(jobs, {"host_build_trees"}))
    assert options["bacteria_outgroup"] == "p__Patescibacteria"
    assert options["archaea_outgroup"] == ""


def test_iphop_work_directory_is_not_a_rule_output(tmp_path):
    """Snakemake deletes a failed job's outputs; iPHoP's finished steps must survive for the retry."""
    jobs = plan(tmp_path, {"host_prediction": {"enabled": True, "parameters": {"mode": "default"}}})
    (options,) = parsed_options(rule_calls(jobs, {"host_prediction"}))
    work, out = Path(options["work"]), Path(options["out"])
    assert work.parts[-3:] == ("work", "host_prediction", "prediction")
    assert out not in work.parents and work != out


def test_phrog_metadata_without_hhm_profiles_parses(tmp_path):
    parameters = {"phrog_metadata": {"enabled": True, "annotation_table": "table.tsv"}}
    jobs = plan(tmp_path, {"reference_annotation": {"enabled": True, "parameters": parameters}})
    (options,) = parsed_options(rule_calls(jobs, {"reference_phrog_metadata"}))
    assert options["hhm_dir"] == ""
