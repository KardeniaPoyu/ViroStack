"""`check` sees the sample inputs a rule asks for lazily (input functions), for every enabled module.

Regression: with an existing viral catalog plus reads and only viral_abundance enabled, `check`
exited 0 with missing reads and skipped the read intake checks, because `--list-rules` never
evaluates input functions and only a hand-kept list of modules was resolved afterwards.
"""

import gzip
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from control.modules import all_rule_files  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from control.config import resolve_input_functions

needs_snakemake = pytest.mark.skipif(
    shutil.which("snakemake") is None, reason="Snakemake controller unavailable"
)
OLD = 1_600_000_000
SAMPLE_ACCESSORS = re.compile(r"CTX\.(reads|contigs|candidates|catalog|proteins|data_path)\(")


def fastq(path, names):
    path.write_bytes(gzip.compress("".join(f"@{n}\nACGT\n+\nIIII\n" for n in names).encode()))
    os.utime(path, (OLD, OLD))
    return path


def abundance_project(tmp_path, read1, read2):
    (tmp_path / "catalog.fna").write_text(">vOTU1\nACGTACGTACGT\n")
    (tmp_path / "samples.tsv").write_text(
        f"sample\tread1\tread2\tcontigs\tviral_candidates\nS1\t{read1}\t{read2}\t\t\n"
    )
    config = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "virome",
        "samples": "samples.tsv",
        "run": {"directory": "runs/a"},
        "inputs": {"viral_catalog": "catalog.fna"},
        "modules": {"viral_abundance": {"enabled": True}},
    }
    path = tmp_path / "config.yaml"
    path.write_text(yaml.safe_dump(config))
    return path


def check(config):
    return subprocess.run(
        [sys.executable, str(ROOT / "scripts/pipeline.py"), "check", "--config", str(config)],
        capture_output=True,
        text=True,
    )


def report(result):
    return json.loads(result.stdout[: result.stdout.rindex("}") + 1])


@needs_snakemake
def test_missing_reads_of_viral_abundance_fail_check(tmp_path):
    result = check(abundance_project(tmp_path, "absent_1.fq.gz", "absent_2.fq.gz"))
    data = report(result)
    expected = sorted(str(tmp_path / f"absent_{i}.fq.gz") for i in (1, 2))
    assert result.returncode == 2, result.stderr
    assert data["missing_paths"] == expected
    assert set(expected) <= set(data["input_paths"])


@needs_snakemake
def test_existing_reads_of_viral_abundance_get_the_intake_check(tmp_path):
    fastq(tmp_path / "s_1.fq.gz", ["r1", "r2", "r3"])
    fastq(tmp_path / "s_2.fq.gz", ["r1", "r2"])
    result = check(abundance_project(tmp_path, "s_1.fq.gz", "s_2.fq.gz"))
    data = report(result)
    assert data["missing_paths"] == []
    assert [item["code"] for item in data["intake_problems"]] == ["INT002"]
    assert result.returncode == 2


@needs_snakemake
def test_reads_resolved_at_parse_time_also_get_the_intake_check(tmp_path):
    """microdiversity resolves reads in the workflow, not in pipeline.py's own context."""
    fastq(tmp_path / "s_1.fq.gz", ["r1", "r2", "r3"])
    fastq(tmp_path / "s_2.fq.gz", ["r1", "r2"])
    config = abundance_project(tmp_path, "s_1.fq.gz", "s_2.fq.gz")
    data = yaml.safe_load(config.read_text())
    data["modules"] = {"microdiversity": {"enabled": True}}
    config.write_text(yaml.safe_dump(data))
    result = check(config)
    assert [item["code"] for item in report(result)["intake_problems"]] == ["INT002"]
    assert result.returncode == 2


@needs_snakemake
def test_lazily_required_read_columns_keep_their_error_code(tmp_path):
    result = check(abundance_project(tmp_path, "", ""))
    assert result.returncode == 2
    assert "ERROR [CFG015]" in result.stderr and "RUN001" not in result.stderr


class Rule:
    def __init__(self, inputs, wildcards):
        self.input = inputs
        self.wildcard_names = set(wildcards)


class Ctx:
    samples = ["A", "B"]


def test_input_functions_are_called_once_per_sample_and_other_wildcards_are_skipped():
    calls = []

    class Wrapped:  # what ancient()/directory() around a function looks like to Snakemake
        class _file:
            callable = staticmethod(lambda wc: calls.append(("wrapped", wc.sample)))

    rules = [
        Rule([lambda wc: calls.append(("reads", wc.sample)), "plain.txt", Wrapped()], ["sample"]),
        Rule([lambda wc: calls.append(("tool", wc.tool))], ["sample", "tool"]),
        Rule([lambda wc: calls.append(("shared", None))], ["database"]),
    ]
    resolve_input_functions(Ctx(), rules)
    assert calls == [("reads", "A"), ("wrapped", "A"), ("reads", "B"), ("wrapped", "B"), ("shared", None)]


def test_every_lazy_sample_input_is_reachable_through_the_sample_wildcard():
    """resolve_input_functions skips a function that needs another wildcard, so none may."""
    offenders = []
    for path in all_rule_files(ROOT):
        for number, line in enumerate(path.read_text().splitlines(), 1):
            if "lambda wc" in line and SAMPLE_ACCESSORS.search(line):
                others = set(re.findall(r"\bwc\.(\w+)", line)) - {"sample"}
                if others:
                    offenders.append(f"{path.relative_to(ROOT)}:{number}: {line.strip()}")
    assert not offenders, "\n".join(offenders)
