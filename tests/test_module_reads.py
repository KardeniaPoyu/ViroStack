"""The module graph derived from the planned jobs, and its comparison with the declarations."""

import importlib.util
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import module_reads as mr  # noqa: E402

RUN = mr.RUN


def job(rule, inputs=(), outputs=(), command=""):
    return {
        "rule": rule,
        "wildcards": {},
        "input": [RUN + path for path in inputs],
        "output": [RUN + path for path in outputs],
        "command": command,
    }


def record(*jobs):
    return {"scenario": "synthetic", "status": "ok", "code": {}, "jobs": list(jobs)}


@pytest.fixture(scope="module")
def graph():
    return mr.derive(mr.baseline_records())


@pytest.fixture
def recorded():
    return json.loads(mr.OPEN_READS.read_text())


def with_requires(monkeypatch, module, requires):
    """The declarations of the checkout, with the ``requires`` of one module replaced."""
    original = mr.describe

    def changed(directory):
        manifest = original(directory)
        return {**manifest, "requires": requires} if Path(directory).name == module else manifest

    monkeypatch.setattr(mr, "describe", changed)


def test_a_read_is_an_input_that_a_job_of_another_module_writes():
    graph = mr.derive(
        [
            record(
                job("x_qc", outputs=["results/qc/S1/reads_1.fq.gz"]),
                job("x_bins", outputs=["results/mag_catalog/genomes"]),
                job(
                    "x_reader",
                    inputs=["results/qc/S1/reads_1.fq.gz", "results/mag_catalog/genomes/a.fa"],
                    outputs=["results/crispr/hits.tsv"],
                ),
            )
        ]
    )
    assert graph.reads["crispr"] == {
        "qc": {"results/qc/{sample}/reads_1.fq.gz"},
        "mag_catalog": {"results/mag_catalog/genomes/a.fa"},
    }


def test_a_job_of_no_module_passes_its_reads_on():
    graph = mr.derive(
        [
            record(
                job("x_catalog", outputs=["results/viral_catalog/representatives.fna"]),
                job(
                    "x_shared",
                    inputs=["results/viral_catalog/representatives.fna"],
                    outputs=["work/genes/proteins.faa"],
                ),
                job("x_defense", inputs=["work/genes/proteins.faa"], outputs=["results/defense/tables.json"]),
            )
        ]
    )
    assert graph.reads["defense"] == {"viral_catalog": {"results/viral_catalog/representatives.fna"}}


def test_a_path_only_the_command_names_is_reported(recorded):
    graph = mr.derive(
        [
            record(
                job("x_catalog", outputs=["results/viral_catalog/representatives.fna"]),
                job(
                    "x_hidden",
                    outputs=["results/defense/tables.json"],
                    command=f"tool --fasta {RUN}results/viral_catalog/representatives.fna",
                ),
            )
        ]
    )
    [problem] = [p for p in mr.declaration_problems(graph, recorded) if "x_hidden" in p]
    assert "defense" in problem and "not in its input" in problem


def test_the_declarations_agree_with_the_planned_reads(graph, recorded):
    assert mr.declaration_problems(graph, recorded) == []
    assert graph.planned == set(mr.MODULES)


def test_an_undeclared_read_fails(graph, recorded, monkeypatch):
    with_requires(monkeypatch, "crispr", [{"optional": "sample_assembly"}])
    [problem] = mr.declaration_problems(graph, recorded)
    assert problem.startswith("crispr: reads viral_catalog and does not declare it")


def test_a_requirement_nothing_reads_fails(graph, recorded, monkeypatch):
    with_requires(monkeypatch, "euk_rrna", [{"optional": "sample_assembly"}, {"optional": "mag_set@1"}])
    assert mr.declaration_problems(graph, recorded) == [
        "euk_rrna: requires mag_set@1, which no planned job of the module reads"
    ]


def test_the_open_list_is_exact_in_both_directions(graph, recorded):
    listed = recorded["no_product_type"]["viral_quality"]["viral_detection"]
    gone = listed.pop()
    listed.append("results/viral_detection/never.tsv")
    problems = mr.declaration_problems(graph, recorded)
    assert len(problems) == 2
    assert any(gone in p and "under no product type" in p for p in problems)
    assert any("never.tsv" in p and "remove it" in p for p in problems)


def test_the_conformance_check_fails_on_a_disagreement(tmp_path, monkeypatch, recorded, capsys):
    spec = importlib.util.spec_from_file_location(
        "module_conformance", ROOT / "scripts/module_conformance.py"
    )
    conformance = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(conformance)
    del recorded["not_declared"]["host_prediction"]
    changed = mr.REPO / "tests/module-reads-open.json"
    monkeypatch.setattr(type(changed), "read_text", reading(changed, json.dumps(recorded)))
    assert conformance.main([]) == 1
    assert "host_prediction: reads viral_catalog and does not declare it" in capsys.readouterr().out


def reading(path, text):
    original = Path.read_text
    return lambda self, *args, **kwargs: text if self == path else original(self, *args, **kwargs)
