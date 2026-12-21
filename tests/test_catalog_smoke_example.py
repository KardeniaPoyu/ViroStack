"""The catalog example's checker accepts what the workflow writes now and refuses a wrong result."""

import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))

from lib.states import write_status  # noqa: E402

EXAMPLE = ROOT / "examples/catalog-smoke"
ATTEMPT = "0" * 32


def python(*arguments):
    return subprocess.run([sys.executable, *map(str, arguments)], capture_output=True, text=True)


def lines(path, rows):
    path.write_text("".join("\t".join(map(str, row)) + "\n" for row in rows))


def read_fasta(folder):
    found = {}
    for path in sorted(folder.glob("*.fna")):
        for record in path.read_text().split(">")[1:]:
            name, _, sequence = record.partition("\n")
            found[name.split()[0]] = sequence.replace("\n", "")
    return found


@pytest.fixture
def finished(tmp_path):
    """The example project with the files a finished run leaves, its state written by the workflow's writer."""
    project = tmp_path / "project"
    made = python(EXAMPLE / "create_project.py", "--project", project)
    assert made.returncode == 0, made.stderr
    expected = json.loads((project / "expected.json").read_text())
    run = project / "runs/catalog-01"
    out = run / "results/viral_catalog"
    out.mkdir(parents=True)
    counts = {
        "candidate_count": expected["candidate_count"],
        "representative_count": expected["expected_clusters"],
    }
    write_status(out / "status.json", "completed", **counts)
    keys = list(expected["members"])
    rows = [(key.replace("/", "__"), *key.split("/"), expected["sequence_length"]) for key in keys]
    lines(
        out / "members.tsv",
        [("joint_id", "sample_id", "original_id", "length", "sequence_sha256")]
        + [(*row, expected["members"][key]) for row, key in zip(rows, keys)],
    )
    groups = [[key.replace("/", "__") for key in group] for group in expected["groups"]]
    pairs = [(group[0], member) for group in groups for member in group]
    lines(out / "membership.tsv", [("representative_id", "member_id"), *pairs])
    lines(out / "clusters.tsv", [(group[0], ",".join(group)) for group in groups])
    sequences = read_fasta(project / "inputs")
    heads = [group[0] for group in expected["groups"]]
    (out / "representatives.fna").write_text(
        "".join(f">{key.replace('/', '__')}\n{sequences[key.split('/')[1]]}\n" for key in heads)
    )
    record = json.dumps({"attempt": ATTEMPT, "state": "succeeded"})
    folder = run / "provenance/attempts" / ATTEMPT
    folder.mkdir(parents=True)
    (folder / "record.json").write_text(record)
    (run / "provenance/latest-attempt.json").write_text(record)
    return project


def test_a_finished_run_is_accepted(finished):
    result = python(finished / "check_expected.py", "--project", finished)
    assert result.returncode == 0, result.stderr


def test_another_grouping_is_refused(finished):
    table = finished / "runs/catalog-01/results/viral_catalog/membership.tsv"
    header, *rows = table.read_text().splitlines()
    member = rows[0].split("\t")[1]
    table.write_text("\n".join([header, *rows[:-1], f"{member}\t{rows[-1].split(chr(9))[1]}"]) + "\n")
    assert python(finished / "check_expected.py", "--project", finished).returncode != 0
