"""DeepVirFinder: predictions must match the input exactly, and the script must not hide failures."""

import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts/catalogs"))
from validate_dvf import validate  # noqa: E402

LONG = "ACGT" * 600  # 2400 bp
HEADER = "name\tlen\tscore\tpvalue\n"


def files(tmp_path, rows, sequences=None):
    sequences = sequences or {
        "v1 sample=A": LONG,
        "v2": LONG + "ACGT",
        "short": "ACGT" * 10,
        "gappy": "N" * 2000 + "A" * 600,
    }
    query = tmp_path / "query.fna"
    query.write_text("".join(f">{name}\n{seq}\n" for name, seq in sequences.items()))
    table = tmp_path / "pred.txt"
    table.write_text(HEADER + "".join("\t".join(map(str, row)) + "\n" for row in rows))
    return table, query


def test_complete_predictions_are_accepted_and_filtered_sequences_ignored(tmp_path):
    table, query = files(tmp_path, [("v1 sample=A", 2400, 0.91, 0.01), ("v2", 2404, 0.2, 0.6)])
    assert validate(table, query, 2000) == 2


@pytest.mark.parametrize(
    "rows,message",
    [
        ([("v1 sample=A", 2400, 0.9, 0.01)], "not scored"),
        (
            [("v1 sample=A", 2400, 0.9, 0.01), ("v1 sample=A", 2400, 0.9, 0.01), ("v2", 2404, 0.1, 0.5)],
            "twice",
        ),
        ([("v1 sample=A", 2400, 1.7, 0.01), ("v2", 2404, 0.1, 0.5)], "outside"),
        ([("v1 sample=A", 0, 0.0, 1.0), ("v2", 2404, 0.1, 0.5)], "wrong length"),
        ([("v1 sample=A", 2400, 0.9, 0.0), ("v2", 2404, 0.1, 0.5), ("ghost", 2400, 0.5, 0.5)], "not given"),
        ([], "not scored"),
    ],
)
def test_incomplete_or_wrong_predictions_fail(tmp_path, rows, message):
    table, query = files(tmp_path, rows)
    with pytest.raises(ValueError, match=message):
        validate(table, query, 2000)


def test_protocol_patch_neither_hides_failures_nor_forks_a_threaded_parent():
    # The upstream script is not bundled; the patch that the run applies carries both changes.
    patch = (ROOT / "workflow/scripts/vendor/deepvirfinder/viro-stack.patch").read_text()
    removed = [line[1:] for line in patch.splitlines() if line.startswith("-") and not line.startswith("---")]
    added = "\n".join(
        line[1:] for line in patch.splitlines() if line.startswith("+") and not line.startswith("+++")
    )
    assert "        return head, 0, 0.0, 1.0" in removed
    assert "raise RuntimeError" in added
    assert added.index("torch.set_num_threads(1)") < added.index("torch.set_num_interop_threads(1)")
    assert "load_models_parent(args.model_dir)" in patch.split("torch.set_num_interop_threads(1)", 1)[1]


def test_batch_smaller_than_threads_is_refused_before_running(tmp_path):
    query = tmp_path / "in.fna"
    query.write_text(f">v1\n{LONG}\n")
    settings = {"deepvirfinder_min_length_bp": 2000, "deepvirfinder_batch_size": 8}
    result = subprocess.run(
        [sys.executable, str(ROOT / "workflow/scripts/catalogs/call_viruses.py"), "--tool", "deepvirfinder"]
        + [
            "--input",
            str(query),
            "--models",
            "models",
            "--script",
            "dvf.py",
            "--output",
            str(tmp_path / "o.tsv"),
        ]
        + [
            "--status",
            str(tmp_path / "s.json"),
            "--work",
            str(tmp_path / "work"),
            "--log",
            str(tmp_path / "l.log"),
        ]
        + ["--threads", "16", "--settings", json.dumps(settings)],
        capture_output=True,
        text=True,
    )
    assert result.returncode != 0 and "deepvirfinder_batch_size (8) must be at least" in result.stderr
