"""result_summary writes only the public state words of lib/states.py (decision B5-D4, goal audit-batch5 A5).

`summary/build.py` wrote `provided` for an imported table and `not_run` for an absent source, as states,
and rewrote a producer's `completed` as `succeeded`. `provided` says where a table came from, not how its
step ended: an import is now `completed` (it was read and checked) with `origin` `imported` in
sources.tsv; an absent source is `disabled`; a producer's state is copied in the public vocabulary.
"""

import csv
import json
import subprocess
import sys
from pathlib import Path

from retained_summary_test_support import retained_input_args

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow/scripts"
sys.path.insert(0, str(SCRIPTS))
from lib.states import PUBLIC  # noqa: E402

DRAMV = "scaffold\tgene_position\tstart_position\tend_position\tamg_flags\tko_id\tkegg_hit\n"


def read(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def summary(tmp_path):
    (tmp_path / "catalog.fna").write_text(">v1\nACGT\n>v2\nAAAA\n")
    (tmp_path / "dramv.tsv").write_text(DRAMV + "v1\t1\t1\t3\tM\tK00001\thit\n")
    (tmp_path / "phabox.tsv").write_text("Accession\tLineage\tTYPE\nv1\tfamily:F\tvirulent\n")
    (tmp_path / "genomad.tsv").write_text("seq_name\tlineage\tagreement\ttaxid\n")
    statuses = {}
    for tool, word in (
        ("phabox", "succeeded"),
        ("genomad", "no_hits"),
    ):  # an earlier and a public word
        (tmp_path / f"{tool}_status.json").write_text(json.dumps({"state": word}))
        statuses[tool] = str(tmp_path / f"{tool}_status.json")
    for name in ("counts", "tpm", "rpkm", "mean_depth"):
        (tmp_path / f"{name}.tsv").write_text("vOTU\tS1\nv1\t1\nv2\t0\n")
    sources = {t: str(tmp_path / f"{t}.tsv") for t in ("dramv", "phabox", "genomad")}
    sources |= {name: str(tmp_path / f"{name}.tsv") for name in ("counts", "tpm", "rpkm", "mean_depth")}
    out = tmp_path / "out"
    command = [
        sys.executable,
        str(ROOT / "modules/result_summary/scripts/retained_build.py"),
        "--catalog",
        str(tmp_path / "catalog.fna"),
    ]
    command += [*retained_input_args(sources, statuses), "--metadata", ""]
    result = subprocess.run(command + ["--out", str(out)], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    return out


def test_every_state_word_is_public_and_the_origin_is_apart(tmp_path):
    out = summary(tmp_path)
    rows = read(out / "annotation.tsv")
    words = {
        value
        for row in rows
        for key, value in row.items()
        if key.endswith("_state") and key != "checkv_contamination_state"
    }
    assert words <= PUBLIC, words - PUBLIC
    sources = {row["source"]: row for row in read(out / "sources.tsv")}
    assert {row["state"] for row in sources.values()} <= PUBLIC
    assert {
        name: (sources[name]["state"], sources[name]["origin"])
        for name in ("dramv", "phabox", "genomad", "iphop")
    } == {
        "dramv": ("completed", "imported"),
        "phabox": ("completed", "this_run"),
        "genomad": ("no_hits", "this_run"),
        "iphop": ("disabled", ""),
    }
    assert rows[0]["dramv_state"] == "completed" and rows[0]["phabox_state"] == "completed"
    status = json.loads((out / "status.json").read_text())
    assert {status[key] for key in ("state", "abundance", "lifestyle", "host")} <= PUBLIC
    # A standalone build writes no old report: they are copies of lifestyle_summary and host_summary,
    # published by the plan's publish step (owner decision 2026-12-21).
    assert (status["lifestyle"], status["host"]) == ("disabled", "disabled")


def test_an_extension_reads_the_words_and_writes_public_states(tmp_path):
    out = summary(tmp_path)
    command = [
        sys.executable,
        str(ROOT / "modules/lifestyle_summary/scripts/evidence.py"),
    ]
    for flag, name in (
        ("annotation", "annotation.tsv"),
        ("abundance", "abundance.tsv"),
        ("summary-status", "status.json"),
        ("sources", "sources.tsv"),
    ):
        command += [f"--{flag}", str(out / name)]
    result = subprocess.run(command + ["--output", str(tmp_path / "ext")], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    record = json.loads((tmp_path / "ext/lifestyle_status.json").read_text())
    assert record["state"] == "completed" and set(record["source_states"].values()) <= PUBLIC
