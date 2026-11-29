"""iPHoP runs in batches side by side, and a failed attempt keeps its working files."""

import json
import os
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

from test_extensions_helpers import host

# A stand-in for the iphop command: `split` cuts the FASTA like iphop split; `predict` records its
# call, how many predicts ran at once, whether it found files of an earlier attempt, and can fail
# once for one batch after writing a partial working file.
FAKE = r"""#!PYTHON
import json, os, sys, time
from pathlib import Path

args = sys.argv[1:]
value = lambda flag: args[args.index(flag) + 1]
if args[0] == "split":
    records, current = [], None
    for line in open(value("--input_file")):
        if line.startswith(">"):
            current = [line]
            records.append(current)
        elif current is not None:
            current.append(line)
    size = int(value("--n_seq"))
    for i in range(0, len(records), size):
        Path(value("--split_dir"), f"batch_{i // size:05d}.fna").write_text(
            "".join("".join(r) for r in records[i : i + size])
        )
    sys.exit(0)
fasta, out = Path(value("--fa_file")), Path(value("--out_dir"))
state = Path(os.environ["FAKE_IPHOP_STATE"])
running = state / "running"
running.mkdir(parents=True, exist_ok=True)
marker = running / fasta.stem
marker.touch()
time.sleep(0.3)
peak = len(list(running.iterdir()))
partial = out / "Wdir" / "blastgenomes.tsv"
with open(state / "calls.jsonl", "a") as h:
    h.write(json.dumps({"batch": fasta.stem, "threads": int(value("--num_threads")),
                        "wish": int(value("--max_thread_wish")), "concurrent": peak,
                        "resumed": partial.is_file()}) + "\n")
partial.parent.mkdir(parents=True, exist_ok=True)
partial.write_text("blast\n")
failed_once = state / "failed_once"
if fasta.stem == os.environ.get("FAKE_IPHOP_FAIL") and not failed_once.exists():
    failed_once.touch()
    marker.unlink()
    sys.exit(1)
ids = [l[1:].split()[0] for l in open(fasta) if l.startswith(">")]
for name in ("Host_prediction_to_genus_m90.tsv", "Host_prediction_to_genome_m90.tsv"):
    (out / name).write_text("Virus\tHost\n" + "".join(f"{i}\th\n" for i in ids))
(out / "Wdir" / "wishparsed.csv").write_text("Virus,LL\n" + "".join(f"{i},1\n" for i in ids))
marker.unlink()
"""


@pytest.fixture
def fake_iphop(tmp_path, monkeypatch):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    tool = bin_dir / "iphop"
    tool.write_text(FAKE.replace("PYTHON", sys.executable, 1))
    tool.chmod(0o755)
    state = tmp_path / "state"
    state.mkdir()
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ['PATH']}")
    monkeypatch.setenv("FAKE_IPHOP_STATE", str(state))
    monkeypatch.setattr(host, "BATCH_SIZE", 2)
    monkeypatch.setattr(host, "POLL_SECONDS", 0.05)
    return lambda: [json.loads(line) for line in (state / "calls.jsonl").read_text().splitlines()]


def predict(tmp_path, threads):
    query = tmp_path / "catalog.fna"
    query.write_text("".join(f">v{i} description\nACGTACGT\n" for i in range(7)))
    out = tmp_path / "results" / "prediction"
    work = tmp_path / "work" / "prediction"
    args = SimpleNamespace(query=str(query), out=str(out), work=str(work), database="db", threads=threads)
    host.predict(SimpleNamespace(**vars(args), custom_record=None))
    return out, work


def test_thread_groups_follow_the_allocation():
    assert host.thread_groups(56) == [16, 16, 16, 8]
    assert host.thread_groups(32) == [16, 16]
    assert host.thread_groups(8) == [8]


def test_batches_run_side_by_side_and_merge_once(tmp_path, fake_iphop):
    out, work = predict(tmp_path, threads=40)
    calls = fake_iphop()
    assert sorted(c["batch"] for c in calls) == [f"batch_{i:05d}" for i in range(4)]
    assert {c["threads"] for c in calls} <= {16, 8}
    assert all(c["wish"] == min(c["threads"], host.WISH_WORKERS) for c in calls)
    assert 1 < max(c["concurrent"] for c in calls) <= 3
    genus = (out / "native" / "Host_prediction_to_genus_m90.tsv").read_text().splitlines()
    assert genus[0] == "Virus\tHost" and sorted(genus[1:]) == sorted(f"v{i}\th" for i in range(7))
    assert len((out / "native" / "Wdir" / "wishparsed.csv").read_text().splitlines()) == 8
    record = json.loads((out / "predictions.json").read_text())
    assert record["batches"]["count"] == 4 and record["batches"]["concurrent_iphop_threads"] == [16, 16, 8]
    assert not str(work).startswith(str(out))


def test_failed_batch_keeps_working_files_for_the_next_attempt(tmp_path, fake_iphop, monkeypatch):
    monkeypatch.setenv("FAKE_IPHOP_FAIL", "batch_00001")
    with pytest.raises(ValueError, match="batch_00001"):
        predict(tmp_path, threads=8)
    work = tmp_path / "work" / "prediction"
    assert (work / "native" / "batch_00000" / ".done").is_file()
    assert (work / "native" / "batch_00001" / "Wdir" / "blastgenomes.tsv").is_file()
    out, _ = predict(tmp_path, threads=8)
    calls = fake_iphop()
    assert [c["batch"] for c in calls].count("batch_00000") == 1
    retry = [c for c in calls if c["batch"] == "batch_00001"]
    assert len(retry) == 2 and retry[1]["resumed"]
    assert (out / "native" / "Host_prediction_to_genome_m90.tsv").read_text().count("\n") == 8


def test_work_of_another_query_is_not_reused(tmp_path, fake_iphop):
    predict(tmp_path, threads=8)
    (tmp_path / "catalog.fna").write_text(">other\nACGT\n")
    args = SimpleNamespace(
        query=str(tmp_path / "catalog.fna"),
        out=str(tmp_path / "results" / "prediction"),
        work=str(tmp_path / "work" / "prediction"),
        database="db",
        threads=8,
        custom_record=None,
    )
    with pytest.raises(ValueError, match="another query or database"):
        host.predict(args)
    assert Path(args.work, "split.json").is_file()
