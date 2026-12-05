"""iPHoP runs in batches side by side, and a failed attempt keeps its working files."""

import json
import os
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

from test_extensions_helpers import host

# A stand-in for the iphop command: `split` cuts the FASTA like iphop split; `predict` needs the
# genome BLAST already in Wdir (the wrapper runs it first), drops contigs on the database's removal
# list or covered >= 50 % by one of its own queries (like iPHoP's add_local_viral), records its call,
# how many predicts ran at once and whether it found files of an earlier attempt, and can fail once
# for one batch after writing a partial working file.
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
blast = out / "Wdir" / "blastgenomes.tsv"
if not blast.is_file():
    sys.exit("no genome BLAST in Wdir")
hits = [line.split("\t") for line in blast.read_text().splitlines()]
removed = set(Path(value("--db_dir"), "db_infos", "List_contigs_removed_blast.tsv").read_text().split())
removed |= {t for _, t, cover in hits if float(cover) >= 50}
running = state / "running"
running.mkdir(parents=True, exist_ok=True)
marker = running / fasta.stem
marker.touch()
time.sleep(0.3)
peak = len(list(running.iterdir()))
partial = out / "Wdir" / "wish_partial"
with open(state / "calls.jsonl", "a") as h:
    h.write(json.dumps({"batch": fasta.stem, "threads": int(value("--num_threads")),
                        "wish": int(value("--max_thread_wish")), "concurrent": peak,
                        "resumed": partial.is_file()}) + "\n")
partial.write_text("wish\n")
failed_once = state / "failed_once"
if fasta.stem == os.environ.get("FAKE_IPHOP_FAIL") and not failed_once.exists():
    failed_once.touch()
    marker.unlink()
    sys.exit(1)
ids = [l[1:].split()[0] for l in open(fasta) if l.startswith(">")]
(out / "Host_prediction_to_genus_m90.tsv").write_text("Virus\tHost\n" + "".join(f"{i}\th\n" for i in ids))
(out / "Host_prediction_to_genome_m90.tsv").write_text(
    "Virus\tHost\n" + "".join(f"{q}\t{t}\n" for q, t, _ in hits if t not in removed)
)
(out / "Wdir" / "wishparsed.csv").write_text("Virus,LL\n" + "".join(f"{i},1\n" for i in ids))
marker.unlink()
"""

# A stand-in for blastn: one line per hit of each query, from FAKE_BLAST_HITS
# ({query: [[contig, target cover], ...]}), as query, contig, cover.
FAKE_BLASTN = r"""#!PYTHON
import json, os, sys
from pathlib import Path

args = sys.argv[1:]
value = lambda flag: args[args.index(flag) + 1]
hits = json.loads(os.environ.get("FAKE_BLAST_HITS", "{}"))
ids = [l[1:].split()[0] for l in open(value("-query")) if l.startswith(">")]
with open(value("-out"), "w") as out:
    for q in ids:
        for contig, cover in hits.get(q, []):
            out.write(f"{q}\t{contig}\t{cover}\n")
with open(Path(os.environ["FAKE_IPHOP_STATE"]) / "blast.jsonl", "a") as h:
    h.write(json.dumps({"query": Path(value("-query")).stem, "threads": int(value("-num_threads"))}) + "\n")
"""

# iPHoP's blast block parser and cover computation, reduced to the fake BLAST lines above.
FAKE_UTILITY = """
def yield_alignment_blocks(handle):
    for line in handle:
        q, t, cover = line.split()
        yield [{"qname": q, "tname": t, "cover": float(cover)}]


def compute_cov_and_ani(alns, logger):
    return 0, alns[0]["cover"], 0, 0, 0
"""


@pytest.fixture
def fake_iphop(tmp_path, monkeypatch):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    for name, script in (("iphop", FAKE), ("blastn", FAKE_BLASTN)):
        tool = bin_dir / name
        tool.write_text(script.replace("PYTHON", sys.executable, 1))
        tool.chmod(0o755)
    package = tmp_path / "pylib" / "iphop" / "modules"
    package.mkdir(parents=True)
    (package.parent / "__init__.py").write_text("")
    (package / "__init__.py").write_text("")
    (package / "utility.py").write_text(FAKE_UTILITY)
    for name in ("iphop", "iphop.modules", "iphop.modules.utility"):
        monkeypatch.delitem(sys.modules, name, raising=False)
    monkeypatch.syspath_prepend(str(tmp_path / "pylib"))
    # Run as a script, the wrapper's own folder (which holds iphop.py) comes first on the path.
    monkeypatch.syspath_prepend(str(Path(host.__file__).resolve().parent))
    database = tmp_path / "iphop_db"
    (database / "db" / "Host_Genomes").mkdir(parents=True)
    (database / "db_infos").mkdir()
    (database / "db_infos" / "List_contigs_removed_blast.tsv").write_text("listed_by_iphop\n")
    (database / "db_infos" / "Host_Genomes.tsv").write_text("Genome\n")
    state = tmp_path / "state"
    state.mkdir()
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ['PATH']}")
    monkeypatch.setenv("FAKE_IPHOP_STATE", str(state))
    monkeypatch.setattr(host, "BATCH_SIZE", 2)
    monkeypatch.setattr(host, "POLL_SECONDS", 0.05)
    return lambda name="calls": [
        json.loads(line) for line in (state / f"{name}.jsonl").read_text().splitlines()
    ]


def predict(tmp_path, threads, root=None):
    root = root or tmp_path
    query = tmp_path / "catalog.fna"
    if not query.exists():
        query.write_text("".join(f">v{i} description\nACGTACGT\n" for i in range(7)))
    out = root / "results" / "prediction"
    work = root / "work" / "prediction"
    args = SimpleNamespace(
        query=str(query), out=str(out), work=str(work), database=str(tmp_path / "iphop_db"), threads=threads
    )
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
    assert (work / "native" / "batch_00001" / "Wdir" / "wish_partial").is_file()
    out, _ = predict(tmp_path, threads=8)
    calls = fake_iphop()
    assert [c["batch"] for c in calls].count("batch_00000") == 1
    retry = [c for c in calls if c["batch"] == "batch_00001"]
    assert len(retry) == 2 and retry[1]["resumed"]
    assert (out / "native" / "Host_prediction_to_genus_m90.tsv").read_text().count("\n") == 8
    assert len(fake_iphop("blast")) == 4  # each batch's BLAST ran once, across both attempts


def test_work_of_another_query_is_not_reused(tmp_path, fake_iphop):
    predict(tmp_path, threads=8)
    (tmp_path / "catalog.fna").write_text(">other\nACGT\n")
    args = SimpleNamespace(
        query=str(tmp_path / "catalog.fna"),
        out=str(tmp_path / "results" / "prediction"),
        work=str(tmp_path / "work" / "prediction"),
        database=str(tmp_path / "iphop_db"),
        threads=8,
        custom_record=None,
    )
    with pytest.raises(ValueError, match="another query or database"):
        host.predict(args)
    assert Path(args.work, "split.json").is_file()


HITS = {"v0": [["contig_c", 10], ["contig_d", 10]], "v5": [["contig_c", 80]], "v6": [["listed_by_iphop", 90]]}


def genome_rows(out):
    return sorted((out / "native" / "Host_prediction_to_genome_m90.tsv").read_text().splitlines()[1:])


def test_batches_share_one_blast_removal_list(tmp_path, fake_iphop, monkeypatch):
    # v5 (batch 2) covers contig_c by 80 %, so iPHoP on the whole input drops contig_c for v0
    # (batch 0) too; batches must give that same answer.
    monkeypatch.setenv("FAKE_BLAST_HITS", json.dumps(HITS))
    out, work = predict(tmp_path, threads=32)
    assert genome_rows(out) == ["v0\tcontig_d"]
    blasts = fake_iphop("blast")
    assert sorted(b["query"] for b in blasts) == [f"batch_{i:05d}" for i in range(4)]
    listed = (work / "database" / "db_infos" / "List_contigs_removed_blast.tsv").read_text().split()
    assert listed == ["listed_by_iphop", "contig_c"]
    assert (work / "database" / "db").resolve() == (tmp_path / "iphop_db" / "db").resolve()
    record = json.loads((out / "predictions.json").read_text())["blast_removal_list"]
    assert record["added_contigs"] == 1 and record["base_contigs"] == 1
    monkeypatch.setattr(host, "BATCH_SIZE", 100)
    whole, _ = predict(tmp_path, threads=16, root=tmp_path / "whole")
    assert genome_rows(whole) == genome_rows(out)


def test_query_ids_iphop_would_rename_are_refused(tmp_path, fake_iphop):
    (tmp_path / "catalog.fna").write_text(">a/b\nACGT\n")
    with pytest.raises(ValueError, match="rename or drop"):
        predict(tmp_path, threads=8)
