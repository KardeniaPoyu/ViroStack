"""The native catalog publishes only the current attempt's identity-bound artifacts."""

import hashlib
import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[3]
BUILD = ROOT / "modules/viral_catalog/scripts/build_catalog.py"
spec = importlib.util.spec_from_file_location("catalog_native_products", BUILD)
catalog = importlib.util.module_from_spec(spec)
spec.loader.exec_module(catalog)


def finish(tmp_path, cluster_text, members):
    candidates = tmp_path / "input.fna"
    candidates.write_text(">x\nACGT\n>y\nAAGT\n")
    script = tmp_path / "aniclust.py"
    script.write_text(
        "from pathlib import Path\n"
        "from sys import argv\n"
        f"Path(argv[argv.index('--out') + 1]).write_text({cluster_text!r})\n"
    )
    options = {
        "ani_method": "unique_columns",
        "aniclust_script": str(script),
        "ani_percent": 95,
        "shorter_sequence_coverage_percent": 85,
    }
    return subprocess.run(
        [
            sys.executable,
            str(BUILD),
            "--step",
            "finish",
            "--allseq",
            str(candidates),
            "--members",
            str(members),
            "--output",
            str(tmp_path / "results"),
            "--work",
            str(tmp_path / "work"),
            "--log",
            str(tmp_path / "log"),
            "--settings",
            json.dumps(options),
        ],
        capture_output=True,
        text=True,
        check=False,
    )


def candidate_manifest(tmp_path, sequence_x="ACGT", length_x=4):
    path = tmp_path / "members.tsv"
    rows = [("x", sequence_x, length_x), ("y", "AAGT", 4)]
    path.write_text(
        "joint_id\tsample_id\tlength\tsequence_sha256\n"
        + "".join(
            f"{name}\ts1\t{length}\t{hashlib.sha256(seq.encode()).hexdigest()}\n"
            for name, seq, length in rows
        )
    )
    return path


def test_native_representatives_must_belong_to_their_own_clusters(tmp_path):
    source = candidate_manifest(tmp_path)
    result = finish(tmp_path, "x\ty\ny\tx\n", source)
    assert result.returncode != 0
    assert "not among their own members" in result.stderr
    assert not (tmp_path / "results/clusters.tsv").exists()
    assert not (tmp_path / "results/status.json").exists()
    assert finish(tmp_path, "x\tx,y\n", source).returncode == 0
    assert (tmp_path / "results/membership.tsv").read_text() == "representative_id\tmember_id\nx\tx\nx\ty\n"


@pytest.mark.parametrize("sequence,length", [("CCGT", 4), ("ACGT", 5)])
def test_native_finish_rejects_stale_manifest_for_same_candidate_id(tmp_path, sequence, length):
    result = finish(tmp_path, "x\tx,y\n", candidate_manifest(tmp_path, sequence, length))
    assert result.returncode != 0
    assert "Candidate manifest identity differs for x" in result.stderr
    assert not (tmp_path / "results/representatives.fna").exists()


def test_blast_shard_retry_does_not_accept_old_output(tmp_path, monkeypatch):
    fasta = tmp_path / "input.fna"
    fasta.write_text(">x\nACGT\n")
    output = tmp_path / "old.tsv"
    output.write_text("old data\n")
    monkeypatch.setattr(catalog, "run", lambda argv, log: None)
    with pytest.raises(ValueError, match="did not produce"):
        catalog.shard_stage(fasta, fasta, tmp_path / "db", output, 1, tmp_path / "log")
    assert output.read_text() == "old data\n"


def test_makeblastdb_retry_does_not_accept_old_index(tmp_path, monkeypatch):
    fasta = tmp_path / "input.fna"
    fasta.write_text(">x\nACGT\n")
    directory = tmp_path / "db"
    directory.mkdir()
    for suffix in ("nhr", "nin", "nsq"):
        (directory / f"database.{suffix}").write_text("old index\n")
    monkeypatch.setattr(catalog, "run", lambda argv, log: None)
    with pytest.raises(ValueError, match="Missing BLAST index"):
        catalog.database_stage(fasta, directory, tmp_path / "log")
    assert not (directory / "status.json").exists()


def test_shard_uses_the_recorded_index_and_rejects_same_count_catalog_changes(tmp_path, monkeypatch):
    fasta = tmp_path / "input.fna"
    fasta.write_text(">x\nACGT\n")
    directory = tmp_path / "db"
    hits = tmp_path / "hits.tsv"
    calls = []

    def run(argv, log):
        calls.append(argv)
        output = Path(argv[argv.index("-out") + 1])
        if argv[0] == "makeblastdb":
            for suffix in ("nhr", "nin", "nsq"):
                output.with_suffix(f".{suffix}").write_text("new index\n")
        else:
            # BLAST legitimately emits no hits for some queries.
            output.touch()

    monkeypatch.setattr(catalog, "run", run)
    catalog.database_stage(fasta, directory, tmp_path / "log")
    catalog.shard_stage(fasta, fasta, directory, hits, 1, tmp_path / "log")
    assert calls[-1][calls[-1].index("-db") + 1] == calls[0][-1]
    assert hits.is_file() and hits.stat().st_size == 0
    fasta.write_text(">x\nACGA\n")
    with pytest.raises(ValueError, match="different catalog candidates"):
        catalog.shard_stage(fasta, fasta, directory, hits, 1, tmp_path / "log")
    assert len(calls) == 2
