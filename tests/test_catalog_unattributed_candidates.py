"""A global candidate FASTA names no sample (audit V50, goal audit-batch5 K5).

`inputs.viral_candidates` stands in for every sample whose samples-table row has no candidate FASTA of
its own (`Context.candidates`). The catalog used to read it once per such sample and write that sample's
name as the source, so adding a sample row multiplied the candidates and their sources. Now it is read
once and its sequences have no sample: adding a row changes nothing. Two explicit per-sample FASTAs that
hold the same sequence stay two candidates from two samples (the positive control), and `viral_quality`,
which judges each sample's own candidates, refuses the global file (CFG015).

The collect command is the one Snakemake would run (dry run with the shell commands); clustering runs
`build_catalog.py --step finish` with the vendored aniclust on synthetic full-length BLAST rows; the
source counts come from the summary's own reader.
"""

import csv
import json
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

from test_catalog_pair_ani import ANICLUST, BUILD, hsp, write_rows

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from tables import source_functions  # noqa: E402

SEQUENCE = "ACGTTGCAAGGCTTAACCGGTTAAGCTAGCTAGGATCCAAGT"
needs_snakemake = pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake is not installed")


def project(base: Path, samples: dict, *, global_fasta=True, quality=False) -> Path:
    """A project whose samples table lists ``samples`` (name -> own candidate FASTA or "")."""
    base.mkdir(parents=True)
    (base / "global.fna").write_text(f">v1 merged\n{SEQUENCE}\n")
    rows = "".join(f"{name}\t\t\t\t{own}\n" for name, own in samples.items())
    (base / "samples.tsv").write_text("sample\tread1\tread2\tcontigs\tviral_candidates\n" + rows)
    modules = {"viral_catalog": {"enabled": True}}
    if quality:
        modules["viral_quality"] = {"enabled": True}
        (base / "checkv").mkdir()
        (base / "databases.yaml").write_text(
            yaml.safe_dump({"checkv": {"path": "checkv", "version": "fixture-not-a-real-db"}})
        )
    config = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(base)},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "run": {"directory": "runs/a"},
        "inputs": {"viral_candidates": "global.fna"} if global_fasta else {},
        "modules": modules,
    }
    if quality:
        config["databases"] = "databases.yaml"
    path = base / "config.yaml"
    path.write_text(yaml.safe_dump(config))
    return path


def dry_run(config: Path):
    return subprocess.run(
        [
            shutil.which("snakemake"),
            "-s",
            str(ROOT / "workflow/Snakefile"),
            "--configfile",
            str(config),
            "--directory",
            str(config.parent / "runs/a"),
            "--runtime-source-cache-path",
            str(config.parent / "cache"),
            "--cores",
            "1",
            "--dry-run",
            "--printshellcmds",
        ],
        capture_output=True,
        text=True,
    )


def collect(config: Path) -> list[dict]:
    """Run the collect command of the dry run; the rows of members.tsv."""
    result = dry_run(config)
    assert result.returncode == 0, result.stdout + result.stderr
    [command] = [line for line in result.stdout.splitlines() if "--step collect" in line]
    words = shlex.split(command.removeprefix("Shell command:"))
    assert words[0] == "python", command
    run = config.parent / "runs/a"
    words = [sys.executable, *words[1:]]
    for flag in ("--allseq", "--members", "--log"):
        path = run / words[words.index(flag) + 1]
        path.parent.mkdir(parents=True, exist_ok=True)
    done = subprocess.run(words, cwd=run, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    members = run / words[words.index("--members") + 1]
    with members.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def sources(tmp_path: Path, members: list[dict], tag: str) -> dict:
    """Cluster the collected sequences (all identical: one vOTU) and read them as the summary does."""
    work = tmp_path / tag
    work.mkdir()
    ids = [row["joint_id"] for row in members]
    n = len(SEQUENCE)
    allseq = work / "candidates.fna"
    allseq.write_text("".join(f">{name}\n{SEQUENCE}\n" for name in ids))
    shard = write_rows(
        work / "shard.tsv", [hsp(q, t, 1, 1, str(n), n, n) for q in ids for t in ids], header=False
    )
    manifest = work / "members.tsv"
    manifest.write_text(
        "\t".join(members[0]) + "\n" + "".join("\t".join(row.values()) + "\n" for row in members)
    )
    settings = {
        "query_shards": 1,
        "ani_percent": 95,
        "shorter_sequence_coverage_percent": 85,
        "ani_method": "unique_columns",
        "aniclust_script": str(ANICLUST),
    }
    out = work / "results"
    command = [sys.executable, BUILD, "--step", "finish", "--allseq", allseq, "--shards", shard]
    command += ["--output", out, "--work", work / "work", "--log", work / "log"]
    done = subprocess.run([*command, "--settings", json.dumps(settings)], capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    return source_functions.read_clusters(out / "clusters.tsv", source_functions.read_manifest(manifest))


@needs_snakemake
def test_adding_a_sample_row_adds_no_candidate_and_no_source(tmp_path):
    one = collect(project(tmp_path / "one", {"S1": ""}))
    two = collect(project(tmp_path / "two", {"S1": "", "S2": ""}))
    assert len(one) == 1 and len(two) == 1
    # No sample is claimed for the merged file, and a second sample row changes nothing (the two
    # projects differ only in their folder).
    assert [dict(row, source_fasta=Path(row["source_fasta"]).name) for row in one] == [
        dict(row, source_fasta=Path(row["source_fasta"]).name) for row in two
    ]
    row = one[0]
    assert row["sample_id"] == "" and row["original_id"] == "v1"
    assert row["joint_id"] == f"v1__{row['sequence_sha256'][:16]}"
    assert Path(row["source_fasta"]).name == "global.fna"
    for tag, members in (("one", one), ("two", two)):
        [cluster] = sources(tmp_path, members, f"clusters_{tag}").values()
        assert cluster == {
            "cluster_member_count": 1,
            "cluster_source_sample_count": 0,
            "cluster_source_samples": "",
        }


@needs_snakemake
def test_two_explicit_per_sample_fastas_remain_two_sources(tmp_path):
    base = tmp_path / "control"
    config = project(base, {"S1": "S1.fna", "S2": "S2.fna"}, global_fasta=False)
    for name in ("S1", "S2"):
        (base / f"{name}.fna").write_text(f">v1 {name}\n{SEQUENCE}\n")
    members = collect(config)
    assert [(row["sample_id"], row["original_id"]) for row in members] == [("S1", "v1"), ("S2", "v1")]
    assert [row["joint_id"].split("__")[0] for row in members] == ["S1", "S2"]
    [cluster] = sources(tmp_path, members, "clusters_control").values()
    assert cluster == {
        "cluster_member_count": 2,
        "cluster_source_sample_count": 2,
        "cluster_source_samples": "S1;S2",
    }


@needs_snakemake
def test_own_fastas_keep_their_samples_and_the_global_file_adds_one_unattributed_source(tmp_path):
    base = tmp_path / "mixed"
    config = project(base, {"S1": "S1.fna", "S2": "", "S3": ""})
    (base / "S1.fna").write_text(f">v1 S1\n{SEQUENCE}\n")
    members = collect(config)
    assert [(row["sample_id"], row["original_id"]) for row in members] == [("S1", "v1"), ("", "v1")]
    [cluster] = sources(tmp_path, members, "clusters_mixed").values()
    assert cluster == {
        "cluster_member_count": 2,
        "cluster_source_sample_count": 1,
        "cluster_source_samples": "S1",
    }


@needs_snakemake
def test_viral_quality_refuses_a_global_candidate_fasta(tmp_path):
    result = dry_run(project(tmp_path / "quality", {"S1": "", "S2": ""}, quality=True))
    assert result.returncode != 0
    text = result.stdout + result.stderr
    assert "S1, S2" in text and "inputs.viral_candidates names no sample" in text, text[-2000:]
    # Each sample's own FASTA is still accepted.
    base = tmp_path / "own"
    config = project(base, {"S1": "S1.fna"}, global_fasta=False, quality=True)
    (base / "S1.fna").write_text(f">v1 S1\n{SEQUENCE}\n")
    result = dry_run(config)
    assert result.returncode == 0, result.stdout + result.stderr


def test_check_names_cfg015_for_viral_quality_with_a_global_fasta(tmp_path):
    from control.config import ConfigError, load_context

    context = load_context(project(tmp_path / "ctx", {"S1": "", "S2": ""}, quality=True), ROOT)
    assert context.candidate_fallback_samples() == ["S1", "S2"]
    with pytest.raises(ConfigError, match="inputs.viral_candidates names no sample") as caught:
        context.per_sample_candidates("viral_quality")
    assert caught.value.code == "CFG015"
    # candidates() itself is unchanged: the fallback still resolves to the global file.
    assert Path(context.candidates("S2")).name == "global.fna"
