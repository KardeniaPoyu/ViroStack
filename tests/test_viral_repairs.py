"""Regression coverage for index resolution and schedulable catalog shards."""

import importlib.util
import json
from pathlib import Path
import sys

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts/catalogs"))
sys.path.insert(0, str(ROOT / "workflow/scripts/annotation"))


def module_settings(name):
    """The module's template defaults, as the rule passes them to a script."""
    return json.dumps(yaml.safe_load((ROOT / "modules" / name / "config.yaml").read_text()))


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


annotation = load("annotation_adapter", ROOT / "modules/viral_annotation/scripts/run_tool.py")
catalog = load("catalog_adapter", ROOT / "modules/viral_catalog/scripts/build_catalog.py")
split = load("split_adapter", ROOT / "workflow/scripts/catalogs/split_fasta_balanced.py")


def test_imgvr_prefix_requires_complete_volumes_and_blocks_escape(tmp_path):
    db = tmp_path / "db"
    db.mkdir()
    for ext in ("nhr", "nin", "nsq"):
        (db / f"index.{ext}").write_text("x")
    assert annotation.imgvr_prefix(db, "index") == db / "index"
    (db / "index.nsq").unlink()
    with pytest.raises(ValueError, match="incomplete"):
        annotation.imgvr_prefix(db, "index")
    with pytest.raises(ValueError, match="inside"):
        annotation.imgvr_prefix(db, "../escape")
    with pytest.raises(ValueError, match="relative"):
        annotation.imgvr_prefix(db, str(db / "index"))
    (db / "linked").symlink_to(tmp_path, target_is_directory=True)
    with pytest.raises(ValueError, match="inside"):
        annotation.imgvr_prefix(db, "linked/index")


def test_imgvr_sharded_index_needs_complete_volumes_and_alias(tmp_path):
    for volume in ("00", "01"):
        for ext in ("nhr", "nin", "nsq"):
            (tmp_path / f"index.{volume}.{ext}").write_text("x")
    with pytest.raises(ValueError, match="alias"):
        annotation.imgvr_prefix(tmp_path, "index")
    (tmp_path / "index.nal").write_text("DBLIST index.00 index.01\n")
    assert annotation.imgvr_prefix(tmp_path, "index") == tmp_path / "index"
    (tmp_path / "index.nal").write_text("DBLIST index.00 index.01 index.02\n")
    with pytest.raises(ValueError, match="alias references"):
        annotation.imgvr_prefix(tmp_path, "index")
    (tmp_path / "index.nal").write_text("DBLIST index.00 index.01\n")
    (tmp_path / "index.01.nin").unlink()
    with pytest.raises(ValueError, match="incomplete"):
        annotation.imgvr_prefix(tmp_path, "index")


@pytest.mark.parametrize(
    "sequences", [[], [("one", "ACGT")], [("one", "ACGT"), ("two", "AC"), ("three", "ACGTACGT")]]
)
def test_split_and_shard_keep_all_candidates_and_skip_empty_queries(tmp_path, monkeypatch, sequences):
    allseq = tmp_path / "all.fna"
    catalog.write_fasta(allseq, sequences)
    rows = split.split_fasta(allseq, tmp_path / "queries", 4, "query")
    ids = []
    calls = []

    def fake_run(argv, log):
        calls.append(argv)
        Path(argv[argv.index("-out") + 1]).write_text("hit\n")

    monkeypatch.setattr(catalog, "run", fake_run)
    for i, row in enumerate(rows):
        query = Path(row["path"])
        ids.extend(item[0] for item in catalog.fasta(query))
        output = tmp_path / "blast" / f"{i}.tsv"
        catalog.shard_stage(query, allseq, tmp_path / "db", output, 2, tmp_path / "log")
        assert output.read_text() == ("hit\n" if row["records"] else "")
    assert sorted(ids) == sorted(i for i, _ in sequences)
    assert len(calls) == min(len(sequences), 4)
    assert all(argv[argv.index("-max_target_seqs") + 1] == len(sequences) for argv in calls)


def test_quality_source_evidence_gate():
    from types import SimpleNamespace

    spec = load("checkv_source_policy", ROOT / "workflow/scripts/catalogs/checkv_policy.py")
    args = SimpleNamespace(
        community_min_length=2000,
        community_max_contamination=100,
        genome_min_length=5000,
        genome_max_contamination=10,
        allow_complete_below_length=True,
        min_viral_genes=1,
        genome_min_quality="medium-quality",
    )
    quality = {"checkv_quality": "low-quality", "contamination": "0", "viral_genes": "0", "host_genes": "0"}
    assert not spec.classify("A" * 2000, quality, "single", args)[0]
    assert spec.classify("A" * 2000, quality, "caller1,caller2", args)[0]
    quality["viral_genes"] = "1"
    assert spec.classify("A" * 2000, quality, "single", args)[0]
    assert not spec.classify("A" * 1999, quality, "single", args)[0]


def test_catalog_header_restores_source_description(tmp_path):
    source = tmp_path / "source.fa"
    source.write_text(">v description here\nACGT\n")
    allseq = tmp_path / "all.fa"
    members = tmp_path / "members.tsv"
    catalog.collect_stage({"sample": source}, allseq, members)
    text = allseq.read_text()
    assert " source=sample original=v description here\n" in text
    assert catalog.fasta(allseq)[0][0].startswith("sample__v__")


def test_mapping_produces_original_quality_artifacts(tmp_path):
    import json
    import os
    import subprocess

    tool = """import pathlib,sys
args=sys.argv[1:]; name=pathlib.Path(sys.argv[0]).name
if name=='bwa': print('alignment')
elif name=='samtools':
    cmd=args[0]
    if cmd=='sort':
        sys.stdin.read()
        pathlib.Path(args[args.index('-o')+1]).write_text('bam')
    elif cmd=='index': pathlib.Path(args[-1]+'.bai').write_text('bai')
    elif cmd=='idxstats' and args[-1]=='-':
        sys.stdin.buffer.read()
        print('quality output')
    else: print('quality output')
elif name=='coverm': pathlib.Path(args[args.index('--output-file')+1]).write_text('profile')
"""
    bins = tmp_path / "bin"
    bins.mkdir()
    for name in ("bwa", "samtools", "coverm"):
        path = bins / name
        path.write_text(f"#!{sys.executable}\n" + tool)
        path.chmod(0o755)
    ref = tmp_path / "ref.fa"
    ref.write_text(">v1\nACGT\n")
    settings = {
        "protocol": "bwa_samtools_breadth_filtered",
        "primary": {"identity_percent": 90, "aligned_percent": 75, "mapq": 0},
        "strict": {"identity_percent": 95, "aligned_percent": 75, "mapq": 10},
    }
    mapping = tmp_path / "results" / "S1"
    command = [
        sys.executable,
        str(ROOT / "workflow/scripts/abundance/map_reads.py"),
        "--task",
        "map",
        "--reference",
        str(ref),
        "--prefix",
        str(ref),
        "--read1",
        "r1",
        "--read2",
        "r2",
        "--sample",
        "S1",
        "--output",
        str(tmp_path / "profiles"),
        "--work",
        str(tmp_path / "work"),
        "--mapping-output",
        str(mapping),
        "--log",
        str(tmp_path / "run.log"),
        "--threads",
        "40",
        "--settings",
        json.dumps(settings),
    ]
    result = subprocess.run(
        command,
        capture_output=True,
        text=True,
        env=dict(os.environ, PATH=str(bins) + os.pathsep + os.environ["PATH"]),
    )
    assert result.returncode == 0, result.stdout + result.stderr
    for name in ("reads.sorted.bam", "reads.sorted.bam.bai", "idxstats.tsv", "coverage.tsv", "flagstat.txt"):
        assert (mapping / name).stat().st_size > 0
    assert json.loads((mapping / "status.json").read_text())["state"] == "succeeded"
    assert not list((tmp_path / "profiles").glob("*.coverm.tsv")), "CoverM is an optional separate task"


def test_quality_wrapper_applies_source_evidence_gate(tmp_path, monkeypatch):
    import json

    wrapper = load("quality_wrapper_test", ROOT / "modules/viral_quality/scripts/quality.py")
    source = tmp_path / "candidates.fna"
    source.write_text(">one\n" + "A" * 2000 + "\n")

    def fake_run(argv, log):
        out = Path(argv[3])
        out.mkdir(parents=True)
        (out / "quality_summary.tsv").write_text(
            "contig_id\tcheckv_quality\tcontamination\tviral_genes\thost_genes\tprovirus\none\tLow-quality\t0\t0\t0\tNo\n"
        )
        (out / "viruses.fna").write_text(source.read_text())
        (out / "proviruses.fna").write_text("")

    monkeypatch.setattr(wrapper, "run", fake_run)
    out = tmp_path / "output"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "quality.py",
            "--input",
            str(source),
            "--database",
            str(tmp_path),
            "--output",
            str(out),
            "--work",
            str(tmp_path / "work"),
            "--log",
            str(tmp_path / "log"),
            "--settings",
            json.dumps({**json.loads(module_settings("viral_quality")), "min_viral_genes": 1}),
        ],
    )
    wrapper.main()
    assert (out / "community.fna").read_text() == ""
    assert json.loads((out / "status.json").read_text())["state"] == "all_filtered"
    assert json.loads((out / "status.json").read_text())["policy"] == "evidence_tiers"


def test_provirus_decision_audits_parent_evidence(tmp_path, monkeypatch):
    import csv

    wrapper = load("quality_provirus_audit", ROOT / "modules/viral_quality/scripts/quality.py")
    source = tmp_path / "candidates.fna"
    source.write_text(">parent\n" + "A" * 2010 + "\n")
    provenance = tmp_path / "sources.tsv"
    provenance.write_text("candidate_id\tsource_tools\nparent\tA,B\n")

    header = "contig_id\tcheckv_quality\tcompleteness\tcontamination\tviral_genes\thost_genes\tprovirus\n"

    def fake_run(argv, log):
        out = Path(argv[3])
        out.mkdir(parents=True)
        if out.name == "checkv_regions":
            # second pass (B4-D2): the region alone, with its own estimates
            (out / "quality_summary.tsv").write_text(header + "parent_1\tMedium-quality\t62\t0\t5\t0\tNo\n")
            return
        (out / "quality_summary.tsv").write_text(header + "parent\tMedium-quality\t60\t2\t3\t4\tYes\n")
        (out / "viruses.fna").write_text("")
        (out / "proviruses.fna").write_text(">parent_1 3-2002/2010\n" + "A" * 2000 + "\n")

    monkeypatch.setattr(wrapper, "run", fake_run)
    out = tmp_path / "output"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "quality.py",
            "--input",
            str(source),
            "--provenance",
            str(provenance),
            "--database",
            str(tmp_path),
            "--output",
            str(out),
            "--work",
            str(tmp_path / "work"),
            "--log",
            str(tmp_path / "log"),
            "--settings",
            module_settings("viral_quality"),
        ],
    )
    wrapper.main()
    with (out / "decisions.tsv").open() as handle:
        row = next(csv.DictReader(handle, delimiter="\t"))
    # parent identity and caller provenance come from the parent; quality from the region's own row
    assert row["contig_id"] == "parent_1" and row["parent_contig_id"] == "parent"
    assert row["quality_evidence_scope"] == "region_checkv_rerun" and row["coordinates"] == "3-2002/2010"
    assert row["completeness"] == "62" and row["viral_genes"] == "5" and row["host_genes"] == "0"
    assert row["multi_tool"] == "true" and row["source_tools"] == "A,B"
    assert row["source_fasta"].endswith("/checkv/proviruses.fna")
    assert row["checkv_file"].endswith("/checkv_regions/quality_summary.tsv")
    assert row["community_decision"] == "keep"


def test_mapping_sensitivity_source_comparison(tmp_path):
    import csv
    import subprocess

    primary = tmp_path / "primary.tsv"
    strict = tmp_path / "strict.tsv"
    output = tmp_path / "sensitivity.tsv"
    primary.write_text("vOTU\tS1\nv1\t1\nv2\t2\n")
    strict.write_text("vOTU\tS1\nv1\t0\nv2\t2\n")
    result = subprocess.run(
        [
            sys.executable,
            str(ROOT / "workflow/scripts/abundance/compare_policies.py"),
            "--primary",
            str(primary),
            "--strict",
            str(strict),
            "--output",
            str(output),
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    with output.open() as handle:
        row = next(csv.DictReader(handle, delimiter="\t"))
    assert row["primary_detected"] == "2" and row["strict_detected"] == "1"
    assert row["detected_jaccard"] == "0.500000" and row["strict_over_primary"] == "0.500000"


@pytest.mark.parametrize("scenario", ["ignored", "verified", "wrong_hash", "duplicate_tools"])
def test_imported_candidate_support_drives_quality_only_when_verified(tmp_path, monkeypatch, scenario):
    import csv
    import hashlib

    wrapper = load("quality_imported_support", ROOT / "modules/viral_quality/scripts/quality.py")
    seq = "ACGT" * 500
    source = tmp_path / "candidates.fna"
    source.write_text(f">v1\n{seq}\n")
    sidecar = tmp_path / "sources.tsv"
    digest = hashlib.sha256(seq.encode()).hexdigest() if scenario != "wrong_hash" else "0" * 64
    tools = "callerA,callerA" if scenario == "duplicate_tools" else "callerA,callerB"
    sidecar.write_text(f"candidate_id\tsource_tools\tsequence_sha256\tlength\nv1\t{tools}\t{digest}\t2000\n")
    calls = []

    def fake_checkv(argv, log):
        calls.append(argv)
        native = Path(argv[3])
        native.mkdir(parents=True)
        (native / "quality_summary.tsv").write_text(
            "contig_id\tcheckv_quality\tcompleteness\tcontamination\tviral_genes\thost_genes\tprovirus\n"
            "v1\tLow-quality\t20\t0\t0\t0\tNo\n"
        )
        (native / "viruses.fna").write_text(source.read_text())
        (native / "proviruses.fna").touch()

    monkeypatch.setattr(wrapper, "run", fake_checkv)
    out = tmp_path / "result"
    settings = json.loads(module_settings("viral_quality"))
    settings.update(min_viral_genes=1, community_min_length=2000)
    argv = [
        "quality.py",
        "--input",
        str(source),
        "--database",
        str(tmp_path),
        "--output",
        str(out),
        "--work",
        str(tmp_path / "work"),
        "--log",
        str(tmp_path / "log"),
        "--settings",
        json.dumps(settings),
    ]
    if scenario != "ignored":
        argv += ["--imported-provenance", str(sidecar)]
    monkeypatch.setattr(sys, "argv", argv)
    if scenario in {"wrong_hash", "duplicate_tools"}:
        with pytest.raises(ValueError, match="sequence_sha256" if scenario == "wrong_hash" else "distinct"):
            wrapper.main()
        assert not calls and not (out / "status.json").exists()
        return

    wrapper.main()
    assert len(calls) == 1
    with (out / "decisions.tsv").open() as handle:
        (row,) = list(csv.DictReader(handle, delimiter="\t"))
    assert (row["community_decision"], row["multi_tool"]) == (
        ("keep", "true") if scenario == "verified" else ("exclude", "false")
    )
    status = json.loads((out / "status.json").read_text())
    if scenario == "verified":
        assert (
            status["imported_candidate_support"]["sha256"] == hashlib.sha256(sidecar.read_bytes()).hexdigest()
        )
