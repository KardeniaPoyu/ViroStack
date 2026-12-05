"""Independent small-data checks for MAG identity and retained selection rules."""

from pathlib import Path
import csv
import hashlib
import importlib.util
import sys
import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts/mag"))
spec = importlib.util.spec_from_file_location("mag_operations", ROOT / "workflow/scripts/mag/operations.py")
mag = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mag)


def write_table(path, fields, records, delimiter="\t"):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter=delimiter)
        writer.writeheader()
        writer.writerows(records)


def template_parameters():
    """Template defaults of the MAG modules, as mag.smk merges them into effective.json."""
    merged = {}
    for name in ("mag_binning", "mag_quality", "mag_catalog", "mag_abundance", "mag_annotation"):
        merged.update(yaml.safe_load((ROOT / "modules" / name / "config.yaml").read_text()))
    return merged


def config(tmp_path, **parameters):
    return {
        "parameters": {
            **template_parameters(),
            "id_prefix": "example",
            "min_contig_bp": 4,
            "completeness": 50,
            "contamination": 10,
            "hq_completeness": 90,
            "hq_contamination": 5,
            **parameters,
        },
        "samples": ["a", "b"],
        "assemblies": {},
        "reads": {},
        "candidates_genomes": str(tmp_path / "candidates"),
    }


def test_exact_union_retains_source_membership(tmp_path):
    a = tmp_path / "a.fa"
    b = tmp_path / "b.fa"
    a.write_text(">x\nACGT\n>short\nAC\n")
    b.write_text(">y\nACGT\n>z\nTTTT\n")
    cfg = config(tmp_path)
    cfg["assemblies"] = {"a": str(a), "b": str(b)}
    pipeline = mag.Pipeline(cfg, tmp_path, 4)
    calls = []
    pipeline.run = lambda env, argv, stdout=None, **kwargs: calls.append((env, argv))
    out = tmp_path / "reference"
    out.mkdir()
    pipeline.reference(out)
    seqs = list(mag.fasta(out / "contigs.fa"))
    assert len(seqs) == 2 and [s for _, s in seqs] == ["ACGT", "TTTT"]
    records = mag.rows(out / "contig_sources.tsv")
    assert len(records) == 3 and records[0]["contig_id"] == records[1]["contig_id"]
    assert [r["source_contig"] for r in records] == ["x", "y", "z"]
    assert calls[0][1][0:2] == ["bwa", "index"]


def quality_inputs(tmp_path, completeness=90, contamination=4):
    genomes = tmp_path / "candidates"
    genomes.mkdir()
    (genomes / "g.fa").write_text(">c\nACGT\n")
    write_table(
        tmp_path / "checkm2/quality_report.tsv",
        ["Name", "Completeness", "Contamination"],
        [{"Name": "g", "Completeness": completeness, "Contamination": contamination}],
    )
    write_table(tmp_path / "gunc/gunc.tsv", ["genome", "pass.GUNC"], [{"genome": "g", "pass.GUNC": "True"}])
    out = tmp_path / "select"
    out.mkdir()
    return mag.Pipeline(config(tmp_path), tmp_path, 1), out


def test_quality_thresholds_are_not_mimag_claim(tmp_path):
    pipeline, out = quality_inputs(tmp_path)
    pipeline.select(out)
    row = mag.rows(out / "mag_quality.tsv")[0]
    assert row["selected"] == "True" and row["hq_marker_candidate"] == "True"
    assert row["MIMAG_status"] == "MIMAG_not_assessed"
    assert row["refinem_policy"] == "not_assessed"
    assert row["genome_sha256"] == hashlib.sha256((tmp_path / "candidates/g.fa").read_bytes()).hexdigest()


def test_quality_contamination_bound_is_strict(tmp_path):
    pipeline, out = quality_inputs(tmp_path, completeness=90, contamination=10)
    pipeline.select(out)
    assert mag.rows(out / "mag_quality.tsv")[0]["selected"] == "False"
    assert list((out / "bins").iterdir()) == []


def test_missing_gunc_is_not_zero(tmp_path):
    pipeline, out = quality_inputs(tmp_path)
    (tmp_path / "gunc/gunc.tsv").write_text("genome\tpass.GUNC\n")
    with pytest.raises(ValueError, match="Missing GUNC"):
        pipeline.select(out)


def test_external_same_id_different_sequence_is_rejected(tmp_path):
    pipeline, out = quality_inputs(tmp_path)
    pipeline.select(out)
    (out / "bins/g.fa").write_text(">c\nTTTT\n")
    with pytest.raises(ValueError, match="current genome content"):
        mag.genome_info(out / "bins", out / "mag_quality.tsv", tmp_path / "info.csv")


def test_import_rejects_duplicate_basename(tmp_path):
    source = tmp_path / "source"
    source.mkdir()
    (source / "same.fa").write_text(">a\nACGT\n")
    (source / "same.fna").write_text(">b\nTTTT\n")
    with pytest.raises(ValueError, match="duplicate basenames"):
        mag.import_genomes(source, tmp_path / "imported")


def test_import_keeps_sequence_ids_and_input_unchanged(tmp_path):
    source = tmp_path / "source"
    source.mkdir()
    data = ">original sequence description\nACGT\n"
    (source / "g.fasta").write_text(data)
    mag.import_genomes(source, tmp_path / "imported/genomes")
    assert (tmp_path / "imported/genomes/g.fa").read_text() == data
    assert (source / "g.fasta").read_text() == data


def test_drep_membership_complete(tmp_path):
    candidates = tmp_path / "candidates"
    candidates.mkdir()
    for name in ["a", "b"]:
        (candidates / f"{name}.fa").write_text(">c\nACGT\n")
    drep = tmp_path / "drep"
    (drep / "dereplicated_genomes").mkdir(parents=True)
    (drep / "dereplicated_genomes/a.fa").write_text(">c\nACGT\n")
    write_table(
        drep / "data_tables/Cdb.csv",
        ["genome", "secondary_cluster"],
        [{"genome": "a.fa", "secondary_cluster": "1_1"}, {"genome": "b.fa", "secondary_cluster": "1_1"}],
        ",",
    )
    write_table(drep / "data_tables/Wdb.csv", ["genome"], [{"genome": "a.fa"}], ",")
    mag.representative_map(drep, candidates)
    rows = mag.rows(drep / "candidate_to_representative.tsv")
    assert [r["status"] for r in rows] == ["representative", "member"]
    assert {r["representative_id"] for r in rows} == {"a"}
    (candidates / "c.fa").write_text(">c\n" + "T" * 50000 + "\n")
    with pytest.raises(ValueError, match="membership"):
        mag.representative_map(drep, candidates)


def test_orf_missing_quality_does_not_silently_skip(tmp_path):
    genomes = tmp_path / "representatives"
    genomes.mkdir()
    (genomes / "x.fa").write_text(">c\nACGT\n")
    quality = tmp_path / "q.tsv"
    quality.write_text("mag_id\thq_marker_candidate\tgenome_sha256\n")
    cfg = config(tmp_path)
    cfg.update(representatives_genomes=str(genomes), quality_table=str(quality))
    out = tmp_path / "orfs"
    out.mkdir()
    with pytest.raises(ValueError, match="Missing quality"):
        mag.Pipeline(cfg, tmp_path, 1).orfs(out)


def test_empty_binner_is_excluded_from_dastool_inputs(tmp_path):
    pipeline = mag.Pipeline(config(tmp_path), tmp_path, 1)
    for method in ("metabat2", "concoct", "maxbin2"):
        out = tmp_path / "binning" / method
        out.mkdir(parents=True)

        def fake_binner(env, argv, stdout=None, **kwargs):
            if method != "metabat2" and argv[0] in ("run_MaxBin.pl", "extract_fasta_bins.py"):
                (out / "bin.1.fa").write_text(">c\nACGT\n")

        pipeline.run = fake_binner
        pipeline.binning(out, method)
    out = tmp_path / "dastool"
    out.mkdir()
    calls = []

    def fake_dastool(env, argv, stdout=None, **kwargs):
        calls.append(argv)
        native = out / "ensemble_DASTool_bins"
        native.mkdir()
        (native / "one.fa").write_text(">c\nACGT\n")

    pipeline.run = fake_dastool
    pipeline.dastool(out)
    args = calls[0]
    assert args[args.index("-l") + 1] == "concoct,maxbin2"
    assert len(mag.rows(out / "contig_to_bin.tsv")) == 1
    assert (tmp_path / "binning/metabat2/contigs2bin.tsv").read_text() == ""


def test_all_empty_binners_flow_through_quality_and_downstream(tmp_path):
    cfg = config(tmp_path)
    cfg["candidates_genomes"] = str(tmp_path / "dastool/bins")
    cfg.update(
        selected_genomes=str(tmp_path / "select/bins"),
        representatives_genomes=str(tmp_path / "drep/dereplicated_genomes"),
        quality_table=str(tmp_path / "select/mag_quality.tsv"),
    )
    pipeline = mag.Pipeline(cfg, tmp_path, 1)

    def no_tools(*args, **kwargs):
        raise AssertionError("tool should not run")

    for method in ("metabat2", "concoct", "maxbin2"):
        out = tmp_path / "binning" / method
        out.mkdir(parents=True)
        pipeline.run = lambda *args, **kwargs: None
        pipeline.binning(out, method)
    pipeline.run = no_tools
    for name, action in [
        ("dastool", pipeline.dastool),
        ("checkm2", pipeline.checkm2),
        ("gunc", pipeline.gunc),
        ("select", pipeline.select),
        ("drep", pipeline.drep),
        ("taxonomy", pipeline.taxonomy),
        ("abundance", lambda out: pipeline.abundance(out, "a")),
        ("orfs", pipeline.orfs),
    ]:
        out = tmp_path / name
        out.mkdir()
        action(out)
    assert mag.rows(tmp_path / "dastool/contig_to_bin.tsv") == []
    assert mag.rows(tmp_path / "select/mag_quality.tsv") == []
    assert mag.rows(tmp_path / "drep/candidate_to_representative.tsv") == []
    assert mag.rows(tmp_path / "abundance/abundance.tsv") == []
    assert mag.rows(tmp_path / "orfs/protein_to_mag.tsv") == []
    assert (
        __import__("json").loads((tmp_path / "select/status.json").read_text())["status"] == "no_candidates"
    )


def test_empty_input_directory_must_exist(tmp_path):
    with pytest.raises(ValueError, match="directory"):
        mag.bins(tmp_path / "missing", allow_empty=True)


def test_dastool_missing_native_output_is_failure(tmp_path):
    pipeline = mag.Pipeline(config(tmp_path), tmp_path, 1)
    for method in ("metabat2", "concoct", "maxbin2"):
        out = tmp_path / "binning" / method
        out.mkdir(parents=True)
        (out / "contigs2bin.tsv").write_text("c\tbin\n")
    out = tmp_path / "dastool"
    out.mkdir()
    pipeline.run = lambda *args, **kwargs: None
    with pytest.raises(ValueError, match="DAS Tool"):
        pipeline.dastool(out)


def test_zero_quality_selection_and_empty_annotations(tmp_path):
    pipeline, out = quality_inputs(tmp_path, contamination=10)
    pipeline.select(out)
    assert __import__("json").loads((out / "status.json").read_text())["status"] == "no_qualifying_genomes"
    cfg = pipeline.cfg
    cfg.update(
        selected_genomes=str(out / "bins"),
        representatives_genomes=str(tmp_path / "drep/dereplicated_genomes"),
        quality_table=str(out / "mag_quality.tsv"),
    )

    def no_tools(*args, **kwargs):
        raise AssertionError("tool should not run")

    pipeline.run = no_tools
    for name, action in [
        ("drep", pipeline.drep),
        ("orfs", pipeline.orfs),
        ("eggnog", pipeline.eggnog),
        ("kofam", pipeline.kofam),
        ("panel", lambda out: pipeline.panel(out, "x")),
    ]:
        dest = tmp_path / name
        dest.mkdir()
        action(dest)
    assert mag.rows(tmp_path / "orfs/protein_to_mag.tsv") == []
    assert mag.rows(tmp_path / "orfs/orf_status.tsv")[0]["status"] == "no_qualifying_genomes"
    for name in ("eggnog", "kofam", "panel"):
        assert (
            __import__("json").loads((tmp_path / name / "status.json").read_text())["status"] == "no_proteins"
        )


def test_empty_binner_requires_success_and_valid_empty_assignment_state(tmp_path):
    pipeline = mag.Pipeline(config(tmp_path), tmp_path, 1)
    out = tmp_path / "binning/metabat2"
    out.mkdir(parents=True)

    def fail(*args, **kwargs):
        raise RuntimeError("tool failed")

    pipeline.run = fail
    with pytest.raises(RuntimeError, match="tool failed"):
        pipeline.binning(out, "metabat2")
    assert not (out / "status.json").exists()
    (out / "contigs2bin.tsv").write_text("")
    with pytest.raises(ValueError, match="required resource"):
        pipeline.dastool(tmp_path)


def test_dastool_success_with_empty_bin_directory(tmp_path):
    pipeline = mag.Pipeline(config(tmp_path), tmp_path, 1)
    for method in ("metabat2", "concoct", "maxbin2"):
        out = tmp_path / "binning" / method
        out.mkdir(parents=True)
        (out / "contigs2bin.tsv").write_text("c\tbin\n")
    out = tmp_path / "dastool"
    out.mkdir()
    pipeline.run = lambda *args, **kwargs: (out / "ensemble_DASTool_bins").mkdir()
    pipeline.dastool(out)
    assert mag.rows(out / "contig_to_bin.tsv") == []
    assert __import__("json").loads((out / "status.json").read_text())["status"] == "empty_candidates"


def test_samplewise_reference_and_coverage_are_explicit(tmp_path):
    a = tmp_path / "a.fa"
    b = tmp_path / "b.fa"
    a.write_text(">a-contig\nAAAA\n")
    b.write_text(">b-contig\nCCCC\n")
    cfg = config(tmp_path)
    cfg.update(assemblies={"a": str(a), "b": str(b)}, focus_sample="a", coverage_samples=["a", "b"])
    pipeline = mag.Pipeline(cfg, tmp_path, 4)
    pipeline.run = lambda *args, **kwargs: None
    out = tmp_path / "reference"
    out.mkdir()
    pipeline.reference(out)
    assert [seq for _, seq in mag.fasta(out / "contigs.fa")] == ["AAAA"]
    assert pipeline.samples == ["a", "b"] and pipeline.id_prefix == "example_a"
    cfg["coverage_samples"] = ["b"]
    with pytest.raises(ValueError, match="including focus"):
        mag.Pipeline(cfg, tmp_path, 4)
    cfg["coverage_samples"] = ["a", "a"]
    with pytest.raises(ValueError, match="unique"):
        mag.Pipeline(cfg, tmp_path, 4)


def test_refinem_original_command_and_distinct_bam_aliases(tmp_path):
    cfg = config(tmp_path)
    pipeline = mag.Pipeline(cfg, tmp_path, 7)
    calls = []
    for sample in ("a", "b"):
        folder = tmp_path / "mapping" / sample
        folder.mkdir(parents=True)
        (folder / "reads.bam").write_text("bam")
        (folder / "reads.bam.bai").write_text("index")
    out = tmp_path / "refinem"
    out.mkdir()

    def run(env, argv, stdout=None, extra_env=None):
        calls.append((env, argv))
        if argv[1] == "scaffold_stats":
            (out / "stats").mkdir()
            (out / "stats/scaffold_stats.tsv").write_text("stats\n")

    pipeline.run = run
    pipeline.refinem(out)
    assert calls == [
        (
            "refinem",
            [
                "refinem",
                "scaffold_stats",
                tmp_path / "reference/contigs.fa",
                tmp_path / "dastool/bins",
                out / "stats",
                out / "bam_inputs/a.bam",
                out / "bam_inputs/b.bam",
                "-x",
                "fa",
                "-c",
                7,
            ],
        ),
        ("refinem", ["refinem", "outliers", out / "stats/scaffold_stats.tsv", out / "outliers"]),
    ]
    for sample in ("a", "b"):
        assert (out / "bam_inputs" / f"{sample}.bam").resolve() == (
            tmp_path / "mapping" / sample / "reads.bam"
        ).resolve()
        assert (out / "bam_inputs" / f"{sample}.bam.bai").resolve() == (
            tmp_path / "mapping" / sample / "reads.bam.bai"
        ).resolve()


def test_expected_outputs_are_checked_after_operation(tmp_path, monkeypatch):
    import json

    cfg = tmp_path / "config.json"
    cfg.write_text(json.dumps(config(tmp_path)))
    monkeypatch.setattr(mag.Pipeline, "reference", lambda self, out: None)
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "operations.py",
            "reference",
            "--config",
            str(cfg),
            "--root",
            str(tmp_path),
            "--out",
            str(tmp_path / "out"),
            "--expected",
            str(tmp_path / "missing"),
        ],
    )
    with pytest.raises(ValueError, match="Declared output missing"):
        mag.main()


def test_refinem_quality_requires_audit_outputs(tmp_path):
    pipeline, out = quality_inputs(tmp_path)
    pipeline.mag["refinem_audit"] = True
    with pytest.raises(ValueError, match="required resource"):
        pipeline.select(out)
    for rel in ("refinem/stats/scaffold_stats.tsv", "refinem/outliers/outliers.tsv"):
        path = tmp_path / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("header\n")
    pipeline.select(out)
    assert mag.rows(out / "mag_quality.tsv")[0]["refinem_policy"] == "audited_not_filtered"


def test_failed_attempt_retains_actual_output_and_retry(tmp_path, monkeypatch):
    import json

    cfg = tmp_path / "config.json"
    cfg.write_text(json.dumps(config(tmp_path)))
    output = tmp_path / "results" / "reference"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "operations.py",
            "reference",
            "--config",
            str(cfg),
            "--root",
            str(tmp_path / "work"),
            "--out",
            str(output),
            "--expected",
            str(output / "done"),
        ],
    )

    def failed(self, out):
        (out / "partial").write_text("preserve me")

    monkeypatch.setattr(mag.Pipeline, "reference", failed)
    with pytest.raises(ValueError, match="Declared output missing"):
        mag.main()
    attempt = tmp_path / "work/.attempts/reference"
    state = json.loads((attempt / "latest.json").read_text())
    assert state["state"] == "failed"
    assert (Path(state["retained"]) / "partial").read_text() == "preserve me"
    assert not output.exists()
    monkeypatch.setattr(mag.Pipeline, "reference", lambda self, out: (out / "done").write_text("ok"))
    mag.main()
    assert json.loads((attempt / "latest.json").read_text())["state"] == "succeeded"
    assert (output / "done").read_text() == "ok"
    assert (Path(state["retained"]) / "partial").read_text() == "preserve me"


def test_recovery_requires_matching_explicit_output_path(tmp_path, monkeypatch):
    import attempts, json, socket

    root = tmp_path / "work"
    directory = root / ".attempts/reference"
    lock = directory / "lock"
    lock.mkdir(parents=True)
    output = tmp_path / "results/reference"
    output.mkdir(parents=True)
    (output / "partial").write_text("x")
    (lock / "owner.json").write_text(
        json.dumps(
            {
                "attempt": "old",
                "pid": 987654,
                "hostname": socket.gethostname(),
                "slurm_job_id": "123",
                "output_dir": str(output),
            }
        )
    )
    (directory / "latest.json").write_text(json.dumps({"attempt": "old", "state": "running"}))
    monkeypatch.setattr(attempts.subprocess, "check_output", lambda *args, **kwargs: "123|FAILED|\n")
    with pytest.raises(ValueError, match="does not match owner"):
        attempts.recover_lock(root, "reference", automatic=True)
    assert (output / "partial").read_text() == "x"
    result = attempts.recover_lock(root, "reference", automatic=True, output_dir=output)
    assert (Path(result["retained"]) / "partial").read_text() == "x"


def test_drep_small_unrepresented_genome_is_explicitly_filtered(tmp_path):
    candidates = tmp_path / "selected"
    candidates.mkdir()
    (candidates / "a.fa").write_text(">a\n" + "A" * 50000 + "\n")
    (candidates / "small.fa").write_text(">small\nACGT\n")
    drep = tmp_path / "drep"
    (drep / "dereplicated_genomes").mkdir(parents=True)
    (drep / "dereplicated_genomes/a.fa").write_text((candidates / "a.fa").read_text())
    write_table(
        drep / "data_tables/Cdb.csv",
        ["genome", "secondary_cluster"],
        [{"genome": "a.fa", "secondary_cluster": "1_1"}],
        ",",
    )
    write_table(drep / "data_tables/Wdb.csv", ["genome"], [{"genome": "a.fa"}], ",")
    mag.representative_map(drep, candidates)
    record = {r["candidate_id"]: r for r in mag.rows(drep / "candidate_to_representative.tsv")}
    assert record["small"]["status"] == "dRep_filtered" and record["small"]["representative_id"] == ""


def drep_command(tmp_path, **parameters):
    selected = tmp_path / "selected"
    selected.mkdir()
    (selected / "a.fa").write_text(">c\nACGT\n")
    cfg = config(tmp_path, **parameters)
    cfg.update(selected_genomes=str(selected), genome_info=str(tmp_path / "genomeInfo.csv"))
    pipeline = mag.Pipeline(cfg, tmp_path, 4)
    calls = []

    def fake_run(env, argv, stdout=None, **kwargs):
        calls.append([str(item) for item in argv])
        raise RuntimeError("stop after the command")

    pipeline.run = fake_run
    out = tmp_path / "drep"
    out.mkdir()
    with pytest.raises(RuntimeError, match="stop after the command"):
        pipeline.drep(out)
    argv = calls[0]
    return argv[argv.index("-comp") + 1], argv[argv.index("-con") + 1]


def test_drep_quality_filters_default_to_mag_quality_thresholds(tmp_path):
    assert template_parameters()["dereplication"] == {"min_completeness": None, "max_contamination": None}
    assert drep_command(tmp_path, completeness=60, contamination=8) == ("60", "8")


def test_drep_quality_filters_follow_explicit_mag_catalog_settings(tmp_path):
    explicit = {"min_completeness": 75, "max_contamination": 5}
    assert drep_command(tmp_path, dereplication=explicit) == ("75", "5")


def test_drep_quality_filter_null_keeps_that_mag_quality_threshold(tmp_path):
    explicit = {"min_completeness": 75, "max_contamination": None}
    assert drep_command(tmp_path, dereplication=explicit) == ("75", "10")


@pytest.mark.parametrize("value", [-1, 101, "high", True])
def test_drep_quality_filter_out_of_range_is_refused(value):
    parameters = {"completeness": 50, "contamination": 10, "dereplication": {"max_contamination": value}}
    with pytest.raises(ValueError, match="mag_catalog.dereplication.max_contamination must be a percentage"):
        mag.drep_quality_filters(parameters)


def test_plan_refuses_out_of_range_drep_filters_and_keeps_defaults_out_of_effective_config():
    # The values are checked by control (CFG006, CFG018 for 0): tests/test_mag_drep_zero_threshold.py.
    rules = (ROOT / "modules/mag_catalog/mag.smk").read_text()
    assert 'MAG_PARAMETERS.pop("dereplication", None)' in rules
    assert "_drep = CTX.drep_quality_filters()" in rules


def test_repeated_gunc_genome_is_refused(tmp_path):
    # Risk R17: the last GUNC row for a genome used to decide whether it was kept.
    pipeline, out = quality_inputs(tmp_path)
    (tmp_path / "gunc/gunc.tsv").write_text("genome\tpass.GUNC\ng\tFalse\ng\tTrue\n")
    with pytest.raises(ValueError, match="Duplicate GUNC genome: g"):
        pipeline.select(out)


def test_jgi_depth_columns_must_be_the_samples_in_order():
    # Risk R17: depth columns were taken by position without looking at their names.
    head = ["contigName", "contigLen", "totalAvgDepth"]
    bams = [Path("/work/bam_inputs/a.bam"), Path("/work/bam_inputs/b.bam")]
    mag.check_depth_header([*head, "a.bam", "a.bam-var", "b.bam", "b.bam-var"], bams)
    mag.check_depth_header([*head, "/x/a.bam", "/x/a.bam-var", "b.bam", "b.bam-var"], bams)
    with pytest.raises(ValueError, match="not those of a.bam"):
        mag.check_depth_header([*head, "b.bam", "b.bam-var", "a.bam", "a.bam-var"], bams)
    with pytest.raises(ValueError, match="not those of b.bam"):
        mag.check_depth_header([*head, "a.bam", "a.bam-var", "b.bam", "b.bam"], bams)
    with pytest.raises(ValueError, match="sample count"):
        mag.check_depth_header([*head, "a.bam", "a.bam-var"], bams)
