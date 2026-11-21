"""`init --import-layout LAYOUT --from-run DIR --from-stage NAME`: continue a run of an earlier workflow.

The earlier workflow here is fictional ("lagoon"): stage per-sample writes trimmed and host-free reads
(the host-free files are links to the trimmed ones when the run had no host reference, recorded in a
per-sample report.tsv), an assembly and viral candidates with a provenance table (an empty FASTA when
no detector found anything); stage catalog writes a vOTU catalog, clusters, members and four abundance
matrices. Each stage writes a marker table under done/. The layout file below describes all of it.
"""

import csv
import gzip
import hashlib
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
PIPELINE = ROOT / "scripts/pipeline.py"
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from control.config import load_context  # noqa: E402

LAYOUT = """\
schema_version: 1
name: lagoon
description: The fictional Lagoon workflow, version 2 (a test fixture).
samples:
  folders: per_sample/*
sample_products:
  reads:
    columns:
      read1: per_sample/{sample}/hostfree/{sample}_R1.fq.gz
      read2: per_sample/{sample}/hostfree/{sample}_R2.fq.gz
    fallback:
      columns:
        read1: per_sample/{sample}/trimmed/{sample}_R1.fq.gz
        read2: per_sample/{sample}/trimmed/{sample}_R2.fq.gz
      when:
        table: per_sample/{sample}/hostfree/report.tsv
        column: mode
        values: [skipped_no_reference]
        missing_table: allowed
      reason: no host reference in that run
  contigs:
    columns:
      contigs: per_sample/{sample}/assembly/contigs.fasta
  candidates:
    columns:
      viral_candidates: per_sample/{sample}/viruses/candidates.fna
    provenance:
      table: per_sample/{sample}/viruses/candidates.tsv
      id_column: seq_id
    note: union of two detectors
run_products:
  catalog: vcat/representatives.fna
  clusters: vcat/clusters.tsv
  members:
    path: vcat/members.tsv
    id_column: joint_id
    sample_column: sample
  counts: quant/votu_counts.tsv
  tpm: quant/votu_tpm.tsv
  rpkm: quant/votu_rpkm.tsv
  mean_depth: quant/votu_depth.tsv
stages:
  per-sample:
    title: Lagoon part A
    marker:
      path: done/per_sample.tsv
      row: {column: step, value: per_sample}
      status_column: state
      pass_value: OK
      sample_count_column: n_samples
    also_finished_by: [catalog]
    sample_products: [reads, contigs, candidates]
    replaces: [qc, host_filter, assembly, viral_detection]
  catalog:
    title: Lagoon part B
    marker:
      path: done/catalog.tsv
      row: {column: step, value: catalog}
      status_column: state
      pass_value: OK
      sample_count_column: n_samples
    sample_products: [reads, contigs]
    run_products: [catalog, clusters, members, counts, tpm, rpkm, mean_depth]
    replaces: [qc, host_filter, assembly, viral_detection, viral_quality, viral_catalog, viral_abundance,
      sample_summary]
"""
PROVENANCE_HEADER = "seq_id\ttools\tlength\n"
MEMBERS_HEADER = "joint_id\tsample\toriginal_id\tlength\n"
MATRICES = ("votu_counts.tsv", "votu_tpm.tsv", "votu_rpkm.tsv", "votu_depth.tsv")
VOTUS = ["S1|cand_0001", "S2|cand_0001", "S2|cand_0002"]
UPSTREAM_RULES = ("rule qc_reads", "rule host_filter_reads", "rule assemble_reads", "rule viral_caller")
UPSTREAM_RULES += ("rule merge_viral_candidates", "rule prepare_dvf_script")
CATALOG_RULES = ("rule assess_viral_quality", "rule collect_viral_catalog", "rule build_viral_catalog")
ABUNDANCE_RULES = ("rule viral_read_mapping", "rule summarize_viral_abundance", "rule viral_mapping_index")
DETECTOR_DATABASES = {"vibrant", "vibrant_models", "virsorter2", "dvf_models"}


def write_reads(path: Path, mate: int) -> None:
    with gzip.open(path, "wt") as handle:
        for name, sequence in (("r1", "ACGTACGTAC"), ("r2", "TTGACCAGTA")):
            handle.write(f"@{name}/{mate}\n{sequence}\n+\n{'I' * len(sequence)}\n")


def lagoon_sample(run: Path, sample: str, candidates: list[str]) -> None:
    """One sample's part A products; `candidates` empty means no detector found any."""
    folder = run / "per_sample" / sample
    for part in ("trimmed", "hostfree", "assembly", "viruses"):
        (folder / part).mkdir(parents=True)
    for mate in (1, 2):
        write_reads(folder / f"trimmed/{sample}_R{mate}.fq.gz", mate)
        # Without a host reference the host-free reads are links to the trimmed ones.
        (folder / f"hostfree/{sample}_R{mate}.fq.gz").symlink_to(folder / f"trimmed/{sample}_R{mate}.fq.gz")
    (folder / "hostfree/report.tsv").write_text(
        f"sample\tmode\treference\n{sample}\tskipped_no_reference\t\n"
    )
    (folder / "assembly/contigs.fasta").write_text(">c1\nACGTACGTACGTAC\n>c2\nTTGACCAGTAGG\n")
    (folder / "viruses/candidates.fna").write_text(
        "".join(f">{n} det=A\nACGTACGTACGTAC\n" for n in candidates)
    )
    rows = "".join(f"{name}\tA\t14\n" for name in candidates)
    (folder / "viruses/candidates.tsv").write_text(PROVENANCE_HEADER + rows)


def lagoon_run(base: Path, stage: str = "per-sample") -> Path:
    """A finished run: S2 found no candidates (part A); the catalog stage adds catalog and matrices."""
    run = base / "lagoon-run"
    lagoon_sample(run, "S1", ["cand_0001"])
    lagoon_sample(run, "S2", [] if stage == "per-sample" else ["cand_0001"])
    (run / "done").mkdir()
    (run / "done/per_sample.tsv").write_text("step\tstate\tn_samples\nper_sample\tOK\t2\n")
    if stage == "catalog":
        (run / "vcat").mkdir()
        (run / "quant").mkdir()
        (run / "vcat/representatives.fna").write_text("".join(f">{n} x\nACGTACGTACGTAC\n" for n in VOTUS))
        (run / "vcat/clusters.tsv").write_text("".join(f"{n}\t{n}\n" for n in VOTUS))
        (run / "vcat/members.tsv").write_text(
            MEMBERS_HEADER + "".join(f"{n}\t{n[:2]}\tx\t14\n" for n in VOTUS)
        )
        for matrix in MATRICES:
            (run / "quant" / matrix).write_text(
                "vOTU\tS1\tS2\n" + "".join(f"{name}\t{i}\t{i + 1}\n" for i, name in enumerate(VOTUS))
            )
        (run / "done/catalog.tsv").write_text("step\tstate\tcatalog_id\tn_samples\ncatalog\tOK\tcat-7\t2\n")
    return run


def layout_file(base: Path, text: str = LAYOUT) -> Path:
    path = base / "layouts" / "lagoon.yaml"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def init(project: Path, run: Path, stage: str, *extra: str, layout: Path | None = None):
    layout = layout or layout_file(run.parent)
    command = [sys.executable, str(PIPELINE), "init", "--project", str(project)]
    command += ["--import-layout", str(layout), "--from-run", str(run), "--from-stage", stage, *extra]
    return subprocess.run(command, capture_output=True, text=True)


def pipeline(command: str, config: Path) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(PIPELINE), command, "--config", str(config)], capture_output=True, text=True
    )


def fill_databases(project: Path) -> None:
    """Fixture paths for every database the generated databases.yaml lists (not real databases)."""
    (project / "db/v232").mkdir(parents=True)
    (project / "db/v232/RefSeq.232.g2g.parquet").write_text("fixture")
    databases = project / "configs/from-lagoon/databases.yaml"
    names = yaml.safe_load(databases.read_text())
    databases.write_text(
        yaml.safe_dump({n: {"path": "db", "version": "232" if n == "vcontact3" else "x"} for n in names})
    )


def asked_by_check(config: Path) -> set[str]:
    """With an empty databases file, the databases `check` names in RES001."""
    databases = config.parent.parent / "from-lagoon/databases.yaml"
    saved = databases.read_text()
    databases.write_text("{}\n")
    result = pipeline("check", config)
    databases.write_text(saved)
    assert "ERROR [RES001]" in result.stderr, result.stderr
    return set(re.findall(r"databases\.([a-z0-9_]+)\.path is required by a selected tool", result.stderr))


def snapshot(run: Path) -> dict[str, tuple]:
    """Every file of the run with size, mtime and content hash: the import must leave all unchanged."""
    return {
        str(path): (
            path.lstat().st_size,
            path.lstat().st_mtime_ns,
            hashlib.sha256(path.read_bytes()).hexdigest(),
        )
        for path in sorted(run.rglob("*"))
        if path.is_file()
    }


def planned_rules(result: subprocess.CompletedProcess) -> set[str]:
    return set(re.findall(r"^rule \w+", result.stdout, flags=re.M))


def needs_snakemake():
    if not shutil.which("snakemake"):
        pytest.skip("Snakemake is not installed")


def assert_refused(result: subprocess.CompletedProcess, code: str, project: Path, *words: str) -> None:
    assert result.returncode == 2, result.stdout + result.stderr
    assert f"ERROR [{code}]" in result.stderr, result.stderr
    assert "NEXT: " in result.stderr and f"errors.md#{code.lower()}" in result.stderr
    for word in words:
        assert word in result.stderr, (word, result.stderr)
    assert not (project / "configs").exists() and not (project / "samples.tsv").exists()


def recipe_file(base: Path, source: str, name: str, **viral_annotation) -> Path:
    """A recipe file outside the checkout: a built-in recipe renamed, with viral_annotation changed."""
    data = yaml.safe_load((ROOT / "config/recipes" / f"{source}.yaml").read_text())
    data["name"] = name
    for entry in data["modules"]:
        if entry["name"] == "viral_annotation":
            entry["parameters"] = {**entry.get("parameters", {}), **viral_annotation}
    path = base / "recipes" / f"{name}.yaml"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(yaml.safe_dump(data, sort_keys=False))
    return path


def test_per_sample_stage_fills_candidates_and_plans_without_upstream_jobs(tmp_path):
    needs_snakemake()
    run = lagoon_run(tmp_path)
    layout = layout_file(tmp_path)
    before = snapshot(run)
    layout_before = layout.read_bytes()
    project = tmp_path / "study"
    result = init(project, run, "per-sample", layout=layout)
    assert result.returncode == 0, result.stderr
    assert snapshot(run) == before  # read in place: nothing in the earlier run changed
    assert layout.read_bytes() == layout_before

    config = project / "configs/from-lagoon/config.yaml"
    text = config.read_text()
    assert text.startswith(
        f"# Continues the run {run} from stage per-sample (Lagoon part A) of lagoon"
    ), text[:300]
    digest = hashlib.sha256(layout_before).hexdigest()
    assert f"# Import layout: {layout} (SHA-256 {digest})." in text
    assert "no sequences (empty FASTA, provenance lists none): S2" in text
    assert "per_sample/{sample}/viruses/candidates.fna (union of two detectors)" in text
    assert (
        "ViroStack runs its own CheckV (viral_quality) and clustering (viral_catalog) on the candidates."
        in text
    )
    data = yaml.safe_load(text)
    assert data["run"]["directory"] == "runs/from-lagoon-001"
    modules = data["modules"]
    for name in ("qc", "host_filter", "assembly", "viral_detection"):
        assert modules[name] == {"enabled": False}, name
    for name in ("viral_quality", "viral_catalog", "viral_abundance", "mag_binning"):
        assert modules[name]["enabled"] is True, name
    rows = (project / "samples.tsv").read_text().splitlines()
    assert rows[0] == "sample\tread1\tread2\tcontigs\tviral_candidates"
    s1 = run / "per_sample/S1"
    assert rows[1].split("\t") == [
        "S1",
        str(s1 / "hostfree/S1_R1.fq.gz"),
        str(s1 / "hostfree/S1_R2.fq.gz"),
        str(s1 / "assembly/contigs.fasta"),
        str(s1 / "viruses/candidates.fna"),
    ]
    assert rows[2].split("\t")[4] == str(run / "per_sample/S2/viruses/candidates.fna")

    record = json.loads((project / "inputs/imported-from-lagoon.json").read_text())
    assert record["format"] == "virostack-layout-import/1"
    assert record["layout"] == {
        "name": "lagoon",
        "path": str(layout),
        "sha256": digest,
        "description": "The fictional Lagoon workflow, version 2 (a test fixture).",
    }
    assert record["source"]["run"] == str(run) and record["source"]["stage"] == "per-sample"
    assert record["source"]["marker"]["state"] == "OK" and record["samples"] == ["S1", "S2"]
    assert "--from-stage per-sample" in record["command"] and record["virostack"]["commit"]
    assert record["modules_replaced"] == ["qc", "host_filter", "assembly", "viral_detection"]
    assert record["recipe"] == "reads-to-virome-ecology" and record["recipe_file"] is None
    by_role = {(entry["role"], entry.get("sample")): entry for entry in record["files"]}
    provenance = by_role[("viral_candidates_provenance", "S1")]
    assert provenance["sha256"] == hashlib.sha256(Path(provenance["path"]).read_bytes()).hexdigest()
    assert by_role[("viral_candidates", "S2")]["bytes"] == 0
    assert by_role[("viral_candidates", "S2")]["sequences"] == 0
    assert "sha256" in by_role[("reads_condition", "S1")] and "sha256" in by_role[("stage_marker", None)]
    read = by_role[("read1", "S1")]
    assert read["resolved"] == str(s1 / "trimmed/S1_R1.fq.gz") and read["source"] == "primary"
    assert "mtime" in read and "sha256" not in read

    fill_databases(project)
    check = pipeline("check", config)
    assert check.returncode == 0, check.stdout + check.stderr
    plan = pipeline("plan", config)
    assert plan.returncode == 0, plan.stdout + plan.stderr
    rules = planned_rules(plan)
    assert not rules & set(UPSTREAM_RULES), rules & set(UPSTREAM_RULES)
    assert {"rule assess_viral_quality", "rule build_viral_catalog", "rule viral_read_mapping"} <= rules


def test_catalog_stage_binds_the_catalog_and_plans_without_catalog_or_abundance_jobs(tmp_path):
    needs_snakemake()
    run = lagoon_run(tmp_path, "catalog")
    before = snapshot(run)
    project = tmp_path / "study"
    result = init(project, run, "catalog")
    assert result.returncode == 0, result.stderr
    assert snapshot(run) == before
    assert "Imported 2 samples, 3 vOTUs" in result.stdout

    config = project / "configs/from-lagoon/config.yaml"
    text = config.read_text()
    assert text.startswith(f"# Continues the run {run} from stage catalog (Lagoon part B) of lagoon"), text[
        :300
    ]
    data = yaml.safe_load(text)
    assert data["inputs"] == {"viral_catalog": str(run / "vcat/representatives.fna")}
    modules = data["modules"]
    off = ("qc", "host_filter", "assembly", "viral_detection", "viral_quality", "viral_catalog")
    for name in off + ("viral_abundance", "sample_summary"):
        assert modules[name]["enabled"] is False, name
    tpm = str(run / "quant/votu_tpm.tsv")
    assert modules["viral_diversity"]["parameters"]["abundance"] == tpm
    assert modules["amg_evidence"]["parameters"]["abundance"] == tpm
    imports = modules["result_summary"]["parameters"]["imports"]
    assert imports["clusters"] == str(run / "vcat/clusters.tsv")
    assert imports["members"] == str(run / "vcat/members.tsv")
    assert imports["counts"] == str(run / "quant/votu_counts.tsv")
    assert imports["mean_depth"] == str(run / "quant/votu_depth.tsv")
    rows = [line.split("\t") for line in (project / "samples.tsv").read_text().splitlines()[1:]]
    assert [row[0] for row in rows] == ["S1", "S2"] and all(row[4] == "" for row in rows)
    assert rows[0][3] == str(run / "per_sample/S1/assembly/contigs.fasta")
    record = json.loads((project / "inputs/imported-from-lagoon.json").read_text())
    hashed = {entry["role"] for entry in record["files"] if "sha256" in entry}
    assert {"clusters", "members", "counts", "tpm", "rpkm", "mean_depth", "stage_marker"} <= hashed
    assert record["source"]["marker"]["catalog_id"] == "cat-7"

    fill_databases(project)
    check = pipeline("check", config)
    assert check.returncode == 0, check.stdout + check.stderr
    plan = pipeline("plan", config)
    assert plan.returncode == 0, plan.stdout + plan.stderr
    rules = planned_rules(plan)
    absent = set(UPSTREAM_RULES + CATALOG_RULES + ABUNDANCE_RULES) | {"rule sample_summary_tables"}
    assert not rules & absent, rules & absent
    assert {"rule build_result_summary", "rule viral_diversity", "rule assess_catalog_quality"} <= rules
    assert "rule mag_checkm2" in rules


@pytest.mark.parametrize("stage, extra", [("per-sample", ()), ("catalog", ("--no-mags",))])
def test_databases_file_lists_exactly_what_check_asks_for(tmp_path, stage, extra):
    # databases.yaml is the user's checklist: nothing the enabled modules need may be missing and
    # nothing they do not need (the detectors the earlier run replaced; MAG databases with --no-mags).
    needs_snakemake()
    project = tmp_path / "study"
    result = init(project, lagoon_run(tmp_path, stage), stage, *extra)
    assert result.returncode == 0, result.stderr
    listed = set(yaml.safe_load((project / "configs/from-lagoon/databases.yaml").read_text()))
    assert not listed & DETECTOR_DATABASES
    if extra:
        assert not listed & {"checkm2", "gunc", "gtdb"}
    assert listed == asked_by_check(project / "configs/from-lagoon/config.yaml")
    record = json.loads((project / "inputs/imported-from-lagoon.json").read_text())
    assert set(record["databases"]) == listed


@pytest.mark.parametrize("stage", ["per-sample", "catalog"])
def test_dramv_context_keeps_the_virsorter2_database_from_a_recipe_file(tmp_path, stage):
    # DRAM-v with VirSorter2 context needs the virsorter2 database in viral_annotation, although
    # viral_detection (whose detectors the earlier run replaced) is off after the import.
    needs_snakemake()
    recipe = recipe_file(tmp_path, "reads-to-virome-ecology", "context-variant", dramv_context=True)
    project = tmp_path / "study"
    result = init(project, lagoon_run(tmp_path, stage), stage, "--recipe", str(recipe))
    assert result.returncode == 0, result.stderr
    config = project / "configs/from-lagoon/config.yaml"
    databases = project / "configs/from-lagoon/databases.yaml"
    listed = set(yaml.safe_load(databases.read_text()))
    assert "virsorter2" in listed
    assert not listed & {"vibrant", "vibrant_models", "dvf_models"}
    assert listed == asked_by_check(config)
    digest = hashlib.sha256(recipe.read_bytes()).hexdigest()
    assert f"from the recipe file {recipe}" in config.read_text() and digest in config.read_text()
    record = json.loads((project / "inputs/imported-from-lagoon.json").read_text())
    assert record["recipe"] == "context-variant"
    assert record["recipe_file"] == {"path": str(recipe), "sha256": digest}
    fill_databases(project)
    check = pipeline("check", config)
    assert check.returncode == 0, check.stdout + check.stderr
    plan = pipeline("plan", config)
    assert plan.returncode == 0, plan.stdout + plan.stderr
    assert not planned_rules(plan) & set(UPSTREAM_RULES), planned_rules(plan) & set(UPSTREAM_RULES)
    assert "rule annotation_viral_context" in planned_rules(plan)


def test_unfinished_stage_is_refused_with_imp001(tmp_path):
    run = lagoon_run(tmp_path)
    project = tmp_path / "study"
    assert_refused(
        init(project, run, "catalog"), "IMP001", project, "done/catalog.tsv", "--from-stage per-sample"
    )
    (run / "done/per_sample.tsv").unlink()
    assert_refused(
        init(project, run, "per-sample"), "IMP001", project, "done/per_sample.tsv", "Lagoon part A"
    )
    (run / "done/per_sample.tsv").write_text("step\tstate\nper_sample\tFAILED\n")
    assert_refused(init(project, run, "per-sample"), "IMP001", project, "state OK", "FAILED")
    (run / "done/per_sample.tsv").write_text("step\tstate\nother_step\tOK\n")
    assert_refused(init(project, run, "per-sample"), "IMP001", project, "step per_sample", "no such row")


def test_a_later_stage_marker_also_finishes_an_earlier_stage(tmp_path):
    needs_snakemake()
    run = lagoon_run(tmp_path, "catalog")
    (run / "done/per_sample.tsv").unlink()  # also_finished_by: [catalog]
    project = tmp_path / "study"
    result = init(project, run, "per-sample")
    assert result.returncode == 0, result.stderr
    record = json.loads((project / "inputs/imported-from-lagoon.json").read_text())
    assert record["source"]["marker"]["path"] == str(run / "done/catalog.tsv")


def test_no_sample_folders_is_refused_with_imp001(tmp_path):
    run = lagoon_run(tmp_path)
    shutil.rmtree(run / "per_sample")
    project = tmp_path / "study"
    assert_refused(init(project, run, "per-sample"), "IMP001", project, "per_sample/*")
    assert_refused(
        init(project, tmp_path / "absent", "per-sample", layout=layout_file(tmp_path)), "IMP001", project
    )


def test_missing_file_is_refused_with_imp002(tmp_path):
    run = lagoon_run(tmp_path, "catalog")
    contigs = run / "per_sample/S2/assembly/contigs.fasta"
    contigs.unlink()
    (run / "quant/votu_rpkm.tsv").unlink()
    project = tmp_path / "study"
    result = init(project, run, "catalog")
    assert_refused(result, "IMP002", project, f"missing: {contigs}", "votu_rpkm.tsv")


def test_empty_files_are_refused_with_imp002(tmp_path):
    run = lagoon_run(tmp_path)
    project = tmp_path / "study"
    contigs = run / "per_sample/S1/assembly/contigs.fasta"
    contigs.write_text("")
    assert_refused(init(project, run, "per-sample"), "IMP002", project, f"empty: {contigs}")
    contigs.write_text(">c1\nACGT\n")
    # An empty candidate FASTA is accepted only when its provenance table lists no sequence.
    candidates = run / "per_sample/S1/viruses/candidates.fna"
    candidates.write_text("")
    result = init(project, run, "per-sample")
    assert_refused(result, "IMP002", project, f"empty: {candidates}", "lists 1 sequence ids")
    candidates.write_text(">cand_0001\nACGT\n")
    (run / "per_sample/S1/viruses/candidates.tsv").write_text("")
    assert_refused(init(project, run, "per-sample"), "IMP002", project, "empty: ", "candidates.tsv")


def test_fallback_stands_in_only_when_the_condition_allows_it(tmp_path):
    needs_snakemake()
    run = lagoon_run(tmp_path)
    for sample in ("S1", "S2"):
        for mate in (1, 2):
            (run / f"per_sample/{sample}/hostfree/{sample}_R{mate}.fq.gz").unlink()
    project = tmp_path / "study"
    result = init(project, run, "per-sample")
    assert result.returncode == 0, result.stderr  # skipped_no_reference: the trimmed reads are the same data
    rows = (project / "samples.tsv").read_text().splitlines()
    assert rows[1].split("\t")[1] == str(run / "per_sample/S1/trimmed/S1_R1.fq.gz")
    text = (project / "configs/from-lagoon/config.yaml").read_text()
    assert (
        "2 use per_sample/{sample}/trimmed/{sample}_R1.fq.gz, per_sample/{sample}/trimmed/{sample}_R2.fq.gz"
        in text
    )
    assert "(no host reference in that run)" in text
    record = json.loads((project / "inputs/imported-from-lagoon.json").read_text())
    by_role = {(entry["role"], entry.get("sample")): entry for entry in record["files"]}
    assert by_role[("read2", "S2")]["source"] == "fallback"

    (run / "per_sample/S1/hostfree/report.tsv").write_text("sample\tmode\nS1\thost_removed\n")
    other = tmp_path / "other"
    assert_refused(init(other, run, "per-sample"), "IMP002", other, "hostfree/S1_R1.fq.gz", "host_removed")
    # A missing report counts as allowed here (missing_table: allowed) ...
    (run / "per_sample/S1/hostfree/report.tsv").unlink()
    assert init(tmp_path / "third", run, "per-sample").returncode == 0
    # ... and as refused when the layout says so.
    strict = layout_file(
        tmp_path / "strict", LAYOUT.replace("missing_table: allowed", "missing_table: refused")
    )
    fourth = tmp_path / "fourth"
    assert_refused(init(fourth, run, "per-sample", layout=strict), "IMP002", fourth, "records no mode")


def test_disagreeing_samples_and_tables_are_refused_with_imp003(tmp_path):
    run = lagoon_run(tmp_path, "catalog")
    project = tmp_path / "study"
    for matrix in MATRICES:  # the matrices know only S1, the run has folders S1 and S2
        path = run / "quant" / matrix
        path.write_text("".join(line.rsplit("\t", 1)[0] + "\n" for line in path.read_text().splitlines()))
    assert_refused(init(project, run, "catalog"), "IMP003", project, "differing: S2")

    run = lagoon_run(tmp_path / "second")
    lagoon_sample(run, "S3", [])  # a folder the per-sample marker (2 samples) does not count
    assert_refused(init(project, run, "per-sample"), "IMP003", project, "records 2 samples", "S3")

    run = lagoon_run(tmp_path / "third")
    (run / "per_sample/S1/viruses/candidates.tsv").write_text(PROVENANCE_HEADER + "cand_0009\tA\t14\n")
    assert_refused(init(project, run, "per-sample"), "IMP003", project, "cand_0009")

    run = lagoon_run(tmp_path / "fourth")
    (run / "per_sample/S1/viruses/candidates.tsv").write_text("id\ttools\ncand_0001\tA\n")
    assert_refused(init(project, run, "per-sample"), "IMP003", project, "no seq_id column")


def test_members_and_clusters_must_agree_with_imp003(tmp_path):
    run = lagoon_run(tmp_path, "catalog")
    project = tmp_path / "study"
    members = run / "vcat/members.tsv"
    members.write_text(MEMBERS_HEADER + "".join(f"{n}\tS9\tx\t14\n" for n in VOTUS))
    assert_refused(init(project, run, "catalog"), "IMP003", project, "names samples without a folder: S9")
    members.write_text(MEMBERS_HEADER + "".join(f"{n}\t{n[:2]}\tx\t14\n" for n in VOTUS[:2]))
    assert_refused(init(project, run, "catalog"), "IMP003", project, "cluster members are not in", VOTUS[2])
    members.write_text("joint\tsample\n" + "".join(f"{n}\t{n[:2]}\n" for n in VOTUS))
    assert_refused(init(project, run, "catalog"), "IMP003", project, "needs joint_id and sample columns")
    members.write_text(MEMBERS_HEADER + "".join(f"{n}\t{n[:2]}\tx\t14\n" for n in VOTUS))
    (run / "vcat/clusters.tsv").write_text("unknown_rep\tunknown_rep\n")
    assert_refused(init(project, run, "catalog"), "IMP003", project, "do not agree", "unknown_rep")


def test_sample_folders_that_are_not_sample_ids_are_refused_with_imp003(tmp_path):
    run = lagoon_run(tmp_path)
    lagoon_sample(run, "bad name", [])
    project = tmp_path / "study"
    assert_refused(init(project, run, "per-sample"), "IMP003", project, "cannot use as sample ids: bad name")


def test_existing_files_are_never_overwritten(tmp_path):
    needs_snakemake()
    run = lagoon_run(tmp_path)
    project = tmp_path / "study"
    assert init(project, run, "per-sample").returncode == 0
    files = {path: path.read_bytes() for path in project.rglob("*") if path.is_file()}
    result = init(project, run, "per-sample")
    assert result.returncode == 2
    assert "ERROR [PRJ001]" in result.stderr and "configs/from-lagoon/config.yaml" in result.stderr
    assert {path: path.read_bytes() for path in project.rglob("*") if path.is_file()} == files


def test_pilot_writes_subsets_with_its_own_samples_and_run(tmp_path):
    needs_snakemake()
    run = lagoon_run(tmp_path, "catalog")
    before = snapshot(run)
    project = tmp_path / "study"
    assert init(project, run, "catalog").returncode == 0
    result = init(project, run, "catalog", "--pilot-samples", "1", "--pilot-votus", "2")
    assert result.returncode == 0, result.stderr
    assert snapshot(run) == before
    pilot = project / "inputs/lagoon-pilot"
    assert (pilot / "votu_tpm.tsv").read_text() == f"vOTU\tS1\n{VOTUS[0]}\t0\n{VOTUS[1]}\t1\n"
    assert (pilot / "clusters.tsv").read_text() == "".join(f"{name}\t{name}\n" for name in VOTUS[:2])
    fasta = (pilot / "representatives.fna").read_text()
    assert fasta.count(">") == 2 and VOTUS[2] not in fasta
    assert [line.split("\t")[0] for line in (pilot / "samples.tsv").read_text().splitlines()] == [
        "sample",
        "S1",
    ]
    config = project / "configs/from-lagoon-pilot/config.yaml"
    data = yaml.safe_load(config.read_text())
    assert data["samples"] == "inputs/lagoon-pilot/samples.tsv"
    assert data["run"]["directory"] == "runs/from-lagoon-pilot-001"
    assert data["databases"] == "../from-lagoon/databases.yaml"
    imports = data["modules"]["result_summary"]["parameters"]["imports"]
    assert imports["tpm"] == str(pilot / "votu_tpm.tsv")
    assert imports["members"] == str(run / "vcat/members.tsv")
    assert "# PILOT: the first 1 samples and the first 2 vOTUs" in config.read_text()
    context = load_context(config, ROOT)
    assert context.samples == ["S1"] and Path(context.catalog()) == pilot / "representatives.fna"
    record = json.loads((pilot / "imported-from-lagoon.json").read_text())
    assert record["pilot"]["samples"] == 1 and record["pilot"]["votus"] == 2
    assert {Path(entry["path"]).name for entry in record["pilot"]["written"]} == {
        "representatives.fna",
        "clusters.tsv",
        *MATRICES,
    }
    assert all("sha256" in entry for entry in record["pilot"]["written"])
    assert {entry.get("sample") for entry in record["files"]} == {None, "S1"}
    again = init(project, run, "catalog", "--pilot-samples", "1")
    assert again.returncode == 2 and "ERROR [PRJ001]" in again.stderr


def test_per_sample_pilot_keeps_the_first_samples(tmp_path):
    needs_snakemake()
    run = lagoon_run(tmp_path)
    project = tmp_path / "study"
    assert init(project, run, "per-sample", "--pilot-samples", "1").returncode == 0
    rows = (project / "inputs/lagoon-pilot/samples.tsv").read_text().splitlines()
    assert [row.split("\t")[0] for row in rows] == ["sample", "S1"]
    assert (project / "configs/from-lagoon/databases.yaml").is_file()  # shared with a later full import
    shared = (project / "configs/from-lagoon/databases.yaml").read_bytes()
    assert init(project, run, "per-sample").returncode == 0
    assert (
        yaml.safe_load((project / "configs/from-lagoon/config.yaml").read_text())["samples"] == "samples.tsv"
    )
    assert (project / "configs/from-lagoon/databases.yaml").read_bytes() == shared


@pytest.mark.parametrize(
    "extra, words",
    [
        (["--from-stage", "per-sample"], "need --import-layout"),
        (["--from-run", "RUN"], "need --import-layout"),
        (["--import-layout", "LAYOUT", "--from-run", "RUN"], "--from-stage"),
        (["--import-layout", "LAYOUT", "--from-stage", "per-sample"], "--from-run"),
        (["--import-layout", "LAYOUT", "--from-run", "RUN", "--from-stage", "stage9"], "per-sample, catalog"),
        (
            [
                "--import-layout",
                "LAYOUT",
                "--from-run",
                "RUN",
                "--from-stage",
                "per-sample",
                "--pilot-votus",
                "5",
            ],
            "per-sample has no vOTUs",
        ),
        (
            [
                "--import-layout",
                "LAYOUT",
                "--from-run",
                "RUN",
                "--from-stage",
                "per-sample",
                "--pilot-samples",
                "0",
            ],
            "positive",
        ),
        (
            [
                "--import-layout",
                "LAYOUT",
                "--from-run",
                "RUN",
                "--from-stage",
                "catalog",
                "--catalog",
                "x.fa",
            ],
            "--catalog",
        ),
        (
            ["--import-layout", "LAYOUT", "--from-run", "RUN", "--from-stage", "per-sample"]
            + ["--recipe", "catalog-to-virome-ecology"],
            "no viral",
        ),
    ],
)
def test_options_that_do_not_go_together_are_refused_with_imp004(tmp_path, extra, words):
    run = lagoon_run(tmp_path)
    layout = layout_file(tmp_path)
    project = tmp_path / "study"
    command = [sys.executable, str(PIPELINE), "init", "--project", str(project)]
    command += [{"RUN": str(run), "LAYOUT": str(layout)}.get(word, word) for word in extra]
    result = subprocess.run(command, capture_output=True, text=True)
    assert_refused(result, "IMP004", project, words)


def test_project_inside_the_run_is_refused(tmp_path):
    run = lagoon_run(tmp_path)
    project = run / "virostack"
    assert_refused(init(project, run, "per-sample"), "IMP004", project, "inside the run")
    assert not project.exists()


BAD_LAYOUTS = [
    ("name: lagoon\n", "name: lagoon\nversion: 3\n", "unknown key version"),
    ("schema_version: 1\n", "schema_version: 2\n", "must be 1"),
    ("name: lagoon\n", "name: Lagoon Flow\n", "lower-case"),
    (
        "      contigs: per_sample/{sample}/assembly/contigs.fasta\n",
        "      contigs: /data/contigs.fasta\n",
        "must contain {sample}",
    ),
    (
        "      contigs: per_sample/{sample}/assembly/contigs.fasta\n",
        "      contigs: ../{sample}/contigs.fasta\n",
        "relative to the run directory",
    ),
    (
        "      contigs: per_sample/{sample}/assembly/contigs.fasta\n",
        "      contigs: per_sample/{name}/contigs.fasta\n",
        "the only placeholder is {sample}",
    ),
    ("  catalog: vcat/representatives.fna\n", "  catalog: vcat/{sample}.fna\n", "cannot contain {sample}"),
    (
        "  folders: per_sample/*\n",
        "  folders: per_sample/*\n  name_pattern: '[a-z'\n",
        "not a regular expression",
    ),
    (
        "    replaces: [qc, host_filter, assembly, viral_detection]\n",
        "    replaces: [qc, host_filter, assembly, read_trimming]\n",
        "not ViroStack modules: read_trimming",
    ),
    ("    also_finished_by: [catalog]\n", "    also_finished_by: [final]\n", "not another stage: final"),
    (
        "    sample_products: [reads, contigs, candidates]\n",
        "    sample_products: [reads, contigs, bins]\n",
        "not in sample_products: bins",
    ),
    (
        "    run_products: [catalog, clusters, members, counts, tpm, rpkm, mean_depth]\n",
        "    run_products: [catalog, clusters, members]\n",
        "come with the four abundance matrices",
    ),
    (
        "    run_products: [catalog, clusters, members, counts, tpm, rpkm, mean_depth]\n",
        "    run_products: [catalog, counts, tpm]\n",
        "all four or none",
    ),
    ("        missing_table: allowed\n", "        missing_table: sometimes\n", "allowed or refused"),
    ("      id_column: seq_id\n", "      id_column: seq_id\n      kind: fasta\n", "unknown key kind"),
    (
        "      pass_value: OK\n      sample_count_column: n_samples\n    also",
        "      sample_count_column: n_samples\n    also",
        "needs pass_value",
    ),
]


@pytest.mark.parametrize("old, new, words", BAD_LAYOUTS, ids=[words for _, _, words in BAD_LAYOUTS])
def test_invalid_layout_files_are_refused_with_imp005(tmp_path, old, new, words):
    assert old in LAYOUT
    run = lagoon_run(tmp_path)
    layout = layout_file(tmp_path / "bad", LAYOUT.replace(old, new, 1))
    project = tmp_path / "study"
    assert_refused(init(project, run, "per-sample", layout=layout), "IMP005", project, str(layout), words)


def test_missing_or_unreadable_layout_file_is_refused_with_imp005(tmp_path):
    run = lagoon_run(tmp_path)
    project = tmp_path / "study"
    absent = tmp_path / "absent.yaml"
    assert_refused(init(project, run, "per-sample", layout=absent), "IMP005", project, "no layout file")
    broken = layout_file(tmp_path / "broken", "name: [unclosed\n")
    assert_refused(init(project, run, "per-sample", layout=broken), "IMP005", project, "not readable YAML")


def test_a_configuration_that_does_not_load_is_refused_with_imp006(tmp_path):
    needs_snakemake()
    data = yaml.safe_load((ROOT / "config/recipes/reads-to-votu-abundance.yaml").read_text())
    data["name"] = "odd-recipe"
    for entry in data["modules"]:
        if entry["name"] == "viral_catalog":
            entry["parameters"] = {"not_a_setting": 1}
    recipe = tmp_path / "odd.yaml"
    recipe.write_text(yaml.safe_dump(data, sort_keys=False))
    run = lagoon_run(tmp_path)
    project = tmp_path / "study"
    result = init(project, run, "per-sample", "--recipe", str(recipe))
    assert_refused(result, "IMP006", project, "does not load", "not_a_setting")
    assert not (project / "inputs").exists()


@pytest.mark.parametrize("operation", ["changed_sequence", "duplicate_ids"])
def test_rejects_unbound_candidate_provenance(tmp_path, operation):
    run = lagoon_run(tmp_path)
    folder = run / "per_sample/S1/viruses"
    fasta = folder / "candidates.fna"
    table = folder / "candidates.tsv"
    source = fasta.read_text()
    sequence = source.splitlines()[1]
    digest = hashlib.sha256(sequence.upper().encode()).hexdigest()
    record = f"cand_0001\tA\t{len(sequence)}\t{digest}\n"
    table.write_text("seq_id\ttools\tlength\tsequence_sha256\n" + record)

    pristine = tmp_path / "pristine"
    result = init(pristine, run, "per-sample")
    assert result.returncode == 0, result.stderr
    if operation == "changed_sequence":
        fasta.write_text(source.replace(sequence, "T" + sequence[1:]))
        error = "sequence_sha256"
    else:
        fasta.write_text(source * 2)
        table.write_text(table.read_text() + record)
        error = "duplicate"
    project = tmp_path / "new"
    assert_refused(init(project, run, "per-sample"), "IMP003", project, "cand_0001", error)


def test_candidate_provenance_export_is_bound_to_quality_input_only_when_selected(tmp_path):
    needs_snakemake()
    run = lagoon_run(tmp_path)
    layout = layout_file(
        tmp_path, LAYOUT.replace("id_column: seq_id", "id_column: candidate_id\n      caller_support: true")
    )
    for sample in ("S1", "S2"):
        folder = run / "per_sample" / sample / "viruses"
        provenance = folder / "candidates.tsv"
        provenance.write_text(
            "candidate_id\tsource_tools\tsequence_sha256\n"
            + (f"cand_0001\tA,B\t{hashlib.sha256(b'ACGTACGTACGTAC').hexdigest()}\n" if sample == "S1" else "")
        )
    project = tmp_path / "study"
    result = init(project, run, "per-sample", layout=layout)
    assert result.returncode == 0, result.stderr
    with (project / "samples.tsv").open() as handle:
        samples = list(csv.DictReader(handle, delimiter="\t"))
    for row in samples:
        assert Path(row["viral_candidates_provenance"]) == (
            run / "per_sample" / row["sample"] / "viruses/candidates.tsv"
        )
    fill_databases(project)
    config = project / "configs/from-lagoon/config.yaml"
    baseline = pipeline("plan", config)
    assert baseline.returncode == 0, baseline.stderr
    assert "--imported-provenance" not in baseline.stdout
    effective = yaml.safe_load(config.read_text())
    quality = effective["modules"]["viral_quality"]
    quality["parameters"] = {**quality.get("parameters", {}), "use_imported_candidate_support": True}
    config.write_text(yaml.safe_dump(effective))
    planned = pipeline("plan", config)
    assert planned.returncode == 0, planned.stderr
    for row in samples:
        assert f"--imported-provenance {row['viral_candidates_provenance']}" in planned.stdout
