"""`init --from-mp75 RUN --from-stage {stage1,stage2}`: a project that continues an mp75 run.

The mock runs below use the mp75 layout of workflow/microplastic_75/ in the mp75 repository:
rules/01_reads.smk (samples/S/01_qc/clean_{1,2}.fq.gz; samples/S/02_host_filter/analysis_{1,2}.fq.gz,
links to the QC reads when there is no host reference, and host_filter.tsv), 02_assembly.smk
(03_assembly/final.contigs.fa), 03_viruses.smk (04_viral_detection/viral_candidates.fa, empty when no
detector found anything, and viral_candidates.provenance.tsv), 04_catalog.smk (catalog/votu_representatives.fa,
votu_clusters.tsv, all_samples_viral_candidates.manifest.tsv), 05_abundance.smk (abundance/votu_*.tsv) and
compatibility.smk (stages/stage1_per_sample.done.tsv, stages/stage2_catalog.done.tsv).
"""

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
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.config import load_context  # noqa: E402

PROVENANCE_HEADER = "candidate_id\tsource_tools\tsource_ids\tlength\tsequence_sha256\tsource_descriptions\n"
MEMBERS_HEADER = (
    "joint_id\tsample_id\toriginal_id\toriginal_description\tlength\tsequence_sha256\tsource_fasta\n"
)
MATRICES = ("votu_counts_breadth_filtered.tsv", "votu_tpm.tsv", "votu_rpkm.tsv", "votu_mean_depth.tsv")
VOTUS = [
    "S1__viral_candidate_00000001_0a1b2c3d4e5f6a7b__0a1b2c3d4e5f6a7b",
    "S2__viral_candidate_00000001_1b2c3d4e5f6a7b8c__1b2c3d4e5f6a7b8c",
    "S2__viral_candidate_00000002_2c3d4e5f6a7b8c9d__2c3d4e5f6a7b8c9d",
]
UPSTREAM_RULES = ("rule qc_reads", "rule host_filter_reads", "rule assemble_reads", "rule viral_caller")
UPSTREAM_RULES += ("rule merge_viral_candidates", "rule prepare_dvf_script")
CATALOG_RULES = ("rule assess_viral_quality", "rule collect_viral_catalog", "rule build_viral_catalog")
ABUNDANCE_RULES = ("rule viral_read_mapping", "rule summarize_viral_abundance", "rule viral_mapping_index")


def write_reads(path: Path, mate: int) -> None:
    with gzip.open(path, "wt") as handle:
        for name, sequence in (("r1", "ACGTACGTAC"), ("r2", "TTGACCAGTA")):
            handle.write(f"@{name}/{mate}\n{sequence}\n+\n{'I' * len(sequence)}\n")


def mp75_sample(run: Path, sample: str, candidates: list[str]) -> None:
    """One sample's Stage 1 products; `candidates` empty means no detector found any."""
    folder = run / "samples" / sample
    for part in ("01_qc", "02_host_filter", "03_assembly", "04_viral_detection"):
        (folder / part).mkdir(parents=True)
    for mate in (1, 2):
        write_reads(folder / f"01_qc/clean_{mate}.fq.gz", mate)
        # Without a host reference mp75 links the analysis reads to the QC reads (01_reads.smk).
        (folder / f"02_host_filter/analysis_{mate}.fq.gz").symlink_to(folder / f"01_qc/clean_{mate}.fq.gz")
    (folder / "02_host_filter/host_filter.tsv").write_text(
        f"sample\tmode\treference\n{sample}\tpassthrough_no_host_reference\t\n"
    )
    (folder / "03_assembly/final.contigs.fa").write_text(">k141_1\nACGTACGTACGTAC\n>k141_2\nTTGACCAGTAGG\n")
    fasta = "".join(f">{name} sources=VIBRANT\nACGTACGTACGTAC\n" for name in candidates)
    (folder / "04_viral_detection/viral_candidates.fa").write_text(fasta)
    rows = "".join(f"{name}\tVIBRANT\tVIBRANT:k141_1\t14\tabc\tVIBRANT:k141_1\n" for name in candidates)
    (folder / "04_viral_detection/viral_candidates.provenance.tsv").write_text(PROVENANCE_HEADER + rows)


def mp75_run(base: Path, stage: str = "stage1") -> Path:
    """A finished mp75 run: S2 found no candidates (stage1); stage2 adds catalog and matrices."""
    run = base / "mp75-run"
    mp75_sample(run, "S1", ["viral_candidate_00000001_0a1b2c3d4e5f6a7b"])
    second = [] if stage == "stage1" else ["viral_candidate_00000001_1b2c3d4e5f6a7b8c"]
    mp75_sample(run, "S2", second)
    (run / "stages").mkdir()
    (run / "stages/stage1_per_sample.done.tsv").write_text(
        "stage\tstatus\tsample_count\nstage1_per_sample\tPASS\t2\n"
    )
    if stage == "stage2":
        (run / "catalog").mkdir()
        (run / "abundance").mkdir()
        (run / "catalog/votu_representatives.fa").write_text(
            "".join(f">{name} source={name[:2]}\nACGTACGTACGTAC\n" for name in VOTUS)
        )
        (run / "catalog/votu_clusters.tsv").write_text("".join(f"{name}\t{name}\n" for name in VOTUS))
        (run / "catalog/all_samples_viral_candidates.manifest.tsv").write_text(
            MEMBERS_HEADER + "".join(f"{name}\t{name[:2]}\tx\tx\t14\tabc\t/x\n" for name in VOTUS)
        )
        for matrix in MATRICES:
            (run / "abundance" / matrix).write_text(
                "vOTU\tS1\tS2\n" + "".join(f"{name}\t{i}\t{i + 1}\n" for i, name in enumerate(VOTUS))
            )
        (run / "stages/stage2_catalog.done.tsv").write_text(
            "stage\tstatus\tcatalog_id\tsample_count\nstage2_catalog\tPASS\tcatalog-1\t2\n"
        )
    return run


def init(project: Path, run: Path, stage: str, *extra: str) -> subprocess.CompletedProcess:
    command = [sys.executable, str(PIPELINE), "init", "--project", str(project)]
    command += ["--from-mp75", str(run), "--from-stage", stage, *extra]
    return subprocess.run(command, capture_output=True, text=True)


def pipeline(command: str, config: Path) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(PIPELINE), command, "--config", str(config)], capture_output=True, text=True
    )


def fill_databases(project: Path) -> None:
    """Fixture paths for every database the generated databases.yaml lists (not real databases)."""
    (project / "db/v232").mkdir(parents=True)
    (project / "db/v232/RefSeq.232.g2g.parquet").write_text("fixture")
    databases = project / "configs/from-mp75/databases.yaml"
    names = yaml.safe_load(databases.read_text())
    databases.write_text(
        yaml.safe_dump({n: {"path": "db", "version": "232" if n == "vcontact3" else "x"} for n in names})
    )


def snapshot(run: Path) -> dict[str, tuple]:
    """Every mp75 file with size, mtime and content hash: the import must leave all unchanged."""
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


def test_stage1_import_fills_candidates_and_plans_without_upstream_jobs(tmp_path):
    needs_snakemake()
    run = mp75_run(tmp_path)
    before = snapshot(run)
    project = tmp_path / "study"
    result = init(project, run, "stage1")
    assert result.returncode == 0, result.stderr
    assert snapshot(run) == before  # read in place: nothing in the mp75 run changed

    config = project / "configs/from-mp75/config.yaml"
    text = config.read_text()
    assert text.startswith(f"# Continues the mp75 run {run} from Stage 1"), text[:300]
    assert "no candidates (empty FASTA, provenance lists none): S2" in text
    data = yaml.safe_load(text)
    assert data["run"]["directory"] == "runs/from-mp75-001"
    modules = data["modules"]
    for name in ("qc", "host_filter", "assembly", "viral_detection"):
        assert modules[name] == {"enabled": False}, name
    for name in ("viral_quality", "viral_catalog", "viral_abundance", "mag_binning"):
        assert modules[name]["enabled"] is True, name
    rows = (project / "samples.tsv").read_text().splitlines()
    assert rows[0] == "sample\tread1\tread2\tcontigs\tviral_candidates"
    s1 = run / "samples/S1"
    assert rows[1].split("\t") == [
        "S1",
        str(s1 / "02_host_filter/analysis_1.fq.gz"),
        str(s1 / "02_host_filter/analysis_2.fq.gz"),
        str(s1 / "03_assembly/final.contigs.fa"),
        str(s1 / "04_viral_detection/viral_candidates.fa"),
    ]
    assert rows[2].split("\t")[4] == str(run / "samples/S2/04_viral_detection/viral_candidates.fa")

    record = json.loads((project / "inputs/imported-from-mp75.json").read_text())
    assert record["mp75"]["run"] == str(run) and record["mp75"]["stage"] == "stage1"
    assert record["mp75"]["marker"]["status"] == "PASS" and record["samples"] == ["S1", "S2"]
    assert "--from-stage stage1" in record["command"] and record["virostack"]["commit"]
    assert record["modules_mp75_ran"] == ["qc", "host_filter", "assembly", "viral_detection"]
    by_role = {(entry["role"], entry.get("sample")): entry for entry in record["files"]}
    provenance = by_role[("candidate_provenance", "S1")]
    assert provenance["sha256"] == hashlib.sha256(Path(provenance["path"]).read_bytes()).hexdigest()
    assert (
        by_role[("viral_candidates", "S2")]["bytes"] == 0
        and by_role[("viral_candidates", "S2")]["sequences"] == 0
    )
    read = by_role[("read1", "S1")]
    assert read["resolved"] == str(s1 / "01_qc/clean_1.fq.gz") and "mtime" in read and "sha256" not in read

    fill_databases(project)
    check = pipeline("check", config)
    assert check.returncode == 0, check.stdout + check.stderr
    plan = pipeline("plan", config)
    assert plan.returncode == 0, plan.stdout + plan.stderr
    rules = planned_rules(plan)
    assert not rules & set(UPSTREAM_RULES), rules & set(UPSTREAM_RULES)
    assert {"rule assess_viral_quality", "rule build_viral_catalog", "rule viral_read_mapping"} <= rules


def test_stage2_import_binds_the_catalog_and_plans_without_catalog_or_abundance_jobs(tmp_path):
    needs_snakemake()
    run = mp75_run(tmp_path, "stage2")
    before = snapshot(run)
    project = tmp_path / "study"
    result = init(project, run, "stage2")
    assert result.returncode == 0, result.stderr
    assert snapshot(run) == before
    assert "Imported 2 samples, 3 vOTUs" in result.stdout

    config = project / "configs/from-mp75/config.yaml"
    text = config.read_text()
    assert text.startswith(f"# Continues the mp75 run {run} from Stage 2"), text[:300]
    data = yaml.safe_load(text)
    assert data["inputs"] == {"viral_catalog": str(run / "catalog/votu_representatives.fa")}
    modules = data["modules"]
    off = ("qc", "host_filter", "assembly", "viral_detection", "viral_quality", "viral_catalog")
    for name in off + ("viral_abundance", "sample_summary"):
        assert modules[name]["enabled"] is False, name
    tpm = str(run / "abundance/votu_tpm.tsv")
    assert modules["viral_diversity"]["parameters"]["abundance"] == tpm
    assert modules["amg_evidence"]["parameters"]["abundance"] == tpm
    imports = modules["result_summary"]["parameters"]["imports"]
    assert imports["clusters"] == str(run / "catalog/votu_clusters.tsv")
    assert imports["members"] == str(run / "catalog/all_samples_viral_candidates.manifest.tsv")
    assert imports["counts"] == str(run / "abundance/votu_counts_breadth_filtered.tsv")
    rows = [line.split("\t") for line in (project / "samples.tsv").read_text().splitlines()[1:]]
    assert [row[0] for row in rows] == ["S1", "S2"] and all(row[4] == "" for row in rows)
    record = json.loads((project / "inputs/imported-from-mp75.json").read_text())
    hashed = {entry["role"] for entry in record["files"] if "sha256" in entry}
    assert {"clusters", "members", "counts", "tpm", "rpkm", "mean_depth", "stage_marker"} <= hashed
    assert record["mp75"]["marker"]["catalog_id"] == "catalog-1"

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


@pytest.mark.parametrize("stage, extra", [("stage1", ()), ("stage2", ("--no-mags",))])
def test_databases_file_lists_exactly_what_check_asks_for(tmp_path, stage, extra):
    # databases.yaml is the user's checklist: nothing the enabled modules need may be missing and
    # nothing they do not need (the detectors mp75 ran; MAG databases with --no-mags) may be listed.
    project = tmp_path / "study"
    assert init(project, mp75_run(tmp_path, stage), stage, *extra).returncode == 0
    databases = project / "configs/from-mp75/databases.yaml"
    listed = set(yaml.safe_load(databases.read_text()))
    assert not listed & {"vibrant", "vibrant_models", "virsorter2", "dvf_models"}
    databases.write_text("{}\n")
    result = pipeline("check", project / "configs/from-mp75/config.yaml")
    assert "ERROR [RES001]" in result.stderr, result.stderr
    needed = set(re.findall(r"databases\.([a-z0-9_]+)\.path is required by a selected tool", result.stderr))
    assert listed == needed


def test_unfinished_stage_is_refused_with_mpi001(tmp_path):
    run = mp75_run(tmp_path)
    project = tmp_path / "study"
    result = init(project, run, "stage2")
    assert_refused(result, "MPI001", project, "stage2_catalog.done.tsv", "--from-stage stage1")
    (run / "stages/stage1_per_sample.done.tsv").unlink()
    assert_refused(init(project, run, "stage1"), "MPI001", project, "stage1_per_sample.done.tsv")
    (run / "stages/stage1_per_sample.done.tsv").write_text("stage\tstatus\nstage1_per_sample\tFAILED\n")
    assert_refused(init(project, run, "stage1"), "MPI001", project, "status PASS")


def test_missing_file_is_refused_with_mpi002(tmp_path):
    run = mp75_run(tmp_path, "stage2")
    contigs = run / "samples/S2/03_assembly/final.contigs.fa"
    contigs.unlink()
    (run / "abundance/votu_rpkm.tsv").unlink()
    project = tmp_path / "study"
    result = init(project, run, "stage2")
    assert_refused(result, "MPI002", project, f"missing: {contigs}", "votu_rpkm.tsv")


def test_empty_files_are_refused_with_mpi002(tmp_path):
    run = mp75_run(tmp_path)
    project = tmp_path / "study"
    contigs = run / "samples/S1/03_assembly/final.contigs.fa"
    contigs.write_text("")
    assert_refused(init(project, run, "stage1"), "MPI002", project, f"empty: {contigs}")
    contigs.write_text(">k141_1\nACGT\n")
    # An empty candidate FASTA is accepted only when mp75's provenance table lists no candidate.
    candidates = run / "samples/S1/04_viral_detection/viral_candidates.fa"
    candidates.write_text("")
    result = init(project, run, "stage1")
    assert_refused(result, "MPI002", project, f"empty: {candidates}", "lists 1 candidates")


def test_qc_reads_stand_in_only_without_host_subtraction(tmp_path):
    run = mp75_run(tmp_path)
    for sample in ("S1", "S2"):
        for mate in (1, 2):
            (run / f"samples/{sample}/02_host_filter/analysis_{mate}.fq.gz").unlink()
    project = tmp_path / "study"
    assert init(project, run, "stage1").returncode == 0  # passthrough: the QC reads are the same data
    rows = (project / "samples.tsv").read_text().splitlines()
    assert rows[1].split("\t")[1] == str(run / "samples/S1/01_qc/clean_1.fq.gz")
    assert (
        "2 use samples/SAMPLE/01_qc/clean_{1,2}.fq.gz"
        in (project / "configs/from-mp75/config.yaml").read_text()
    )
    (run / "samples/S1/02_host_filter/host_filter.tsv").write_text("sample\tmode\nS1\thost_subtracted\n")
    other = tmp_path / "other"
    assert_refused(init(other, run, "stage1"), "MPI002", other, "analysis_1.fq.gz", "host_subtracted")


def test_disagreeing_samples_and_tables_are_refused_with_mpi003(tmp_path):
    run = mp75_run(tmp_path, "stage2")
    project = tmp_path / "study"
    for matrix in MATRICES:  # the matrices know only S1, the run has folders S1 and S2
        path = run / "abundance" / matrix
        path.write_text("".join(line.rsplit("\t", 1)[0] + "\n" for line in path.read_text().splitlines()))
    assert_refused(init(project, run, "stage2"), "MPI003", project, "differing: S2")

    run = mp75_run(tmp_path / "second")
    mp75_sample(run, "S3", [])  # a folder the Stage 1 marker (2 samples) does not count
    assert_refused(init(project, run, "stage1"), "MPI003", project, "records 2 samples", "S3")

    run = mp75_run(tmp_path / "third")
    (run / "samples/S1/04_viral_detection/viral_candidates.provenance.tsv").write_text(
        PROVENANCE_HEADER + "viral_candidate_00000009_ffff\tVIBRANT\tx\t14\tabc\tx\n"
    )
    assert_refused(init(project, run, "stage1"), "MPI003", project, "viral_candidate_00000009_ffff")


def test_existing_files_are_never_overwritten(tmp_path):
    run = mp75_run(tmp_path)
    project = tmp_path / "study"
    assert init(project, run, "stage1").returncode == 0
    files = {path: path.read_bytes() for path in project.rglob("*") if path.is_file()}
    result = init(project, run, "stage1")
    assert result.returncode == 2
    assert "ERROR [PRJ001]" in result.stderr and "configs/from-mp75/config.yaml" in result.stderr
    assert {path: path.read_bytes() for path in project.rglob("*") if path.is_file()} == files


def test_pilot_writes_subsets_with_its_own_samples_and_run(tmp_path):
    run = mp75_run(tmp_path, "stage2")
    before = snapshot(run)
    project = tmp_path / "study"
    assert init(project, run, "stage2").returncode == 0
    result = init(project, run, "stage2", "--pilot-samples", "1", "--pilot-votus", "2")
    assert result.returncode == 0, result.stderr
    assert snapshot(run) == before
    pilot = project / "inputs/mp75-pilot"
    assert (pilot / "votu_tpm.tsv").read_text() == f"vOTU\tS1\n{VOTUS[0]}\t0\n{VOTUS[1]}\t1\n"
    assert (pilot / "votu_clusters.tsv").read_text() == "".join(f"{name}\t{name}\n" for name in VOTUS[:2])
    fasta = (pilot / "votu_representatives.fa").read_text()
    assert fasta.count(">") == 2 and VOTUS[2] not in fasta
    assert [line.split("\t")[0] for line in (pilot / "samples.tsv").read_text().splitlines()] == [
        "sample",
        "S1",
    ]
    config = project / "configs/from-mp75-pilot/config.yaml"
    data = yaml.safe_load(config.read_text())
    assert data["samples"] == "inputs/mp75-pilot/samples.tsv"
    assert data["run"]["directory"] == "runs/from-mp75-pilot-001"
    assert data["databases"] == "../from-mp75/databases.yaml"
    imports = data["modules"]["result_summary"]["parameters"]["imports"]
    assert imports["tpm"] == str(pilot / "votu_tpm.tsv")
    assert imports["members"] == str(run / "catalog/all_samples_viral_candidates.manifest.tsv")
    context = load_context(config, ROOT)
    assert context.samples == ["S1"] and Path(context.catalog()) == pilot / "votu_representatives.fa"
    record = json.loads((pilot / "imported-from-mp75.json").read_text())
    assert record["pilot"]["samples"] == 1 and record["pilot"]["votus"] == 2
    assert {Path(entry["path"]).name for entry in record["pilot"]["written"]} == {
        "votu_representatives.fa",
        "votu_clusters.tsv",
        *MATRICES,
    }
    assert all("sha256" in entry for entry in record["pilot"]["written"])
    assert {entry.get("sample") for entry in record["files"]} == {None, "S1"}
    again = init(project, run, "stage2", "--pilot-samples", "1")
    assert again.returncode == 2 and "ERROR [PRJ001]" in again.stderr


def test_stage1_pilot_keeps_the_first_samples(tmp_path):
    run = mp75_run(tmp_path)
    project = tmp_path / "study"
    assert init(project, run, "stage1", "--pilot-samples", "1").returncode == 0
    rows = (project / "inputs/mp75-pilot/samples.tsv").read_text().splitlines()
    assert [row.split("\t")[0] for row in rows] == ["sample", "S1"]
    assert (project / "configs/from-mp75/databases.yaml").is_file()  # shared with a later full import
    assert init(project, run, "stage1").returncode == 0
    assert yaml.safe_load((project / "configs/from-mp75/config.yaml").read_text())["samples"] == "samples.tsv"


@pytest.mark.parametrize(
    "extra, words",
    [
        (["--from-stage", "stage1"], "need --from-mp75"),
        (["--from-mp75", "RUN"], "--from-stage"),
        (["--from-mp75", "RUN", "--from-stage", "stage1", "--pilot-votus", "5"], "Stage 1 has no vOTUs"),
        (["--from-mp75", "RUN", "--from-stage", "stage1", "--pilot-samples", "0"], "positive"),
        (["--from-mp75", "RUN", "--from-stage", "stage2", "--catalog", "x.fa"], "--catalog"),
        (
            ["--from-mp75", "RUN", "--from-stage", "stage1", "--recipe", "catalog-to-virome-ecology"],
            "no viral",
        ),
    ],
)
def test_options_that_do_not_go_together_are_refused_with_mpi004(tmp_path, extra, words):
    run = mp75_run(tmp_path)
    project = tmp_path / "study"
    command = [sys.executable, str(PIPELINE), "init", "--project", str(project)]
    command += [str(run) if word == "RUN" else word for word in extra]
    result = subprocess.run(command, capture_output=True, text=True)
    assert_refused(result, "MPI004", project, words)


def test_project_inside_the_mp75_run_is_refused(tmp_path):
    run = mp75_run(tmp_path)
    project = run / "virostack"
    assert_refused(init(project, run, "stage1"), "MPI004", project, "inside the mp75 run")
    assert not project.exists()


@pytest.mark.parametrize("stage", ["stage1", "stage2"])
def test_mp75_compatible_recipe_imports_and_keeps_the_dramv_context_database(tmp_path, stage):
    # mp75-compatible runs DRAM-v with VirSorter2 context, so viral_annotation needs the virsorter2
    # database although viral_detection (the detectors mp75 ran) is off after the import.
    needs_snakemake()
    project = tmp_path / "study"
    result = init(project, mp75_run(tmp_path, stage), stage, "--recipe", "mp75-compatible")
    assert result.returncode == 0, result.stderr
    config = project / "configs/from-mp75/config.yaml"
    databases = project / "configs/from-mp75/databases.yaml"
    listed = set(yaml.safe_load(databases.read_text()))
    assert "virsorter2" in listed
    assert not listed & {"vibrant", "vibrant_models", "dvf_models"}
    saved = databases.read_text()
    databases.write_text("{}\n")
    missing = pipeline("check", config)
    needed = set(re.findall(r"databases\.([a-z0-9_]+)\.path is required by a selected tool", missing.stderr))
    assert listed == needed, (listed ^ needed, missing.stderr[-2000:])
    databases.write_text(saved)
    fill_databases(project)
    check = pipeline("check", config)
    assert check.returncode == 0, check.stdout + check.stderr
    plan = pipeline("plan", config)
    assert plan.returncode == 0, plan.stdout + plan.stderr
    assert not planned_rules(plan) & set(UPSTREAM_RULES), planned_rules(plan) & set(UPSTREAM_RULES)
    assert "rule annotation_viral_context" in planned_rules(plan)
