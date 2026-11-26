"""Post-run tools read a viral_abundance that `extend --from-run` reused (pilot gap, 2026-11-23).

An extended run that reuses viral_abundance has the module off in its recorded configuration and no
`results/viral_abundance` of its own: its consumers are bound to the source run's default-policy
matrices (`config/reuse.yaml`). The post-run tools looked only at the run's own folder and settings, so
on such a run `audit` said viral_abundance did not run, `compare` refused it (SEN003),
`scripts/acceptance.py` could not name a matrix, `export` copied no abundance table and the methods
draft had no viral_abundance paragraph, calling the bound matrices "the supplied abundance table".
Each now finds the source run's set through the run's reuse record (`control.config.abundance_producer`),
the default policy that the source run recorded, which is the set the consumers were bound to.

The fixture is a real extension: a finished source run (CoverM primary, the default policy, plus the
breadth_filtered set every run computes) and `extend_run` over it, then an attempt of the new run.
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
sys.path.insert(0, str(ROOT / "scripts"))
import acceptance  # noqa: E402
from control.audit import audit, run_context  # noqa: E402
from control.config import load_context  # noqa: E402
from control.export import write_export  # noqa: E402
from control.identity import begin_attempt, finish_attempt, identify_path  # noqa: E402
from control.methods import write_methods  # noqa: E402
from control.products import record_products  # noqa: E402
from control.release import create_release  # noqa: E402
from control.reuse_extend import extend_run  # noqa: E402
from control.sensitivity import compare_runs  # noqa: E402
from control.status import code_digest  # noqa: E402
from lib.states import write_status  # noqa: E402

SAMPLES = ("S1", "S2")
CATALOG = {"v1": "ACGTACGTAAAA", "v2": "GGGGCCCCTTTT", "v3": "ATATATATCCCC"}
TPM = "vOTU\tS1\tS2\nv1\t600000\t400000\nv2\t300000\t500000\nv3\t100000\t100000\n"
MATRICES = {
    "votu_counts_breadth_filtered.tsv": "vOTU\tS1\tS2\nv1\t60\t40\nv2\t30\t50\nv3\t10\t10\n",
    "votu_tpm.tsv": TPM,
    "votu_rpkm.tsv": "vOTU\tS1\tS2\nv1\t5.0\t6.0\nv2\t2.0\t3.0\nv3\t1.0\t1.0\n",
    "votu_mean_depth.tsv": "vOTU\tS1\tS2\nv1\t2.0\t3.0\nv2\t1.0\t1.0\nv3\t0.5\t0.5\n",
    "sample_mapping_summary.tsv": (
        "sample_id\traw_mapped_reads_to_catalog\tretained_votu\tbreadth_retained_votu\n"
        "S1\t100\t3\t3\nS2\t100\t3\t3\n"
    ),
}
QC_READS = {"S1": 1000, "S2": 400}
ENVIRONMENTS = {
    "viral_abundance": {
        "conda": [
            {"name": "bwa", "version": "0.7.18"},
            {"name": "samtools", "version": "1.21"},
            {"name": "coverm", "version": "0.7.0"},
        ],
        "python_distributions": [],
    }
}
SOURCE_MODULES = {"viral_abundance": {"enabled": True}, "viral_diversity": {"enabled": True}}


@pytest.fixture(scope="module")
def release(tmp_path_factory):
    return create_release(ROOT, tmp_path_factory.mktemp("releases"))


def write_config(project: Path, name: str, run: str, modules: dict) -> Path:
    config = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": ".."},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "run": {"directory": run},
        "databases": "../databases.yaml",
        "inputs": {"viral_catalog": "catalog.fna"},
        "modules": modules,
    }
    path = project / "configs" / name
    path.parent.mkdir(exist_ok=True)
    path.write_text(yaml.safe_dump(config))
    return path


def identity_of(ctx, release: Path, environments=None) -> dict:
    samples = {
        name: {
            key: {"content_identity": identify_path(row[key])["content_identity"]}
            for key in ("read1", "read2")
        }
        for name, row in ctx.sample_rows.items()
    }
    return {
        # The code identity of the frozen release the attempt records, as for a real run: export checks
        # the release it reads module declarations from against it.
        "code": code_digest(json.loads((release / "release.json").read_text())["files"]),
        "assay": "metagenome",
        "project_id": "fixture",
        "modules": {name: entry for name, entry in ctx.config["modules"].items() if entry.get("enabled")},
        "samples": samples,
        "input_roles": {
            "viral_catalog": {"content_identity": identify_path(ctx.catalog())["content_identity"]}
        },
        "input_contents": [],
        "source_assets": [],
        "databases": {},
        "imports": [],
        "environments": environments or {},
    }


def diversity_outputs(run: Path, abundance: Path) -> list[Path]:
    folder = run / "results/viral_diversity"
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "alpha.tsv").write_text("sample\tshannon\nS1\t0.9\nS2\t1.0\n")
    write_status(folder / "status.json", "completed", abundance=str(abundance), policy="primary")
    return [folder / "alpha.tsv", folder / "status.json"]


def source_run(project: Path, release: Path) -> Path:
    """A finished run whose viral_abundance computed CoverM primary (default) and breadth_filtered."""
    project.mkdir()
    (project / "samples.tsv").write_text(
        "sample\tread1\tread2\n" + "".join(f"{s}\t{s}_1.fq\t{s}_2.fq\n" for s in SAMPLES)
    )
    for sample in SAMPLES:
        for mate in (1, 2):
            (project / f"{sample}_{mate}.fq").write_text(f"@{sample}\nACGT\n+\nIIII\n")
    (project / "catalog.fna").write_text("".join(f">{k}\n{v}\n" for k, v in CATALOG.items()))
    (project / "databases.yaml").write_text("{}\n")
    ctx = load_context(write_config(project, "old.yaml", "runs/old", SOURCE_MODULES), ROOT)
    run = ctx.run
    attempt = begin_attempt(run, identity_of(ctx, release, ENVIRONMENTS), ctx.config, release)
    outputs = []
    folders = {"coverm_primary": "primary", "breadth_filtered": "breadth_filtered", "": None}
    for folder, policy in folders.items():
        for name, text in MATRICES.items():
            path = run / "results/viral_abundance" / folder / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text)
            outputs.append(path)
        status = run / "results/viral_abundance" / folder / "status.json"
        if policy == "breadth_filtered":
            write_status(status, "completed", policy=policy, counted_records="primary", reference_sequences=3)
        elif policy:
            write_status(status, "completed", policy=policy, reference_sequences=3)
        else:
            write_status(
                status, "completed", policy="primary", default_policy="primary", reference_sequences=3
            )
        outputs.append(status)
    for sample, reads in QC_READS.items():
        path = run / f"results/qc/{sample}/fastp.json"
        path.parent.mkdir(parents=True)
        path.write_text(json.dumps({"summary": {"after_filtering": {"total_reads": reads}}}))
    outputs += diversity_outputs(run, run / "results/viral_abundance/coverm_primary/votu_tpm.tsv")
    record_products(ctx, outputs)
    finish_attempt(run, attempt, "succeeded")
    return run


@pytest.fixture(scope="module")
def runs(tmp_path_factory, release):
    """(source run, extended run): the extension reused viral_abundance and ran viral_diversity again."""
    project = tmp_path_factory.mktemp("extend") / "project"
    source = source_run(project, release)
    new = write_config(project, "new.yaml", "runs/new", SOURCE_MODULES)
    out = project / "out/extended.yaml"
    extend_run(ROOT, source, new, out, Path("runs/new"), None, False)
    ctx = load_context(out, ROOT)
    assert not ctx.enabled("viral_abundance") and ctx.config["reuse"]["entries"]
    bound = ctx.module("viral_diversity")["abundance"]
    assert bound == str(source / "results/viral_abundance/coverm_primary/votu_tpm.tsv")
    attempt = begin_attempt(ctx.run, identity_of(ctx, release), ctx.config, release)
    record_products(ctx, diversity_outputs(ctx.run, Path(bound)))
    finish_attempt(ctx.run, attempt, "succeeded")
    assert not (ctx.run / "results/viral_abundance").exists()
    return source, ctx.run


def test_the_origin_of_a_reused_set_is_the_source_runs_default_policy(runs):
    from control.config import abundance_producer, run_abundance

    source, extended = runs
    effective = run_context(extended)["effective"]
    producer = abundance_producer(effective, extended)
    assert producer.reused and producer.run == source
    assert producer.parameters()["default_policy"] == "primary"
    policy, path = run_abundance(effective, extended, "tpm")
    assert (policy, path) == ("primary", source / "results/viral_abundance/coverm_primary/votu_tpm.tsv")
    assert str(path) in producer.bound()
    # A run's own set is unchanged.
    own = run_context(source)["effective"]
    assert run_abundance(own, source, "tpm") == policy_and(source, "primary", "coverm_primary/votu_tpm.tsv")


def policy_and(run: Path, policy: str, relative: str) -> tuple[str, Path]:
    return policy, run / "results/viral_abundance" / relative


def test_audit_reads_the_reused_mapping_summary_and_tpm(runs):
    source, extended = runs
    findings = {finding.id: finding for finding in audit(extended, ROOT)}
    reads = findings["read_proportion"]
    assert reads.state == "caveat", reads.summary
    assert reads.evidence["source"] == str(
        source / "results/viral_abundance/breadth_filtered/sample_mapping_summary.tsv"
    )
    assert reads.evidence["reused_from"] == str(source)
    # Denominators are the QC totals of the run that mapped the reads.
    assert reads.evidence["mapped_read_proportion_by_sample"] == {"S1": 0.1, "S2": 0.25}


def test_audit_tpm_shares_name_the_reused_matrix(runs, monkeypatch):
    import control.audit as audit_module

    source, extended = runs
    evidence: dict = {}
    audit_module.tpm_shares(extended, run_context(extended), {"v1"}, evidence, "share")
    assert evidence["share"] == {"S1": 0.6, "S2": 0.4}
    assert evidence["tpm_policy"] == "primary"
    assert evidence["tpm_reused_from"] == str(source)


def test_compare_accepts_an_extended_run_and_names_the_source(runs):
    source, extended = runs
    data = compare_runs(source, extended)
    assert data["abundance_policy"] == ["primary", "primary"]
    assert data["abundance_reused_from"] == [None, str(source)]
    assert data["votus"] == [3, 3] and data["shared_votus"] == 3
    assert data["mean_tpm_spearman_shared"] == 1.0
    assert data["retained_votu_by_sample"][1] == {"S1": 3, "S2": 3}


def test_acceptance_checks_the_reused_matrices(runs):
    source, extended = runs
    run = acceptance.Run(extended)
    assert run.abundance("tpm") == policy_and(source, "primary", "coverm_primary/votu_tpm.tsv")
    [tpm] = acceptance.check_tpm(run)
    assert tpm["state"] == acceptance.PASS, tpm
    assert str(source / "results/viral_abundance/coverm_primary/votu_tpm.tsv") in tpm["detail"]
    states = {item["module"]: item["state"] for item in acceptance.check_abundance(run)}
    assert states["viral_abundance"] == acceptance.PASS


def test_methods_describe_the_reused_abundance_and_name_its_source(runs, tmp_path):
    source, extended = runs
    write_methods(extended, tmp_path, ROOT)
    text = (tmp_path / "methods.md").read_text()
    paragraph = next(line for line in text.splitlines() if line.startswith("**viral_abundance.**"))
    assert f"the viral_abundance matrices of run `{source.name}`" in paragraph
    assert "BWA-MEM 0.7.18" in paragraph and "CoverM 0.7.0" in paragraph
    assert "Downstream analyses used the primary policy" in paragraph
    # The paragraphs name the directory only (the settings table lists bound paths as before).
    assert str(source) not in text.split("## Software")[0]
    diversity = next(line for line in text.splitlines() if line.startswith("**viral_diversity.**"))
    assert f"(primary policy), reused from run `{source.name}`" in diversity
    assert "the supplied abundance table" not in text
    assert f"### viral_abundance (recorded by run `{source.name}`, reused)" in text
    software = list(csv.DictReader((tmp_path / "software.tsv").open(), delimiter="\t"))
    assert {"BWA-MEM": "0.7.18", "CoverM": "0.7.0"}.items() <= {
        r["tool"]: r["version"] for r in software
    }.items()


def test_export_copies_the_reused_abundance_tables(runs, tmp_path):
    source, extended = runs
    out = tmp_path / "package"
    write_export(extended, out, ROOT)
    rows = {
        row["file"]: row
        for row in csv.DictReader((out / "supplementary/manifest.tsv").open(), delimiter="\t")
    }
    tpm = rows["viral_abundance__coverm_primary__votu_tpm.tsv"]
    assert tpm["source"] == f"../{source.name}/results/viral_abundance/coverm_primary/votu_tpm.tsv"
    assert (out / "supplementary/viral_abundance__coverm_primary__votu_tpm.tsv").read_text() == TPM
    assert "viral_abundance__votu_tpm.tsv" in rows
    assert "viral_abundance__breadth_filtered__sample_mapping_summary.tsv" in rows
