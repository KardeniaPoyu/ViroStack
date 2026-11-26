"""`extend --from-run` connects the KEGG summary to a reused viral_abundance (pilot gap, 2026-11-23).

The KEGG summary got its long abundance tables only from the in-run adapter on viral_abundance's
matrices. `extend` reuses viral_abundance (binds its matrices, switches the module off) and bound
nothing to the KEGG summary, so `check` of the extended configuration failed with CFG006 ("KEGG
summary requires viral abundance or explicit abundance and metadata"). The adapter now runs in the new
run on the reused TPM and counts matrices of the source run's default policy: the set result_summary
reads too (one abundance set per run).
"""

from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.config import load_context  # noqa: E402
from control.identity import begin_attempt, finish_attempt, identify_path  # noqa: E402
from control.products import record_products  # noqa: E402
from control.release import create_release  # noqa: E402
from control.reuse_extend import extend_run  # noqa: E402
from control.reuse_table import load_table  # noqa: E402
from lib.states import write_status  # noqa: E402

needs_snakemake = pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake is not installed")
MATRICES = {
    "votu_counts_breadth_filtered.tsv": "vOTU\tS1\tS2\nv1\t10\t20\n",
    "votu_tpm.tsv": "vOTU\tS1\tS2\nv1\t1000000\t1000000\n",
    "votu_rpkm.tsv": "vOTU\tS1\tS2\nv1\t5.0\t6.0\n",
    "votu_mean_depth.tsv": "vOTU\tS1\tS2\nv1\t2.0\t3.0\n",
}
MODULES = {
    "viral_abundance": {"enabled": True},
    "result_summary": {"enabled": True},
    "functional_summary": {"enabled": True, "parameters": {"kegg": {"enabled": True}}},
}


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


def source_run(tmp_path: Path, release: Path) -> tuple[Path, Path]:
    """A project with a finished run whose viral_abundance computed CoverM primary (the default)."""
    project = tmp_path / "project"
    project.mkdir()
    (project / "samples.tsv").write_text("sample\tread1\tread2\nS1\tr1.fq\tr2.fq\nS2\ts1.fq\ts2.fq\n")
    for name in ("r1.fq", "r2.fq", "s1.fq", "s2.fq"):
        (project / name).write_text(f"@{name}\nACGT\n+\nIIII\n")
    (project / "catalog.fna").write_text(">v1\nACGTACGT\n")
    (project / "db").mkdir()
    for layer in ("pathway", "module", "brite"):
        (project / "db" / f"{layer}_list.tsv").write_text("fixture\n")
        (project / "db" / f"ko_to_{layer}.tsv").write_text("fixture\n")
    (project / "databases.yaml").write_text(
        yaml.safe_dump({"kegg_mapping": {"path": "db", "version": "fixture-not-a-real-db"}})
    )
    old = write_config(project, "old.yaml", "runs/old", MODULES)
    ctx = load_context(old, ROOT)
    run = project / "runs/old"
    samples = {
        name: {
            key: {"content_identity": identify_path(row[key])["content_identity"]}
            for key in ("read1", "read2")
        }
        for name, row in ctx.sample_rows.items()
    }
    identity = {
        "code": "fixture",
        "assay": "metagenome",
        "project_id": "fixture",
        "modules": {"viral_abundance": ctx.config["modules"]["viral_abundance"]},
        "samples": samples,
        "input_roles": {
            "viral_catalog": {"content_identity": identify_path(ctx.catalog())["content_identity"]}
        },
        "input_contents": [],
        "source_assets": [],
        "databases": {},
        "imports": [],
    }
    attempt = begin_attempt(run, identity, ctx.config, release)
    outputs = []
    for folder, policy in (("coverm_primary", "primary"), ("breadth_filtered", "breadth_filtered")):
        for name, text in MATRICES.items():
            path = run / "results/viral_abundance" / folder / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text)
            outputs.append(path)
        status = run / "results/viral_abundance" / folder / "status.json"
        write_status(status, "completed", policy=policy, reference_sequences=1)
        outputs.append(status)
    status = run / "results/viral_abundance/status.json"
    write_status(status, "completed", policy="primary", default_policy="primary", reference_sequences=1)
    outputs.append(status)
    record_products(ctx, outputs)
    finish_attempt(run, attempt, "succeeded")
    return project, run


def extended(tmp_path: Path, release: Path, modules: dict = MODULES) -> tuple[Path, Path, Path]:
    project, run = source_run(tmp_path, release)
    new = write_config(project, "new.yaml", "runs/new", modules)
    out = project / "out/extended.yaml"
    extend_run(ROOT, run, new, out, Path("runs/new"), None, False)
    return project, run, out


def test_extend_binds_the_reused_tpm_and_counts_to_the_kegg_summary(tmp_path, release):
    _, run, out = extended(tmp_path, release)
    ctx = load_context(out, ROOT)
    assert not ctx.enabled("viral_abundance")
    folder = run / "results/viral_abundance/coverm_primary"
    kegg = ctx.module("functional_summary")["kegg"]
    assert kegg["tpm"] == str(folder / "votu_tpm.tsv")
    assert kegg["counts"] == str(folder / "votu_counts_breadth_filtered.tsv")
    # One abundance set per run: the same matrices result_summary reads.
    imports = ctx.module("result_summary")["imports"]
    assert (imports["tpm"], imports["counts"]) == (kegg["tpm"], kegg["counts"])


def run_cli(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(ROOT / "scripts/pipeline.py"), *args], capture_output=True, text=True
    )


@needs_snakemake
def test_extended_configuration_passes_check_and_plans_the_adapter_on_the_reused_tables(tmp_path, release):
    project, run, out = extended(tmp_path, release)
    result = run_cli("check", "--config", str(out))
    assert result.returncode == 0, result.stdout + result.stderr
    assert "CFG006" not in result.stdout + result.stderr
    result = run_cli("plan", "--config", str(out))
    assert result.returncode == 0, result.stdout + result.stderr
    adapter = result.stdout.split("rule evidence_kegg_abundance_adapter:")[1].split("\n\n")[0]
    folder = run / "results/viral_abundance/coverm_primary"
    assert str(folder / "votu_tpm.tsv") in adapter
    assert str(folder / "votu_counts_breadth_filtered.tsv") in adapter
    # The long tables are the new run's own work products; nothing of viral_abundance runs again.
    assert str(project / "runs/new/work/functional_summary/kegg/abundance_long.tsv") in adapter
    assert "rule evidence_kegg:" in result.stdout
    for forbidden in ("viral_coverm_profiles", "summarize_viral_abundance", "map_viral_reads"):
        assert f"rule {forbidden}:" not in result.stdout


@pytest.mark.parametrize("enabled", [(True, False), (False, True)])
def test_mge_and_kegg_parts_of_functional_summary_are_each_bound_completely(tmp_path, monkeypatch, enabled):
    """The TPM matrix alone completes the MGE part; the KEGG part needs TPM and counts of the set."""
    import control.reuse as reuse

    mge, kegg = enabled
    params = {"mge": {"enabled": mge}, "kegg": {"enabled": kegg}}
    modules = {
        "viral_abundance": {"enabled": True},
        "functional_summary": {"enabled": True, "parameters": params},
    }
    project = tmp_path / "p"
    project.mkdir()
    (project / "samples.tsv").write_text("sample\tread1\tread2\nS1\tr1.fq\tr2.fq\n")
    for name in ("r1.fq", "r2.fq"):
        (project / name).write_text("@r\nACGT\n+\nIIII\n")
    (project / "catalog.fna").write_text(">v1\nACGT\n")
    (project / "databases.yaml").write_text("{}\n")
    ctx = load_context(write_config(project, "c.yaml", "runs/a", modules), ROOT)
    effective = {
        "modules": {"viral_abundance": {"enabled": True, "parameters": ctx.module("viral_abundance")}}
    }
    origin = SimpleNamespace(run=tmp_path / "source", samples=(), effective=effective)
    monkeypatch.setattr(reuse, "verify_product", lambda _origin, relative: (relative, None))
    entry = load_table(ROOT)["viral_abundance"]
    decision = reuse.Decision("viral_abundance")
    for product in entry.products:
        reuse.plan_product(ctx, origin, product, decision)
    reuse.drop_incomplete_groups(entry, decision)
    assert decision.reasons == []
    targets = {assignment.bind.target() for assignment in decision.assignments}
    kegg_targets = {"modules.functional_summary.kegg.tpm", "modules.functional_summary.kegg.counts"}
    assert ("modules.functional_summary.mge.abundance" in targets) is mge
    assert (kegg_targets <= targets) is kegg and (bool(kegg_targets & targets)) is kegg


def test_a_partial_kegg_set_is_refused(tmp_path, monkeypatch):
    """A KEGG consumer that already names another counts matrix is not given the reused TPM alone."""
    import control.reuse as reuse

    params = {"kegg": {"enabled": True, "counts": "elsewhere.tsv"}}
    modules = {
        "viral_abundance": {"enabled": True},
        "functional_summary": {"enabled": True, "parameters": params},
    }
    project = tmp_path / "p"
    project.mkdir()
    (project / "samples.tsv").write_text("sample\tread1\tread2\nS1\tr1.fq\tr2.fq\n")
    for name in ("r1.fq", "r2.fq"):
        (project / name).write_text("@r\nACGT\n+\nIIII\n")
    (project / "catalog.fna").write_text(">v1\nACGT\n")
    (project / "databases.yaml").write_text("{}\n")
    ctx = load_context(write_config(project, "c.yaml", "runs/a", modules), ROOT)
    effective = {
        "modules": {"viral_abundance": {"enabled": True, "parameters": ctx.module("viral_abundance")}}
    }
    origin = SimpleNamespace(run=tmp_path / "source", samples=(), effective=effective)
    monkeypatch.setattr(reuse, "verify_product", lambda _origin, relative: (relative, None))
    entry = load_table(ROOT)["viral_abundance"]
    decision = reuse.Decision("viral_abundance")
    for product in entry.products:
        reuse.plan_product(ctx, origin, product, decision)
    reuse.drop_incomplete_groups(entry, decision)
    text = " ".join(reason for _, reason in decision.reasons)
    assert "kegg.counts already names" in text
    assert "primary_matrices needs primary_counts for functional_summary (kegg.enabled = True)" in text


@needs_snakemake
@pytest.mark.parametrize(
    "kegg,message",
    [
        ({"tpm": "a/votu_tpm.tsv"}, "kegg.tpm and kegg.counts must be supplied together"),
        (
            {
                "tpm": "a/votu_tpm.tsv",
                "counts": "a/votu_counts_breadth_filtered.tsv",
                "abundance": "l.tsv",
                "metadata": "m.tsv",
            },
            "not both",
        ),
    ],
)
def test_check_refuses_an_incomplete_or_doubled_kegg_abundance_source(tmp_path, release, kegg, message):
    project, _run = source_run(tmp_path, release)
    for name in ("l.tsv", "m.tsv"):
        (project / name).write_text("x\n")
    (project / "a").mkdir()
    for name, text in MATRICES.items():
        (project / "a" / name).write_text(text)
    modules = {
        "result_summary": {"enabled": True},
        "functional_summary": {"enabled": True, "parameters": {"kegg": {"enabled": True, **kegg}}},
    }
    result = run_cli("check", "--config", str(write_config(project, "bad.yaml", "runs/bad", modules)))
    assert result.returncode != 0
    assert "CFG006" in result.stdout + result.stderr and message in result.stdout + result.stderr


@needs_snakemake
def test_check_refuses_kegg_matrices_of_another_set_than_result_summary(tmp_path, release):
    project, run = source_run(tmp_path, release)
    folder = run / "results/viral_abundance"
    imports = {
        metric: str(folder / "coverm_primary" / name)
        for metric, name in (
            ("counts", "votu_counts_breadth_filtered.tsv"),
            ("tpm", "votu_tpm.tsv"),
            ("rpkm", "votu_rpkm.tsv"),
            ("mean_depth", "votu_mean_depth.tsv"),
        )
    }
    kegg = {
        "enabled": True,
        "tpm": str(folder / "breadth_filtered/votu_tpm.tsv"),
        "counts": str(folder / "breadth_filtered/votu_counts_breadth_filtered.tsv"),
    }
    modules = {
        "result_summary": {"enabled": True, "parameters": {"imports": imports}},
        "functional_summary": {"enabled": True, "parameters": {"kegg": kegg}},
    }
    result = run_cli("check", "--config", str(write_config(project, "mix.yaml", "runs/mix", modules)))
    assert result.returncode != 0
    assert "one run reads one abundance set" in result.stdout + result.stderr
