"""The default abundance policy is CoverM primary, and every consumer reads it (audit V04/V05, B3-D3).

The paper's production Stage 2 used BWA + CoverM primary (identity 90 %, aligned 75 %, breadth 75 %);
the module default was breadth_filtered. With the default configuration the CoverM primary matrices
must be computed and be what result_summary, amg_evidence, functional_summary and viral_diversity
read; `check` refuses a default policy the configuration does not compute.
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
from control.config import ConfigError, load_context  # noqa: E402
from control.methods import paragraph  # noqa: E402

PRIMARY = "results/viral_abundance/coverm_primary"
needs_snakemake = pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake is not installed")


def project(tmp_path: Path, modules: dict) -> Path:
    (tmp_path / "samples.tsv").write_text("sample\tread1\tread2\nS1\tr1.fq\tr2.fq\nS2\ts1.fq\ts2.fq\n")
    for name in ("r1.fq", "r2.fq", "s1.fq", "s2.fq"):
        (tmp_path / name).write_text("@read\nACGT\n+\nIIII\n")
    (tmp_path / "catalog.fna").write_text(">v1\nACGTACGT\n")
    (tmp_path / "db").mkdir(exist_ok=True)
    for name in ("pathway", "module", "brite"):  # KEGG mapping tables the KEGG summary names
        (tmp_path / "db" / f"{name}_list.tsv").write_text("fixture\n")
        (tmp_path / "db" / f"ko_to_{name}.tsv").write_text("fixture\n")
    (tmp_path / "databases.yaml").write_text(
        yaml.safe_dump({"kegg_mapping": {"path": "db", "version": "fixture-not-a-real-db"}})
    )
    config = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "run": {"directory": "runs/a"},
        "databases": "databases.yaml",
        "inputs": {"viral_catalog": "catalog.fna"},
        "modules": modules,
    }
    path = tmp_path / "config.yaml"
    path.write_text(yaml.safe_dump(config))
    return path


def test_template_default_is_coverm_primary_with_the_production_thresholds():
    template = yaml.safe_load((ROOT / "modules/viral_abundance/config.yaml").read_text())
    assert template["default_policy"] == "primary"
    assert template["default_policy"] in template["coverm_policies"]
    assert template["primary"] == {
        "identity_percent": 90,
        "aligned_percent": 75,
        "mapq": 0,
        "breadth_fraction": 0.75,
    }
    assert yaml.safe_load((ROOT / "modules/viral_diversity/config.yaml").read_text())["policy"] == "default"


def test_resolver_gives_consumers_the_coverm_primary_matrices(tmp_path):
    ctx = load_context(project(tmp_path, {"viral_abundance": {"enabled": True}}), ROOT)
    assert ctx.viral_abundance_policies() == ["breadth_filtered", "primary"]
    assert ctx.viral_abundance_default() == "primary"
    for metric, name in (
        ("counts", "votu_counts_breadth_filtered.tsv"),
        ("tpm", "votu_tpm.tsv"),
        ("rpkm", "votu_rpkm.tsv"),
        ("mean_depth", "votu_mean_depth.tsv"),
    ):
        assert ctx.viral_abundance(metric).endswith(f"{PRIMARY}/{name}")
    # breadth_filtered stays computed, in its own folder (B4-D5).
    assert ctx.viral_abundance("tpm", "breadth_filtered").endswith(
        "results/viral_abundance/breadth_filtered/votu_tpm.tsv"
    )


def test_resolver_refuses_a_default_policy_that_is_not_computed(tmp_path):
    ctx = load_context(
        project(tmp_path, {"viral_abundance": {"enabled": True, "parameters": {"coverm_policies": []}}}), ROOT
    )
    with pytest.raises(ConfigError, match="default_policy 'primary' is not computed") as caught:
        ctx.viral_abundance("tpm")
    assert caught.value.code == "CFG015"


@needs_snakemake
def test_check_refuses_a_default_policy_that_is_not_computed(tmp_path):
    config = project(tmp_path, {"viral_abundance": {"enabled": True, "parameters": {"coverm_policies": []}}})
    result = subprocess.run(
        [sys.executable, str(ROOT / "scripts/pipeline.py"), "check", "--config", str(config)],
        capture_output=True,
        text=True,
    )
    assert result.returncode != 0
    assert "default_policy 'primary' is not computed" in result.stdout + result.stderr
    # Naming breadth_filtered as the default (always computed) is accepted.
    (tmp_path / "ok").mkdir()
    params = {"coverm_policies": [], "default_policy": "breadth_filtered"}
    config = project(tmp_path / "ok", {"viral_abundance": {"enabled": True, "parameters": params}})
    result = subprocess.run(
        [sys.executable, str(ROOT / "scripts/pipeline.py"), "check", "--config", str(config)],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr


def dry_run(tmp_path: Path, modules: dict) -> str:
    config = project(tmp_path, modules)
    result = subprocess.run(
        [
            shutil.which("snakemake"),
            "-s",
            str(ROOT / "workflow/Snakefile"),
            "--configfile",
            str(config),
            "--directory",
            str(tmp_path / "runs/a"),
            "--runtime-source-cache-path",
            str(tmp_path / "cache"),
            "--cores",
            "1",
            "--dry-run",
            "--printshellcmds",
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    return result.stdout


def block(stdout: str, rule: str) -> str:
    return stdout.split(f"rule {rule}:")[1].split("\n\n")[0]


@needs_snakemake
def test_default_plan_computes_coverm_primary_and_every_consumer_reads_it(tmp_path):
    modules = {
        "viral_abundance": {"enabled": True},
        "result_summary": {"enabled": True},
        "viral_diversity": {"enabled": True},
        "functional_summary": {"enabled": True, "parameters": {"kegg": {"enabled": True}}},
    }
    stdout = dry_run(tmp_path, modules)
    for rule in ("viral_coverm_profiles", "summarize_viral_coverm", "summarize_viral_abundance"):
        assert f"rule {rule}:" in stdout
    assert "coverm_strict" not in stdout and "mapping_policy_sensitivity" not in stdout
    summary = block(stdout, "publish_typed_summary")
    for name in ("votu_counts_breadth_filtered", "votu_tpm", "votu_rpkm", "votu_mean_depth"):
        assert f"{PRIMARY}/{name}.tsv" in summary
        assert f"results/viral_abundance/{name}.tsv" not in summary
    diversity = block(stdout, "viral_diversity")
    assert f"{PRIMARY}/votu_tpm.tsv" in diversity and "--policy primary" in diversity
    kegg = block(stdout, "evidence_kegg_abundance_adapter")
    assert f"{PRIMARY}/votu_tpm.tsv" in kegg and f"{PRIMARY}/votu_counts_breadth_filtered.tsv" in kegg


@needs_snakemake
def test_consumers_follow_a_changed_default_and_diversity_can_name_another_policy(tmp_path):
    params = {"default_policy": "breadth_filtered", "coverm_policies": ["primary"]}
    modules = {
        "viral_abundance": {"enabled": True, "parameters": params},
        "result_summary": {"enabled": True},
        "viral_diversity": {"enabled": True, "parameters": {"policy": "primary"}},
    }
    stdout = dry_run(tmp_path, modules)
    assert "results/viral_abundance/breadth_filtered/votu_tpm.tsv" in block(stdout, "publish_typed_summary")
    assert PRIMARY not in block(stdout, "publish_typed_summary")
    diversity = block(stdout, "viral_diversity")
    assert f"{PRIMARY}/votu_tpm.tsv" in diversity and "--policy primary" in diversity


def test_methods_name_the_default_policy_and_its_thresholds():
    template = yaml.safe_load((ROOT / "modules/viral_abundance/config.yaml").read_text())
    config = {"modules": {"viral_abundance": {"enabled": True, "parameters": template}}}
    text = paragraph("viral_abundance", template, {}, config)
    assert "CoverM" in text and "primary policy" in text
    assert (
        "at least 90% identity over at least 75% of the read" in text and "at least 75% of its length" in text
    )
    assert "secondary and supplementary alignments were not used" in text
    assert "Downstream analyses used the primary policy" in text
    diversity = yaml.safe_load((ROOT / "modules/viral_diversity/config.yaml").read_text())
    config["modules"]["viral_diversity"] = {"enabled": True, "parameters": diversity}
    assert "viral_abundance (primary policy)" in paragraph("viral_diversity", diversity, {}, config)


@pytest.mark.parametrize(
    "default,coverm,folder",
    [
        ("primary", ["primary"], "results/viral_abundance/coverm_primary"),
        ("breadth_filtered", [], "results/viral_abundance/breadth_filtered"),
        ("strict", ["primary", "strict"], "results/viral_abundance/coverm_strict"),
    ],
)
def test_extend_binds_the_source_runs_default_policy_matrices(tmp_path, monkeypatch, default, coverm, folder):
    """`extend --from-run` gives the consumers the matrices they read in the source run."""
    import control.reuse as reuse
    from control.reuse_table import load_table

    params = {"default_policy": default, "coverm_policies": coverm}
    modules = {
        "viral_abundance": {"enabled": True, "parameters": params},
        "result_summary": {"enabled": True},
        "amg_evidence": {"enabled": True},
        "functional_summary": {
            "enabled": True,
            "parameters": {"mge": {"enabled": True}, "kegg": {"enabled": True}},
        },
        "viral_diversity": {"enabled": True},
    }
    ctx = load_context(project(tmp_path, modules), ROOT)
    settings = ctx.module("viral_abundance")
    effective = {"modules": {"viral_abundance": {"enabled": True, "parameters": settings}}}
    origin = SimpleNamespace(run=tmp_path / "source", samples=(), effective=effective)
    monkeypatch.setattr(reuse, "verify_product", lambda _origin, relative: (relative, None))
    entry = load_table(ROOT)["viral_abundance"]
    decision = reuse.Decision("viral_abundance")
    for product in entry.products:
        reuse.plan_product(ctx, origin, product, decision)
    reuse.drop_incomplete_groups(entry, decision)
    assert decision.reasons == []
    bound = {}
    for assignment in decision.assignments:
        bound.setdefault(assignment.bind.target(), set()).add(assignment.value)
    expected = {
        f"modules.result_summary.imports.{metric}": {str(origin.run / folder / name)}
        for metric, name in (
            ("counts", "votu_counts_breadth_filtered.tsv"),
            ("tpm", "votu_tpm.tsv"),
            ("rpkm", "votu_rpkm.tsv"),
            ("mean_depth", "votu_mean_depth.tsv"),
        )
    }
    tpm = {str(origin.run / folder / "votu_tpm.tsv")}
    expected |= {
        "modules.amg_evidence.abundance": tpm,
        "modules.functional_summary.mge.abundance": tpm,
        "modules.viral_diversity.abundance": tpm,
        # The KEGG adapter converts TPM and counts of the same set in the new run.
        "modules.functional_summary.kegg.tpm": tpm,
        "modules.functional_summary.kegg.counts": {
            str(origin.run / folder / "votu_counts_breadth_filtered.tsv")
        },
    }
    assert bound == expected
