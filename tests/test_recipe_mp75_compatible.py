"""The mp75-compatible recipe keeps the mp75 workflow's frozen settings (docs/usage/mp75-compatible.md).

MP75 records, for every mp75 setting that ViroStack expresses with a parameter, the mp75 source, the
mp75 value, the ViroStack parameter and the value that reproduces it. The sources are read-only files
of the mp75 repository, checked on 2026-11-18:

* ``parameters.*``, ``functional_panel.*``: workflow/config/microplastic_75_config_frozen_20260908.yaml
* ``mag.*``: its MAG overlay workflow/config/microplastic_75_mag_p0.yaml
* ``vibrant_shared.*``: its VIBRANT overlay workflow/config/microplastic_75_vibrant_shared.yaml
* ``rule ...``: a value written in an mp75 rule command or script (workflow/microplastic_75/rules/)

A recipe edit that moves a value away from mp75 fails here, and so does one that drops a value and leaves
it to the module default (a later default change would then move it silently).
"""

import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
PIPELINE = ROOT / "scripts/pipeline.py"
RECIPE = "mp75-compatible"
DOC = ROOT / "docs/usage/mp75-compatible.md"
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.config import load_context  # noqa: E402

K_LIST = "27,37,47,57,67,77,87,97,107,117,127,137"

# (mp75 source, mp75 value, ViroStack path, ViroStack value). A path ending in `.enabled` is the module
# switch; any other path is a module parameter (nested keys joined by dots).
MP75 = [
    ("parameters.qc.min_length_bp", 50, "qc.min_length_bp", 50),
    ("parameters.qc.qualified_quality_phred", 20, "qc.qualified_quality_phred", 20),
    ("parameters.qc.n_base_limit", 0, "qc.n_base_limit", 0),
    ("parameters.host_decontamination.enabled", False, "host_filter.enabled", False),
    ("parameters.assembly.min_count", 2, "assembly.min_count", 2),
    ("parameters.assembly.k_list", K_LIST, "assembly.k_list", K_LIST),
    ("parameters.assembly.min_contig_length_bp", 1000, "assembly.min_contig_length_bp", 1000),
    # The same key is the catalog's length floor (04_catalog.smk passes it to the CheckV filter).
    ("parameters.assembly.min_contig_length_bp", 1000, "viral_quality.community_min_length", 1000),
    ("parameters.viral_detection.vibrant", True, "viral_detection.tools.vibrant", True),
    ("parameters.viral_detection.virsorter2", True, "viral_detection.tools.virsorter2", True),
    ("parameters.viral_detection.deepvirfinder", True, "viral_detection.tools.deepvirfinder", True),
    (
        "parameters.viral_detection.virsorter2_min_length_bp",
        1500,
        "viral_detection.virsorter2_min_length_bp",
        1500,
    ),
    (
        "parameters.viral_detection.deepvirfinder_min_length_bp",
        2000,
        "viral_detection.deepvirfinder_min_length_bp",
        2000,
    ),
    ("parameters.viral_detection.deepvirfinder_score", 0.7, "viral_detection.deepvirfinder_score", 0.7),
    ("parameters.viral_detection.deepvirfinder_pvalue", 0.05, "viral_detection.deepvirfinder_pvalue", 0.05),
    ("rule microplastic_deepvirfinder --batch-size", 200, "viral_detection.deepvirfinder_batch_size", 200),
    ("vibrant_shared.version", "1.2.1", "viral_detection.vibrant_version", "1.2.1"),
    ("parameters.checkv.enabled", True, "viral_quality.enabled", True),
    # exclude_contaminated false: no contamination limit, i.e. the 100 % ceiling.
    ("parameters.checkv.exclude_contaminated", False, "viral_quality.community_max_contamination", 100),
    (
        "rule microplastic_checkv_filter_candidates (no viral-gene filter)",
        0,
        "viral_quality.min_viral_genes",
        0,
    ),
    ("parameters.votu.ani_percent", 95, "viral_catalog.ani_percent", 95),
    (
        "parameters.votu.shorter_sequence_coverage_percent",
        85,
        "viral_catalog.shorter_sequence_coverage_percent",
        85,
    ),
    ("parameters.votu.blast_query_shards", 16, "viral_catalog.query_shards", 16),
    ("rule microplastic_catalog_checkv", True, "catalog_quality.enabled", True),
    ("parameters.mapping.method", "bwa", "viral_abundance.protocol", "bwa_samtools_breadth_filtered"),
    (
        "parameters.mapping.min_reference_coverage_percent",
        90,
        "viral_abundance.breadth_filtered.min_reference_coverage_percent",
        90,
    ),
    (
        "rule microplastic_report_tables (votu_tpm.tsv)",
        "breadth-filtered TPM",
        "viral_diversity.policy",
        "breadth_filtered",
    ),
    ("parameters.annotation.genomad", True, "viral_annotation.tools.genomad", True),
    ("parameters.annotation.phabox2", True, "viral_annotation.tools.phabox", True),
    ("parameters.annotation.imgvr", True, "viral_annotation.tools.imgvr", True),
    ("parameters.annotation.dramv", True, "viral_annotation.tools.dramv", True),
    ("parameters.annotation.eggnog", True, "viral_annotation.tools.eggnog", True),
    ("rule microplastic_phabox2 --len", 1500, "viral_annotation.phabox_min_length_bp", 1500),
    (
        "rule microplastic_imgvr -db",
        "IMGVR_all_nucleotides",
        "viral_annotation.imgvr_index_prefix",
        "IMGVR_all_nucleotides",
    ),
    ("rule microplastic_imgvr -max_target_seqs", 10, "viral_annotation.imgvr_max_targets", 10),
    ("rule microplastic_imgvr -evalue", 1e-5, "viral_annotation.imgvr_evalue", 1e-5),
    ("rule microplastic_dramv_vs2_context", True, "viral_annotation.dramv_context", True),
    ("rule microplastic_dramv_* --min_contig_size", 1000, "viral_annotation.dramv_min_length_bp", 1000),
    (
        "rule microplastic_dramv_vs2_context --min-length",
        1500,
        "viral_annotation.context_min_length_bp",
        1500,
    ),
    ("parameters.annotation.iphop", True, "host_prediction.enabled", True),
    ("parameters.annotation.iphop", True, "host_prediction.mode", "default"),
    ("rule microplastic_iphop_tool_evidence_shard", True, "host_prediction.tool_evidence", True),
    ("parameters.annotation.crispr", False, "crispr.enabled", False),
    ("rule microplastic_gene_sharing (Stage 3 v22: vConTACT3, DB v232)", True, "gene_sharing.enabled", True),
    (
        "rule microplastic_gene_sharing (Stage 3 v22: vConTACT3, DB v232)",
        "v232",
        "gene_sharing.reference_parquet",
        "v232/RefSeq.232.g2g.parquet",
    ),
    ("rule microplastic_amg_evidence --max-contamination", 5.0, "amg_evidence.max_contamination", 5.0),
    (
        "rule microplastic_master_tables (IMG/VR identity)",
        95,
        "result_summary.extensions.imgvr_identity_percent",
        95.0,
    ),
    (
        "rule microplastic_master_tables (IMG/VR coverage)",
        0.85,
        "result_summary.extensions.imgvr_query_coverage_percent",
        85.0,
    ),
    ("functional_panel.evalue", 1e-5, "functional_annotation.evalue", 1e-5),
    ("functional_panel.min_id", 30, "functional_annotation.min_identity", 30.0),
    ("functional_panel.query_cover", 50, "functional_annotation.query_coverage", 50.0),
    ("functional_panel.subject_cover", 50, "functional_annotation.subject_coverage", 50.0),
    ("rule mag_reference (exact union)", "exact union", "mag_binning.method", "exact_union"),
    ("rule mag_reference / mag_dastool (identifiers)", "MP75", "mag_binning.id_prefix", "MP75"),
    ("mag.min_contig_bp", 2500, "mag_binning.min_contig_bp", 2500),
    (
        "rule mag_dastool -l",
        "metabat2,concoct,maxbin2",
        "mag_binning.binners",
        ["metabat2", "concoct", "maxbin2"],
    ),
    ("rule mag_refinem", True, "mag_binning.refinem_audit", True),
    ("mag.completeness", 50, "mag_quality.completeness", 50),
    ("mag.contamination", 10, "mag_quality.contamination", 10),
    ("mag.hq_completeness", 90, "mag_quality.hq_completeness", 90),
    ("mag.hq_contamination", 5, "mag_quality.hq_contamination", 5),
    ("mag.primary_ani", 0.90, "mag_catalog.primary_ani", 0.90),
    ("mag.secondary_ani", 0.95, "mag_catalog.secondary_ani", 0.95),
    ("mag.aligned_fraction", 0.30, "mag_catalog.aligned_fraction", 0.30),
    ("rule mag_taxonomy", True, "mag_catalog.taxonomy", True),
    ("mag.gtdb_release", "r232", "mag_catalog.gtdb_release", "r232"),
    (
        "rule mag_abundance --methods",
        "relative_abundance mean covered_fraction",
        "mag_abundance.methods",
        ["relative_abundance", "mean", "covered_fraction"],
    ),
    ("rule mag_eggnog", True, "mag_annotation.tools.eggnog", True),
    ("rule mag_kofam", True, "mag_annotation.tools.kofam", True),
    ("mag.host_tree_database", "", "host_prediction.build_trees", False),
]

# Rows whose ViroStack value is left to the module on purpose instead of being written in the recipe.
# dRep's -comp/-con: null means "mag_quality's thresholds", which is how mp75 linked them.
LINKED = [("mag.completeness / mag.contamination (dRep -comp/-con)", "mag_catalog.dereplication")]


def init_project(project: Path) -> subprocess.CompletedProcess:
    command = [sys.executable, str(PIPELINE), "init", "--project", str(project), "--recipe", RECIPE]
    return subprocess.run(command, capture_output=True, text=True)


def fill_project(project: Path) -> Path:
    """A two-sample mock samples table, tiny read files and fixture database entries."""
    for name in ("r1.fq", "r2.fq"):
        (project / name).write_text("@read\nACGT\n+\nIIII\n")
    (project / "samples.tsv").write_text(
        "sample\tread1\tread2\tcontigs\tviral_candidates\nS1\tr1.fq\tr2.fq\t\t\nS2\tr1.fq\tr2.fq\t\t\n"
    )
    (project / "db/v232").mkdir(parents=True)
    (project / "db/v232/RefSeq.232.g2g.parquet").write_text("fixture")
    # DeepVirFinder's upstream dvf.py is not bundled; the run reads it next to the models directory.
    (project / "dvf.py").write_text("# structural fixture only\n")
    config_dir = project / "configs" / RECIPE
    databases = yaml.safe_load((config_dir / "databases.yaml").read_text())
    (config_dir / "databases.yaml").write_text(
        yaml.safe_dump(
            {name: {"path": "db", "version": "232" if name == "vcontact3" else "x"} for name in databases}
        )
    )
    return config_dir / "config.yaml"


@pytest.fixture(scope="module")
def project(tmp_path_factory):
    project = tmp_path_factory.mktemp("mp75") / "study"
    result = init_project(project)
    assert result.returncode == 0, result.stderr
    return project, fill_project(project)


def lookup(mapping, dotted):
    for key in dotted.split("."):
        mapping = mapping[key]
    return mapping


def effective(context, path):
    module, _, key = path.partition(".")
    if key == "enabled":
        return context.enabled(module)
    return lookup(context.module(module), key)


@pytest.mark.parametrize("source, mp75_value, path, expected", MP75, ids=[row[2] for row in MP75])
def test_effective_setting_matches_recorded_mp75_value(project, source, mp75_value, path, expected):
    context = load_context(project[1], ROOT)
    value = effective(context, path)
    assert value == expected and type(value) is type(expected), f"{path} drifted from mp75 {source}"


def test_recipe_writes_every_mp75_value_itself(project):
    # Written in the project config, so a changed module default cannot move it away from mp75.
    modules = yaml.safe_load(project[1].read_text())["modules"]
    missing = []
    for source, _, path, expected in MP75:
        module, _, key = path.partition(".")
        entry = modules.get(module, {})
        if key == "enabled":
            found = entry.get("enabled")
        else:
            try:
                found = lookup(entry.get("parameters") or {}, key)
            except KeyError:
                found = None
        if found != expected:
            missing.append(f"{path} (mp75 {source})")
    assert missing == []


def test_linked_settings_follow_the_module(project):
    context = load_context(project[1], ROOT)
    assert context.module("mag_catalog")["dereplication"] == {
        "min_completeness": None,
        "max_contamination": None,
    }


def test_only_the_documented_modules_are_off(project):
    # host_filter and crispr: off in mp75. The other three need project files or databases the recipe
    # cannot name (their comments say what); docs/usage/mp75-compatible.md lists them.
    modules = yaml.safe_load(project[1].read_text())["modules"]
    off = {name for name, entry in modules.items() if not entry["enabled"]}
    assert off == {
        "host_filter",
        "crispr",
        "functional_annotation",
        "functional_summary",
        "mag_virus_integration",
    }
    # A module the recipe does not list is not part of the configuration (and so does not run).
    assert "microbial_profiles" not in modules and "crispr_host_prediction" not in modules


def test_init_check_and_plan_pass_with_a_mock_samples_table(project):
    if not shutil.which("snakemake"):
        pytest.skip("Snakemake is not installed")
    config = str(project[1])
    check = subprocess.run(
        [sys.executable, str(PIPELINE), "check", "--config", config], capture_output=True, text=True
    )
    assert check.returncode == 0, check.stdout + check.stderr
    plan = subprocess.run(
        [sys.executable, str(PIPELINE), "plan", "--config", config], capture_output=True, text=True
    )
    assert plan.returncode == 0, plan.stdout + plan.stderr
    for rule in (
        "rule qc_reads",
        "rule assemble_reads",
        "rule viral_caller",
        "rule assess_viral_quality",
        "rule build_viral_catalog",
        "rule assess_catalog_quality",
        "rule summarize_viral_abundance",
        "rule viral_diversity",
        "rule viral_annotation_genomad",
        "rule annotation_viral_context",
        "rule host_prediction",
        "rule host_tool_evidence",
        "rule gene_sharing_run",
        "rule evidence_amg",
        "rule build_result_summary",
        "rule mag_refinem",
        "rule mag_refinem_delivery",
        "rule mag_checkm2",
        "rule mag_dereplicate",
        "rule mag_taxonomy",
        "rule mag_kofam",
        "rule report",
    ):
        assert rule in plan.stdout, rule
    for tool in ("vibrant", "virsorter2", "deepvirfinder"):
        assert f"tool={tool}" in plan.stdout
    for absent in ("host_filter_reads", "rule crispr", "rule functional_"):
        assert absent not in plan.stdout, absent


def table_rows(text):
    """Cells of every markdown table row, backticks removed."""
    rows = []
    for line in text.splitlines():
        if line.startswith("|") and not re.fullmatch(r"\|[\s:|-]+\|", line):
            rows.append([cell.strip().replace("`", "") for cell in line.strip("|").split("|")])
    return rows


def test_comparison_table_lists_every_recorded_setting_as_same():
    rows = table_rows(DOC.read_text())
    problems = []
    for source, _, path, _ in MP75 + [(s, None, p, None) for s, p in LINKED]:
        match = [r for r in rows if len(r) >= 5 and r[0] == source and path in r[2]]
        if not match:
            problems.append(f"no row for {source} -> {path}")
        elif match[0][4] != "same":
            problems.append(f"{source} -> {path} is {match[0][4]!r}, recorded as same")
    assert problems == []
