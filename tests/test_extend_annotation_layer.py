"""`extend` reuses the expensive annotation-layer products (iPHoP, CheckV on representatives, IMG/VR)."""

import json
import shutil
import subprocess

import pytest
from test_extend import CATALOG_FILES, ROOT, World, refusal, release  # noqa: F401  (sets sys.path)

from control.config import load_context  # noqa: E402
from control.identity import begin_attempt, finish_attempt  # noqa: E402
from control.products import record_products  # noqa: E402
from lib.states import write_status  # noqa: E402

IPHOP_GENUS = "results/host_prediction/prediction/native/Host_prediction_to_genus_m90.tsv"
PRODUCTS = {
    IPHOP_GENUS: "Virus\tAAI to closest RaFAH reference\tHost genus\tConfidence score\tList of methods\n",
    "results/host_prediction/prediction/native/Host_prediction_to_genome_m90.tsv": "Virus\tHost genome\n",
    "results/catalog_quality/quality_summary.tsv": "contig_id\tcheckv_quality\tcontamination\nv1\tHigh-quality\t0\n",
    "results/catalog_quality/complete_genomes.tsv": "contig_id\n",
    "results/catalog_quality/contamination.tsv": "contig_id\n",
    "results/viral_annotation/imgvr/native.tsv": "",
}
SOURCE_MODULES = {
    "viral_catalog": {"enabled": True},
    "viral_annotation": {"enabled": True, "parameters": {"tools": {"imgvr": True}}},
    "catalog_quality": {"enabled": True},
    "host_prediction": {"enabled": True},
}
STATUSES = ("viral_catalog", "catalog_quality", "viral_annotation/imgvr")


class AnnotatedWorld(World):
    """The source run also finished IMG/VR, CheckV on representatives and iPHoP."""

    def write_config(self, name, run, modules, inputs=None):
        if name == "old.yaml":
            modules = SOURCE_MODULES
        return super().write_config(name, run, modules, inputs)

    def identity(self, ctx):
        identity = super().identity(ctx)
        identity["modules"] = {name: ctx.config["modules"][name] for name in SOURCE_MODULES}
        return identity

    def build_source(self, state, catalog_state):
        ctx = load_context(self.old_config, ROOT)
        attempt = begin_attempt(self.run, self.identity(ctx), ctx.config, self.release)
        files = {f"results/viral_catalog/{name}": text for name, text in CATALOG_FILES.items()} | PRODUCTS
        outputs = []
        for relative, text in files.items():
            path = self.run / relative
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text)
            outputs.append(path)
        for module in STATUSES:
            status = self.run / "results" / module / "status.json"
            write_status(status, "completed")
            outputs.append(status)
        # iPHoP's native output is a directory product, as in the rule
        outputs.append(self.run / "results/host_prediction/prediction/native")
        record_products(ctx, outputs)
        finish_attempt(self.run, attempt, state)

    def summary_config(self, extra=None, summary=None):
        modules = (
            dict(SOURCE_MODULES) | {"result_summary": {"enabled": True, **(summary or {})}} | (extra or {})
        )
        return self.new_config(modules)


@pytest.fixture
def annotated(tmp_path, release):  # noqa: F811
    return AnnotatedWorld(tmp_path, release)


def extended(world):
    return load_context(world.project / "out/extended.yaml", ROOT)


def test_summary_only_rerun_reuses_iphop_checkv_and_imgvr(annotated):
    lines = annotated.extend(config=annotated.summary_config())
    ctx = extended(annotated)
    imports = ctx.module("result_summary")["imports"]
    assert imports["iphop"] == str(annotated.run / IPHOP_GENUS)
    assert imports["checkv"] == str(annotated.run / "results/catalog_quality/quality_summary.tsv")
    assert imports["imgvr"] == str(annotated.run / "results/viral_annotation/imgvr/native.tsv")
    # the IMG/VR metadata table is a database file, never a run product
    assert imports["imgvr_metadata"] is None
    for module in ("host_prediction", "catalog_quality", "viral_annotation", "viral_catalog"):
        assert not ctx.enabled(module), module
    assert ctx.enabled("result_summary")
    record = json.loads((annotated.project / "out/extended.reuse.json").read_text())
    products = {item["product"] for item in record["entries"]}
    assert {"iphop_genus", "quality_summary", "imgvr"} <= products
    assert any(f"host_prediction: {IPHOP_GENUS}" in line for line in lines)


def test_checkv_table_also_feeds_amg_evidence_and_marker_tree(annotated):
    extra = {"amg_evidence": {"enabled": True}, "marker_tree": {"enabled": True}}
    annotated.extend(config=annotated.summary_config(extra))
    ctx = extended(annotated)
    quality = str(annotated.run / "results/catalog_quality/quality_summary.tsv")
    assert ctx.module("amg_evidence")["quality_summary"] == quality
    assert ctx.module("marker_tree")["quality_summary"] == quality
    # the host-region coordinates of the same CheckV run go with it (audit V07)
    regions = str(annotated.run / "results/catalog_quality/contamination.tsv")
    assert ctx.module("amg_evidence")["checkv_contamination"] == regions


def test_without_a_consumer_the_annotation_layer_is_not_reused(annotated):
    annotated.extend(config=annotated.new_config(dict(SOURCE_MODULES)))
    ctx = extended(annotated)
    assert ctx.enabled("host_prediction") and ctx.enabled("catalog_quality")
    record = json.loads((annotated.project / "out/extended.reuse.json").read_text())
    assert [item["product"] for item in record["entries"]] == ["representatives"]


def test_changed_iphop_table_is_refused(annotated):
    table = annotated.run / IPHOP_GENUS
    table.chmod(0o644)
    table.write_text("Virus\tHost genus\nv1\tchanged\n")
    refusal(annotated, "REU004", ["host_prediction"], config=annotated.summary_config())


def test_an_import_naming_another_file_is_a_conflict(annotated):
    other = annotated.project / "other_iphop.tsv"
    other.write_text("Virus\n")
    config = annotated.summary_config(summary={"parameters": {"imports": {"iphop": "other_iphop.tsv"}}})
    refusal(annotated, "REU008", ["host_prediction"], config=config)


def test_snakemake_dry_run_has_no_annotation_layer_rules(annotated):
    snakemake = shutil.which("snakemake")
    if not snakemake:
        pytest.skip("Snakemake is not installed")
    annotated.extend(config=annotated.summary_config())
    result = subprocess.run(
        [
            snakemake,
            "-s",
            str(ROOT / "workflow/Snakefile"),
            "--configfile",
            str(annotated.project / "out/extended.yaml"),
            "--directory",
            str(annotated.project / "runs/new"),
            "--runtime-source-cache-path",
            str(annotated.root / "cache"),
            "--cores",
            "1",
            "--rerun-triggers",
            "mtime",
            "--dry-run",
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert "rule build_result_summary:" in result.stdout
    # the reused paths contain the module names, so look for rule headers
    for forbidden in (
        "host_prediction",
        "assess_catalog_quality",
        "viral_annotation_tool",
        "build_viral_catalog",
    ):
        assert f"rule {forbidden}:" not in result.stdout, forbidden


CRISPR_EVIDENCE = "results/crispr_host_prediction/host_evidence.tsv"
VOTU_FLAGS = "results/contamination_flags/votu_flags.tsv"
FLAG_HEADER = "votu\tlikely_bacterial\tplasmid_like\tflags\treason\n"


@pytest.fixture
def flagged(tmp_path, release, monkeypatch):  # noqa: F811
    """The source run also finished crispr_host_prediction and contamination_flags."""
    import test_extend_annotation_layer as layer

    monkeypatch.setattr(
        layer, "PRODUCTS", PRODUCTS | {CRISPR_EVIDENCE: "votu\thost\n", VOTU_FLAGS: FLAG_HEADER}
    )
    monkeypatch.setattr(
        layer,
        "SOURCE_MODULES",
        SOURCE_MODULES
        | {
            "crispr_host_prediction": {"enabled": True, "parameters": {"cli": "cli/CL_Interface.py"}},
            "contamination_flags": {"enabled": True},
        },
    )
    monkeypatch.setattr(layer, "STATUSES", STATUSES + ("crispr_host_prediction", "contamination_flags"))
    world = layer.AnnotatedWorld(tmp_path, release)
    (world.project / "cli").mkdir(exist_ok=True)
    (world.project / "cli/CL_Interface.py").write_text("# fixture\n")
    return world


def test_summary_only_rerun_reuses_crispr_evidence_and_flags(flagged):
    flagged.extend(config=flagged.summary_config())
    ctx = extended(flagged)
    imports = ctx.module("result_summary")["imports"]
    assert imports["crispropendb"] == str(flagged.run / CRISPR_EVIDENCE)
    assert imports["contamination_flags"] == str(flagged.run / VOTU_FLAGS)
    for module in ("crispr_host_prediction", "contamination_flags", "host_prediction", "viral_annotation"):
        assert not ctx.enabled(module), module
    record = json.loads((flagged.project / "out/extended.reuse.json").read_text())
    assert {"crispropendb_host_evidence", "votu_flags"} <= {item["product"] for item in record["entries"]}


def test_flags_table_also_feeds_amg_evidence(flagged):
    flagged.extend(config=flagged.summary_config({"amg_evidence": {"enabled": True}}))
    assert extended(flagged).module("amg_evidence")["contamination_flags"] == str(flagged.run / VOTU_FLAGS)


def test_changed_flags_table_is_refused(flagged):
    table = flagged.run / VOTU_FLAGS
    table.chmod(0o644)
    table.write_text(FLAG_HEADER + "v1\tyes\tno\tx\tchanged\n")
    refusal(flagged, "REU004", ["contamination_flags"], config=flagged.summary_config())


def test_dry_run_says_why_a_module_is_computed_again_and_what_follows(flagged):
    changed = {
        "viral_annotation": {
            "enabled": True,
            "parameters": {"tools": {"imgvr": True}, "imgvr_max_targets": 20},
        }
    }
    lines = flagged.extend(dry_run=True, config=flagged.summary_config(changed))
    start = lines.index("Computed again (2):")
    rows = dict(line.split(None, 1) for line in lines[start + 1 : start + 3])
    assert rows == {
        "viral_annotation": "parameters differ from the source run (imgvr_max_targets)",
        "contamination_flags": "viral_annotation: parameters differ from the source run (imgvr_max_targets)",
    }
    assert (
        "  viral_annotation is computed again, and so are the modules after it: contamination_flags." in lines
    )
    assert any(line.startswith("  viral_catalog ") and "same settings" in line for line in lines[:start])
