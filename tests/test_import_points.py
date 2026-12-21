"""No hidden imports (decision T-D6): every configuration field and samples column that names a path is a
declared import point (control/import_points.py) or is named, with a reason, as not one."""

import re
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control import import_points  # noqa: E402
from control.config import INPUTS, MODULES, SAMPLE_COLUMNS  # noqa: E402
from control.modules import all_rule_files  # noqa: E402

# Fields found by the inventory (K1) that are not declared yet; K2 empties this list.
KNOWN_GAPS: set[str] = {
    "amg_evidence.abundance",
    "amg_evidence.annotations",
    "amg_evidence.checkv_contamination",
    "amg_evidence.contamination_flags",
    "amg_evidence.quality_summary",
    "contamination_flags.dramv_annotations",
    "contamination_flags.genomad_classification",
    "crispr.import_arrays",
    "crispr_host_prediction.cli",
    "defense.proteins_manifest",
    "functional_summary.kegg.abundance",
    "functional_summary.kegg.counts",
    "functional_summary.kegg.master",
    "functional_summary.kegg.metadata",
    "functional_summary.kegg.tpm",
    "functional_summary.mge.abundance",
    "functional_summary.mge.annotations",
    "host_filter.reference",
    "host_prediction.compatibility_evidence",
    "host_prediction.gtdb_trees",
    "host_prediction.taxonomy",
    "host_prediction.tree_manifest",
    "mag_annotation.quality_table",
    "mag_catalog.genomes",
    "mag_catalog.quality_table",
    "mag_collection.manifest",
    "mag_quality.genomes",
    "mag_virus_integration.host_evidence",
    "mag_virus_integration.mag_abundance",
    "mag_virus_integration.mag_function",
    "mag_virus_integration.mag_function_status",
    "mag_virus_integration.metadata",
    "mag_virus_integration.taxonomy",
    "mag_virus_integration.virus_abundance",
    "marker_tree.families",
    "marker_tree.proteins",
    "marker_tree.quality_summary",
    "microdiversity.compare_scaffolds",
    "reference_annotation.faprotax.script",
    "reference_annotation.faprotax.taxonomy_table",
    "reference_annotation.ictv_join.taxonomy_table",
    "reference_annotation.phrog_metadata.annotation_table",
    "reference_annotation.phrog_metadata.hhm_dir",
    "reference_comparison.catalogs",
    "result_summary.extensions.amg_genes",
    "result_summary.extensions.dramv_annotations",
    "result_summary.feature_imports",
    "result_summary.imports.checkv",
    "result_summary.imports.clusters",
    "result_summary.imports.contamination_flags",
    "result_summary.imports.counts",
    "result_summary.imports.crispropendb",
    "result_summary.imports.dramv",
    "result_summary.imports.eggnog",
    "result_summary.imports.genomad",
    "result_summary.imports.imgvr",
    "result_summary.imports.imgvr_metadata",
    "result_summary.imports.iphop",
    "result_summary.imports.mean_depth",
    "result_summary.imports.members",
    "result_summary.imports.phabox",
    "result_summary.imports.rpkm",
    "result_summary.imports.tpm",
    "viral_catalog.anicalc_script",
    "viral_catalog.aniclust_script",
    "viral_detection.deepvirfinder_script",
    "viral_detection.deepvirfinder_upstream",
    "viral_detection.genomad_candidate_import",
    "viral_diversity.abundance",
}
# Path fields inside the rows of marker_tree.families and reference_comparison.catalogs (K2 declares them).
KNOWN_ROW_FIELD_GAPS = {"references", "mapping", "fasta"}


def declared():
    found, excluded, problems = import_points.load(ROOT)
    assert not problems, problems
    return found, excluded


def path_fields_of_templates() -> set[str]:
    """MODULE.PARAMETER for every template leaf that may name a file."""
    fields = set()
    for module in MODULES:
        for parameter, value in import_points.template_leaves(
            import_points.module_template(ROOT, module)
        ).items():
            if import_points.looks_like_path(value):
                fields.add(f"{module}.{'.'.join(parameter)}")
    return fields


def schema_path_fields() -> set[str]:
    """Fields of the configuration schema whose value is a path (the schema's shared path type)."""
    schema = yaml.safe_load((ROOT / "workflow/schemas/config.schema.yaml").read_text())
    path_type = schema["properties"]["project"]["properties"]["root"]
    found = set()

    def walk(node, where):
        if node == path_type or (isinstance(node, dict) and path_type in node.get("anyOf", [])):
            found.add(re.sub(r"^modules\.[a-z_]+\.config$", "modules.*.config", where))
            return
        for key, child in (node.get("properties") or {}).items() if isinstance(node, dict) else ():
            walk(child, f"{where}.{key}" if where else key)

    walk(schema, "")
    return found


def test_declarations_are_well_formed_and_unique():
    found, _ = declared()
    assert len(found) == len({point.binds for point in found.values()})


def test_every_module_parameter_that_names_a_path_is_an_import_point():
    found, excluded = declared()
    undeclared = sorted(path_fields_of_templates() - set(found) - set(excluded) - KNOWN_GAPS)
    assert not undeclared, (
        "declare these in the module's module.yaml under imports: (or not_imports: with a reason): "
        + ", ".join(undeclared)
    )


def test_the_known_gap_list_holds_only_real_gaps():
    found, excluded = declared()
    assert not KNOWN_GAPS & (set(found) | set(excluded)), "remove declared fields from KNOWN_GAPS"
    assert KNOWN_GAPS <= path_fields_of_templates()


def test_every_samples_column_and_input_is_an_import_point():
    found, _ = declared()
    columns = {f"samples.{column}" for column in SAMPLE_COLUMNS - {"sample"}}
    inputs = {f"inputs.{name}" for name in INPUTS}
    assert columns | inputs <= set(found) | KNOWN_GAPS
    registry = {name for name, point in found.items() if point.owner == "registry"}
    assert registry <= columns | inputs, "the registry declares a field the configuration does not accept"


def test_every_path_field_of_the_schema_is_an_import_point_or_named_as_none():
    _, structural, problems = import_points.registry_declarations(ROOT)
    assert not problems, problems
    fields = schema_path_fields()
    inputs = {f"inputs.{name}" for name in INPUTS}
    assert {field for field in fields if field.startswith("inputs.")} == inputs
    assert fields - inputs == set(structural)


def test_every_parameter_a_rule_reads_as_a_data_path_is_declared():
    """A rule that passes a parameter to CTX.data_path reads an external file: it must be declared."""
    found, _ = declared()
    names = {}
    for point in found.values():
        if point.module:
            fields = {point.parameter[-1], *(point.rows["paths"] if point.rows else ())}
            names.setdefault(point.module, set()).update(fields)
    gaps = {name.rsplit(".", 1)[-1] for name in KNOWN_GAPS} | KNOWN_ROW_FIELD_GAPS
    missing = []
    for path in all_rule_files(ROOT):
        module = path.parent.name if path.parent.parent.name == "modules" else None
        if module is None:
            continue
        for key in re.findall(r"CTX\.data_path\(\s*\w+\[\s*[\"'](\w+)[\"']\s*\]", path.read_text()):
            if key not in names.get(module, set()) | gaps:
                missing.append(f"{module}: {key}")
    assert not missing, missing
