"""Structural contract of every rule (P11: an input-only rule is an alias that "succeeds").

Rules are read from the rule files; reachability comes from native dry-runs of the module
configurations the suite already builds. No tool is executed.
"""

import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from control.modules import all_rule_files, builtin_names, discover  # noqa: E402

SNAKEMAKE = shutil.which("snakemake")
RULE_HEADER = re.compile(r"^(\s*)rule (\w+):")
SECTION = re.compile(r"^(\s*)(input|output|log|conda|shell|run|script|localrule|wrapper):")
ACTIONS = {"shell", "run", "script", "wrapper"}
RULE_FILES = all_rule_files(ROOT)
# Rules no dry-run configuration of this suite reaches yet. A rule leaves this set when a fixture
# reaches it; the set may only shrink (test_unreached_list_is_current fails on stale entries).
NOT_YET_EXERCISED = {
    "euk_rrna_silva_chunk",
    "euk_rrna_silva_database",
    "euk_rrna_silva_lca",
    "euk_rrna_silva_merge",
    "euk_rrna_silva_query",
    "euk_rrna_silva_split",
    "evidence_kegg",
    "evidence_kegg_abundance_adapter",
    "functional_amrfinder",
    "functional_amrfinder_summary",
    "functional_resfinder",
    "host_build_trees",
    "host_custom_database",
    "host_prediction_custom",
    "host_tool_evidence",
    "mag_candidate_promotion",
    "mag_collect_candidates",
    "mag_collect_existing",
    "mag_functional_panel",
    "mag_kofam",
    "microdiversity_compare",
    "reference_envhog",
    "reference_ictv_join",
    "reference_phrog_metadata",
}

# contamination_flags needs one score source; any existing fixture file satisfies the dry run.
SIMPLE_MODULES = {
    "euk_rrna": {},
    "result_summary": {},
    "sample_summary": {},
    "report": {},
    "contamination_flags": {"genomad_classification": "quality.tsv"},
}
# Optional rules that the parameters above leave off: (module, parameters) dry-run as well.
OPTIONAL_RULE_CASES = [("mag_binning", {"refinem_audit": True})]


def parse_rules(path: Path) -> dict[str, dict]:
    """rule name -> {file, sections}; sections are the keywords at the rule's own body indent."""
    lines = path.read_text().splitlines()
    rules = {}
    index = 0
    while index < len(lines):
        header = RULE_HEADER.match(lines[index])
        index += 1
        if not header:
            continue
        indent = len(header.group(1))
        body = []
        while index < len(lines):
            line = lines[index]
            if line.strip() and len(line) - len(line.lstrip()) <= indent:
                break
            body.append(line)
            index += 1
        sections = set()
        base = None
        for line in (item for item in body if item.strip()):
            base = len(line) - len(line.lstrip()) if base is None else base
            match = SECTION.match(line)
            if match and len(match.group(1)) == base:
                sections.add(match.group(2))
        rules[header.group(2)] = {
            "file": str(path.relative_to(ROOT)) if path.is_relative_to(ROOT) else path.name,
            "sections": sections,
            "text": "\n".join(body),
        }
    return rules


def all_rules() -> dict[str, dict]:
    rules = {}
    for path in RULE_FILES:
        rules.update(parse_rules(path))
    return rules


def violations(rules: dict[str, dict]) -> list[str]:
    """Every way a rule can break the contract; a localrule with a run block needs no log or env."""
    problems = []
    for name, rule in sorted(rules.items()):
        sections = rule["sections"]
        local = "localrule" in sections
        if "output" not in sections:
            problems.append(f"{name}: no output (an input-only rule is a silent alias)")
        if not sections & ACTIONS:
            problems.append(f"{name}: no shell/run/script action")
        if "log" not in sections and not local:
            problems.append(f"{name}: no log")
        if "conda" not in sections and not local and "run" not in sections:
            problems.append(f"{name}: no conda environment")
    return problems


def test_every_rule_has_output_action_log_and_environment():
    rules = all_rules()
    assert len(rules) > 100
    assert violations(rules) == []


def test_parser_rejects_input_only_rule(tmp_path):
    path = tmp_path / "bad.smk"
    path.write_text(
        "if True:\n"
        "    rule alias:\n"
        "        input: 'a.txt'\n"
        "    rule fine:\n"
        "        output: 'b.txt'\n"
        "        log: 'b.log'\n"
        "        conda: 'x'\n"
        "        shell: 'touch b.txt'\n"
        "    rule local_run:\n"
        "        output: 'c.txt'\n"
        "        localrule: True\n"
        "        run:\n"
        "            pass\n"
    )
    problems = violations(parse_rules(path))
    assert any(item.startswith("alias: no output") for item in problems)
    assert not any(item.startswith(("fine", "local_run")) for item in problems)


def dry_run_rules(directory: Path, config: Path) -> set[str]:
    command = [
        SNAKEMAKE,
        "-s",
        str(ROOT / "workflow/Snakefile"),
        "--configfile",
        str(config),
        "--directory",
        str(directory),
        "--runtime-source-cache-path",
        str(directory / ".cache"),
        "--cores",
        "4",
        "--dry-run",
        "--rerun-triggers",
        "mtime",
    ]
    result = subprocess.run(command, capture_output=True, text=True, timeout=180)
    assert result.returncode == 0, result.stdout + result.stderr
    return set(re.findall(r"^rule (\w+):", result.stdout, flags=re.M))


@pytest.fixture(scope="module")
def reached(tmp_path_factory) -> set[str]:
    if SNAKEMAKE is None:
        pytest.skip("Snakemake controller unavailable")
    import test_extensions_dag as extensions
    import test_viral_dag as viral
    from test_functional_input_products import write_saved_functional_config, write_saved_functional_inputs
    from test_import_crispr_arrays import write_plan_fixture
    from test_mag_integration_saved_products import (
        select_abundance_bundle,
        write_native_mag_report_plan,
        write_saved_report_fixture,
    )
    from test_retained_quality_consumers import write_quality_consumer_config
    from test_saved_microbial_profile import fixture as write_profile_fixture

    directory = tmp_path_factory.mktemp("imported-crispr-arrays")
    config, _ = write_plan_fixture(directory, imported=True)
    found = dry_run_rules(directory, config)
    directory = tmp_path_factory.mktemp("saved-functional-summary")
    config = write_saved_functional_config(directory, write_saved_functional_inputs(directory))
    found |= dry_run_rules(directory, config)
    directory = tmp_path_factory.mktemp("saved-mag-report")
    config, *_ = write_saved_report_fixture(directory)
    found |= dry_run_rules(directory, config)
    directory = tmp_path_factory.mktemp("mag-report-from-abundance-bundle")
    config, *_ = write_saved_report_fixture(directory)
    select_abundance_bundle(config)
    found |= dry_run_rules(directory, config)
    directory = tmp_path_factory.mktemp("mag-report-from-native-catalog")
    found |= dry_run_rules(directory, write_native_mag_report_plan(directory))
    directory = tmp_path_factory.mktemp("retained-quality-consumers")
    config = write_quality_consumer_config(directory)
    found |= dry_run_rules(directory, config)
    directory = tmp_path_factory.mktemp("saved-microbial-profile")
    config, *_ = write_profile_fixture(directory, "native")
    found |= dry_run_rules(directory, config)
    for module, parameters in {**extensions.CASES, **SIMPLE_MODULES}.items():
        directory = tmp_path_factory.mktemp(module)
        config = extensions.make_config(directory, module, parameters)
        found |= dry_run_rules(directory, config)
    for number, (module, parameters) in enumerate(OPTIONAL_RULE_CASES):
        directory = tmp_path_factory.mktemp(f"optional{number}")
        found |= dry_run_rules(directory, extensions.make_config(directory, module, parameters))
    for number, (modules, options) in enumerate(viral_cases()):
        directory = tmp_path_factory.mktemp(f"viral{number}")
        result = viral.run_dag(directory, modules, **options)
        assert result.returncode == 0, result.stdout + result.stderr
        found |= set(re.findall(r"^rule (\w+):", result.stdout, flags=re.M))
    # Capture the type publishers in the same native-input fixtures used by the
    # full planning inventory. No native tool is executed.
    import runpy

    inventory = runpy.run_path(str(ROOT / "scripts/plan_fingerprint.py"))
    scenarios = inventory["scenarios"]()
    standalone = {
        f"alone/{name}"
        for name in (
            "catalog_quality",
            "crispr_host_prediction",
            *(item["name"] for item in discover(ROOT, builtin_names(ROOT))),
        )
    }
    for case in sorted(standalone):
        directory = tmp_path_factory.mktemp(case.removeprefix("alone/"))
        config = inventory["make_project"](directory, scenarios[case])
        found |= dry_run_rules(directory, config)
    directory = tmp_path_factory.mktemp("phabox_native")
    config = inventory["make_project"](
        directory, {"phabox": {"enabled": True, "parameters": {"source": "native"}}}
    )
    found |= dry_run_rules(directory, config)
    directory = tmp_path_factory.mktemp("summary_retained_inputs")
    config = inventory["make_project"](
        directory,
        {"result_summary": {"enabled": True, "parameters": {"imports": {"checkv": "saved_quality.tsv"}}}},
    )
    (directory / "saved_quality.tsv").write_text("contig_id\tcheckv_quality\n")
    found |= dry_run_rules(directory, config)
    # The IMG/VR reference table, projected for this run's IMG/VR targets.
    directory = tmp_path_factory.mktemp("summary_imgvr_metadata")
    modules = dict(scenarios["recipe/reads-to-virome-ecology"])
    summary = dict(modules["result_summary"])
    summary["parameters"] = {**summary.get("parameters", {}), "imports": {"imgvr_metadata": "imgvr.tsv"}}
    modules["result_summary"] = summary
    config = inventory["make_project"](directory, modules)
    (directory / "imgvr.tsv").write_text("UVIG\tTaxonomic classification\n")
    found |= dry_run_rules(directory, config)
    directory = tmp_path_factory.mktemp("amg_summary_optional")
    settings = {
        **scenarios["alone/amg_summary"]["amg_summary"]["parameters"],
        "context": True,
        "hosts": True,
        "dramv": "table.tsv",
        "host_consensus": "table.tsv",
    }
    config = inventory["make_project"](directory, {"amg_summary": {"enabled": True, "parameters": settings}})
    found |= dry_run_rules(directory, config)
    return found


def viral_cases() -> list[tuple[dict, dict]]:
    chain = {
        name: {"enabled": True}
        for name in (
            "qc",
            "assembly",
            "viral_detection",
            "viral_quality",
            "viral_catalog",
            "viral_abundance",
            "viral_annotation",
        )
    }
    chain["viral_detection"]["parameters"] = {"tools": {"virsorter2": True}}
    chain["viral_catalog"]["parameters"] = {"anicalc_script": "anicalc.py", "aniclust_script": "aniclust.py"}
    tools = {"dramv": True, "eggnog": True}
    chain["viral_annotation"]["parameters"] = {"tools": tools, "dramv_context": True}
    return [
        (chain, {"reads": True}),
        ({"viral_quality": {"enabled": True}}, {"candidates": True}),
        # DeepVirFinder without a user script: the pinned upstream dvf.py is checked and patched.
        ({"viral_detection": {"enabled": True, "parameters": {"tools": {"deepvirfinder": True}}}}, {}),
        ({"viral_abundance": {"enabled": True}}, {"reads": True}),
        (
            {"viral_abundance": {"enabled": True, "parameters": {"coverm_policies": ["primary", "strict"]}}},
            {"reads": True},
        ),
    ]


def workflow_rules() -> set[str]:
    """Rules of the analysis DAG; databases.smk belongs to the separate DatabaseSnakefile."""
    return {name for name, rule in all_rules().items() if rule["file"] != "workflow/rules/databases.smk"}


def test_every_rule_is_reached_or_listed(reached):
    unreached = workflow_rules() - reached
    new = sorted(unreached - NOT_YET_EXERCISED)
    assert new == [], f"rules no module configuration reaches: {new}"


def test_unreached_list_is_current(reached):
    stale = sorted(NOT_YET_EXERCISED & reached)
    assert stale == [], f"remove from NOT_YET_EXERCISED, a fixture now reaches them: {stale}"
    unknown = sorted(NOT_YET_EXERCISED - workflow_rules())
    assert unknown == [], f"not rules any more: {unknown}"
