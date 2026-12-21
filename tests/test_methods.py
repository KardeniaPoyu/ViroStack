"""`pipeline.py methods` writes a methods draft, software list and citations from a run's records."""

import csv
import json
import re
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.config import BUILTIN_ORDER as MODULES  # noqa: E402
from control.config import load_module_defaults  # noqa: E402
from control.methods import (  # noqa: E402
    EXTRA_CITATIONS,
    NO_PARAGRAPH,
    TOOL_ENVIRONMENT,
    TOOLS,
    module_tools,
    flatten,
    paragraph,
    recorded_setting_rows,
    write_methods,
)

BIB = (ROOT / "docs/references/references.bib").read_text()


def fake_run(tmp_path, enable_all=True):
    run = tmp_path / "project/runs/run-001"
    attempt = run / "provenance/attempts/a1"
    attempt.mkdir(parents=True)
    defaults = load_module_defaults(ROOT)
    modules = {}
    for name in MODULES:
        parameters = json.loads(json.dumps(defaults[name]))
        for key in ("tools",):
            if isinstance(parameters.get(key), dict):
                parameters[key] = {tool: True for tool in parameters[key]}
        modules[name] = {"enabled": enable_all or name in ("qc", "assembly"), "parameters": parameters}
    (attempt / "effective-config.json").write_text(json.dumps({"modules": modules}))
    (attempt / "record.json").write_text(json.dumps({"attempt": "a1", "started": None}))
    environments = {
        "fastp": {"conda": [{"name": "fastp", "version": "1.3.4"}], "python_distributions": []},
        "megahit": {"conda": [{"name": "megahit", "version": "1.2.9"}], "python_distributions": []},
        "vcontact3": {"conda": [], "python_distributions": [{"name": "vcontact3", "version": "3.2.4"}]},
    }
    record = {
        "identity": "f" * 64,
        # The key identity.scientific_identity writes (an earlier fixture said "resources", which hid a bug).
        "scientific_identity": {
            "environments": environments,
            "databases": {"checkv": {"version": "v1.5", "content_identity": "c" * 64}},
        },
    }
    (run / "provenance/run.json").write_text(json.dumps(record))
    (run / "provenance/latest-attempt.json").write_text(json.dumps({"attempt": "a1", "state": "succeeded"}))
    return run


def test_every_module_renders_with_its_default_settings(tmp_path):
    run = fake_run(tmp_path)
    methods, software, bib = write_methods(run, tmp_path / "out", ROOT)
    text = methods.read_text()
    for name in MODULES:
        assert (f"**{name}.**" in text) is (name not in NO_PARAGRAPH)
    assert "**report.**" not in text and "### report" in text  # no step paragraph; settings still listed
    assert "fastp 1.3.4" in text and "MEGAHIT 1.2.9" in text and "vConTACT3 3.2.4" in text
    assert "minimum length 50 bp" in text and "95% average nucleotide identity" in text
    assert "| checkv | v1.5 |" in text
    rows = list(csv.DictReader(software.open(), delimiter="\t"))
    assert {"fastp", "MEGAHIT"} <= {row["tool"] for row in rows}


def test_settings_table_does_not_list_the_removed_table_adapters_setting(tmp_path):
    """`table_adapters = []` read as "no readers used"; the typed readers are always used now."""
    run = fake_run(tmp_path)
    methods, _, _ = write_methods(run, tmp_path / "out", ROOT)
    text = methods.read_text()
    assert "table_adapters" not in text
    assert "`taxonomy_policy`" in text  # the other moved setting keeps its row


def nested(flat):
    result = {}
    for key, value in flat:
        node = result
        *parents, leaf = key.split(".")
        for part in parents:
            node = node.setdefault(part, {})
        node[leaf] = value
    return result


def test_taxonomy_policy_row_keeps_the_place_it_had_before_table_adapters_went():
    """Only the table_adapters row is gone; taxonomy_policy stays where those drafts always had it."""
    parameters = load_module_defaults(ROOT)["result_summary"]
    flat = list(flatten(parameters))
    order = {}
    for label, items in (("template", flat), ("recorded", sorted(flat))):
        modules = {"result_summary": {"parameters": nested(items)}}
        rows = [key for key, _ in recorded_setting_rows(ROOT, "result_summary", modules)]
        assert "table_adapters" not in rows
        order[label] = rows
    template, recorded = order["template"], order["recorded"]
    # A recorded (sorted) configuration: right after its last import column, as before.
    assert recorded.index("taxonomy_policy") == recorded.index("imports.tpm") + 1
    # The template order: right after the other two settings it always followed.
    assert template[: template.index("taxonomy_policy") + 1][-3:] == [
        "feature_products",
        "feature_imports",
        "taxonomy_policy",
    ]


@pytest.mark.parametrize(
    "name",
    [
        "amg_summary",
        "host_summary",
        "lifestyle_summary",
        "protein_prediction",
        "reference_novelty",
        "report",
        "taxonomy_composition",
        "taxonomy_consensus",
    ],
)
def test_manifest_method_hooks_and_archived_declarations_render_the_same_text(name):
    from control import methods as controller
    from control.modules import describe

    directory = ROOT / "modules" / name
    assert (directory / "methods.py").is_file()
    declaration = describe(directory)
    assert controller.paragraph(name, {}, {}) == controller.paragraph(
        name, {}, {}, declaration=declaration.get("methods"), include_hooks=False
    )


def test_imgvr_coverage_text_follows_the_recorded_schema(tmp_path):
    run = fake_run(tmp_path)
    annotation = run / "results/result_summary/annotation.tsv"
    annotation.parent.mkdir(parents=True)
    header = "votu\timgvr_identity_method\timgvr_qcov\timgvr_scov"
    annotation.write_text(header + "\n")
    filename, *_ = write_methods(run, tmp_path / "legacy", ROOT)
    assert "coverage for thresholding was the merged HSP span" in filename.read_text()
    annotation.write_text(header + "\timgvr_qcov_hsp_union\timgvr_scov_hsp_union\n")
    filename, *_ = write_methods(run, tmp_path / "modern", ROOT)
    assert "bases of the same counted columns" in filename.read_text()


def test_citations_are_only_the_tools_used_and_all_verified(tmp_path):
    run = fake_run(tmp_path, enable_all=False)
    _, _, bib = write_methods(run, tmp_path / "out", ROOT)
    keys = set(re.findall(r"@\w+\{([^,]+),", bib.read_text()))
    assert keys == {"snakemake", "fastp", "megahit", "checkv"}


def test_undeclared_contributed_citation_leaves_the_methods_package_untouched(tmp_path, monkeypatch):
    from control import methods as controller

    run = fake_run(tmp_path, enable_all=False)
    config_path = run / "provenance/attempts/a1/effective-config.json"
    config = json.loads(config_path.read_text())
    config["modules"]["fixture_plugin"] = {"enabled": True, "parameters": {}}
    config_path.write_text(json.dumps(config))
    monkeypatch.setattr(
        controller,
        "recorded_method_declarations",
        lambda data, enabled, release=None: (
            {"fixture_plugin": "Summarised saved records."},
            {},
            {"fixture_plugin"},
        ),
    )
    hook = controller._owned_method

    def resolve(module, name):
        if module == "fixture_plugin" and name == "references":
            return lambda settings, run_context: ["missing_plugin_citation"]
        return hook(module, name)

    monkeypatch.setattr(controller, "_owned_method", resolve)
    output = tmp_path / "out"
    output.mkdir()
    previous = {name: f"Earlier {name}\n" for name in ("methods.md", "software.tsv", "references.bib")}
    for name, text in previous.items():
        (output / name).write_text(text)

    with pytest.raises(controller.ConfigError, match="requests undeclared references"):
        write_methods(run, output, ROOT)

    assert {path.name: path.read_text() for path in output.iterdir()} == previous


def test_every_citation_key_exists_in_the_verified_bibliography():
    known = set(re.findall(r"@\w+\{([^,]+),", BIB))
    used = {key for _, _, key in TOOLS.values() if key}
    used |= {key for keys in EXTRA_CITATIONS.values() for key in keys}
    assert used - known == set()
    for entry in re.split(r"\n(?=@)", BIB)[1:]:
        assert re.search(r"doi\s*=\s*\{10\.", entry, re.IGNORECASE), entry[:60]


def test_deepvirfinder_shows_the_pytorch_version_as_such():
    from control.methods import version_of

    assert version_of("deepvirfinder", {"pytorch": {"2.5.1"}}) == "PyTorch 2.5.1"


def detection_run(tmp_path, tools, script=None):
    run = fake_run(tmp_path, enable_all=False)
    effective = run / "provenance/attempts/a1/effective-config.json"
    config = json.loads(effective.read_text())
    detection = config["modules"]["viral_detection"]
    detection["enabled"] = True
    detection["parameters"]["tools"] = tools
    detection["parameters"]["deepvirfinder_script"] = script
    effective.write_text(json.dumps(config))
    return write_methods(run, tmp_path / "out", ROOT)


def test_deepvirfinder_cites_method_and_protocol_and_names_the_upstream_commit(tmp_path):
    tools = {"vibrant": True, "virsorter2": True, "deepvirfinder": True}
    methods, software, bib = detection_run(tmp_path, tools)
    text = methods.read_text()
    assert "DeepVirFinder PyTorch protocol (version 1.2" in text and "commit 6bc7895" in text
    keys = set(re.findall(r"@\w+\{([^,]+),", bib.read_text()))
    assert {"deepvirfinder", "deepvirfinder_protocol"} <= keys
    rows = {row["tool"]: row for row in csv.DictReader(software.open(), delimiter="\t")}
    assert rows["DeepVirFinder protocol"]["citation"] == "deepvirfinder; deepvirfinder_protocol"


def test_a_user_supplied_deepvirfinder_script_is_not_attributed_to_the_protocol(tmp_path):
    tools = {"vibrant": False, "virsorter2": False, "deepvirfinder": True}
    methods, _, _ = detection_run(tmp_path, tools, script="/opt/dvf/dvf.py")
    text = methods.read_text()
    assert "a user-supplied DeepVirFinder script" in text and "6bc7895" not in text


def test_methods_name_deepvirfinder_only_when_it_ran(tmp_path):
    tools = {"vibrant": True, "virsorter2": True, "deepvirfinder": False}
    methods, software, bib = detection_run(tmp_path, tools)
    text = methods.read_text() + software.read_text() + bib.read_text()
    assert "DeepVirFinder" not in text
    assert "VIBRANT" in text and "VirSorter2" in text


# Module paragraphs: each states what the module's rules and scripts do and with which settings. Built
# from the template defaults (modules/NAME/config.yaml) and from non-default settings where a switch
# changes what ran. Without these paragraphs a module fell back to "The NAME module used TOOL.".

DEFAULTS = load_module_defaults(ROOT)
CLAIMS = sorted((ROOT / "config/claims").glob("*.yaml"))


def settings(module, **changes):
    """Template defaults of `module` with `changes` merged in (nested dicts merge key by key)."""
    p = json.loads(json.dumps(DEFAULTS[module]))
    for key, value in changes.items():
        if isinstance(value, dict) and isinstance(p.get(key), dict):
            p[key].update(value)
        else:
            p[key] = value
    return p


def run_config(enabled=(), inputs=None, **parameters):
    """An effective configuration: `enabled` modules on, others off, optional parameter overrides."""
    modules = {
        name: {"enabled": name in enabled, "parameters": parameters.get(name, settings(name))}
        for name in MODULES
    }
    return {"modules": modules, "inputs": inputs or {}}


def text(module, p, config=None, versions=None):
    return paragraph(module, p, versions or {}, config)


def test_no_builtin_module_falls_back_to_the_tool_list():
    for name in MODULES:
        if name in NO_PARAGRAPH:
            assert text(name, settings(name)) is None
            continue
        rendered = text(name, settings(name))
        assert not rendered.startswith(f"The {name} module"), name


def test_paragraphs_stay_within_the_claims():
    import yaml

    flags = [
        flag
        for path in CLAIMS
        for claim in yaml.safe_load(path.read_text())["claims"]
        for flag in claim["flags"]
    ]
    assert flags
    for name in MODULES:
        p = settings(name)
        if isinstance(p.get("tools"), dict):
            p["tools"] = {tool: True for tool in p["tools"]}
        rendered = text(name, p, run_config(enabled=MODULES)) or ""
        for flag in flags:
            assert not re.search(flag, rendered, re.IGNORECASE), (name, flag)


def test_viral_annotation_states_each_selected_tool_and_its_settings():
    p = settings("viral_annotation", tools={tool: True for tool in DEFAULTS["viral_annotation"]["tools"]})
    rendered = text("viral_annotation", p)
    assert "contigs of at least 1500 bp" in rendered  # phabox_min_length_bp
    assert "at most 10 target sequences" in rendered and "E-value at most 1e-05" in rendered
    assert "Prodigal (metagenome mode)" in rendered and "contigs of at least 1000 bp" in rendered
    assert "no consensus" in rendered and "without VirSorter2 context" in rendered
    assert "flags were only added, never removed" in rendered
    context = settings(
        "viral_annotation", tools={"dramv": True}, dramv_context=True, context_min_length_bp=3000
    )
    rendered = text("viral_annotation", context)
    assert "VirSorter2 was run separately on representatives of at least 3000 bp" in rendered
    assert "geNomad" not in rendered and "IMG/VR" not in rendered
    assert module_tools("viral_annotation", context) == ["virsorter2", "dram"]
    supplied = run_config(inputs={"proteins": "proteins.faa"})
    eggnog = settings("viral_annotation", tools={"eggnog": True})
    assert "the supplied protein file" in text("viral_annotation", eggnog, supplied)
    assert "prodigal" not in module_tools("viral_annotation", eggnog, supplied)


def test_host_prediction_states_database_mode_and_stays_an_association():
    rendered = text("host_prediction", settings("host_prediction"))
    assert "against the iPHoP host database" in rendered and "minimum score of 90" in rendered
    assert "not evidence of infection" in rendered and "genome-level" not in rendered
    both = settings("host_prediction", mode="both", build_trees=True, gtdb_release="r220", tool_evidence=True)
    rendered = text("host_prediction", both)
    assert "in a separate run" in rendered and "de_novo_wf (GTDB release r220)" in rendered
    assert "genome-level predictions" in rendered and "separate evidence" in rendered
    assert "WiSH and RaFAH" in rendered
    assert module_tools("host_prediction", both) == ["iphop", "gtdbtk"]
    custom = settings("host_prediction", mode="custom")
    assert "supplied GTDB trees" in text("host_prediction", custom)
    assert module_tools("host_prediction", custom) == ["iphop"]  # trees supplied: GTDB-Tk did not run


def test_host_prediction_methods_state_the_batching_the_wrapper_uses():
    from test_extensions_helpers import host  # the iPHoP wrapper (workflow/scripts/host/iphop.py)

    rendered = text("host_prediction", settings("host_prediction"))
    assert f"batches of up to {host.BATCH_SIZE} sequences" in rendered
    assert f"groups of up to {host.GROUP_THREADS} threads" in rendered
    assert f"at most {host.WISH_WORKERS} workers per group" in rendered
    assert "does not change the predictions" in rendered


def test_gene_sharing_names_the_reference_release_and_unresolved_predictions():
    rendered = text("gene_sharing", settings("gene_sharing"), versions={"vcontact3": {"3.2.4"}})
    assert "vConTACT3 3.2.4" in rendered and "RefSeq release 232" in rendered
    assert "--db-domain prokaryotes" in rendered and "ambiguous" in rendered and "unassigned" in rendered


def test_amg_evidence_states_the_tier_rule_and_context_windows():
    rendered = text("amg_evidence", settings("amg_evidence"))
    assert "metabolic flag M and none of the flags A, V, P or T" in rendered
    assert "auxiliary score was 1 to 3" in rendered and "contamination at most 5%" in rendered
    assert "within 5000 bp of a contig end" in rendered and "one of the 2 neighbouring genes" in rendered
    assert "'transpos|integrase'" in rendered and "not evidence of its expression" in rendered
    assert "(CheckV of catalog_quality)" in rendered and "other than F alone" in rendered
    assert "likely bacterial could not be high confidence" not in rendered
    changed = settings(
        "amg_evidence",
        max_contamination=2.5,
        demote_likely_bacterial=True,
        abundance="t.tsv",
        quality_summary="q.tsv",
    )
    rendered = text("amg_evidence", changed, run_config(enabled=["contamination_flags"]))
    assert "contamination at most 2.5%" in rendered and "supplied abundance table" in rendered
    assert "a supplied CheckV quality summary" in rendered
    assert "likely bacterial could not be high confidence" in rendered
    assert "contamination flags of the carrying vOTU" in rendered


def test_contamination_flags_states_both_criteria_and_that_nothing_is_removed():
    rendered = text("contamination_flags", settings("contamination_flags"))
    assert "chromosome score exceeded its virus score" in rendered and "at least 3 ribosomal" in rendered
    assert "'ribosomal protein [LS][0-9]|Ribosomal_[LS]'" in rendered and "kegg_hit or pfam_hits" in rendered
    assert "unresolved rather than false" in rendered and "no vOTU was removed" in rendered
    assert "at least 5 ribosomal" in text(
        "contamination_flags", settings("contamination_flags", min_ribosomal_protein_genes=5)
    )


def test_catalog_quality_names_checkv_with_its_version():
    rendered = text("catalog_quality", settings("catalog_quality"), versions={"checkv": {"1.0.3"}})
    assert "CheckV 1.0.3 (end_to_end)" in rendered and "vOTU representatives" in rendered


def test_viral_diversity_states_matrix_indices_and_permutations():
    rendered = text("viral_diversity", settings("viral_diversity"))
    assert "(default policy)" in rendered and "Shannon index (natural logarithm)" in rendered
    # policy `default` is viral_abundance's default_policy, named from the run's configuration
    with_abundance = run_config(enabled=("viral_abundance", "viral_diversity"))
    assert "(primary policy)" in text("viral_diversity", settings("viral_diversity"), with_abundance)
    assert "999 random sample orders, seed 20240601" in rendered and "0.5, 0.8 and 1" in rendered
    assert "2 axes" in rendered and "no sample grouping" in rendered
    changed = settings("viral_diversity", policy="primary", pcoa_axes=3, accumulation_permutations=99)
    rendered = text("viral_diversity", changed)
    assert "(primary policy)" in rendered and "3 axes" in rendered and "99 random" in rendered
    assert "supplied abundance table" in text(
        "viral_diversity", settings("viral_diversity", abundance="m.tsv")
    )


def test_sample_summary_lists_its_descriptive_tables():
    rendered = text("sample_summary", settings("sample_summary"))
    assert "N50" in rendered and "CheckV quality counts" in rendered


def test_result_summary_states_the_taxonomy_order_and_selected_extensions():
    rendered = text("result_summary", settings("result_summary"))
    assert "at least 95% identity over at least 85%" in rendered and "at least 70% identity" in rendered
    assert "otherwise geNomad" in rendered and "otherwise PhaBOX2" in rendered and "not run" in rendered
    assert "CrisprOpenDB" not in rendered
    extensions = {"imgvr_comparison": True}
    extensions |= {"host_evidence": True, "lifestyle_evidence": True, "taxonomy_composition": True}
    # The thresholds are taxonomy_consensus's (owner decision 2026-12-21), whether or not it runs.
    thresholds = {"imgvr_identity_percent": 90.0, "imgvr_query_coverage_percent": 80.0}
    config = {"modules": {"taxonomy_consensus": {"enabled": False, "parameters": thresholds}}}
    rendered = text("result_summary", settings("result_summary", extensions=extensions), config)
    assert "matching at 90% identity and 80% query coverage" in rendered and "not taken as" in rendered
    # The taxonomy rule follows the same two settings.
    assert "at least 90% identity over at least 80% of the vOTU length" in rendered
    assert "CrisprOpenDB predictions were listed alongside and not counted" in rendered
    assert "PhaBOX2 as a single source" in rendered and "TPM was summed per sample" in rendered


def test_mag_binning_states_reference_binners_and_read_source():
    rendered = text("mag_binning", settings("mag_binning"), run_config(enabled=["qc"]))
    assert "at least 2500 bp from all assemblies" in rendered and "exact-sequence union" in rendered
    assert "Quality-filtered reads" in rendered and "MetaBAT 2" in rendered and "DAS Tool" in rendered
    assert "RefineM" not in rendered
    samplewise = settings(
        "mag_binning",
        method="samplewise",
        focus_sample="S1",
        coverage_samples=["S1", "S2"],
        concoct={"clusters": 40},
        refinem_audit=True,
    )
    rendered = text("mag_binning", samplewise, run_config(enabled=["qc", "host_filter"]))
    assert "assembly of sample S1" in rendered and "samples S1 and S2" in rendered
    assert "40 clusters" in rendered and "no contig was removed" in rendered
    assert "Host-depleted reads" in rendered
    assert "refinem" in module_tools("mag_binning", samplewise)


def test_mag_quality_states_selection_and_marker_quality_thresholds():
    rendered = text("mag_quality", settings("mag_quality"))
    assert "completeness at least 50% and contamination below 10%" in rendered
    assert "at least 90% and contamination below 5%" in rendered and "not MIMAG high quality" in rendered
    assert "at least 70%" in text("mag_quality", settings("mag_quality", completeness=70))


def test_mag_catalog_states_ani_thresholds_and_takes_quality_filters_from_mag_quality():
    rendered = text("mag_catalog", settings("mag_catalog"))
    assert "primary clustering at 90% ANI" in rendered and "secondary clustering at 95% ANI" in rendered
    assert "aligned fraction of at least 30%" in rendered and "GTDB release r232" in rendered
    quality = settings("mag_quality", completeness=70, contamination=5)
    rendered = text("mag_catalog", settings("mag_catalog", taxonomy=False), run_config(mag_quality=quality))
    assert "completeness at least 70% and contamination at most 5%" in rendered and "GTDB" not in rendered


def test_mag_catalog_states_the_drep_quality_filters_actually_used_and_their_source():
    quality = settings("mag_quality", completeness=70, contamination=5)
    rendered = text("mag_catalog", settings("mag_catalog"), run_config(mag_quality=quality))
    assert (
        "completeness at least 70% and contamination at most 5%, both taken from the mag_quality" in rendered
    )
    own = settings("mag_catalog", dereplication={"min_completeness": 80, "max_contamination": 3})
    rendered = text("mag_catalog", own, run_config(mag_quality=quality))
    assert (
        "completeness at least 80% and contamination at most 3%, both set in mag_catalog.dereplication"
        in rendered
    )
    assert "70%" not in rendered
    mixed = settings("mag_catalog", dereplication={"min_completeness": 80, "max_contamination": None})
    rendered = text("mag_catalog", mixed, run_config(mag_quality=quality))
    assert "completeness at least 80% and contamination at most 5%" in rendered
    assert (
        "completeness set in mag_catalog.dereplication and contamination taken from mag_quality" in rendered
    )


def test_mag_abundance_lists_the_coverm_methods():
    rendered = text("mag_abundance", settings("mag_abundance"), run_config(enabled=["host_filter"]))
    assert "relative abundance, mean and covered fraction" in rendered and "host-depleted reads" in rendered
    assert "not a cell count" in rendered
    assert "reporting mean." in text("mag_abundance", settings("mag_abundance", methods=["mean"]))


def test_mag_annotation_states_the_marker_quality_subset_and_selected_tools():
    rendered = text("mag_annotation", settings("mag_annotation"))
    assert "labelled high quality by marker genes" in rendered and "single-genome mode" in rendered
    assert "eggNOG-mapper" in rendered and "KofamScan" not in rendered
    changed = settings("mag_annotation", tools={"eggnog": False, "kofam": True}, databases=["vfdb"])
    rendered = text("mag_annotation", changed)
    assert "KofamScan" in rendered and "against vfdb" in rendered and "identity at least 60%" in rendered
    assert module_tools("mag_annotation", changed) == ["prodigal", "kofamscan", "hmmer", "diamond"]


def test_microbial_profiles_states_each_selected_profiler():
    kraken = settings(
        "microbial_profiles",
        tools={"kraken2": True, "metaphlan": False, "humann": False},
        kraken_confidence=0.2,
        kraken_taxonomy_rank="G",
    )
    rendered = text("microbial_profiles", kraken, run_config(enabled=["qc"]))
    assert "confidence 0.2" in rendered and "rank G" in rendered and "quality-filtered reads" in rendered
    assert "MetaPhlAn" not in rendered
    assert "clade counts of read pairs" in rendered and "total of read pairs as the denominator" in rendered
    humann = settings(
        "microbial_profiles",
        tools={"kraken2": False, "metaphlan": False, "humann": True},
        metaphlan_index="v1",
    )
    assert "mates concatenated" in text("microbial_profiles", humann)
    assert module_tools("microbial_profiles", humann) == ["humann", "metaphlan"]


def test_functional_annotation_states_thresholds_per_selected_search():
    changed = settings("functional_annotation", diamond_databases=["card"], min_identity=40.0)
    rendered = text("functional_annotation", changed)
    assert "against card" in rendered and "identity at least 40%" in rendered
    assert "E-value at most 1e-05" in rendered and "query coverage at least 50%" in rendered
    assert "counted as strict" in rendered and "not evidence of expression" in rendered
    assert "ResFinder" not in rendered and "AMRFinderPlus" not in rendered
    resfinder = settings("functional_annotation", resfinder=True, amrfinder=True)
    supplied = run_config(inputs={"proteins": "p.faa"})
    rendered = text("functional_annotation", resfinder, supplied)
    assert (
        "ResFinder" in rendered
        and "AMRFinderPlus (--plus)" in rendered
        and "supplied protein file" in rendered
    )
    assert module_tools("functional_annotation", resfinder, supplied) == ["amrfinderplus", "blast"]
    assert "not ResFinder gene calls" in rendered
    hmm = text("functional_annotation", settings("functional_annotation", hmm_profiles=["pfam"]))
    assert "E-value at most 10 per sequence and domain" in hmm and "not a family assignment" in hmm
    assert "a reported hit is a similarity hit, not a family assignment" in hmm and "--cut_ga" not in hmm
    gathering = text(
        "functional_annotation",
        settings("functional_annotation", hmm_profiles=["pfam"], hmm_gathering_cutoff=True),
    )
    assert "gathering cutoff (--cut_ga)" in gathering and "E-value at most 10" not in gathering
    assert "meets the profile database's family threshold" in gathering


def test_functional_summary_states_the_mge_rule_and_kegg_counting():
    mge = settings("functional_summary", mge={"enabled": True})
    rendered = text("functional_summary", mge)
    assert "K07483 to K07498 and K14059" in rendered and "KEGG pathways" not in rendered
    kegg = settings("functional_summary", kegg={"enabled": True})
    rendered = text("functional_summary", kegg)
    assert "BRITE" in rendered and "once per category" in rendered and "activity" in rendered


def test_crispr_host_prediction_states_mismatches_and_its_limits():
    rendered = text("crispr_host_prediction", settings("crispr_host_prediction"))
    assert "at most 2 spacer mismatches" in rendered and "levels 1 to 3 assign a genus" in rendered
    assert "not evidence of infection" in rendered and "not linked to this study's MAGs" in rendered
    assert "at most 1 spacer" in text(
        "crispr_host_prediction", settings("crispr_host_prediction", mismatches=1)
    )


def test_a_paragraph_names_the_tool_version_of_its_own_environment(tmp_path):
    # Run 002 of the paper: BLAST+ came in three environments, and the CrisprOpenDB paragraph named all
    # three although its own environment has only 2.17.0. The software table still lists every version.
    run = fake_run(tmp_path)
    record = json.loads((run / "provenance/run.json").read_text())
    record["scientific_identity"]["environments"].update(
        {
            "crispropendb": {"conda": [{"name": "blast", "version": "2.17.0"}], "python_distributions": []},
            "iphop": {"conda": [{"name": "blast", "version": "2.12.0"}], "python_distributions": []},
            "phabox": {"conda": [{"name": "blast", "version": "2.16.0"}], "python_distributions": []},
        }
    )
    (run / "provenance/run.json").write_text(json.dumps(record))
    methods, software, _ = write_methods(run, tmp_path / "out", ROOT)
    crispr = next(
        line for line in methods.read_text().splitlines() if line.startswith("**crispr_host_prediction.**")
    )
    assert "BLAST+ 2.17.0 alignment mode" in crispr
    # A tool the module's environments do not carry keeps the run-wide versions.
    sharing = next(line for line in methods.read_text().splitlines() if line.startswith("**gene_sharing.**"))
    assert "vConTACT3 3.2.4" in sharing
    rows = {row["tool"]: row["version"] for row in csv.DictReader(software.open(), delimiter="\t")}
    assert rows["BLAST+"] == "2.12.0, 2.16.0, 2.17.0"


def test_imgvr_blast_version_comes_from_the_environment_its_rule_uses(tmp_path):
    rules = (ROOT / "modules/viral_annotation/rules.smk").read_text()
    assert f'"imgvr": "{TOOL_ENVIRONMENT["viral_annotation"]["blast"]}"' in rules
    run = fake_run(tmp_path)
    record = json.loads((run / "provenance/run.json").read_text())
    record["scientific_identity"]["environments"].update(
        {
            "catalog": {"conda": [{"name": "blast", "version": "2.17.0"}], "python_distributions": []},
            "phabox": {"conda": [{"name": "blast", "version": "2.16.0"}], "python_distributions": []},
        }
    )
    (run / "provenance/run.json").write_text(json.dumps(record))
    methods, _, _ = write_methods(run, tmp_path / "out", ROOT)
    annotation = next(
        line for line in methods.read_text().splitlines() if line.startswith("**viral_annotation.**")
    )
    assert "BLAST+ 2.17.0 blastn against IMG/VR" in annotation


def test_crispr_methods_report_archived_inputs_and_current_matching():
    parameters = settings("crispr", import_arrays="array-manifest.json")
    rendered = text("crispr", parameters)
    assert "Archived MinCED arrays" in rendered
    assert "assembly SHA-256" in rendered
    assert "matched to the vOTU representatives" in rendered
    assert module_tools("crispr", parameters) == ["blast"]


def test_further_module_paragraphs_state_their_settings():
    assert "pooled unchanged; each genome's SHA-256" in text("mag_collection", settings("mag_collection"))
    assert "Candidate bins" in text("mag_collection", settings("mag_collection", mode="candidates"))
    assert "genus-level predictions were not converted" in text(
        "mag_virus_integration", settings("mag_virus_integration")
    )
    rendered = text("crispr", settings("crispr"))
    assert "at least 3 repeats" in rendered and "at least 95% identity, at most 1 difference " in rendered
    assert (
        "mismatches and gap columns counted together" in rendered and "all but at most one base" in rendered
    )
    assert "Spacers" not in text("crispr", settings("crispr", match_viruses=False))
    assert module_tools("crispr", settings("crispr", match_viruses=False)) == ["minced"]
    rendered = text("defense", settings("defense"))
    assert "Defense and anti-defense systems" in rendered and "not measured activity" in rendered
    assert "MAG protein files" in text("defense", settings("defense", target="mags", antidefense=False))
    rendered = text("microdiversity", settings("microdiversity", min_coverage=10, compare=True))
    assert "minimum coverage of 10" in rendered and "inStrain compare" in rendered
    assert "inStrain compare at the same minimum coverage of 10" in rendered
    refseq = settings("reference_annotation", refseq_viral={"enabled": True, "min_identity": 35})
    rendered = text("reference_annotation", refseq)
    assert "RefSeq viral" in rendered and "identity at least 35%" in rendered and "EnVhogDB" not in rendered
    catalogs = [{"id": "imgvr", "version": "4.1", "fasta": "r.fna"}]
    rendered = text("reference_comparison", settings("reference_comparison", catalogs=catalogs))
    assert "imgvr (4.1)" in rendered and "at least 95% identity over at least 85% of the shorter" in rendered
    assert "not called new" in rendered
    families = [{"family": "terL", "references": "r.faa", "mapping": "m.tsv", "reference_version": "1"}]
    rendered = text("marker_tree", settings("marker_tree", families=families))
    assert (
        "For terL" in rendered and "more than 50% gaps" in rendered and "1000 ultrafast bootstrap" in rendered
    )
    rendered = text("euk_rrna", settings("euk_rrna", classify=True, lca_min_query_coverage=0.6))
    assert "--kingdom fun" in rendered and "at least 60% of the query" in rendered and "98%" in rendered
    assert "query coordinates covered" in rendered and "targets beyond the cap" in rendered
    assert "SILVA" not in text("euk_rrna", settings("euk_rrna"))
