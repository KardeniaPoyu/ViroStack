"""Independent MAG construction, quality, catalog, abundance and annotation."""

import json
from pathlib import Path

MAG_MODULES = ("mag_binning", "mag_quality", "mag_catalog", "mag_abundance", "mag_annotation")
if any(CTX.enabled(m) for m in MAG_MODULES):
    MAG_ROOT = CTX.work("mag")
    MAG_CONFIG = CTX.work("mag", "effective.json")
    MAG_SCRIPT = CTX.script("mag/operations.py")
    MAG_PARAMETERS = {}
    for module in MAG_MODULES:
        if CTX.enabled(module):
            MAG_PARAMETERS.update(CTX.module(module))
    # Shared stage parameters are owned by one module template each; they are needed by
    # every MAG stage even when the owning module is not enabled.
    for _owner, _names in (
        ("mag_binning", ("id_prefix", "min_contig_bp")),
        ("mag_quality", ("completeness", "contamination", "hq_completeness", "hq_contamination")),
        ("mag_catalog", ("primary_ani", "secondary_ani", "aligned_fraction", "gtdb_release")),
    ):
        for _name in _names:
            MAG_PARAMETERS[_name] = CTX.module(_owner)[_name]
    # dRep's -comp/-con: mag_catalog.dereplication when set, otherwise mag_quality's thresholds
    # (null, the default). Only explicit values enter effective.json, so default plans are unchanged.
    MAG_PARAMETERS.pop("dereplication", None)
    _drep = CTX.module("mag_catalog").get("dereplication") or {}
    if not isinstance(_drep, dict) or set(_drep) - {"min_completeness", "max_contamination"}:
        raise ValueError(
            "modules.mag_catalog.dereplication accepts only min_completeness and max_contamination"
        )
    _drep = {k: v for k, v in _drep.items() if v is not None}
    for _name, _value in _drep.items():
        if isinstance(_value, bool) or not isinstance(_value, (int, float)) or not 0 <= _value <= 100:
            raise ValueError(
                f"modules.mag_catalog.dereplication.{_name} must be a percentage from 0 to 100, "
                f"or null to use mag_quality's threshold (got {_value!r})"
            )
    if _drep:
        MAG_PARAMETERS["dereplication"] = _drep
    MAG_PARAMETERS["refinem_audit"] = (
        CTX.enabled("mag_binning") and CTX.module("mag_binning")["refinem_audit"]
    )

    MAG_QUALITY_SOURCE = CTX.module("mag_quality")["source"] if CTX.enabled("mag_quality") else "auto"
    MAG_COLLECTION_MODE = CTX.module("mag_collection")["mode"] if CTX.enabled("mag_collection") else None
    if MAG_QUALITY_SOURCE not in ("auto", "collection"):
        raise ValueError("mag_quality.source must be auto or collection")
    MAG_CANDIDATES = CTX.work("mag", "dastool", "bins") if CTX.enabled("mag_binning") else None
    if MAG_QUALITY_SOURCE == "collection":
        if MAG_COLLECTION_MODE != "candidates":
            raise ValueError("mag_quality.source=collection requires mag_collection candidates mode")
        if (
            CTX.enabled("mag_binning")
            or CTX.module("mag_quality").get("genomes")
            or CTX.config.get("inputs", {}).get("mags")
        ):
            raise ValueError("Conflicting MAG quality sources")
        MAG_CANDIDATES = CTX.result("mag_collection", "genomes")
    elif CTX.enabled("mag_quality") and MAG_COLLECTION_MODE == "candidates":
        raise ValueError("Select mag_quality.source=collection for the candidate collection")
    if CTX.enabled("mag_quality") and not MAG_CANDIDATES:
        MAG_EXTERNAL_CANDIDATES = mag_external_genomes("mag_quality")
        MAG_CANDIDATES = CTX.work("mag", "imported_candidates", "genomes")
    MAG_SELECTED = CTX.work("mag", "select", "bins") if CTX.enabled("mag_quality") else None
    MAG_QUALITY = CTX.result("mag_quality", "quality.tsv") if CTX.enabled("mag_quality") else None
    MAG_CATALOG_SOURCE = CTX.module("mag_catalog")["source"] if CTX.enabled("mag_catalog") else "auto"
    if MAG_CATALOG_SOURCE not in ("auto", "collection"):
        raise ValueError("mag_catalog.source must be auto or collection")
    if CTX.enabled("mag_catalog") and CTX.enabled("mag_collection") and MAG_CATALOG_SOURCE != "collection":
        if not (MAG_COLLECTION_MODE == "candidates" and MAG_QUALITY_SOURCE == "collection"):
            raise ValueError("Explicitly select mag_catalog.source=collection or disable mag_collection")
    if MAG_CATALOG_SOURCE == "collection":
        if MAG_COLLECTION_MODE != "selected":
            raise ValueError("mag_catalog.source=collection requires mag_collection selected mode")
        if (
            CTX.enabled("mag_quality")
            or CTX.module("mag_catalog").get("genomes")
            or CTX.module("mag_catalog").get("quality_table")
            or CTX.config.get("inputs", {}).get("mags")
        ):
            raise ValueError(
                "Conflicting MAG catalog sources; collection cannot be combined with quality or external genomes"
            )
        MAG_SELECTED = CTX.result("mag_collection", "genomes")
        MAG_QUALITY = CTX.result("mag_collection", "quality.tsv")
    if (
        CTX.enabled("mag_catalog")
        and MAG_COLLECTION_MODE == "candidates"
        and MAG_QUALITY_SOURCE == "collection"
    ):
        if (
            CTX.module("mag_catalog").get("genomes")
            or CTX.module("mag_catalog").get("quality_table")
            or CTX.config.get("inputs", {}).get("mags")
        ):
            raise ValueError("Conflicting MAG catalog sources")
    if CTX.enabled("mag_catalog") and not MAG_SELECTED:
        MAG_EXTERNAL_SELECTED = mag_external_genomes("mag_catalog")
        MAG_SELECTED = CTX.work("mag", "imported_selected", "genomes")
        value = CTX.module("mag_catalog").get("quality_table")
        if not value:
            raise ValueError("modules.mag_catalog.quality_table is required when mag_quality is disabled")
        MAG_QUALITY = CTX.data_path(value)
    MAG_REPRESENTATIVES = (
        CTX.mags()
        if any(CTX.enabled(m) for m in ("mag_catalog", "mag_abundance", "mag_annotation"))
        else None
    )
    if CTX.enabled("mag_annotation") and not MAG_QUALITY:
        value = CTX.module("mag_annotation").get("quality_table")
        if not value:
            raise ValueError("modules.mag_annotation.quality_table is required when mag_quality is disabled")
        MAG_QUALITY = CTX.data_path(value)

    if CTX.enabled("mag_binning"):
        MAG_METHOD = CTX.module("mag_binning")["method"]
        if MAG_METHOD not in ("exact_union", "samplewise"):
            raise ValueError("mag_binning.method must be exact_union or samplewise")
        MAG_FOCUS = CTX.module("mag_binning").get("focus_sample") if MAG_METHOD == "samplewise" else None
        MAG_COVERAGE = CTX.module("mag_binning")["coverage_samples"] if MAG_FOCUS else list(CTX.samples)
        if MAG_METHOD == "samplewise" and (
            not MAG_FOCUS
            or MAG_FOCUS not in CTX.samples
            or not MAG_COVERAGE
            or len(set(MAG_COVERAGE)) != len(MAG_COVERAGE)
            or not set(MAG_COVERAGE) <= set(CTX.samples)
            or MAG_FOCUS not in MAG_COVERAGE
        ):
            raise ValueError(
                "samplewise requires a known focus_sample and unique coverage_samples including focus"
            )
        if CTX.module("mag_binning")["binners"] != ["metabat2", "concoct", "maxbin2"]:
            raise ValueError(
                "The retained DAS Tool protocol requires metabat2, concoct and maxbin2 in that order"
            )
        if not CTX.samples:
            raise ValueError("mag_binning requires samples with assemblies and paired reads")
        MAG_READS = {s: list(CTX.reads(s)) for s in CTX.samples}
        MAG_ASSEMBLIES = {s: CTX.contigs(s) for s in ([MAG_FOCUS] if MAG_FOCUS else CTX.samples)}
    else:
        MAG_READS = {s: list(CTX.reads(s)) for s in CTX.samples} if CTX.enabled("mag_abundance") else {}
        MAG_ASSEMBLIES = {}
        MAG_FOCUS = None
        MAG_COVERAGE = []
    if CTX.enabled("mag_quality"):
        MAG_PARAMETERS["checkm2_database"] = CTX.db("checkm2")
        MAG_PARAMETERS["gunc_database"] = CTX.db("gunc")
    if CTX.enabled("mag_catalog") and CTX.module("mag_catalog")["taxonomy"]:
        MAG_PARAMETERS["gtdb_database"] = CTX.db("gtdb")
    MAG_ANNOTATION_TOOLS = (
        CTX.module("mag_annotation")["tools"]
        if CTX.enabled("mag_annotation")
        else {"eggnog": False, "kofam": False}
    )
    if MAG_ANNOTATION_TOOLS["eggnog"]:
        MAG_PARAMETERS["eggnog_database"] = CTX.db("eggnog")
    if MAG_ANNOTATION_TOOLS["kofam"]:
        MAG_PARAMETERS["kofam_profiles"] = CTX.db("kofam_profiles")
        MAG_PARAMETERS["kofam_ko_list"] = CTX.db("kofam_ko_list")
    MAG_PANELS = CTX.module("mag_annotation")["databases"] if CTX.enabled("mag_annotation") else []
    MAG_PARAMETERS["functional_databases"] = [
        {"id": k, "path": CTX.db(k), "enabled": True} for k in MAG_PANELS
    ]

    # Writes the MAG module's effective inputs from controller state; runs in the controller, no tool env.
    MAG_CONFIG_PAYLOAD = json.dumps(
        {
            "parameters": MAG_PARAMETERS,
            "samples": CTX.samples,
            "reads": MAG_READS,
            "assemblies": MAG_ASSEMBLIES,
            "focus_sample": MAG_FOCUS,
            "coverage_samples": MAG_COVERAGE,
            "candidates_genomes": MAG_CANDIDATES,
            "selected_genomes": MAG_SELECTED,
            "representatives_genomes": MAG_REPRESENTATIVES,
            "quality_table": MAG_QUALITY,
            "genome_info": CTX.work("mag", "genomeInfo.csv"),
        },
        indent=2,
    )

    rule mag_effective_configuration:
        output:
            config=MAG_CONFIG,
        log:
            CTX.log("mag", "shared", "effective_configuration.log"),
        benchmark:
            CTX.log("mag", "shared", "effective_configuration.benchmark.tsv")
        localrule: True
        conda:
            CTX.env("core-python")
        params:
            payload=MAG_CONFIG_PAYLOAD,
        shell:
            "printf '%s\\n' {params.payload:q} > {output.config:q} 2> {log:q}"
