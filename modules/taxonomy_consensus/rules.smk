"""Apply the existing taxonomy priority to saved feature products."""

if CTX.enabled("taxonomy_consensus"):
    _taxonomy_module = REPO / "modules/taxonomy_consensus"
    _taxonomy_settings = CTX.module("taxonomy_consensus")
    _taxonomy_catalog_flag, _taxonomy_catalog = CTX.taxonomy_catalog_input()
    _taxonomy_features, _taxonomy_bindings = CTX.taxonomy_feature_inputs()
    _taxonomy_metadata = (
        CTX.data_path(_taxonomy_settings["imgvr_metadata"])
        if _taxonomy_settings["imgvr_metadata"] and "imgvr_uvig" in _taxonomy_bindings
        else None
    )

    rule taxonomy_consensus:
        input:
            catalog=_taxonomy_catalog,
            features=[item[key] for item in _taxonomy_features.values() for key in ("table", "status")],
            manifest=str(_taxonomy_module / "module.yaml"),
            metadata=[_taxonomy_metadata] if _taxonomy_metadata else [],
        output:
            table=ensure(CTX.result("taxonomy_consensus", "taxonomy.tsv"), non_empty=True),
            status=ensure(CTX.result("taxonomy_consensus", "status.json"), non_empty=True),
        log:
            CTX.log("taxonomy_consensus", "taxonomy.log"),
        benchmark:
            CTX.log("taxonomy_consensus", "taxonomy.benchmark.tsv")
        conda:
            CTX.env("core-python")
        params:
            script=str(_taxonomy_module / "scripts/project.py"),
            catalog_flags=shlex.join((_taxonomy_catalog_flag, _taxonomy_catalog)),
            features=json.dumps(_taxonomy_features),
            bindings=json.dumps(_taxonomy_bindings),
            policy=CTX.taxonomy_policy(),
            identity=_taxonomy_settings["imgvr_identity_percent"],
            coverage=_taxonomy_settings["imgvr_query_coverage_percent"],
            metadata=shlex.join(("--imgvr-metadata", _taxonomy_metadata)) if _taxonomy_metadata else "",
        shell:
            "python {params.script:q} {params.catalog_flags} --features {params.features:q} "
            "--bindings {params.bindings:q} --policy {params.policy:q} --identity {params.identity:q} "
            "--coverage {params.coverage:q} {params.metadata} --manifest {input.manifest:q} "
            "--table {output.table:q} --status {output.status:q} > {log:q} 2>&1"

    CTX.targets.extend(list(rules.taxonomy_consensus.output))
