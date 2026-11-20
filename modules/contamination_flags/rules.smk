"""Per-vOTU likely-bacterial / plasmid-like flags from geNomAD scores and ribosomal-protein genes."""

if CTX.enabled("contamination_flags"):
    CONTAMINATION_SETTINGS = CTX.module("contamination_flags")
    CONTAMINATION_MINIMUM, CONTAMINATION_COLUMNS, CONTAMINATION_PATTERN = CTX.contamination_settings(
        CONTAMINATION_SETTINGS
    )
    CONTAMINATION_GENOMAD = CTX.contamination_genomad(CONTAMINATION_SETTINGS)
    CONTAMINATION_DRAMV = CTX.dramv_annotations() if CTX.dramv_native() is not None else None
    if CONTAMINATION_GENOMAD is None and CONTAMINATION_DRAMV is None:
        raise ValueError(
            "contamination_flags needs geNomAD (viral_annotation or genomad_classification) "
            "or a DRAM-v table; with neither, no criterion can be evaluated"
        )

    rule contamination_flags:
        input:
            catalog=CTX.catalog(),
            genomad=[CONTAMINATION_GENOMAD] if CONTAMINATION_GENOMAD else [],
            dramv=[CONTAMINATION_DRAMV] if CONTAMINATION_DRAMV else [],
        output:
            flags=CTX.result("contamination_flags", "votu_flags.tsv"),
            status=CTX.result("contamination_flags", "status.json"),
        log:
            CTX.log("contamination_flags", "shared", "flags.log"),
        benchmark:
            CTX.log("contamination_flags", "shared", "flags.benchmark.tsv")
        conda:
            CTX.env("core-python")
        threads: 1
        resources:
            mem_mb=4000,
            runtime=60,
        params:
            script=str(CTX.repo / "modules/contamination_flags/scripts/flags.py"),
            genomad=CONTAMINATION_GENOMAD or "",
            dramv=CONTAMINATION_DRAMV or "",
            minimum=CONTAMINATION_MINIMUM,
            pattern=CONTAMINATION_PATTERN,
            columns=CONTAMINATION_COLUMNS,
            outdir=CTX.result("contamination_flags"),
        shell:
            "python {params.script:q} "
            "--catalog {input.catalog:q} "
            "--genomad={params.genomad:q} "
            "--dramv={params.dramv:q} "
            "--min-ribosomal-genes {params.minimum} "
            "--ribosomal-pattern {params.pattern:q} "
            "--ribosomal-columns {params.columns:q} "
            "--outdir {params.outdir:q} "
            "> {log:q} 2>&1"

    CTX.targets.extend(list(rules.contamination_flags.output))

    rule publish_contamination_features:
        input:
            catalog=CTX.catalog(),
            source=rules.contamination_flags.output.flags,
            status=rules.contamination_flags.output.status,
        output:
            table=CTX.result("contamination_flags", "products", "flags.tsv"),
            status=CTX.result("contamination_flags", "products", "flags.status.json"),
        log:
            CTX.log("contamination_flags", "shared", "features.log"),
        benchmark:
            CTX.log("contamination_flags", "shared", "features.benchmark.tsv")
        conda:
            CTX.env("core-python")
        threads: 1
        resources:
            mem_mb=1024,
            runtime=15,
        params:
            script=str(REPO / "modules/contamination_flags/scripts/products.py"),
        shell:
            "python {params.script:q} --catalog {input.catalog:q} --source {input.source:q} "
            "--source-status {input.status:q} --table {output.table:q} "
            "--status {output.status:q} > {log:q} 2>&1"

    CTX.targets.extend(list(rules.publish_contamination_features.output))
