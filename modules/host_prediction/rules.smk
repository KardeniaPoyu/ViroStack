"""Host prediction is an independent module, never an implicit MAG deliverable."""

if CTX.enabled("host_prediction"):
    HOST_SETTINGS = CTX.module("host_prediction")
    HOST_MODE = HOST_SETTINGS["mode"]
    if HOST_MODE not in ("default", "custom", "both"):
        raise ValueError("host_prediction.mode must be default, custom or both")
    HOST_SCRIPT = str(CTX.repo / "modules/host_prediction/scripts/iphop.py")
    HOST_QUERY = CTX.catalog()
    HOST_DATABASE = CTX.db("iphop")
    HOST_CUSTOM_RECORD = None
    if HOST_MODE in ("custom", "both"):
        HOST_GENOMES = CTX.mags()
        HOST_DATABASE_MANIFEST = CTX.databases["iphop"].get("manifest")
        if not HOST_DATABASE_MANIFEST:
            raise ValueError("Custom host prediction requires databases.iphop.manifest")
        if HOST_SETTINGS.get("build_trees"):
            if not all(HOST_SETTINGS.get(k) for k in ("taxonomy", "gtdb_release", "compatibility_evidence")):
                raise ValueError(
                    "Building host trees requires taxonomy, gtdb_release and compatibility_evidence"
                )
            HOST_TAXONOMY = CTX.data_path(HOST_SETTINGS["taxonomy"])
            HOST_COMPATIBILITY = CTX.data_path(HOST_SETTINGS["compatibility_evidence"])
            HOST_GTDB = CTX.db("gtdb")
            HOST_GTDB_MANIFEST = CTX.databases["gtdb"].get("manifest")
            if not HOST_GTDB_MANIFEST:
                raise ValueError("Building host trees requires databases.gtdb.manifest")
            HOST_TREES = CTX.work("host_prediction", "trees")
            HOST_TREE_MANIFEST = CTX.work("host_prediction", "tree_manifest.json")
            # A GTDB-Tk version reads only the reference data releases upstream lists for it
            # (ecogenomics.github.io/GTDBTk/installing): r226 needs 2.4.1 to 2.6.1, r232 2.7.0 or later.
            HOST_GTDBTK_ENVS = {"r226": "gtdbtk_r226", "r232": "gtdbtk"}
            HOST_GTDB_RELEASE = HOST_SETTINGS["gtdb_release"]
            if HOST_GTDB_RELEASE not in HOST_GTDBTK_ENVS:
                raise ValueError(
                    f"host_prediction.gtdb_release {HOST_GTDB_RELEASE!r} has no GTDB-Tk environment; "
                    "building host trees supports " + ", ".join(sorted(HOST_GTDBTK_ENVS))
                )

            rule host_build_trees:
                input:
                    genomes=HOST_GENOMES,
                    taxonomy=HOST_TAXONOMY,
                    evidence=HOST_COMPATIBILITY,
                    database_manifest=HOST_DATABASE_MANIFEST,
                    gtdb_manifest=HOST_GTDB_MANIFEST,
                output:
                    trees=directory(HOST_TREES),
                    manifest=HOST_TREE_MANIFEST,
                log:
                    CTX.log("host_prediction", "shared", "trees.log"),
                benchmark:
                    CTX.log("host_prediction", "shared", "trees.benchmark.tsv")
                conda:
                    CTX.env(HOST_GTDBTK_ENVS[HOST_GTDB_RELEASE])
                threads: 8
                resources:
                    mem_mb=64000,
                    runtime=2880,
                    sample_slots=1,
                params:
                    script=CTX.script("host/build_trees.py"),
                    database=HOST_GTDB,
                    release=HOST_GTDB_RELEASE,
                    # Whole options or nothing: Snakemake renders an empty {x:q} as nothing, not ''.
                    bacteria=(
                        shlex.join(["--bacteria-outgroup", HOST_SETTINGS["bacteria_outgroup"]])
                        if HOST_SETTINGS.get("bacteria_outgroup")
                        else ""
                    ),
                    archaea=(
                        shlex.join(["--archaea-outgroup", HOST_SETTINGS["archaea_outgroup"]])
                        if HOST_SETTINGS.get("archaea_outgroup")
                        else ""
                    ),
                shell:
                    "python {params.script:q} --genomes {input.genomes:q} --taxonomy {input.taxonomy:q} --compatibility {input.evidence:q} --database-manifest {input.database_manifest:q} --gtdb-manifest {input.gtdb_manifest:q} --database {params.database:q} --release {params.release:q} {params.bacteria} {params.archaea} --out {output.trees:q} --manifest {output.manifest:q} --threads {threads} > {log:q} 2>&1"

        else:
            if not HOST_SETTINGS.get("gtdb_trees") or not HOST_SETTINGS.get("tree_manifest"):
                raise ValueError(
                    "Custom host prediction requires explicit compatible gtdb_trees and tree_manifest"
                )
            HOST_TREES = CTX.data_path(HOST_SETTINGS["gtdb_trees"])
            HOST_TREE_MANIFEST = CTX.data_path(HOST_SETTINGS["tree_manifest"])
        HOST_CUSTOM_RECORD = CTX.result("host_prediction", "custom", "custom_database.json")

        rule host_custom_database:
            input:
                genomes=HOST_GENOMES,
                trees=HOST_TREES,
                tree_manifest=HOST_TREE_MANIFEST,
                database_manifest=HOST_DATABASE_MANIFEST,
            output:
                record=HOST_CUSTOM_RECORD,
                database=directory(CTX.result("host_prediction", "custom", "database")),
            log:
                CTX.log("host_prediction", "shared", "custom-database.log"),
            benchmark:
                CTX.log("host_prediction", "shared", "custom-database.benchmark.tsv")
            conda:
                CTX.env("iphop")
            threads: 8
            resources:
                mem_mb=64000,
                runtime=1440,
                sample_slots=1,
            params:
                script=HOST_SCRIPT,
                database=HOST_DATABASE,
                out=CTX.result("host_prediction", "custom"),
            shell:
                "python {params.script:q} custom --genomes {input.genomes:q} --trees {input.trees:q} --tree-manifest {input.tree_manifest:q} --database-manifest {input.database_manifest:q} --database {params.database:q} --out {params.out:q} --threads {threads} > {log:q} 2>&1"

    rule host_prediction:
        input:
            query=HOST_QUERY,
            custom=(
                [HOST_CUSTOM_RECORD, rules.host_custom_database.output.database]
                if HOST_MODE == "custom"
                else []
            ),
        output:
            record=CTX.result("host_prediction", "prediction", "predictions.json"),
            native=directory(CTX.result("host_prediction", "prediction", "native")),
        log:
            CTX.log("host_prediction", "shared", "iphop.log"),
        benchmark:
            CTX.log("host_prediction", "shared", "iphop.benchmark.tsv")
        conda:
            CTX.env("iphop")
        threads: 8
        resources:
            mem_mb=64000,
            runtime=1440,
            sample_slots=1,
        params:
            script=HOST_SCRIPT,
            database=HOST_DATABASE,
            out=CTX.result("host_prediction", "prediction"),
            # iPHoP's working files, outside the outputs so a failed job keeps them for the next attempt
            work=CTX.work("host_prediction", "prediction"),
            custom=f"--custom-record {shlex.quote(HOST_CUSTOM_RECORD)}" if HOST_MODE == "custom" else "",
        shell:
            "python {params.script:q} predict --query {input.query:q} --database {params.database:q} --out {params.out:q} --work {params.work:q} --threads {threads} {params.custom} > {log:q} 2>&1"

    CTX.targets.extend(list(rules.host_prediction.output))
    if HOST_MODE == "both":

        rule host_prediction_custom:
            input:
                query=HOST_QUERY,
                record=HOST_CUSTOM_RECORD,
                db=rules.host_custom_database.output.database,
            output:
                record=CTX.result("host_prediction", "custom_prediction", "predictions.json"),
                native=directory(CTX.result("host_prediction", "custom_prediction", "native")),
            log:
                CTX.log("host_prediction", "shared", "iphop-custom.log"),
            benchmark:
                CTX.log("host_prediction", "shared", "iphop-custom.benchmark.tsv")
            conda:
                CTX.env("iphop")
            threads: 8
            resources:
                mem_mb=64000,
                runtime=1440,
                sample_slots=1,
            params:
                script=HOST_SCRIPT,
                database=HOST_DATABASE,
                out=CTX.result("host_prediction", "custom_prediction"),
                work=CTX.work("host_prediction", "custom_prediction"),
            shell:
                "python {params.script:q} predict --query {input.query:q} --database {params.database:q} --out {params.out:q} --work {params.work:q} --threads {threads} --custom-record {input.record:q} > {log:q} 2>&1"

    CTX.targets.extend(selected_outputs({"host_prediction_custom": HOST_MODE == "both"}))
    if HOST_SETTINGS["tool_evidence"]:
        HOST_EVIDENCE_MODES = (
            ["prediction", "custom_prediction"] if HOST_MODE == "both" else ["prediction"]
        )
        CTX.targets.extend(
            expand(
                CTX.result("host_prediction", "{prediction}", "iphop_tool_evidence.tsv"),
                prediction=HOST_EVIDENCE_MODES,
            )
        )
        CTX.targets.extend(
            expand(
                CTX.result("host_prediction", "{prediction}", "iphop_tool_evidence_provenance.json"),
                prediction=HOST_EVIDENCE_MODES,
            )
        )

        rule host_tool_evidence:
            input:
                native=CTX.result("host_prediction", "{prediction}", "native"),
                record=CTX.result("host_prediction", "{prediction}", "predictions.json"),
            output:
                table=CTX.result("host_prediction", "{prediction}", "iphop_tool_evidence.tsv"),
                provenance=CTX.result(
                    "host_prediction", "{prediction}", "iphop_tool_evidence_provenance.json"
                ),
            log:
                CTX.log("host_prediction", "{prediction}", "tool-evidence.log"),
            benchmark:
                CTX.log("host_prediction", "{prediction}", "tool-evidence.benchmark.tsv")
            wildcard_constraints:
                prediction="|".join(HOST_EVIDENCE_MODES),
            conda:
                CTX.env("core-python")
            params:
                script=CTX.script("host/tool_evidence.py"),
            shell:
                "python {params.script:q} --native {input.native:q} --record {input.record:q} --output {output.table:q} --provenance {output.provenance:q} > {log:q} 2>&1"


if CTX.enabled("host_prediction"):
    import json

    _host_records = []
    if HOST_MODE in ("default", "both"):
        _host_records.append(
            [
                "default",
                CTX.result("host_prediction", "prediction", "native"),
                CTX.result("host_prediction", "prediction", "predictions.json"),
            ]
        )
    if HOST_MODE in ("custom", "both"):
        _host_prediction_dir = "custom_prediction" if HOST_MODE == "both" else "prediction"
        _host_records.append(
            [
                "custom",
                CTX.result("host_prediction", _host_prediction_dir, "native"),
                CTX.result("host_prediction", _host_prediction_dir, "predictions.json"),
            ]
        )

    rule host_evidence_long:
        input:
            [p for _, native, record in _host_records for p in (native, record)],
        output:
            table=CTX.result("host_prediction", "virus_host_evidence.tsv"),
            provenance=CTX.result("host_prediction", "virus_host_evidence.provenance.json"),
        log:
            CTX.log("host_prediction", "shared", "host-long.log"),
        benchmark:
            CTX.log("host_prediction", "shared", "host-long.benchmark.tsv")
        conda:
            CTX.env("core-python")
        params:
            script=CTX.script("integration/mag_deliver.py"),
            inputs=json.dumps({"records": _host_records}),
        shell:
            "python {params.script:q} hosts --inputs {params.inputs:q} --output {output.table:q} --provenance {output.provenance:q} > {log:q} 2>&1"

    CTX.targets.extend(list(rules.host_evidence_long.output))

    rule publish_host_prediction_products:
        input:
            catalog=HOST_QUERY,
            record=rules.host_prediction.output.record,
            native=rules.host_prediction.output.native,
            source=rules.host_evidence_long.output.table,
        output:
            table=CTX.result("host_prediction", "products", "features.tsv"),
            status=CTX.result("host_prediction", "products", "features.status.json"),
            links=CTX.result("host_prediction", "products", "host_links.tsv"),
            links_status=CTX.result("host_prediction", "products", "host_links.status.json"),
        log:
            CTX.log("host_prediction", "shared", "products.log"),
        benchmark:
            CTX.log("host_prediction", "shared", "products.benchmark.tsv")
        conda:
            CTX.env("core-python")
        threads: 1
        resources:
            mem_mb=1024,
            runtime=15,
        params:
            script=str(REPO / "modules/host_prediction/scripts/products.py"),
        shell:
            "python {params.script:q} --catalog {input.catalog:q} --record {input.record:q} --source {input.source:q} "
            "--table {output.table:q} --status {output.status:q} --links {output.links:q} "
            "--links-status {output.links_status:q} > {log:q} 2>&1"

    CTX.targets.extend(list(rules.publish_host_prediction_products.output))
