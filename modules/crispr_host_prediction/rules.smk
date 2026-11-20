"""CrisprOpenDB host prediction for the viral catalog sequences (independent public-spacer evidence)."""

if CTX.enabled("crispr_host_prediction"):
    _crispr = CTX.module("crispr_host_prediction")
    if not _crispr["cli"]:
        raise ConfigError("crispr_host_prediction.cli must name CL_Interface.py in a CrisprOpenDB checkout")
    _crispr_cli = CTX.data_path(_crispr["cli"])
    _crispr_db = CTX.db("crispropendb")
    _crispr_catalog = CTX.catalog()
    _crispr_script = str(CTX.repo / "modules/crispr_host_prediction/scripts/crispropendb.py")
    CTX.env("crispropendb")
    CTX.env("core-python")
    CTX.targets.extend(
        [
            CTX.result("crispr_host_prediction", "status.json"),
            CTX.result("crispr_host_prediction", "host_evidence.tsv"),
        ]
    )

    rule crispr_host_run:
        input:
            catalog=_crispr_catalog,
            cli=_crispr_cli,
        output:
            stdout=CTX.result("crispr_host_prediction", "native", "stdout.txt"),
            stderr=CTX.result("crispr_host_prediction", "native", "stderr.txt"),
            provenance=CTX.result("crispr_host_prediction", "native", "inputs.json"),
        log:
            CTX.log("crispr_host_prediction", "run.log"),
        benchmark:
            CTX.log("crispr_host_prediction", "run.benchmark.tsv")
        conda:
            CTX.env("crispropendb")
        threads: 16
        resources:
            mem_mb=32000,
            runtime=1440,
        params:
            script=_crispr_script,
            database=_crispr_db,
            work=CTX.work("crispr_host_prediction"),
            mismatches=_crispr["mismatches"],
        shell:
            'mkdir -p "$(dirname {log:q})" && '
            "python {params.script:q} run --catalog {input.catalog:q} --cli {input.cli:q} "
            "--sqlite {params.database:q}/CrisprOpenDB.sqlite --blast-db {params.database:q}/SpacersDB "
            "--work {params.work:q} --mismatches {params.mismatches} --threads {threads} "
            "--stdout {output.stdout:q} --stderr {output.stderr:q} "
            "--provenance {output.provenance:q} > {log:q} 2>&1"

    rule crispr_host_evidence:
        input:
            catalog=_crispr_catalog,
            stdout=CTX.result("crispr_host_prediction", "native", "stdout.txt"),
            stderr=CTX.result("crispr_host_prediction", "native", "stderr.txt"),
            provenance=CTX.result("crispr_host_prediction", "native", "inputs.json"),
        output:
            evidence=CTX.result("crispr_host_prediction", "host_evidence.tsv"),
            status=CTX.result("crispr_host_prediction", "status.json"),
        log:
            CTX.log("crispr_host_prediction", "evidence.log"),
        benchmark:
            CTX.log("crispr_host_prediction", "evidence.benchmark.tsv")
        conda:
            CTX.env("core-python")
        threads: 1
        resources:
            mem_mb=4000,
            runtime=60,
        params:
            script=_crispr_script,
        shell:
            'mkdir -p "$(dirname {log:q})" && '
            "python {params.script:q} parse --catalog {input.catalog:q} --stdout {input.stdout:q} "
            "--stderr {input.stderr:q} --provenance {input.provenance:q} "
            "--evidence {output.evidence:q} --status {output.status:q} > {log:q} 2>&1"

    rule publish_crispr_host_products:
        input:
            catalog=_crispr_catalog,
            source=rules.crispr_host_evidence.output.evidence,
            status=rules.crispr_host_evidence.output.status,
        output:
            table=CTX.result("crispr_host_prediction", "products", "features.tsv"),
            status=CTX.result("crispr_host_prediction", "products", "features.status.json"),
            links=CTX.result("crispr_host_prediction", "products", "host_links.tsv"),
            links_status=CTX.result("crispr_host_prediction", "products", "host_links.status.json"),
        log:
            CTX.log("crispr_host_prediction", "products.log"),
        benchmark:
            CTX.log("crispr_host_prediction", "products.benchmark.tsv")
        conda:
            CTX.env("core-python")
        threads: 1
        resources:
            mem_mb=1024,
            runtime=15,
        params:
            script=str(REPO / "modules/crispr_host_prediction/scripts/products.py"),
        shell:
            "python {params.script:q} --catalog {input.catalog:q} --source {input.source:q} "
            "--source-status {input.status:q} --table {output.table:q} --status {output.status:q} "
            "--links {output.links:q} --links-status {output.links_status:q} > {log:q} 2>&1"

    CTX.targets.extend(list(rules.publish_crispr_host_products.output))
