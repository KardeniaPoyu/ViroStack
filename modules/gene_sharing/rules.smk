"""Native vConTACT3 3.2.4 prokaryotic RefSeq v232 gene-sharing protocol."""

if CTX.enabled("gene_sharing"):
    VC_SETTINGS = CTX.module("gene_sharing")
    VC_CATALOG = CTX.catalog()
    VC_DATABASE = CTX.db("vcontact3")
    if str(CTX.databases["vcontact3"].get("version")) != "232":
        raise ValueError("gene_sharing requires databases.vcontact3.version: 232")
    VC_PARQUET_REL = Path(VC_SETTINGS["reference_parquet"])
    if VC_PARQUET_REL.is_absolute() or ".." in VC_PARQUET_REL.parts:
        raise ValueError("gene_sharing.reference_parquet must be inside the vcontact3 database")
    VC_PARQUET = str(Path(VC_DATABASE) / VC_PARQUET_REL)
    VC_IDS = CTX.work("gene_sharing", "reference_ids.txt")
    VC_NATIVE = CTX.work("gene_sharing", "native")
    VC_ACCEPTED = CTX.work("gene_sharing", "accepted")
    VC_RECEIPT = CTX.work("gene_sharing", "input.json")
    VC_LOG = CTX.log("gene_sharing", "shared", "vcontact3-native.log")
    VC_PRODUCT_SCRIPT = str(CTX.repo / "modules/gene_sharing/scripts/vcontact3_products.py")

    rule gene_sharing_references:
        input:
            VC_PARQUET,
        output:
            VC_IDS,
        log:
            CTX.log("gene_sharing", "shared", "references.log"),
        benchmark:
            CTX.log("gene_sharing", "shared", "references.benchmark.tsv")
        conda:
            CTX.env("vcontact3")
        params:
            script=str(CTX.repo / "modules/gene_sharing/scripts/prepare_references.py"),
        shell:
            "python {params.script:q} {input:q} {output:q} > {log:q} 2>&1"

    rule gene_sharing_run:
        input:
            catalog=VC_CATALOG,
            references=VC_IDS,
        output:
            native=directory(VC_NATIVE),
            accepted=f"{VC_ACCEPTED}/vcontact3_accepted.json",
            receipt=VC_RECEIPT,
        log:
            CTX.log("gene_sharing", "shared", "run.log"),
        benchmark:
            CTX.log("gene_sharing", "shared", "run.benchmark.tsv")
        conda:
            CTX.env("vcontact3")
        threads: 32
        resources:
            mem_mb=128000,
            runtime=2880,
            sample_slots=1,
        params:
            script=str(CTX.repo / "modules/gene_sharing/scripts/run_vcontact3.py"),
            database=VC_DATABASE,
            native_log=VC_LOG,
            accepted=VC_ACCEPTED,
        shell:
            "python {params.script:q} --catalog {input.catalog:q} --references {input.references:q} --database {params.database:q} --native {output.native:q} --accepted {params.accepted:q} --input-receipt {output.receipt:q} --log {params.native_log:q} --threads {threads} > {log:q} 2>&1"

    rule gene_sharing_summary:
        input:
            catalog=VC_CATALOG,
            native=VC_NATIVE,
            receipt=f"{VC_ACCEPTED}/vcontact3_accepted.json",
            references=VC_IDS,
        output:
            files=expand(
                CTX.result("gene_sharing", "summary", "{name}"),
                name=[
                    "query_assignments.tsv",
                    "reference_assignments.tsv",
                    "prediction_evidence.tsv",
                    "summary.json",
                ],
            ),
        log:
            CTX.log("gene_sharing", "shared", "summary.log"),
        benchmark:
            CTX.log("gene_sharing", "shared", "summary.benchmark.tsv")
        conda:
            CTX.env("core-python")
        params:
            script=VC_PRODUCT_SCRIPT,
            out=CTX.result("gene_sharing", "summary"),
        shell:
            "python {params.script:q} summarize --catalog {input.catalog:q} --native {input.native:q} --manifest {input.receipt:q} --references {input.references:q} --output {params.out:q} > {log:q} 2>&1"

    CTX.targets.extend(list(rules.gene_sharing_summary.output.files))
