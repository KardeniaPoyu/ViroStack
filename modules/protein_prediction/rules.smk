"""Publish the observed protein FASTA without interpreting or modifying its cells."""

if CTX.enabled("protein_prediction"):
    CTX.targets.append(CTX.result("protein_prediction", "products", "proteins.json"))

    rule publish_protein_fasta:
        input:
            CTX.config["inputs"].get("proteins") or CTX.work("genes", "proteins.faa"),
        output:
            manifest=ensure(CTX.result("protein_prediction", "products", "proteins.json"), non_empty=True),
            fasta=ensure(CTX.result("protein_prediction", "products", "proteins.faa"), non_empty=False),
        log:
            CTX.log("protein_prediction", "shared", "publish.log"),
        benchmark:
            CTX.log("protein_prediction", "shared", "publish.benchmark.tsv")
        conda:
            CTX.env("core-python")
        params:
            script=str(CTX.repo / "modules/protein_prediction/scripts/publish.py"),
        shell:
            "python {params.script:q} --source {input:q} --fasta {output.fasta:q} --manifest {output.manifest:q} > {log:q} 2>&1"
