"""Explicit versioned references; preserve source all-HSP comparison protocol."""

import re

if CTX.enabled("reference_comparison"):
    RC = CTX.module("reference_comparison")
    if not RC["catalogs"]:
        raise ValueError("reference_comparison requires at least one catalog")
    RC_REFS = {}
    for row in RC["catalogs"]:
        if not isinstance(row, dict) or set(row) != {"id", "version", "fasta"}:
            raise ValueError("Each reference catalog needs exactly id, version and fasta")
        name = row["id"]
        version = row["version"]
        if (
            not isinstance(name, str)
            or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name)
            or name in RC_REFS
        ):
            raise ValueError("Reference catalog IDs must be unique safe identifiers")
        if not isinstance(version, str) or not version.strip():
            raise ValueError("Reference catalog version is required")
        RC_REFS[name] = {"fasta": CTX.data_path(row["fasta"]), "version": version}
    RC_QUERY = CTX.catalog()
    RC_IDS = sorted(RC_REFS)
    RC_SCRIPT = CTX.script("comparison/public_catalog.py")
    RC_RECEIPTS = [CTX.work("reference_comparison", "search", name, "catalog.tsv") for name in RC_IDS]
    RC_BLASTS = [CTX.work("reference_comparison", "search", name, "all_hsps.tsv") for name in RC_IDS]

    rule public_reference_search:
        input:
            query=RC_QUERY,
            reference=lambda wc: RC_REFS[wc.catalog]["fasta"],
        output:
            receipt=CTX.work("reference_comparison", "search", "{catalog}", "catalog.tsv"),
            hsps=CTX.work("reference_comparison", "search", "{catalog}", "all_hsps.tsv"),
            provenance=CTX.work("reference_comparison", "search", "{catalog}", "provenance.json"),
        log:
            CTX.log("reference_comparison", "{catalog}", "search.log"),
        benchmark:
            CTX.log("reference_comparison", "{catalog}", "search.benchmark.tsv")
        wildcard_constraints:
            catalog="|".join(re.escape(name) for name in RC_IDS),
        conda:
            CTX.env("blast")
        threads: 4
        resources:
            mem_mb=32000,
            runtime=1440,
            sample_slots=1,
        params:
            script=RC_SCRIPT,
            version=lambda wc: RC_REFS[wc.catalog]["version"],
            out=lambda wc: CTX.work("reference_comparison", "search", wc.catalog),
            evalue=RC["evalue"],
        shell:
            "python {params.script:q} search --query {input.query:q} --reference {input.reference:q} "
            "--catalog {wildcards.catalog:q} --version {params.version:q} --threads {threads} "
            "--evalue {params.evalue} --outdir {params.out:q} > {log:q} 2>&1"

    rule public_reference_manifest:
        input:
            RC_RECEIPTS,
        output:
            CTX.work("reference_comparison", "catalogs.tsv"),
        log:
            CTX.log("reference_comparison", "shared", "manifest.log"),
        benchmark:
            CTX.log("reference_comparison", "shared", "manifest.benchmark.tsv")
        conda:
            CTX.env("core-python")
        params:
            script=str(CTX.repo / "modules/reference_comparison/scripts/merge_receipts.py"),
        shell:
            "python {params.script:q} --receipts {input:q} --output {output:q} > {log:q} 2>&1"

    rule public_reference_comparison:
        input:
            query=RC_QUERY,
            catalogs=rules.public_reference_manifest.output,
            hsps=RC_BLASTS,
            references=[RC_REFS[n]["fasta"] for n in RC_IDS],
        output:
            audit=CTX.result("reference_comparison", "public_catalog_pair_audit.tsv"),
            overlap=CTX.result("reference_comparison", "public_catalog_overlap.tsv"),
            votu=CTX.result("reference_comparison", "novelty_by_votu.tsv"),
            provenance=CTX.result("reference_comparison", "provenance.json"),
        log:
            CTX.log("reference_comparison", "shared", "compare.log"),
        benchmark:
            CTX.log("reference_comparison", "shared", "compare.benchmark.tsv")
        conda:
            CTX.env("core-python")
        resources:
            mem_mb=16000,
            runtime=120,
        params:
            script=RC_SCRIPT,
            out=CTX.result("reference_comparison"),
            identity=RC["identity_percent"],
            coverage=RC["shorter_coverage_percent"],
            evalue=RC["evalue"],
        shell:
            "python {params.script:q} compare --query {input.query:q} --catalogs {input.catalogs:q} "
            "--outdir {params.out:q} --identity {params.identity} --coverage {params.coverage} --evalue {params.evalue} > {log:q} 2>&1"

    CTX.targets.extend(list(rules.public_reference_comparison.output))
