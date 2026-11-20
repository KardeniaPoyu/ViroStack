"""Optional reference searches and explicitly supplied taxonomy analyses."""

if CTX.enabled("reference_annotation"):
    REF = CTX.module("reference_annotation")
    REF_SCRIPT = CTX.script("extensions/reference_tools.py")
    REF_TARGETS = []
    if not any(value["enabled"] for value in REF.values()):
        raise ValueError("reference_annotation requires at least one enabled tool")
    if CTX.config["assay"] != "metagenome" and REF["faprotax"]["enabled"]:
        raise ValueError("FAPROTAX requires assay: metagenome")

    if REF["phrog_metadata"]["enabled"]:
        PHROG = REF["phrog_metadata"]
        if not PHROG["annotation_table"]:
            raise ValueError("PHROGs metadata requires an explicit annotation_table")
        PHROG_ANNOTATION = CTX.data_path(PHROG["annotation_table"])
        PHROG_HHM = CTX.data_path(PHROG["hhm_dir"]) if PHROG["hhm_dir"] else ""

        rule reference_phrog_metadata:
            input:
                source=PHROG_ANNOTATION,
                hhm=[PHROG_HHM] if PHROG_HHM else [],
            output:
                table=CTX.result("reference_annotation", "phrog", "phrog_annotation_normalized.tsv"),
                manifest=CTX.result("reference_annotation", "phrog", "phrog_annotation_manifest.tsv"),
            log:
                CTX.log("reference_annotation", "phrog_metadata.log"),
            benchmark:
                CTX.log("reference_annotation", "phrog_metadata.benchmark.tsv")
            conda:
                CTX.env("core-python")
            resources:
                mem_mb=8000,
                runtime=30,
                sample_slots=1,
            params:
                script=str(CTX.repo / "modules/reference_annotation/scripts/phrog_metadata.py"),
                hhm=PHROG_HHM,
            shell:
                "python {params.script:q} --source {input.source:q} --table {output.table:q} --manifest {output.manifest:q} --hhm-dir {params.hhm:q} > {log:q} 2>&1"

    REF_TARGETS.extend(selected_outputs({"reference_phrog_metadata": REF["phrog_metadata"]["enabled"]}))
    if REF["envhogdb_mmseqs"]["enabled"]:
        ENVHOG_DB = CTX.db("envhogdb_mmseqs")

        rule reference_envhog:
            input:
                proteins=lambda wc: CTX.proteins(),
            output:
                hits=CTX.result("reference_annotation", "envhogdb", "top_hits.tsv"),
                status=CTX.result("reference_annotation", "envhogdb", "status.tsv"),
            log:
                CTX.log("reference_annotation", "envhogdb.log"),
            benchmark:
                CTX.log("reference_annotation", "envhogdb.benchmark.tsv")
            conda:
                CTX.env("mmseqs2")
            threads: 8
            resources:
                mem_mb=240000,
                runtime=720,
                sample_slots=1,
            params:
                database=ENVHOG_DB,
            shell:
                r"""
                test -f {params.database:q}.dbtype
                mmseqs version | grep -qE '^(1[89]|[2-9][0-9])'
                TMPD=$(mktemp -d)
                trap 'rm -rf "$TMPD"' EXIT
                mmseqs easy-search {input.proteins:q} {params.database:q} "$TMPD/out.m8" "$TMPD/tmp" --threads {threads} > {log:q} 2>&1
                {{ printf 'qseqid\tsseqid\tpident\tlength\tmismatch\tgapopen\tqstart\tqend\tsstart\tsend\tevalue\tbitscore\n';
                   sort -k1,1 -k12,12nr -k11,11g "$TMPD/out.m8" | awk -F'\t' '!seen[$1]++'; }} > {output.hits:q}
                printf 'query\tdatabase\tdb_format\ttool\tstatus\tselection\n' > {output.status:q}
                printf '%s\t%s\t%s\t%s\tPASS\t%s\n' {input.proteins:q} {params.database:q} 'mmseqs_profile_seq_vs_profile' "mmseqs-$(mmseqs version)" 'single highest-bitscore hit per protein (then lowest E-value); mmseqs easy-search default thresholds' >> {output.status:q}
                test -s {output.hits:q}; test -s {output.status:q}
                """

    REF_TARGETS.extend(selected_outputs({"reference_envhog": REF["envhogdb_mmseqs"]["enabled"]}))
    if REF["refseq_viral"]["enabled"]:
        REFSEQ_DB = CTX.db("refseq_viral")

        rule reference_refseq:
            input:
                proteins=lambda wc: CTX.proteins(),
            output:
                hits=CTX.result("reference_annotation", "refseq_viral", "hits.tsv"),
                status=CTX.result("reference_annotation", "refseq_viral", "status.tsv"),
            log:
                CTX.log("reference_annotation", "refseq_viral.log"),
            benchmark:
                CTX.log("reference_annotation", "refseq_viral.benchmark.tsv")
            conda:
                CTX.env("diamond")
            threads: 8
            resources:
                mem_mb=16000,
                runtime=720,
                sample_slots=1,
            params:
                script=str(CTX.repo / "modules/functional_annotation/scripts/run_diamond_panel.py"),
                database=REFSEQ_DB,
                evalue=REF["refseq_viral"]["evalue"],
                identity=REF["refseq_viral"]["min_identity"],
                query=REF["refseq_viral"]["query_coverage"],
                subject=REF["refseq_viral"]["subject_coverage"],
            shell:
                "python {params.script:q} --query {input.proteins:q} --database {params.database:q} --output {output.hits:q} --status {output.status:q} --database-id refseq_viral --threads {threads} --evalue {params.evalue} --min-id {params.identity} --query-cover {params.query} --subject-cover {params.subject} > {log:q} 2>&1"

        rule reference_refseq_summary:
            input:
                hits=rules.reference_refseq.output.hits,
                status=rules.reference_refseq.output.status,
            output:
                CTX.result("reference_annotation", "refseq_viral", "summary.tsv"),
            log:
                CTX.log("reference_annotation", "refseq_viral_summary.log"),
            benchmark:
                CTX.log("reference_annotation", "refseq_viral_summary.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                script=str(CTX.repo / "modules/functional_summary/scripts/summarize.py"),
                database=REFSEQ_DB,
            shell:
                "python {params.script:q} refseq --hits {input.hits:q} --status {input.status:q} --database {params.database:q} --output {output:q} > {log:q} 2>&1"

    REF_TARGETS.extend(
        selected_outputs(
            {
                "reference_refseq": REF["refseq_viral"]["enabled"],
                "reference_refseq_summary": REF["refseq_viral"]["enabled"],
            }
        )
    )
    if REF["ictv_join"]["enabled"]:
        ICTV = REF["ictv_join"]
        if not all(ICTV.get(x) for x in ("taxonomy_table", "join_key_left", "join_key_right")):
            raise ValueError("ICTV join requires taxonomy_table and both explicit join keys")
        ICTV_LEFT = CTX.data_path(ICTV["taxonomy_table"])
        ICTV_RIGHT = CTX.db("ictv_tsv")

        rule reference_ictv_join:
            input:
                left=ICTV_LEFT,
                right=ICTV_RIGHT,
            output:
                CTX.result("reference_annotation", "ictv", "joined.tsv"),
            log:
                CTX.log("reference_annotation", "ictv.log"),
            benchmark:
                CTX.log("reference_annotation", "ictv.benchmark.tsv")
            conda:
                CTX.env("python")
            resources:
                mem_mb=8000,
                runtime=60,
                sample_slots=1,
            params:
                script=REF_SCRIPT,
                left=ICTV["join_key_left"],
                right=ICTV["join_key_right"],
            shell:
                "python {params.script:q} join --left {input.left:q} --right {input.right:q} --key-left {params.left:q} --key-right {params.right:q} --output {output:q} > {log:q} 2>&1"

    REF_TARGETS.extend(selected_outputs({"reference_ictv_join": REF["ictv_join"]["enabled"]}))
    if REF["faprotax"]["enabled"]:
        FAP = REF["faprotax"]
        FAP_RECEIPT = None
        if FAP["taxonomy_source"] == "kraken2":
            if FAP["taxonomy_table"]:
                raise ValueError(
                    "FAPROTAX taxonomy_table cannot be combined with taxonomy_source: kraken2"
                )
            FAP_PROFILE = CTX.reference_taxonomy_product()
            if FAP_PROFILE:
                FAP_TABLE, FAP_RECEIPT = FAP_PROFILE
            else:
                # Older workflow snapshots can expose the existing summary
                # output without declaring the companion receipt.
                if not rules.has("microbial_kraken2_summary"):
                    raise ValueError(
                        "FAPROTAX taxonomy_source: kraken2 requires an explicitly enabled Kraken2 profile"
                    )
                FAP_TABLE = rules.microbial_kraken2_summary.output.taxonomy
        elif FAP["taxonomy_source"] == "external":
            if not FAP["taxonomy_table"]:
                raise ValueError("FAPROTAX requires an explicit compatible taxonomy table")
            FAP_TABLE = CTX.data_path(FAP["taxonomy_table"])
        else:
            raise ValueError("FAPROTAX taxonomy_source must be external or kraken2")
        FAP_DB = CTX.db("faprotax")
        FAP_SCRIPT = (
            CTX.data_path(FAP["script"])
            if FAP.get("script")
            else CTX.script("vendor/faprotax/collapse_table.py")
        )
        FAP_VERIFIED = []
        if FAP_RECEIPT:

            rule verify_reference_taxonomy_receipt:
                input:
                    taxonomy=FAP_TABLE,
                    receipt=FAP_RECEIPT,
                output:
                    CTX.work("reference_annotation", "faprotax_profile.verified.json"),
                log:
                    CTX.log("reference_annotation", "verify_taxonomy_receipt.log"),
                conda:
                    CTX.env("core-python")
                resources:
                    mem_mb=128,
                    runtime=5,
                params:
                    script=CTX.script("lib/saved_table_receipt.py"),
                shell:
                    "python {params.script:q} verify --kind kraken2_taxonomy --table {input.taxonomy:q} "
                    "--receipt {input.receipt:q} --out {output:q} > {log:q} 2>&1"

            FAP_VERIFIED = list(rules.verify_reference_taxonomy_receipt.output)

        rule reference_faprotax:
            input:
                taxonomy=FAP_TABLE,
                verified_profile=FAP_VERIFIED,
                script=FAP_SCRIPT,
            output:
                CTX.result("reference_annotation", "faprotax", "guilds.tsv"),
            log:
                CTX.log("reference_annotation", "faprotax.log"),
            benchmark:
                CTX.log("reference_annotation", "faprotax.benchmark.tsv")
            conda:
                CTX.env("core-python")
            resources:
                mem_mb=8000,
                runtime=60,
                sample_slots=1,
            params:
                script=REF_SCRIPT,
                database=FAP_DB,
                fmt=FAP["taxonomy_format"],
            shell:
                "python {params.script:q} faprotax --taxonomy {input.taxonomy:q} --database {params.database:q} --format {params.fmt:q} --output {output:q} --script {input.script:q} > {log:q} 2>&1"

    REF_TARGETS.extend(selected_outputs({"reference_faprotax": REF["faprotax"]["enabled"]}))
    CTX.targets.extend(REF_TARGETS)
