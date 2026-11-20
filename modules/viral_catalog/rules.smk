"""Explicit sample collection and Snakemake-scheduled catalog query shards."""

import json
import shlex

if CTX.enabled("viral_catalog"):
    _catalog_settings = dict(CTX.module("viral_catalog"))
    # unique_columns: ViroStack's pair ANI (catalogs/pair_ani.py, imported by build_catalog.py);
    # checkv_anicalc: the vendored CheckV anicalc, kept to reproduce earlier catalogs.
    _catalog_ani_method = _catalog_settings["ani_method"]
    if _catalog_ani_method not in ("unique_columns", "checkv_anicalc"):
        raise ValueError("viral_catalog.ani_method must be unique_columns or checkv_anicalc")
    for _key in ("anicalc_script", "aniclust_script"):
        _value = _catalog_settings.get(_key)
        if _key == "anicalc_script" and _value and _catalog_ani_method != "checkv_anicalc":
            # Ignored under unique_columns, so neither required nor snapshotted; check and plan warn.
            continue
        _catalog_settings[_key] = (
            CTX.data_path(_value)
            if _value
            else CTX.script(f"vendor/checkv/{_key.removesuffix('_script')}.py")
        )
    _catalog_ani_scripts = (
        [_catalog_settings["anicalc_script"]] if _catalog_ani_method == "checkv_anicalc" else []
    )
    # The per-pair audit of unique_columns is a result (decision B4-D3); checkv_anicalc writes none.
    _catalog_audit = (
        {"audit": CTX.result("viral_catalog", "pair_ani_audit.tsv")}
        if _catalog_ani_method == "unique_columns"
        else {}
    )
    _catalog_shard_count = _catalog_settings["query_shards"]
    if (
        isinstance(_catalog_shard_count, bool)
        or not isinstance(_catalog_shard_count, int)
        or _catalog_shard_count < 1
    ):
        raise ValueError("viral_catalog.query_shards must be a positive integer")
    _catalog_settings["query_shards"] = _catalog_shard_count
    _catalog_shard_ids = [f"{i:03d}" for i in range(_catalog_shard_count)]
    # inputs.viral_candidates names no sample: it is collected once, without a sample, however many
    # sample rows fall back to it (audit V50). viral_quality refuses it, so then no sample falls back.
    _catalog_fallback = [] if CTX.enabled("viral_quality") else CTX.candidate_fallback_samples()
    _catalog_inputs = {
        s: (
            CTX.result("viral_quality", s, "community.fna")
            if CTX.enabled("viral_quality")
            else CTX.candidates(s)
        )
        for s in CTX.samples
        if s not in _catalog_fallback
    }
    _catalog_unattributed = [CTX.candidates(_catalog_fallback[0])] if _catalog_fallback else []
    if not _catalog_inputs and not _catalog_unattributed:
        raise ValueError("viral_catalog requires a nonempty sample collection")
    _allseq = CTX.work("viral_catalog", "candidates.fna")
    _query_dir = CTX.work("viral_catalog", "queries")
    _db_dir = CTX.work("viral_catalog", "blastdb")
    _queries = [CTX.work("viral_catalog", "queries", f"query_{i}.fa") for i in _catalog_shard_ids]
    _blasts = [CTX.work("viral_catalog", "blast", f"query_{i}.tsv") for i in _catalog_shard_ids]
    _script = str(CTX.repo / "modules/viral_catalog/scripts/build_catalog.py")
    _settings = json.dumps(_catalog_settings)
    CTX.targets.append(CTX.result("viral_catalog", "status.json"))
    CTX.targets.extend(
        CTX.result("viral_catalog", path) for path in ("catalog.product.json", "products/catalog_status.json")
    )

    rule collect_viral_catalog:
        input:
            list(_catalog_inputs.values()) + _catalog_unattributed,
        output:
            fasta=_allseq,
            members=CTX.result("viral_catalog", "members.tsv"),
        log:
            CTX.log("viral_catalog", "shared", "collect.log"),
        benchmark:
            CTX.log("viral_catalog", "shared", "collect.benchmark.tsv")
        conda:
            CTX.env("catalog")
        params:
            script=_script,
            samples=json.dumps(_catalog_inputs),
            # empty, or "--unattributed PATH " (ends in a space)
            unattributed="".join(shlex.join(["--unattributed", path]) + " " for path in _catalog_unattributed),
        shell:
            "python {params.script:q} --step collect --samples {params.samples:q} {params.unattributed}--allseq {output.fasta:q} --members {output.members:q} --log {log:q}"

    rule split_viral_catalog:
        input:
            _allseq,
        output:
            shards=_queries,
            manifest=CTX.work("viral_catalog", "queries", "manifest.tsv"),
        log:
            CTX.log("viral_catalog", "shared", "split.log"),
        benchmark:
            CTX.log("viral_catalog", "shared", "split.benchmark.tsv")
        conda:
            CTX.env("catalog")
        params:
            script=str(CTX.repo / "modules/viral_catalog/scripts/split_fasta_balanced.py"),
            out=_query_dir,
            shard_count=_catalog_shard_count,
        shell:
            "python {params.script:q} --input {input:q} --output-dir {params.out:q} --shards {params.shard_count} --prefix query --manifest {output.manifest:q} > {log:q} 2>&1"

    rule catalog_blast_database:
        input:
            _allseq,
        output:
            directory(_db_dir),
        log:
            CTX.log("viral_catalog", "shared", "makeblastdb.log"),
        benchmark:
            CTX.log("viral_catalog", "shared", "makeblastdb.benchmark.tsv")
        conda:
            CTX.env("catalog")
        params:
            script=_script,
        shell:
            "python {params.script:q} --step database --allseq {input:q} --output {output:q} --log {log:q}"

    rule catalog_blast_shard:
        input:
            allseq=_allseq,
            query=CTX.work("viral_catalog", "queries", "query_{shard}.fa"),
            database=_db_dir,
        output:
            CTX.work("viral_catalog", "blast", "query_{shard}.tsv"),
        log:
            CTX.log("viral_catalog", "shared", "blast_{shard}.log"),
        benchmark:
            CTX.log("viral_catalog", "shared", "blast_{shard}.benchmark.tsv")
        wildcard_constraints:
            shard="|".join(_catalog_shard_ids),
        conda:
            CTX.env("catalog")
        threads: 16
        resources:
            mem_mb=64000,
            runtime=2880,
        params:
            script=_script,
        shell:
            "python {params.script:q} --step shard --allseq {input.allseq:q} --query {input.query:q} "
            "--database {input.database:q} --output {output:q} --threads {threads} --log {log:q}"

    rule build_viral_catalog:
        input:
            allseq=_allseq,
            members=CTX.result("viral_catalog", "members.tsv"),
            shards=_blasts,
            anicalc=_catalog_ani_scripts,
            aniclust=_catalog_settings["aniclust_script"],
        output:
            **_catalog_audit,
            fasta=CTX.result("viral_catalog", "representatives.fna"),
            clusters=CTX.result("viral_catalog", "clusters.tsv"),
            membership=CTX.result("viral_catalog", "membership.tsv"),
            status=CTX.result("viral_catalog", "status.json"),
        log:
            CTX.log("viral_catalog", "shared", "catalog.log"),
        benchmark:
            CTX.log("viral_catalog", "shared", "catalog.benchmark.tsv")
        conda:
            CTX.env("catalog")
        resources:
            mem_mb=64000,
            runtime=2880,
        params:
            script=_script,
            settings=_settings,
            out=CTX.result("viral_catalog"),
            work=CTX.work("viral_catalog", "clustering"),
        shell:
            "python {params.script:q} --step finish --allseq {input.allseq:q} --members {input.members:q} --shards {input.shards:q} "
            "--output {params.out:q} --work {params.work:q} --log {log:q} --settings {params.settings:q}"

    rule publish_catalog_products:
        input:
            sequences=rules.build_viral_catalog.output.fasta,
            clusters=rules.build_viral_catalog.output.clusters,
            membership=rules.build_viral_catalog.output.membership,
            members=rules.collect_viral_catalog.output.members,
            status=rules.build_viral_catalog.output.status,
        output:
            manifest=CTX.result("viral_catalog", "catalog.product.json"),
            representatives=CTX.result("viral_catalog", "products", "representatives.tsv"),
            members=CTX.result("viral_catalog", "products", "members.tsv"),
            clusters=CTX.result("viral_catalog", "products", "clusters.tsv"),
            identities=CTX.result("viral_catalog", "products", "sequence_identity.tsv"),
            status=CTX.result("viral_catalog", "products", "catalog_status.json"),
        log:
            CTX.log("viral_catalog", "shared", "products.log"),
        benchmark:
            CTX.log("viral_catalog", "shared", "products.benchmark.tsv")
        conda:
            CTX.env("core-python")
        params:
            script=str(REPO / "modules/viral_catalog/scripts/publish_products.py"),
            out=CTX.result("viral_catalog"),
        shell:
            "python {params.script:q} --sequence-file {input.sequences:q} --clusters {input.clusters:q} "
            "--members {input.members:q} --membership {input.membership:q} --status {input.status:q} "
            "--output {params.out:q} > {log:q} 2>&1"

    rule publish_catalog_membership_features:
        input:
            manifest=rules.publish_catalog_products.output.manifest,
            representatives=rules.publish_catalog_products.output.representatives,
            members=rules.publish_catalog_products.output.members,
            clusters=rules.publish_catalog_products.output.clusters,
            sequences=rules.build_viral_catalog.output.fasta,
            ledger=rules.collect_viral_catalog.output.members,
            source_status=rules.publish_catalog_products.output.status,
            declaration=str(REPO / "modules/viral_catalog/module.yaml"),
        output:
            table=CTX.result("viral_catalog", "products", "membership_features.tsv"),
            status=CTX.result("viral_catalog", "products", "membership_features.status.json"),
        log:
            CTX.log("viral_catalog", "shared", "membership_features.log"),
        benchmark:
            CTX.log("viral_catalog", "shared", "membership_features.benchmark.tsv")
        conda:
            CTX.env("core-python")
        threads: 1
        resources:
            mem_mb=512,
            runtime=15,
        params:
            script=str(REPO / "modules/viral_catalog/scripts/compatibility_features.py"),
        shell:
            "python {params.script:q} --manifest {input.manifest:q} --member-ledger {input.ledger:q} "
            "--source-status {input.source_status:q} --table {output.table:q} --status {output.status:q} "
            "> {log:q} 2>&1"

    CTX.targets.extend(list(rules.publish_catalog_membership_features.output))
