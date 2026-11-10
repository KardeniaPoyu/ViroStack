"""Explicit sample collection and Snakemake-scheduled catalog query shards."""

import json

if CTX.enabled("viral_catalog"):
    _catalog_settings = dict(CTX.module("viral_catalog"))
    for _key in ("anicalc_script", "aniclust_script"):
        _value = _catalog_settings.get(_key)
        _catalog_settings[_key] = (
            CTX.data_path(_value)
            if _value
            else CTX.script(f"vendor/checkv/{_key.removesuffix('_script')}.py")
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
    _catalog_inputs = {
        s: (
            CTX.result("viral_quality", s, "community.fna")
            if CTX.enabled("viral_quality")
            else CTX.candidates(s)
        )
        for s in CTX.samples
    }
    if not _catalog_inputs:
        raise ValueError("viral_catalog requires a nonempty sample collection")
    _allseq = CTX.work("viral_catalog", "candidates.fna")
    _query_dir = CTX.work("viral_catalog", "queries")
    _db_dir = CTX.work("viral_catalog", "blastdb")
    _queries = [CTX.work("viral_catalog", "queries", f"query_{i}.fa") for i in _catalog_shard_ids]
    _blasts = [CTX.work("viral_catalog", "blast", f"query_{i}.tsv") for i in _catalog_shard_ids]
    _script = CTX.script("catalogs/build_catalog.py")
    _settings = json.dumps(_catalog_settings)
    CTX.targets.append(CTX.result("viral_catalog", "status.json"))

    rule collect_viral_catalog:
        input:
            list(_catalog_inputs.values()),
        output:
            fasta=_allseq,
            members=CTX.result("viral_catalog", "members.tsv"),
        log:
            CTX.log("viral_catalog", "shared", "collect.log"),
        conda:
            CTX.env("catalog")
        params:
            script=_script,
            samples=json.dumps(_catalog_inputs),
        shell:
            "python {params.script:q} --step collect --samples {params.samples:q} --allseq {output.fasta:q} --members {output.members:q} --log {log:q}"

    rule split_viral_catalog:
        input:
            _allseq,
        output:
            shards=_queries,
            manifest=CTX.work("viral_catalog", "queries", "manifest.tsv"),
        log:
            CTX.log("viral_catalog", "shared", "split.log"),
        conda:
            CTX.env("catalog")
        params:
            script=CTX.script("catalogs/split_fasta_balanced.py"),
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
            anicalc=_catalog_settings["anicalc_script"],
            aniclust=_catalog_settings["aniclust_script"],
        output:
            fasta=CTX.result("viral_catalog", "representatives.fna"),
            clusters=CTX.result("viral_catalog", "clusters.tsv"),
            membership=CTX.result("viral_catalog", "membership.tsv"),
            status=CTX.result("viral_catalog", "status.json"),
        log:
            CTX.log("viral_catalog", "shared", "catalog.log"),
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
            "python {params.script:q} --step finish --allseq {input.allseq:q} --shards {input.shards:q} "
            "--output {params.out:q} --work {params.work:q} --log {log:q} --settings {params.settings:q}"


if CTX.enabled("catalog_quality"):
    _catalog_quality_db = CTX.db("checkv")
    CTX.targets.append(CTX.result("catalog_quality", "status.json"))

    rule assess_catalog_quality:
        input:
            CTX.catalog(),
        output:
            quality=CTX.result("catalog_quality", "quality_summary.tsv"),
            complete=CTX.result("catalog_quality", "complete_genomes.tsv"),
            contamination=CTX.result("catalog_quality", "contamination.tsv"),
            status=CTX.result("catalog_quality", "status.json"),
        log:
            CTX.log("catalog_quality", "shared", "checkv.log"),
        conda:
            CTX.env("checkv")
        threads: 16
        resources:
            mem_mb=96000,
            runtime=1440,
            sample_slots=1,
        params:
            script=CTX.script("summary/catalog_quality.py"),
            database=_catalog_quality_db,
            out=CTX.result("catalog_quality"),
            work=CTX.work("catalog_quality"),
        shell:
            "python {params.script:q} --input {input:q} --database {params.database:q} --output {params.out:q} "
            "--work {params.work:q} --log {log:q} --threads {threads}"
