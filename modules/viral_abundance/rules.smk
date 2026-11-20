"""BWA-MEM mapping; abundance policies breadth_filtered (samtools, always) and CoverM primary/strict (listed).

Each policy writes its own subdirectory (breadth_filtered/, coverm_<policy>/), which consumers read; the
default policy's tables are also copied to results/viral_abundance/ itself (B4-D5)."""

import json

if CTX.enabled("viral_abundance"):
    _abundance_settings = CTX.module("viral_abundance")
    if _abundance_settings["protocol"] != "bwa_samtools_breadth_filtered":
        raise ValueError("Unknown viral_abundance.protocol")
    _abundance_policies = CTX.viral_abundance_policies()
    _abundance_floor = _abundance_settings["breadth_filtered"]["min_reference_coverage_percent"]
    _abundance_coverm = [_p for _p in _abundance_policies if _p != "breadth_filtered"]
    _abundance_catalog = CTX.catalog()
    _abundance_default = CTX.viral_abundance_default()
    _abundance_copies = CTX.viral_abundance_copies()
    _product_policy = {
        "breadth_filtered": "breadth_filtered",
        **{f"coverm_{p}": p for p in _abundance_coverm},
    }
    _product_folders = {policy: folder for folder, policy in _product_policy.items()}
    _product_script = str(REPO / "modules/viral_abundance/scripts/publish_products.py")
    CTX.targets.append(CTX.viral_abundance("status", "breadth_filtered"))
    CTX.targets.append(CTX.viral_abundance_copy("status"))
    CTX.targets.extend(
        CTX.result("viral_abundance", folder, name)
        for folder in _product_policy
        for name in ("abundance-set.product.json", "abundance-status.product.json")
    )
    CTX.targets.extend(
        CTX.result("viral_abundance", name)
        for name in ("abundance-set.product.json", "abundance-status.product.json")
    )
    for _p in _abundance_coverm:
        CTX.targets.append(CTX.viral_abundance("status", _p))
    if len(_abundance_coverm) == 2:
        CTX.targets.append(CTX.result("viral_abundance", "mapping_policy_sensitivity.tsv"))

    rule viral_mapping_index:
        input:
            _abundance_catalog,
        output:
            directory(CTX.work("viral_abundance", "index")),
        log:
            CTX.log("viral_abundance", "shared", "index.log"),
        benchmark:
            CTX.log("viral_abundance", "shared", "index.benchmark.tsv")
        conda:
            CTX.env("abundance")
        threads: 1
        resources:
            mem_mb=16000,
            runtime=240,
        params:
            script=str(CTX.repo / "modules/viral_abundance/scripts/map_reads.py"),
            work=CTX.work("viral_abundance", "index-attempts"),
        shell:
            "python {params.script:q} --task index --reference {input:q} --output {output:q} --work {params.work:q} --log {log:q}"

    rule viral_read_mapping:
        input:
            catalog=_abundance_catalog,
            index=rules.viral_mapping_index.output,
            r1=lambda wc: CTX.reads(wc.sample)[0],
            r2=lambda wc: CTX.reads(wc.sample)[1],
        output:
            mapping=directory(CTX.result("viral_abundance", "mapping", "{sample}")),
        log:
            CTX.log("viral_abundance", "{sample}", "mapping.log"),
        benchmark:
            CTX.log("viral_abundance", "{sample}", "mapping.benchmark.tsv")
        conda:
            CTX.env("abundance")
        threads: 40
        resources:
            mem_mb=64000,
            runtime=720,
            sample_slots=1,
        params:
            script=str(CTX.repo / "modules/viral_abundance/scripts/map_reads.py"),
            prefix=CTX.work("viral_abundance", "index", "reference.fna"),
            out=CTX.work("viral_abundance", "mapping-tmp"),
            work=lambda wc: CTX.work("viral_abundance", wc.sample),
            settings=json.dumps(_abundance_settings),
        shell:
            "python {params.script:q} --task map --reference {input.catalog:q} --prefix {params.prefix:q} "
            "--read1 {input.r1:q} --read2 {input.r2:q} --sample {wildcards.sample:q} "
            "--output {params.out:q} --work {params.work:q} --mapping-output {output.mapping:q} --log {log:q} --threads {threads} --settings {params.settings:q}"

    rule summarize_viral_abundance:
        input:
            samples=CTX.config["samples"],
            catalog=_abundance_catalog,
            mappings=[CTX.result("viral_abundance", "mapping", s) for s in CTX.samples],
        output:
            matrices=[
                CTX.viral_abundance(_k, "breadth_filtered")
                for _k in ("counts", "tpm", "rpkm", "mean_depth", "breadth", "summary")
            ]
            + [CTX.result("viral_abundance", "breadth_filtered", "unfiltered", "votu_raw_mapped_reads.tsv")],
            status=CTX.viral_abundance("status", "breadth_filtered"),
        log:
            CTX.log("viral_abundance", "shared", "summary.log"),
        benchmark:
            CTX.log("viral_abundance", "shared", "summary.benchmark.tsv")
        conda:
            CTX.env("core-python")
        resources:
            mem_mb=8000,
            runtime=120,
        params:
            script=str(CTX.repo / "modules/viral_abundance/scripts/breadth_filtered.py"),
            mapping=CTX.result("viral_abundance", "mapping"),
            out=CTX.result("viral_abundance", "breadth_filtered"),
            floor=_abundance_floor,
        shell:
            "python {params.script:q} --samples {input.samples:q} --catalog {input.catalog:q} --mapping-dir {params.mapping:q} "
            "--output {params.out:q} --min-reference-coverage-percent {params.floor} > {log:q} 2>&1"

    if _abundance_coverm:

        rule viral_coverm_profiles:
            input:
                catalog=_abundance_catalog,
                mapping=CTX.result("viral_abundance", "mapping", "{sample}"),
            output:
                [
                    CTX.work("viral_abundance", "profiles", f"{{sample}}.{_p}.coverm.tsv")
                    for _p in _abundance_coverm
                ],
            log:
                CTX.log("viral_abundance", "{sample}", "coverm.log"),
            benchmark:
                CTX.log("viral_abundance", "{sample}", "coverm.benchmark.tsv")
            conda:
                CTX.env("abundance")
            threads: 8
            resources:
                mem_mb=16000,
                runtime=240,
                sample_slots=1,
            params:
                script=str(CTX.repo / "modules/viral_abundance/scripts/map_reads.py"),
                out=CTX.work("viral_abundance", "profiles"),
                work=lambda wc: CTX.work("viral_abundance", "coverm", wc.sample),
                settings=json.dumps(_abundance_settings),
                policies=",".join(_abundance_coverm),
            shell:
                "python {params.script:q} --task coverm --reference {input.catalog:q} --sample {wildcards.sample:q} "
                "--output {params.out:q} --work {params.work:q} --mapping-output {input.mapping:q} --policies {params.policies:q} "
                "--log {log:q} --threads {threads} --settings {params.settings:q}"

        rule summarize_viral_coverm:
            input:
                samples=CTX.config["samples"],
                catalog=_abundance_catalog,
                profiles=lambda wc: [
                    CTX.work("viral_abundance", "profiles", f"{s}.{wc.policy}.coverm.tsv")
                    for s in CTX.samples
                ],
            output:
                matrices=[
                    CTX.viral_coverm_pattern(_k)
                    for _k in ("counts", "tpm", "rpkm", "mean_depth", "breadth", "summary")
                ],
                status=CTX.viral_coverm_pattern("status"),
            log:
                CTX.log("viral_abundance", "shared", "coverm_{policy}_summary.log"),
            benchmark:
                CTX.log("viral_abundance", "shared", "coverm_{policy}_summary.benchmark.tsv")
            wildcard_constraints:
                policy="|".join(_abundance_coverm),
            conda:
                CTX.env("core-python")
            resources:
                mem_mb=8000,
                runtime=120,
            params:
                script=str(CTX.repo / "modules/viral_abundance/scripts/summarize.py"),
                profiles=CTX.work("viral_abundance", "profiles"),
                out=CTX.result("viral_abundance", "coverm_{policy}"),
                breadth=lambda wc: _abundance_settings[wc.policy]["breadth_fraction"],
            shell:
                "python {params.script:q} --samples {input.samples:q} --catalog {input.catalog:q} --profiles {params.profiles:q} "
                "--output {params.out:q} --log {log:q} --policy {wildcards.policy} --breadth {params.breadth}"

    rule publish_viral_abundance_default:
        input:
            tables=[CTX.viral_abundance(_k) for _k in _abundance_copies],
            status=CTX.viral_abundance("status"),
        output:
            tables=[CTX.viral_abundance_copy(_k) for _k in _abundance_copies],
            status=CTX.viral_abundance_copy("status"),
        log:
            CTX.log("viral_abundance", "shared", "default_copies.log"),
        benchmark:
            CTX.log("viral_abundance", "shared", "default_copies.benchmark.tsv")
        conda:
            CTX.env("core-python")
        resources:
            mem_mb=2000,
            runtime=30,
        params:
            script=str(CTX.repo / "modules/viral_abundance/scripts/publish_default.py"),
            policy=_abundance_default,
            out=CTX.result("viral_abundance"),
        shell:
            "python {params.script:q} --policy {params.policy:q} --tables {input.tables:q} "
            "--status {input.status:q} --output {params.out:q} > {log:q} 2>&1"

    rule publish_abundance_set_product:
        input:
            catalog=_abundance_catalog,
            counts=lambda wc: CTX.viral_abundance("counts", _product_policy[wc.bundle_folder]),
            tpm=lambda wc: CTX.viral_abundance("tpm", _product_policy[wc.bundle_folder]),
            rpkm=lambda wc: CTX.viral_abundance("rpkm", _product_policy[wc.bundle_folder]),
            mean_depth=lambda wc: CTX.viral_abundance("mean_depth", _product_policy[wc.bundle_folder]),
            status=lambda wc: CTX.viral_abundance("status", _product_policy[wc.bundle_folder]),
        output:
            manifest=CTX.result("viral_abundance", "{bundle_folder}", "abundance-set.product.json"),
            status=CTX.result("viral_abundance", "{bundle_folder}", "abundance-status.product.json"),
        log:
            CTX.log("viral_abundance", "shared", "{bundle_folder}_product.log"),
        benchmark:
            CTX.log("viral_abundance", "shared", "{bundle_folder}_product.benchmark.tsv")
        wildcard_constraints:
            bundle_folder="|".join(_product_policy),
        conda:
            CTX.env("core-python")
        params:
            script=_product_script,
            policy=lambda wc: _product_policy[wc.bundle_folder],
        shell:
            "python {params.script:q} --policy {params.policy:q} --catalog {input.catalog:q} "
            "--source-status {input.status:q} --counts {input.counts:q} --tpm {input.tpm:q} "
            "--rpkm {input.rpkm:q} --mean-depth {input.mean_depth:q} --manifest {output.manifest:q} "
            "--status {output.status:q} > {log:q} 2>&1"

    rule publish_default_abundance_set_product:
        input:
            catalog=_abundance_catalog,
            counts=CTX.viral_abundance_copy("counts"),
            tpm=CTX.viral_abundance_copy("tpm"),
            rpkm=CTX.viral_abundance_copy("rpkm"),
            mean_depth=CTX.viral_abundance_copy("mean_depth"),
            status=CTX.viral_abundance_copy("status"),
            selected=CTX.result(
                "viral_abundance", _product_folders[_abundance_default], "abundance-set.product.json"
            ),
        output:
            manifest=CTX.result("viral_abundance", "abundance-set.product.json"),
            status=CTX.result("viral_abundance", "abundance-status.product.json"),
        log:
            CTX.log("viral_abundance", "shared", "default_product.log"),
        benchmark:
            CTX.log("viral_abundance", "shared", "default_product.benchmark.tsv")
        conda:
            CTX.env("core-python")
        params:
            script=_product_script,
            policy=_abundance_default,
        shell:
            "python {params.script:q} --policy {params.policy:q} --catalog {input.catalog:q} "
            "--source-status {input.status:q} --counts {input.counts:q} --tpm {input.tpm:q} "
            "--rpkm {input.rpkm:q} --mean-depth {input.mean_depth:q} --manifest {output.manifest:q} "
            "--status {output.status:q} --source-product {input.selected:q} > {log:q} 2>&1"

    if len(_abundance_coverm) == 2:

        rule viral_mapping_sensitivity:
            input:
                primary=CTX.viral_abundance("tpm", "primary"),
                strict=CTX.viral_abundance("tpm", "strict"),
            output:
                CTX.result("viral_abundance", "mapping_policy_sensitivity.tsv"),
            log:
                CTX.log("viral_abundance", "shared", "mapping_policy_sensitivity.log"),
            benchmark:
                CTX.log("viral_abundance", "shared", "mapping_policy_sensitivity.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                script=str(CTX.repo / "modules/viral_abundance/scripts/compare_policies.py"),
            shell:
                "python {params.script:q} --primary {input.primary:q} --strict {input.strict:q} "
                "--output {output:q} > {log:q} 2>&1"
