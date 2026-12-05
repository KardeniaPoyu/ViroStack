"""Explicit curated homologous marker families; no universal virome tree."""

import re

from control.retained_feature_inputs import bind_retained_feature

if CTX.enabled("marker_tree"):
    MT = CTX.module("marker_tree")
    if not MT["families"]:
        raise ValueError("marker_tree requires at least one curated family")
    MT_FAMILIES = {}
    for row in MT["families"]:
        if not isinstance(row, dict) or set(row) != {"family", "references", "mapping", "reference_version"}:
            raise ValueError("Each marker family needs family, references, mapping and reference_version")
        name = row["family"]
        version = row["reference_version"]
        if (
            not isinstance(name, str)
            or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name)
            or name in MT_FAMILIES
        ):
            raise ValueError("Marker family IDs must be unique safe identifiers")
        if not isinstance(version, str) or not version.strip():
            raise ValueError("Marker reference version is required")
        MT_FAMILIES[name] = {
            "references": CTX.data_path(row["references"]),
            "mapping": CTX.data_path(row["mapping"]),
            "version": version,
        }
    if MT["proteins"]:
        MT_PROTEINS = CTX.data_path(MT["proteins"])
    else:
        MT_PROTEINS = CTX.proteins()
    MT_FEATURE = None
    if MT["quality_summary"]:
        MT_QUALITY = CTX.data_path(MT["quality_summary"])
    else:
        MT_FEATURE = bind_retained_feature(CTX, "representative_quality", ("quality",))
        MT_QUALITY = MT_FEATURE.files["quality"]
    MT_IDS = sorted(MT_FAMILIES)

    MT_QUALITY_VERIFICATION = []
    if MT_FEATURE:

        rule verify_quality_feature_for_marker_tree:
            input:
                [*MT_FEATURE.dependencies, *MT_FEATURE.files.values()],
            output:
                CTX.work("marker_tree", "quality_feature.verified.json"),
            log:
                CTX.log("marker_tree", "shared", "verify_quality_feature.log"),
            benchmark:
                CTX.log("marker_tree", "shared", "verify_quality_feature.benchmark.tsv"),
            conda:
                CTX.env("core-python")
            resources:
                mem_mb=128,
                runtime=5,
            params:
                script=CTX.script("lib/retained_feature_receipt.py"),
                binding=MT_FEATURE.json_binding(),
            shell:
                "python {params.script:q} --binding {params.binding:q} --out {output:q} > {log:q} 2>&1"

        MT_QUALITY_VERIFICATION = list(rules.verify_quality_feature_for_marker_tree.output)

    rule infer_marker_tree:
        input:
            proteins=MT_PROTEINS,
            quality=MT_QUALITY,
            quality_verification=MT_QUALITY_VERIFICATION,
            references=lambda wc: MT_FAMILIES[wc.family]["references"],
            mapping=lambda wc: MT_FAMILIES[wc.family]["mapping"],
        output:
            directory(CTX.result("marker_tree", "{family}")),
        log:
            CTX.log("marker_tree", "{family}", "tree.log"),
        benchmark:
            CTX.log("marker_tree", "{family}", "tree.benchmark.tsv")
        wildcard_constraints:
            family="|".join(re.escape(name) for name in MT_IDS),
        conda:
            CTX.env("marker-tree")
        threads: 4
        resources:
            mem_mb=16000,
            runtime=120,
            sample_slots=1,
        params:
            script=CTX.script("comparison/marker_tree.py"),
            version=lambda wc: MT_FAMILIES[wc.family]["version"],
        shell:
            "python {params.script:q} --proteins {input.proteins:q} --references {input.references:q} "
            "--mapping {input.mapping:q} --quality {input.quality:q} --family {wildcards.family:q} "
            "--reference-version {params.version:q} --outdir {output:q} --threads {threads} > {log:q} 2>&1"

    CTX.targets.extend(CTX.result("marker_tree", name) for name in MT_IDS)
