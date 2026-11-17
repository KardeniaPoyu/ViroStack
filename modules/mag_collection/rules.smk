"""Explicit pooling of completed candidate or quality-selected MAG sets."""

if CTX.enabled("mag_collection"):
    import sys

    sys.path.insert(0, str(REPO / "workflow/scripts/mag"))
    from collection import collection_inputs

    _collection_manifest = CTX.module("mag_collection").get("manifest")
    _collection_mode = CTX.module("mag_collection")["mode"]
    if _collection_mode not in ("selected", "candidates"):
        raise ValueError("mag_collection.mode must be selected or candidates")
    if not _collection_manifest:
        raise ValueError("mag_collection.manifest is required")
    _collection_manifest = CTX.data_path(_collection_manifest)
    _collection_sources = collection_inputs(_collection_manifest, CTX.project, _collection_mode)
    _collection_inputs = [
        CTX.data_path(str(p))
        for _, directory, metadata, files, assembly in _collection_sources
        for p in (directory, metadata, *files, *([assembly] if assembly else []))
    ]
    if _collection_mode == "selected":

        rule mag_collect_existing:
            input:
                manifest=_collection_manifest,
                sources=_collection_inputs,
            output:
                genomes=directory(CTX.result("mag_collection", "genomes")),
                quality=CTX.result("mag_collection", "quality.tsv"),
                mapping=CTX.result("mag_collection", "source_mapping.tsv"),
                provenance=CTX.result("mag_collection", "provenance.json"),
            log:
                CTX.log("mag_collection", "shared", "collect.log"),
            benchmark:
                CTX.log("mag_collection", "shared", "collect.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                script=CTX.script("mag/collection.py"),
                project=str(CTX.project),
            shell:
                "python {params.script:q} --mode selected --manifest {input.manifest:q} --project-root {params.project:q} --genomes-out {output.genomes:q} --quality-out {output.quality:q} --mapping-out {output.mapping:q} --provenance-out {output.provenance:q} > {log:q} 2>&1"

    else:

        rule mag_collect_candidates:
            input:
                manifest=_collection_manifest,
                sources=_collection_inputs,
            output:
                genomes=directory(CTX.result("mag_collection", "genomes")),
                contigs=CTX.result("mag_collection", "candidate_contig_to_bin.tsv"),
                mapping=CTX.result("mag_collection", "source_mapping.tsv"),
                provenance=CTX.result("mag_collection", "provenance.json"),
            log:
                CTX.log("mag_collection", "shared", "collect-candidates.log"),
            benchmark:
                CTX.log("mag_collection", "shared", "collect-candidates.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                script=CTX.script("mag/collection.py"),
                project=str(CTX.project),
            shell:
                "python {params.script:q} --mode candidates --manifest {input.manifest:q} --project-root {params.project:q} --genomes-out {output.genomes:q} --contig-out {output.contigs:q} --mapping-out {output.mapping:q} --provenance-out {output.provenance:q} > {log:q} 2>&1"

    CTX.targets.extend(
        selected_outputs(
            {
                "mag_collect_existing": _collection_mode == "selected",
                "mag_collect_candidates": _collection_mode == "candidates",
            }
        )
    )
