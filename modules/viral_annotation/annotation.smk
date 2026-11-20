"""Selected annotation tools have independent dependencies and native evidence."""

import json
import shlex

# DRAM 1.4.6 cannot set the A and T auxiliary flags; every DRAM-v consumer reads
# the corrected table from CTX.dramv_annotations(), never the native one.
DRAMV_NATIVE = CTX.dramv_native()
if DRAMV_NATIVE is not None:
    DRAMV_ANNOTATIONS = CTX.dramv_annotations()
    DRAMV_AUDIT = str(Path(DRAMV_ANNOTATIONS).parent / "flag_correction")
    # The producer's status says whether DRAM-v ran (an empty catalog writes no_candidates);
    # an imported table has no producer status.
    DRAMV_PRODUCER_STATUS = (
        CTX.result("viral_annotation", "dramv", "status.json")
        if DRAMV_NATIVE == CTX.result("viral_annotation", "dramv", "native.tsv")
        else None
    )

    rule dramv_flag_correction:
        input:
            native=DRAMV_NATIVE,
            producer_status=[DRAMV_PRODUCER_STATUS] if DRAMV_PRODUCER_STATUS else [],
        output:
            annotations=DRAMV_ANNOTATIONS,
            delta=f"{DRAMV_AUDIT}/flag_delta.tsv",
            gained=f"{DRAMV_AUDIT}/gained_genes.tsv",
            status=f"{DRAMV_AUDIT}/status.json",
        log:
            CTX.log("dramv_flag_correction", "flag_correction.log"),
        benchmark:
            CTX.log("dramv_flag_correction", "flag_correction.benchmark.tsv")
        conda:
            CTX.env("dramv")
        threads: 1
        resources:
            mem_mb=4000,
            runtime=60,
        params:
            script=str(CTX.repo / "modules/viral_annotation/scripts/dramv_flags.py"),
            audit=DRAMV_AUDIT,
            # Leading space so the command of an imported table stays as it was.
            producer_status=(
                f" {shlex.join(['--producer-status', DRAMV_PRODUCER_STATUS])}"
                if DRAMV_PRODUCER_STATUS
                else ""
            ),
        shell:
            "python {params.script:q} --native {input.native:q} --output {output.annotations:q} "
            "--audit {params.audit:q}{params.producer_status} > {log:q} 2>&1"

    if DRAMV_NATIVE == CTX.result("viral_annotation", "dramv", "native.tsv"):
        CTX.targets.extend(list(rules.dramv_flag_correction.output))
