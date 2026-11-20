if CTX.enabled("report"):
    # Snapshot the science targets before appending this report's own target.
    report_products = list(CTX.targets)

    rule report:
        input:
            products=report_products,
        output:
            html=str(CTX.run / "report/index.html"),
        log:
            CTX.log("report", "render.log"),
        benchmark:
            CTX.log("report", "render.benchmark.tsv")
        conda:
            CTX.env("core-python")
        threads: 1
        resources:
            mem_mb=512,
            runtime=10,
        params:
            python=sys.executable,
            script=str(CTX.repo / "modules/report/scripts/render.py"),
            run=str(CTX.run),
            title=CTX.module("report")["title"],
            max_rows=CTX.module("report")["max_rows"],
        shell:
            "{params.python:q} {params.script:q} --run {params.run:q} --title {params.title:q} --max-rows {params.max_rows} > {log:q} 2>&1"

    CTX.targets.append(str(CTX.run / "report/index.html"))
