"""Copy a supplied toy table into a catalog-bound feature product."""

if CTX.enabled("fixture_observations"):
    _observation_settings = CTX.module("fixture_observations")
    if not _observation_settings["observations"]:
        raise ValueError("fixture_observations requires a saved observations table")

    rule fixture_observations:
        input:
            catalog=CTX.input_product("viral_catalog"),
            observations=CTX.data_path(_observation_settings["observations"]),
        output:
            table=ensure(
                CTX.result("fixture_observations", "observations.tsv"), non_empty=True
            ),
            status=ensure(
                CTX.result("fixture_observations", "status.json"), non_empty=True
            ),
        log:
            CTX.log("fixture_observations", "publish.log"),
        benchmark:
            CTX.log("fixture_observations", "publish.benchmark.tsv")
        conda:
            CTX.env("core-python")
        params:
            script=str(REPO / "modules/fixture_observations/scripts/publish.py"),
        shell:
            "python {params.script:q} --catalog {input.catalog:q} --observations {input.observations:q} "
            "--table {output.table:q} --status {output.status:q} > {log:q} 2>&1"

    CTX.targets.extend(list(rules.fixture_observations.output))
