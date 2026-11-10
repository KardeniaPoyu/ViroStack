rule prepare_database:
    input:
        registry=REGISTRY,
        script=str(REPO / 'workflow/scripts/databases/manage.py'),
    output:
        str(OPERATION_ROOT / '{resource}' / '{version}' / 'operation.json'),
    wildcard_constraints:
        resource='|'.join(SELECTED_RESOURCES),
        version='[A-Za-z0-9][A-Za-z0-9_.-]*',
    params:
        root=str(RAW_RESOURCE_ROOT),
    threads: 1
    resources:
        mem_mb=8000,
        runtime=1440,
        disk_mb=100000,
        sample_slots=1,
    conda:
        lambda wildcards: str(REPO / 'workflow/envs' / (builder_environment(RESOURCE_SPECS[wildcards.resource]) + '.yaml'))
    log:
        str(OPERATION_ROOT / 'logs' / '{resource}-{version}.log'),
    shell:
        r'''python {input.script:q} check-output-root --registry {input.registry:q} --resource {wildcards.resource:q} --expected-version {wildcards.version:q} --root {params.root:q} > /dev/null
        mkdir -p "$(dirname {log:q})"
        python {input.script:q} build --registry {input.registry:q} --resource {wildcards.resource:q} --expected-version {wildcards.version:q} --root {params.root:q} --threads {threads} --operation-receipt {output:q} > {log:q} 2>&1'''
