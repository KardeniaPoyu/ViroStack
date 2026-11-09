# Environment specifications

These YAML files are candidate Linux x86_64 specifications. They are **not explicit package locks** and a successful solver run is not a tool or scientific test. The current source migration has not completed clean Linux builds or real Slurm validation. Do not advertise production readiness until those checks pass.

Use Snakemake's rule-level Conda deployment (`--software-deployment-method conda`). Install the controller separately; the older Snakemake inside the VirSorter environment is a tool dependency, not the project controller. Only environments needed by the selected DAG should be created. Do not change a user-wide Conda configuration or overwrite an existing environment.

Most primary tool versions were recovered from source environment inventories. The following require a separate version/method review before release: CheckM2 1.1.0, KOfamScan 1.3.0 and inStrain 1.9.0. The source Slurm executor plugin pin was 2.7.1; the controller candidate uses 2.6.1 for the dependency compatibility reason below, and real site validation is still required. VIBRANT 1.2.1 is a candidate reconstruction of an externally installed code version; its historical environment package had a different version, so equivalence is **not claimed**. Model files, third-party source scripts and database versions are separate required assets.

After validation, record exact package URLs/hashes and pip distributions for Linux, plus the external source/model identities. Store generated platform locks beside their specification. Do not manually invent lock files, and do not silently re-solve old projects against newer packages. Environment caches may be shared only after preparation is complete; analysis must not mutate shared environments.

For Snakemake 9.23.1 Conda deployment, check the actual executable with `conda --version` and use Conda 24.7.1 or newer in the controller environment. Do not assume a cluster default is recent enough or upgrade a shared/global installation; arrange a separate compatible installation under the site policy.

The original controller inventory pins Slurm executor plugin 2.7.1, but [its published dependency metadata](https://pypi.org/pypi/snakemake-executor-plugin-slurm/2.7.1/json) requires PyYAML >=6.0.3. That conflicts with this candidate's PyYAML 6.0.2 pin. The candidate therefore uses Slurm plugin 2.6.1, whose [published metadata](https://pypi.org/pypi/snakemake-executor-plugin-slurm/2.6.1/json) permits PyYAML 6.0.2 and compatible Snakemake interface ranges. This is an explicit controller plugin version change, not a scientific-tool change. The source also pins cluster-generic plugin 1.0.9 for sites whose Slurm submission policy rejects the Slurm plugin's automatic `--comment`; both plugins require real site testing before readiness claims.

Create the Conda base from `controller.yaml` in a fresh prefix. Then, from this repository root, install the exact plugins with the checked-in constraints and run a consistency check:

```bash
controller=/path/to/new/controller-prefix
"$controller/bin/python" -m pip install --constraint workflow/envs/controller-pip-constraints.txt \
  'snakemake-executor-plugin-slurm==2.6.1' \
  'snakemake-executor-plugin-cluster-generic==1.0.9'
"$controller/bin/python" -m pip check
```

The `controller.yaml` Conda step and constrained pip step are one candidate environment specification; do not omit the latter. The constraints protect Snakemake 9.23.1, PyYAML 6.0.2 and packaging 25.0 from pip upgrades. Use a new prefix on retries; preserve failed environments and their logs for diagnosis.
