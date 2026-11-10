# Environment specifications

These YAML files are candidate Linux x86_64 specifications. They are **not explicit package locks** and a successful solver run is not a tool or scientific test. Most scientific environments and complete workflows have not been installed or validated on real inputs. Do not advertise production readiness until the relevant checks pass.

Use Snakemake's rule-level Conda deployment (`--software-deployment-method conda`). Install the controller separately; the older Snakemake inside the VirSorter environment is a tool dependency, not the project controller. Only environments needed by the selected DAG should be created. Do not change a user-wide Conda configuration or overwrite an existing environment.

Most primary tool versions were recovered from source environment inventories. The following require a separate version/method review before release: CheckM2 1.1.0, KOfamScan 1.3.0 and inStrain 1.12.0. The source Slurm executor plugin pin was 2.7.1; the controller candidate uses 2.6.1 for the dependency compatibility reason below, and real site validation is still required. VIBRANT 1.2.1 is a candidate reconstruction of an externally installed code version; its historical environment package had a different version, so equivalence is **not claimed**. Model files, third-party source scripts and database versions are separate required assets.

The VIBRANT candidate uses Python 3.7 in accordance with its [Bioconda 1.2.1 dependency constraints](https://bioconda.github.io/recipes/vibrant/README.html); its caller wrapper and validator have only been checked statically for Python 3.7 compatibility. The candidate specifications for VIBRANT, CheckM2, KOfamScan and source-restored inStrain have successful isolated Conda dry-run solutions for their recorded YAML hashes. These solutions do not establish installation, reference compatibility or scientific equivalence.

The CheckV specification pins CheckV, DIAMOND, HMMER, pyrodigal and pyrodigal-gv to their source environment versions; CheckV uses the latter gene finder rather than invoking a Prodigal executable. Equal version pins do not guarantee identical Conda builds. The revised specification was installed and exercised with CheckV 1.1.1 and a registered v1.5 database on one small reference-and-synthetic fixture; this does not establish completeness accuracy or general scientific equivalence.

The abundance specification uses exact source-version matches for CoverM 0.8.0, BWA 0.7.19 and samtools 1.23.1 to prevent Conda prefix matching from selecting later patch versions. The revised specification was installed and used in a small synthetic two-sample mapping and quantification run; identical version pins do not guarantee identical builds or scientific equivalence.

The DIAMOND resource-builder environment pins `diamond==2.0.4` to match the recorded source tool version without Conda prefix matching. Its changed specification was installed and used for a small synthetic `makedb`/query integration check; earlier solve evidence belongs to the previous YAML bytes. This does not validate an official database or biological annotation. The preparation DAG assigns one thread to the builder and passes it through the manager to `diamond makedb --threads 1`.

The vConTACT3 candidate uses source-recorded version 3.2.4 and Python 3.10. Its post-deployment script installs the fixed source commit with pip `--no-deps`, checks dependencies and checks the CLI version. In one isolated Linux installation, `pip check`, version/help, MMseqs2 18.8cc5c and Networkit 11.0 checks passed. The 15 tracked source Python files, generated version file and HTML template matched the corresponding recorded source files. The source license and attribution remain subject to review before public distribution.

In that installation, the active Python distribution of `tqdm` was 4.66.3 and its 75 installed files were hashed. A retained Conda metadata record still named the transitive 4.70.0 package; that record does **not** establish the current distribution or ownership of the overwritten files. Record and inspect Conda and pip metadata separately. The candidate's pip build dependencies are not completely locked, and the reference database, gene-sharing execution and scientific results were not tested.

Snakemake hashes the post-deployment script with the YAML; a changed specification or source commit needs its own validation. Among the other rule environment specifications, 34 retain exact-SHA Conda dry-run evidence only. Catalog and DIAMOND have synthetic real-tool checks, core-python was installed and used in the abundance fixture, and CheckV and vConTACT3 have the separate observations above. This does not establish reference or scientific acceptance.

A Linux installation of the 34 solve-only specifications installed 31 whose main executables ran. Three ran into dependency defects, fixed here without changing tool versions: DRAM 1.4.6 and CONCOCT 1.1.0 import `pkg_resources`, which setuptools 81 and later no longer ship, so `dramv` and `mag-binning` pin `setuptools<81`; Bioconda provides HUMAnN 3.9 only as a Python 3.12 build, which was not importable in the former Python 3.10 environment (the source study's exported environment had the same mismatch), so `humann` now uses Python 3.12. These three changed specifications have not yet been reinstalled.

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
