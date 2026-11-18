# Synthetic catalog smoke example

This example starts from three deterministic, synthetic nucleotide sequences: two identical sequences from different samples and one unrelated sequence. They are explicitly supplied as candidate inputs; they are **not asserted to be viruses**. The example enables only `viral_catalog`, needs no reference database or models, and uses the bundled ANI code (ViroStack's pair ANI and the CheckV-derived `aniclust`); it does not run CheckV or fabricate quality results. The checker verifies two expected clusters, complete member/representative identity and the latest workflow attempt's recorded success without an active writer. A scheduler's terminal state, when applicable, must be checked separately.

Use a compatible Linux x86_64 controller with Snakemake 9 (9.23.1 or newer) and Conda as described in [environment setup](../../workflow/envs/README.md). From the checkout or a frozen release, choose a **new, nonexistent directory outside the source tree** whose parent already exists. The generator refuses to overwrite a directory and checks the generated input hashes against the recorded fixture:

```bash
catalog_project=/path/to/new/catalog-smoke
python examples/catalog-smoke/create_project.py --project "$catalog_project"
python scripts/pipeline.py check --config "$catalog_project/config.yaml"
python scripts/pipeline.py plan --config "$catalog_project/config.yaml" --profile "$catalog_project/profile"
```

Review the plan and authorize environment creation and execution under the site's policy. On a cluster, use an appropriate allocated compute node; the included profile is **local** and does not submit a Slurm job. It declares one core and a 3500 MB Snakemake scheduling resource for this tiny fixture; this is not a process memory limit or production sizing advice.

```bash
python scripts/pipeline.py prepare --config "$catalog_project/config.yaml" --profile "$catalog_project/profile" --execute
python scripts/pipeline.py run --config "$catalog_project/config.yaml" --profile "$catalog_project/profile"
python "$catalog_project/check_expected.py" --project "$catalog_project"
```

The generator writes a separate run directory and the exact synthetic inputs; it does not create a success marker or run any tool. If generation fails after creating its new destination, it leaves that directory for inspection rather than deleting it. The read-only checker only reports success after examining actual workflow products.

A frozen Linux release ran this fixture with real BLAST and ANI tools, including independent same-node projects sharing a prepared environment, before the 2026-11-19 change of the default pair ANI method ([evidence](../../docs/development/evidence.md), `viral_catalog`). Two identical sequences give 100% identity and coverage with either method, so the expected clusters are the same.
