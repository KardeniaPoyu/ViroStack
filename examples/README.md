# Small synthetic examples

Run these commands from the repository in the controller environment with Python 3, PyYAML and Snakemake 9 (9.23.1 or newer). Choose a new directory **outside** the checkout:

```bash
python3 examples/create_demo.py --project /tmp/virome-demo
python3 scripts/pipeline.py check --config /tmp/virome-demo/configs/default/config.yaml
python3 scripts/pipeline.py plan --config /tmp/virome-demo/configs/default/config.yaml
python3 scripts/pipeline.py prepare --config /tmp/virome-demo/configs/default/config.yaml
# Optional, authorized real fastp execution after creating its Conda environment:
python3 scripts/pipeline.py prepare --config /tmp/virome-demo/configs/default/config.yaml --execute
python3 scripts/pipeline.py run --config /tmp/virome-demo/configs/default/config.yaml --profile profiles/local
```

The default configuration performs paired-read QC only. Four seeded, distinct synthetic fragments yield 120-base mate pairs with reverse-complement orientation and matching quality strings; they are test input, not biological evidence. The demo creates no databases and does not run automatically. `check` and `plan` do not invoke fastp. `run` writes its release, environment cache and outputs under the demo project. Review resource settings before running.

The generator also creates independent `configs/catalog` and `configs/annotation` directories and separate run paths. They are *configuration examples*, not no-database analyses:

- `catalog`: toy contigs → VirSorter2 → CheckV → dereplicated catalog. Register actual VirSorter2 and CheckV resources, their versions and required receipts in `configs/catalog/databases.yaml`; the bundled CheckV clustering helpers are used by default, with explicit overrides available.
- `annotation`: toy existing viral catalog → geNomad annotation. Register a real geNomad database, version and required receipt in `configs/annotation/databases.yaml`.

The initial `references/...` paths are intentionally absent. `check` reports missing paths until the required assets are configured. After setup, substitute the corresponding config below; if it fails, follow the diagnostic rather than creating empty placeholders:

```bash
python3 scripts/pipeline.py check --config /tmp/virome-demo/configs/catalog/config.yaml
python3 scripts/pipeline.py plan --config /tmp/virome-demo/configs/catalog/config.yaml
python3 scripts/pipeline.py check --config /tmp/virome-demo/configs/annotation/config.yaml
python3 scripts/pipeline.py plan --config /tmp/virome-demo/configs/annotation/config.yaml
```

See [database preparation](../docs/usage/databases.md) and [configuration](../config/README.md). The repetitive toy FASTA sequences illustrate input wiring only; they are not known viral positive controls and are unsuitable for biological evaluation. Creating the projects again at the same location refuses to overwrite the original configuration.
