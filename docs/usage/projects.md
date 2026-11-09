# Projects, configurations and runs

One code version can serve many studies. A study can contain several analysis configurations and each configuration can produce separate runs. No global current-project file or directory scan determines what runs.

```text
study-a/
  samples.tsv
  configs/viral-catalog/config.yaml
  configs/annotation/config.yaml
  runs/catalog-001/
  runs/annotation-001/
  support/case-001/
```

Always specify the configuration entrypoint. `project.root` is resolved relative to the main configuration file if it is not absolute. Data paths are relative to that project root. References to module or database configuration files are relative to the file declaring them. The shell's current directory must not change this interpretation.

The sample table carries explicit file paths. Matching sample names in different projects are allowed; duplicate names within one table are not. Filenames do not define treatments, time points, replicates or lane merging.

Keep raw data outside run output directories. Share immutable reference versions and prepared environments; do not share writable run directories. A project may explicitly import completed products from another run, with their identity and source recorded. A matching filename is not proof of compatible content.

Adding samples requires a scientific choice: quantify them against an existing fixed catalog, or create a new catalog. Changing the catalog changes reference identity and may change membership, representatives and abundance denominators. Do not silently pool independent studies.

Old project configurations are independent copies, not live views of a new repository template. Upgrades generate a new configuration and a difference explanation; previous runs retain their effective configuration and code identity.
