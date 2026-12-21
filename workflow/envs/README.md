# Environment specifications

These YAML files are Linux x86_64 Conda specifications for rule-level deployment
(`--software-deployment-method conda`). A YAML pins the tool versions; where a
`NAME.linux-64.pin.txt` sits next to it, Snakemake installs exactly the packages listed there
(URL and MD5 of each) instead of solving the YAML. The pin files come from HPC installations
where the environment installed and its smoke commands passed, and they satisfy today's YAMLs
(`tests/test_envlock.py`);
`pipeline.py envs status` lists which environments are locked, and `envs lock` writes new pin files
from environments that work. The unpinned ones still solve from the YAML. Which
environments have been solved, installed or run is recorded in
[evidence](../../docs/development/evidence.md). Only environments needed by the selected DAG are
created; `prepare --execute` creates them and runs the smoke commands in `smoke.yaml`.

## Controller

The controller (Snakemake with executor plugins) is a separate environment. The workflow accepts
any final Snakemake 9 release from 9.23.1 on; the files here install 9.27.1 (since 2026-11-16; the
real-tool runs in the evidence table used 9.23.1, and the HPC end-to-end test has not been repeated
on 9.27.1), and CI also tests the newest 9.x on Python 3.12, 3.13 and 3.14 (with numpy 1 or 2
for the test suite). Snakemake 10 is refused until tested. The older
Snakemake inside the VirSorter environment is a tool dependency. Create the Conda base from
`controller.yaml` in a fresh prefix, then, from the repository root, install the plugins with the
checked-in constraints:

```bash
controller=/path/to/new/controller-prefix
conda env create -p "$controller" -f workflow/envs/controller.yaml
"$controller/bin/python" -m pip install --constraint workflow/envs/controller-pip-constraints.txt \
  'snakemake-executor-plugin-slurm==2.6.1' \
  'snakemake-executor-plugin-cluster-generic==1.0.9'
"$controller/bin/python" -m pip check
```

The Conda step and the constrained pip step together are the controller specification; the
constraints keep Snakemake 9.27.1, PyYAML 6.0.2 and packaging 25.0 from being upgraded by pip. Use a
new prefix on retries and keep failed ones for diagnosis. Rule deployment needs Conda 24.7.1 or newer
(`conda --version`); if the cluster default is older, install a separate one under site policy rather
than upgrading a shared installation.

The source controller pinned Slurm plugin 2.7.1, but [its metadata](https://pypi.org/pypi/snakemake-executor-plugin-slurm/2.7.1/json)
requires PyYAML >=6.0.3, which conflicts with the PyYAML 6.0.2 pin; 2.6.1
([metadata](https://pypi.org/pypi/snakemake-executor-plugin-slurm/2.6.1/json)) is compatible. This is
a controller change, not a scientific-tool change. The cluster-generic plugin 1.0.9 is for sites
whose Slurm policy rejects the Slurm plugin's automatic `--comment`.

## Tool versions and notes

Most tool versions come from the source environment inventories. Equal version pins do not
guarantee identical Conda builds.

- **Pending version review:** CheckM2 1.1.0, KOfamScan 1.3.0 and inStrain 1.12.0 (source-restored,
  Python 3.14).
- **VIBRANT 1.2.1** reconstructs an externally installed code version (the historical environment
  package had a different version). It uses Python 3.7 per its
  [Bioconda dependency constraints](https://bioconda.github.io/recipes/vibrant/README.html); the
  caller wrapper and validator were checked statically for Python 3.7.
- **VirSorter2 2.2.4** runs with `--use-conda-off`, so its rules use this environment instead of one
  it would solve from its own `vs2.yaml` inside the database folder. The YAML therefore also pins the
  tools of `vs2.yaml` (HMMER, Prodigal, LAST, scikit-learn 0.22.1 for the pickled classifiers, Python
  3.8 and the libraries) at the versions of the source study's VirSorter2 rule environment, with
  OpenBLAS, and `snakemake-minimal` 5.26.0 as the nested scheduler.
- **CheckV** pins CheckV, DIAMOND, HMMER, pyrodigal and pyrodigal-gv to the source versions;
  CheckV uses pyrodigal-gv rather than a Prodigal executable.
- **Abundance** uses exact matches for CoverM 0.8.0, BWA 0.7.19 and samtools 1.23.1 so Conda prefix
  matching cannot pick later patch versions.
- **CoverM** (`coverm`, used by `mag_abundance`) also pins strobealign 0.18.0, the version of the
  source study's environment: CoverM `genome` maps reads with strobealign, and 0.20.0 changed about 1 %
  of each MAG's values on the pilot's two samples (2026-11-24). The `abundance` environment keeps
  strobealign 0.20.0 in its lock, because its CoverM reads BWA alignments and never calls it.
- **GTDB-Tk** has two environments because each version reads only certain GTDB releases
  ([upstream table](https://ecogenomics.github.io/GTDBTk/installing/index.html#gtdb-tk-reference-data)):
  `gtdbtk` (2.7.2) for r232, used by `mag_catalog` taxonomy and r232 host trees, and `gtdbtk_r226`
  (2.6.1, the last version that reads r226) for the r226 host trees that match the iPHoP Jun25
  database.
- **DIAMOND builder** pins `diamond=2.0.4`; the preparation DAG gives it one thread
  (`diamond makedb --threads 1`).
- **vConTACT3 3.2.4** (Python 3.10): the post-deployment script installs the fixed source commit
  with pip `--no-deps`, then checks dependencies and the CLI version. Snakemake hashes this script
  with the YAML, and so do the plan fingerprint, the reuse comparison and the smoke-test record. The pip build dependencies are not fully locked; inspect Conda and pip metadata
  separately, because a Conda record can name a package version that pip has since replaced.
- **DRAM 1.4.6 GenBank export patch** (`dramv`): Conda installs bioconda's DRAM 1.4.6 from the pin
  file; `dramv.post-deploy.sh` then installs the ViroStack patch release
  [`v1.4.6-virostack.1`](https://github.com/skitse/DRAM/releases/tag/v1.4.6-virostack.1) over it
  with pip `--no-deps`, after checking the file's SHA-256, and checks the result. Only
  `make_gbk_from_gff_and_fasta` changes: 1.4.6 rescanned the whole input for every scaffold, so the
  GenBank export of a large catalogue ran for days ([#9](https://github.com/skitse/ViroStack/issues/9);
  what changes and the evidence: `VIROSTACK.md` in that release). The package still reports
  `__version__` 1.4.6, which DRAM writes into database configs; the distribution reads
  `1.4.6+virostack.1`. The script downloads the release from GitHub. To build without GitHub
  access, download the release file on another machine, copy it to the build host and set
  `VIROSTACK_DRAM_SDIST=/path/to/dram_bio-1.4.6+virostack.1.tar.gz` in the shell that runs
  `pipeline.py`; the hash is checked either way.
- **Dependency fixes without version changes:** DRAM 1.4.6 and CONCOCT 1.1.0 import
  `pkg_resources`, which setuptools 81+ no longer ships, so `dramv` and `mag-binning` pin
  `setuptools<81`. Bioconda ships HUMAnN 3.9 only for Python 3.12, so `humann` uses Python 3.12
  (the source study's Python 3.10 environment had the same mismatch). PhaBOX 2.1.13 writes a
  string into an integer column when it builds genus-level clusters in PhaGCN, which pandas 3
  refuses (`Invalid value 'known_genus' for dtype 'int64'`); the first locked `phabox` environment
  had pandas 3.0.6 and its `--help` smoke command did not reach that code, so `phabox` pins
  `pandas<3` (2026-11-23, after the paper pilot failed there). A Linux installation of the
  34 solve-only specifications installed 31 whose main executables ran; these three fixes address
  the rest and have not been reinstalled yet.

## Locks and sharing

After validation, record exact Linux package URLs/hashes and pip distributions beside each
specification, plus the external source and model identities. Old projects are never re-solved
against newer packages. Environment caches are shared only after preparation completes; analyses
do not modify them, and no step changes a user-wide Conda configuration.
