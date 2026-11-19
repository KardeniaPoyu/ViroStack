# Mock15 validation: DeepVirFinder path

The paper validates ViroStack on the public mock phage community of Cook et al. 2024
(Microbial Genomics 10:001198, doi [10.1099/mgen.0.001198](https://doi.org/10.1099/mgen.0.001198))
instead of rerunning the study. This directory holds everything for that run except the data:

| File | What it is |
|---|---|
| `template/` | A project: `configs/mock15/config.yaml`, `configs/mock15/databases.yaml`, `samples.tsv` |
| `expected.yaml` | Expected results and tolerances, recorded on 2026-11-16 **before any run**, each value citing its table |
| `compare.py` | Read-only checker that scores a finished run against `expected.yaml`; imports no workflow code |

Detectors: **DeepVirFinder only** (work plan decision D4). VIBRANT and VirSorter2 join later as a
separate run with its own `run.directory`, after the VIBRANT database issue is described. Methods
text must say that this validation used DeepVirFinder alone.

The sample is ENA run **ERR10359658**: Illumina MiSeq, paired, the paper's Illumina library 3
(Table S3). The configuration is the `reads-to-votu-abundance` recipe with `vibrant: false` and
`virsorter2: false`, `assay: virome`, and a new run directory. Where ViroStack differs from the
paper's methods (MEGAHIT instead of SPAdes, length floors, mapping) is listed in `expected.yaml`
under `workflow_path.differs_from_paper`.

Nothing here has been run on real data yet. The owner steps below need approval for each download
and for the HPC submission.

## Owner steps

Run every command from the workflow checkout (or its frozen release) in the controller
environment, on Linux x86_64. Choose the project directory outside the checkout:

```bash
P=/data/projects/mock15          # your choice; must not exist yet
```

### 1. Create the project

```bash
test ! -e "$P" && cp -R examples/mock15/template "$P"
cp examples/mock15/expected.yaml "$P/expected.yaml"   # the frozen expectation travels with the project
```

### 2. Download the reads (needs approval: 2 files, 467,159,492 bytes, about 467 MB)

Sizes and MD5 are from the ENA file report for ERR10359658 (read 2026-11-16): read count
2,537,368, base count 540,787,645, study PRJEB56639.

| File | Bytes | MD5 |
|---|---|---|
| `ERR10359658_1.fastq.gz` | 221,718,556 | `c9c1d7fe6325f4764434e5178b100da6` |
| `ERR10359658_2.fastq.gz` | 245,440,936 | `74620028ebac16b18a3801c511a415c8` |

```bash
mkdir -p "$P/reads" && cd "$P/reads"
curl -fLO https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR103/058/ERR10359658/ERR10359658_1.fastq.gz
curl -fLO https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR103/058/ERR10359658/ERR10359658_2.fastq.gz
printf '%s  %s\n' c9c1d7fe6325f4764434e5178b100da6 ERR10359658_1.fastq.gz \
  74620028ebac16b18a3801c511a415c8 ERR10359658_2.fastq.gz | md5sum -c -
cd -
```

Both lines must say `OK`. On a slow link, see
[transferring data](../../skills/virome-use/references/transferring-data.md).

### 3. Register `dvf_models` (needs approval: licence and download)

The models are USC-RL v1.0, academic or non-commercial use only. Confirm that, then follow
[`dvf_models`](../../docs/usage/resource-acquisition.md#dvf_models) (clone the pinned commit
`6bc7895b9f0cb99c352ffa234caefd04b299dc61`, check `models.sha256`, four `.pth` files of
4,174,359 bytes each). If a checked copy already exists on the cluster, register that instead:

```bash
python workflow/scripts/databases/manage.py register --resource dvf_models \
  --source MODELS_DIR --receipt "$P/configs/mock15/receipts/dvf_models.json" \
  --write-config "$P/configs/mock15/databases.yaml"
```

Record the source, the licence and the confirmation in `$P/PLAN.md`.

### 4. Build `checkv` (needs approval: 1,681,539,865 bytes, about 1.7 GB archive)

The size is the `Content-Length` of `checkv-db-v1.5.tar.gz` on portal.nersc.gov (2026-11-16);
the extracted database needs more space. `REF_ROOT` is your database root outside the checkout.

```bash
python workflow/scripts/databases/manage.py plan  --resource checkv --root REF_ROOT
python workflow/scripts/databases/manage.py fetch --resource checkv --root REF_ROOT
python workflow/scripts/databases/manage.py build --resource checkv --root REF_ROOT --threads 1 \
  --write-config "$P/configs/mock15/databases.yaml"
```

### 5. Check, preview, submit (needs approval: HPC submission)

```bash
C="$P/configs/mock15/config.yaml"
python scripts/pipeline.py check --config "$C"       # must report nothing missing
cp -r profiles/slurm "$P/profiles/slurm"              # then set account and partition in the copy
python scripts/pipeline.py plan --config "$C" --profile "$P/profiles/slurm"
python scripts/pipeline.py prepare --config "$C" --profile "$P/profiles/slurm" --execute
python scripts/pipeline.py run --config "$C" --profile "$P/profiles/slurm"
python scripts/pipeline.py status --run "$P/runs/mock15-dvf-001" --json
```

Keep the controller alive for the whole run
([Slurm and profiles](../../skills/virome-use/references/slurm-and-profiles.md)). Work package B2
runs this under the project lock of work package A1; once A1 is merged, create the lock as its
documentation says before `run`.

### 6. Compare with the expectation

`compare.py` needs to know which vOTU belongs to which mock genome, so it reads a BLAST table of
the vOTU representatives against the 15 reference genomes. Build `references.fna` with the
`reference_ids` of `expected.yaml` as FASTA IDs (needs approval: 13 small GenBank records, about
1.4 MB):

```bash
curl -fsS "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=fasta&retmode=text&id=MN602267.1,OQ376858.1,OQ376857.1,NC_048203.1,NC_048202.1,NC_048206.1,NC_048204.1,NC_054895.1,NC_013085.1,LR027390.1,NC_001697.1,NC_001422.1,NC_024144.1" \
  > "$P/references.fna"
grep -c '>' "$P/references.fna"                      # 13
```

`vB_Vpa_sm033` (320,253 bp) and `vB_VpaS_sm032` (79,660 bp) are not in GenBank under these names.
Ask the authors for them and append them with the headers `>vB_Vpa_sm033` and `>vB_VpaS_sm032`.
Without them, compare.py reports vB_Vpa_sm033 as missed, and its result must say why.

Then align and score (any BLAST+ 2.x; the workflow's `seqkit-blast` environment has one):

```bash
R="$P/runs/mock15-dvf-001"
blastn -task megablast -query "$R/results/viral_catalog/representatives.fna" \
  -subject "$P/references.fna" -evalue 1e-10 \
  -outfmt "6 qseqid sseqid pident length qstart qend sstart send qlen slen evalue bitscore" \
  > "$P/mock15_hits.tsv"
python examples/mock15/compare.py --run "$R" --hits "$P/mock15_hits.tsv" \
  --expected "$P/expected.yaml" --json "$P/mock15_comparison.json"
```

Exit status 0 means every scored check matches `expected.yaml`; 1 means at least one differs;
2 means an input is missing. A difference is a result to report, with its cause, not a reason to
change `expected.yaml` or the configuration. Record the comparison in the evidence file only after
the owner has reviewed it (work package B2).

## What compare.py scores

A representative belongs to a mock genome when at least 80% of its length aligns to that genome at
95% identity or more; otherwise it is "unassigned" (host fragments, chimeras). For each genome it
reports the largest fraction of the genome covered by one representative, the CheckV class of that
representative, and the summed TPM of all its representatives. The TPM is that of the run's own
default abundance policy, read from the effective configuration its latest attempt recorded, in that
policy's folder (CoverM `primary` under `results/viral_abundance/coverm_primary/` for the template;
`breadth_filtered/` for a run configured with it, or the unprefixed `breadth_filtered` matrix in a run of
a release before the per-policy folders; a configuration that names no policy is read as
`breadth_filtered`); the report names the policy and the file.
Scored checks, with the tolerances fixed in `expected.yaml`:

| Check | Expectation | Source |
|---|---|---|
| `near_complete_recovery` | at least 3 of vB_Vpa_sm033, DSS3_PM1, PARMAL1, KUW1 covered 97% or more by one representative | S6; 3-5 complete genomes per Illumina library (text); 97% rule (Fig. 3 legend) |
| `recovered_present` | vB_Eco_mar003J3 has at least one representative | S6 (99.8% genome fraction, longest contig 83.5%) |
| `absent_not_detected` | no representative for vB_Eco_mar005P1, HP1, phiX174, CDMH1 | S4 (under 1% read coverage) |
| `checkv_class` | near-complete genomes are CheckV Complete or High-quality | derived from S6; the paper ran no CheckV quality |
| `abundance_rank` | TPM order matches the library-3 read depth for pairs at least 2-fold apart | S4 Depth |

The fragmented genomes (vB_EcoS_swan01, J1/J2, vB_Eco_SLUR29, vB_VpaS_sm032, S-RSM4) are reported
but not scored. J1 and J2 are identical (S2) and count as one group. What could not be determined
from the paper is listed in `expected.yaml` under `could_not_determine`.

Tests on hand-made tables: `tests/test_mock15_compare.py`.
