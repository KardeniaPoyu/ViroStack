# Execution profiles

`local/` is a small Linux execution example. `slurm/` uses the official Slurm executor plugin without selecting a real account or partition. `slurm-generic/` adapts the cluster-generic executor for sites where the official plugin cannot submit; `site.example/` is a private-site template with explicit replacement fields. Copy a profile to a user-controlled location before adding site details.

Profiles set executor, concurrency, memory, runtime and latency. Scientific thresholds and selected modules remain in the project configuration. Increasing a tool's thread count is not automatically scientifically neutral; only documented scheduling-only fields may change during a same-run retry.

For HPC, install the controller where it may submit jobs. All workers must see code releases, project inputs, environments and databases at the configured paths. Keep per-job temporary files under an appropriate run-specific location. Do not copy another site's account, node names or partition assumptions.

The workflow caps OpenMP, OpenBLAS, MKL, NumExpr and Go library threads to avoid nested-thread multiplication. Also cap job concurrency (`jobs`, `sample_slots`) and account for all concurrently running projects. A profile's resource ceiling applies to that workflow invocation, not to every job in an account.

Verify real Slurm behavior with a small pilot. A successful local dry-run does not establish submission, shared-filesystem locking, node environment visibility or log correctness. The example profiles have not been validated against a production scheduler in this checkout.

## Cluster-generic Slurm adapter

This candidate uses the cluster-generic executor with ordinary job completion monitoring; it does not implement scheduling or immediate submission. It is intended for sites whose scheduler policy rejects the official plugin's submission flags. Install the controller and both pinned plugins as described in [environment setup](../workflow/envs/README.md). Freeze the code, then generate a private profile using the controller's Python and the adapter directory **inside that same fixed release**. Invoke the helper from the frozen release so it does not create a different release or use adapters from another path:

```bash
release=$(/path/to/controller/bin/python scripts/pipeline.py release --output /path/to/project/.workflow/releases)
/path/to/controller/bin/python "$release/profiles/slurm-generic/configure.py" \
  --adapter-dir "$release/profiles/slurm-generic" \
  --output /path/to/project/profiles/slurm-generic --jobs 4 --sample-slots 1 \
  --partition YOUR_PARTITION --account YOUR_ACCOUNT \
  --set-resource qc_reads:runtime=10 --set-resource qc_reads:mem_mb=4000
/path/to/controller/bin/python "$release/scripts/pipeline.py" plan \
  --config /path/to/project/configs/default/config.yaml --profile /path/to/project/profiles/slurm-generic
# Only when execution is authorized:
/path/to/controller/bin/python "$release/scripts/pipeline.py" run \
  --config /path/to/project/configs/default/config.yaml --profile /path/to/project/profiles/slurm-generic
```

Omit `--partition` or `--account` when the site's defaults apply. Choose limits and resource settings for the site; repeat `--set-resource RULE:runtime=MINUTES` or `--set-resource RULE:mem_mb=MB` for scheduling-only rule overrides. The release-bound jobscript caps library threads and defaults to warning above 2000 and stopping its command group above 3000 account threads on the node. `VIROME_THREAD_WARN`, `VIROME_THREAD_STOP` and `VIROME_THREAD_POLL_SECONDS` may lower those thresholds or set a 2–30 second interval, subject to template safety limits. Fork/thread exhaustion cancels only the numeric current Slurm job and requests node status; `mem_mb` and `runtime` are per job, in MB and minutes. The generator verifies the complete release and records its release ID, absolute path, adapter hashes and controller interpreter in `profile-binding.json`; it refuses to overwrite a profile. The execution entrypoint checks this binding and its configured commands against the actual run release before submission. If code or adapter identity changes, generate a new profile for the new release; do not silently keep an old adapter while recording new code. Update by generating a new profile and keep the old release stable for its jobs. Scheduler stdout/stderr go to the current run's `logs/scheduler/`; the run's normal tool logs are separate. Failed accounting queries, missing records and unknown states are errors, not successes. A completed allocation is accepted only with exit code `0:0`. For native Snakemake execution, invoke the Snakefile from the same frozen release and use its matching bound profile; a development checkout or a different release must not use that profile. The site must provide `sbatch`, `sacct` and `scancel` on PATH.

The status adapter derives from `jdblischak/smk-simple-slurm` under CC0 1.0; its [license text](slurm-generic/STATUS-LICENSE) is retained. This attribution does not resolve the other code and data licenses or authorize a public release. A synthetic QC pilot used this adapter on a specific earlier frozen release and site; see [implementation status](../docs/development/implementation-status.md). Other releases and sites require their own pilot.
