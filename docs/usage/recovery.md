# Recovery, diagnosis and patch releases

## Start with `status`

Errors printed by `pipeline.py` carry a code and a `NEXT:` line; the full list is in [error codes](errors.md).

```bash
python scripts/pipeline.py status --run /data/study-a/runs/catalog-001 [--config EDITABLE.yaml] [--json]
```

`status` is read-only: it never modifies the run, clears a guard or starts Snakemake. It reports run identity (project, release and whether it still verifies, the frozen configuration named in the latest Snakemake log), every attempt (failed ones are never hidden), the writer guard, the failed rules of the latest attempt with their wildcards, declared log files and the last 20 lines of each, the recorded state of every selected module (`unknown` when no `status.json` exists), and one final `NEXT:` line. Use `--json` for agents. Pass `--config` with the editable configuration to detect changes (assay, module settings, inputs, sample table) since the run began. The exit code is 0 whenever a report was produced and 2 only when `--run` is not a run directory.

Decision table behind `NEXT:` (first matching row):

| Condition | NEXT |
|---|---|
| No attempt and no guard | `run --config CONFIG` |
| Guard held, recorded pid alive on this host | `wait`; check `status` again later, never start another run |
| Guard held, recorded host is this host, pid dead (stale) | `release-guard --run RUN --confirm-stale` |
| Guard held, recorded on another host | verify the process/Slurm job there (`squeue -j JOB`, `ps -p PID`), then run `release-guard` on that host |
| Guard present, owner record unreadable | inspect by hand; no automated clearing |
| Latest attempt failed or interrupted, but the recorded release is missing or fails verification | new run with a new `run.directory`; do not resume |
| Latest attempt failed or succeeded and `--config` differs from the recorded run | new run with a new `run.directory` |
| Latest attempt failed or interrupted, identity unchanged | `resume --config CONFIG` |
| Latest attempt succeeded | results under `RUN/results`, report at `RUN/report/index.html` |

Without `--config`, drift cannot be checked and a failed run's NEXT is `resume`; if you edited anything since, check with `--config` or choose a new run. `interrupted` means an attempt record still says `running` but its guard is gone.

### Writer guard

Starting an attempt creates the directory `RUN/.writer` containing `owner.json` with the attempt id, pid, hostname, `SLURM_JOB_ID` (if any) and start time. A normal finish (success or failure) removes it. A killed controller leaves it behind. `status` judges it stale only when the recorded hostname equals the current host and `kill(pid, 0)` finds no process; for any other host liveness is `unknown_other_host`, because a process cannot be checked remotely. Pid reuse after a reboot is possible but rare; confirm with `ps`/Slurm if the pid looks plausible.

```bash
python scripts/pipeline.py release-guard --run RUN --confirm-stale
```

`release-guard` refuses unless the guard exists, its recorded host is this host and the pid is not alive (unreadable owners and other hosts are refused). On success it writes `RUN/provenance/guard-releases/<time>-<id>.json` (owner record, user, host, criterion), marks the abandoned attempt `failed` with `interrupted: true`, updates `latest-attempt.json`, and removes the guard. It does not delete results or work files. Do not remove `.writer` by hand when this command applies.

First identify the machine, code release, effective run configuration, scheduler job and actual writer state. Use the recorded configuration for the failed run, not only the editable configuration that may have changed afterwards.

| Change | Action |
|---|---|
| Same code, inputs and science settings; transient failure | Retry the same run with a new attempt record |
| Permitted scheduler memory/runtime adjustment | Retry the same run and retain the resource difference |
| Code, tool parameter, model, input or database identity changes | New release/run, explicit reuse of proven unaffected products |
| Additional analysis module | New run, explicitly attach completed upstream products |
| Files moved with identical content | Verify identity before rebinding paths |

Thread changes are not automatically method-neutral. A tool's numerical behavior or internal algorithm may depend on parallel execution. Only documented execution-only settings may bypass a new science identity.

## Adding a module to finished work: `extend`

An additional analysis module is a new run that explicitly reuses the finished run's upstream products. Copy the finished run's configuration, add the new module and give the copy a new `run.directory` (or pass `--run`):

```bash
python scripts/pipeline.py extend --from-run /data/study-a/runs/catalog-001 \
  --config /data/study-a/configs/annotation/config.yaml \
  --output /data/study-a/configs/annotation/extended.yaml --run runs/annotation-001 [--reuse viral_catalog] [--dry-run]
```

`extend` reads the source run's frozen effective configuration, product receipt (`provenance/products.json`) and status, and reuses a module only when all of these hold; otherwise it lists the module under "Not reused" with the reason (explicit `--reuse MODULE` refuses instead):

- no writer guard on the source run (`REU002`; a stale guard needs `release-guard` first) and the module is `completed` in it (`REU003`);
- every product to be bound matches its receipt hash (`REU004`), the same check the new run applies when it hashes its inputs;
- the new configuration asks for the same thing: identical settings of the module and its upstream modules, the same sample set and input contents, the same database versions/contents the source run recorded, unchanged external source scripts, and unchanged code files of those modules compared with the source run's release (`REU007`);
- a consumer in the new configuration (a samples column, `inputs.*` or a module import such as `result_summary.imports.tpm`) is empty or already names the product; it is never overwritten (`REU008`).

It writes `--output` (the new configuration: reused modules disabled, products bound as read-only external inputs, `reuse:` pointing at the record), `OUTPUT.reuse.json` (source run, attempt, release, product path and sha256) and, if a samples column is bound, `OUTPUT.samples.tsv`. Your original files are never edited, existing outputs are never overwritten (`REU006`), and outputs or the new run inside the source run are refused (`REU005`). `.done`, PASS markers and Snakemake state are never copied. Because the products live in the source run and are ordinary hashed inputs, the new run's identity depends on their content and on the source run's identity (`imports` in `provenance/run.json`); `status --run NEW_RUN` prints the reused inputs and their source run. Continue with `check`, `plan`, `run` on the output configuration. The binding table (which product feeds which input) is in [configuration](../../config/README.md#product--input-bindings-for-extend).

Limits, stated plainly: reuse is judged from recorded settings, input hashes, database receipts and the module-map code files (rules, scripts, imported helpers, environments). Changes to the Snakefile, `control/` code or shared helpers outside the module map are not compared; module parameters naming files are compared by path, not content; and a module another enabled module reads internally (for example `sample_summary` reading assemblies) sees a reused module as not run.

## Private support cases

Store diagnosis in `project/support/case-id/`, including a short `case.md`, structured diagnostics, selected log excerpts, a minimal reproducer and validation results as needed. Link to the original run; do not duplicate its entire tree.

```bash
python scripts/pipeline.py diagnose --project /data/study-a --run /data/study-a/runs/catalog-001 --case case-001
```

The case's `diagnostics.json` includes `failed_jobs` (rule, wildcards, declared logs, bounded log tails) from the same extraction `status` uses. Inspect the generated diagnostics before any external disclosure. Full environment dumps, credentials and unpublished data are not diagnostic defaults. Public reports use a separately reviewed minimal reproducer.

## Repair sequence

1. Preserve evidence and determine whether the old job is still writing. Do not blindly unlock, cancel or resubmit.
2. Classify input/configuration, resource, environment, implementation or method failure.
3. Reproduce the failure in isolation and define a focused regression check.
4. Patch a development checkout/branch, never the release used by active or queued jobs.
5. Review affected shared functions, identifiers, inputs and outputs. Reuse is justified by provenance and tests, not by an AI assertion that something is unaffected.
6. Build a fixed patch release, verify deployed bytes, and use a new run when execution identity changed.
7. Import only completed, verified products without active writers. Never copy `.done`, PASS files or workflow state to simulate execution.

Changing a job state or a success marker is not a scientific repair. If the tool produced a legitimate empty result, record that state; if it omitted expected output, investigate rather than inventing an empty file.

## Upstream contribution and patch retirement

The private case records base version, patch commit, local release, validation and upstream issue/PR. Submit only authorized, reviewable, non-private material. When upstream releases the fix, verify the actual release contains an equivalent patch and passes the original reproducer before retiring the local patch for new runs. Existing runs keep their original code identity and patch release.

For externally supplied executable source, provide an independent, self-contained source directory. The configuration snapshot fixes its file names and contents and jobs verify that directory at startup; it does not copy the tool directory. Dependencies loaded dynamically from outside it are not automatically discovered: include them in the controlled directory or separately in the controlled environment. The run-identity protocol has changed; do not directly resume a run recorded under the old identity protocol.
