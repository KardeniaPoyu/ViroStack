---
description: "How to read the status report and diagnose, recover and patch a run, starting with the read-only status command."
---
# Recovery, diagnosis and patch releases

## Start with `status`

Errors printed by `pipeline.py` carry a code and a `NEXT:` line; the full list is in [error codes](errors.md).

```bash
python scripts/pipeline.py status --run /data/study-a/runs/catalog-001 [--config EDITABLE.yaml] [--json | --brief | --watch [--interval S]]
```

`status` is read-only: it never modifies the run, clears a guard or starts Snakemake. It reports the phase, progress of the latest attempt (steps done and total, per rule, from Snakemake's own log), running jobs with their Slurm job ids, an elapsed time and a labelled linear ETA, run identity (project, release and whether it still verifies, the frozen configuration named in the latest Snakemake log), every attempt (failed ones are never hidden), the writer guard, the failed jobs of the latest attempt (rule, wildcards, log files with their last 20 lines, Slurm job id and state, and an exit class such as `oom` or `timeout` with the evidence), the recorded state of every selected module (`unknown` when no status record is found), and one final `NEXT:` line. Pass `--config` with the editable configuration to detect changes (assay, module settings, inputs, sample table) since the run began. The exit code is 0 whenever a report was produced and 2 only when `--run` is not a run directory.

Module status uses the run's existing status files. When those files are absent, it reads eligible `status@1` products declared in the recorded frozen release.

- `--json` prints the versioned report `virostack.status/1`, documented field by field in [status schema](status-schema.md). Agents read only this.
- `--brief` prints one fixed-format line for progress updates, ending in `NEXT:`; it is also the report's `brief` field.
- `--watch` refreshes that line every `--interval` seconds (default 60) until the run stops running; it exits 0 when the run succeeded and 1 otherwise.

On Slurm, `status` asks `sacct` (read-only, when installed) for the state of failed jobs and of a controller that runs as a job on another node. How an assistant should monitor a run and report it is in [monitoring](../../skills/virome-use/references/monitoring.md).

Decision table behind `NEXT:` (first matching row; the report names it in `next.rule`):

| Condition | `phase` | `next.rule` | NEXT |
|---|---|---|---|
| No attempt and no guard | `not_started` | `not_started` | `run --config CONFIG` |
| Guard held, recorded pid alive on this host, or the controller's Slurm job is active | `running` / `failing` | `running` / `failing` | `wait`; with a failed job (`failing`) read the failed jobs and decide whether to let it finish |
| Guard held, recorded host is this host and pid dead, or recorded on another host (controller submitted with sbatch) whose Slurm job has ended | `interrupted` | `stale_guard` | `resume --config CONFIG --profile PROFILE` (records the interruption, then continues; refused with `IDN012` while jobs the old controller submitted are still active) |
| Guard held on another host, controller's Slurm job unknown (no `sacct`) | `unknown` | `guard_other_host` | verify the process/Slurm job there (`squeue -j JOB`, `ps -p PID`), then run `resume --config CONFIG --profile PROFILE` on that host |
| Guard present, owner record unreadable | `unknown` | `guard_unreadable` | inspect by hand; no automated clearing |
| Latest attempt failed or interrupted, but the recorded release is missing or fails verification | `failed` / `interrupted` | `release_not_verified` | new run with a new `run.directory`; do not resume |
| Latest attempt succeeded and `--config` only enables modules the run lacks | `succeeded` | `modules_added` | `add --config CONFIG --profile PROFILE` |
| Latest attempt finished and `--config` differs from the recorded run | any | `config_changed` | new run with a new `run.directory` |
| Latest attempt interrupted, identity unchanged | `interrupted` | `interrupted` | `resume --config CONFIG --profile PROFILE` |
| Latest attempt failed, identity unchanged | `failed` | `failed` | `resume --config CONFIG --profile PROFILE` |
| Latest attempt stopped on purpose at a stage (`--stage`, or native `--until`) and succeeded | `stage_complete` | `stage_complete` | check those results, then `resume --config CONFIG --profile PROFILE --stage NEXT` (no `--stage` when the rest is the last stage) |
| Latest attempt succeeded | `succeeded` | `succeeded` | results under `RUN/results`, report at `RUN/report/index.html` |

`--profile PROFILE` stands for how the latest attempt was started: every `resume` and `add` NEXT carries the `--profile` directory, an explicit `--cores` and an explicit `--conda-prefix` that attempt recorded (`execution` in `provenance/attempts/ID/record.json`, `attempts.latest.execution` in `--json`), and none of them for a run started without them. Without a profile and without `--cores`, `pipeline.py` runs on the machine you type it on with one core, so a Slurm run resumed without its profile would continue on the login node. A recorded profile that no longer exists is still printed and `next.why` says so; pass the profile the run should use instead. For an attempt started before this was recorded, the command has no options and `next.why` asks you to pass the run's original `--profile` (or `--cores`) again.

Without `--config`, drift cannot be checked and a failed run's NEXT is `resume`; if you edited anything since, check with `--config` or choose a new run. An attempt is `interrupted` when its record still says `running` but its guard is gone, or when `resume` recorded it as interrupted.

### Writer guard

Starting an attempt creates the directory `RUN/.writer` containing `owner.json` with the attempt id, pid, hostname, `SLURM_JOB_ID` (if any) and start time. A normal finish (success or failure) removes it. A killed controller leaves it behind. `status` judges it stale only when the recorded hostname equals the current host and `kill(pid, 0)` finds no process; for any other host liveness is `unknown_other_host`, because a process cannot be checked remotely. Pid reuse after a reboot is possible but rare; confirm with `ps`/Slurm if the pid looks plausible.

`resume` clears a stale guard itself; there is no separate command. It refuses (`IDN005`) when the recorded pid is alive, the host is another host or the owner record is unreadable. For a stale guard it writes `RUN/provenance/guard-releases/<time>-<id>.json` (owner record, user, host, criterion), marks the abandoned attempt `failed` with `interrupted: true`, updates `latest-attempt.json`, and removes the guard. It does not delete results or work files. Do not remove `.writer` by hand when this command applies.

## Same run or new run

Judge a failed run by its recorded configuration, not only the editable file that may have changed since.

| Change | Action |
|---|---|
| Same code, inputs and science settings; transient failure | Retry the same run with a new attempt record |
| Permitted scheduler memory/runtime adjustment | Retry the same run and retain the resource difference |
| Code, tool parameter, model, input or database identity changes | New release/run, explicit reuse of proven unaffected products |
| Additional analysis module on a finished run, nothing else changed | `add`: same run, new attempt |
| Additional analysis module together with any other change | New run, explicitly attach completed upstream products (`extend`) |
| Files moved with identical content | Verify identity before rebinding paths |

Thread changes can change a tool's numerical results, so only documented execution-only settings keep the science identity.

## Adding modules to a finished run: `add`

Enable the new modules in the run's configuration, leave everything else as it is, and run:

```bash
python scripts/pipeline.py add --config /data/study-a/configs/default/config.yaml --profile /data/study-a/profiles/slurm [--detach]
```

Pass the profile the run used (`status` prints the `add` command with it); leave `--profile` out only for a run started without one.

The new modules run in the same run directory as a new attempt. `add` refuses unless all of these hold:

- the latest attempt succeeded and no writer guard is held (`APP001`);
- the release is the one the run used (`APP003`);
- samples, inputs, databases and the effective settings of every module the run already has are unchanged, and no module was disabled (`APP002`); at least one module is newly enabled (`APP005`).

`add` writes `RUN/provenance/append-request.json`. When the attempt starts, the full scientific identity (code, input and database contents, environments) is compared again; only the requested modules may be new. Before any job runs, no scheduled job may write a recorded product and every product listed in `provenance/products.json` must match its sha256; after the attempt every one of them is checked again (re-hashed if its size or mtime moved). Any violation fails the attempt (`APP004`). `provenance/run.json` gets the new identity and keeps the previous one under `identity_history`; the attempt's `append.json` and `status` name the appended modules.

A run that imported products from this run before the append recorded its earlier identity; finish such runs before appending.

`run` or `resume` with a configuration whose effective values differ from the run's (a changed setting, or a module default changed by an upgrade) refuses with `IDN002`; with only newly enabled modules it points to `add`. `resume` with an updated checkout refuses with `IDN002` too, because the code is part of the identity; to continue with the code the run started with, start the run's frozen release (`python RELEASE/scripts/pipeline.py resume --config CONFIG --profile PROFILE`, RELEASE from `identity.release.path` in `status --run RUN --json`), as the [IDN002 entry](errors.md#idn002) explains. An unfinished run can instead continue with the newer code through `resume --adopt-release` when every changed release file belongs to modules that have no products in the run (a file that only moved, with the same content at a new path and its old path gone, is not a change), no environment or pin file changed and the configuration, inputs and databases are unchanged; the attempt records the adoption and the previous identity stays in `run.json` (`ADP001`-`ADP005` explain refusals). The adopted release sits at another path, so Snakemake would see changed params and input paths for every finished job; an adopted run therefore runs with `--rerun-triggers mtime software-env code` (pass your own `--rerun-triggers` after `--` to override), and release files carry a fixed old modification time so a release unpacked later never makes products look outdated. A project with a [lock](running.md#project-lock) hands `resume` from a checkout to the locked release; a run started before the lock (or before an accepted `upgrade`) still resumes only with its own release.

## Adding a module with other changes: `extend`

An additional analysis module is a new run that explicitly reuses the finished run's upstream products. Copy the finished run's configuration, add the new module and give the copy a new `run.directory` (or pass `--run`):

```bash
python scripts/pipeline.py extend --from-run /data/study-a/runs/catalog-001 \
  --config /data/study-a/configs/annotation/config.yaml \
  --output /data/study-a/configs/annotation/extended.yaml --run runs/annotation-001 [--reuse viral_catalog] [--dry-run]
```

Reuse bindings come from the producing modules' manifests. The [configuration reference](../../config/README.md) lists the bindings for common products.

`extend` reads the source run's frozen effective configuration, product receipt (`provenance/products.json`) and status, and reuses a module only when all of these hold; otherwise it lists the module under "Not reused" with the reason (explicit `--reuse MODULE` refuses instead):

- no writer guard on the source run (`REU002`; a stale guard needs `resume` on that run first) and the module is `completed` in it (`REU003`);
- every product to be bound matches its receipt hash (`REU004`), the same check the new run applies when it hashes its inputs;
- the new configuration asks for the same thing: identical settings of the module and its upstream modules (a parameter naming a file the source run read is compared by that file's content), the same sample set, the same input contents (per sample: the file each sample reads), the same database versions/contents the source run recorded, unchanged external source scripts, and unchanged code of those modules and of the shared input routing they call, compared with the source run's release (`REU007`);
- a consumer in the new configuration (a samples column, `inputs.*` or a module import such as `result_summary.imports.tpm`) is empty or already names the product; it is never overwritten (`REU008`).

It writes `--output` (the new configuration: reused modules disabled, products bound as read-only external inputs, `reuse:` pointing at the record), `OUTPUT.reuse.json` (source run, attempt, release, product path and sha256) and, if a samples column is bound, `OUTPUT.samples.tsv`. Your original files are never edited, existing outputs are never overwritten (`REU006`), and outputs or the new run inside the source run are refused (`REU005`). `.done`, PASS markers and Snakemake state are never copied. Because the products live in the source run and are ordinary hashed inputs, the new run's identity depends on their content and on the source run's identity (`imports` in `provenance/run.json`); `status --run NEW_RUN` prints the reused inputs and their source run. Continue with `check`, `plan`, `run` on the output configuration. The binding table (which product feeds which input) is in [configuration](../../config/README.md#product--input-bindings-for-extend).

Reuse is judged from recorded settings, input hashes, database receipts and the module-map code files (scripts in `workflow/scripts` or a module directory, the local files they import, environments and their pin files in `workflow/envs` or a module's `envs/`). Rule files are compared block by block: the module's own blocks (under its `if CTX.enabled(...)` guard) must have the same text, and every other unowned block next to them (docstring, imports, shared code) must exist unchanged in both releases; blocks of other modules in the same file do not count, and neither does the file a block is in. Where the module map cannot read an environment, script or database name from the code, every candidate of that kind is compared, so reuse is refused rather than left unchecked. A code file that only moved since the source release (not recorded at its path, the same content recorded at a path that no longer exists here) counts as unchanged, and `extend` lists it; every move of workflow code is checked by `plan_fingerprint.py check` before it lands. The shared input routing a module's rule code calls is compared as well: every `Context` method it calls (`CTX.candidates`, `CTX.catalog`, `CTX.data_path`, ...) and every rule-file helper it calls (such as the shared `selected_outputs` helper in `workflow/rules/common.smk`), with the methods and functions those call, by syntax tree, so comments, docstrings, layout and a move to another file do not count.

Inputs are compared by the content the source run recorded in its scientific identity, not by path, so a file that only moved is unchanged. Per sample, `extend` compares the candidate file each side reads: a sample that read `inputs.viral_candidates` and now reads a samples-table file of its own (or a sample whose own file is now replaced by the global input) changes catalog attribution and blocks reuse even when the bytes match; a samples-table file the source run read must still be named with the same content. A module parameter that names a file the source run read (such as `contamination_flags.genomad_classification` or an import of `result_summary`) is compared by that file's content: the same path with new content refuses reuse, the same content at another path does not. In a catalog extension, adding a new `notes` column can leave reuse unchanged. Editing or removing a previously recorded note can still block reuse because the check compares fields recorded in the source run. Not compared: the Snakefile, `control/` code other than that routing (how `Context` reads the configuration is seen through its result, the inputs above) and code imported from outside `workflow/scripts/control`; and a module another enabled module reads internally (for example `sample_summary` reading assemblies) sees a reused module as not run.

The post-run tools read a reused viral_abundance where it is: `audit`, `compare`, `export`, `methods` and `scripts/acceptance.py` follow the new run's reuse record to the source run and read the abundance set of the default policy that run recorded (the matrices its consumers were bound to), with the source run's mapping summary, QC read totals, tool versions and receipt. The methods draft says the matrices were reused and names the source run; `export` copies its abundance tables. Keep the source run where it is: the new run's identity and these tools depend on it.

## Private support cases

Asking for help always starts from one standard bundle in `project/support/CASE/`, linking to the original run rather than copying it:

```bash
python scripts/pipeline.py diagnose --run /data/study-a/runs/catalog-001 [--project /data/study-a] [--case case-001]
```

`--project` defaults to the project root the run recorded and `--case` to `case-<UTC time>`; an existing case is never overwritten (`IDN011`). The bundle always holds the same five files:

| File | Content |
|---|---|
| `summary.md` | Fixed headings: Run, Brief, Next step, Failed jobs (exit class, evidence, Slurm id and state, log tails), Progress, Release and environment, Configuration differences from defaults, Files, Not included, Repair notes |
| `status.json` | The `status --json` report ([status schema](status-schema.md)) |
| `snakemake-log-tail.txt` | The last 100 lines of the latest attempt's Snakemake log |
| `environment.json` | Release path, id and verification, run identity, Snakemake version, a digest per rule environment, and the Python/OS of the machine that ran `diagnose` |
| `config-diff.json` | Assay, enabled modules, every module setting that differs from the release's template, and database versions |

It never reads reads or other research data, the samples table, environment variables or credential files; input and database paths are left out, log tails are bounded (20 lines per log, 300 characters per line) and lines that look like passwords, tokens or keys are replaced by `<redacted>`. Review it before sharing, and use a minimal reproducer for public reports. Repair work is recorded in the "Repair notes" section of `summary.md`.

## Repairing a defect

The step-by-step repair, patch release and upstream procedure is in the maintenance skill:
[repair-and-release](../../skills/virome-maintain/references/repair-and-release.md). In short: keep
the evidence, reproduce the defect in isolation, patch a development checkout (never a release that
active or queued jobs use), freeze a new release, start a new run, and reuse only completed,
identity-checked products through `extend`. A legitimately empty tool result is recorded as its
state; a missing expected output is a defect to investigate.

## External source directories

Externally supplied executable source (for example a CrisprOpenDB checkout) is an independent,
self-contained directory. The configuration snapshot fixes its file names and contents, and jobs
verify that directory at startup; it is not copied. Dependencies loaded dynamically from outside it
are not discovered: put them in the directory or in the controlled environment. Runs recorded under
the previous run-identity protocol cannot be resumed directly.
