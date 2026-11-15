# Tracking a project across sessions

Read this when: you start a new session on an existing project, you are about to change anything
in a run (resume, add, unlock, a new run after a problem), or you finished such a change.

You need: the project directory `PROJECT` and the workflow checkout.

Every fact below lives in a file, written by the workflow or kept by people. Read it from there instead of
from memory or chat history, and add to them only where this page says.

## Where the record lives

| Record | Path | Written by |
|---|---|---|
| Goal, decisions and why, deferred work, what you may do unasked | `PROJECT/PLAN.md` | the user and you (dated entries) |
| Machine facts: SSH alias, scheduler, limits, paths | `PROJECT/site.yaml` | the user and you; `doctor` checks it |
| Configurations | `PROJECT/configs/NAME/config.yaml` | the user and you (`init`, edits) |
| Runs and their attempts | `PROJECT/runs/RUN/provenance/` (`run.json`, `attempts/*/record.json`) | `run`, `resume`, `add` |
| Current state of a run | `python scripts/pipeline.py status --run RUN` | computed on demand, never stored |
| Problem cases | `PROJECT/support/CASE/summary.md` (+ status, log tail, environment, config diff) | `diagnose`, then you in "Repair notes" |
| Release the project is pinned to | `PROJECT/virostack.lock` | `init`, the first `run`, `lock`, `upgrade --accept` |
| Frozen code used by runs | `PROJECT/.workflow/releases/` | `run`, `init`, `lock` |

## At the start of a session

1. `python scripts/pipeline.py skills status`; if it fails, offer `skills install` to the user.
2. Read `PROJECT/PLAN.md` and `PROJECT/site.yaml`; they say what the project is for and where things are.
3. List the runs: `ls PROJECT/runs`. Read `PROJECT/virostack.lock`: commands with `--config` run the
   release it names, not this checkout ([project lock](../../../docs/usage/running.md#project-lock)).
   No lock and earlier runs: tell the user, and offer `lock --from-run RUN` (keeps the release that
   run used) or `lock --config CONFIG` (this checkout).
4. For each run the user cares about: `python scripts/pipeline.py status --run RUN --brief`.
5. If `PROJECT/support/` has a case whose "Repair notes" are not finished, read its `summary.md`.
6. Tell the user in two or three lines: which runs exist, their phase, open cases, the NEXT step.

## Before you change anything

Anything beyond `check`, `plan` and `status` counts as a change.

1. `status --run RUN --json`, and act only on its `next` field.
2. If the run failed, was interrupted or behaves unexpectedly, make a case first, so the state
   before your change is kept:

   ```bash
   python scripts/pipeline.py diagnose --run RUN
   ```

   It prints the case directory. Mention it to the user.
3. Get the user's go-ahead for anything that submits, cancels, deletes or downloads.
4. Moving the project to newer code is `upgrade --config CONFIG`: show the user its output (changed
   defaults and files by module) and run `upgrade --accept` only when they agree. Never edit or delete
   `virostack.lock` by hand.

## After the change

1. `status --run RUN --brief` again.
2. In the case's `summary.md`, fill "Repair notes": what you found, the exact commands you ran,
   what you only proposed, and the `status --brief` line after the change.
3. A decision about the analysis (a module added or dropped, a threshold changed, a sample excluded,
   an accepted `upgrade` of the project lock) gets a dated row in `PLAN.md` with the reason and who
   decided.
4. A fix to code, rules or methods is not done in the project: it goes to the maintainers
   ([virome-maintain](../../virome-maintain/SKILL.md)) with the case directory.

## Reporting

Name the configuration and run, the commands you ran and the ones you only proposed, the phase
before and after, and the case directory if you made one.
