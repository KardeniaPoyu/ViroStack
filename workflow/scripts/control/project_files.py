"""Project files that `init` creates once: the site card, the analysis plan and a `.gitignore`.

``site.yaml`` holds the facts about the machine an assistant needs and cannot guess (how to reach
it, scheduler, limits, where things live); ``pipeline.py doctor`` checks it. ``PLAN.md`` holds the
people's intent: goals, confirmed facts, decisions and why, what is deferred, what the assistant
may do without asking. ``.gitignore`` keeps reads, run directories and caches out of the project's git
history, so configurations, `samples.tsv`, `PLAN.md` and `virostack.lock` can be committed. None of them
is read by the workflow or part of any run identity.
"""

from __future__ import annotations

from datetime import date
from pathlib import Path

SITE = "site.yaml"
PLAN = "PLAN.md"
GITIGNORE = ".gitignore"

GITIGNORE_TEMPLATE = """\
# Written by `pipeline.py init`. Commit configs/, samples.tsv, PLAN.md, site.yaml and virostack.lock;
# keep data, runs and caches out of git. Edit freely.
runs/
.workflow/
support/
*.fastq
*.fastq.gz
*.fq
*.fq.gz
*.bam
*.cram
*.pod5
"""

SITE_TEMPLATE = """\
# Site card: facts about the machine this project runs on. Fill every REPLACE value; delete a
# section that does not apply. `python scripts/pipeline.py doctor --project PROJECT` checks it.
ssh_alias: REPLACE           # Host name in the user's ~/.ssh/config (`ssh ALIAS` works without a password)
scheduler: slurm             # slurm or local
slurm:
  account: REPLACE
  partition: REPLACE
  max_job_hours: REPLACE     # longest wall time one job may run (decides --stage use)
  max_user_jobs: REPLACE     # most jobs one user may have queued or running at once
  login_node_long_processes: REPLACE  # true or false: may a process run for days on a login node?
  jobs_may_submit_jobs: REPLACE       # true or false: may a running job call sbatch?
  run_mode: REPLACE          # login-controller, controller-job, one-allocation or mixed; chosen with the user
paths:
  workflow: REPLACE          # ViroStack checkout or release used by this project
  controller_python: REPLACE # python of the controller environment
  conda_prefix: REPLACE      # shared environment prefix (pass as --conda-prefix)
  databases: REPLACE         # database root: NAME/VERSION/ folders with manifest.json
  scratch: ""                # optional fast temporary space
network:
  region: global             # global, or cn when mirrors are needed
  conda_mirror: ""           # for example https://mirrors.tuna.tsinghua.edu.cn/anaconda/cloud
"""

PLAN_TEMPLATE = """\
# Analysis plan

Kept by the people on this project and their assistant. Add dated entries; do not rewrite history.
The workflow never reads this file.

## Goal

What question should this project answer? What would count as done?

## Confirmed data facts

Samples, sequencing type, delivery batches, existing assemblies or catalogs. Only facts someone checked.

## Decisions

| Date | Decision | Why | Decided by |
|---|---|---|---|
| {today} | Project created | | |

## Deferred

Analyses wanted later, and what they wait for.

## Assistant may, without asking

For example: run `check`, `plan` and `status`. Everything else (downloads, submitting or cancelling
jobs, deleting, sending data anywhere) needs a yes each time unless written here.
"""


def write_project_files(project: Path) -> list[Path]:
    """Create the site card and plan when missing; never overwrite. Returns the files written."""
    written = []
    templates = (
        (SITE, SITE_TEMPLATE),
        (PLAN, PLAN_TEMPLATE.format(today=date.today().isoformat())),
        (GITIGNORE, GITIGNORE_TEMPLATE),
    )
    for name, text in templates:
        path = project / name
        if not path.exists():
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text)
            written.append(path)
    return written
