# Working in this repository

A Snakemake workflow for viral and microbial metagenomics. Users keep their projects,
databases and runs outside this checkout; `scripts/pipeline.py` is the entry point.

## Skills
This checkout ships two skills (`skills/virome-use`, `skills/virome-maintain`). At the start of a
session, run `python scripts/pipeline.py skills status`. If it exits non-zero, offer the user the
one-line install: `python scripts/pipeline.py skills install` (it writes small pointer skills to
`~/.claude/skills` and `~/.agents/skills`; nothing else). Until then, read the SKILL.md files below.

## Where to start
- Helping someone run an analysis: `skills/virome-use/SKILL.md`
- Changing code, methods or resources: `skills/virome-maintain/SKILL.md`
- Which files own a module: `docs/development/module-map.md`
- What an error code means: `docs/usage/errors.md` (every error prints a `NEXT:` step)
- Checking or reporting a run's progress: `skills/virome-use/references/monitoring.md`
  (one command, `status --run RUN --json`; schema in `docs/usage/status-schema.md`)
- What is verified, and at which level: `docs/development/evidence.md`

## How it works
- Snakemake owns the DAG and scheduling. A module's rules exist only when it is enabled.
- `pipeline.py run` freezes the code and configuration it uses, so every run is traceable.
  `status` says what happened, `resume` continues the same run, `extend` starts a new run
  on top of finished results. Running jobs keep their frozen release; changes go into a new one.

## Three things that protect results
1. Outputs come from running the tool. If a step fails, find out why: an empty file or a
   hand-written status hides the problem from the next person.
2. A method change (tool, version, threshold, database, identifier or column meaning) is
   reported in CHANGELOG.md separately from refactoring, because it changes results.
3. A fix comes with a test that fails without it. Run `python scripts/check.py --quick` before every
   commit (static checks and the related tests) and the full `python scripts/check.py` before a push;
   CI runs the full one.

## When something goes wrong
Ask first what led to it: a skill, a document, an error message or a check that was missing, vague or out
of date. If one of them did, correct it in the same change, so the next person or assistant does not repeat
the mistake, and say what you corrected. If the instructions were right and you did not follow them, say
that and add no text.

Ask before sending data anywhere, downloading, submitting or cancelling jobs, or deleting results.
Keep credentials and private research data out of issues, docs and git.
Say what you actually ran and what you only checked on paper.
