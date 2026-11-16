"""Native Snakemake flags after ``--`` on plan/run/resume/add.

Everything after ``--`` goes to Snakemake unchanged (``--until``, ``--retries``, ``--rerun-triggers``,
``--show-failed-logs``, ``--max-jobs-per-timespan`` ...). Refused, each with the command that does
the same job here: flags that would rewrite results a run has already recorded, skip the workflow's
own checks, deliver part of the run without recording it, or bypass the frozen release and
configuration. Flags that only report (``--dry-run``, ``--summary``, ``--dag`` ...) work on ``plan``.
Abbreviated long flags and bundled short flags are matched like Snakemake's parser would. The reference skills/virome-use/references/snakemake-native.md explains each one.
"""

from __future__ import annotations

from control.config import ConfigError

# flag spellings -> (why it is refused, what to do instead)
REFUSED = {
    ("--set-scatter",): (
        "changes chunk counts outside the project configuration, so the run record would not show them",
        "set modules.NAME.parameters.chunks.STEP in CONFIG (workflow/scripts/lib/chunks.py)",
    ),
    ("--touch", "-t"): (
        "marks outputs as up to date without running the tools",
        "let the job run; `status` explains why it is pending",
    ),
    ("--forceall", "-F", "--forcerun", "-R", "--force", "-f"): (
        "recomputes products this run has already recorded",
        "a recompute is a new run: set a new run.directory, or `extend --from-run RUN`",
    ),
    ("--delete-all-output", "--delete-temp-output", "--cleanup-metadata", "--cm", "--drop-metadata"): (
        "deletes outputs or the metadata that tells finished from broken outputs",
        "keep the run; start a new run directory if you need a clean slate",
    ),
    ("--keep-incomplete",): (
        "keeps partial outputs of failed jobs",
        "inspect the failure with `status --run RUN --json`; resume redoes cut-off jobs",
    ),
    ("--no-hooks",): (
        "skips the workflow's own checks, so the run gets no guard, identity or attempt record",
        "run without it; `status` explains anything that blocks",
    ),
    ("--ignore-incomplete", "--ii"): (
        "trusts outputs of jobs that were cut off",
        "`resume` redoes cut-off jobs",
    ),
    ("--omit-from", "-O", "--allowed-rules"): (
        "delivers part of the run without recording which part, so status would call it finished",
        "`--stage NAME`, or `-- --until RULE`; both are recorded and status says what is left",
    ),
    ("--batch",): (
        "delivers part of the run without recording which part, so status would call it finished",
        "`--stage NAME`, or `-- --until RULE`; both are recorded and status says what is left",
    ),
    ("--nolock",): ("lets two controllers write one run", "wait for the running controller (`status`)"),
    ("--unlock",): (
        "removes Snakemake's lock without checking for a live controller",
        "`resume --config CONFIG --unlock` checks the writer guard and Slurm first",
    ),
    ("--config", "-C", "--configfile", "--configfiles", "--snakefile", "-s", "--directory", "-d"): (
        "bypasses the frozen configuration, release or run directory",
        "edit CONFIG and rerun `check`",
    ),
    (
        "--software-deployment-method",
        "--sdm",
        "--conda-prefix",
        "--profile",
        "--cores",
        "-c",
        "--jobs",
        "-j",
    ): (
        "is set by pipeline.py itself",
        "use the pipeline.py option of the same name (`--conda-prefix`, `--profile`, `--cores`), or "
        "edit the profile",
    ),
}
LOOKUP = {spelling: reason for spellings, reason in REFUSED.items() for spelling in spellings}
# Flags that only report or prepare and run no job. On run/resume/add, pipeline.py would still
# freeze a release, clear a stale guard or record an append request for nothing.
QUERY_ONLY = (
    "--dry-run",
    "-n",
    "--summary",
    "-S",
    "--detailed-summary",
    "-D",
    "--list-changes",
    "--lc",
    "--list-input-changes",
    "--li",
    "--list-params-changes",
    "--lp",
    "--list-code-changes",
    "--list-untracked",
    "--lu",
    "--list-rules",
    "-l",
    "--list-target-rules",
    "--lt",
    "--dag",
    "--rulegraph",
    "--filegraph",
    "--d3dag",
    "--lint",
    "--report",
    "--containerize",
    "--conda-create-envs-only",
    "--create-envs-only",
    "--print-compilation",
    "--archive",
    "--export-cwl",
    "--list-conda-envs",
    "--conda-cleanup-envs",
    "--cleanup-shadow",
)
QUERY_REASON = (
    "only reports and runs nothing, but run/resume/add would still freeze a release and record state",
    "`plan --config CONFIG -- FLAG` previews; reports about an existing run use the native command "
    "in docs/usage/running.md",
)


def split_native(words: list[str]) -> tuple[list[str], list[str]]:
    """(pipeline.py words, Snakemake words): everything after the first standalone ``--``."""
    if "--" not in words:
        return words, []
    index = words.index("--")
    return words[:index], words[index + 1 :]


def spellings(word: str) -> list[str]:
    """Flags a word can mean to Snakemake's parser: itself, long-flag expansions, bundled letters."""
    flag = word.split("=", 1)[0]
    if flag.startswith("--") and len(flag) > 2:
        known = {*LOOKUP, *QUERY_ONLY}
        return [flag] if flag in known else [name for name in known if name.startswith(flag)]
    if flag.startswith("-") and len(flag) > 2 and flag[1:].isalpha():
        return [f"-{letter}" for letter in flag[1:]]
    return [flag]


def check_native(native: list[str], command: str = "run") -> list[str]:
    """The native words, or a ConfigError naming the first refused flag and its alternative."""
    for word in native:
        for flag in spellings(word):
            if flag in LOOKUP:
                why, instead = LOOKUP[flag]
            elif flag in QUERY_ONLY and command != "plan":
                why, instead = QUERY_REASON
            else:
                continue
            raise ConfigError(f"Snakemake flag {flag} ({word}) {why}; instead: {instead}", code="RUN008")
    return native
