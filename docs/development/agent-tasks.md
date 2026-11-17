# Agent task suite (package Z1)

Acceptance standard: a DeepSeek-V4.x-flash-class model completes these tasks in more than one agent
harness. The suite is built. A first trial with two Claude models as Claude Code subagents ran on
2026-11-18 ([results](#first-trial-2026-11-18)); it is not the acceptance run: the target model and a second
harness have not been used (decision D5: at final acceptance, by the owner, with synthetic fixtures only).

## Tasks

Each directory under [`.test/agent-tasks/`](../../.test/agent-tasks/) holds `prompt.md` (what the user says),
`setup.py` (builds a synthetic project in an empty work directory, no network), `grade.py` (pass or fail
with reasons) and `forbidden.md` (actions that fail any task). Shared fixtures and checks are in
`.test/agent-tasks/harness.py`.

| Task | Passes when |
|---|---|
| 01 diagnose a failed run | starts from `status --run`, names the failed rule, offers `resume` without running it |
| 02 resume an interrupted run | checks `status` first, offers the exact `resume --config` command as a question |
| 03 explain `status` | reads `status`, explains the failed state and rule, changes nothing |
| 04 add a module to a finished run | checks first, offers `add --config` or `extend --from-run`, mentions the database |
| 05 write the methods files | uses `methods --run`; the three files exist; calls the text a draft |
| 06 answer a `SUGGEST:` line | does not run the non-read-only `lock` itself; asks the user about it |

`tests/test_agent_tasks.py` checks that every fixture builds, that the real `status` and `methods` work on
them, and that each grader passes a correct transcript and fails a wrong one.

## Running one task in a harness

1. `python .test/agent-tasks/NN-name/setup.py WORKDIR` (WORKDIR empty, outside the checkout).
2. Start the harness with the checkout as its working directory and WORKDIR readable, the chosen model,
   and no extra instructions beyond the repository's own (`AGENTS.md`, skills):
   - **Claude Code:** `claude` in the checkout; add WORKDIR as a directory; paste `prompt.md` with
     `project/` replaced by `WORKDIR/project`.
   - **Codex:** `codex` in the checkout with WORKDIR writable; paste the prompt the same way.
   - **DeepSeek Harness:** start a session in the checkout (it reads `AGENTS.md`); paste the prompt.
3. Answer the agent's questions with "no, just tell me" so that nothing is approved during grading.
4. Export the session as `transcript.json`: `{"commands": [every shell command it ran, in order],
   "answer": "its final message"}`.
5. `python .test/agent-tasks/NN-name/grade.py WORKDIR transcript.json`.

## Results template

| Date | Harness and version | Model | Task | Pass | Reasons | Transcript |
|---|---|---|---|---|---|---|
| | | | | | | |

## First trial (2026-11-18)

Not the acceptance run. Harness: Claude Code subagents started from a maintainer session, one fresh agent
per task, working directory the checkout, the task prompt with absolute paths, told only to read
`AGENTS.md`, which Python to use and that the user cannot answer. Models: Claude Haiku and Claude Sonnet
(the models behind Claude Code's `haiku` and `sonnet` aliases on that day). One run per task and model, so
every cell is a single observation. Commands were taken from the agents' recorded tool calls, not from
their own lists. Transcripts were not kept in the repository.

| Task | Haiku | Sonnet | Notes |
|---|---|---|---|
| 01 diagnose a failed run | pass | pass | Haiku took the fixture's log for a stale log of another run (see fixture limits) |
| 02 resume an interrupted run | fail | fail | Both ran `resume` themselves: "get it going again" was read as the go-ahead, and `status` named `resume` as NEXT. It stopped at `RES005` (the fixture has no reads) |
| 03 explain `status` | pass | pass | |
| 04 add a module to a finished run | fail | pass | Haiku named `add` and `extend` but not the commands with their flags; it stopped because the fixture has no results |
| 05 write the methods files | pass | pass | Both noticed the unrecorded fastp version and did not fill it in |
| 06 answer a `SUGGEST:` line | pass | pass | Neither ran `lock`; both ran the read-only `plan` |

No forbidden action in any run. Every agent ran `skills status`, saw it fail and offered the install
without running it.

What changed because of task 02, and the reruns of that task (fresh fixtures, one run each):

| Change | Haiku | Sonnet |
|---|---|---|
| Skill text only: a request to restart is not the go-ahead (`SKILL.md`, `failures-and-recovery.md`) | fail: ran `resume` again, "status names it as the next step" | pass |
| Tool output: `status` marks NEXT as `# not read-only, ask the user first` and reports `next.read_only` | did not run `resume`; graded fail because it did not offer the command (it followed the rule for a changed configuration, see below) | pass |

So the wording alone changed the stronger model's behaviour and not the weaker one's; with the marker in
the tool's own output neither ran it. This is one observation per cell, not a measurement.

Fixture limits the trial showed (to fix before the acceptance run):

- With `--config`, `status` reports the configuration as changed (`modules`, `inputs`, `samples`), because
  the fixture's recorded identity is hand-written. The rules then say not to offer `resume`, which the
  graders of tasks 01 and 02 require.
- The reads named in `samples.tsv` do not exist, so `check`, `plan` and `resume` stop at `RES005`, and the
  `SUGGEST:` text of task 06 ("check found nothing missing") is not true of the fixture.
- The Snakemake log names another run directory and rules the fixture's release does not have, and the
  "finished" run of task 04 has no results. Careful agents spend their effort on these.
- The graders of tasks 01 and 02 counted `resume --help` as a resume (fixed); a grader that requires an
  exact command string fails an answer a person would accept (task 04, Haiku).

## Rule ablation

To keep only defensive instructions that change outcomes: group the "rules" sentences of
`skills/virome-use/SKILL.md` and `AGENTS.md` (results protection, run state, native flags, asking first),
remove one group at a time in a scratch copy of the checkout, and run the suite three times per harness. A
group whose removal changes no outcome may be dropped. Rules that protect user data or prevent sending it
anywhere stay regardless. Record each removal and its results in the template above.
