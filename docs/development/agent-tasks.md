# Agent task suite (package Z1)

Acceptance standard: a DeepSeek-V4.x-flash-class model completes these tasks in more than one agent
harness. The suite is built; **no model has been run on it yet** (decision D5: models, harnesses and runs
happen at final acceptance, by the owner, with synthetic fixtures only).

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

## Rule ablation

To keep only defensive instructions that change outcomes: group the "rules" sentences of
`skills/virome-use/SKILL.md` and `AGENTS.md` (results protection, run state, native flags, asking first),
remove one group at a time in a scratch copy of the checkout, and run the suite three times per harness. A
group whose removal changes no outcome may be dropped. Rules that protect user data or prevent sending it
anywhere stay regardless. Record each removal and its results in the template above.
