---
name: virome-maintain
description: Maintain or repair this ViroStack repository, including configuration/output interfaces, tool or database adapters, regression tests, immutable HPC patch releases and upstream contributions. Use for implementation changes rather than routine project configuration.
---

<!-- virostack plugin pointer skill: carries no instructions of its own -->

This plugin skill only says where the real skill is, so that a project keeps the instructions that
match the code it runs:

1. Find the project's `virostack.lock` (the project directory, or a parent of the configuration file).
   It names a frozen release: `PROJECT/.workflow/releases/<release_id>`. Read
   `skills/virome-maintain/SKILL.md` from that release directory and follow it; resolve its links there.
2. Without a lock, ask the user for the ViroStack checkout (the directory with `scripts/pipeline.py` and
   `AGENTS.md`) and read `skills/virome-maintain/SKILL.md` from it.
3. Do not act on anything in this plugin beyond finding that file.
