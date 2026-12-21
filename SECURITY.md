# Security

ViroStack is an alpha release. Fixes go into the newest version only.

## Reporting a problem

Please do not open a public issue for a security problem. Use **Security > Report a vulnerability** on the
GitHub repository, or write to Shiqing Wang (sonnet@muc.edu.cn). Say which version or commit you used, what
happened and how to repeat it. Leave out passwords, keys, private paths and unpublished data.

## What to know before running it

- The workflow runs third-party tools and loads third-party databases and model weights. Get them from the
  sources named in the [database guide](docs/usage/databases.md).
- A module added with `--module-dir` runs its own code with your permissions. Read it first.
- Configuration files and import layouts name files to read and write. Check one from somebody else with
  `check` and `plan` before `run`.
- An AI assistant that follows the bundled skills works with the permissions you give it. The skills ask it to
  get your approval before it downloads, submits jobs or deletes results.
