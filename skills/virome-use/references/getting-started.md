# Getting started on a new machine

Read this when: someone starts from nothing but sequencing data, a cluster account and an
assistant, or `pipeline.py doctor` reports missing pieces.

You need: the user's cluster login (host, user name) and their go-ahead for each install or download.

## The order

Do these in order; each step names the reference that holds the details.

1. **Passwordless SSH.** On the user's computer:

   ```bash
   ssh-keygen -t ed25519                 # once; keep the default path, set a passphrase if wanted
   ssh-copy-id USER@HOST                 # copies the public key to the cluster
   ```

   Then add an alias to `~/.ssh/config` so the assistant only ever types `ssh hpc`:

   ```text
   Host hpc
     HostName HOST_OR_IP
     User USER
     IdentityFile ~/.ssh/id_ed25519
     ControlMaster auto
     ControlPath ~/.ssh/cm-%r@%h:%p
     ControlPersist 8h
   ```

   `ControlPersist` lets one login (with a one-time code, if the site uses one) serve later commands
   for 8 hours (OpenSSH on macOS, Linux or WSL). The private key never leaves the user's computer and is never shown to an assistant.
2. **Checkout and project.** On the cluster: clone the ViroStack checkout, then create the project
   (`init --recipe`, see [first-run-local](first-run-local.md)). This writes `site.yaml` and `PLAN.md`
   in the project.
3. **Site card.** Fill `PROJECT/site.yaml`: SSH alias, scheduler, account, partition, longest job
   time, the per-user job limit, whether long login processes and job-submitted jobs are allowed,
   the run mode chosen with the user ([run-modes](run-modes.md)),
   and the paths of the checkout, controller, shared environments and databases. Ask the user
   for every value; never copy one from another site.
4. **Check the machine.** `python scripts/pipeline.py doctor --project PROJECT`. Fix every
   `missing` line by its `NEXT:` and run it again until none is left.
5. **Environments.** [environments](environments.md): controller, shared tool environments, mirrors.
6. **Databases.** `check --config CONFIG` lists what the selected modules need; prepare or register
   each under the database root ([databases](databases.md)). `doctor` lists what is already there.
7. **Data.** Bring the delivery to `PROJECT/raw/BATCH/` and verify it ([transferring-data](transferring-data.md)),
   then build the sample table ([intake](intake.md)).
8. **Plan.** Write the goal and the first decisions in `PROJECT/PLAN.md` with the user, then
   `check`, `plan`, and run with their go-ahead.

## What the assistant must ask, not guess

Cluster host and user, account and partition, longest job time, the per-user job limit, whether a
job may submit jobs and a login process may run for days, how to run (`slurm.run_mode`), where large data may live, which
databases already exist on the cluster, the provider's delivery method, and the research goal.
