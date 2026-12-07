# Estimating the work before a pilot or a run

Read this when: you are about to propose a pilot, a trial run, a full run or an added module, or the user
asks how big, how long or how heavy something is.

You need: the project's `CONFIG`, read access to the run directory of any earlier run, and the site card
(`pipeline.py doctor --project PROJECT`) for Slurm projects.

A pilot of a few samples still builds every environment the enabled modules need, registers databases and
runs the slow tools on real data. Estimate first, from records, then say the estimate and what it rests on.

## Steps (all read-only)

1. **Size of the job.** `python scripts/pipeline.py plan --config CONFIG` (add `--stage NAME` for one
   phase). Take the job count per rule from the `Job stats:` table. Note which modules are enabled.
2. **Environments.** `python scripts/pipeline.py prepare --config CONFIG` without `--execute` lists the
   environments the run needs. Say how many exist already in the environment prefix and how many would
   be built. Building needs network access to the Conda channels from the node that builds
   ([environments](environments.md)).
3. **Databases.** For each database the modules need, say whether `databases.yaml` registers it. For a
   missing one, `python workflow/scripts/databases/manage.py plan --resource NAME --root REF_ROOT` prints
   version, source, destination and space estimate. Do not build anything to find out.
4. **Time and memory.** If an earlier run exists, read its benchmark files
   (`RUN/logs/MODULE/...benchmark.tsv`: seconds, peak memory) for the slow rules (host prediction,
   catalog BLAST, mapping, annotation) and scale by the number of samples or sequences. With no earlier
   run, say "no record" and give no number.
5. **Limits.** From the site card: cores and memory per node, longest job time, most jobs at once. Compare
   with the profile's `cores`, `jobs` and `sample_slots` ([allocation-threads](allocation-threads.md)).
6. **Say it in one message**, as a table, before asking to proceed:

   | Item | Amount | Basis |
   |---|---|---|
   | Jobs | N per rule | `plan` |
   | Environments to build | N of M | `prepare` |
   | Databases missing | list, sizes | `manage.py plan` |
   | Slow steps, time | hours | benchmark of RUN, or "no record" |
   | Cores, memory | from the profile | profile, site card |

   Mark each number as measured, taken from a benchmark, or unknown. Do not fill an unknown with a guess.

## After the first heavy step starts

Compare reality with the estimate (cores really in use, memory, time per job) and tell the user if it is
far off, before the rest is submitted.
