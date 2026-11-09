#!/usr/bin/env bash
# Adapted from jdblischak/smk-simple-slurm@50a22b09f2f9e701ea28850237499887c080fe3c,
# extras/status-sacct-robust.sh, CC0 1.0; see STATUS-LICENSE.
set -euo pipefail
jobid=${1:-}
if [[ ! $jobid =~ ^[0-9]+$ || $# -ne 1 ]]; then
  echo 'Expected a numeric Slurm job ID' >&2
  exit 1
fi
if ! output=$(sacct --noheader --parsable2 --allocations --jobs "$jobid" --format JobIDRaw,State,ExitCode); then
  echo 'sacct query failed' >&2
  exit 1
fi
# Select only this allocation, never a batch/extern step or another job.
status=''
exit_code=''
while IFS='|' read -r id state code _; do
  id=${id//[[:space:]]/}
  if [[ $id == "$jobid" ]]; then
    if [[ -n $status ]]; then echo 'Duplicate sacct allocation' >&2; exit 1; fi
    status=${state//[[:space:]]/}
    exit_code=${code//[[:space:]]/}
  fi
done <<< "$output"
if [[ -z $status ]]; then echo 'sacct returned no matching allocation' >&2; exit 1; fi
status=${status%%+*}
case "$status" in
  COMPLETED)
    if [[ $exit_code == 0:0 ]]; then echo success; else echo failed; fi ;;
  PENDING|RUNNING|COMPLETING|CONFIGURING|SUSPENDED|RESIZING|REQUEUED|REQUEUE_FED|REQUEUE_HOLD|SIGNALING|STAGE_OUT)
    echo running ;;
  BOOT_FAIL|CANCELLED|DEADLINE|FAILED|NODE_FAIL|OUT_OF_MEMORY|PREEMPTED|REVOKED|TIMEOUT)
    echo failed ;;
  *) echo "Unknown sacct state: $status" >&2; exit 1 ;;
esac
