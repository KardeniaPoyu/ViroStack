#!/usr/bin/env bash
# Adapted from jdblischak/smk-simple-slurm@50a22b09f2f9e701ea28850237499887c080fe3c,
# extras/status-sacct-robust.sh, CC0 1.0; see STATUS-LICENSE.
set -euo pipefail
jobid=${1:-}
if [[ ! $jobid =~ ^[0-9]+$ || $# -ne 1 ]]; then
  echo 'Expected a numeric Slurm job ID' >&2
  exit 1
fi
# A job submitted seconds ago can be missing from sacct until slurmdbd has recorded it; the
# controller then stopped on its first status check (route-2 formal run, 2026-11-24). squeue
# answers from the controller daemon, so a job it lists is running; otherwise sacct is asked again.
retries=${VIROSTACK_SACCT_RETRIES:-6}
wait_seconds=${VIROSTACK_SACCT_WAIT:-10}

# Sets status and exit_code from this job's allocation row (never a batch/extern step or another job).
read_sacct() {
  local output id state code
  if ! output=$(sacct --noheader --parsable2 --allocations --jobs "$jobid" --format JobIDRaw,State,ExitCode); then
    echo 'sacct query failed' >&2
    exit 1
  fi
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
}

read_sacct
attempt=0
while [[ -z $status ]]; do
  queued=$(squeue --noheader --jobs "$jobid" --format %T 2>/dev/null || true)
  queued=${queued//[[:space:]]/}
  if [[ -n $queued ]]; then
    echo running
    exit 0
  fi
  if (( attempt >= retries )); then
    echo 'sacct returned no matching allocation' >&2
    exit 1
  fi
  attempt=$((attempt + 1))
  sleep "$wait_seconds"
  read_sacct
done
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
