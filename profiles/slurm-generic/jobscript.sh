#!/bin/bash
# properties = {properties}
# Snakemake formats only {properties} and {exec_job}; doubled shell braces
# below become ordinary parameter expansions in the generated jobscript.
set -Eeuo pipefail

warn=${{VIROME_THREAD_WARN:-2000}}
stop=${{VIROME_THREAD_STOP:-3000}}
poll=${{VIROME_THREAD_POLL_SECONDS:-30}}
[[ "$warn" =~ ^[0-9]+$ && "$stop" =~ ^[0-9]+$ && "$poll" =~ ^[0-9]+$ ]] || {{ echo 'Invalid watchdog threshold/interval' >&2; exit 2; }}
(( warn >= 1 && warn < stop && stop <= 3000 && poll >= 2 && poll <= 30 )) || {{ echo 'Unsafe watchdog threshold/interval' >&2; exit 2; }}

export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 GOMAXPROCS=1
export TMPDIR="$PWD/work/tmp"
mkdir -p -- "$TMPDIR"
job_user=$(id -un)
[[ "${{SLURM_JOB_ID:-}}" =~ ^[0-9]+$ ]] || {{ echo 'Expected numeric Slurm job ID' >&2; exit 2; }}
job_log="$PWD/logs/scheduler/$SLURM_JOB_ID.log"
report_fork_failure() {{
  echo 'Fork/thread failure: cancelling only this Slurm job; inspecting node state.' >&2
  scancel -- "$SLURM_JOB_ID" 2>/dev/null || true
  sinfo -N >&2 || true
}}

setsid /bin/bash -euo pipefail >> "$job_log" 2>&1 <<'SNAKEMAKE_JOB' &
{exec_job}
SNAKEMAKE_JOB
pid=$!
pgid=
# A busy node may delay setsid itself. Wait for the private process group before
# starting the watchdog, while retaining a bounded, fail-closed startup.
startup_deadline=$((SECONDS + 5))
while (( SECONDS < startup_deadline )); do
  pgid=$(ps -o pgid= -p "$pid" 2>/dev/null | tr -d '[:space:]') || pgid=
  [[ "$pgid" == "$pid" ]] && break
  kill -0 "$pid" 2>/dev/null || break
  sleep 0.1
done
if [[ "$pgid" != "$pid" ]]; then
  if kill -0 "$pid" 2>/dev/null; then
    echo 'Job command lacks a private process group' >&2
    kill "$pid" 2>/dev/null || true
    scancel -- "$SLURM_JOB_ID" 2>/dev/null || true
    wait "$pid" 2>/dev/null || true
    exit 2
  fi
  set +e
  wait "$pid"
  rc=$?
  set -e
  if grep -Eiq 'fork: retry|Resource temporarily unavailable|failed to create new OS thread' "$job_log"; then
    report_fork_failure
    exit 3
  fi
  exit "$rc"
fi
trap 'kill -TERM -- "-$pgid" 2>/dev/null || true; exit 143' TERM INT

elapsed=0
while kill -0 "$pid" 2>/dev/null; do
  sleep 2
  if grep -Eiq 'fork: retry|Resource temporarily unavailable|failed to create new OS thread' "$job_log"; then
    kill -TERM -- "-$pgid" 2>/dev/null || true
    report_fork_failure
    exit 3
  fi
  elapsed=$((elapsed + 2))
  if (( elapsed >= poll )); then
    elapsed=0
    count=$(ps -L -u "$job_user" -o tid= | wc -l) || {{
      echo 'Cannot count account threads; terminating this job command.' >&2
      kill -TERM -- "-$pgid" 2>/dev/null || true
      exit 3
    }}
    echo "Account threads on assigned node: $count"
    if (( count > stop )); then
      echo 'Account threads exceed stop threshold; terminating only this job command.' >&2
      kill -TERM -- "-$pgid" 2>/dev/null || true
      exit 3
    elif (( count > warn )); then
      echo 'WARNING: account threads exceed warning threshold.' >&2
    fi
  fi
done
set +e
wait "$pid"
rc=$?
set -e
if grep -Eiq 'fork: retry|Resource temporarily unavailable|failed to create new OS thread' "$job_log"; then
  report_fork_failure
  exit 3
fi
exit "$rc"
