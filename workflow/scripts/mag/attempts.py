"""Recover failed MAG stages without deleting data or moving successful stages.

The persistent mkdir lock records ownership across process death. A per-stage
POSIX flock serializes entry, recovery (including manual recovery), and execution;
its file must never be unlinked. Automatic recovery is restricted to positively
terminal Slurm owners. This is attempt hygiene, not scheduling: Snakemake still
owns the DAG and retries. Requires a filesystem with working cross-node flock;
older writers without this guard still rely on their Slurm ownership record.
Native output paths and failed-/interrupted- retention layouts remain unchanged.
"""

import contextlib
import datetime
import fcntl
import json
import os
from pathlib import Path
import socket
import subprocess
import uuid


def _paths(root, stage, key):
    root = Path(root)
    if not stage.isidentifier() or (key and (key in {".", ".."} or "/" in key or "\\" in key)):
        raise ValueError("Unsafe stage/key")
    relative = Path(stage) / key if key else Path(stage)
    return root, relative, root / ".attempts" / relative


@contextlib.contextmanager
def _stage_guard(directory):
    directory.mkdir(parents=True, exist_ok=True)
    # Keep the inode permanently: unlinking could allow two independently locked
    # files at the same path. No waiting/polling or scheduler decisions here.
    fd = os.open(directory / "entry.flock", os.O_CREAT | os.O_RDWR | os.O_NOFOLLOW, 0o600)
    with os.fdopen(fd, "a") as guard:
        try:
            fcntl.flock(guard.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise ValueError(f"Stage locked: {directory}; another process holds the stage guard") from exc
        yield guard


def _owner(lock):
    if lock.is_symlink() or (lock / "owner.json").is_symlink():
        raise ValueError("Unexpected lock symlink; keep lock")
    try:
        owner = json.loads((lock / "owner.json").read_text())
    except (OSError, ValueError) as exc:
        raise ValueError("Cannot verify stage owner; keep lock") from exc
    if not isinstance(owner, dict):
        raise ValueError("Cannot verify stage owner; keep lock")
    token = owner.get("attempt")
    if not isinstance(token, str) or not token or token in {".", ".."} or "/" in token or "\\" in token:
        raise ValueError("Invalid owning attempt; keep lock")
    return owner


def _save(state, record):
    temp = state.with_suffix(".tmp")
    temp.write_text(json.dumps(record, indent=2) + "\n")
    temp.replace(state)


def _has_stage_data(out):
    """Snakemake may precreate nested output parents; only truly empty trees are admissible."""
    return any(path.is_symlink() or not path.is_dir() for path in out.rglob("*"))


@contextlib.contextmanager
def stage_attempt(root, stage, key=None, expected=(), output_dir=None):
    root, relative, state_dir = _paths(root, stage, key)
    out = Path(output_dir).absolute() if output_dir is not None else root / relative
    token = uuid.uuid4().hex
    with _stage_guard(state_dir) as guard:
        lock = state_dir / "lock"
        if lock.exists() or lock.is_symlink():
            owner = _owner(lock)
            # Local PID death alone is deliberately NOT an automatic unlock policy.
            if not owner.get("slurm_job_id"):
                raise ValueError(
                    f"Stage locked: {relative}; automatic recovery requires a terminal Slurm owner"
                )
            recover_lock(root, stage, key, _guard=guard, automatic=True, output_dir=out)
        try:
            lock.mkdir()
        except FileExistsError as exc:
            raise ValueError(f"Stage locked: {relative}; owner changed during entry") from exc
        try:
            state = state_dir / "latest.json"
            record = {
                "attempt": token,
                "stage": str(relative),
                "state": "running",
                "started": datetime.datetime.now(datetime.timezone.utc).isoformat(),
            }
            if out.is_symlink():
                raise ValueError("Stage output is a symlink; refusing recovery")
            old = json.loads(state.read_text()) if state.exists() else {}
            if old.get("state") == "succeeded":
                raise ValueError(
                    f"Existing stage is successful or unowned: {out}; explicit invalidation required"
                )
            if out.exists() and _has_stage_data(out) and old.get("state") != "failed":
                raise ValueError(
                    f"Existing stage is successful or unowned: {out}; explicit invalidation required"
                )
            # Journal the transition before publication of the new running state.
            # If killed between these writes, recovery can distinguish an entry
            # transition from an unrelated/mismatched lock without guessing.
            owner = {
                "pid": os.getpid(),
                "hostname": socket.gethostname(),
                "slurm_job_id": os.environ.get("SLURM_JOB_ID"),
                "attempt": token,
                "entry_phase": "initializing",
                "previous_attempt": old.get("attempt"),
                "entry_output_admitted": True,
                "output_dir": str(out.absolute()),
            }
            _save(lock / "owner.json", owner)
            if out.exists() and _has_stage_data(out):
                if old.get("state") != "failed":
                    raise ValueError(
                        f"Existing stage is successful or unowned: {out}; explicit invalidation required"
                    )
                history = state_dir / ("failed-" + old["attempt"])
                if history.exists():
                    raise ValueError(f"Retained attempt already exists: {history}")
                out.rename(history)
            out.mkdir(parents=True, exist_ok=True)
            _save(state, record)
            owner["entry_phase"] = "running"
            _save(lock / "owner.json", owner)
            try:
                yield out
                for file in expected:
                    if not Path(file).exists():
                        raise ValueError(f"Declared output missing after command: {file}")
                record["state"] = "succeeded"
                _save(state, record)
            except BaseException as exc:
                # Retain before propagating: Snakemake may remove declared outputs.
                retained = state_dir / ("failed-" + token)
                if out.exists():
                    out.rename(retained)
                record.update(state="failed", error=str(exc), retained=str(retained))
                _save(state, record)
                raise
        finally:
            (lock / "owner.json").unlink(missing_ok=True)
            lock.rmdir()


def recover_lock(root, stage, key=None, *, _guard=None, automatic=False, output_dir=None):
    """Recover stale ownership, retaining partial outputs at interrupted-<attempt>.

    Slurm requires one exact job record with a terminal state; missing accounting,
    active/unknown states, query failures and ambiguous records keep the lock.
    The existing explicit local-PID recovery remains available; remote non-Slurm
    owners cannot be recovered. stage_attempt never invokes that local fallback.
    _guard is private: used only by stage_attempt/this function to avoid acquiring
    the same flock twice. Normal manual callers use the original three arguments.
    """
    root, relative, directory = _paths(root, stage, key)
    if _guard is None:
        with _stage_guard(directory) as guard:
            return recover_lock(root, stage, key, _guard=guard, automatic=automatic, output_dir=output_dir)
    lock = directory / "lock"
    owner = _owner(lock)
    state = directory / "latest.json"
    record = json.loads(state.read_text()) if state.exists() else {}
    if record.get("state") == "succeeded":
        raise ValueError("Successful stage: inspect before touching lock")
    entry_transition = (
        owner.get("entry_phase") == "initializing"
        and owner.get("entry_output_admitted") is True
        and owner.get("previous_attempt") == record.get("attempt")
    )
    if record.get("attempt") != owner["attempt"] and not entry_transition:
        raise ValueError("Stage record does not match lock owner; keep lock")
    job = owner.get("slurm_job_id")
    if job:
        if not str(job).isdigit():
            raise ValueError("Invalid job ID")
        try:
            result = subprocess.check_output(
                ["sacct", "-n", "-X", "-j", str(job), "--format=JobIDRaw,State", "--parsable2"],
                text=True,
                timeout=30,
            )
        except (OSError, subprocess.SubprocessError) as exc:
            raise ValueError("Cannot prove owning Slurm job terminal; keep lock") from exc
        states = []
        for row in result.splitlines():
            fields = row.split("|")
            if fields[0].strip() == str(job):
                value = fields[1].strip().split() if len(fields) > 1 else []
                states.append(value[0].rstrip("+") if value else "")
        terminal = {
            "COMPLETED",
            "FAILED",
            "CANCELLED",
            "TIMEOUT",
            "OUT_OF_MEMORY",
            "NODE_FAIL",
            "PREEMPTED",
            "BOOT_FAIL",
            "DEADLINE",
        }
        if automatic:
            # Lost/failed nodes cannot establish that old writers are gone.
            terminal -= {"NODE_FAIL", "BOOT_FAIL"}
        if len(states) != 1 or states[0] not in terminal:
            raise ValueError("Cannot prove owning Slurm job terminal; keep lock")
    else:
        if owner.get("hostname") != socket.gethostname():
            raise ValueError("Remote non-Slurm owner cannot be verified")
        try:
            os.kill(int(owner["pid"]), 0)
        except ProcessLookupError:
            pass
        else:
            raise ValueError("Owner PID still exists; keep lock")
    # Guard-aware callers cannot change this record; also reject an observed
    # change by a legacy/manual writer while the scheduler query was in flight.
    if _owner(lock) != owner:
        raise ValueError("Stage owner changed during recovery; keep lock")
    current = json.loads(state.read_text()) if state.exists() else {}
    if current != record:
        raise ValueError("Stage record changed during recovery; keep lock")
    out = Path(output_dir).absolute() if output_dir is not None else (root / relative).absolute()
    expected_output = owner.get("output_dir", str((root / relative).absolute()))
    if str(out) != expected_output:
        raise ValueError("Stage output path does not match owner; keep lock")
    if out.is_symlink():
        raise ValueError("Unexpected symlink")
    retained = directory / ("interrupted-" + owner["attempt"])
    if out.exists():
        if retained.exists():
            raise ValueError(f"Retained attempt already exists: {retained}")
        out.rename(retained)
    if entry_transition:
        record.update(
            previous_attempt=record.get("attempt"),
            attempt=owner["attempt"],
            stage=str(relative),
            recovered_entry_transition=True,
        )
    record.update(state="failed", reason="explicit_terminal_owner_recovery", retained=str(retained))
    _save(state, record)
    (lock / "owner.json").unlink()
    lock.rmdir()
    return record
