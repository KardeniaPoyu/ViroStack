"""The source run of an extension: its identity, state, receipts, and verification of its products."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from control.identity import IdentityError, digest
from control.products import verify_import
from control.status import (
    DEAD,
    effective_config,
    inspect_guard,
    list_attempts,
    module_states,
    read_json,
    refusal,
)


@dataclass(frozen=True)
class Source:
    run: Path
    run_identity: str
    scientific: dict
    attempt: dict
    effective: dict
    receipts: dict
    release_dir: Path | None
    release_id: str | None
    states: dict
    samples: tuple[str, ...]

    def enabled_modules(self) -> list[str]:
        modules = self.effective.get("modules", {})
        return sorted(name for name, item in modules.items() if item.get("enabled"))


@dataclass(frozen=True)
class Verified:
    relative: str
    path: Path
    sha256: str
    size: int


def guard_message(guard: dict) -> str:
    if guard.get("liveness") == DEAD:
        return (
            "the source run holds a stale writer guard (its process is gone); clear it with "
            "`release-guard --run SOURCE_RUN --confirm-stale` before reusing anything from it"
        )
    return refusal(guard)


def release_of(attempt: dict) -> tuple[Path | None, str | None]:
    recorded = attempt.get("release")
    directory = Path(recorded) if recorded else None
    if directory is None or not directory.is_dir():
        return None, Path(recorded).name if recorded else None
    record = read_json(directory / "release.json") or {}
    return directory, record.get("release_id") or directory.name


def load_source(run: Path) -> Source:
    run = Path(run).resolve()
    record = read_json(run / "provenance/run.json")
    if not run.is_dir() or record is None:
        raise IdentityError(f"Not an owned run directory (no provenance/run.json): {run}", code="REU003")
    guard = inspect_guard(run)
    if guard["present"]:
        raise IdentityError(guard_message(guard), code="REU002")
    attempts = list_attempts(run, guard)
    if not attempts:
        raise IdentityError(f"Source run has no recorded attempt: {run}", code="REU003")
    latest = attempts[-1]
    effective = effective_config(run, latest)
    receipts = read_json(run / "provenance/products.json")
    if effective is None or receipts is None:
        raise IdentityError(
            f"Source run lacks its effective configuration or product receipt: {run}", code="REU003"
        )
    modules = sorted(name for name, item in effective.get("modules", {}).items() if item.get("enabled"))
    scientific = record.get("scientific_identity") or {}
    release_dir, release_id = release_of(latest)
    return Source(
        run,
        record.get("identity", ""),
        scientific,
        latest,
        effective,
        receipts,
        release_dir,
        release_id,
        module_states(run, modules),
        tuple(sorted(scientific.get("samples", {}))),
    )


def completion_problem(source: Source, module: str) -> str | None:
    """Why the module is not a completed product of the source run, or None."""
    if module not in source.enabled_modules():
        return f"{module} was not enabled in the source run"
    state = source.states.get(module, "unknown")
    if state == "completed":
        return None
    if state == "unknown" and source.attempt["state"] == "succeeded":
        return None
    return f"{module} is {state!r} in the source run (latest attempt {source.attempt['state']})"


def verify_product(source: Source, relative: str) -> tuple[Verified | None, str | None]:
    """Receipt check through the same function the new run applies when it hashes its inputs."""
    path = source.run / relative
    try:
        verify_import(path)
    except IdentityError as exc:
        return None, str(exc)
    files = source.receipts.get("files", {})
    if path.is_dir():
        members = source.receipts.get("directories", {}).get(relative, [])
        listing = {member: files[member]["sha256"] for member in members}
        size = sum(files[member]["size"] for member in members)
        return Verified(relative, path, digest(listing), size), None
    return Verified(relative, path, files[relative]["sha256"], files[relative]["size"]), None
