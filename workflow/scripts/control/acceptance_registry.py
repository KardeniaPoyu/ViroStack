"""Load ordered acceptance checks declared by installed module owners."""

from pathlib import Path

from control.module_hooks import load_hooks
from control.modules import module_dirs


def load_checks(repo, core, *, required_positions=()):
    """Return checks in their declared order and the names exposed by the historical script."""
    root = Path(repo).resolve() / "modules"
    ordered, exports, native = {}, {}, {}

    def expose(name, value):
        if not isinstance(name, str) or not name.isidentifier() or name.startswith("_") or name in exports:
            raise ValueError(f"Invalid or duplicate acceptance export {name!r}")
        exports[name] = value

    def register(entries):
        for position, check in entries:
            if type(position) is not int or position < 0 or position in ordered:
                raise ValueError(f"Invalid or duplicate acceptance check position {position!r}")
            if not callable(check):
                raise ValueError(f"Acceptance check at position {position} is not callable")
            expose(check.__name__, check)
            ordered[position] = check

    register(core)
    for directory in module_dirs(repo):
        path = directory / "acceptance.py"
        if not path.is_file():
            continue
        if not directory.resolve().is_relative_to(root) or not path.resolve().is_relative_to(
            directory.resolve()
        ):
            raise ValueError(f"Acceptance check file must be inside its module: {path}")
        owner = load_hooks(path)
        register(getattr(owner, "CHECKS", ()))
        for name, value in getattr(owner, "LEGACY_EXPORTS", {}).items():
            expose(name, value)
        for name, value in getattr(owner, "NATIVE_EVIDENCE", {}).items():
            # A module supplies completion evidence only for itself.
            if name != directory.name or not callable(value):
                raise ValueError(f"Invalid native completion evidence {name!r} in {path}")
            native[name] = value
    if missing := sorted(set(required_positions) - ordered.keys()):
        raise ValueError(f"Acceptance is missing required check positions {missing}")
    exports["NATIVE_EVIDENCE"] = native
    return [ordered[position] for position in sorted(ordered)], exports
