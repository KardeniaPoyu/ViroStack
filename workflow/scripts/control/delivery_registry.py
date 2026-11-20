"""Ordered delivery declarations from module-owned manifests."""

from pathlib import Path, PurePosixPath

from control.modules import discover

REPO = Path(__file__).resolve().parents[3]


def _relative(value):
    if not isinstance(value, str) or not value.strip() or not value.isprintable() or "\\" in value:
        raise ValueError(f"Unsafe delivery path: {value!r}")
    path = PurePosixPath(value)
    if path.is_absolute() or not path.parts or ".." in path.parts or path.as_posix() != value:
        raise ValueError(f"Unsafe delivery path: {value!r}")
    return path


def delivery_name(relative):
    path = _relative(relative)
    if len(path.parts) < 3 or path.parts[0] != "results":
        raise ValueError(f"Delivery source must be inside a module's results: {relative!r}")
    return "__".join(path.parts[1:])


def delivery_source(run, relative):
    delivery_name(relative)
    run = Path(run).resolve()
    path = run / relative
    if not path.resolve().is_relative_to(run / "results"):
        raise ValueError(f"Delivery source resolves outside the run's results: {relative!r}")
    return path


def declared_deliveries(repo):
    """Return the ordered paths, or None if this checkout predates declarations."""
    configured = False
    ranked = set()
    destinations = set()
    ordered, unranked = [], []
    for module in discover(Path(repo)):
        if "deliver" not in module:
            continue
        configured = True
        name = module["name"]
        entries = module["deliver"]
        if not isinstance(entries, list):
            raise ValueError(f"{name}: deliver must list relative files")
        for item in entries:
            if isinstance(item, str):
                raw, order = item, None
            elif isinstance(item, dict) and set(item) == {"path", "order"}:
                raw, order = item["path"], item["order"]
                if type(order) is not int or order < 1 or order in ranked:
                    raise ValueError(f"{name}: expected a distinct positive delivery order, found {order!r}")
                ranked.add(order)
            else:
                raise ValueError(f"{name}: invalid deliver entry {item!r}")
            path = f"results/{name}/{_relative(raw)}"
            target = delivery_name(path)
            if target in destinations:
                raise ValueError(f"{name}: duplicate flattened delivery name {target!r}")
            destinations.add(target)
            if order is None:
                unranked.append(path)
            else:
                ordered.append((order, path))
    if not configured:
        return None
    return (*[path for _, path in sorted(ordered)], *unranked)


def supplementary_paths(repo, *, fallback=REPO):
    """Use the selected checkout's registry, or the installed one for a legacy checkout."""
    paths = declared_deliveries(repo)
    if paths is None and Path(repo).resolve() != Path(fallback).resolve():
        paths = declared_deliveries(fallback)
    return () if paths is None else paths
