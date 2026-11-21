"""Read the recorded table contracts owned by installed modules."""

from pathlib import Path

from control.module_hooks import load_hooks
from control.modules import describe, discover, module_dirs
from control.owner_declarations import ordered_owner_data
from lib.feature_products import name_ok, stable_path


def legacy_verification(repo):
    records = []
    non_state = set()
    for directory in module_dirs(repo):
        document = describe(directory)
        spec = document.get("legacy_verification")
        if spec is None:
            continue
        order = spec["order"]
        columns = tuple(spec["representative_columns"])
        if type(order) is not int or order < 1 or not columns or len(columns) != len(set(columns)):
            raise ValueError(f"{directory.name}: invalid legacy verification declaration")
        records.append((order, document["name"], columns))
        non_state.update(spec.get("non_state_columns", ()))
    if len({order for order, _, _ in records}) != len(records):
        raise ValueError("Legacy verification order must be distinct")
    return {name: columns for _, name, columns in sorted(records)}, non_state


def declared_checks(repo, common, contracts):
    """Resolve check functions from the installed owner directories in report order."""
    root = Path(repo).resolve() / "modules"
    checks = list(common)
    orders, names = {record[0] for record in common}, {record[2] for record in common}
    for name, (owner, spec) in ordered_owner_data(repo, "contract_checks").items():
        if (
            set(spec) != {"order", "contract", "function"}
            or spec["order"] in orders
            or name in names
            or not name_ok(spec["function"])
            or not name_ok(spec["contract"])
            or spec["contract"] not in contracts
        ):
            raise ValueError(f"{owner}: invalid contract check declaration for {name}")
        directory = (root / owner).resolve()
        source = (directory / "scripts/verify_legacy.py").resolve()
        if not directory.is_relative_to(root) or not source.is_relative_to(directory) or not source.is_file():
            raise ValueError(f"{owner}: missing or unsafe contract checker")
        check = getattr(load_hooks(source), spec["function"], None)
        if not callable(check):
            raise ValueError(f"{owner}: missing contract checker {spec['function']}")
        orders.add(spec["order"])
        names.add(name)
        checks.append((spec["order"], spec["contract"], name, check))
    return tuple((contract, name, check) for _, contract, name, check in sorted(checks))


def required_receipt_paths(repo, enabled):
    files = set()
    for module in discover(repo):
        name = module["name"]
        if name not in enabled:
            continue
        entries = module.get("required_receipts", [])
        if not isinstance(entries, list):
            raise ValueError(f"{name}: required_receipts must list result paths")
        files.update(f"results/{name}/{stable_path(path, relative=True)}" for path in entries)
    return files


def legacy_input_layouts(repo):
    """Read the documented file roles used to open historical result layouts."""
    layouts = {}
    for name, (owner, raw) in ordered_owner_data(repo, "verification_views").items():
        layout = dict(raw)
        if "files" in layout:
            if not isinstance(layout["files"], dict):
                raise ValueError(f"{owner}: verification view files must be a mapping")
            layout["files"] = {
                role: stable_path(path, relative=True) for role, path in layout["files"].items()
            }
        if "pattern" in layout:
            layout["pattern"] = stable_path(layout["pattern"], relative=True)
        layouts[name] = owner, layout
    return layouts
