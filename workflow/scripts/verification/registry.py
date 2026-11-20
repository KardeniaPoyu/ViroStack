"""Read the recorded table contracts owned by installed modules."""

from control.modules import describe, module_dirs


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
