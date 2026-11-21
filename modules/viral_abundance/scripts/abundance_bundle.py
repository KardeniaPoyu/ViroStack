"""Read policy labels and check the ownership of imported ViroStack abundance matrices."""

import json
from pathlib import Path

from lib.states import COMPLETED, EMPTY_CANDIDATES, FILTERED_ALL, NO_HITS, public_state

MATRIX_NAMES = {
    "counts": "votu_counts_breadth_filtered.tsv",
    "tpm": "votu_tpm.tsv",
    "rpkm": "votu_rpkm.tsv",
    "mean_depth": "votu_mean_depth.tsv",
}
ABUNDANCE_METRICS = tuple(MATRIX_NAMES)
POLICIES = {"primary", "strict", "breadth_filtered"}


def _matrix_folders(paths):
    for name, raw in paths.items():
        path = Path(raw).resolve()
        if path.name == MATRIX_NAMES[name]:
            yield name, path.parent


def external_abundance_markers(paths):
    """Discover adjacent policy records for standard filenames so callers can declare them as inputs."""
    result = {}
    for _, folder in _matrix_folders(paths):
        marker = folder / "status.json"
        if marker.is_file():
            result[str(folder)] = str(marker.resolve())
    return result


def legacy_policy_label(policy):
    """Return the policy label used by the historical long-table receipt."""
    return policy.removeprefix("coverm_")


def read_policy_marker(path, *, strict=False):
    try:
        record = json.loads(Path(path).read_text())
    except (UnicodeError, json.JSONDecodeError):
        if strict:
            raise ValueError(f"Invalid abundance policy marker: {path}") from None
        return None, {}
    if not isinstance(record, dict):
        if strict:
            raise ValueError(f"Invalid abundance policy marker: {path}")
        return None, {}
    label = record.get("policy") or record.get("default_policy")
    if not isinstance(label, str) or label.removeprefix("coverm_") not in POLICIES:
        return None, record
    policy = label.removeprefix("coverm_")
    if strict:
        _check_policy_marker(path, record)
    return policy, record


def _check_policy_marker(path, record):
    observed = {
        record[key].removeprefix("coverm_")
        for key in ("policy", "default_policy")
        if isinstance(record.get(key), str)
    } & POLICIES
    if len(observed) > 1:
        raise ValueError(f"{path}: conflicting abundance policy labels")
    state = record.get("state")
    if state is None:  # Older policy markers may only record the chosen policy.
        return
    try:
        usable = public_state(state) in {COMPLETED, EMPTY_CANDIDATES, FILTERED_ALL, NO_HITS}
    except (TypeError, ValueError):
        usable = False
    if not usable:
        raise ValueError(f"{path} has no usable abundance result: {state!r}")


def check_external_policies(paths, *, markers=None):
    """Reject conflicting known policies. A shared label alone cannot verify a shared origin.

    Legacy callers discover adjacent records. Typed callers pass their declared folder→marker
    input mapping (including an empty mapping) so no optional file is discovered at execution.
    """
    explicit = markers is not None
    folders = dict(_matrix_folders(paths))
    markers = external_abundance_markers(paths) if markers is None else markers
    expected = {str(folder): folder / "status.json" for folder in folders.values()}
    policies = {}
    for folder, marker in markers.items():
        if folder not in expected or Path(marker).resolve() != expected[folder].resolve():
            raise ValueError(f"Abundance policy marker is not adjacent to a selected matrix: {marker}")
        policy, _ = read_policy_marker(marker, strict=explicit)
        if policy:
            policies[folder] = policy
    if len(set(policies.values())) > 1:
        details = ", ".join(
            f"{metric}: {policies[str(folder)]} ({markers[str(folder)]})"
            for metric, folder in folders.items()
            if str(folder) in policies
        )
        raise ValueError(f"Imported abundance matrices have conflicting policies: {details}")


def check_external_abundance_origins(paths):
    """Control-plane check of product ownership for the typed import route.

    The run identity travels with a relocated, receipted result. Unknown/unreceipted local
    inputs stay eligible for the legacy explicit route. The controller already records and
    hashes the selected imports when it builds the consuming run's scientific identity.
    """
    from control.products import verify_import

    identities, fingerprints = set(), set()
    receipts = {}
    for raw in paths.values():
        path = Path(raw).resolve()
        for run in path.parents:
            provenance = run / "provenance"
            if not (provenance / "run.json").is_file():
                continue
            receipt = provenance / "products.json"
            if receipt.is_file():
                owned = verify_import(path)
                identities.add(owned["run_identity"])
                if run not in receipts:
                    receipts[run] = json.loads(receipt.read_text()).get("files", {})
                fingerprint = _bundle_fingerprint(path.parent.relative_to(run), receipts[run])
                if fingerprint is not None:
                    fingerprints.add(fingerprint)
            break
    if len(identities) > 1:
        raise ValueError("Imported abundance matrices have conflicting receipted run identities")
    if len(fingerprints) > 1:
        raise ValueError("Imported abundance matrices have conflicting receipted bundle hashes")


def _bundle_fingerprint(folder, receipt_files):
    """Compare complete policy outputs by the four hashes recorded together by their producer."""
    hashes = tuple(
        receipt_files.get(str(folder / filename), {}).get("sha256") for filename in MATRIX_NAMES.values()
    )
    return hashes if all(isinstance(checksum, str) and checksum for checksum in hashes) else None
