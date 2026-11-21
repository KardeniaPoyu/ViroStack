"""Read policy labels and check the ownership of imported ViroStack abundance matrices."""

import csv
import json
import math
from dataclasses import dataclass
from pathlib import Path

from lib.states import COMPLETED, EMPTY_CANDIDATES, FILTERED_ALL, NO_HITS, public_state
from lib.tables import read_tsv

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


POLICY_FOLDER_PREFIX = "coverm_"


def legacy_policy_label(policy):
    """Return the policy label used by the historical long-table receipt."""
    return policy.removeprefix(POLICY_FOLDER_PREFIX)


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


@dataclass(frozen=True)
class AbundanceBundle:
    """Four coherent matrices with the original cell strings and common sample order."""

    origin: str
    policy: str
    paths: dict[str, Path]
    sample_ids: list[str]
    matrices: dict[str, dict[str, dict[str, str]]]
    identity: str


def _read_direct_matrix(path, expected):
    """Read the original four-file import format, retaining its exact text and checks."""
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        if not fields or fields[0] != "vOTU" or len(fields) != len(set(fields)):
            raise ValueError(f"Invalid matrix header: {path}")
        samples = fields[1:]
        values = {}
        for row in reader:
            votu = row.get("vOTU", "")
            if not votu or votu in values or None in row:
                raise ValueError(f"Duplicate or malformed matrix row: {path}")
            for sample in samples:
                try:
                    value = float(row[sample])
                except (TypeError, ValueError):
                    raise ValueError(f"Invalid matrix value: {path}/{votu}/{sample}") from None
                if not math.isfinite(value) or value < 0:
                    raise ValueError(f"Invalid matrix value: {path}/{votu}/{sample}")
            values[votu] = row
    if values.keys() != expected:
        raise ValueError(f"Abundance matrix/catalog ID mismatch: {path}")
    return values, samples


def read_direct_abundance_bundle(inputs, expected, out):
    """Read a retained binding without the explicit policy files of newer bundles."""
    paths = {name: Path(inputs[name]).resolve() for name in ABUNDANCE_METRICS}
    native_root = Path(out).resolve().parent / "viral_abundance"
    native = [path for path in paths.values() if native_root in path.parents]
    if native:
        folders = {path.parent for path in native}
        if len(native) != len(paths) or len(folders) != 1:
            raise ValueError(
                "Abundance matrices are not one set: "
                + ", ".join(f"{name} {path}" for name, path in paths.items())
                + "; result_summary joins all four of one set, imported or this run's (CFG022)"
            )
        status_path = folders.pop() / "status.json"
        record = json.loads(status_path.read_text())
        policy = record.get("policy") if isinstance(record, dict) else None
        if not isinstance(policy, str) or not policy:
            raise ValueError(f"{status_path} names no abundance policy")
        origin, policy, identity = "this_run", policy.removeprefix("coverm_"), "native_policy_folder"
    else:
        check_external_policies(paths)
        origin, policy, identity = "imported", "explicit", "unverified"

    matrices, axes = {}, {}
    for name, path in paths.items():
        matrices[name], axes[name] = _read_direct_matrix(path, expected)
    sample_ids = axes["tpm"]
    if any(axis != sample_ids for axis in axes.values()):
        raise ValueError("Abundance matrix sample columns differ")
    return AbundanceBundle(origin, policy, paths, sample_ids, matrices, identity)


def _read_matrix(path, expected):
    fields, rows = read_tsv(path, ("vOTU",))
    if fields[0] != "vOTU":
        raise ValueError(f"Invalid matrix header: {path}; the first column must be vOTU")
    samples = fields[1:]
    if not samples or any(not sample.strip() for sample in samples):
        raise ValueError(f"{path}: blank sample ID or no sample columns")
    matrix = {}
    for row in rows:
        votu = row["vOTU"]
        if not votu.strip() or votu in matrix:
            raise ValueError(f"{path}: blank or duplicate vOTU {votu!r}")
        for sample in samples:
            try:
                value = float(row[sample])
            except ValueError:
                raise ValueError(f"Invalid matrix value: {path}/{votu}/{sample}") from None
            if not math.isfinite(value) or value < 0:
                raise ValueError(f"Invalid matrix value: {path}/{votu}/{sample}")
        matrix[votu] = row
    if matrix.keys() != expected:
        raise ValueError(f"Abundance matrix/catalog ID mismatch: {path}")
    return matrix, samples


def _native_policy(folder, status_path):
    expected_status = (folder / "status.json").resolve()
    if Path(status_path).resolve() != expected_status:
        raise ValueError(f"Abundance status does not belong to the selected matrix folder: {status_path}")
    policy, record = read_policy_marker(status_path, strict=True)
    if policy is None:
        raise ValueError(f"{status_path} names no recognized abundance policy")
    folder_policy = folder.name.removeprefix("coverm_")
    if folder_policy in POLICIES and folder_policy != policy:
        raise ValueError(f"{status_path}: abundance policy does not match {folder.name}/")
    return policy, record


def read_abundance_bundle(inputs, expected, out, *, status_path=None, external_status_paths=None):
    """Read all four metrics as one selection, using declared policy inputs only."""
    missing = [metric for metric in MATRIX_NAMES if not inputs.get(metric)]
    if missing:
        raise ValueError(
            f"Abundance adapter requires all four matrices (CFG022); missing {', '.join(missing)}"
        )
    paths = {metric: Path(inputs[metric]).resolve() for metric in MATRIX_NAMES}
    if len(set(paths.values())) != len(paths):
        raise ValueError("Abundance matrices must be four distinct input files (CFG022)")
    native_root = Path(out).resolve().parent / "viral_abundance"
    native = [path for path in paths.values() if native_root in path.parents]
    if native:
        folders = {path.parent for path in native}
        if len(native) != len(paths) or len(folders) != 1:
            raise ValueError("Abundance matrices are not one set: expected one policy folder (CFG022)")
        if external_status_paths:
            raise ValueError("External policy markers cannot describe this run's own abundance set")
        folder = next(iter(folders))
        if status_path is None:
            raise ValueError("The native abundance adapter requires the selected policy status")
        if any(path.name != MATRIX_NAMES[metric] for metric, path in paths.items()):
            raise ValueError("Abundance adapter received the wrong native file name for a metric")
        policy, record = _native_policy(folder, status_path)
        if "reference_sequences" in record and record["reference_sequences"] != len(expected):
            raise ValueError("Abundance status reference count differs from the catalog")
        if expected and record.get("state") in (EMPTY_CANDIDATES, "no_candidates"):
            raise ValueError("Empty abundance status conflicts with the selected nonempty catalog")
        origin, identity = "this_run", "native_policy_folder"
    else:
        if status_path is not None:
            raise ValueError("A native abundance status cannot describe imported matrices")
        check_external_policies(paths, markers=external_status_paths or {})
        origin, policy, identity, record = "imported", "explicit", "unverified", {}

    matrices, axes = {}, {}
    for metric, path in paths.items():
        matrices[metric], axes[metric] = _read_matrix(path, expected)
    sample_ids = axes["tpm"]
    if any(axis != sample_ids for axis in axes.values()):
        raise ValueError("Abundance matrix sample columns differ")
    if "samples" in record and record["samples"] != sample_ids:
        raise ValueError("Abundance status sample columns differ from the selected matrices")
    return AbundanceBundle(origin, policy, paths, sample_ids, matrices, identity)
