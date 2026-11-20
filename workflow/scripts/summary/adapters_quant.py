"""Native readers for one DRAM-v gene table or one coherent four-matrix abundance set."""

from __future__ import annotations

import csv
import math
import re
from dataclasses import dataclass
from pathlib import Path

from lib.abundance_bundle import MATRIX_NAMES, POLICIES, check_external_policies, read_policy_marker
from lib.states import EMPTY_CANDIDATES
from lib.tables import read_tsv
from source_functions import dramv_records

ORF_FIELDS = ("gene_id", "orf_id", "", "Unnamed: 0", "gene")
COORDINATES = ("start_position", "end_position")
ORF_POSITION = re.compile(r"[0-9]+(?:\.0+)?")


def _positive_position(raw):
    """A DRAM position is an integer; older tabular exports may serialize it as N.0."""
    if not ORF_POSITION.fullmatch(raw):
        return None
    position = int(raw.partition(".")[0])
    return position if position else None


def read_dramv_table(path, expected):
    """Validate selected scaffolds and recorded gene identities before the shared aggregation.

    DRAM-v's native gene ID is an unnamed pandas index. Some historical exports omit it
    and carry per-scaffold gene positions or coordinates instead. A projection with no
    gene axis can still be summarized using its individual rows.
    """
    # Keep the native reader's streaming behavior for large gene tables.
    with Path(path).open(newline="", encoding="utf-8") as handle:
        reader = csv.reader(handle, delimiter="\t")
        fields = next(reader, [])
        if "scaffold" not in fields:
            raise ValueError(f"{path}: missing required columns ['scaffold']")
        if len(fields) != len(set(fields)):
            raise ValueError(f"{path}: duplicate column names")
        return dramv_records(_dramv_rows(path, fields, reader, expected))


def _dramv_rows(path, fields, reader, expected):
    orf_field = next((name for name in ORF_FIELDS if name in fields), None)
    placed = "gene_position" in fields
    coordinate_columns = set(COORDINATES).intersection(fields)
    if coordinate_columns and len(coordinate_columns) != len(COORDINATES):
        raise ValueError(f"{path}: incomplete DRAM-v gene coordinates")
    seen_ids, seen_positions, seen_coordinates = set(), set(), set()
    for cells in reader:
        if len(cells) != len(fields):
            raise ValueError(f"{path}:{reader.line_num}: expected {len(fields)} fields, found {len(cells)}")
        row = dict(zip(fields, cells))
        scaffold = row["scaffold"]
        if not scaffold.strip():
            raise ValueError(f"{path}: blank scaffold in DRAM-v table")
        if scaffold not in expected:
            raise ValueError(f"{path}: unknown scaffold {scaffold!r}")
        if orf_field is not None:
            orf = row[orf_field]
            if not orf.strip():
                raise ValueError(f"{path}: blank ORF ID on {scaffold!r}")
            if orf in seen_ids:
                raise ValueError(f"{path}: duplicate ORF ID {orf!r}")
            seen_ids.add(orf)
        if placed:
            position = _positive_position(row["gene_position"].strip())
            if position is None:
                raise ValueError(f"{path}: invalid gene position on {scaffold!r}")
            key = scaffold, position
            if key in seen_positions:
                raise ValueError(f"{path}: duplicate gene position {position} on {scaffold!r}")
            seen_positions.add(key)
        if coordinate_columns:
            start, end = (_positive_position(row[column].strip()) for column in COORDINATES)
            if start is None or end is None or end < start:
                raise ValueError(f"{path}: invalid gene coordinates on {scaffold!r}")
            key = scaffold, start, end
            if key in seen_coordinates:
                raise ValueError(f"{path}: duplicate gene coordinates on {scaffold!r}: {start}-{end}")
            seen_coordinates.add(key)
        yield row


@dataclass(frozen=True)
class AbundanceBundle:
    """Four coherent matrices with the original cell strings and common sample order."""

    origin: str
    policy: str
    paths: dict[str, Path]
    sample_ids: list[str]
    matrices: dict[str, dict[str, dict[str, str]]]
    identity: str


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
