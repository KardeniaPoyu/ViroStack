"""Strict shared I/O for downstream-only analyses; never treats missing as zero."""

from __future__ import annotations
import csv
import hashlib
import json
import math
import platform
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lib.fasta import open_fasta  # noqa: E402

MISSING = {"", "-", "NA", "N/A", "None"}


def text(value):
    value = str(value or "").strip()
    return "" if value in MISSING else value


def read(path, required=(), delimiter="\t"):
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        fields = reader.fieldnames or []
        if not fields or len(fields) != len(set(fields)) or not set(required) <= set(fields):
            raise ValueError(f"invalid/missing/duplicate header in {path}; required: {required}")
        rows = list(reader)
        if any(None in row or any(v is None for v in row.values()) for row in rows):
            raise ValueError(f"ragged rows in {path}")
        return rows, fields


def number(value, label, minimum=0, maximum=None):
    try:
        result = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"missing/invalid number in {label}: {value!r}") from exc
    if not math.isfinite(result) or result < minimum or (maximum is not None and result > maximum):
        raise ValueError(f"out-of-range/nonfinite number in {label}: {value!r}")
    return result


def unique(rows, key):
    result = {}
    for row in rows:
        item = text(row.get(key))
        if not item or item in result:
            raise ValueError(f"missing/duplicate {key}: {item!r}")
        result[item] = row
    return result


def write(path, rows, fields):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def dataset(annotation, abundance, metadata):
    ann = unique(read(annotation, ["votu"])[0], "votu")
    meta = unique(read(metadata, ["sample_id"])[0], "sample_id")
    if not meta:
        raise ValueError("metadata must contain samples")
    ab = {}
    abundance_rows = read(abundance, ["sample_id", "votu", "tpm"])[0]
    observed_samples = {row["sample_id"] for row in abundance_rows}
    if observed_samples != set(meta):
        raise ValueError("metadata and abundance sample IDs must match exactly")
    for row in abundance_rows:
        key = row["sample_id"], row["votu"]
        if key in ab or key[1] not in ann:
            raise ValueError(f"duplicate/unknown abundance sample or vOTU: {key}")
        ab[key] = number(row["tpm"], f"TPM {key}")
    if len(ab) != len(meta) * len(ann):
        raise ValueError("metadata and abundance must match exactly: dense sample x vOTU table required")
    return ann, ab, meta


def matrix(path, links, abundance, samples):
    """links: feature -> SET of carrier vOTUs. One vOTU contributes once per feature."""
    write(
        path,
        [
            dict(feature_id=feature, **{s: sum(abundance[s, v] for v in carriers) for s in samples})
            for feature, carriers in sorted(links.items())
        ],
        ["feature_id", *samples],
    )


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def provenance(outdir, inputs, parameters, script, status="computed", software=None):
    payload = {
        "status": status,
        "used_on_samples": "not_asserted_by_adapter",
        "inputs": [{"path": str(Path(p).resolve()), "sha256": digest(p)} for p in inputs if p],
        "parameters": parameters,
        "software": {"python": platform.python_version(), **(software or {})},
        "code": {"path": str(Path(script).resolve()), "sha256": digest(script)},
        "shared_io_sha256": digest(__file__),
    }
    Path(outdir).mkdir(parents=True, exist_ok=True)
    (Path(outdir) / "provenance.json").write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n")


def fasta(path):
    records = {}
    name = None
    with open_fasta(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                if not name or name in records:
                    raise ValueError(f"duplicate/blank FASTA ID in {path}: {name}")
                records[name] = ""
            elif name is None:
                raise ValueError(f"sequence before FASTA header in {path}")
            else:
                records[name] += line.upper()
    if any(not seq for seq in records.values()):
        raise ValueError(f"empty FASTA sequence in {path}")
    return records
