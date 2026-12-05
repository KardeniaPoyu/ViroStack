"""Validate native vConTACT3 outputs and publish version-labelled query/reference evidence.

No conversion of v3 predicted taxa into v2 viral-cluster IDs or main abundance
source. Blank predictions remain unassigned; pipe-delimited predictions remain
ambiguous. External CPU results are accepted only with input/file hash receipts.
"""

import argparse
import csv
import hashlib
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "workflow/scripts"))
from lib.fasta import open_fasta  # noqa: E402

RANKS = ("realm", "kingdom", "phylum", "class", "order", "family", "subfamily", "genus")


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(4 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


ASSIGNMENT_FIELDS = ["Genome", "Reference", *[rank + "_prediction" for rank in RANKS]]
EVIDENCE_FIELDS = [
    "votu_id",
    "rank",
    "prediction",
    "status",
    "network_support",
    "vog_support",
    "native_evidence",
    "method",
    "limitation",
]


def catalog_records(path):
    """Catalog sequence IDs; an empty catalog has none, a duplicate or blank ID is an error."""
    ids = []
    with open_fasta(path) as stream:
        for line in stream:
            if line.startswith(">"):
                fields = line[1:].split()
                if not fields:
                    raise ValueError("Blank catalog ID")
                ids.append(fields[0])
    if len(ids) != len(set(ids)):
        raise ValueError("Empty/duplicate catalog IDs")
    return set(ids)


def catalog_ids(path):
    ids = catalog_records(path)
    if not ids:
        raise ValueError("Empty/duplicate catalog IDs")
    return ids


def accept_empty(catalog, reference_ids_file, input_receipt, output):
    """Record an empty catalog: vConTACT3 is not run and the gene-sharing result is ``no_candidates``."""
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    input_record = json.loads(Path(input_receipt).read_text())
    sha = digest(catalog)
    if catalog_records(catalog) or input_record.get("sha256") != sha or input_record.get("sequences") != 0:
        raise ValueError("Empty-catalog receipt mismatch")
    manifest = {
        "schema_version": 1,
        "status": "no_candidates",
        "method": "vConTACT3",
        "tool_version": "3.2.4",
        "database_version": "232",
        "domain": "prokaryotes",
        "catalog_sha256": sha,
        "catalog_sequences": 0,
        "query_rows": 0,
        "reference_rows": 0,
        "reference_ids_sha256": digest(reference_ids_file),
        "files": {},
        "interpretation": "empty viral catalog: vConTACT3 was not run; no gene-sharing evidence",
    }
    if Path(reference_ids_file).resolve() != (output / "reference_ids.txt").resolve():
        shutil.copyfile(reference_ids_file, output / "reference_ids.txt")
    (output / "vcontact3_accepted.json").write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest


def assignments(path, inputs, reference_ids):
    with Path(path).open(newline="") as f:
        reader = csv.DictReader(f)
        required = {"Genome", "Reference", *[rank + "_prediction" for rank in RANKS]}
        if not required <= set(reader.fieldnames or []):
            raise ValueError("Native v3 schema mismatch")
        fields = list(reader.fieldnames)
        rows = list(reader)
    ids = [row["Genome"] for row in rows]
    if len(ids) != len(set(ids)) or "" in ids:
        raise ValueError("Blank/duplicate v3 output IDs")
    if inputs - set(ids):
        raise ValueError("Missing input catalog IDs")
    extras = set(ids) - inputs
    if not extras <= reference_ids:
        raise ValueError("Unknown non-input/non-reference v3 IDs")
    for row in rows:
        flag = row["Reference"].lower()
        if flag not in {"", "true", "false"}:
            raise ValueError("Unexpected reference flag")
        if row["Genome"] in inputs and flag == "true":
            raise ValueError("Input incorrectly marked reference")
        if row["Genome"] in extras and flag == "false":
            raise ValueError("Reference incorrectly marked query")
    return (
        fields,
        [row for row in rows if row["Genome"] in inputs],
        [row for row in rows if row["Genome"] in extras],
    )


def write(path, fields, records):
    with Path(path).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(records)


def accept(catalog, source, reference_ids_file, tool_log, input_receipt, output):
    """Attest the already-completed CPU run; original Slurm FAILED is NOT overwritten."""
    source = Path(source)
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    input_record = json.loads(Path(input_receipt).read_text())
    sha = digest(catalog)
    inputs = catalog_ids(catalog)
    if input_record.get("sha256") != sha or input_record.get("sequences") != len(inputs):
        raise ValueError("CPU input receipt mismatch")
    if "vConTACT3 3.2.4 finished successfully!" not in Path(tool_log).read_text():
        raise ValueError("No native tool successful exit evidence")
    reference_ids = set(Path(reference_ids_file).read_text().splitlines())
    native = source / "exports/final_assignments.csv"
    fields, queries, references = assignments(native, inputs, reference_ids)
    paths = [
        native,
        source / "exports/performance_metrics.csv",
        *sorted((source / "exports/networks").glob("*.graphml")),
    ]
    if len(paths) < 3:
        raise ValueError("Missing native graph exports")
    manifest = {
        "schema_version": 1,
        "status": "computed",
        "method": "vConTACT3",
        "tool_version": "3.2.4",
        "database_version": "232",
        "domain": "prokaryotes",
        "catalog_sha256": sha,
        "catalog_sequences": len(inputs),
        "query_rows": len(queries),
        "reference_rows": len(references),
        "reference_ids_sha256": digest(reference_ids_file),
        "tool_log_sha256": digest(tool_log),
        "files": {
            str(p.relative_to(source)): {"sha256": digest(p), "bytes": p.stat().st_size} for p in paths
        },
        "source": str(source),
        "interpretation": "version-labelled viral gene-sharing/taxonomy predictions; not infection or primary abundance taxonomy",
    }
    if Path(reference_ids_file).resolve() != (output / "reference_ids.txt").resolve():
        shutil.copyfile(reference_ids_file, output / "reference_ids.txt")
    (output / "vcontact3_accepted.json").write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest


def import_native(catalog, source, receipt, reference_ids_file, output):
    source = Path(source)
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    r = json.loads(Path(receipt).read_text())
    if (
        r.get("status") != "computed"
        or r.get("method") != "vConTACT3"
        or r.get("tool_version") != "3.2.4"
        or r.get("database_version") != "232"
    ):
        raise ValueError("Unsupported v3 receipt")
    if r["catalog_sha256"] != digest(catalog) or r["source"] != str(source):
        raise ValueError("v3 source/input mismatch")
    if r["reference_ids_sha256"] != digest(reference_ids_file):
        raise ValueError("Reference identity changed")
    for rel, record in r["files"].items():
        rel = Path(rel)
        if rel.is_absolute() or ".." in rel.parts:
            raise ValueError("Unsafe native path")
        p = source / rel
        if (
            p.is_symlink()
            or not p.is_file()
            or p.stat().st_size != record["bytes"]
            or digest(p) != record["sha256"]
        ):
            raise ValueError("Native v3 file changed: " + str(rel))
        target = output / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(p, target)
    assignments(
        output / "exports/final_assignments.csv",
        catalog_ids(catalog),
        set(Path(reference_ids_file).read_text().splitlines()),
    )
    result = dict(r, native_output=str(output), source_receipt_sha256=digest(receipt))
    (output.parent / "vcontact3_manifest.json").write_text(json.dumps(result, indent=2) + "\n")


def summarize_empty(catalog, record, manifest, output):
    """Header-only tables and summary.json ``no_candidates`` for an accepted empty catalog."""
    if catalog_records(catalog) or digest(catalog) != record["catalog_sha256"]:
        raise ValueError("Summary input changed")
    write(output / "query_assignments.tsv", ASSIGNMENT_FIELDS, [])
    write(output / "reference_assignments.tsv", ASSIGNMENT_FIELDS, [])
    write(output / "prediction_evidence.tsv", EVIDENCE_FIELDS, [])
    summary = {
        "status": "no_candidates",
        "method": "vConTACT3",
        "query_count": 0,
        "reference_count": 0,
        "native_graphs": [],
        "manifest_sha256": digest(manifest),
        "meaning": "empty viral catalog: vConTACT3 was not run; no gene-sharing evidence",
    }
    (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")


def summarize(catalog, native, reference_ids_file, manifest, output):
    native = Path(native)
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    record = json.loads(Path(manifest).read_text())
    if record.get("status") in ("empty_candidates", "no_candidates"):
        summarize_empty(catalog, record, manifest, output)
        return
    fields, queries, references = assignments(
        native / "exports/final_assignments.csv",
        catalog_ids(catalog),
        set(Path(reference_ids_file).read_text().splitlines()),
    )
    r = json.loads(Path(manifest).read_text())
    if (
        digest(catalog) != r["catalog_sha256"]
        or digest(native / "exports/final_assignments.csv")
        != r["files"]["exports/final_assignments.csv"]["sha256"]
    ):
        raise ValueError("Summary input changed")
    write(output / "query_assignments.tsv", fields, queries)
    write(output / "reference_assignments.tsv", fields, references)
    evidence = []
    for row in queries:
        for rank in RANKS:
            value = row[rank + "_prediction"]
            evidence.append(
                {
                    "votu_id": row["Genome"],
                    "rank": rank,
                    "prediction": value,
                    "status": "unassigned" if not value else ("ambiguous" if "|" in value else "predicted"),
                    "network_support": row.get(rank + "_network_support", ""),
                    "vog_support": row.get(rank + "_vog_support", ""),
                    "native_evidence": row.get(rank + "_evidence", ""),
                    "method": "vConTACT3_3.2.4_v232",
                    "limitation": "computational_prediction;not_primary_abundance_taxonomy",
                }
            )
    write(output / "prediction_evidence.tsv", EVIDENCE_FIELDS, evidence)
    (output / "summary.json").write_text(
        json.dumps(
            {
                "status": "computed",
                "method": "vConTACT3",
                "query_count": len(queries),
                "reference_count": len(references),
                "native_graphs": sorted(str(p) for p in (native / "exports/networks").glob("*.graphml")),
                "manifest_sha256": digest(manifest),
                "meaning": "v3 prediction evidence, not v2 VC IDs; no annotation-free-to-zero or ambiguity collapse",
            },
            indent=2,
        )
        + "\n"
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("command", choices=["accept", "import", "summarize"])
    p.add_argument("--catalog", required=True, type=Path)
    p.add_argument("--source", type=Path)
    p.add_argument("--receipt", type=Path)
    p.add_argument("--references", required=True, type=Path)
    p.add_argument("--tool-log", type=Path)
    p.add_argument("--input-receipt", type=Path)
    p.add_argument("--native", type=Path)
    p.add_argument("--manifest", type=Path)
    p.add_argument("--output", required=True, type=Path)
    a = p.parse_args()
    if a.command == "accept":
        accept(a.catalog, a.source, a.references, a.tool_log, a.input_receipt, a.output)
    elif a.command == "import":
        import_native(a.catalog, a.source, a.receipt, a.references, a.output)
    else:
        summarize(a.catalog, a.native, a.references, a.manifest, a.output)


if __name__ == "__main__":
    main()
