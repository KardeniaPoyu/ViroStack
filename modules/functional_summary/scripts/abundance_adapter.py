"""Convert declared wide carrier DNA matrices to KEGG helper's long schema."""

import argparse
import csv
from pathlib import Path


def matrix(path):
    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        fields = reader.fieldnames or []
        if not fields or fields[0] != "vOTU" or len(fields) != len(set(fields)) or len(fields) < 2:
            raise ValueError("Expected unique vOTU and sample matrix headers")
        rows = {}
        for row in reader:
            key = row["vOTU"]
            if not key or key in rows or None in row or any(x is None for x in row.values()):
                raise ValueError("Invalid or duplicate abundance matrix row")
            rows[key] = row
        return fields[1:], rows


def convert(tpm, counts, sample_table, abundance_out, metadata_out):
    ts, tv = matrix(tpm)
    cs, cv = matrix(counts)
    with open(sample_table, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if not reader.fieldnames or "sample" not in reader.fieldnames:
            raise ValueError("Missing sample column")
        samples = [row["sample"] for row in reader]
    if (
        not samples
        or len(set(samples)) != len(samples)
        or set(samples) != set(ts)
        or set(ts) != set(cs)
        or set(tv) != set(cv)
    ):
        raise ValueError("Sample or carrier IDs differ across inputs; missing is not zero")
    Path(abundance_out).parent.mkdir(parents=True, exist_ok=True)
    with open(abundance_out, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["sample_id", "votu", "tpm", "mapped_reads"])
        for sample in samples:
            for votu in sorted(tv):
                writer.writerow([sample, votu, tv[votu][sample], cv[votu][sample]])
    with open(metadata_out, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["sample_id"])
        writer.writerows([[sample] for sample in samples])


def main():
    p = argparse.ArgumentParser()
    for item in ("tpm", "counts", "sample-table", "abundance-out", "metadata-out"):
        p.add_argument("--" + item, required=True)
    a = p.parse_args()
    convert(a.tpm, a.counts, a.sample_table, a.abundance_out, a.metadata_out)


if __name__ == "__main__":
    main()
