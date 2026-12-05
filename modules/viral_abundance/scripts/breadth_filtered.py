"""Breadth-filtered vOTU abundance from samtools idxstats and coverage (policy breadth_filtered).

A sample-vOTU pair keeps its mapped reads only when the samtools coverage percent of the
reference is at least the floor. TPM, RPKM and mean depth are computed on the kept reads and are
zero where breadth fails. The numerical core is a port of the migration-source workflow's template
aggregator; the record set is not: `map_reads.py` writes idxstats and coverage from the primary
alignment of each mapped read only (secondary and supplementary records excluded), and this script
refuses a mapping folder that does not record that (`counted_records: primary`).
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "workflow/scripts" / "catalogs"))
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "workflow/scripts"))
from common import fasta, status
from lib.states import EMPTY_CANDIDATES, read_state

POLICY = "breadth_filtered"
PROTOCOL = "bwa_samtools_breadth_filtered"
# What map_reads.py records in a mapping folder's status.json (its PRIMARY_EXCLUDED_FLAGS).
COUNTED_RECORDS = "primary"
KEYS = ("raw_counts", "filtered_counts", "tpm", "rpkm", "mean_depth", "breadth_percent")
MATRIX_FILES = {
    "filtered_counts": "votu_counts_breadth_filtered.tsv",
    "tpm": "votu_tpm.tsv",
    "rpkm": "votu_rpkm.tsv",
    "mean_depth": "votu_mean_depth.tsv",
    "breadth_percent": "votu_reference_breadth_percent.tsv",
    "raw_counts": "unfiltered/votu_raw_mapped_reads.tsv",
}


def sample_ids(path: str | Path) -> list[str]:
    """Sorted sample IDs from the samples table (column sample_id or sample)."""
    with Path(path).open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    ids = [row.get("sample_id") or row.get("sample") or "" for row in rows]
    ids = [value for value in ids if value.strip()]
    if len(ids) != len(set(ids)):
        raise ValueError("samples table contains duplicate sample IDs")
    return sorted(ids)


def read_idxstats(path: Path) -> dict[str, tuple[int, int]]:
    """Reference ID -> (length, mapped reads) from samtools idxstats; the '*' row is skipped."""
    out: dict[str, tuple[int, int]] = {}
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 4 and fields[0] != "*":
                out[fields[0]] = (int(fields[1]), int(fields[2]))
    return out


def read_coverage(path: Path) -> dict[str, dict[str, float]]:
    """Reference ID -> mean depth and breadth percent from samtools coverage."""
    out: dict[str, dict[str, float]] = {}
    header: list[str] | None = None
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                header = [field.lstrip("#") for field in fields]
                continue
            if not header or len(fields) != len(header):
                continue
            row = dict(zip(header, fields))
            if "rname" not in row:
                continue
            out[row["rname"]] = {
                "mean_depth": float(row.get("meandepth", 0) or 0),
                "breadth_percent": float(row.get("coverage", "0") or 0),
            }
    return out


def calculate_abundance(
    lengths: dict[str, int],
    mapped: dict[str, int],
    coverage: dict[str, dict[str, float]],
    breadth_floor: float,
) -> dict[str, dict[str, float]]:
    """Counts, TPM, RPKM, mean depth and breadth of one sample (same formulas as the source)."""
    raw_counts = {feature: float(mapped.get(feature, 0)) for feature in lengths}
    breadth = {feature: float(coverage.get(feature, {}).get("breadth_percent", 0.0)) for feature in lengths}
    keep = {feature: breadth[feature] >= breadth_floor for feature in lengths}
    filtered = {feature: (raw_counts[feature] if keep[feature] else 0.0) for feature in lengths}
    total = sum(filtered.values())
    rates = {
        feature: filtered[feature] / (length / 1000.0) for feature, length in lengths.items() if length > 0
    }
    rate_sum = sum(rates.values())
    tpm = {feature: (rates.get(feature, 0.0) / rate_sum * 1e6 if rate_sum else 0.0) for feature in lengths}
    rpkm = {
        feature: (filtered[feature] * 1e9 / (total * length) if total and length else 0.0)
        for feature, length in lengths.items()
    }
    mean_depth = {
        feature: (float(coverage.get(feature, {}).get("mean_depth", 0.0)) if keep[feature] else 0.0)
        for feature in lengths
    }
    return {
        "raw_counts": raw_counts,
        "filtered_counts": filtered,
        "tpm": tpm,
        "rpkm": rpkm,
        "mean_depth": mean_depth,
        "breadth_percent": breadth,
        "retained": {feature: float(value) for feature, value in keep.items()},
    }


def write_matrix(path: Path, features: list[str], samples: list[str], values: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["vOTU"] + samples)
        for feature in features:
            writer.writerow([feature] + [f"{values[sample].get(feature, 0.0):.6f}" for sample in samples])


def check_counted_records(folder: Path, sample: str) -> None:
    """The summaries must count primary alignments only; older mapping folders counted every record."""
    record = json.loads((folder / "status.json").read_text(encoding="utf-8"))
    if record.get("counted_records") != COUNTED_RECORDS:
        raise ValueError(
            f"mapping of {sample} does not record counted_records: {COUNTED_RECORDS} (written before "
            "secondary and supplementary records were excluded); map the reads again with this release"
        )


def check_sample(catalog: dict[str, int], sample: str, stats: dict, coverage: dict) -> None:
    """The mapping must describe exactly the catalog; a missing reference is never read as zero."""
    observed = {feature: length for feature, (length, _) in stats.items()}
    if observed != catalog:
        raise ValueError(f"idxstats references or lengths differ from the catalog: {sample}")
    if set(coverage) != set(catalog):
        raise ValueError(f"samtools coverage references differ from the catalog: {sample}")


def sample_summary(sample: str, result: dict, floor: float) -> list:
    return [
        sample,
        int(sum(result["raw_counts"].values())),
        int(sum(result["filtered_counts"].values())),
        sum(value > 0 for value in result["raw_counts"].values()),
        int(sum(result["retained"].values())),
        f"{floor:.6f}",
    ]


def write_summary(path: Path, summaries: list[list]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "sample_id",
                "raw_mapped_reads_to_catalog",
                "retained_mapped_reads",
                "raw_detected_votu",
                "retained_votu",
                "min_reference_coverage_percent",
            ]
        )
        writer.writerows(summaries)


def aggregate(samples_file: str, catalog_file: str, mapping_dir: Path, output: Path, floor: float) -> str:
    """Write all matrices and the status record; return the public state."""
    ids = sample_ids(samples_file)
    if not ids:
        raise ValueError("samples table has no sample IDs")
    if not 0 <= floor <= 100:
        raise ValueError("min_reference_coverage_percent must be a percent between 0 and 100")
    catalog = {identifier: len(sequence) for identifier, _, sequence in fasta(catalog_file)}
    matrices: dict[str, dict] = {key: {sample: {} for sample in ids} for key in KEYS}
    summaries = []
    for sample in ids:
        folder = mapping_dir / sample
        if not catalog:
            if read_state(folder / "status.json") != EMPTY_CANDIDATES:
                raise ValueError(f"empty catalog but mapping state is not no_candidates: {sample}")
            continue
        check_counted_records(folder, sample)
        stats = read_idxstats(folder / "idxstats.tsv")
        coverage = read_coverage(folder / "coverage.tsv")
        check_sample(catalog, sample, stats, coverage)
        mapped = {feature: count for feature, (_, count) in stats.items()}
        result = calculate_abundance(catalog, mapped, coverage, floor)
        for key in KEYS:
            matrices[key][sample] = result[key]
        summaries.append(sample_summary(sample, result, floor))
    features = sorted(catalog)
    for key in KEYS:
        write_matrix(output / MATRIX_FILES[key], features, ids, matrices[key])
    write_summary(output / "sample_mapping_summary.tsv", summaries)
    state = "completed" if catalog else "empty_candidates"
    status(
        output / "status.json",
        state,
        samples=ids,
        reference_sequences=len(catalog),
        protocol=PROTOCOL,
        policy=POLICY,
        min_reference_coverage_percent=floor,
        counted_records=COUNTED_RECORDS,
        breadth_filtered=True,
        interpretation="DNA abundance metrics; not expression",
    )
    return state


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--catalog", required=True)
    parser.add_argument("--mapping-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--min-reference-coverage-percent", type=float, required=True)
    args = parser.parse_args()
    aggregate(args.samples, args.catalog, args.mapping_dir, args.output, args.min_reference_coverage_percent)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
