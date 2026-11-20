"""Join already reported host rows to abundance and retain source-separated totals."""

import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from lib.contracts import read_json, read_product, read_table, schema_registry, validate_product  # noqa: E402
from lib.tables import read_tsv  # noqa: E402
from summary.source_branches import (  # noqa: E402
    check_votu_alignment,
    fmt,
    is_host_prediction,
    read_abundance_index,
    write_tsv,
)

HOST_FIELDS = ["source", "host", "votu", "score", "method", "max_tpm"]
HOST_SUMMARY_FIELDS = ["source", "host", "votu_count", "positive_sample_count", "max_tpm", "evidence"]


def compatibility_rows(row):
    """Adapt the exact report columns the previous annotation writer selected."""
    candidates = []
    iphop_lineage = (row.get("iphop_host_lineage") or "").strip()
    if is_host_prediction(iphop_lineage):
        candidates.append(
            (
                "iphop",
                iphop_lineage,
                (row.get("iphop_confidence_score") or "").strip(),
                (row.get("iphop_methods") or "").strip(),
            )
        )
    phabox_host = (row.get("phabox_host") or "").strip()
    if is_host_prediction(phabox_host):
        candidates.append(
            (
                "phabox2",
                phabox_host,
                (row.get("phabox_host_score") or "").strip(),
                (row.get("phabox_host_method") or "").strip(),
            )
        )
    imgvr_host = (row.get("imgvr_host") or "").strip()
    if is_host_prediction(imgvr_host):
        candidates.append(("imgvr", imgvr_host, "", (row.get("imgvr_host_method") or "").strip()))

    crispr_host = (row.get("crispropendb_host") or "").strip()
    if crispr_host:
        level = (row.get("crispropendb_native_level") or "").strip()
        rank = (row.get("crispropendb_host_rank") or "").strip()
        candidates.append(
            ("crispropendb", crispr_host, "", f"CrisprOpenDB;native_level={level};host_rank={rank}")
        )
    return candidates


def write_coupling(rows, tpm_by_sample_votu, sample_ids, outdir):
    """Write the two established tables from already labelled link observations."""
    edge_rows = []
    agg = defaultdict(lambda: {"votus": set(), "samples": set(), "max_tpm": 0.0})
    for votu, candidates in rows:
        votu_max_tpm = max((sample.get(votu, 0.0) for sample in tpm_by_sample_votu.values()), default=0.0)
        for source, host, score, method in candidates:
            edge_rows.append(
                {
                    "source": source,
                    "host": host,
                    "votu": votu,
                    "score": score,
                    "method": method,
                    "max_tpm": fmt(votu_max_tpm),
                }
            )
            key = (source, host)
            agg[key]["votus"].add(votu)
            agg[key]["max_tpm"] = max(agg[key]["max_tpm"], votu_max_tpm)
            agg[key]["samples"].update(
                sid for sid in sample_ids if tpm_by_sample_votu[sid].get(votu, 0.0) > 0
            )

    write_tsv(outdir / "host_coupling.tsv", edge_rows, HOST_FIELDS)
    agg_rows = [
        {
            "source": source,
            "host": host,
            "votu_count": len(info["votus"]),
            "positive_sample_count": len(info["samples"]),
            "max_tpm": fmt(info["max_tpm"]),
            "evidence": "predicted_host; not confirmed infection",
        }
        for (source, host), info in sorted(agg.items())
    ]
    write_tsv(outdir / "host_coupling_aggregates.tsv", agg_rows, HOST_SUMMARY_FIELDS)


def summarize_host(annotation, abundance, outdir):
    """Preserve the existing summary API, row order and compatibility bytes."""
    annotation_by_votu = {}
    for row in annotation:
        votu = (row.get("votu") or "").strip()
        if not votu:
            raise ValueError("annotation row without votu")
        if votu in annotation_by_votu:
            raise ValueError(f"duplicate votu in annotation: {votu}")
        annotation_by_votu[votu] = row
    tpm_by_sample_votu, sample_ids = read_abundance_index(abundance)
    check_votu_alignment(annotation_by_votu, tpm_by_sample_votu)
    rows = ((votu, compatibility_rows(row)) for votu, row in annotation_by_votu.items())
    write_coupling(rows, tpm_by_sample_votu, sample_ids, Path(outdir))


def load_tpm(files, schema):
    """Read the selected typed abundance context without modifying any stored matrices."""
    members = schema["members"]
    if "manifest" in files:
        manifest = Path(files["manifest"])
        tables, used = read_product(manifest, schema)
        if len(files) > 1:
            declared = {key: Path(path).resolve() for key, path in files.items() if key != "manifest"}
            if declared != dict(zip(members, used[1:])):
                raise ValueError("Bound abundance files do not match the bundle manifest")
        return tables["tpm"], read_json(manifest)["metadata"]["sample_ids"]

    if not isinstance(files, dict) or files.keys() != members.keys():
        raise ValueError("Abundance input must be a manifest or bind every member of one set")
    targets = {key: Path(value).resolve() for key, value in files.items()}
    if len(set(targets.values())) != len(targets):
        raise ValueError("Abundance roles must bind distinct files")
    with targets["tpm"].open(newline="", encoding="utf-8") as handle:
        axis = next(csv.reader(handle, delimiter="\t"), [])[1:]
    tpm = read_table(targets["tpm"], members["tpm"], axis=axis)
    expected = [row["vOTU"] for row in tpm]
    for role, member in members.items():
        if role != "tpm":
            rows = read_table(targets[role], member, axis=axis)
            if [row["vOTU"] for row in rows] != expected:
                raise ValueError(f"Abundance member {role} has a different representative axis")
    return tpm, axis


def summarize_products(link_paths, files, outdir):
    """Keep existing link rows from each source. No host selection or ranking is performed."""
    schemas = schema_registry(ROOT / "schemas")
    tpm, sample_ids = load_tpm(files, schemas["abundance_set@1"])
    rows = {row["vOTU"]: [] for row in tpm}
    by_sample = {sample: {row["vOTU"]: row[sample] for row in tpm} for sample in sample_ids}
    references = {"votu_catalog@1": {"representatives": [{"votu": votu} for votu in rows]}}
    for path in link_paths:
        validate_product(path, schemas["host_links@1"], references=references)
        # Validation reads the scores as numbers. Keep the original text in the report table.
        _, reported = read_tsv(path)
        for row in reported:
            rows[row["votu"]].append((row["source"], row["host_id"], row["score"], row["method"]))
    write_coupling(rows.items(), by_sample, sample_ids, Path(outdir))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--annotation", type=Path)
    mode.add_argument("--abundance-set", type=json.loads)
    parser.add_argument("--abundance", type=Path)
    parser.add_argument("--links", type=Path, nargs="+")
    parser.add_argument("--outdir", required=True, type=Path)
    args = parser.parse_args()
    if args.annotation is not None:
        if args.abundance is None or args.links is not None:
            parser.error("Compatibility mode requires a saved long abundance table and no --links")
        summarize_host(read_tsv(args.annotation)[1], read_tsv(args.abundance)[1], args.outdir)
    else:
        if args.abundance is not None or not args.links or not isinstance(args.abundance_set, dict):
            parser.error("Typed mode requires abundance file bindings and one or more --links tables")
        summarize_products(args.links, args.abundance_set, args.outdir)


if __name__ == "__main__":
    main()
