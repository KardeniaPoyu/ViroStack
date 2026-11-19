"""Construct source-priority annotation and descriptive lifestyle/host summaries."""

from __future__ import annotations
import argparse, csv, hashlib, json, math, sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tables"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "catalogs"))
from common import fasta, status, table
import source_functions as source
import source_branches as branches

TOOLS = ("genomad", "phabox", "imgvr", "iphop", "dramv", "eggnog", "checkv", "crispropendb")
# Producer status words accepted next to the summary's own state vocabulary.
STATE_ALIASES = {"completed": "succeeded", "empty_candidates": "no_candidates"}
ANNOTATION_FIELDS = [
    "votu",
    "length",
    "cluster_member_count",
    "cluster_source_sample_count",
    "cluster_source_samples",
    "genomad_lineage",
    "genomad_agreement",
    "genomad_taxid",
    "phabox_lineage",
    "phabox_genus_cluster",
    "phabox_lifestyle",
    "phabox_lifestyle_score",
    "phabox_host",
    "phabox_host_score",
    "phabox_host_method",
    "phabox_host_ncbi_lineage",
    "phabox_host_gtdb_lineage",
    "iphop_host_lineage",
    "iphop_confidence_score",
    "iphop_methods",
    "iphop_aai_closest_ref",
    "iphop_candidate_count",
    "iphop_candidates",
    "iphop_shared_lineage",
    "imgvr_uvig",
    "imgvr_subject",
    "imgvr_pident",
    "imgvr_qcov",
    "imgvr_scov",
    "imgvr_evalue",
    "imgvr_bitscore",
    "imgvr_lineage",
    "imgvr_host",
    "imgvr_host_method",
    "checkv_quality",
    "checkv_completeness",
    "checkv_contamination",
    "consensus_source",
    "consensus_confidence",
]
ANNOTATION_FIELDS += [
    f"{tool}_{rank}" for tool in ("genomad", "phabox", "consensus") for rank in source.RANKS
]
ANNOTATION_FIELDS += [f"{tool}_state" for tool in TOOLS]
ANNOTATION_FIELDS += [
    "crispropendb_host",
    "crispropendb_native_level",
    "crispropendb_host_rank",
    "crispropendb_status",
]
# Audit V13: whether the designated best IMG/VR target and any target meet the thresholds, and how
# deep the chosen taxonomy reaches against the other sources (before the flag columns, which stay last).
ANNOTATION_FIELDS += [
    "imgvr_best_target_qualifies",
    "imgvr_any_target_qualifies",
    "imgvr_qualifying_target_count",
    "imgvr_qualifying_uvig",
    "consensus_rank",
    "consensus_finer_rank_sources",
]
# Decisions B4-D15 and B4-D10: which rule measured IMG/VR identity (btop columns or query bases), and
# which tool the consensus family came from, with the class check of a PhaBOX family under geNomad.
ANNOTATION_FIELDS += ["imgvr_identity_method", "consensus_family_source", "phabox_family_check"]
# Audit V42: the merged span of all HSPs with the designated IMG/VR target, kept apart from imgvr_qcov
# and imgvr_scov (with btop those come from the counted columns); no threshold reads these two.
ANNOTATION_FIELDS += ["imgvr_qcov_hsp_union", "imgvr_scov_hsp_union"]
# vOTU flags from the contamination_flags module; appended after every earlier column.
FLAG_SOURCE = "contamination_flags"
FLAG_COLUMNS = {
    "likely_bacterial": "likely_bacterial",
    "plasmid_like": "plasmid_like",
    "flags": "contamination_flags",
    "reason": "contamination_flag_reason",
}
ANNOTATION_FIELDS += list(FLAG_COLUMNS.values()) + [f"{FLAG_SOURCE}_state"]
LIFESTYLE_FIELDS = [
    "sample_id",
    "lifestyle",
    "tpm_sum",
    "votu_count",
    "denominator_votu_count",
    "unresolved_denominator",
    "evidence",
]
LIFESTYLE_SUMMARY_FIELDS = [
    "lifestyle",
    "votu_count",
    "sum_tpm_across_samples",
    "positive_sample_links",
    "evidence",
]
HOST_FIELDS = ["source", "host", "votu", "score", "method", "max_tpm"]
HOST_SUMMARY_FIELDS = ["source", "host", "votu_count", "positive_sample_count", "max_tpm", "evidence"]


def read_rows(path):
    with Path(path).open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or len(reader.fieldnames) != len(set(reader.fieldnames)):
            raise ValueError(f"Invalid or duplicate header: {path}")
        rows = list(reader)
        if any(None in row or any(v is None for v in row.values()) for row in rows):
            raise ValueError(f"Malformed table: {path}")
        return rows


def iphop_from_record(path):
    record = json.loads(Path(path).read_text())
    state = record.get("status")
    if state == "no_viral_sequences":
        return {}, "no_candidates"
    if state != "completed":
        raise ValueError("iPHoP prediction record is not completed")
    matches = [
        row for row in record.get("files", []) if Path(row["path"]).name == "Host_prediction_to_genus_m90.tsv"
    ]
    if len(matches) != 1:
        raise ValueError("iPHoP genus prediction must have exactly one recorded file")
    item = matches[0]
    file = Path(item["path"]).resolve()
    root = Path(path).resolve().parent
    if not file.is_relative_to(root) or not file.is_file():
        raise ValueError("Missing or unsafe iPHoP output")
    digest = hashlib.sha256(file.read_bytes()).hexdigest()
    if digest != item.get("sha256"):
        raise ValueError("iPHoP genus prediction checksum changed")
    return source.read_iphop(file), "succeeded"


def matrix(path, expected):
    with Path(path).open(newline="") as handle:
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
    if set(values) != expected:
        raise ValueError(f"Abundance matrix/catalog ID mismatch: {path}")
    return values, samples


def read_flags(path, expected):
    """Flags are carried over unchanged; they never remove or reorder a vOTU."""
    flags = {}
    for row in read_rows(path):
        votu = row.get("votu", "")
        if not votu or votu in flags or any(key not in row for key in FLAG_COLUMNS):
            raise ValueError(f"Duplicate vOTU or missing flag column: {path}")
        flags[votu] = {column: row[key] for key, column in FLAG_COLUMNS.items()}
    if set(flags) != expected:
        raise ValueError("contamination_flags and catalog IDs differ")
    return flags


def fields(rows, required):
    result = list(required)
    for row in rows:
        for key in row:
            if key not in result:
                result.append(key)
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--catalog", required=True)
    p.add_argument("--sources", default="{}")
    p.add_argument("--statuses", default="{}")
    p.add_argument("--metadata", default="")
    p.add_argument("--out", required=True)
    p.add_argument("--imgvr-identity", type=float, default=95.0)
    p.add_argument("--imgvr-coverage", type=float, default=85.0)
    a = p.parse_args()
    inputs = json.loads(a.sources)
    statuses = json.loads(a.statuses)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    records = fasta(a.catalog)
    lengths = {item[0]: len(item[2]) for item in records}
    expected = set(lengths)
    states = {tool: ("provided" if tool in inputs else "not_run") for tool in (*TOOLS, FLAG_SOURCE)}
    for tool, path in statuses.items():
        record = json.loads(Path(path).read_text())
        state = record.get("state")
        state = STATE_ALIASES.get(state, state)
        if state not in ("succeeded", "no_hits", "no_candidates", "all_filtered"):
            raise ValueError(f"Unusable {tool} state: {state}")
        states[tool] = state
    loaded = {}
    for tool, reader in (
        ("genomad", source.read_genomad),
        ("phabox", source.read_phabox),
        ("iphop", source.read_iphop),
        ("dramv", source.read_dramv),
    ):
        if tool in inputs and states[tool] != "no_candidates":
            loaded[tool] = reader(Path(inputs[tool]))
    if "iphop_record" in inputs:
        loaded["iphop"], states["iphop"] = iphop_from_record(inputs["iphop_record"])
    if "crispropendb" in inputs and states["crispropendb"] != "no_candidates":
        loaded["crispropendb"] = source.read_crispropendb(Path(inputs["crispropendb"]))
    if "eggnog" in inputs and states["eggnog"] != "no_candidates":
        loaded["eggnog"] = source.read_eggnog(Path(inputs["eggnog"]), {name: name for name in expected})
    if "imgvr" in inputs and states["imgvr"] != "no_candidates":
        loaded["imgvr"] = source.best_imgvr_hits(
            Path(inputs["imgvr"]),
            identity_percent=a.imgvr_identity,
            query_coverage_percent=a.imgvr_coverage,
        )
    flags = {}
    if FLAG_SOURCE in inputs and states[FLAG_SOURCE] != "no_candidates":
        flags = read_flags(inputs[FLAG_SOURCE], expected)
    checkv = {}
    if "checkv" in inputs:
        for row in read_rows(inputs["checkv"]):
            name = row.get("contig_id", "")
            if not name or name in checkv:
                raise ValueError("Duplicate or missing CheckV contig_id")
            checkv[name] = row
        if set(checkv) != expected:
            raise ValueError("CheckV and catalog IDs differ")
    for name, rows in loaded.items():
        extra = set(rows) - expected
        if extra:
            raise ValueError(f"{name} references unknown catalog IDs: {sorted(extra)[:10]}")
    clusters = {}
    if "members" in inputs:
        manifest = source.read_manifest(Path(inputs["members"]))
        clusters = source.read_clusters(Path(inputs["clusters"]), manifest)
        if set(clusters) != expected:
            raise ValueError("Cluster representatives and catalog IDs differ")
    imgvr_meta = {}
    if "imgvr_metadata" in inputs:
        imgvr_meta = source.imgvr_metadata(
            Path(inputs["imgvr_metadata"]), {row["imgvr_uvig"] for row in loaded.get("imgvr", {}).values()}
        )
    annotation = []
    for votu in sorted(expected):
        rec = {"votu": votu, "length": lengths[votu]}
        rec.update(clusters.get(votu, {}))
        for tool in ("genomad", "phabox", "iphop", "dramv", "eggnog", "imgvr", "crispropendb"):
            rec.update(loaded.get(tool, {}).get(votu, {}))
        if votu in loaded.get("imgvr", {}):
            meta = imgvr_meta.get(loaded["imgvr"][votu]["imgvr_uvig"], {})
            rec["imgvr_lineage"] = meta.get("Taxonomic classification", "")
            rec["imgvr_host"] = meta.get("Host taxonomy prediction", "")
            rec["imgvr_host_method"] = meta.get("Host prediction method", "")
        if votu in checkv:
            for key, value in checkv[votu].items():
                if key != "contig_id":
                    rec["checkv_" + key if not key.startswith("checkv_") else key] = value
        if any(states[t] != "not_run" for t in ("genomad", "phabox", "imgvr")):
            provenance, confidence, taxonomy = source.choose_consensus(
                rec, a.imgvr_identity, a.imgvr_coverage
            )
            rec["consensus_source"] = provenance
            rec["consensus_confidence"] = confidence
            rec.update({f"consensus_{rank}": value for rank, value in taxonomy.items()})
            rec.update(source.consensus_rank_evidence(rec, provenance, a.imgvr_identity, a.imgvr_coverage))
            rec.update(source.consensus_family_evidence(rec, provenance, taxonomy))
        else:
            rec["consensus_source"] = ""
            rec["consensus_confidence"] = ""
        for tool in TOOLS:
            rec[f"{tool}_state"] = states[tool]
        rec.update(flags.get(votu, {}))
        rec[f"{FLAG_SOURCE}_state"] = states[FLAG_SOURCE]
        annotation.append(rec)
    abundance = []
    has_abundance = all(k in inputs for k in ("counts", "tpm", "rpkm", "mean_depth"))
    if has_abundance:
        matrices = {name: matrix(inputs[name], expected) for name in ("counts", "tpm", "rpkm", "mean_depth")}
        samples = matrices["tpm"][1]
        if any(data[1] != samples for data in matrices.values()):
            raise ValueError("Abundance matrix sample columns differ")
        metadata = {}
        if a.metadata:
            for row in read_rows(a.metadata):
                sample = row.get("sample") or row.get("sample_id")
                if not sample or sample in metadata:
                    raise ValueError("Missing or duplicate sample metadata ID")
                metadata[sample] = row
            if not set(samples) <= set(metadata):
                raise ValueError("Abundance sample missing from metadata")
        for votu in sorted(expected):
            for sample in samples:
                row = dict(metadata.get(sample, {}))
                row.update(
                    sample_id=sample,
                    sample=sample,
                    votu=votu,
                    count=matrices["counts"][0][votu][sample],
                    tpm=matrices["tpm"][0][votu][sample],
                    rpkm=matrices["rpkm"][0][votu][sample],
                    mean_depth=matrices["mean_depth"][0][votu][sample],
                )
                abundance.append(row)
    table(out / "annotation.tsv", fields(annotation, ANNOTATION_FIELDS), annotation)
    table(
        out / "abundance.tsv",
        fields(abundance, ["sample_id", "sample", "votu", "count", "tpm", "rpkm", "mean_depth"]),
        abundance,
    )
    tables = [
        ("lifestyle_by_sample.tsv", LIFESTYLE_FIELDS),
        ("lifestyle_summary.tsv", LIFESTYLE_SUMMARY_FIELDS),
        ("host_coupling.tsv", HOST_FIELDS),
        ("host_coupling_aggregates.tsv", HOST_SUMMARY_FIELDS),
    ]
    lifestyle_ready = has_abundance and bool(annotation) and bool(abundance) and states["phabox"] != "not_run"
    host_ready = (
        has_abundance
        and bool(annotation)
        and bool(abundance)
        and any(states[x] != "not_run" for x in ("iphop", "phabox", "imgvr", "crispropendb"))
    )
    if lifestyle_ready:
        branches.summarize_lifestyle(annotation, abundance, out)
    if host_ready:
        branches.summarize_host(annotation, abundance, out)
    for name, columns in tables:
        if (name.startswith("lifestyle") and not lifestyle_ready) or (
            name.startswith("host") and not host_ready
        ):
            table(out / name, columns, [])
    source_rows = [
        dict(
            source=t,
            state=states[t],
            path=inputs.get(t, inputs.get("iphop_record", "") if t == "iphop" else ""),
        )
        for t in TOOLS
    ]
    source_rows.append(
        dict(
            source="imgvr_metadata",
            state="provided" if "imgvr_metadata" in inputs else "not_run",
            path=inputs.get("imgvr_metadata", ""),
        )
    )
    source_rows.append(dict(source=FLAG_SOURCE, state=states[FLAG_SOURCE], path=inputs.get(FLAG_SOURCE, "")))
    table(out / "sources.tsv", ["source", "state", "path"], source_rows)
    status(
        out / "status.json",
        "succeeded" if expected else "no_candidates",
        catalog_sequences=len(expected),
        abundance="provided" if has_abundance else "not_run",
        lifestyle="succeeded" if lifestyle_ready else "not_run",
        host="succeeded" if host_ready else "not_run",
    )


if __name__ == "__main__":
    main()
