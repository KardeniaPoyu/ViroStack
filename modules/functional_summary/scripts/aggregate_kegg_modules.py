#!/usr/bin/env python3
"""Unique viral-carrier KO category abundance; never module completeness/activity.

Both annotation sources contribute KO evidence. A vOTU contributes its abundance
once per target and sample, regardless of the number of KOs or annotators.
Targets overlap: a vOTU in several targets is in each of their rows, so the rows of
a category matrix are not summed into a total. kegg_layer_totals.tsv gives the
total per layer and sample with each carrier vOTU once (audit V10). The detail
table repeats the vOTU's value on every KO/target row (columns
votu_tpm_repeated, votu_mapped_reads_repeated) and is never summed. Gene
identities are not reconstructed from this vOTU-level annotation table; one KO
places its carrier in a module, which says nothing about module completeness.

Legal empty inputs finish with a header-only table and say why in the manifest's
`state` (lib/states.py; audit V34): empty_candidates for a catalog without representatives,
unavailable when no KO source ran (--no-ko-source: DRAM-v and eggNOG both disabled, which
is not a zero-hit result), no_hits when the sources ran and found no KO, filtered_all when
every KO carrier was excluded; completed otherwise. Without representatives or a KO source
kegg_layer_totals.tsv is header-only too; after a search it lists zero carriers per sample.

--likely-bacterial-carriers exclude: a vOTU whose likely_bacterial flag (the
master table's contamination_flags column) is true contributes no KO. Every vOTU
with a KO is listed in kegg_carrier_selection.tsv as included, excluded or
unknown (flag unresolved or not run; such carriers are kept). keep (the default)
reports the same sets and changes nothing.
"""

import argparse
import csv
import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path
import re
import sys

# The vOTU table's KO cells are read like result_summary reads DRAM-v's (audit V45).
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "workflow/scripts"))
from lib.cells import ko_ids  # noqa: E402
from lib.states import COMPLETED, EMPTY_CANDIDATES, FILTERED_ALL, NO_HITS, UNAVAILABLE  # noqa: E402


CARRIER_FIELDS = ["votu", "likely_bacterial", "carrier_set", "ko_count"]
LAYER_TOTAL_FIELDS = [
    "layer",
    "sample",
    "carrier_votu_count",
    "multi_target_carrier_count",
    "unique_carrier_tpm",
    "unique_carrier_mapped_reads",
]
CARRIER_SETS = ("included", "excluded", "unknown")
FLAG_VALUES = {"true", "false", "unresolved"}


def carrier_set(likely, policy):
    """included / excluded (likely_bacterial true and the study excludes such carriers) / unknown."""
    if likely == "true":
        return "excluded" if policy == "exclude" else "included"
    return "included" if likely == "false" else "unknown"


def target_id(value, layer):
    value = value.split(":", 1)[-1]
    if layer == "pathway" and re.fullmatch(r"(?:map|ko)\d{5}", value):
        value = "map" + value[-5:]
    return value


def read_mapping(path, layer):
    mapping = defaultdict(set)
    with Path(path).open(newline="") as stream:
        for row in csv.reader(stream, delimiter="\t"):
            if len(row) != 2 or not re.fullmatch(r"(?:ko:)?K\d{5}", row[0]):
                raise ValueError("Invalid KEGG mapping: " + str(path))
            mapping[row[0].removeprefix("ko:")].add(target_id(row[1], layer))
    if not mapping:
        raise ValueError("Empty KEGG mapping: " + str(path))
    return mapping


def load_names(path, layer):
    with Path(path).open(newline="") as stream:
        result = {
            target_id(row[0], layer): row[1] for row in csv.reader(stream, delimiter="\t") if len(row) >= 2
        }
    if not result:
        raise ValueError("Empty KEGG name list: " + str(path))
    return result


def numeric(value, field):
    if value is None or str(value).strip().lower() in {
        "",
        "na",
        "n/a",
        "nan",
        "none",
        "null",
        ".",
        "unknown",
        "unresolved",
        "not_evaluated",
        "not_available",
    }:
        return None
    try:
        n = float(value)
    except (ValueError, TypeError) as exc:
        raise ValueError("Missing/invalid " + field) from exc
    if not math.isfinite(n):
        return None
    if n < 0:
        raise ValueError("Negative " + field)
    return n


def mapped_reads(row):
    """Normalize CoverM count / canonical mapped_reads, rejecting conflicting aliases."""
    values = {field: numeric(row[field], field) for field in ("mapped_reads", "count") if field in row}
    if not values:
        raise ValueError("Abundance requires mapped_reads or count")
    observed = [value for value in values.values() if value is not None]
    if len(set(observed)) > 1:
        raise ValueError("Conflicting count and mapped_reads")
    return observed[0] if observed else None


def aggregate(master, abundance, kofam, outdir, metadata, carriers="keep", ko_source=True):
    kofam, outdir = Path(kofam), Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    mappings = {
        layer: read_mapping(kofam / ("ko_to_" + layer + ".tsv"), layer)
        for layer in ("pathway", "module", "brite")
    }
    names = {layer: load_names(kofam / (layer + "_list.tsv"), layer) for layer in mappings}
    annotations = {}
    selection = []
    flag_values = set()
    with Path(master).open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            vid = row.get("votu", "")
            if not vid or vid in annotations:
                raise ValueError("Duplicate/blank annotation vOTU")
            ko_sources = defaultdict(set)
            for field, source in [("dramv_ko_ids", "DRAM-v"), ("eggnog_ko", "eggNOG")]:
                for ko in ko_ids(row.get(field)):
                    ko_sources[ko].add(source)
            likely = (row.get("likely_bacterial") or "").strip()
            flag_values.add(likely)
            if ko_sources:
                chosen = carrier_set(likely, carriers)
                selection.append(
                    dict(
                        votu=vid,
                        likely_bacterial=likely if likely in FLAG_VALUES else "not_run",
                        carrier_set=chosen,
                        ko_count=len(ko_sources),
                    )
                )
                if chosen == "excluded":
                    ko_sources = defaultdict(set)
            annotations[vid] = ko_sources
    if not annotations:
        state = EMPTY_CANDIDATES
    elif not ko_source:
        if selection:
            raise ValueError("KO values in the master table, but no KO source ran")
        state = UNAVAILABLE
    elif not selection:
        state = NO_HITS
    elif all(row["carrier_set"] == "excluded" for row in selection):
        state = FILTERED_ALL
    else:
        state = COMPLETED
    if annotations and carriers == "exclude" and not flag_values & FLAG_VALUES:
        raise ValueError("likely_bacterial_carriers exclude needs likely_bacterial flags in the master table")
    with (outdir / "kegg_carrier_selection.tsv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=CARRIER_FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(selection)
    with Path(metadata).open(newline="") as stream:
        meta = list(csv.DictReader(stream, delimiter="\t"))
    expected_samples = {r.get("sample_id", "") for r in meta}
    if not expected_samples or "" in expected_samples or len(expected_samples) != len(meta):
        raise ValueError("Require nonempty unique metadata samples")
    sums = {layer: defaultdict(float) for layer in mappings}
    seen, samples, detail_count = set(), set(), 0
    missing = {layer: set() for layer in mappings}
    catalog_tpm = defaultdict(list)
    overlapping = {layer: set() for layer in mappings}
    # Per layer and sample: each carrier vOTU with at least one target once, with its values (V10).
    layer_carriers = {layer: defaultdict(dict) for layer in mappings}
    detail = outdir / "kegg_ko_pathway_module_brite_detail.tsv"
    fields = [
        "sample",
        "votu",
        "ko",
        "source",
        "layer",
        "target",
        "target_name",
        "votu_tpm_repeated",
        "votu_mapped_reads_repeated",
    ]
    with Path(abundance).open(newline="") as incoming, detail.open("w", newline="") as outgoing:
        writer = csv.DictWriter(outgoing, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        reader = csv.DictReader(incoming, delimiter="\t")
        read_columns = [field for field in ("mapped_reads", "count") if field in (reader.fieldnames or [])]
        if not read_columns:
            raise ValueError("Abundance requires mapped_reads or count")
        for row in reader:
            sample, vid = row.get("sample_id", row.get("sample", "")), row.get("votu", "")
            if sample not in expected_samples or vid not in annotations or (sample, vid) in seen:
                raise ValueError("Unknown/duplicate abundance sample-vOTU")
            seen.add((sample, vid))
            samples.add(sample)
            values = {"tpm": numeric(row.get("tpm"), "tpm"), "mapped_reads": mapped_reads(row)}
            if row.get("status") and row["status"] not in {"observed", "observed_zero", "computed"}:
                values = {"tpm": None, "mapped_reads": None}
            catalog_tpm[sample].append(values["tpm"])
            for layer, mapping in mappings.items():
                targets = set()
                for ko, sources in annotations[vid].items():
                    for target in sorted(mapping.get(ko, [])):
                        targets.add(target)
                        writer.writerow(
                            dict(
                                sample=sample,
                                votu=vid,
                                ko=ko,
                                source=";".join(sorted(sources)),
                                layer=layer,
                                target=target,
                                target_name=names[layer].get(target, ""),
                                **{
                                    f"votu_{metric}_repeated": value if value is not None else "NA"
                                    for metric, value in values.items()
                                },
                            )
                        )
                        detail_count += 1
                if len(targets) > 1:
                    overlapping[layer].add(vid)
                if targets:
                    layer_carriers[layer][sample][vid] = (values, len(targets))
                for target in targets:
                    for metric, value in values.items():
                        key = (target, sample, metric)
                        if value is None:
                            missing[layer].add(key)
                        else:
                            sums[layer][key] += value
    if not annotations:
        samples = set(expected_samples)  # no representative, so no row; the columns are the samples
    if samples != expected_samples or len(seen) != len(expected_samples) * len(annotations):
        raise ValueError("Abundance must cover every catalog vOTU for every sample; missing is not zero")
    excluded_tpm = {}
    for sample, values in catalog_tpm.items():
        if any(value is None for value in values):
            excluded_tpm[sample] = "missing_or_nonfinite_abundance"
        elif not math.isfinite(sum(values)):
            excluded_tpm[sample] = "nonfinite_abundance_total"
        elif sum(values) == 0:
            excluded_tpm[sample] = "zero_abundance_total"
    for layer in mappings:
        targets = sorted({key[0] for key in set(sums[layer]) | missing[layer]})
        for metric in ("tpm", "mapped_reads"):
            with (outdir / ("kegg_" + layer + "_" + metric + ".tsv")).open("w", newline="") as stream:
                writer = csv.writer(stream, delimiter="\t")
                writer.writerow([layer, "name", *sorted(samples)])
                for target in targets:
                    writer.writerow(
                        [
                            target,
                            names[layer].get(target, ""),
                            *[
                                "NA"
                                if (target, sample, metric) in missing[layer]
                                or (metric == "tpm" and sample in excluded_tpm)
                                or not math.isfinite(sums[layer][target, sample, metric])
                                else sums[layer][target, sample, metric]
                                for sample in sorted(samples)
                            ],
                        ]
                    )
    # One total per layer and sample in which a carrier vOTU counts once, however many KOs it carries
    # and however many targets of the layer it is in (summing a matrix's rows counts it per target).
    with (outdir / "kegg_layer_totals.tsv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=LAYER_TOTAL_FIELDS, delimiter="\t")
        writer.writeheader()
        # Without representatives or a KO source no carrier count is known: header only (audit V34).
        for layer in mappings if state not in (EMPTY_CANDIDATES, UNAVAILABLE) else ():
            for sample in sorted(samples):
                present = layer_carriers[layer][sample]
                row = dict(
                    layer=layer,
                    sample=sample,
                    carrier_votu_count=len(present),
                    multi_target_carrier_count=sum(count > 1 for _, count in present.values()),
                )
                for metric in ("tpm", "mapped_reads"):
                    observed = [present[vid][0][metric] for vid in sorted(present)]
                    unknown = any(value is None for value in observed) or (
                        metric == "tpm" and sample in excluded_tpm
                    )
                    total = None if unknown else sum(observed, 0.0)
                    row["unique_carrier_" + metric] = (
                        total if total is not None and math.isfinite(total) else "NA"
                    )
                writer.writerow(row)
    paths = [
        Path(master),
        Path(abundance),
        Path(metadata),
        *[kofam / ("ko_to_" + x + ".tsv") for x in mappings],
        *[kofam / (x + "_list.tsv") for x in mappings],
    ]
    report = dict(
        state=state,
        status=(
            "not_computed"
            if state == UNAVAILABLE
            else "computed_with_exclusions"
            if excluded_tpm or any(missing.values())
            else "computed"
        ),
        samples=len(samples),
        votu_count=len(annotations),
        detail_rows=detail_count,
        method="unique_vOTU_carrier_per_target_per_sample; KO sources united; map/ko pathway aliases collapsed",
        interpretation="DNA carrier abundance; not gene abundance, expression, metabolic activity or module completeness",
        read_metric="mapped_reads normalized from "
        + ";".join(read_columns)
        + "; primary mapping/breadth-screened vOTU DNA read counts",
        read_input_columns=read_columns,
        excluded_tpm_samples=excluded_tpm,
        missing_policy="NA for unknown carrier values; whole-sample TPM excluded for missing or zero catalog total; observed read zeros retained",
        category_totals_additive=False,
        detail_rows_additive=False,
        category_overlap="A carrier contributes once to each target it has a KO for; summing a matrix's rows "
        "counts it once per target, so a row sum is not a total",
        layer_totals="kegg_layer_totals.tsv: per layer and sample, every carrier vOTU with a target in the "
        "layer counted once (unique_carrier_tpm, unique_carrier_mapped_reads)",
        detail_scope="One row per sample, vOTU, KO and target; votu_tpm_repeated and votu_mapped_reads_repeated "
        "repeat the vOTU's value on each of its rows and are never summed; use the category matrices or "
        "kegg_layer_totals.tsv",
        mapping_snapshot_path=str(kofam.resolve()),
        annotation_scope="vOTU KO union across DRAM-v/eggNOG; not gene counts or inferred gene identity",
        multi_target_carriers={layer: len(votus) for layer, votus in overlapping.items()},
        likely_bacterial_carriers=carriers,
        carriers={name: sum(row["carrier_set"] == name for row in selection) for name in CARRIER_SETS},
        input_sha256={str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},
    )
    report["output_sha256"] = {
        path.name: hashlib.sha256(path.read_bytes()).hexdigest() for path in sorted(outdir.glob("kegg_*.tsv"))
    }
    (outdir / "kegg_aggregation_manifest.json").write_text(json.dumps(report, indent=2) + "\n")
    return report


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--master", required=True)
    p.add_argument("--abundance", required=True)
    p.add_argument("--metadata", required=True)
    p.add_argument("--kofam-dir", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--likely-bacterial-carriers", choices=("keep", "exclude"), default="keep")
    p.add_argument(
        "--no-ko-source",
        action="store_true",
        help="no KO source ran (the master's DRAM-v and eggNOG states are disabled): state unavailable",
    )
    a = p.parse_args()
    r = aggregate(
        a.master,
        a.abundance,
        a.kofam_dir,
        a.outdir,
        a.metadata,
        a.likely_bacterial_carriers,
        ko_source=not a.no_ko_source,
    )
    print("DONE", a.outdir, r["detail_rows"])


if __name__ == "__main__":
    main()
