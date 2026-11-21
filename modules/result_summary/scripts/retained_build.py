"""Construct source-priority annotation and descriptive lifestyle/host summaries."""

from __future__ import annotations
import argparse
import csv
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
SCRIPTS = ROOT / "workflow/scripts"
sys.path[:0] = [
    str(Path(__file__).resolve().parent),
    str(ROOT),
    str(SCRIPTS),
    str(SCRIPTS / "tables"),
    str(SCRIPTS / "catalogs"),
    str(SCRIPTS / "summary"),
    str(ROOT / "modules/taxonomy_consensus/scripts"),
]
from common import fasta, table

from lib.abundance_table import (
    ABUNDANCE_FIELDS,
    abundance_rows,
    retained_abundance_rows,
    verify_abundance_table,
)
from lib.catalog_input import verified_catalog
from compatibility_view import LAYOUT
from retained_inputs import decode_retained_inputs
from retained_readers import RetainedRead, derived_fields, read_sources
from retained_views import write_retained_annotation
from publish_summary_reports import publish_handoff, validate_handoff, write_reports
from lib.abundance_bundle import ABUNDANCE_METRICS, check_external_policies

from policies import LEGACY_TAXONOMY, PHABOX_WITHOUT_GENOMAD_CLASS, TAXONOMY_POLICIES
from lib.tables import read_legacy_tsv
from lib.states import (
    COMPLETED,
    DISABLED,
    EMPTY_CANDIDATES,
    FILTERED_ALL,
    NO_HITS,
    public_state,
)

RETAINED_LAYOUT = json.loads(LAYOUT.read_text())
FLAG_SOURCE = "contamination_flags"
HISTORICAL_SOURCES = tuple(
    source for source in RETAINED_LAYOUT["source_states"].values() if source != FLAG_SOURCE
)
# Every state this summary writes is a public word of lib/states.py (decision B5-D4). A source read from
# a producer of this run takes the producer's state, one of USABLE; an imported table (no producer status)
# is `completed` once read and checked here, and sources.tsv says where it came from (`origin`: this_run
# or imported). Before 2026-11-20 an import was the state `provided` and an absent source `not_run`.
USABLE = (COMPLETED, NO_HITS, EMPTY_CANDIDATES, FILTERED_ALL)
THIS_RUN, IMPORTED = "this_run", "imported"
MATRICES = ABUNDANCE_METRICS
# viral_abundance writes each policy's matrices and a status.json naming the policy into one folder.
COVERM_POLICY_PREFIX = "coverm_"
EXPLICIT_POLICY = "explicit"


def read_rows(path):
    return read_legacy_tsv(path)[1]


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


def abundance_set(inputs, out):
    """(origin, policy, paths) of the four matrices of abundance.tsv, which must be one set (audit V48).

    The run's own set is viral_abundance's default policy: four files of one policy folder of this run's
    results/viral_abundance/ (an import cannot lie inside the run, CFG010), whose status.json, written by
    the same job, names the policy. Anything else is an imported set, policy `explicit` (as amg_evidence
    names a matrix it was given). Some matrices from the run and others from elsewhere are refused: one
    row would carry two sets' values (the plan stops such a configuration with CFG022).
    """
    paths = {name: Path(inputs[name]).resolve() for name in MATRICES}
    own = Path(out).resolve().parent / "viral_abundance"
    inside = sorted(name for name, path in paths.items() if own in path.parents)
    if not inside:
        check_external_policies(paths)
        return IMPORTED, EXPLICIT_POLICY, paths
    folders = {paths[name].parent for name in inside}
    if len(inside) != len(MATRICES) or len(folders) != 1:
        raise ValueError(
            "Abundance matrices are not one set: "
            + ", ".join(f"{name} {paths[name]}" for name in MATRICES)
            + "; result_summary joins all four of one set, imported or this run's (CFG022)"
        )
    folder = folders.pop()
    record = json.loads((folder / "status.json").read_text())
    policy = record.get("policy") if isinstance(record, dict) else None
    if not isinstance(policy, str) or not policy:
        raise ValueError(f"{folder / 'status.json'} names no abundance policy")
    return THIS_RUN, policy.removeprefix(COVERM_POLICY_PREFIX), paths


def fields(rows, required):
    result = list(required)
    for row in rows:
        for key in row:
            if key not in result:
                result.append(key)
    return result


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--catalog", required=True)
    p.add_argument("--catalog-manifest")
    p.add_argument(
        "--retained-inputs",
        required=True,
        help="Versioned binding for retained tables and bundles",
    )
    p.add_argument("--abundance-json", type=json.loads)
    p.add_argument("--published-abundance", action="store_true")
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--report-handoff", type=Path)
    mode.add_argument("--annotation-only", action="store_true")
    p.add_argument("--metadata", default="")
    p.add_argument("--out", required=True)
    p.add_argument("--imgvr-identity", type=float, default=95.0)
    p.add_argument("--imgvr-coverage", type=float, default=85.0)
    p.add_argument("--taxonomy-policy", choices=TAXONOMY_POLICIES, default=LEGACY_TAXONOMY)
    p.add_argument("--feature-products", default="{}", help="Declared catalog-bound vOTU features")
    p.add_argument(
        "--merge-products-json",
        type=json.loads,
        help="Publish one primary merge with these declared features",
    )
    a = p.parse_args(argv)
    a.catalog = str(verified_catalog(a.catalog, manifest=a.catalog_manifest))
    try:
        binding = decode_retained_inputs(a.retained_inputs)
    except ValueError as exc:
        p.error(str(exc))
    inputs, named, bundles = binding.sources, binding.named, binding.bundles
    statuses, markers = binding.statuses, binding.abundance_markers
    abundance_status = binding.abundance_status
    for tool in statuses:
        if tool not in (*HISTORICAL_SOURCES, FLAG_SOURCE):
            p.error(f"status for {tool} has no selected source")
    if a.abundance_json and any(name in inputs for name in MATRICES):
        p.error("choose one typed abundance bundle or retained abundance paths")
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    records = fasta(a.catalog)
    lengths = {item[0]: len(item[2]) for item in records}
    expected = set(lengths)
    explicit_features = json.loads(a.feature_products)
    states = {
        tool: (COMPLETED if tool in inputs else DISABLED) for tool in (*HISTORICAL_SOURCES, FLAG_SOURCE)
    }
    origins = {tool: (IMPORTED if tool in inputs else "") for tool in (*HISTORICAL_SOURCES, FLAG_SOURCE)}
    for tool, path in statuses.items():
        word = json.loads(Path(path).read_text()).get("state")
        try:
            state = public_state(word)
        except (TypeError, ValueError):
            state = None
        if state not in USABLE:
            raise ValueError(f"Unusable {tool} state: {word}")
        states[tool], origins[tool] = state, THIS_RUN
        if state == EMPTY_CANDIDATES and expected and tool in named | bundles:
            raise ValueError(f"{tool} reports empty_candidates for a nonempty catalog")
    context = RetainedRead(
        binding,
        a.catalog,
        lengths,
        states,
        origins,
        a.imgvr_identity,
        a.imgvr_coverage,
        a.taxonomy_policy == PHABOX_WITHOUT_GENOMAD_CLASS,
    )
    loaded, views = read_sources(context)
    order = RETAINED_LAYOUT["observation_order"]
    observations = {
        "membership": views.get("membership", {}),
        **{name: loaded.get(name, {}) for name in order},
        "imgvr_metadata": views.get("imgvr_metadata", {}),
        "checkv": views.get("checkv", {}),
        "consensus": {},
        FLAG_SOURCE: views.get(FLAG_SOURCE, {}),
    }
    derivations = derived_fields()
    annotation = []
    for votu in sorted(expected):
        rec = {"votu": votu, "length": lengths[votu]}
        for view in ("membership", *order, "imgvr_metadata", "checkv"):
            rec.update(observations[view].get(votu, {}))
        for view, derive in derivations:
            cells = derive(context, rec)
            if cells:
                rec.update(cells)
                observations.setdefault(view, {})[votu] = cells
        for column, value in RETAINED_LAYOUT["annotation_defaults"].items():
            rec.setdefault(column, value)
        for tool in HISTORICAL_SOURCES:
            rec[f"{tool}_state"] = states[tool]
        rec.update(observations[FLAG_SOURCE].get(votu, {}))
        rec[f"{FLAG_SOURCE}_state"] = states[FLAG_SOURCE]
        annotation.append(rec)
    abundance = []
    if any(k in inputs for k in MATRICES) and not all(k in inputs for k in MATRICES):
        raise ValueError("result_summary requires all four abundance matrices or none (CFG022)")
    has_abundance = bool(a.abundance_json) or all(k in inputs for k in MATRICES)
    abundance_origin, abundance_policy, matrix_paths = "", "", {}
    if a.abundance_json:
        selected = a.abundance_json
        bound, _, long_rows = abundance_rows(
            selected["manifest"],
            expected,
            metadata=a.metadata or None,
            origin=selected["origin"],
            bound_files=selected["files"],
        )
        abundance_origin, abundance_policy, matrix_paths = (
            bound.origin,
            bound.legacy_policy,
            bound.paths,
        )
        abundance = list(long_rows)
    elif has_abundance and "abundance" in bundles:
        bundle, _, long_rows = retained_abundance_rows(
            {
                "files": {metric: inputs[metric] for metric in MATRICES},
                "status": abundance_status,
                "markers": markers,
            },
            expected,
            out,
            a.metadata or None,
        )
        abundance_origin, abundance_policy, matrix_paths = bundle.origin, bundle.policy, bundle.paths
        abundance = list(long_rows)
    elif has_abundance:
        abundance_origin, abundance_policy, matrix_paths = abundance_set(inputs, out)
        matrices = {name: matrix(inputs[name], expected) for name in MATRICES}
        samples = matrices["tpm"][1]
        if any(data[1] != samples for data in matrices.values()):
            raise ValueError("Abundance matrix sample columns differ")
        matrices = {name: data[0] for name, data in matrices.items()}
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
                    count=matrices["counts"][votu][sample],
                    tpm=matrices["tpm"][votu][sample],
                    rpkm=matrices["rpkm"][votu][sample],
                    mean_depth=matrices["mean_depth"][votu][sample],
                )
                abundance.append(row)
    abundance_path = out / "abundance.tsv"
    abundance_fields = fields(abundance, ABUNDANCE_FIELDS)
    if a.published_abundance:
        verify_abundance_table(abundance_path, abundance_fields, abundance)
    if a.report_handoff:
        features = (*explicit_features.values(), *(a.merge_products_json or {}).values())
        validate_handoff(
            a.report_handoff,
            out,
            [
                a.catalog,
                a.catalog_manifest,
                a.metadata,
                *binding.dependencies,
                (a.abundance_json or {}).get("manifest"),
                *matrix_paths.values(),
                *(spec[key] for spec in features for key in ("table", "status")),
            ],
        )
    feature_columns, feature_sources = write_retained_annotation(
        a.catalog,
        out / "annotation.tsv",
        observations,
        states,
        explicit=explicit_features,
        results=out.parent,
        planned=a.merge_products_json,
        binding=binding,
    )
    if not a.published_abundance:
        table(abundance_path, abundance_fields, abundance)
    # A branch is selected when its sources are (abundance and one source); it runs when there are rows.
    lifestyle_selected = has_abundance and states["phabox"] != DISABLED
    host_selected = has_abundance and any(
        states[x] != DISABLED for x in ("iphop", "phabox", "imgvr", "crispropendb")
    )
    lifestyle_ready = lifestyle_selected and bool(annotation) and bool(abundance)
    host_ready = host_selected and bool(annotation) and bool(abundance)
    source_rows = [
        dict(
            source=t,
            state=states[t],
            path=inputs.get(t, inputs.get("iphop_record", "") if t == "iphop" else ""),
            origin=origins[t],
        )
        for t in HISTORICAL_SOURCES
    ]
    source_rows.append(
        dict(
            source="imgvr_metadata",
            state=COMPLETED if "imgvr_metadata" in inputs else DISABLED,
            path=inputs.get("imgvr_metadata", ""),
            origin=IMPORTED if "imgvr_metadata" in inputs else "",
        )
    )
    source_rows.append(
        dict(
            source=FLAG_SOURCE,
            state=states[FLAG_SOURCE],
            path=inputs.get(FLAG_SOURCE, ""),
            origin=origins[FLAG_SOURCE],
        )
    )
    # The abundance set of abundance.tsv, one row per matrix; the four share state and origin (V48).
    source_rows += [
        dict(
            source=name,
            state=COMPLETED if has_abundance else DISABLED,
            path=str(matrix_paths.get(name, "")),
            origin=abundance_origin,
        )
        for name in MATRICES
    ]
    table(
        out / "sources.tsv",
        ["source", "state", "path", "origin"],
        [*source_rows, *feature_sources],
    )

    def branch_state(selected, ready):
        return COMPLETED if ready else EMPTY_CANDIDATES if selected else DISABLED

    if a.annotation_only:
        return

    legacy_status = dict(
        output_schema_version=1,
        state=COMPLETED if expected else EMPTY_CANDIDATES,
        catalog_sequences=len(expected),
        **({"taxonomy_policy": a.taxonomy_policy} if a.taxonomy_policy != LEGACY_TAXONOMY else {}),
        abundance=COMPLETED if has_abundance else DISABLED,
        abundance_origin=abundance_origin,
        abundance_policy=abundance_policy,
        **({"abundance_set_identity": "unverified"} if abundance_origin == IMPORTED else {}),
        **({"feature_columns": feature_columns} if feature_columns else {}),
        lifestyle=branch_state(lifestyle_selected, lifestyle_ready),
        host=branch_state(host_selected, host_ready),
    )
    if a.report_handoff:
        publish_handoff(
            a.report_handoff, out, legacy_status, annotation, lifestyle=lifestyle_ready, host=host_ready
        )
    else:
        write_reports(out, legacy_status, annotation, abundance, lifestyle=lifestyle_ready, host=host_ready)


if __name__ == "__main__":
    main()
