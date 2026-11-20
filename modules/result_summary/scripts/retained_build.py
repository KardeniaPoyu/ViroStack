"""Construct source-priority annotation and descriptive lifestyle/host summaries."""

from __future__ import annotations
import argparse
import csv
import hashlib
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
SCRIPTS = ROOT / "workflow/scripts"
sys.path[:0] = [
    str(Path(__file__).resolve().parent),
    str(SCRIPTS / "tables"),
    str(SCRIPTS / "catalogs"),
    str(SCRIPTS / "summary"),
    str(ROOT / "modules/taxonomy_consensus/scripts"),
]
from common import fasta, status, table

from abundance_table import abundance_rows
from catalog_input import verified_catalog
from compatibility_view import LAYOUT
from retained_inputs import BUNDLE_SOURCES, NATIVE_TABLE_COLUMNS, bound_adapters, decode_retained_inputs
from retained_views import write_retained_annotation
import source_functions as source
import source_branches as branches
from lib.abundance_bundle import ABUNDANCE_METRICS, check_external_policies
from lib.feature_products import load_features

from policies import LEGACY_TAXONOMY, PHABOX_WITHOUT_GENOMAD_CLASS, TAXONOMY_POLICIES
from lib.tables import read_tsv
from lib.states import COMPLETED, DISABLED, EMPTY_CANDIDATES, FILTERED_ALL, NO_HITS, public_state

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
FLAG_COLUMNS = {
    "likely_bacterial": "likely_bacterial",
    "plasmid_like": "plasmid_like",
    "flags": "contamination_flags",
    "reason": "contamination_flag_reason",
}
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
        return {}, EMPTY_CANDIDATES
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
    return source.read_iphop(file), COMPLETED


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


def input_tables(parser, args):
    """Resolve opted-in file adapters into the same source names used by the existing CLI."""
    inputs = path_options(parser, "{}" if args.sources is None else args.sources, "--sources")
    named = set()
    for spec in args.table:
        name, sep, path = spec.partition("=")
        if not sep or not path.strip():
            parser.error("--table requires NAME=PATH")
        if name not in NATIVE_TABLE_COLUMNS:
            parser.error(f"unknown table adapter {name!r}; choose from {', '.join(NATIVE_TABLE_COLUMNS)}")
        if name in inputs:
            parser.error(f"table source listed twice: {name}")
        inputs[name] = path
        named.add(name)
    if len(args.adapter) != len(set(args.adapter)):
        parser.error("bundle adapter listed twice")
    try:
        bundles = set(bound_adapters(args.adapter, inputs))
    except ValueError as exc:
        parser.error(str(exc))
    return inputs, named, bundles


def path_options(parser, raw, flag):
    try:
        values = json.loads(raw)
    except ValueError as exc:
        parser.error(f"{flag} requires a JSON object: {exc}")
    if not isinstance(values, dict) or any(
        not isinstance(path, str) or not path.strip() for path in values.values()
    ):
        parser.error(f"{flag} requires an object mapping names to nonempty paths")
    return values


def read_adapted_table(tool, path):
    """Validate the native table at the adapter boundary and reuse the established normalization."""
    columns = NATIVE_TABLE_COLUMNS[tool]
    key = columns[0]
    _, rows = read_tsv(path, columns)
    if any(not row[key].strip() for row in rows):
        raise ValueError(f"{path}: blank {key} in {tool} input")
    return getattr(source, f"{tool}_records")(rows)


def main(*, archived=False):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--catalog", required=True)
    p.add_argument("--catalog-manifest")
    p.add_argument(
        "--retained-inputs", required=not archived, help="Versioned binding for retained tables and bundles"
    )
    p.add_argument("--abundance-json", type=json.loads)
    if archived:
        # The frozen fixture launcher is the only entry that registers these switches.
        p.add_argument("--sources", help=argparse.SUPPRESS)
        p.add_argument("--table", action="append", default=[], metavar="NAME=PATH", help=argparse.SUPPRESS)
        p.add_argument(
            "--adapter", action="append", choices=tuple(BUNDLE_SOURCES), default=[], help=argparse.SUPPRESS
        )
        p.add_argument("--abundance-status", help=argparse.SUPPRESS)
        p.add_argument("--abundance-markers", help=argparse.SUPPRESS)
        p.add_argument("--statuses", help=argparse.SUPPRESS)
    p.add_argument("--metadata", default="")
    p.add_argument("--out", required=True)
    p.add_argument("--imgvr-identity", type=float, default=95.0)
    p.add_argument("--imgvr-coverage", type=float, default=85.0)
    p.add_argument("--taxonomy-policy", choices=TAXONOMY_POLICIES, default=LEGACY_TAXONOMY)
    p.add_argument("--feature-products", default="{}", help="Declared catalog-bound vOTU features")
    a = p.parse_args()
    a.catalog = str(verified_catalog(a.catalog, manifest=a.catalog_manifest))
    if a.retained_inputs is None:
        inputs, named, bundles = input_tables(p, a)
        statuses = path_options(p, "{}" if a.statuses is None else a.statuses, "--statuses")
        markers = path_options(
            p, "{}" if a.abundance_markers is None else a.abundance_markers, "--abundance-markers"
        )
        abundance_status = a.abundance_status
    else:
        if archived and (
            a.table
            or a.adapter
            or any(
                value is not None
                for value in (a.sources, a.statuses, a.abundance_status, a.abundance_markers)
            )
        ):
            p.error("--retained-inputs cannot be combined with archived source flags")
        try:
            binding = decode_retained_inputs(a.retained_inputs)
        except ValueError as exc:
            p.error(str(exc))
        inputs, named, bundles = binding.sources, binding.named, binding.bundles
        statuses, markers = binding.statuses, binding.abundance_markers
        abundance_status = binding.abundance_status
    if named or a.retained_inputs is not None or a.adapter:
        for tool in statuses:
            if tool not in (*HISTORICAL_SOURCES, FLAG_SOURCE) or tool not in inputs:
                p.error(f"status for {tool} has no selected source")
    if (abundance_status or markers) and "abundance" not in bundles:
        p.error("abundance provenance options require a selected abundance adapter")
    if abundance_status and markers:
        p.error("choose native or external abundance provenance")
    if a.abundance_json and any(name in inputs for name in MATRICES):
        p.error("choose one typed abundance bundle or retained abundance paths")
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    records = fasta(a.catalog)
    lengths = {item[0]: len(item[2]) for item in records}
    expected = set(lengths)
    explicit_features = json.loads(a.feature_products)
    features, feature_columns, feature_sources = load_features(
        explicit_features,
        a.catalog,
        expected,
        (*HISTORICAL_SOURCES, FLAG_SOURCE, *MATRICES),
        results=out.parent,
    )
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
    loaded = {}
    for tool, reader in (
        ("genomad", source.read_genomad),
        ("phabox", source.read_phabox),
        ("iphop", source.read_iphop),
        ("dramv", source.read_dramv),
    ):
        if tool in named and states[tool] == EMPTY_CANDIDATES:
            header, rows = read_tsv(inputs[tool])
            placeholder = tool == "phabox" and header == ["status"]
            if rows or (not placeholder and not set(NATIVE_TABLE_COLUMNS[tool]) <= set(header)):
                raise ValueError(f"{tool}: empty_candidates disagrees with the named native table")
        if tool in inputs and (
            states[tool] != EMPTY_CANDIDATES or (tool in {"iphop", "dramv"} and tool in bundles)
        ):
            path = Path(inputs[tool])
            if tool in named:
                loaded[tool] = read_adapted_table(tool, path)
            elif tool == "iphop" and tool in bundles:
                from adapters_host import read_iphop_tsv

                loaded[tool] = read_iphop_tsv(path)
                if states[tool] == EMPTY_CANDIDATES and loaded[tool]:
                    raise ValueError("iPHoP reports empty_candidates with genus rows")
            elif tool == "dramv" and tool in bundles:
                from adapters_quant import read_dramv_table

                loaded[tool] = read_dramv_table(path, expected)
            else:
                loaded[tool] = reader(path)
    if "iphop_record" in inputs:
        if "iphop" in bundles:
            from adapters_host import read_iphop_record

            loaded["iphop"], states["iphop"] = read_iphop_record(
                inputs["iphop_record"], a.catalog, native_dir=inputs.get("iphop_native")
            )
        else:
            loaded["iphop"], states["iphop"] = iphop_from_record(inputs["iphop_record"])
        origins["iphop"] = THIS_RUN
    if "crispropendb" in inputs and states["crispropendb"] != EMPTY_CANDIDATES:
        loaded["crispropendb"] = source.read_crispropendb(Path(inputs["crispropendb"]))
    if "eggnog" in inputs and states["eggnog"] != EMPTY_CANDIDATES:
        loaded["eggnog"] = source.read_eggnog(Path(inputs["eggnog"]), {name: name for name in expected})
    imgvr_meta = {}
    if "imgvr" in bundles:
        from adapters_host import read_imgvr_bundle

        loaded["imgvr"], imgvr_meta = read_imgvr_bundle(
            inputs["imgvr"],
            inputs["imgvr_metadata"],
            expected=lengths,
            identity_percent=a.imgvr_identity,
            query_coverage_percent=a.imgvr_coverage,
            state=states["imgvr"],
        )
    elif "imgvr" in inputs and states["imgvr"] != EMPTY_CANDIDATES:
        loaded["imgvr"] = source.best_imgvr_hits(
            Path(inputs["imgvr"]),
            identity_percent=a.imgvr_identity,
            query_coverage_percent=a.imgvr_coverage,
        )
    flags = {}
    if FLAG_SOURCE in inputs and states[FLAG_SOURCE] != EMPTY_CANDIDATES:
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
    if "imgvr_metadata" in inputs and "imgvr" not in bundles:
        imgvr_meta = source.imgvr_metadata(
            Path(inputs["imgvr_metadata"]), {row["imgvr_uvig"] for row in loaded.get("imgvr", {}).values()}
        )
    observation_order = ("genomad", "phabox", "iphop", "dramv", "eggnog", "imgvr", "crispropendb")
    observations = {
        "membership": clusters,
        **{tool: loaded.get(tool, {}) for tool in observation_order},
        "imgvr_metadata": {},
        "checkv": {},
        "consensus": {},
        FLAG_SOURCE: flags,
    }
    annotation = []
    for votu in sorted(expected):
        rec = {"votu": votu, "length": lengths[votu]}
        rec.update(clusters.get(votu, {}))
        for tool in observation_order:
            rec.update(observations[tool].get(votu, {}))
        if votu in loaded.get("imgvr", {}):
            meta = imgvr_meta.get(loaded["imgvr"][votu]["imgvr_uvig"], {})
            cells = {
                "imgvr_lineage": meta.get("Taxonomic classification", ""),
                "imgvr_host": meta.get("Host taxonomy prediction", ""),
                "imgvr_host_method": meta.get("Host prediction method", ""),
            }
            observations["imgvr_metadata"][votu] = cells
            rec.update(cells)
        if votu in checkv:
            cells = {
                key if key.startswith("checkv_") else f"checkv_{key}": value
                for key, value in checkv[votu].items()
                if key != "contig_id"
            }
            cells.pop("checkv_state", None)
            observations["checkv"][votu] = cells
            rec.update(cells)
        if any(states[t] != DISABLED for t in ("genomad", "phabox", "imgvr")):
            provenance, confidence, taxonomy = source.choose_consensus(
                rec,
                a.imgvr_identity,
                a.imgvr_coverage,
                phabox_fallback=a.taxonomy_policy == PHABOX_WITHOUT_GENOMAD_CLASS,
            )
            selected = {
                "consensus_source": provenance,
                "consensus_confidence": confidence,
                **{f"consensus_{rank}": value for rank, value in taxonomy.items()},
            }
            rec.update(selected)
            rank_evidence = source.consensus_rank_evidence(
                rec, provenance, a.imgvr_identity, a.imgvr_coverage
            )
            rec.update(rank_evidence)
            family_evidence = source.consensus_family_evidence(rec, provenance, taxonomy)
            rec.update(family_evidence)
            observations["consensus"][votu] = {**selected, **rank_evidence, **family_evidence}
        else:
            rec["consensus_source"] = ""
            rec["consensus_confidence"] = ""
        for tool in HISTORICAL_SOURCES:
            rec[f"{tool}_state"] = states[tool]
        rec.update(flags.get(votu, {}))
        rec[f"{FLAG_SOURCE}_state"] = states[FLAG_SOURCE]
        rec.update(features.get(votu, {}))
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
        abundance_origin, abundance_policy, matrix_paths = bound.origin, bound.legacy_policy, bound.paths
        abundance = list(long_rows)
    elif has_abundance:
        if "abundance" in bundles:
            from adapters_quant import read_abundance_bundle

            bundle = read_abundance_bundle(
                inputs,
                expected,
                out,
                status_path=abundance_status,
                external_status_paths=markers,
            )
            abundance_origin, abundance_policy, matrix_paths = bundle.origin, bundle.policy, bundle.paths
            matrices, samples = bundle.matrices, bundle.sample_ids
        else:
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
    write_retained_annotation(
        a.catalog,
        out / "annotation.tsv",
        observations,
        states,
        explicit=explicit_features,
        legacy_columns=feature_columns,
        results=out.parent,
    )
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
    # A branch is selected when its sources are (abundance and one source); it runs when there are rows.
    lifestyle_selected = has_abundance and states["phabox"] != DISABLED
    host_selected = has_abundance and any(
        states[x] != DISABLED for x in ("iphop", "phabox", "imgvr", "crispropendb")
    )
    lifestyle_ready = lifestyle_selected and bool(annotation) and bool(abundance)
    host_ready = host_selected and bool(annotation) and bool(abundance)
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
    table(out / "sources.tsv", ["source", "state", "path", "origin"], [*source_rows, *feature_sources])

    def branch_state(selected, ready):
        return COMPLETED if ready else EMPTY_CANDIDATES if selected else DISABLED

    status(
        out / "status.json",
        COMPLETED if expected else EMPTY_CANDIDATES,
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


if __name__ == "__main__":
    main(archived=globals().get("REPLAY_ARCHIVED_ARGUMENTS", False))
