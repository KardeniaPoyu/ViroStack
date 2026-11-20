"""Project existing annotation results onto the catalog axis without calling tools."""

import argparse
import json
import sys
from pathlib import Path

import yaml

import native_tables as native

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "workflow/scripts"))
from lib.fasta import read_fasta  # noqa: E402
from lib.publish_products import publish_features  # noqa: E402
from lib.states import COMPLETED, EMPTY_CANDIDATES, FILTERED_ALL, NO_HITS, public_state  # noqa: E402

READERS = {
    "genomad": native.read_genomad,
    "phabox": native.read_phabox,
    "dramv": native.read_dramv,
}
USABLE = {COMPLETED, EMPTY_CANDIDATES, FILTERED_ALL, NO_HITS}


def read_records(tool, path, ids, identity, coverage):
    if tool == "eggnog":
        return native.read_eggnog(path, {name: name for name in ids})
    if tool == "imgvr":
        if identity is None or coverage is None:
            raise ValueError("Existing IMG/VR settings must supply both identity and coverage")
        return native.best_imgvr_hits(path, identity_percent=identity, query_coverage_percent=coverage)
    return READERS[tool](path)


def projection_state(ids, records, source_state):
    if not ids:
        return EMPTY_CANDIDATES
    if records:
        return COMPLETED
    return FILTERED_ALL if source_state == FILTERED_ALL else NO_HITS


def publish_annotation(args):
    declaration = yaml.safe_load(args.manifest.read_text(encoding="utf-8"))["provides"][args.tool]
    fields = declaration["fields"]
    ids = [name for name, _ in read_fasta(args.catalog)]
    source_state = (
        public_state(json.loads(args.source_status.read_text(encoding="utf-8"))["state"])
        if args.source_status is not None
        else COMPLETED
    )
    if source_state not in USABLE:
        raise ValueError(f"Unusable annotation result state: {source_state}")
    raw = (
        read_records(args.tool, args.native, ids, args.identity, args.coverage)
        if source_state != EMPTY_CANDIDATES
        else {}
    )
    field_by_source = {spec["compatibility_name"]: name for name, spec in fields.items()}
    records = {
        votu: {field_by_source[key]: value for key, value in record.items() if key in field_by_source}
        for votu, record in raw.items()
    }
    state = projection_state(ids, records, source_state)
    publish_features(args.catalog, args.table, args.status, fields, records, state, source_state=source_state)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tool", choices=[*READERS, "eggnog", "imgvr"], required=True)
    for name in ("catalog", "native", "manifest", "table", "status"):
        parser.add_argument(f"--{name}", required=True, type=Path)
    parser.add_argument("--source-status", type=Path)
    parser.add_argument("--identity", type=float)
    parser.add_argument("--coverage", type=float)
    publish_annotation(parser.parse_args(argv))


if __name__ == "__main__":
    main()
