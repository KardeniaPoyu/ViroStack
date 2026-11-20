"""Reconcile retained classification features with the existing priority policies."""

import csv
import json
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[3]
MODULE = ROOT / "modules/taxonomy_consensus"
SCRIPT = MODULE / "scripts/project.py"
LEGACY = ROOT / "modules/result_summary/scripts/retained_build.py"
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.product_bindings import Product  # noqa: E402
from lib.content_hash import file_sha256  # noqa: E402
from lib.publish_products import publish_features  # noqa: E402
from modules.taxonomy_consensus.hooks import taxonomy_feature_inputs  # noqa: E402
from tables import source_functions  # noqa: E402


class Products:
    def __init__(self, items):
        self.items = items

    def products(self, kind):
        return tuple(item for item in self.items if item.kind == kind)

    def product(self, kind, *, name):
        return next(item for item in self.products(kind) if item.name == name)


def product(tmp_path, name, records, aliases, *, origin="this_run", catalog=None):
    catalog = catalog if catalog is not None else tmp_path / "catalog.fna"
    fields = {
        column: {"type": "string", "unit": "label", "compatibility_name": alias}
        for column, alias in aliases.items()
    }
    table = tmp_path / f"{name}.tsv"
    status = tmp_path / f"{name}.status.json"
    state = "completed" if records else "empty_candidates" if not catalog.read_bytes() else "no_hits"
    publish_features(catalog, table, status, fields, records, state)
    return Product(
        name,
        "votu_features@1",
        origin,
        {"table": str(table), "status": str(status)},
        fields,
    )


def checked(command):
    result = subprocess.run(command, check=False, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr


def read_table(path):
    with path.open(newline="") as handle:
        return {row["votu"]: row for row in csv.DictReader(handle, delimiter="\t")}


def project(tmp_path, catalog, products, policy="legacy", *, extra=()):
    features, bindings = taxonomy_feature_inputs(Products(products))
    manifest = MODULE / "module.yaml"
    table = tmp_path / f"taxonomy-{policy}.tsv"
    status = tmp_path / f"taxonomy-{policy}.status.json"
    checked(
        [
            sys.executable,
            str(SCRIPT),
            "--catalog",
            str(catalog),
            "--features",
            json.dumps(features),
            "--bindings",
            json.dumps(bindings),
            "--policy",
            policy,
            "--identity",
            "95",
            "--coverage",
            "85",
            "--manifest",
            str(manifest),
            "--table",
            str(table),
            "--status",
            str(status),
            *extra,
        ]
    )
    receipt = json.loads(status.read_text())
    assert receipt["catalog_sha256"] == file_sha256(catalog)
    assert receipt["table_sha256"] == file_sha256(table)
    return read_table(table), receipt


@pytest.mark.parametrize("policy", ["legacy", "phabox_without_genomad_class"])
def test_feature_projection_matches_the_saved_legacy_taxonomy_values(tmp_path, policy):
    catalog = tmp_path / "catalog.fna"
    catalog.write_text(">v1\nACGT\n>v2\nAAAA\n")
    a, b = tmp_path / "a.tsv", tmp_path / "b.tsv"
    a.write_text(
        "seq_name\tlineage\nv1\tViruses;ToyRealm;ToyKingdom;ToyPhylum;ToyClass;;\n"
        "v2\tViruses;ToyRealm;ToyKingdom;ToyPhylum;;;\n"
    )
    b.write_text(
        "Accession\tLineage\nv1\tclass:ToyClass;family:FamilyOne;genus:GenusOne\n"
        "v2\tclass:ToyClass;family:FamilyTwo\n"
    )
    inputs = {
        "genomad": source_functions.read_genomad(a),
        "phabox": source_functions.read_phabox(b),
    }
    products = [
        product(
            tmp_path,
            f"computed.{source}",
            records,
            {key: key for key in next(iter(records.values()))},
        )
        for source, records in inputs.items()
    ]
    projected, receipt = project(tmp_path, catalog, products, policy)
    assert receipt["state"] == "completed"
    legacy = tmp_path / "legacy"
    checked(
        [
            sys.executable,
            str(LEGACY),
            "--catalog",
            str(catalog),
            "--retained-inputs",
            json.dumps(
                {
                    "schema_version": 1,
                    "tables": {
                        "genomad": {"path": str(a), "reader": "saved"},
                        "phabox": {"path": str(b), "reader": "saved"},
                    },
                    "bundles": {},
                    "statuses": {},
                }
            ),
            "--out",
            str(legacy),
            "--taxonomy-policy",
            policy,
        ]
    )
    prior = read_table(legacy / "annotation.tsv")
    fields = yaml.safe_load((MODULE / "module.yaml").read_text())["provides"]["taxonomy"]["fields"]
    assert projected == {
        votu: {
            "votu": votu,
            **{field: row[spec["compatibility_name"]] for field, spec in fields.items()},
        }
        for votu, row in prior.items()
    }


def test_imported_taxonomy_replaces_the_source_without_mixing_fields(tmp_path):
    catalog = tmp_path / "catalog.fna"
    catalog.write_text(">v1\nACGT\n")
    native = product(
        tmp_path,
        "computed.genomad",
        {"v1": {"class": "Native", "family": "NativeFamily"}},
        {"class": "genomad_class", "family": "genomad_family"},
    )
    imported = product(
        tmp_path,
        "import.genomad",
        {"v1": {"class": "Imported"}},
        {"class": "genomad_class"},
        origin="imported",
    )
    projected, _ = project(tmp_path, catalog, [native, imported])
    assert projected["v1"]["class"] == "Imported"
    assert projected["v1"]["family"] == "Unclassified"


def test_reference_metadata_only_fills_the_already_selected_target(tmp_path):
    catalog = tmp_path / "catalog.fna"
    catalog.write_text(">v1\nACGT\n")
    hit = product(
        tmp_path,
        "computed.reference",
        {"v1": {"target": "ToyTarget", "identity": "97", "coverage": "0.90"}},
        {"target": "imgvr_uvig", "identity": "imgvr_pident", "coverage": "imgvr_qcov"},
    )
    metadata = tmp_path / "meta.tsv"
    metadata.write_text("UVIG\tTaxonomic classification\nOther\tf__Wrong\nToyTarget\tf__ToyFamily\n")
    rows, receipt = project(tmp_path, catalog, [hit], extra=("--imgvr-metadata", str(metadata)))
    assert rows["v1"]["source"] == "IMGVR_strict" and rows["v1"]["family"] == "ToyFamily"
    assert receipt["state"] == "completed"
