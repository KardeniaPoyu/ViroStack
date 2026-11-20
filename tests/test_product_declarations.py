"""D1 accepts new product contracts without binding them through the legacy runtime."""

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from control.reuse_table import load_table  # noqa: E402
from lib.content_hash import file_sha256  # noqa: E402
from lib.feature_products import (  # noqa: E402
    FEATURE_TYPE,
    INPUT_PRODUCTS,
    declared_products,
    declared_requirements,
    field_specs,
    load_features,
)

DECLARATION_TYPES = {
    "sequence_identity@1",
    "votu_catalog@1",
    "abundance_set@1",
    "votu_features@1",
    "gene_annotations@1",
    "proteins@1",
    "host_links@1",
    "sample_features@1",
    "mag_set@1",
    "mag_features@1",
    "status@1",
}


def test_manifest_accepts_new_product_kinds_without_legacy_routing():
    assert INPUT_PRODUCTS == DECLARATION_TYPES | {"viral_catalog", "sample_assembly"}
    typed = {
        type_.split("@")[0]: {"type": type_, "files": {"data": "tables/data.json"}}
        for type_ in DECLARATION_TYPES - {FEATURE_TYPE}
    }
    typed["abundance_set"]["files"] = {"counts": "raw/counts.tsv", "tpm": "normalised/tpm.tsv"}
    features = {
        "composition": {
            "type": FEATURE_TYPE,
            "table": "composition.tsv",
            "status": "receipt.json",
            "fields": {"gc_fraction": {"type": "number", "unit": "fraction"}},
        },
    }
    module = {"provides": {**typed, **features}}
    assert declared_products(module) == features
    assert declared_products(module, include_unrouted=True) == module["provides"]


def test_optional_and_alternative_requirements_are_declarative():
    requirements = [
        "sample_assembly",
        "votu_catalog@1",
        {"optional": "viral_catalog"},
        {"optional": "votu_features@1"},
        {"one_of": ["gene_annotations@1", "host_links@1"]},
    ]
    module = {"requires": requirements}
    assert declared_requirements(module) == ["sample_assembly"]
    assert declared_requirements(module, include_unrouted=True) == requirements


def test_declaration_only_product_does_not_enable_legacy_reuse(tmp_path):
    config = tmp_path / "config"
    config.mkdir()
    (config / "reuse.yaml").write_text("schema_version: 1\nmodules: {}\n")
    module = tmp_path / "modules" / "study_stats"
    module.mkdir(parents=True)
    (module / "module.yaml").write_text(
        "name: study_stats\nprovides:\n  quality:\n    type: status@1\n    files: {status: status.json}\n"
    )
    assert load_table(tmp_path) == {}


@pytest.mark.parametrize(
    "invalid",
    [
        "abundance_set@1",
        ["status@2"],
        [{"optional": "missing@1"}],
        [{"optional": False}],
        [{"one_of": "votu_catalog@1"}],
        [{"one_of": ["votu_catalog@1"]}],
        [{"one_of": ["votu_catalog@1", "votu_catalog@1"]}],
        [{"one_of": ["votu_catalog@1", "unknown@1"]}],
        ["viral_catalog", "viral_catalog"],
        ["sample_assembly", {"optional": "sample_assembly"}],
        [{"one_of": ["status@1", "mag_features@1"]}, {"one_of": ["mag_features@1", "status@1"]}],
    ],
)
def test_legacy_reader_still_validates_unrouted_requirement_metadata(invalid):
    with pytest.raises(ValueError):
        declared_requirements({"requires": invalid})


@pytest.mark.parametrize(
    "invalid",
    [
        {"type": "status@2", "files": {"state": "status.json"}},
        {"type": "status@1", "files": {}},
        {"type": "status@1", "files": {"Not-A-Role": "status.json"}},
        {"type": "status@1", "files": {"state": "/tmp/status.json"}},
        {"type": "status@1", "files": {"state": "../status.json"}},
        {"type": "status@1", "files": {"state": "status.json", "alias": "./status.json"}},
    ],
)
def test_legacy_reader_still_validates_unrouted_product_metadata(invalid):
    with pytest.raises(ValueError):
        declared_products({"provides": {"sample_quality": invalid}})


@pytest.mark.parametrize(
    "extra",
    [
        {"description": "   "},
        {"description": 7},
        {"description": "two\nlines"},
        {"compatibility_name": ""},
        {"compatibility_name": "legacy\tcolumn"},
        {"compatibility_name": " legacy "},
        {"compatibility_name": "votu"},
        {"unrecognised": "x"},
    ],
)
def test_feature_fields_reject_invalid_display_metadata(extra):
    with pytest.raises(ValueError):
        field_specs({"proportion": {"type": "number", "unit": "fraction", **extra}})


def test_named_metadata_does_not_change_current_join_columns(tmp_path):
    catalog = tmp_path / "catalog.fna"
    catalog.write_text(">v1\nACGT\n")
    table = tmp_path / "features.tsv"
    table.write_text("votu\tcopies\tgc_fraction\nv1\t0\t0.5\n")
    status = tmp_path / "receipt.json"
    status.write_text(
        json.dumps(
            {
                "output_schema_version": 1,
                "catalog_sha256": file_sha256(catalog),
                "table_sha256": file_sha256(table),
                "state": "completed",
            }
        )
    )
    fields = {
        "copies": {"type": "integer", "unit": "records"},
        "gc_fraction": {
            "type": "number",
            "unit": "fraction",
            "description": "GC proportion for the representative",
            "compatibility_name": "historical_gc_fraction",
        },
    }
    specs = {
        "toy.composition": {
            "type": FEATURE_TYPE,
            "table": str(table),
            "status": str(status),
            "fields": fields,
        }
    }
    records, columns, _ = load_features(specs, catalog, {"v1"})
    assert records == {"v1": {"toy__composition__copies": "0", "toy__composition__gc_fraction": "0.5"}}
    assert columns == [
        {"source": "toy.composition", "column": f"toy__composition__{name}", **field}
        for name, field in fields.items()
    ]
