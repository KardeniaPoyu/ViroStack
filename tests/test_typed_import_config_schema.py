"""The published project schema accepts explicit bindings the controller supports."""

from pathlib import Path
import sys

import jsonschema
import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))

from control.product_bindings import explicit_products  # noqa: E402

SCHEMA = yaml.safe_load((ROOT / "workflow/schemas/config.schema.yaml").read_text())
VALIDATOR = jsonschema.Draft202012Validator(SCHEMA)


def project(inputs):
    return {
        "schema_version": 1,
        "project": {"id": "fixture", "root": "."},
        "assay": "metagenome",
        "run": {"directory": "runs/a"},
        "inputs": inputs,
    }


def feature():
    return {
        "type": "votu_features@1",
        "table": "rows.tsv",
        "status": "rows.json",
        "fields": {
            "score": {
                "type": "integer",
                "unit": "records",
                "description": "Number of retained fixture observations",
                "compatibility_name": "count",
            }
        },
    }


def test_explicit_product_bindings_pass_the_schema_and_runtime_parser(tmp_path):
    imports = {
        "archive": feature(),
        "saved_matrix": {"type": "abundance_set@1", "files": {"manifest": "matrix.json"}},
    }
    VALIDATOR.validate(project({"products": imports, "viral_catalog": "catalog.fna"}))

    _, bound = explicit_products(imports, lambda value: str(tmp_path / value))
    assert [product.name for product in bound] == ["import.archive", "import.saved_matrix"]


@pytest.mark.parametrize(
    "invalid",
    [
        {"bad__name": feature()},
        {"missing": {"type": "votu_features@1", "table": "rows.tsv", "status": "rows.json"}},
        {"mixed": {**feature(), "files": {"table": "other.tsv"}}},
        {"state_column": {**feature(), "fields": {"status_state": {"type": "string", "unit": "state"}}}},
        {"wrong_type": {"type": "votu_features@1", "files": {"manifest": "rows.json"}}},
        {"empty": {"type": "abundance_set@1", "files": {}}},
    ],
)
def test_static_and_runtime_parsers_reject_malformed_imports(tmp_path, invalid):
    with pytest.raises(jsonschema.ValidationError):
        VALIDATOR.validate(project({"products": invalid}))
    with pytest.raises(ValueError):
        explicit_products(invalid, lambda value: str(tmp_path / value))
