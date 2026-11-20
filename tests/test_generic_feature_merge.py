"""The generic merger joins saved feature tables by ID without interpreting cells."""

import json
from pathlib import Path
import runpy
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
MODULE = ROOT / "modules/result_summary/scripts/merge_features.py"
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from lib.content_hash import file_sha256  # noqa: E402
from lib.tables import read_tsv  # noqa: E402


def merge(*args, **kwargs):
    return runpy.run_path(str(MODULE))["merge_features"](*args, **kwargs)


def save(root, catalog, text, fields, state="completed", **extra):
    root.mkdir(parents=True)
    table = root / "input.tsv"
    table.write_text(text)
    status = root / "input.json"
    status.write_text(
        json.dumps(
            {
                "output_schema_version": 1,
                "state": state,
                "catalog_sha256": file_sha256(catalog),
                "table_sha256": file_sha256(table),
                **extra,
            }
        )
    )
    return {"type": "votu_features@1", "table": str(table), "status": str(status), "fields": fields}


def test_named_cells_and_sparse_provenance_are_exact(tmp_path):
    catalog = tmp_path / "representatives.fna"
    catalog.write_text(">z\nACGT\n>a\nTGCA\n>m\nACGT\n")
    results = tmp_path / "run/results"
    native = save(
        results / "fixture_tool/products",
        catalog,
        "votu\tcount\tlabel\na\t0\t\n",
        {
            "label": {"type": "string", "unit": "label", "description": "Reported fixture label"},
            "count": {"type": "integer", "unit": "records"},
        },
        state="succeeded",
        source_state="no_hits",
        observed_fields={"a": ["label", "count"]},
    )
    archived = save(
        tmp_path / "saved",
        catalog,
        "votu\tcount\nz\tNA\n",
        {"count": {"type": "integer", "unit": "records"}},
    )
    products = {"import.archived": archived, "fixture_tool.sample": native}
    outdir = tmp_path / "report"
    provenance = merge(catalog, dict(reversed(list(products.items()))), outdir, results=results)
    header, values = read_tsv(outdir / "features.tsv")
    assert header == [
        "votu",
        "fixture_tool.sample.count",
        "fixture_tool.sample.label",
        "import.archived.count",
    ]
    assert [tuple(row[key] for key in header) for row in values] == [
        ("a", "0", "", ""),
        ("m", "", "", ""),
        ("z", "", "", "NA"),
    ]
    metadata_fields, rows = read_tsv(outdir / "features.columns.tsv")
    assert metadata_fields == ["column", "type", "unit", "source_module", "description"]
    assert rows[1] == {
        "column": "fixture_tool.sample.label",
        "type": "string",
        "unit": "label",
        "source_module": "fixture_tool",
        "description": "Reported fixture label",
    }
    _, summary = read_tsv(outdir / "sources.tsv")
    assert [(row["source"], row["state"], row["origin"]) for row in summary] == [
        ("fixture_tool.sample", "completed", "this_run"),
        ("import.archived", "completed", "imported"),
    ]
    assert provenance[0]["observed_fields"] == {"a": ["label", "count"]}
    assert "observed_fields" not in provenance[1]
    assert provenance[0]["source_state"] == "no_hits"
    assert provenance[0]["status_sha256"] == file_sha256(native["status"])
    assert provenance[0]["table_sha256"] == file_sha256(native["table"])
    status = json.loads((outdir / "status.json").read_text())
    assert status["feature_sources"] == provenance
    assert status["table_sha256"] == file_sha256(outdir / "features.tsv")
    assert status["columns_sha256"] == file_sha256(outdir / "features.columns.tsv")
    assert status["sources_sha256"] == file_sha256(outdir / "sources.tsv")
    other = tmp_path / "again"
    merge(catalog, products, other, results=results)
    assert {file.name: file.read_bytes() for file in outdir.iterdir()} == {
        file.name: file.read_bytes() for file in other.iterdir()
    }


@pytest.mark.parametrize("empty", [True, False])
def test_empty_axis_or_no_registered_products(tmp_path, empty):
    catalog = tmp_path / "catalog.fna"
    catalog.write_text("" if empty else ">fixture\nACGT\n")
    products = {}
    if empty:
        products["import.empty"] = save(
            tmp_path / "empty",
            catalog,
            "votu\tlabel\n",
            {"label": {"type": "string", "unit": "label"}},
            state="empty_candidates",
        )
    outdir = tmp_path / "report"
    merge(catalog, products, outdir)
    header, values = read_tsv(outdir / "features.tsv")
    receipt = json.loads((outdir / "status.json").read_text())
    if empty:
        assert header == ["votu", "import.empty.label"] and values == []
        assert receipt["state"] == "empty_candidates"
    else:
        assert header == ["votu"] and values == [{"votu": "fixture"}]
        assert receipt["state"] == "completed"


@pytest.mark.parametrize("drift", ["receipt", "axis", "presence"])
def test_invalid_binding_keeps_previous_outputs(tmp_path, drift):
    catalog = tmp_path / "catalog.fna"
    catalog.write_text(">fixture\nACGT\n>unobserved\nACGT\n")
    product = save(
        tmp_path / "saved",
        catalog,
        "votu\tmeasure\nfixture\t1\n",
        {"measure": {"type": "integer", "unit": "count"}},
    )
    outdir = tmp_path / "previous"
    merge(catalog, {"archive.original": product}, outdir)
    previous = {path.name: path.read_bytes() for path in outdir.iterdir()}
    if drift == "receipt":
        Path(product["table"]).write_text("votu\tmeasure\nfixture\t2\n")
        message = "does not match its status SHA-256"
    elif drift == "axis":
        catalog.write_text(">fixture\nACGT\n>fixture\nACGT\n")
        message = "duplicate representative identifier"
    else:
        path = Path(product["status"])
        receipt = json.loads(path.read_text())
        receipt["observed_fields"] = {"unobserved": ["measure"]}
        path.write_text(json.dumps(receipt))
        message = "invalid observed fields"
    with pytest.raises(ValueError, match=message):
        merge(catalog, {"archive.original": product}, outdir)
    assert {path.name: path.read_bytes() for path in outdir.iterdir()} == previous


def test_output_path_collision_is_refused(tmp_path):
    catalog = tmp_path / "features.tsv"
    catalog.write_text(">fixture\nACGT\n")
    with pytest.raises(ValueError, match="cannot overwrite its inputs"):
        merge(catalog, {}, tmp_path)
    assert catalog.read_text() == ">fixture\nACGT\n"


def test_inline_duplicate_product_name_is_refused(tmp_path):
    catalog = tmp_path / "catalog.fna"
    catalog.write_text("")
    outdir = tmp_path / "unpublished"
    process = subprocess.run(
        [
            sys.executable,
            "-B",
            str(MODULE),
            "--catalog",
            str(catalog),
            "--products",
            '{"archive.input": {}, "archive.input": {}}',
            "--outdir",
            str(outdir),
        ],
        capture_output=True,
        text=True,
        timeout=30,
    )
    assert process.returncode != 0
    assert not outdir.exists()
