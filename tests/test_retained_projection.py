"""Already decoded observations keep exact compatibility cell text and order."""

import csv
import io
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "modules/result_summary/scripts"
sys.path.insert(0, str(SCRIPTS))
from assemble import write_summary  # noqa: E402
from retained_projection_inputs import project_retained_inputs  # noqa: E402


def test_inert_observations_round_trip_through_common_compatibility_writer(tmp_path):
    catalog = tmp_path / "catalog.fna"
    catalog.write_text(">z\nAA\n>a\nAAAA\n")
    groups = {
        "retained.alpha": {
            "z": {"checkv_provirus": False, "checkv_warnings": 7},
            "a": {
                "checkv_viral_genes": None,
                "checkv_gene_count": 0,
                "checkv_kmer_freq": "NA",
                "checkv_provirus": True,
            },
        },
        "retained.beta": {
            "a": {"eggnog_preferred_names": 'a "quotation"', "eggnog_ko": "000.00"},
            "z": {"eggnog_ko": "1e+3"},
        },
    }
    states = {"retained.alpha": "succeeded", "retained.beta": "no_hits"}
    work = tmp_path / "feature_inputs"
    products = project_retained_inputs(catalog, work, groups, states)
    output = tmp_path / "summary"
    write_summary(catalog, products, {"emitter_order": list(groups)}, output)

    # Old code added previously unseen column labels in sorted-ID row order and
    # wrote the original scalar values with csv.DictWriter. The labels are sparse columns of the
    # mapping file, the only extra columns annotation.tsv takes.
    layout = json.loads((SCRIPTS.parent / "legacy-columns.json").read_text())
    original = [
        {"votu": ident, "length": length, **{key: "disabled" for key in layout["source_states"]}}
        | groups["retained.alpha"].get(ident, {})
        | groups["retained.beta"].get(ident, {})
        for ident, length in [("a", 4), ("z", 2)]
    ]
    header = list(dict.fromkeys([*layout["columns"], *(label for row in original for label in row)]))
    expected = io.StringIO(newline="")
    writer = csv.DictWriter(expected, fieldnames=header, delimiter="\t")
    writer.writeheader()
    writer.writerows(original)
    assert (output / "annotation.tsv").read_bytes() == expected.getvalue().encode()

    alpha = products["retained.alpha"]
    aliases = {key: spec["compatibility_name"] for key, spec in alpha["fields"].items()}
    receipt = json.loads(Path(alpha["status"]).read_text())
    assert receipt["source_state"] == "completed"
    assert [aliases[key] for key in receipt["observed_fields"]["a"]] == list(groups["retained.alpha"]["a"])
    assert [aliases[key] for key in receipt["observed_fields"]["z"]] == list(groups["retained.alpha"]["z"])
    assert json.loads(Path(products["retained.beta"]["status"]).read_text())["source_state"] == "no_hits"


@pytest.mark.parametrize("has_catalog", [False, True])
def test_declared_but_unobserved_fields_keep_the_original_source_state(tmp_path, has_catalog):
    catalog = tmp_path / "catalog.fna"
    catalog.write_text(">r\nAA\n" if has_catalog else "")
    product = "retained.none"
    products = project_retained_inputs(
        catalog,
        tmp_path / "feature_inputs",
        {product: {}},
        {product: "not_run"},
        declared_labels={product: ["Unobserved field"]},
    )
    receipt = json.loads(Path(products[product]["status"]).read_text())
    assert receipt["state"] == ("no_hits" if has_catalog else "empty_candidates")
    assert receipt["source_state"] == "disabled"
    assert receipt["observed_fields"] == {}


@pytest.mark.parametrize(
    "groups,problem",
    [
        ({"../outside": {"r": {"kept": "value"}}}, "qualified"),
        ({"retained.group": {"unknown": {"kept": "value"}}}, "known catalog IDs"),
        (
            {"retained.left": {"r": {"same": 0}}, "retained.right": {"r": {"same": ""}}},
            "ambiguous retained display label",
        ),
        ({"retained.group": {"r": {"votu": "other"}}}, "ambiguous retained display label"),
        ({"retained.group": {"r": {"value": "a\tb"}}}, "feature cell contract"),
        ({"retained.group": {"r": {"blank": ["nested"]}}}, "must be scalar"),
        ({"retained.group": {"r": {" padded ": "value"}}}, "display label"),
        ({"retained.group": {}}, "observed or declared display label"),
    ],
)
def test_invalid_projection_fails_before_writing_any_artifacts(tmp_path, groups, problem):
    catalog = tmp_path / "catalog.fna"
    catalog.write_text(">r\nAA\n")
    output = tmp_path / "feature_inputs"
    states = dict.fromkeys(groups, "completed")
    with pytest.raises(ValueError, match=problem):
        project_retained_inputs(catalog, output, groups, states)
    assert not output.exists()
