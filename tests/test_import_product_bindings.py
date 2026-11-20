"""Typed roles behind the existing catalog and layout import interface."""

from copy import deepcopy
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))

from control import adopt_products  # noqa: E402
from control.import_products import (  # noqa: E402
    KEY_BY_ALIAS,
    MATRIX_FILENAMES,
    RECIPE_BINDINGS,
    by_kind_role,
)


def test_existing_init_flags_are_adapters_for_named_product_roles():
    assert adopt_products.FLAGS == (
        "catalog",
        "abundance_dir",
        "counts",
        "tpm",
        "rpkm",
        "mean_depth",
        "members",
        "clusters",
    )
    assert MATRIX_FILENAMES == {
        "counts": "votu_counts_breadth_filtered.tsv",
        "tpm": "votu_tpm.tsv",
        "rpkm": "votu_rpkm.tsv",
        "mean_depth": "votu_mean_depth.tsv",
    }
    assert KEY_BY_ALIAS["catalog"] == ("votu_catalog@1", "representative_sequences")
    assert by_kind_role({"members": "members.tsv", "tpm": "tpm.tsv"}) == {
        ("votu_catalog@1", "members"): "members.tsv",
        ("abundance_set@1", "tpm"): "tpm.tsv",
    }


def test_recipe_binding_uses_declared_roles_and_preserves_legacy_values(monkeypatch, tmp_path):
    monkeypatch.setitem(
        RECIPE_BINDINGS["targets"],
        "contributed_consumer",
        {"bind": {"parameter": "matrix", "kind": "abundance_set@1", "role": "mean_depth"}},
    )
    recipe = {
        "name": "fixture",
        "inputs": [{"name": "viral_catalog"}],
        "modules": [
            {"name": "viral_abundance", "enabled": True},
            {"name": "amg_evidence", "enabled": True},
            {"name": "viral_diversity", "enabled": True},
            {
                "name": "result_summary",
                "enabled": True,
                "parameters": {"imports": {"dramv": "existing.tsv", "tpm": "overridden.tsv"}},
            },
            {"name": "contributed_consumer", "enabled": True},
            {"name": "other", "enabled": True, "parameters": {"flag": False}},
        ],
    }
    original = deepcopy(recipe)
    imports = {name: tmp_path / filename for name, filename in MATRIX_FILENAMES.items()}
    products = {"catalog": tmp_path / "representatives.fna", "imports": imports, "samples": ["S1"]}
    configured = adopt_products.apply(recipe, products)
    modules = {entry["name"]: entry for entry in configured["modules"]}

    assert recipe == original
    assert configured["input_values"] == {"viral_catalog": str(products["catalog"])}
    assert not modules["viral_abundance"]["enabled"]
    assert modules["viral_abundance"]["comment"] == (
        "Off: the abundance matrices were imported by `init` (see result_summary.imports).\n"
        "To map reads instead: enable this, fill read1/read2 in samples.tsv and remove the\n"
        "`abundance` and `imports` parameters below."
    )
    assert modules["amg_evidence"]["parameters"] == {"abundance": str(imports["tpm"])}
    assert modules["viral_diversity"]["parameters"] == {"abundance": str(imports["tpm"])}
    assert modules["contributed_consumer"]["parameters"] == {"matrix": str(imports["mean_depth"])}
    assert modules["result_summary"]["parameters"] == {
        "imports": {"dramv": "existing.tsv", **{role: str(path) for role, path in imports.items()}}
    }
    assert modules["other"] == original["modules"][-1]
