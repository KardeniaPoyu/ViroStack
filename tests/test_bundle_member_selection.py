"""Product selection preserves an existing member path without binding a second product."""

import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.product_bindings import Product, select_bundle_for_member, select_product  # noqa: E402

KIND = "abundance_set@1"
MEMBERS = ("counts", "tpm", "rpkm", "mean_depth")


class ContextFixture:
    repo = ROOT

    def __init__(self, providers):
        self.providers = providers
        self.bound = []
        self.external = []

    def products(self, kind):
        return [item for item in self.providers if item.kind == kind]

    def product(self, kind, *, name=None):
        result = select_product(self.providers, kind, name=name)
        self.bound.append(result.name)
        return result

    def data_path(self, path):
        self.external.append(path)
        return path


def native(root, name, preferred=False):
    files = {role: str(root / f"{role}.tsv") for role in MEMBERS}
    return Product(name, KIND, "this_run", {"manifest": str(root / "set.json"), **files}, preferred=preferred)


def archived(root):
    manifest = root / "saved.json"
    roles = {role: f"{role}.tsv" for role in MEMBERS}
    manifest.write_text(json.dumps({"files": roles}))
    return Product("import.archived", KIND, "imported", {"manifest": str(manifest)})


def test_historical_member_wins_over_native_mirror(tmp_path):
    mirror = native(tmp_path / "mirror", "producer.default", preferred=True)
    chosen = native(tmp_path / "preferred", "producer.original")
    context = ContextFixture([mirror, chosen])
    binding, files = select_bundle_for_member(context, KIND, "tpm", chosen.files["tpm"])
    assert binding is chosen and files == chosen.files
    assert context.bound == [chosen.name] and not context.external


def test_imported_manifest_expands_once_and_explicit_name_is_respected(tmp_path):
    saved = archived(tmp_path)
    chosen = native(tmp_path / "older", "producer.original")
    context = ContextFixture([saved])
    binding, files = select_bundle_for_member(context, KIND, "tpm", chosen.files["tpm"])
    assert binding is saved
    assert files["manifest"] == saved.files["manifest"]
    assert context.external == [files[role] for role in MEMBERS]
    assert context.bound == [saved.name]

    both = ContextFixture([chosen, saved])
    binding, _ = select_bundle_for_member(both, KIND, "tpm", name=chosen.name)
    assert binding is chosen and both.bound == [chosen.name]
    # Neither replaces the other unnamed: the run names its one source (inputs.abundance_set, CFG023).
    with pytest.raises(ValueError, match="More than one abundance set source"):
        select_bundle_for_member(both, KIND, "tpm", chosen.files["tpm"])
    assert both.bound == [chosen.name]


def test_unmatched_previous_member_and_unknown_role_are_rejected(tmp_path):
    mirror = native(tmp_path / "mirror", "producer.default", preferred=True)
    context = ContextFixture([mirror])
    with pytest.raises(ValueError, match="No provider.*at"):
        select_bundle_for_member(context, KIND, "tpm", tmp_path / "absent.tsv")
    with pytest.raises(ValueError, match="does not declare a bundle member"):
        select_bundle_for_member(context, KIND, "unknown")
    assert not context.bound
