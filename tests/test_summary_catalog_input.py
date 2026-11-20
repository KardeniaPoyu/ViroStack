"""Typed catalog selection and sequence receipts on inert one-record fixtures."""

import gzip
import hashlib
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "modules/result_summary/scripts"))
from catalog_input import CATALOG_KIND, bind_catalog, verified_catalog  # noqa: E402
from control.product_bindings import BindingError, Product, select_product  # noqa: E402


class CatalogContext:
    """Exercise the same provider precedence and path registration as the DAG."""

    repo = ROOT

    def __init__(self, *products, legacy="saved/catalog.fna"):
        self.candidates = products
        self.legacy = legacy
        self.bound = []
        self.external = []

    def products(self, kind):
        return tuple(product for product in self.candidates if product.kind == kind)

    def product(self, kind, *, name):
        selected = select_product(self.candidates, kind, name=name)
        self.bound.append(selected.name)
        return selected

    def catalog(self):
        return self.legacy

    def data_path(self, path):
        self.external.append(path)
        return path


def catalog_bundle(root, *, gzip_file=False):
    root.mkdir()
    sequence = root / ("representatives.fna.gz" if gzip_file else "representatives.fna")
    data = b">saved_record\nACGT\n"
    sequence.write_bytes(gzip.compress(data, mtime=0) if gzip_file else data)
    manifest = root / "catalog.product.json"
    roles = {
        "sequence_file": sequence.name,
        "representatives": "representatives.tsv",
        "members": "members.tsv",
        "clusters": "clusters.tsv",
    }
    document = {
        "metadata": {"catalog_sha256": hashlib.sha256(sequence.read_bytes()).hexdigest()},
        "files": roles,
    }
    manifest.write_text(json.dumps(document), encoding="utf-8")
    return sequence, manifest, document


def imported(manifest, *, name="import.saved", **files):
    return Product(name, CATALOG_KIND, "imported", {"manifest": str(manifest), **files})


def test_direct_historical_sequence_keeps_its_input_name():
    binding = bind_catalog(CatalogContext())
    assert binding.dependencies == ("saved/catalog.fna",)
    assert binding.manifest is None
    assert verified_catalog(binding.sequence_file) == Path("saved/catalog.fna")


@pytest.mark.parametrize("gzip_file", [False, True])
def test_manifest_only_import_binds_sequence_and_checks_exact_bytes(tmp_path, gzip_file):
    sequence, manifest, document = catalog_bundle(tmp_path / "imported", gzip_file=gzip_file)
    ctx = CatalogContext(imported(manifest))
    binding = bind_catalog(ctx)
    assert binding.dependencies == (str(sequence), str(manifest))
    assert ctx.bound == ["import.saved"]
    assert set(ctx.external) == {str(manifest.parent / filename) for filename in document["files"].values()}
    assert verified_catalog(binding.sequence_file, manifest=binding.manifest) == sequence
    sequence.write_bytes(sequence.read_bytes() + b"\n")
    with pytest.raises(ValueError, match="declared SHA-256"):
        verified_catalog(binding.sequence_file, manifest=binding.manifest)


def test_native_outputs_are_not_read_before_they_exist(tmp_path):
    sequence, manifest, document = catalog_bundle(tmp_path / "imported")
    produced = tmp_path / "future"
    native = Product(
        "producer.catalog",
        CATALOG_KIND,
        "this_run",
        {
            "manifest": str(produced / "catalog.product.json"),
            **{role: str(produced / path) for role, path in document["files"].items()},
        },
    )
    ctx = CatalogContext(native, imported(manifest))
    assert bind_catalog(ctx).sequence_file == str(sequence)
    binding = bind_catalog(ctx, name=native.name)
    assert binding.sequence_file == native.files["sequence_file"]
    assert binding.manifest == native.files["manifest"]
    assert not Path(binding.manifest).exists()
    assert ctx.bound == ["import.saved", "producer.catalog"]


def test_selected_named_import_can_disambiguate_two_bundles(tmp_path):
    _, first, _ = catalog_bundle(tmp_path / "first")
    second_sequence, second, _ = catalog_bundle(tmp_path / "second")
    ctx = CatalogContext(imported(first, name="import.first"), imported(second, name="import.second"))
    with pytest.raises(ValueError, match="More than one provider"):
        bind_catalog(ctx)
    assert bind_catalog(ctx, name="import.second").sequence_file == str(second_sequence)


def test_explicit_members_must_match_the_selected_manifest(tmp_path):
    sequence, manifest, document = catalog_bundle(tmp_path / "imported")
    files = {role: str(manifest.parent / path) for role, path in document["files"].items()}
    assert bind_catalog(CatalogContext(imported(manifest, **files))).sequence_file == str(sequence)
    files["sequence_file"] = str(tmp_path / "different.fna")
    with pytest.raises(BindingError, match="disagree with the selected manifest") as error:
        bind_catalog(CatalogContext(imported(manifest, **files)))
    assert error.value.code == "CFG021"


def test_manifest_changes_cannot_redirect_a_planned_sequence(tmp_path):
    sequence, manifest, document = catalog_bundle(tmp_path / "imported")
    binding = bind_catalog(CatalogContext(imported(manifest)))
    other = sequence.with_name("different.fna")
    other.write_bytes(sequence.read_bytes())
    document["files"]["sequence_file"] = other.name
    manifest.write_text(json.dumps(document), encoding="utf-8")
    with pytest.raises(ValueError, match="planned catalog sequence file differs"):
        verified_catalog(binding.sequence_file, manifest=binding.manifest)


@pytest.mark.parametrize("relative", ["../other.fna", "members.tsv", "catalog.product.json"])
def test_manifest_path_escape_and_role_aliases_are_rejected(tmp_path, relative):
    sequence, manifest, document = catalog_bundle(tmp_path / "imported")
    document["files"]["sequence_file"] = relative
    manifest.write_text(json.dumps(document), encoding="utf-8")
    with pytest.raises(ValueError, match="leaves its directory|roles must use distinct"):
        verified_catalog(sequence, manifest=manifest)
