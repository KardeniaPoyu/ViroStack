"""Freeze explicit product bindings before assembling a summary."""

import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "modules/result_summary/scripts"), str(ROOT / "workflow/scripts")]
from control.product_bindings import BindingError, Product  # noqa: E402
from product_inputs import bind_summary_inputs  # noqa: E402

ROLES = ("counts", "tpm", "rpkm", "mean_depth")


def feature(root, name, origin, field="label"):
    return Product(
        name,
        "votu_features@1",
        origin,
        {"table": str(root / "feature.tsv"), "status": str(root / "status.json")},
        {field: {"type": "string", "unit": "label", "description": "Synthetic observation"}},
    )


def files(root):
    return {"manifest": str(root / "abundance.json"), **{role: str(root / f"{role}.tsv") for role in ROLES}}


def imported(root, paths=None):
    root.mkdir(parents=True, exist_ok=True)
    paths = paths or {role: f"{role}.tsv" for role in ROLES}
    manifest = root / "abundance.json"
    manifest.write_text(
        json.dumps(
            {
                "metadata": {
                    "policy": "strict",
                    "sample_ids": ["S1"],
                    "file_sha256": {role: "a" * 64 for role in ROLES},
                },
                "files": paths,
            }
        )
    )
    return Product("import.selected", "abundance_set@1", "imported", {"manifest": str(manifest)})


def test_features_keep_distinct_source_names_and_immutable_json(tmp_path):
    producer = feature(tmp_path / "local", "writer.annotations", "this_run")
    archive = feature(tmp_path / "extracted", "import.annotations", "imported", "different_label")
    first = bind_summary_inputs([producer, archive])
    assert first == bind_summary_inputs([archive, producer])
    assert first.abundance_json is None
    declarations = json.loads(first.features_json)
    assert list(declarations) == [archive.name, producer.name]
    assert declarations[archive.name] == {"type": archive.kind, **archive.files, "fields": archive.fields}
    assert first.dependencies == tuple(sorted({*producer.files.values(), *archive.files.values()}))

    archive.files["table"] = str(tmp_path / "new.tsv")
    archive.fields["different_label"]["description"] = "Changed"
    assert json.loads(first.features_json) == declarations


def test_manifest_only_import_enrolls_every_file_without_opening_matrices(tmp_path):
    primary = Product(
        "writer.default", "abundance_set@1", "this_run", files(tmp_path / "primary"), preferred=True
    )
    archive = imported(tmp_path / "strict")
    recorded = []

    def external(path):
        recorded.append(path)
        return path

    bound = bind_summary_inputs([], archive, external=external)
    expected = files(tmp_path / "strict")
    assert json.loads(bound.abundance_json) == {
        "manifest": expected["manifest"],
        "origin": "imported",
        "files": expected,
    }
    assert bound.dependencies == tuple(sorted(expected.values()))
    assert set(recorded) == {expected[role] for role in ROLES}
    assert not set(primary.files.values()) & set(bound.dependencies)
    assert all(not Path(path).exists() for path in recorded)
    assert bound.features_json == "{}"


def test_producer_binds_named_policy_from_declarations_before_the_manifest_exists(tmp_path):
    policy = Product("writer.named", "abundance_set@1", "this_run", files(tmp_path / "named"))
    bound = bind_summary_inputs([], policy)
    assert not Path(policy.files["manifest"]).exists()
    assert json.loads(bound.abundance_json) == {
        "manifest": policy.files["manifest"],
        "origin": "this_run",
        "files": policy.files,
    }
    assert bound.dependencies == tuple(sorted(policy.files.values()))


def test_import_rejects_one_role_from_another_set_before_registering_paths(tmp_path):
    root = tmp_path / "chosen"
    imported(root)
    mixed = files(root)
    mixed["tpm"] = str(tmp_path / "other" / "tpm.tsv")
    policy = Product("import.selected", "abundance_set@1", "imported", mixed)
    recorded = []
    with pytest.raises(BindingError, match="role tpm disagrees") as error:
        bind_summary_inputs([], policy, external=recorded.append)
    assert error.value.code == "CFG022"
    assert recorded == []


def test_producer_cannot_mix_policy_folders_or_omit_planned_roles(tmp_path):
    mixed = files(tmp_path / "chosen")
    mixed["counts"] = str(tmp_path / "other" / "counts.tsv")
    with pytest.raises(BindingError, match="one abundance policy directory"):
        bind_summary_inputs([], Product("writer.mixed", "abundance_set@1", "this_run", mixed))
    with pytest.raises(BindingError, match="producer must declare all four matrix roles"):
        bind_summary_inputs(
            [], Product("writer.partial", "abundance_set@1", "this_run", {"manifest": mixed["manifest"]})
        )


@pytest.mark.parametrize(
    "changed_roles, message",
    [
        ({"tpm": "../escape.tsv"}, "relative|outside|escape|inside"),
        ({"counts": "tpm.tsv"}, "distinct matrix files"),
        ({"mean_depth": None}, "name all four matrix roles"),
    ],
)
def test_import_rejects_incomplete_unsafe_or_duplicate_manifest_roles(tmp_path, changed_roles, message):
    paths = {role: f"{role}.tsv" for role in ROLES}
    for role, path in changed_roles.items():
        if path is None:
            paths.pop(role)
        else:
            paths[role] = path
    with pytest.raises(BindingError, match=message) as error:
        bind_summary_inputs([], imported(tmp_path / "archive", paths))
    assert error.value.code == "CFG022"


def test_duplicate_feature_name_and_list_of_abundance_candidates_are_not_reselected(tmp_path):
    product = feature(tmp_path, "import.fixture", "imported")
    with pytest.raises(ValueError, match="Duplicate feature binding"):
        bind_summary_inputs([product, product])
    with pytest.raises(ValueError, match="Expected a bound abundance_set@1 product"):
        bind_summary_inputs([], [imported(tmp_path / "a"), imported(tmp_path / "b")])
