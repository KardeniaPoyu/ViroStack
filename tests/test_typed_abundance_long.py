"""Typed abundance keeps the compatibility table's cells and sample ordering."""

import csv
import hashlib
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "modules/result_summary/scripts"))
from abundance_table import ABUNDANCE_FIELDS, write_abundance_table  # noqa: E402


def text(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(data)
    return path


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def document(path, obj):
    return text(path, json.dumps(obj, indent=2) + "\n")


def bundle(root, *, empty=False):
    bodies = {
        "counts": "v2\t4.000000\t0.000000\nv1\t0.000000\t3.000000\n",
        "tpm": "v2\t1e+3\t0.000000\nv1\t0\t3.0\n",
        "rpkm": "v2\t01.250000\t0E+00\nv1\t0.0\t5.50\n",
        "mean_depth": "v2\t0.05\t-0.0\nv1\t0.0\t0.123456\n",
    }
    paths = {
        name: text(root / f"{name}.tsv", "vOTU\tS2\tS1\n" + ("" if empty else body))
        for name, body in bodies.items()
    }
    manifest = document(
        root / "abundance-set.json",
        {
            "metadata": {
                "policy": "strict",
                "sample_ids": ["S2", "S1"],
                "file_sha256": {name: sha256(path) for name, path in paths.items()},
            },
            "files": {name: path.name for name, path in paths.items()},
        },
    )
    metadata = text(
        root / "metadata.tsv",
        'treatment\tsample\tsample_id\tnote\ttpm\nNA\tS1\tunused1\t"quoted\tentry"\told\n'
        "control\tS2\tunused2\t\told\n",
    )
    return manifest, paths, metadata


def test_legacy_long_bytes_and_selection_provenance(tmp_path):
    manifest, paths, metadata = bundle(tmp_path / "bundle")
    output = tmp_path / "summary" / "abundance.tsv"
    sources = write_abundance_table(
        manifest,
        ["v2", "v1"],
        output,
        metadata=metadata,
        origin="imported",
        bound_files={"manifest": manifest, **paths},
    )
    assert (
        output.read_bytes()
        == (
            "sample_id\tsample\tvotu\tcount\ttpm\trpkm\tmean_depth\ttreatment\tnote\r\n"
            "S2\tS2\tv1\t0.000000\t0\t0.0\t0.0\tcontrol\t\r\n"
            'S1\tS1\tv1\t3.000000\t3.0\t5.50\t0.123456\tNA\t"quoted\tentry"\r\n'
            "S2\tS2\tv2\t4.000000\t1e+3\t01.250000\t0.05\tcontrol\t\r\n"
            'S1\tS1\tv2\t0.000000\t0.000000\t0E+00\t-0.0\tNA\t"quoted\tentry"\r\n'
        ).encode()
    )
    with output.open(newline="") as handle:
        observed = {(row["sample_id"], row["votu"]): row for row in csv.DictReader(handle, delimiter="\t")}
    assert observed["S2", "v2"]["tpm"] == "1e+3"
    assert observed["S1", "v2"]["tpm"] == "0.000000"
    assert observed["S1", "v2"]["treatment"] == "NA"
    assert sources.sample_ids == ("S2", "S1")
    assert sources.policy == "strict" and sources.legacy_policy == "explicit"
    assert sources.origin == "imported" and sources.paths == paths
    assert sources.file_sha256 == {name: sha256(path) for name, path in paths.items()}
    assert sources.manifest_sha256 == sha256(manifest)


def test_empty_catalog_has_previous_header_without_metadata_columns(tmp_path):
    manifest, _, metadata = bundle(tmp_path / "bundle", empty=True)
    output = tmp_path / "abundance.tsv"
    sources = write_abundance_table(manifest, (), output, metadata=metadata, origin="this_run")
    assert output.read_bytes() == ("\t".join(ABUNDANCE_FIELDS) + "\r\n").encode()
    assert sources.policy == sources.legacy_policy == "strict"


def test_refuses_another_policy_role_even_with_identical_cells(tmp_path):
    manifest, paths, _ = bundle(tmp_path / "strict")
    _, other, _ = bundle(tmp_path / "other-policy")
    assert sha256(paths["tpm"]) == sha256(other["tpm"])
    output = tmp_path / "abundance.tsv"
    with pytest.raises(ValueError, match="disagrees with the selected manifest"):
        write_abundance_table(
            manifest, ("v1", "v2"), output, origin="this_run", bound_files={**paths, "tpm": other["tpm"]}
        )
    assert not output.exists()


def test_refuses_a_manifest_mixing_known_native_policy_folders(tmp_path):
    strict_manifest, paths, _ = bundle(tmp_path / "strict")
    _, other, _ = bundle(tmp_path / "coverm_primary")
    raw = json.loads(strict_manifest.read_text())
    raw["files"] = {
        name: path.relative_to(tmp_path).as_posix() for name, path in {**paths, "tpm": other["tpm"]}.items()
    }
    mixed = document(tmp_path / "mixed.json", raw)
    out = tmp_path / "abundance.tsv"
    with pytest.raises(ValueError, match="expected one policy folder"):
        write_abundance_table(mixed, ("v1", "v2"), out, origin="this_run")
    assert not out.exists()


@pytest.mark.parametrize(
    "fault", ["checksum", "sample_axis", "row_axis", "missing_value", "missing_role", "catalog"]
)
def test_binding_refuses_invalid_matrices_before_writing(tmp_path, fault):
    manifest, paths, _ = bundle(tmp_path / "bundle")
    raw = json.loads(manifest.read_text())
    ids = ("v1", "v2")
    output = tmp_path / "abundance.tsv"
    if fault == "checksum":
        paths["tpm"].write_text(paths["tpm"].read_text().replace("1e+3", "2e+3"))
        message = "bundle file digest differs"
    elif fault == "sample_axis":
        paths["tpm"].write_text(paths["tpm"].read_text().replace("S2\tS1", "S1\tS2"))
        message = "matrix axis differs"
    elif fault == "row_axis":
        header, one, two = paths["tpm"].read_text().splitlines()
        paths["tpm"].write_text(f"{header}\n{two}\n{one}\n")
        message = "inconsistent row axis"
    elif fault == "missing_value":
        paths["tpm"].write_text(paths["tpm"].read_text().replace("1e+3", "NA"))
        message = "null|missing"
    elif fault == "missing_role":
        raw["files"].pop("rpkm")
        message = "required roles"
    else:
        ids = ("v1", "v2", "v3")
        message = "catalog ID mismatch"
    if fault != "checksum":
        raw["metadata"]["file_sha256"] = {name: sha256(path) for name, path in paths.items()}
    document(manifest, raw)
    with pytest.raises(ValueError, match=message):
        write_abundance_table(manifest, ids, output, origin="imported")
    assert not output.exists()
