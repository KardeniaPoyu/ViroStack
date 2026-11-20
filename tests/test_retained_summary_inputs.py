"""The retained binding changes routing without changing old summary artifacts."""

import json
import subprocess
import sys
from pathlib import Path

import pytest

from test_summary_bundle_routing import inputs_for_summary

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "modules/result_summary/scripts/retained_build.py"
sys.path.insert(0, str(ROOT / "modules/result_summary/scripts"))
from retained_inputs import decode_retained_inputs, encode_retained_inputs  # noqa: E402


def invoke(root, out, *args):
    return subprocess.run(
        [
            sys.executable,
            "-B",
            str(SCRIPT),
            "--catalog",
            str(root / "catalog.fna"),
            "--out",
            str(out),
            *args,
        ],
        capture_output=True,
        text=True,
    )


@pytest.mark.parametrize("empty", [False, True], ids=["populated", "empty"])
def test_single_binding_keeps_saved_and_native_reader_outputs_equal(tmp_path, empty):
    sources = inputs_for_summary(tmp_path, empty=empty)
    receipt = tmp_path / "saved receipt.json"
    receipt.write_text(json.dumps({"state": "empty_candidates" if empty else "completed"}))
    statuses = {"genomad": str(receipt)}
    adapters = ["genomad", "phabox", "iphop", "imgvr", "dramv", "abundance"]
    raw = encode_retained_inputs(sources, adapters, statuses)
    binding = decode_retained_inputs(raw)
    assert binding.sources == sources
    assert binding.statuses == statuses
    assert binding.named == {"genomad", "phabox"}
    assert binding.bundles == {"iphop", "imgvr", "dramv", "abundance"}
    assert set(binding.dependencies) == {*sources.values(), *statuses.values()}
    policy = ("--taxonomy-policy", "phabox_without_genomad_class")
    saved = tmp_path / "saved"
    old = invoke(
        tmp_path,
        saved,
        "--retained-inputs",
        encode_retained_inputs(sources, [], statuses),
        *policy,
    )
    assert old.returncode == 0, old.stdout + old.stderr
    modern = tmp_path / "versioned"
    new = invoke(tmp_path, modern, "--retained-inputs", raw, *policy)
    assert new.returncode == 0, new.stdout + new.stderr
    assert {path.name: path.read_bytes() for path in modern.iterdir()} == {
        path.name: path.read_bytes() for path in saved.iterdir()
    }


@pytest.mark.parametrize("source_kind", ["producer", "external"])
def test_abundance_receipt_paths_survive_encoding(tmp_path, source_kind):
    members = {name: str(tmp_path / (name + ".tsv")) for name in ("counts", "tpm", "rpkm", "mean_depth")}
    receipt = str(tmp_path / "status.json")
    arguments = (
        {"abundance_status": receipt}
        if source_kind == "producer"
        else {"abundance_markers": {str(tmp_path): receipt}}
    )
    binding = decode_retained_inputs(encode_retained_inputs(members, ["abundance"], {}, **arguments))
    assert receipt in binding.dependencies
    if source_kind == "producer":
        assert binding.abundance_status == receipt and not binding.abundance_markers
    else:
        assert binding.abundance_markers == {str(tmp_path): receipt} and binding.abundance_status is None


@pytest.mark.parametrize(
    "change,error",
    [
        ({"schema_version": True}, "schema_version 1"),
        (
            {"tables": {"genomad": {"reader": "native", "path": "relative.tsv"}}},
            "bound absolute path",
        ),
        (
            {"tables": {"genomad": {"reader": "native", "path": "/root/../relative.tsv"}}},
            "bound absolute path",
        ),
        ({"statuses": {"phabox": "/fixture/status.json"}}, "no selected source"),
        (
            {"bundles": {"imgvr": {"files": {"imgvr": "/fixture/native.tsv"}}}},
            "imgvr_metadata",
        ),
        (
            {
                "tables": {"iphop": {"reader": "saved", "path": "/fixture/genus.tsv"}},
                "bundles": {"iphop": {"files": {"iphop_record": "/fixture/record.json"}}},
            },
            "listed twice",
        ),
        (
            {
                "bundles": {
                    "abundance": {
                        "files": {
                            name: f"/fixture/{name}.tsv" for name in ("counts", "tpm", "rpkm", "mean_depth")
                        },
                        "receipt": {"status": "/fixture/status.json", "markers": {}},
                    }
                }
            },
            "one native or external",
        ),
    ],
)
def test_invalid_bindings_fail_before_using_any_source_files(tmp_path, change, error):
    document = {
        "schema_version": 1,
        "tables": {},
        "bundles": {},
        "statuses": {},
        **change,
    }
    with pytest.raises(ValueError, match=error):
        decode_retained_inputs(json.dumps(document))
    (tmp_path / "catalog.fna").touch()
    out = tmp_path / "results"
    result = invoke(tmp_path, out, "--retained-inputs", json.dumps(document))
    assert result.returncode == 2 and error in result.stderr
    assert not out.exists()


def test_duplicate_json_and_retired_flags_are_rejected(tmp_path):
    with pytest.raises(ValueError, match="duplicate JSON key"):
        decode_retained_inputs('{"schema_version":1,"tables":{},"tables":{},"bundles":{},"statuses":{}}')
    (tmp_path / "catalog.fna").touch()
    out = tmp_path / "results"
    raw = encode_retained_inputs({}, [], {})
    result = invoke(
        tmp_path,
        out,
        "--retained-inputs",
        raw,
        "--sources",
        "{}",
        "--table",
        "genomad=unused.tsv",
        "--adapter",
        "abundance",
    )
    assert result.returncode == 2 and "unrecognized arguments" in result.stderr
    assert all(flag in result.stderr for flag in ("--sources", "--table", "--adapter"))
    assert not out.exists()
