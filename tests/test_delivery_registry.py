"""The delivery registry preserves order and confines supplemental files."""

import csv
import hashlib
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.config import ConfigError  # noqa: E402
from control.delivery_registry import supplementary_paths  # noqa: E402
from control.export import write_supplementary  # noqa: E402


def module(repo, name, **fields):
    path = repo / "modules" / name / "module.yaml"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(yaml.safe_dump({"name": name, **fields}))


def test_delivery_order_and_legacy_checkout_fallback(tmp_path):
    current, legacy = tmp_path / "current", tmp_path / "legacy"
    module(current, "first", deliver=[{"path": "a.tsv", "order": 1}, {"path": "c.tsv", "order": 3}])
    module(current, "second", deliver=[{"path": "b.tsv", "order": 2}, "unranked.tsv"])
    module(legacy, "first", compatibility_deliver=["results/first/a.tsv"])
    expected = (
        "results/first/a.tsv",
        "results/second/b.tsv",
        "results/first/c.tsv",
        "results/second/unranked.tsv",
    )
    assert supplementary_paths(current) == expected
    assert supplementary_paths(legacy, fallback=current) == expected
    module(legacy, "first", deliver=[])
    assert supplementary_paths(legacy, fallback=current) == ()


@pytest.mark.parametrize("path", ["../escape.tsv", "/outside.tsv", "nest\\escape.tsv", "nested/./second.tsv"])
def test_invalid_relative_module_paths_are_refused(tmp_path, path):
    module(tmp_path, "first", deliver=[path])
    with pytest.raises(ValueError, match="Unsafe delivery path"):
        supplementary_paths(tmp_path)


def test_delivery_destination_collisions_and_repeated_order_are_refused(tmp_path):
    module(tmp_path, "first", deliver=["a/b.tsv", "a__b.tsv"])
    with pytest.raises(ValueError, match="duplicate flattened delivery name"):
        supplementary_paths(tmp_path)
    module(tmp_path, "first", deliver=[{"path": "a.tsv", "order": 1}, {"path": "b.tsv", "order": 1}])
    with pytest.raises(ValueError, match="distinct positive delivery order"):
        supplementary_paths(tmp_path)


def test_manifest_rows_follow_registry_and_copy_lexical_bytes(tmp_path):
    repo, run, out = (tmp_path / name for name in ("repo", "run", "export"))
    module(repo, "third", deliver=[{"path": "nested/z.tsv", "order": 2}])
    module(repo, "first", deliver=[{"path": "x.tsv", "order": 1}])
    paths = ("results/first/x.tsv", "results/third/nested/z.tsv")
    values = (b"key\tmetric\r\nrow\t0000\r\n", b"name\tmeasure\nr\tNA\n")
    for relative, raw in zip(paths, values, strict=True):
        path = run / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(raw)
    delivered = write_supplementary(run, out, list(supplementary_paths(repo)))
    assert [path.name for path in delivered] == ["manifest.tsv", "first__x.tsv", "third__nested__z.tsv"]
    with delivered[0].open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert [row["source"] for row in rows] == list(paths)
    for row, target, raw in zip(rows, delivered[1:], values, strict=True):
        assert target.read_bytes() == raw
        assert row == {
            "file": target.name,
            "source": row["source"],
            "bytes": str(len(raw)),
            "sha256": hashlib.sha256(raw).hexdigest(),
        }


def test_resolved_sources_and_symbolic_link_destinations_are_confined(tmp_path):
    run, out = tmp_path / "run", tmp_path / "out"
    source = run / "results/first/table.tsv"
    source.parent.mkdir(parents=True)
    outside = tmp_path / "untouched.tsv"
    outside.write_bytes(b"unchanged\n")
    source.symlink_to(outside)
    with pytest.raises(ConfigError, match="resolves outside the run's results") as error:
        write_supplementary(run, out, ["results/first/table.tsv"])
    assert error.value.code == "EXP002" and not out.exists()

    local = run / "results/first/local.tsv"
    local.write_bytes(b"fixture\n")
    out.mkdir()
    (out / "first__local.tsv").symlink_to(outside)
    with pytest.raises(ConfigError, match="destination contains a symbolic link"):
        write_supplementary(run, out, ["results/first/local.tsv"])
    assert outside.read_bytes() == b"unchanged\n"
    assert not (out / "manifest.tsv").exists()
