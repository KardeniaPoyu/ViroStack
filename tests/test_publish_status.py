"""A new status contract does not rewrite the producer's delivery."""

import hashlib
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from lib.contracts import schema_registry, validate_product  # noqa: E402
from lib.publish_status import publish_status  # noqa: E402

SCHEMA = schema_registry(ROOT / "schemas")["status@1"]


@pytest.mark.parametrize(
    ("old", "new"),
    [
        ("succeeded", "completed"),
        ("no_candidates", "empty_candidates"),
        ("no_hits", "no_hits"),
    ],
)
def test_companion_uses_public_state_and_binds_original_bytes(tmp_path, old, new):
    source = tmp_path / "legacy.json"
    original = json.dumps({"state": old, "counts": {"rows": 0}, "label": "café"}, ensure_ascii=False).encode()
    source.write_bytes(original)
    target = tmp_path / "typed.json"
    publish_status(source, target, origin="imported")
    assert source.read_bytes() == original
    value = json.loads(target.read_text())
    assert value["counts"] == {"rows": 0}
    assert value["source_state"] == old
    assert value["source_sha256"] == hashlib.sha256(original).hexdigest()
    typed = validate_product(target, SCHEMA)[""][0]
    assert typed == {"state": new, "origin": "imported", "output_schema_version": 1}


@pytest.mark.parametrize("state", [None, "unfinished_blob"])
def test_invalid_state_creates_no_companion(tmp_path, state):
    source, target = (tmp_path / name for name in ("legacy.json", "typed.json"))
    source.write_text(json.dumps({"state": state}))
    with pytest.raises(ValueError):
        publish_status(source, target, origin="this_run")
    assert not target.exists()


def test_projection_refuses_to_overwrite_source(tmp_path):
    source = tmp_path / "legacy.json"
    raw = b'{"state":"succeeded"}'
    source.write_bytes(raw)
    with pytest.raises(ValueError, match="separate"):
        publish_status(source, source, origin="this_run")
    assert source.read_bytes() == raw


def test_projection_has_a_standalone_command(tmp_path):
    import subprocess

    source, target = (tmp_path / name for name in ("legacy.json", "typed.json"))
    source.write_text('{"state":"succeeded"}')
    result = subprocess.run(
        [
            sys.executable,
            str(ROOT / "workflow/scripts/lib/publish_status.py"),
            "--source",
            str(source),
            "--output",
            str(target),
            "--origin",
            "this_run",
        ],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        check=True,
    )
    assert not result.stderr
    assert json.loads(target.read_text())["state"] == "completed"
