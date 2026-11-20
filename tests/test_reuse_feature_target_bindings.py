"""Feature reuse accepts exactly the declared, ordered bindings for both files."""

from pathlib import Path
from types import SimpleNamespace

import pytest

ROOT = Path(__file__).resolve().parents[1]


def test_feature_pair_recognizes_ordered_consumers_without_weakening_the_receipt(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "workflow/scripts"))
    from control import reuse_source as reader

    first = ("overview", "features")
    second = ("report", "features")
    monkeypatch.setattr(reader, "feature_consumers", lambda *args: (first, second))
    primary, extra = (f"modules.{owner}.features.fixture.metrics" for owner in (first[0], second[0]))
    spec = {"table": "metrics.tsv", "status": "metrics.json"}
    source = SimpleNamespace(
        run=tmp_path,
        scientific={},
        run_identity=reader.digest({}),
        release_id="fixture",
        enabled_modules=lambda: ["fixture"],
    )
    monkeypatch.setattr(reader, "load_source", lambda path: source)
    monkeypatch.setattr(reader, "verify_feature_declaration", lambda *args: None)
    files, entries = {}, []
    for role, filename in spec.items():
        relative = f"results/fixture/{filename}"
        path = tmp_path / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(role)
        files[relative] = reader.Verified(relative, path, reader.file_hash(path), path.stat().st_size)
        entries.append(
            {
                "module": "fixture",
                "product": f"metrics.{role}",
                "relative_path": relative,
                "path": str(path),
                "sha256": files[relative].sha256,
                "bytes": files[relative].size,
                "binds": [primary],
            }
        )
    monkeypatch.setattr(reader, "verify_product", lambda source, relative: (files[relative], None))
    record = {
        "modules_disabled": ["fixture"],
        "source_run": str(tmp_path),
        "source_run_identity": source.run_identity,
        "source_release": source.release_id,
        "entries": entries,
    }

    def observed(consumer=None):
        return reader.reused_feature_paths(record, "fixture", "metrics", spec, consumer=consumer)

    singleton = observed()
    for entry in entries:
        entry["binds"] = [primary, extra]
    assert observed() == observed(second) == singleton
    for invalid in (
        [extra, primary],
        [primary, primary],
        [primary, "modules.unknown.features.fixture.metrics"],
    ):
        for entry in entries:
            entry["binds"] = invalid
        with pytest.raises(ValueError, match="path or binding differs"):
            observed()

    for entry in entries:
        entry["binds"] = [primary]
    with pytest.raises(ValueError, match="path or binding differs"):
        observed(second)

    entries[0]["binds"] = [primary, extra]
    with pytest.raises(ValueError, match="path or binding differs"):
        observed()
