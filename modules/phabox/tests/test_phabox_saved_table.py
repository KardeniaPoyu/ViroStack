"""Compare the owned saved-table projection with the historical entry point."""

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]


def test_saved_projection_matches_legacy_rows_and_receipt(tmp_path):
    catalog = tmp_path / "catalog.fna"
    native = tmp_path / "native.tsv"
    receipt = tmp_path / "source.status.json"
    catalog.write_text(">label-b\nX\n>label-a\nX\n")
    native.write_text("Accession\tLineage\tGenus\nlabel-a\tgenus:label-α\tlabel-α\n")
    receipt.write_text('{"state":"succeeded"}')
    shared = ["--catalog", str(catalog), "--native", str(native), "--source-status", str(receipt)]
    scripts = [
        (ROOT / "modules/phabox/scripts/publish.py", []),
        (
            ROOT / "modules/viral_annotation/scripts/publish.py",
            ["--tool", "phabox", "--manifest", str(ROOT / "modules/viral_annotation/module.yaml")],
        ),
    ]
    outputs = []
    for index, (script, extras) in enumerate(scripts):
        tsv = tmp_path / f"{index}.tsv"
        status = tmp_path / f"{index}.json"
        subprocess.run(
            [sys.executable, str(script), *shared, *extras, "--table", str(tsv), "--status", str(status)],
            check=True,
        )
        outputs.append((tsv.read_bytes(), status.read_bytes()))
    assert outputs[0] == outputs[1]
