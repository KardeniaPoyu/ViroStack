"""Catalog metadata is a mechanical projection of a recorded membership bundle."""

import subprocess
import sys
from pathlib import Path

from test_product_contracts import catalog_fixture

ROOT = Path(__file__).resolve().parents[1]


def test_catalog_features_keep_length_and_sample_counts(tmp_path):
    catalog_fixture(tmp_path)
    output, status = (tmp_path / name for name in ("features.tsv", "typed-status.json"))
    subprocess.run(
        [
            sys.executable,
            "-B",
            str(ROOT / "modules/viral_catalog/scripts/compatibility_features.py"),
            "--manifest",
            str(tmp_path / "catalog.json"),
            "--table",
            str(output),
            "--status",
            str(status),
        ],
        capture_output=True,
        check=True,
        text=True,
    )
    assert output.read_text().splitlines() == [
        "votu\tlength\tcluster_member_count\tcluster_source_sample_count\tcluster_source_samples",
        "v1\t4\t1\t1\tS1",
        "v2\t4\t1\t0\t",
    ]
