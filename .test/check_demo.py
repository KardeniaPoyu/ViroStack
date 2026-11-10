#!/usr/bin/env python3
"""Check documentation demo fixtures without invoking scientific tools."""

import gzip
import sys
from pathlib import Path

import yaml

root = Path(sys.argv[1]).resolve()
records = []
for mate in (1, 2):
    with gzip.open(root / "data" / f"reads_{mate}.fq.gz", "rt") as handle:
        lines = handle.read().splitlines()
    assert lines and len(lines) % 4 == 0
    items = []
    for i in range(0, len(lines), 4):
        name, seq, plus, qual = lines[i : i + 4]
        assert name.startswith("@") and name.endswith(f"/{mate}") and plus == "+"
        assert set(seq) <= set("ACGTN") and len(seq) == len(qual) >= 50
        assert all(33 <= ord(c) <= 126 for c in qual)
        items.append(name[:-2])
    records.append(items)
assert records[0] == records[1]
configs = [
    yaml.safe_load((root / "configs" / name / "config.yaml").read_text())
    for name in ("default", "catalog", "annotation")
]
assert len({c["run"]["directory"] for c in configs}) == len(configs)
assert configs[0]["modules"]["qc"]["enabled"]
assert all(not value["enabled"] for name, value in configs[0]["modules"].items() if name != "qc")
print("Synthetic paired FASTQ and independent run configurations: OK")
