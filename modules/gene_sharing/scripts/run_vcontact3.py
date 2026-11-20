#!/usr/bin/env python3
"""Run the source vConTACT3 CPU protocol and accept its native evidence."""

import sys as _owner_sys
from pathlib import Path as _OwnerPath

_SOURCE_CONTEXT = _OwnerPath(__file__).resolve().parents[3] / "workflow/scripts/clusters/run_vcontact3.py"
_owner_sys.path.insert(0, str(_SOURCE_CONTEXT.parent))


import argparse
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from vcontact3_products import accept, accept_empty, catalog_records, digest
from lib.fasta import tool_input


def run(a):
    if (
        "3.2.4"
        not in subprocess.run(["vcontact3", "version"], check=True, capture_output=True, text=True).stdout
    ):
        raise ValueError("vConTACT3 3.2.4 is required")
    catalog = Path(a.catalog)
    ids = catalog_records(catalog)
    receipt = Path(a.input_receipt)
    receipt.parent.mkdir(parents=True, exist_ok=True)
    receipt.write_text(
        json.dumps({"catalog": str(catalog), "sequences": len(ids), "sha256": digest(catalog)}, indent=2)
        + "\n"
    )
    log = Path(a.log)
    log.parent.mkdir(parents=True, exist_ok=True)
    if not ids:
        # An empty catalog is a result, not a tool input: vConTACT3 is not run.
        Path(a.native).mkdir(parents=True, exist_ok=True)
        log.write_text("empty viral catalog: vConTACT3 not run\n")
        accept_empty(catalog, a.references, receipt, a.accepted)
        return
    with TemporaryDirectory(prefix="vcontact3-") as stage, log.open("w") as f:
        query = tool_input(catalog, Path(stage) / catalog.name.removesuffix(".gz"))
        subprocess.run(
            [
                "vcontact3",
                "run",
                "--nucleotide",
                str(query),
                "--output",
                a.native,
                "--db-path",
                a.database,
                "--db-version",
                "232",
                "--db-domain",
                "prokaryotes",
                "--threads",
                str(a.threads),
                "--reduce-memory",
                "--no-progress",
                "--exports",
                "graphml",
                "profiles",
            ],
            stdout=f,
            stderr=subprocess.STDOUT,
            check=True,
        )
    accept(catalog, a.native, a.references, log, receipt, a.accepted)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("catalog", "database", "references", "native", "accepted", "input-receipt", "log"):
        p.add_argument("--" + name, required=True)
    p.add_argument("--threads", type=int, default=1)
    run(p.parse_args())


if __name__ == "__main__":
    main()
