"""Retain supplied toy values and publish their exact typed-product identities."""

import argparse
import sys
from pathlib import Path

import yaml

MODULE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(MODULE.parents[1] / "workflow/scripts"))
from lib.fasta import read_fasta  # noqa: E402
from lib.publish_products import publish_features  # noqa: E402
from lib.states import COMPLETED, EMPTY_CANDIDATES, NO_HITS  # noqa: E402
from lib.tables import read_tsv  # noqa: E402


def publish(catalog, observations, table, status):
    declaration = yaml.safe_load((MODULE / "module.yaml").read_text(encoding="utf-8"))
    fields = declaration["provides"]["observations"]["fields"]
    _, rows = read_tsv(observations, ("record", "measurement", "label"))
    records = {}
    for row in rows:
        name = row["record"]
        if name in records:
            raise ValueError(f"Duplicate fixture observation for {name!r}")
        records[name] = {"score": row["measurement"], "note": row["label"]}
    has_catalog = any(read_fasta(catalog))
    state = COMPLETED if records else NO_HITS if has_catalog else EMPTY_CANDIDATES
    publish_features(catalog, table, status, fields, records, state)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("catalog", "observations", "table", "status"):
        parser.add_argument(f"--{key}", type=Path, required=True)
    publish(**vars(parser.parse_args()))


if __name__ == "__main__":
    main()
