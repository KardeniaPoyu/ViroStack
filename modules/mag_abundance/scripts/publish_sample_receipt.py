"""Record the ordered native MAG abundance files used by report consumers."""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "workflow/scripts"))
from lib.content_hash import file_sha256  # noqa: E402
from lib.states import COMPLETED, write_status  # noqa: E402


def publish(tables, status):
    root = status.parent.resolve()
    seen, files = set(), []
    for table in tables:
        path = table.resolve(strict=True)
        relative = path.relative_to(root)
        if len(relative.parts) != 2 or relative.parent.name in seen or relative.name != "abundance.tsv":
            raise ValueError(f"{path}: expected one abundance table under each sample")
        seen.add(relative.parent.name)
        files.append({"path": relative.as_posix(), "sha256": file_sha256(path)})
    if not files:
        raise ValueError("An abundance receipt requires at least one sample table")
    write_status(status, COMPLETED, origin="this_run", retained_artifacts={"mag_abundance": files})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", nargs="+", type=Path, required=True)
    parser.add_argument("--status", type=Path, required=True)
    args = parser.parse_args()
    publish(args.tables, args.status)


if __name__ == "__main__":
    main()
