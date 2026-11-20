"""Copy the default abundance policy's tables to the unprefixed names of results/viral_abundance/.

Every policy writes its own subdirectory (breadth_filtered/, coverm_primary/, coverm_strict/), and the
workflow's consumers read those. The run's main tables, the default policy's counts, TPM, RPKM, mean
depth, breadth and sample summary, are also copied (real files, same bytes, same file names) to
results/viral_abundance/ itself (decision B4-D5), and status.json there names the policy and the
folder they came from, so a reader of the unprefixed files knows which method made them.
"""

from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "workflow/scripts"))
from lib.states import read_state, write_status

POLICIES = ("breadth_filtered", "primary", "strict")


def source_folder(policy: str) -> str:
    """The subdirectory a policy writes (control.config.abundance_folder)."""
    return policy if policy == "breadth_filtered" else f"coverm_{policy}"


def publish(policy: str, tables: list[Path], status: Path, output: Path) -> list[str]:
    """Copy ``tables`` into ``output`` and write its status.json; return the copied file names."""
    if policy not in POLICIES:
        raise ValueError(f"unknown abundance policy {policy!r}")
    folder = source_folder(policy)
    sources = [*tables, status]
    wrong = [str(path) for path in sources if path.parent.name != folder]
    if wrong:
        raise ValueError(f"not in the {policy} policy's folder {folder}/: {', '.join(wrong)}")
    names = [path.name for path in tables]
    if len(set(names)) != len(names) or "status.json" in names:
        raise ValueError("table names must be distinct and must not be status.json")
    state = read_state(status)
    output.mkdir(parents=True, exist_ok=True)
    for path in tables:
        shutil.copyfile(path, output / path.name)
    write_status(
        output / "status.json",
        state,
        default_policy=policy,
        source=f"{folder}/",
        copied_files=names,
        interpretation=(
            "copies of the default policy's tables; every policy, this one included, is also in its own "
            "folder, which the workflow's consumers read"
        ),
    )
    return names


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--policy", required=True)
    parser.add_argument("--tables", type=Path, nargs="+", required=True)
    parser.add_argument("--status", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    publish(args.policy, args.tables, args.status, args.output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
