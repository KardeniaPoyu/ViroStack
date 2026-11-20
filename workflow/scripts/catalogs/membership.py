"""vOTU membership rules for a clusters table and its member manifest (audit V54).

ViroStack's own catalog writes `clusters.tsv` with CheckV aniclust, one line per vOTU (`representative`
TAB comma-separated members, the representative first among them), and `members.tsv`, one row per catalog
input sequence (key `joint_id`); `build_catalog.py --step finish` accepts aniclust's clusters only when
each representative heads one vOTU and each sequence is a member of exactly one. Imported tables
(`init --members --clusters`, `result_summary.imports`, an import layout's run products) must meet the
same rules before anything counts members or source samples:

1. a representative heads one line only;
2. the representative is one of its own members (a line with the representative alone is a vOTU of one);
3. a sequence is a member of one vOTU and is listed there once;
4. every member has exactly one row in the member manifest.

A manifest may list sequences no cluster holds (a pilot import keeps the whole manifest for a subset of
the vOTUs). Rule errors start with `[CFG021]`, the code `init`, `check` and `plan` report them with
(docs/usage/errors.md#cfg021), so a summary job's log points to the same next step.
"""

from __future__ import annotations

import csv
from collections import Counter
from pathlib import Path

CODE = "CFG021"
# The member manifest's sample column, as the summary reads it (tables/source_functions.read_clusters).
SAMPLE_COLUMNS = ("sample_id", "sample")


def _some(names) -> str:
    listed = sorted(names)
    more = f" (and {len(listed) - 5} more)" if len(listed) > 5 else ""
    return ", ".join(listed[:5]) + more


def read_clusters(path, *, native=False) -> list[tuple[str, list[str]]]:
    """(representative, members) in file order; native aniclust must give both columns."""
    clusters = []
    with Path(path).open() as handle:
        for number, line in enumerate(handle, start=1):
            if not line.strip() and not native:
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) > 2 or (native and (len(fields) != 2 or not all(fields))):
                raise ValueError(
                    f"{path} line {number}: {len(fields)} columns; expected the representative and its "
                    "comma-separated members"
                )
            representative = fields[0]
            members = fields[1].split(",") if len(fields) > 1 and fields[1] else [representative]
            clusters.append((representative, members))
    return clusters


def read_manifest(path, id_column: str = "joint_id") -> dict[str, dict]:
    """Rows of a member manifest by sequence id; a sequence with two rows breaks rule 4.

    The manifest names each member in ``id_column`` and its sample in ``sample_id`` or ``sample``
    (SAMPLE_COLUMNS), the columns the summary reads; without them it is refused, since the summary
    would stop or count no source sample at all.
    """
    with Path(path).open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = reader.fieldnames or []
        if len(columns) != len(set(columns)):
            raise ValueError(f"[{CODE}] {path}: duplicate member manifest columns")
        if id_column not in columns:
            raise ValueError(f"[{CODE}] {path}: no {id_column} column, which names each member")
        if not set(SAMPLE_COLUMNS) & set(columns):
            raise ValueError(
                f"[{CODE}] {path}: no {' or '.join(SAMPLE_COLUMNS)} column, which names each member's sample"
            )
        rows = []
        for row in reader:
            if None in row or None in row.values() or not row[id_column].strip():
                raise ValueError(f"[{CODE}] {path} line {reader.line_num}: malformed member manifest row")
            rows.append(row)
    counts = Counter(row[id_column] for row in rows)
    repeated = {name for name, count in counts.items() if count > 1}
    if repeated:
        raise ValueError(
            f"[{CODE}] {path}: the member manifest has more than one row for {len(repeated)} sequences: "
            f"{_some(repeated)}"
        )
    return {row[id_column]: row for row in rows}


def check(clusters: list[tuple[str, list[str]]], manifest, clusters_path, manifest_path) -> None:
    """Raise ValueError naming every broken rule; ``manifest`` maps each sequence id to its row."""
    problems = []
    heads = Counter(representative for representative, _ in clusters)
    repeated = {name for name, count in heads.items() if count > 1}
    if repeated:
        problems.append(f"{len(repeated)} representatives head more than one line: {_some(repeated)}")
    outside = {representative for representative, members in clusters if representative not in members}
    if outside:
        problems.append(f"{len(outside)} representatives are not among their own members: {_some(outside)}")
    listed = Counter(member for _, members in clusters for member in members)
    repeated = {name for name, count in listed.items() if count > 1}
    if repeated:
        problems.append(f"{len(repeated)} members are listed more than once: {_some(repeated)}")
    unmapped = set(listed) - set(manifest)
    if unmapped:
        problems.append(
            f"{len(unmapped)} cluster members are not in {Path(manifest_path).name}: {_some(unmapped)}"
        )
    if problems:
        raise ValueError(
            f"[{CODE}] {clusters_path} and {manifest_path} break the vOTU membership rules: "
            + "; ".join(problems)
        )
