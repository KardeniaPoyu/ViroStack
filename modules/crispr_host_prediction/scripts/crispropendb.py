"""CrisprOpenDB host prediction for viral catalog sequences.

``run`` validates the query catalog, the user-supplied CrisprOpenDB source checkout and its SQLite database,
prepares an isolated working directory that links the database where the native tool looks for it, and runs
the upstream ``CL_Interface.py`` (BLAST mode) with unchanged scientific parameters. The checkout's Python
files are copied into that directory and the copy runs there, so the database path resolves to the link
whether the tool opens it relative to the working directory (upstream) or to its own source files (a locally
patched checkout). The checkout itself is part of the run's source identity: a run that creates, changes or
removes a file in it fails. ``parse`` converts the native stdout into one evidence row per catalog sequence.

A failed, killed or empty native run is never read as "no host predicted": the parser raises unless the tool
either printed predictions or explicitly reported that nothing matched, with a clean stderr. Predictions
come from public spacer data; they are not infection evidence and are not linked to this project's MAGs.
"""

from __future__ import annotations

import sys as _owner_sys
from pathlib import Path as _OwnerPath

_SOURCE_CONTEXT = _OwnerPath(__file__).resolve().parents[3] / "workflow/scripts/host/crispropendb.py"
_owner_sys.path.insert(0, str(_SOURCE_CONTEXT.parent))


import argparse
import ast
import json
import os
import re
import shutil
import sqlite3
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(_SOURCE_CONTEXT.resolve().parents[1]))
from control.identity import file_hash  # noqa: E402
from lib.fasta import sequence_lengths  # noqa: E402
from lib.states import COMPLETED, EMPTY_CANDIDATES, NO_HITS, write_status  # noqa: E402
from lib.tables import write_tsv  # noqa: E402

METHOD = "CrisprOpenDB"
SAFE_ID = re.compile(r"[A-Za-z0-9_.:-]+")
NO_HITS_LINE = "No hits found. Sorry!"
NO_HITS_HOST = "No hits found. Sorry"
UNRESOLVED_HOSTS = {"UNKNOWN", "Unknown"}
# What upstream CrisprOpenDB_HostID.py reads: "from ORGANISM ORG, SPACER_TABLE ST, SPACER_ARRAY_LENGTH SAL",
# with the columns it selects and joins on. The 2020-05-29 release defines SPACER_ARRAY_LENGTH as a view
# over SPACER_TABLE (and ORGANISM_SPACER as another view), so a table or a view is accepted.
REQUIRED_COLUMNS = {
    "ORGANISM": {"GENEBANK_ID", "ORGANISM_NAME", "SPECIES", "GENUS", "FAMILY", "TORDER"},
    "SPACER_TABLE": {
        "SPACER_ID",
        "GENEBANK_ID",
        "SPACER",
        "SPACER_LENGTH",
        "POSITION_INSIDE_LOCUS",
        "NUMERO_LOCUS",
    },
    "SPACER_ARRAY_LENGTH": {"GENEBANK_ID", "NUMERO_LOCUS", "COUNT_SPACER"},
}
SOURCE_FILES = ("CrisprOpenDB/CrisprOpenDB_HostID.py", "CrisprOpenDB/SpacersDB/CrisprOpenDB.py")
SQLITE_LINK = Path("CrisprOpenDB/SpacersDB/CrisprOpenDB.sqlite")
FAILURE_PATTERN = re.compile(
    r"Traceback|Error:|BLAST.*error|No such file|Killed|bad_alloc|Segmentation fault",
    re.IGNORECASE,
)
FIELDS = [
    "virus_id",
    "host",
    "native_level",
    "host_rank",
    "method",
    "status",
    "evidence",
    "limitation",
]
LIMITATION = "not_infection;not_a_project_MAG_genome_link;levels_are_native_method_criteria"
RANK_LIMIT = "native level 4 does not distinguish family from order"


def _overlaps(first: Path, second: Path) -> bool:
    return first == second or first in second.parents or second in first.parents


def validate_queries(catalog: Path) -> dict[str, int]:
    """Query identifiers must be unique and safe for the native command line and output parsing."""
    lengths = sequence_lengths(catalog)
    unsafe = [name for name in lengths if not SAFE_ID.fullmatch(name)]
    if unsafe:
        raise ValueError(f"Unsafe query ID for native CrisprOpenDB: {unsafe[0]!r}")
    return lengths


def source_files(cli: Path) -> list[Path]:
    """The three upstream files whose bytes define the executed tool (recorded in the provenance)."""
    files = [cli] + [cli.parent / relative for relative in SOURCE_FILES]
    if any(not item.is_file() for item in files):
        raise ValueError("CrisprOpenDB CLI source checkout is incomplete")
    return files


def check_sqlite(sqlite_path: Path) -> None:
    """Read-only compatibility check; never creates or upgrades the database."""
    uri = sqlite_path.as_uri() + "?mode=ro"
    try:
        with sqlite3.connect(uri, uri=True) as connection:
            rows = connection.execute("SELECT name FROM sqlite_master WHERE type IN ('table', 'view')")
            names = {row[0].upper() for row in rows}
            missing = sorted(set(REQUIRED_COLUMNS) - names)
            if missing:
                raise ValueError(
                    "CrisprOpenDB SQLite schema is missing required tables or views: " + ", ".join(missing)
                )
            for name, required in REQUIRED_COLUMNS.items():
                # table_info also lists a view's columns (and fails if the view's own tables are missing).
                columns = {row[1].upper() for row in connection.execute(f'PRAGMA table_info("{name}")')}
                absent = sorted(required - columns)
                if absent:
                    raise ValueError(
                        f"CrisprOpenDB SQLite {name} lacks columns the upstream host query reads: "
                        + ", ".join(absent)
                    )
    except sqlite3.Error as exc:
        raise ValueError(f"CrisprOpenDB SQLite database cannot be read: {exc}") from exc


def checkout_state(root: Path) -> dict[str, str]:
    """Every checkout file and its hash, skipping ``.git`` and Python caches like the source identity."""
    files = {}
    for path in sorted(root.rglob("*")):
        relative = path.relative_to(root)
        if {"__pycache__", ".git"} & set(relative.parts) or path.suffix == ".pyc":
            continue
        if path.is_symlink():
            files[str(relative)] = "symlink:" + os.readlink(path)
        elif path.is_file():
            files[str(relative)] = file_hash(path)
    return files


def checkout_changes(before: dict[str, str], after: dict[str, str]) -> list[str]:
    created = sorted(set(after) - set(before))
    removed = sorted(set(before) - set(after))
    changed = sorted(name for name in set(before) & set(after) if before[name] != after[name])
    groups = (("created", created), ("changed", changed), ("removed", removed))
    return [f"{label}: {', '.join(names)}" for label, names in groups if names]


def copy_sources(work: Path, root: Path, names: list[str]) -> None:
    """Copy the checkout's Python files into the workspace, keeping relative paths.

    An identical copy from an earlier attempt is kept; a different one is replaced, and a Python file left by
    an earlier checkout is removed, so the code that runs is always the checkout's current code. A link or a
    directory where a copy belongs is refused: writing through it could reach the checkout.
    """
    wanted = set(names)
    for path in sorted(work.rglob("*.py")):
        relative = path.relative_to(work)
        if "__pycache__" in relative.parts or str(relative) in wanted:
            continue
        if path.is_symlink() or not path.is_file():
            raise ValueError(f"Refuse to replace {path} in the CrisprOpenDB workspace: not a file copy")
        path.unlink()
        print(f"Removed stale workspace copy {relative} (not in the checkout)")
    for name in names:
        source, target = root / name, work / name
        if target.is_symlink() or (target.exists() and not target.is_file()):
            raise ValueError(f"Refuse to replace {target} in the CrisprOpenDB workspace: not a file copy")
        data = source.read_bytes()
        if target.is_file():
            if target.read_bytes() == data:
                continue
            print(f"Replaced stale workspace copy {name}")
        target.parent.mkdir(parents=True, exist_ok=True)
        partial = target.with_name(target.name + ".partial")
        partial.write_bytes(data)
        os.replace(partial, target)


def prepare_workspace(work: Path, sqlite_path: Path, cli: Path, copies: list[str]) -> None:
    """Create the isolated directory with the database link and a copy of the checkout's Python files.

    The copy keeps the checkout's layout, so ``CrisprOpenDB/SpacersDB/CrisprOpenDB.sqlite`` relative to the
    working directory and relative to the copied ``CrisprOpenDB_HostID.py`` are both the link.
    """
    if _overlaps(work, cli.parent) or work in sqlite_path.parents or sqlite_path.parent in work.parents:
        raise ValueError("CrisprOpenDB workspace must not overlap the source or database")
    link = work / SQLITE_LINK
    link.parent.mkdir(parents=True, exist_ok=True)
    if link.is_symlink():
        if link.resolve() != sqlite_path:
            raise ValueError("Workspace SQLite link belongs to another database")
    elif link.exists():
        raise ValueError("Refuse to replace an existing workspace SQLite file")
    else:
        link.symlink_to(sqlite_path)
    copy_sources(work, cli.parent, copies)


def run_native(args: argparse.Namespace, cli: Path, catalog: Path, blast_db: Path, work: Path) -> int:
    command = [
        sys.executable,
        str(cli),
        "-i",
        str(catalog),
        "-n",
        str(args.threads),
        "-m",
        str(args.mismatches),
        "-a",
        "blast",
        "-b",
        str(blast_db),
    ]
    with open(args.stdout, "w", encoding="utf-8") as out, open(args.stderr, "w", encoding="utf-8") as err:
        # Bytecode checks only the source's size and whole-second mtime: a same-size edit within a second of
        # the previous copy would run the old code, so no bytecode is written and none is kept.
        for cache in work.rglob("__pycache__"):
            shutil.rmtree(cache)
        env = {**os.environ, "PYTHONDONTWRITEBYTECODE": "1"}
        completed = subprocess.run(command, cwd=work, stdout=out, stderr=err, env=env, check=False)
    return completed.returncode


def write_provenance(path: Path, record: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def run(args: argparse.Namespace) -> None:
    """Prepare and execute the native tool; an empty catalog is recorded without invoking it."""
    if args.mismatches < 0 or args.threads < 1:
        raise ValueError("mismatches must be non-negative and threads positive")
    catalog = Path(args.catalog).resolve(strict=True)
    queries = validate_queries(catalog)
    record = {"query_sha256": file_hash(catalog), "queries": len(queries), "invoked": False}
    for stream in (args.stdout, args.stderr):
        Path(stream).parent.mkdir(parents=True, exist_ok=True)
        Path(stream).write_text("", encoding="utf-8")
    if not queries:
        write_provenance(Path(args.provenance), record)
        return
    cli = Path(args.cli).resolve(strict=True)
    sqlite_path = Path(args.sqlite).resolve(strict=True)
    sources = source_files(cli)
    check_sqlite(sqlite_path)
    work = Path(args.work).resolve()
    checkout = cli.parent
    before = checkout_state(checkout)
    copies = sorted(
        {name for name in before if name.endswith(".py")}
        | {str(item.relative_to(checkout)) for item in sources}
    )
    prepare_workspace(work, sqlite_path, cli, copies)
    code = run_native(args, work / cli.name, catalog, Path(args.blast_db).resolve(), work)
    changes = checkout_changes(before, checkout_state(checkout))
    if changes:
        raise RuntimeError(
            f"CrisprOpenDB changed its source checkout {checkout} during the run (exit status {code}; "
            + "; ".join(changes)
            + "). Its output is not used. NEXT: the checkout is part of the run's source identity; "
            "restore it (remove created files, recover changed or removed ones), then find out which code "
            "wrote there."
        )
    record.update(
        invoked=True,
        exit_code=code,
        mismatches=args.mismatches,
        aligner="blast",
        sqlite={"path": str(sqlite_path), "sha256": file_hash(sqlite_path)},
        source_files=[{"path": str(item), "sha256": file_hash(item)} for item in sources],
        workspace=str(work),
        workspace_copy={"root": str(work), "files": copies},
    )
    write_provenance(Path(args.provenance), record)
    if code != 0:
        tail = Path(args.stderr).read_text(encoding="utf-8")[-2000:]
        raise RuntimeError(f"CrisprOpenDB exited with status {code}: {tail}")


def read_lines(stdout: Path, stderr: Path) -> tuple[list[str], bool]:
    """Non-empty stdout lines and whether the tool reported no match; failed output raises."""
    lines = [item.strip() for item in stdout.read_text(encoding="utf-8").splitlines() if item.strip()]
    errors = stderr.read_text(encoding="utf-8")
    no_hits = lines == [NO_HITS_LINE]
    if not lines or (no_hits and errors.strip()) or FAILURE_PATTERN.search(errors):
        raise ValueError("Missing or failed CrisprOpenDB output; cannot declare zero predictions")
    return lines, no_hits


def parse_prediction(line: str, queries: dict[str, int], seen: set[str]) -> tuple[str, str, int | None]:
    try:
        item = ast.literal_eval(line)
    except (ValueError, SyntaxError) as exc:
        raise ValueError(f"Unexpected CrisprOpenDB stdout: {line}") from exc
    if not isinstance(item, tuple) or len(item) != 3:
        raise ValueError("Invalid native CrisprOpenDB prediction tuple")
    virus, host, level = item
    if not isinstance(virus, str) or virus not in queries or virus in seen:
        raise ValueError("Unknown or duplicate CrisprOpenDB query")
    if not isinstance(host, str) or not host:
        raise ValueError("Invalid CrisprOpenDB host")
    if level is None:
        if host != NO_HITS_HOST:
            raise ValueError("Invalid no-hit tuple")
    elif type(level) is not int or level not in (1, 2, 3, 4):
        raise ValueError("Invalid CrisprOpenDB native level")
    return virus, host, level


def evidence_row(virus: str, prediction: tuple[str, int | None] | None) -> dict[str, object]:
    host, level = prediction if prediction else ("", None)
    supported = level is not None and host not in UNRESOLVED_HOSTS
    if level is not None:
        status = "predicted" if supported else "unresolved_host"
    else:
        status = "no_spacer_match_at_threshold" if prediction else "no_alignment_hit_reported"
    rank = ""
    if supported:
        rank = "genus" if level in (1, 2, 3) else "family_or_order_unresolved"
    return {
        "virus_id": virus,
        "host": host if level is not None else "",
        "native_level": level if level is not None else "",
        "host_rank": rank,
        "method": METHOD,
        "status": status,
        "evidence": "database_spacer_based_host_prediction" if supported else "no_supported_host",
        "limitation": LIMITATION,
    }


def check_provenance(provenance: Path, catalog: Path, queries: dict[str, int]) -> bool:
    """Return whether the native tool ran; the record must describe this catalog."""
    record = json.loads(provenance.read_text(encoding="utf-8"))
    if record["query_sha256"] != file_hash(catalog):
        raise ValueError("Native CrisprOpenDB output was produced for a different catalog")
    if record["invoked"] and record["exit_code"] != 0:
        raise ValueError("Native CrisprOpenDB run did not exit cleanly")
    if record["invoked"] != bool(queries):
        raise ValueError("Native CrisprOpenDB invocation does not match the catalog contents")
    return bool(record["invoked"])


def parse(args: argparse.Namespace) -> None:
    catalog = Path(args.catalog)
    queries = validate_queries(catalog)
    if not check_provenance(Path(args.provenance), catalog, queries):
        write_tsv(args.evidence, [], FIELDS)
        write_status(args.status, EMPTY_CANDIDATES, queries=0, predicted=0, method=METHOD)
        return
    lines, no_hits = read_lines(Path(args.stdout), Path(args.stderr))
    predictions: dict[str, tuple[str, int | None]] = {}
    for line in [] if no_hits else lines:
        virus, host, level = parse_prediction(line, queries, set(predictions))
        predictions[virus] = (host, level)
    rows = [evidence_row(virus, predictions.get(virus)) for virus in queries]
    write_tsv(args.evidence, rows, FIELDS)
    predicted = sum(row["status"] == "predicted" for row in rows)
    write_status(
        args.status,
        COMPLETED if predicted else NO_HITS,
        queries=len(queries),
        predicted=predicted,
        method=METHOD,
        rank_limit=RANK_LIMIT,
        stdout_sha256=file_hash(args.stdout),
        stderr_sha256=file_hash(args.stderr),
        interpretation="independent host evidence; not infection or MAG-specific linkage",
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    runner = commands.add_parser("run")
    runner.add_argument("--catalog", required=True)
    runner.add_argument("--cli", required=True)
    runner.add_argument("--sqlite", required=True)
    runner.add_argument("--blast-db", required=True)
    runner.add_argument("--work", required=True)
    runner.add_argument("--mismatches", required=True, type=int)
    runner.add_argument("--threads", required=True, type=int)
    runner.add_argument("--stdout", required=True)
    runner.add_argument("--stderr", required=True)
    runner.add_argument("--provenance", required=True)
    parser_ = commands.add_parser("parse")
    parser_.add_argument("--catalog", required=True)
    parser_.add_argument("--stdout", required=True)
    parser_.add_argument("--stderr", required=True)
    parser_.add_argument("--provenance", required=True)
    parser_.add_argument("--evidence", required=True)
    parser_.add_argument("--status", required=True)
    return parser


def main() -> None:
    args = build_parser().parse_args()
    {"run": run, "parse": parse}[args.command](args)


if __name__ == "__main__":
    main()
