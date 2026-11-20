"""Existing extension operations owned by this module."""

from __future__ import annotations

import csv
import hashlib
import tempfile
from pathlib import Path

from lib.extension_runtime import require, run, state


def protein_records(path):
    """Number of FASTA records in an existing protein file (0 for an empty file)."""
    with open(path, "rb") as handle:
        return sum(1 for line in handle if line.startswith(b">"))


def defense(args):
    """DefenseFinder per protein input; an input without protein records is not run and is listed as
    ``no_proteins``. With no protein at all, tables.json states ``no_candidates`` and lists no table."""
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    if args.target == "viruses":
        inputs = [("viruses", Path(args.input))]
    else:
        with open(args.input) as handle:
            records = list(csv.DictReader(handle, delimiter="\t"))
        ids = [r["genome_id"] for r in records]
        if not ids or len(ids) != len(set(ids)):
            raise ValueError("Defense protein manifest requires unique genome_id values")
        import re

        if any(not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", identifier) for identifier in ids):
            raise ValueError("Unsafe genome identifier in defense manifest")
        inputs = [(r["genome_id"], Path(r["proteins"])) for r in records]
        # Resolve relative manifest input paths against an explicit project root.
        inputs = [(name, path if path.is_absolute() else Path(args.project) / path) for name, path in inputs]
    with tempfile.TemporaryDirectory(prefix=".defense-", dir=out) as temp:
        stage = Path(temp)
        staged_native = stage / "native"
        staged_native.mkdir()
        published_native = out / ("native-" + stage.name.removeprefix(".defense-"))
        tables = []
        records = []
        for name, proteins in inputs:
            if not proteins.is_file():
                raise ValueError("Missing protein input: " + str(proteins))
            with proteins.open("rb") as handle:
                protein_sha256 = hashlib.file_digest(handle, "sha256").hexdigest()
            count = protein_records(proteins)
            records.append(
                {
                    "input_id": name,
                    "proteins": str(proteins),
                    "protein_records": count,
                    "protein_sha256": protein_sha256,
                    "state": "completed" if count else "no_proteins",
                }
            )
            if not count:
                continue
            native = staged_native / name
            argv = ["defense-finder", "run", "-o", native, "-w", args.threads, "--models-dir", args.database]
            if args.target == "viruses":
                argv += ["--db-type", "gembase"]
            if args.antidefense:
                argv += ["--antidefensefinder"]
            run([*argv, proteins])
            with proteins.open("rb") as handle:
                if hashlib.file_digest(handle, "sha256").hexdigest() != protein_sha256:
                    raise ValueError("DefenseFinder protein input changed while running: " + str(proteins))
            found = sorted(native.glob("*.tsv"))
            systems = [path for path in found if path.name.endswith("defense_finder_systems.tsv")]
            if len(systems) != 1 or any(path.is_symlink() or not path.is_file() for path in found):
                raise ValueError("DefenseFinder did not create one native systems table: " + str(native))
            require(systems[0])
            for path in found:
                with path.open("rb") as handle:
                    tables.append(
                        {
                            "input_id": name,
                            "path": str(published_native / path.relative_to(staged_native)),
                            "sha256": hashlib.file_digest(handle, "sha256").hexdigest(),
                        }
                    )
        state(
            stage / "tables.json",
            "completed" if tables else "no_candidates",
            tables=tables,
            inputs=records,
            native_dir=str(published_native) if tables else None,
            evidence="predicted_defense_system;not_experimental_activity",
        )
        if tables:
            staged_native.rename(published_native)
        (stage / "tables.json").replace(out / "tables.json")


EXTENSION_ACTIONS = ((5, "defense", "defense"),)
