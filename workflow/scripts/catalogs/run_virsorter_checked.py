#!/usr/bin/env python3
"""Invoke official VirSorter2 with a process-local, version-tested scheduler.

A per-workdir kernel lock prevents concurrent writers. Attempt identity binds
input, DB metadata, science flags, and installed tool code. Existing native
runs require explicit --adopt-existing; subsequent resume uses the same manifest.
This wrapper never retries arbitrary errors or marks missing outputs successful.

VirSorter2 runs with --use-conda-off: its rules use the tools of this (pinned)
environment. Without it VirSorter2 solves an unpinned environment from its own
envs/vs2.yaml into <db-dir>/conda_envs, which writes into the registered database.
VirSorter2 reads its parameter template from ~/.virsorter/template-config.yaml or,
failing that, writes one into its installed package. The wrapper gives it a
private HOME holding that template (the packaged template-config-original.yaml
plus DBDIR, as `virsorter config --init-source` writes it), so neither the shared
environment nor the user's home is written, and a user's own template cannot
change the parameters. The run fails if the database folder or the installed
package changed.
"""

from __future__ import annotations

import argparse
import csv
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

from snakemake526_checkpoint import PATCH_ID, install_fix


def sha256(path):
    result = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(4 * 1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def atomic_json(path, value):
    temp = path.with_name(path.name + ".tmp")
    temp.write_text(json.dumps(value, sort_keys=True, indent=2) + "\n")
    temp.replace(path)


def database_identity(root):
    """Metadata fingerprint without hashing hundreds of GB on every resume."""
    rows = []
    for name in ("hmm", "group", "rbs"):
        folder = root / name
        if not folder.is_dir():
            raise ValueError(f"Missing VirSorter2 DB component: {folder}")
        for path in sorted(folder.rglob("*")):
            if path.is_file():
                info = path.stat()
                rows.append(
                    [str(path.relative_to(root)), str(path.resolve()), info.st_size, info.st_mtime_ns]
                )
    if not rows:
        raise ValueError("Empty VirSorter2 database")
    return {
        "path": str(root.resolve()),
        "metadata_sha256": hashlib.sha256(json.dumps(rows).encode()).hexdigest(),
        "files": len(rows),
    }


# Executables VirSorter2's run rules call (prodigal, hmmsearch); with --use-conda-off they must be here.
RULE_TOOLS = ("prodigal", "hmmsearch")
# VirSorter2's classifiers (group/*/model) are scikit-learn 0.22.1 pickles; its vs2.yaml pins this version.
CLASSIFIER_SKLEARN = "0.22.1"


def tree_listing(root):
    """Every entry below root with type, size and mtime: a database folder must not change in a run."""
    rows = {}
    for folder, dirs, files in os.walk(root):
        for name in dirs + files:
            path = Path(folder) / name
            info = path.lstat()
            kind = "link" if path.is_symlink() else "dir" if path.is_dir() else "file"
            rows[str(path.relative_to(root))] = (
                kind,
                info.st_size if kind == "file" else 0,
                info.st_mtime_ns,
            )
    return rows


def listing_changes(before, after):
    changed = sorted(set(before) ^ set(after)) + sorted(
        name for name in set(before) & set(after) if before[name] != after[name]
    )
    return changed


def config_template(package, db_dir):
    """Text of ~/.virsorter/template-config.yaml for this database.

    Same content as `virsorter config --init-source --db-dir DB` writes: the packaged
    template-config-original.yaml with DBDIR added.
    """
    import yaml

    original_path = package / "template-config-original.yaml"
    original = original_path.read_text()
    parsed = yaml.safe_load(original)
    if not isinstance(parsed, dict) or "DBDIR" in parsed:
        raise RuntimeError(f"Unexpected VirSorter2 template: {original_path}")
    text = original + ("" if original.endswith("\n") else "\n") + f"DBDIR: {db_dir}\n"
    if yaml.safe_load(text) != dict(parsed, DBDIR=str(db_dir)):
        raise RuntimeError("Cannot write the VirSorter2 template for this database path")
    return text


def rule_tools():
    """Rule executables and the classifier library of this environment (VirSorter2 runs --use-conda-off)."""
    from importlib import metadata

    found = {}
    for tool in RULE_TOOLS:
        path = shutil.which(tool)
        if not path:
            raise RuntimeError(f"{tool} is not on PATH; VirSorter2 runs its rules in this environment")
        found[tool] = sha256(Path(path).resolve())
    try:
        sklearn = metadata.version("scikit-learn")
    except metadata.PackageNotFoundError as exc:
        raise RuntimeError("scikit-learn is not installed; VirSorter2's classifiers need it") from exc
    if sklearn != CLASSIFIER_SKLEARN:
        raise RuntimeError(
            f"scikit-learn {sklearn} cannot be used: VirSorter2's classifiers are scikit-learn "
            f"{CLASSIFIER_SKLEARN} pickles"
        )
    found["scikit-learn"] = sklearn
    return found


def read_table(path, required, key):
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or not set(required) <= set(reader.fieldnames):
            raise RuntimeError(f"Invalid native table schema: {path}")
        rows = {}
        for row in reader:
            if None in row or any(value is None for value in row.values()):
                raise RuntimeError(f"Malformed native table row: {path}")
            name = row[key]
            if not name or name in rows:
                raise RuntimeError(f"Empty/duplicate native identifier: {path}")
            rows[name] = row
    return rows


def read_fasta(path):
    sequences = {}
    name = None
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None and not sequences[name]:
                    raise RuntimeError(f"Empty FASTA sequence: {path}")
                fields = line[1:].split()
                if not fields or fields[0] in sequences:
                    raise RuntimeError(f"Empty/duplicate FASTA identifier: {path}")
                name = fields[0]
                sequences[name] = ""
            else:
                if name is None or set(line.upper()) - set("ACGTRYSWKMBDHVN"):
                    raise RuntimeError(f"Invalid nucleotide FASTA: {path}")
                sequences[name] += line.upper()
    if name is not None and not sequences[name]:
        raise RuntimeError(f"Empty FASTA sequence: {path}")
    return sequences


def check_outputs(workdir, prep_for_dramv):
    import math
    import re

    required = ["final-viral-score.tsv", "final-viral-combined.fa", "final-viral-boundary.tsv"]
    if prep_for_dramv:
        required += [
            "for-dramv/final-viral-combined-for-dramv.fa",
            "for-dramv/viral-affi-contigs-for-dramv.tab",
        ]
    for name in required:
        if not (workdir / name).is_file() or (workdir / name).is_symlink():
            raise RuntimeError(f"Native tool returned without regular required output: {name}")
    scores = read_table(
        workdir / "final-viral-score.tsv",
        {"seqname", "max_score", "max_score_group", "length", "hallmark", "viral", "cellular"},
        "seqname",
    )
    seqs = read_fasta(workdir / "final-viral-combined.fa")
    if set(seqs) != set(scores):
        raise RuntimeError("Native score / FASTA identifiers disagree")
    for row in scores.values():
        score = float(row["max_score"])
        # Official VS2 explicitly retains <2-gene sequences with hallmark
        # evidence but no classifier score; their max_score is literal NaN.
        short_hallmark = row["seqname"].endswith("||lt2gene") and float(row["hallmark"]) >= 1
        valid_score = (math.isfinite(score) and 0 <= score <= 1) or (math.isnan(score) and short_hallmark)
        length = float(row["length"])
        if not valid_score or not math.isfinite(length) or length <= 0:
            raise RuntimeError("Invalid native score or length")
    boundaries = read_table(
        workdir / "final-viral-boundary.tsv",
        {"seqname_new", "final_max_score", "final_max_score_group"},
        "seqname_new",
    )
    # Upstream boundary output omits short (<2 gene) sequences.
    expected_boundaries = {name for name in scores if not name.endswith("||lt2gene")}
    if not expected_boundaries <= set(boundaries) or not set(boundaries) <= set(scores):
        raise RuntimeError("Native boundary / prediction identifiers disagree")
    if prep_for_dramv:
        dram = read_fasta(workdir / "for-dramv/final-viral-combined-for-dramv.fa")
        normalized = {}
        for name in dram:
            if not re.search(r"-cat_[1-6]$", name):
                raise RuntimeError("Invalid DRAM-v FASTA category suffix")
            normalized[name.rsplit("-cat_", 1)[0]] = name
        expected = {name.replace("|", "_") for name in scores}
        if len(normalized) != len(dram) or set(normalized) != expected:
            raise RuntimeError("Native DRAM-v FASTA / score identifiers disagree")
        # Affiliation files can include pre-filter candidates. Validate native
        # record framing and gene counts, and require retained predictions.
        affiliation = {}
        active = None
        seen = 0
        expected_genes = 0
        with (workdir / "for-dramv/viral-affi-contigs-for-dramv.tab").open() as handle:
            for line in handle:
                line = line.rstrip("\n")
                if not line:
                    continue
                if line.startswith(">"):
                    if active is not None and seen != expected_genes:
                        raise RuntimeError("Truncated native affiliation record")
                    parts = line[1:].rsplit("|", 2)
                    if len(parts) != 3 or parts[2] not in {"c", "l"} or parts[0] in affiliation:
                        raise RuntimeError("Invalid affiliation record header")
                    active = parts[0]
                    expected_genes = int(parts[1])
                    if expected_genes < 0:
                        raise RuntimeError("Invalid affiliation gene count")
                    affiliation[active] = expected_genes
                    seen = 0
                else:
                    if active is None or not line.startswith(active + "__") or len(line.split("|")) < 2:
                        raise RuntimeError("Invalid affiliation gene row")
                    seen += 1
        if active is not None and seen != expected_genes:
            raise RuntimeError("Truncated native affiliation record")
        if not expected <= set(affiliation):
            raise RuntimeError("Missing native affiliation for retained predictions")
    return {
        name: {"sha256": sha256(workdir / name), "bytes": (workdir / name).stat().st_size}
        for name in required
    }


def official_command(executable, args):
    command = [
        str(executable),
        "run",
        "-w",
        str(args.workdir),
        "-i",
        str(args.input),
        "--min-length",
        str(args.min_length),
        "-j",
        str(args.jobs),
        "--db-dir",
        str(args.db_dir),
    ]
    if args.prep_for_dramv:
        command.append("--prep-for-dramv")
    if args.keep_original_seq:
        command.append("--keep-original-seq")
    # Rules use this pinned environment, never an environment solved into <db-dir>/conda_envs.
    command += ["--use-conda-off", "--verbose", "all"]
    return command


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--db-dir", type=Path, required=True)
    parser.add_argument("--jobs", type=int, required=True)
    parser.add_argument("--min-length", type=int, default=1500)
    parser.add_argument("--prep-for-dramv", action="store_true")
    parser.add_argument("--keep-original-seq", action="store_true")
    parser.add_argument(
        "--adopt-existing",
        action="store_true",
        help="Explicitly accept native cache provenance after operator audit",
    )
    args = parser.parse_args()
    if args.jobs < 1 or args.min_length < 0:
        parser.error("jobs must be positive; min-length must be nonnegative")
    # Official CLI builds a shell command without quoting paths internally.
    for path in (args.workdir, args.input, args.db_dir):
        if any(c.isspace() or c in "'\";|&$`<>\\(){}[]!*?" for c in str(path)):
            parser.error("Upstream VirSorter2 CLI does not safely support this path: " + str(path))
    if args.workdir.is_symlink():
        raise RuntimeError("Refusing symlink workdir")
    args.workdir = args.workdir.absolute()
    args.input = args.input.resolve(strict=True)
    args.db_dir = args.db_dir.resolve(strict=True)
    args.workdir.mkdir(parents=True, exist_ok=True)
    lockpath = args.workdir.parent / (args.workdir.name + ".checked.lock")
    with lockpath.open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        sys.dont_write_bytecode = True  # importing the tools must not write caches into the environment
        import snakemake
        import virsorter

        install_fix(snakemake)  # fail before touching state on unknown versions
        package = Path(virsorter.__file__).resolve().parent
        executable = shutil.which("virsorter")
        if not executable:
            raise RuntimeError("virsorter executable unavailable")
        # Bind the console entrypoint to this interpreter's imported package.
        with Path(executable).open() as stream:
            shebang = stream.readline().strip()
        if not shebang.startswith("#!") or Path(shebang[2:]).resolve() != Path(sys.executable).resolve():
            raise RuntimeError(
                "virsorter executable and wrapper interpreter belong to different environments"
            )
        command = official_command(executable, args)
        code_files = sorted(
            p
            for p in package.rglob("*")
            if p.is_file()
            and p.suffix in {".py", ".smk", ".yaml", ".yml", ".json"}
            and "__pycache__" not in p.parts
        )
        code_files.append(package / "Snakefile")
        template = config_template(package, args.db_dir)
        identity = {
            "input_sha256": sha256(args.input),
            "input": str(args.input),
            "database": database_identity(args.db_dir),
            "scheduler": snakemake.__version__,
            "compatibility": PATCH_ID,
            "tool_code": {str(p.relative_to(package)): sha256(p) for p in code_files},
            "executable_sha256": sha256(executable),
            "interpreter": str(Path(sys.executable).resolve()),
            # Rules run in this environment (--use-conda-off), with a private parameter template.
            "rule_environment": "wrapper_environment",
            "rule_tools": rule_tools(),
            "config_template_sha256": hashlib.sha256(template.encode()).hexdigest(),
            "parameters": {
                "min_length": args.min_length,
                "prep_for_dramv": args.prep_for_dramv,
                "keep_original_seq": args.keep_original_seq,
            },
        }
        state = args.workdir.parent / (args.workdir.name + ".checked-state")
        state.mkdir(exist_ok=True)
        manifest = state / "identity.json"
        if manifest.exists():
            if json.loads(manifest.read_text()) != identity:
                raise RuntimeError(
                    "Input/database/scientific parameters changed; use a new workdir, do not reuse native caches"
                )
        else:
            native_exists = any(args.workdir.iterdir())
            if native_exists and not args.adopt_existing:
                raise RuntimeError(
                    "Unverified legacy workdir: audit it and explicitly --adopt-existing, or use a new path"
                )
            atomic_json(manifest, identity)
            atomic_json(
                state / "adoption.json",
                {"legacy": native_exists, "operator_authorized": args.adopt_existing, "time": time.time()},
            )
        # Success from an earlier run cannot describe an ongoing failed attempt.
        success = state / "success.json"
        if success.exists():
            success.rename(state / ("success.previous." + str(time.time_ns()) + ".json"))
        compatibility_entry = Path(__file__).with_name("snakemake526_checkpoint.py").resolve()
        home = state / "home"
        (home / ".virsorter").mkdir(parents=True, exist_ok=True)
        (home / ".virsorter" / "template-config.yaml").write_text(template)
        database_before = tree_listing(args.db_dir)
        package_before = tree_listing(package)
        with tempfile.TemporaryDirectory(prefix="vs2-scheduler-") as folder:
            shim = Path(folder) / "snakemake"
            import shlex

            shim.write_text(
                "#!/bin/sh\nexec "
                + shlex.quote(sys.executable)
                + " "
                + shlex.quote(str(compatibility_entry))
                + ' "$@"\n'
            )
            shim.chmod(0o700)
            # No bytecode caches either: the installed package stays exactly as built.
            environment = dict(
                os.environ,
                PATH=folder + os.pathsep + os.environ.get("PATH", ""),
                HOME=str(home),
                PYTHONDONTWRITEBYTECODE="1",
            )
            atomic_json(
                state / "attempt.json",
                {
                    "argv": command,
                    "job": os.environ.get("SLURM_JOB_ID"),
                    "time": time.time(),
                    "state": "running",
                },
            )
            print("Official VirSorter2 + checked nested scheduler:", shlex.join(command), flush=True)
            try:
                subprocess.run(command, env=environment, check=True)
            finally:
                # Also after a failure: a changed database or installation must be reported.
                for where, root, before in (
                    ("database folder", args.db_dir, database_before),
                    ("installed VirSorter2 package", package, package_before),
                ):
                    changes = listing_changes(before, tree_listing(root))
                    if changes:
                        raise RuntimeError(
                            f"VirSorter2 changed its {where} {root}: " + ", ".join(changes[:10])
                        )
        outputs = check_outputs(args.workdir, args.prep_for_dramv)
        atomic_json(
            success,
            {
                "identity": identity,
                "outputs": outputs,
                "job": os.environ.get("SLURM_JOB_ID"),
                "completed": time.time(),
            },
        )
        print("VirSorter2 native outputs validated; completion receipt:", success, flush=True)


if __name__ == "__main__":
    main()
