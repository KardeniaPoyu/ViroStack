#!/usr/bin/env python3
"""iPHoP adapters with explicit query identity and non-mutating custom databases."""

from __future__ import annotations

import sys as _owner_sys
from pathlib import Path as _OwnerPath

_SOURCE_CONTEXT = _OwnerPath(__file__).resolve().parents[3] / "workflow/scripts/host/iphop.py"
_owner_sys.path.insert(0, str(_SOURCE_CONTEXT.parent))

import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import time

sys.path.insert(0, str(_SOURCE_CONTEXT.resolve().parents[1] / "mag"))
from fasta_qc import validate
from lib.fasta import fasta_records, tool_input

# Assumption (no iPHoP source was available to check): iPHoP's Host_Genomes.tsv names GTDB
# genomes by the GTDB-prefixed accession that GTDB-Tk uses for tree leaves (GB_GCA_…, RS_GCF_…).
# Rows named otherwise (GEM, IMG and other non-GTDB genomes) are "other" rows.
GTDB_ACCESSION = re.compile(r"^(GB|RS)_GC[AF]_\d+\.\d+$")
DROPPED_EXAMPLES = 20


def digest(path):
    hasher = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            hasher.update(chunk)
    return hasher.hexdigest()


def write(path, **record):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps({"schema_version": 1, **record}, indent=2) + "\n")


def validate_tree_manifest(genomes, trees, manifest, database_manifest):
    record = json.loads(Path(manifest).read_text())
    if record.get("schema_version") != 1 or not record.get("gtdb_release"):
        raise ValueError("A versioned host-tree manifest with gtdb_release is required")
    if record.get("database_manifest_sha256") != digest(database_manifest):
        raise ValueError("Host trees refer to another iPHoP base database identity")
    genomes = Path(genomes)
    trees = Path(trees).resolve()
    files = sorted(p for p in genomes.iterdir() if p.suffix in {".fa", ".fna", ".fasta"})
    if not files or len({p.stem for p in files}) != len(files):
        raise ValueError("Custom-host genomes must have unique basenames")
    observed = {p.name: digest(p) for p in files}
    if record.get("genomes") != observed:
        raise ValueError("Host-tree genome identities do not match current input genomes")
    declared = record.get("trees")
    if not isinstance(declared, dict) or not declared:
        raise ValueError("Host-tree manifest must identify actual decorated tree files")
    for relative, expected in declared.items():
        path = (trees / relative).resolve()
        if trees not in path.parents or not path.name.endswith(".decorated.tree"):
            raise ValueError("Invalid or escaping decorated-tree path")
        if digest(path) != expected:
            raise ValueError("Host tree changed: " + relative)
    return files, record


def _quoted(text, start):
    """Read a quoted Newick label starting at text[start]; a doubled quote is a literal quote."""
    quote, parts, i = text[start], [], start + 1
    while True:
        end = text.find(quote, i)
        if end < 0:
            raise ValueError("Unterminated quoted label in Newick tree")
        parts.append(text[i:end])
        if text.startswith(quote * 2, end):
            parts.append(quote)
            i = end + 2
        else:
            return "".join(parts), end + 1


def tree_leaves(path):
    """Leaf labels of a Newick file. A label that directly follows ')' names an internal node
    (GTDB-Tk decorated trees put support and taxonomy there) and is not a leaf; branch lengths
    after ':' and [comments] are skipped."""
    text = Path(path).read_text()
    leaves, i, internal = set(), 0, False
    while i < len(text):
        char = text[i]
        if char in "(,;":
            internal, i = False, i + 1
        elif char == ")":
            internal, i = True, i + 1
        elif char == "[":
            end = text.find("]", i)
            if end < 0:
                raise ValueError("Unterminated comment in Newick tree: " + str(path))
            i = end + 1
        elif char == ":":
            i += 1
            while i < len(text) and text[i] not in "(),;[":
                i += 1
        elif char.isspace():
            i += 1
        else:
            if char in "'\"":
                label, i = _quoted(text, i)
            else:
                end = i
                while end < len(text) and text[end] not in "()[],:;'\"" and not text[end].isspace():
                    end += 1
                label, i = text[i:end], end
            if not internal and label:
                leaves.add(label)
    return leaves


def host_genome_ids(path, error):
    """The Genome column of an iPHoP db_infos/Host_Genomes.tsv, one entry per row."""
    with open(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or "Genome" not in reader.fieldnames:
            raise ValueError(error)
        return [row["Genome"] for row in reader]


def base_host_rows(database):
    path = Path(database) / "db_infos/Host_Genomes.tsv"
    try:
        return host_genome_ids(path, f"Base iPHoP host table has no Genome column: {path}")
    except (OSError, UnicodeDecodeError, csv.Error) as error:
        raise ValueError(
            f"Cannot audit base iPHoP hosts: {path} is missing or unreadable ({error})"
        ) from error


def audit_base_hosts(base, leaves, custom):
    """What add_to_db kept of the base host table. iPHoP rewrites Host_Genomes.tsv for the custom
    database and silently keeps only base rows found in the supplied trees, so GTDB hosts missing
    from trees of another GTDB release disappear, and non-GTDB base genomes are never carried over.
    'Absent from trees' is predicted from the Genome column before the run; 'dropped' is what iPHoP
    actually wrote, and is the figure to trust if the two differ."""
    kept = set(custom)
    gtdb = [genome for genome in base if GTDB_ACCESSION.match(genome)]
    other = [genome for genome in base if not GTDB_ACCESSION.match(genome)]
    gtdb_dropped = [genome for genome in gtdb if genome not in kept]
    other_dropped = [genome for genome in other if genome not in kept]
    return {
        "base_rows": len(base),
        "base_gtdb_rows": len(gtdb),
        "base_other_rows": len(other),
        "tree_leaves": len(leaves),
        "gtdb_rows_absent_from_trees": sum(genome not in leaves for genome in gtdb),
        "gtdb_rows_kept": len(gtdb) - len(gtdb_dropped),
        "gtdb_rows_dropped": len(gtdb_dropped),
        "other_rows_kept": len(other) - len(other_dropped),
        "other_rows_dropped": len(other_dropped),
        "gtdb_dropped_examples": sorted(set(gtdb_dropped))[:DROPPED_EXAMPLES],
        "gtdb_accession_pattern": GTDB_ACCESSION.pattern,
        "interpretation": "Non-GTDB base rows are expected to drop: a custom database holds GTDB genomes "
        "from the supplied trees plus the added genomes. Dropped GTDB rows usually mean trees from "
        "a different GTDB release than the base database's.",
    }


def build_custom(args):
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    files, evidence = validate_tree_manifest(
        args.genomes, args.trees, args.tree_manifest, args.database_manifest
    )
    inputs = out / "input_genomes"
    inputs.mkdir(exist_ok=True)
    for path in files:
        validate(path, out / "input_qc" / f"{path.stem}.tsv")
        target = inputs / (path.stem + ".fna")
        if target.exists() and digest(target) != digest(path):
            raise ValueError("Custom-host input changed within an existing run")
        if not target.exists():
            shutil.copyfile(path, target)
    base = base_host_rows(args.database)
    trees = Path(args.trees)
    leaves = set().union(*(tree_leaves(trees / relative) for relative in evidence["trees"]))
    database = out / "database"
    subprocess.run(
        [
            "iphop",
            "add_to_db",
            "--fna_dir",
            str(inputs),
            "--gtdb_dir",
            args.trees,
            "--db_dir",
            args.database,
            "--out_dir",
            str(database),
            "--num_threads",
            str(args.threads),
        ],
        check=True,
    )
    members = database / "db_infos/Host_Genomes.tsv"
    if not (database / "db").is_dir() or not members.is_file():
        raise ValueError("iPHoP did not produce a valid custom database layout")
    custom = host_genome_ids(members, "Unexpected custom database Host_Genomes schema")
    included = set(custom)
    base_hosts = audit_base_hosts(base, leaves, custom)
    print(
        f"iPHoP custom database kept {base_hosts['gtdb_rows_kept'] + base_hosts['other_rows_kept']} of "
        f"{base_hosts['base_rows']} base host rows: dropped {base_hosts['gtdb_rows_dropped']} of "
        f"{base_hosts['base_gtdb_rows']} GTDB-accession rows ({base_hosts['gtdb_rows_absent_from_trees']} "
        f"absent from the supplied trees) and {base_hosts['other_rows_dropped']} of "
        f"{base_hosts['base_other_rows']} other rows (expected: non-GTDB base genomes are not carried over)",
        file=sys.stderr,
    )
    write(
        out / "custom_database.json",
        status="completed",
        database=str(database),
        base_database_manifest_sha256=digest(args.database_manifest),
        tree_manifest_sha256=digest(args.tree_manifest),
        gtdb_release=evidence["gtdb_release"],
        genomes=[
            {
                "id": p.stem,
                "sha256": digest(p),
                "membership": "included" if p.stem in included else "excluded_by_native_iphop",
            }
            for p in files
        ],
        base_hosts=base_hosts,
        interpretation="Custom and default database predictions are separate evidence, not additive confidence.",
    )


def predict(args):
    query = Path(args.query)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    if not query.is_file():
        raise ValueError("Missing viral query FASTA")
    if not validate(query, out / "query_qc.tsv", allow_empty=True):
        (out / "native").mkdir(exist_ok=True)
        write(out / "predictions.json", status="no_viral_sequences", query_sha256=digest(query), files=[])
        return
    plain = tool_input(query, out / "query.fna")
    database = args.database
    if args.custom_record:
        record = json.loads(Path(args.custom_record).read_text())
        if record.get("status") != "completed":
            raise ValueError("Custom database has no successful construction record")
        database = record["database"]
    # iPHoP's own working files live outside the rule's outputs: Snakemake deletes the outputs of a
    # failed job, and that took a finished BLAST and WIsH with it. iPHoP skips the steps it finds done.
    work = Path(args.work) if getattr(args, "work", None) else out.with_name(out.name + "-work")
    batches = split_query(plain, query, database, work)
    groups = thread_groups(args.threads)
    shared = shared_removal_database(batches, database, work, groups)
    run_batches(batches, shared["database"], work, groups)
    native = out / "native"
    files = []
    for name in TABLES:
        path = native / name
        merge_tables([work / "native" / b / name for b in batches], path)
        files.append({"path": str(path), "sha256": digest(path)})
    for name in EVIDENCE:
        parts = [work / "native" / b / name for b in batches]
        if all(p.is_file() for p in parts):
            merge_tables(parts, native / name)
    write(
        out / "predictions.json",
        status="completed",
        query_sha256=digest(query),
        files=files,
        batches={
            "count": len(batches),
            "sequences_per_batch": BATCH_SIZE,
            "concurrent_iphop_threads": groups,
            "wish_workers_per_iphop": [min(t, WISH_WORKERS) for t in groups],
            "work": str(work),
        },
        blast_removal_list=shared["record"],
        evidence="computational_host_prediction;not_experimental_infection",
    )


# The query is cut with `iphop split` (its default 1000 sequences per batch; iPHoP's help suggests
# splitting inputs above about 10k sequences) and the batches run side by side on one allocation:
# 16 threads each, the remainder as a last smaller one (56 threads: 16, 16, 16 and 8).
BATCH_SIZE = 1000
GROUP_THREADS = 16
# WIsH workers per iPHoP (--max_thread_wish; iPHoP's default is all its threads). Each worker holds
# one host-model batch of 2 to 6 GB. One iPHoP with 56 WIsH workers on a 251 GB node peaked at
# 210 GB and stalled for good (run 002, 2026-11-29); MP75 earlier ran WIsH with 16 workers to the end.
WISH_WORKERS = 8
POLL_SECONDS = 10
TABLES = ("Host_prediction_to_genus_m90.tsv", "Host_prediction_to_genome_m90.tsv")
EVIDENCE = ("Wdir/wishparsed.csv", "Wdir/rafahparsed.csv")


def thread_groups(threads, size=GROUP_THREADS):
    if threads < 1:
        raise ValueError("iPHoP needs at least one thread")
    return [size] * (threads // size) + ([threads % size] if threads % size else [])


def fasta_ids(path):
    return [identifier for identifier, _, _ in fasta_records(path)]


def split_query(plain, query, database, work):
    """Batch FASTA names, split once per query and database; a later attempt reuses the batches."""
    identity = {"query_sha256": digest(query), "database": str(database), "sequences_per_batch": BATCH_SIZE}
    record = work / "split.json"
    if record.is_file():
        saved = json.loads(record.read_text())
        if {k: saved.get(k) for k in identity} != identity:
            raise ValueError(
                f"iPHoP work directory {work} belongs to another query or database; "
                "move it away to start over"
            )
        return saved["batches"]
    work.mkdir(parents=True, exist_ok=True)
    staged = work / "split.tmp"
    for old in (staged, work / "batches"):
        if old.exists():
            shutil.rmtree(old)  # split output without split.json is incomplete
    staged.mkdir()
    subprocess.run(
        [
            "iphop",
            "split",
            "--input_file",
            str(plain),
            "--split_dir",
            str(staged),
            "--n_seq",
            str(BATCH_SIZE),
        ],
        check=True,
    )
    names = sorted(p.stem for p in staged.glob("batch_*.fna"))
    ids = [i for name in names for i in fasta_ids(staged / f"{name}.fna")]
    expected = fasta_ids(plain)
    if not names or sorted(ids) != sorted(expected) or len(set(ids)) != len(ids):
        raise ValueError("iphop split batches do not hold each query sequence exactly once")
    staged.rename(work / "batches")
    write(record, **identity, batches=names, sequences=len(expected))
    return names


def check_ids_survive_cleaning(path):
    """iPHoP renames duplicate ids and ids with a slash before it runs blastn on its cleaned copy;
    the wrapper runs blastn on the batch file itself, so their names must already be final."""
    for identifier, _, sequence in fasta_records(path):
        if "/" in identifier or "\\" in identifier or not sequence:
            raise ValueError(
                f"iPHoP would rename or drop query {identifier!r} (slash in the id or empty sequence); "
                "fix the catalog ids before host prediction"
            )


# iPHoP's genome BLAST, the exact command of iPHoP 1.4.2 blast_genomes.run_blast.
BLAST_OPTIONS = (
    "-task", "megablast", "-evalue", "1e-3", "-outfmt", "6 std qlen slen nident positive",
    "-max_target_seqs", "25000", "-perc_identity", "80",
)  # fmt: skip
REMOVAL_LIST = "List_contigs_removed_blast.tsv"
VIRAL_TARGET_COVER = 50


def blast_file(work, batch):
    return work / "native" / batch / "Wdir" / "blastgenomes.tsv"


def run_blasts(batches, database, work, groups):
    """iPHoP's genome BLAST for every batch, before any batch predicts. iPHoP skips its own BLAST
    when Wdir/blastgenomes.tsv exists; the file appears only once blastn has finished."""
    genomes = str(Path(database) / "db" / "Host_Genomes" / "Host_Genomes")

    def start(batch, threads):
        out = blast_file(work, batch)
        out.parent.mkdir(parents=True, exist_ok=True)
        query = work / "batches" / f"{batch}.fna"
        check_ids_survive_cleaning(query)
        command = ["blastn", "-query", str(query), "-db", genomes, "-out", str(out) + ".tmp",
                   "-num_threads", str(threads), *BLAST_OPTIONS]  # fmt: skip
        out.with_name(out.name + ".cmd").write_text(shlex.join(command) + "\n")
        return command

    def finish(batch):
        staged = Path(str(blast_file(work, batch)) + ".tmp")
        if not staged.is_file():
            return ["blastgenomes.tsv"]
        staged.replace(blast_file(work, batch))
        return []

    pending = [b for b in batches if not blast_file(work, b).is_file()]
    run_in_groups(pending, groups, work, "blastn", start, finish)


def iphop_utility():
    """iPHoP's own utility module. This script is named iphop.py too, and Python puts the script's
    folder first on the import path, so the search skips that folder."""
    import importlib

    # This module is also reached through the compatibility entry of the same name, whose folder the
    # header above puts on the path, so both folders are skipped.
    here = {Path(__file__).resolve().parent, _SOURCE_CONTEXT.parent.resolve()}
    saved = list(sys.path)
    sys.path[:] = [p for p in sys.path if Path(p or ".").resolve() not in here]
    try:
        if not hasattr(sys.modules.get("iphop"), "__path__"):
            sys.modules.pop("iphop", None)  # this script, if it was imported under that name
        return importlib.import_module("iphop.modules.utility")
    finally:
        sys.path[:] = saved


def viral_contigs(path):
    """Host contigs that one query covers by 50 % or more, by iPHoP's own add_local_viral rule and
    parser: iPHoP drops such a contig for every query, as probably viral."""
    import logging

    utility = iphop_utility()
    found = set()
    if not path.stat().st_size:
        return found
    logger = logging.getLogger("iphop-shared-removal")
    with open(path) as handle:
        for alns in utility.yield_alignment_blocks(handle):
            name = alns[0]["tname"]
            if name in found or name.endswith("|keep"):
                continue
            if utility.compute_cov_and_ani(alns, logger)[1] >= VIRAL_TARGET_COVER:
                found.add(name)
    return found


def shared_removal_database(batches, database, work, groups):
    """A database view whose BLAST removal list also holds the contigs any query of any batch covers
    by half or more. iPHoP builds that list from its whole input (add_local_viral), so without it a
    batch would keep contigs another batch's queries mark as viral, and batching would change
    predictions. Everything else in the view links to the database itself."""
    run_blasts(batches, database, work, groups)
    source = Path(database)
    base = source / "db_infos" / REMOVAL_LIST
    if not base.is_file():
        raise ValueError(f"iPHoP database has no {REMOVAL_LIST}: {base}")
    listed = set(base.read_text().split())
    added = sorted(set().union(*(viral_contigs(blast_file(work, b)) for b in batches)) - listed)
    view = work / "database"
    staged = work / "database.tmp"
    if staged.exists():
        shutil.rmtree(staged)
    (staged / "db_infos").mkdir(parents=True)
    for entry in source.iterdir():
        if entry.name != "db_infos":
            (staged / entry.name).symlink_to(entry.resolve())
    for entry in (source / "db_infos").iterdir():
        if entry.name != REMOVAL_LIST:
            (staged / "db_infos" / entry.name).symlink_to(entry.resolve())
    removal = staged / "db_infos" / REMOVAL_LIST
    with open(removal, "w") as handle:
        handle.write(base.read_text().rstrip("\n") + "\n")
        handle.writelines(name + "\n" for name in added)
    if view.exists():
        shutil.rmtree(view)
    staged.rename(view)
    print(f"Shared BLAST removal list: {len(added)} contigs added from the batches", file=sys.stderr)
    return {
        "database": view,
        "record": {
            "rule": f"host contigs covered >= {VIRAL_TARGET_COVER}% by any query of any batch",
            "base_contigs": len(listed),
            "added_contigs": len(added),
            "sha256": digest(view / "db_infos" / REMOVAL_LIST),
        },
    }


def batch_done(work, batch):
    native = work / "native" / batch
    return (native / ".done").is_file() and all((native / t).is_file() for t in TABLES)


def run_in_groups(items, groups, work, label, start, finish):
    """Run one command per item, at most one per thread group at a time. start(item, threads) gives
    the command; finish(item) names missing outputs. A failure stops new launches."""
    pending = list(items)
    (work / "logs").mkdir(parents=True, exist_ok=True)
    free, running, failed = list(groups), {}, []
    while pending or running:
        while pending and free and not failed:
            threads, item = free.pop(0), pending.pop(0)
            command = start(item, threads)
            log = open(work / "logs" / f"{item}.{label}.log", "a")
            print(f"{item}: {label}: {threads} threads: {shlex.join(command)}", file=sys.stderr, flush=True)
            running[subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT)] = (item, threads, log)
        if not running:
            break
        time.sleep(POLL_SECONDS)
        for process in [p for p in running if p.poll() is not None]:
            item, threads, log = running.pop(process)
            log.close()
            free.append(threads)
            missing = [] if process.returncode else finish(item)
            if process.returncode or missing:
                failed.append(f"{item} {label} (exit {process.returncode}, missing {', '.join(missing)})")
            else:
                print(f"{item}: {label}: done", file=sys.stderr, flush=True)
    if failed:
        raise ValueError(
            "iPHoP failed for " + "; ".join(failed) + f". Logs: {work / 'logs'}. Finished batches and "
            "iPHoP's finished steps stay in the work directory and are reused by the next attempt."
        )


def run_batches(batches, database, work, groups):
    """iPHoP predict for the batches not yet done, at most one per thread group at a time."""

    def start(batch, threads):
        native = work / "native" / batch
        native.parent.mkdir(parents=True, exist_ok=True)
        return [
            "iphop", "predict",
            "--fa_file", str(work / "batches" / f"{batch}.fna"),
            "--db_dir", str(database),
            "--out_dir", str(native),
            "--num_threads", str(threads),
            "--max_thread_wish", str(min(threads, WISH_WORKERS)),
            "--no_qc", "--add_tsv_output",
        ]  # fmt: skip

    def finish(batch):
        native = work / "native" / batch
        missing = [t for t in TABLES if not (native / t).is_file() or not (native / t).stat().st_size]
        if not missing:
            (native / ".done").touch()
        return missing

    run_in_groups([b for b in batches if not batch_done(work, b)], groups, work, "predict", start, finish)


def merge_tables(parts, target):
    """Concatenate batch tables that share one header line; each query sits in exactly one batch."""
    target.parent.mkdir(parents=True, exist_ok=True)
    staged = target.with_name(target.name + ".tmp")
    header = None
    with open(staged, "w") as out:
        for part in parts:
            if not part.is_file() or not part.stat().st_size:
                raise ValueError("iPHoP did not produce required prediction table: " + str(part))
            with open(part) as handle:
                first = handle.readline()
                if header is None:
                    header = first
                    out.write(first)
                elif first != header:
                    raise ValueError(f"iPHoP batch tables have different columns: {part}")
                for line in handle:
                    out.write(line if line.endswith("\n") else line + "\n")
    staged.replace(target)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["custom", "predict"])
    p.add_argument("--out", required=True)
    p.add_argument("--database", required=True)
    p.add_argument("--query")
    p.add_argument("--custom-record")
    p.add_argument("--genomes")
    p.add_argument("--trees")
    p.add_argument("--tree-manifest")
    p.add_argument("--database-manifest")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--work", help="iPHoP working directory, kept when the job fails (predict)")
    args = p.parse_args()
    if args.action == "custom":
        if not all((args.genomes, args.trees, args.tree_manifest, args.database_manifest)):
            p.error("custom requires genomes, trees and both identity manifests")
        build_custom(args)
    else:
        if not args.query:
            p.error("predict requires --query")
        predict(args)


if __name__ == "__main__":
    main()
