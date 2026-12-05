"""Construct a candidate catalog and run the recorded BLAST/ANI clustering protocol.

With ``ani_method: unique_columns`` the per-pair audit table ``pair_ani_audit.tsv`` is a result next to
``clusters.tsv`` (decision B4-D3), and the clustering is tested against the order-sensitive pairs:
aniclust runs a second time on the ANI table with every such pair given its other outcome, and
``status.json`` (``pair_ani.order_sensitive_clustering``) says whether the vOTUs differ.
"""

from __future__ import annotations

import sys as _owner_sys
from pathlib import Path as _OwnerPath

_SOURCE_CONTEXT = _OwnerPath(__file__).resolve().parents[3] / "workflow/scripts/catalogs/build_catalog.py"
_owner_sys.path.insert(0, str(_SOURCE_CONTEXT.parent))

import argparse, hashlib, json, shutil, sys, tempfile
from pathlib import Path
from common import fasta, table, write_fasta, run, attempt, status, copy, sha
import membership
import pair_ani

# BLAST tabular fields of the catalog search, in output order: BLAST's `std` twelve, the two sequence
# lengths and the alignment trace-back (btop). The merged table carries these names as its header,
# and every reader finds its columns by name.
BLAST_FIELDS = (*pair_ani.STD_FIELDS, "qlen", "slen", "btop")
# The vendored CheckV anicalc reads `6 std qlen slen` by position; it gets exactly these columns.
CHECKV_ANICALC_FIELDS = (*pair_ani.STD_FIELDS, "qlen", "slen")
ANI_METHODS = ("unique_columns", "checkv_anicalc")


def collect(sample_files, unattributed=()):
    """Catalog input records: each sample's candidates in sample order, then the ``unattributed`` files.

    An unattributed file (``inputs.viral_candidates``) names no sample: it is read once, and its records
    have an empty ``sample_id`` and a ``joint_id`` without a sample prefix (audit V50).
    """
    records = []
    seen = set()
    sources = [*sorted(sample_files.items()), *(("", source) for source in unattributed)]
    for sample, source in sources:
        for original, description, sequence in fasta(source):
            digest = hashlib.sha256(sequence.encode()).hexdigest()
            base = f"{sample}__{original}__{digest[:16]}" if sample else f"{original}__{digest[:16]}"
            identifier = base
            number = 1
            while identifier in seen:
                number += 1
                identifier = f"{base}__copy{number}"
            seen.add(identifier)
            records.append(
                dict(
                    joint_id=identifier,
                    sample_id=sample,
                    original_id=original,
                    original_description=description,
                    length=len(sequence),
                    sequence_sha256=digest,
                    source_fasta=str(source),
                    sequence=sequence,
                )
            )
    return records


def collect_stage(samples, allseq, members, unattributed=()):
    records = collect(samples, unattributed)
    write_fasta(
        allseq,
        [
            (
                f"{r['joint_id']} "
                + (f"source={r['sample_id']} " if r["sample_id"] else "")
                + f"original={r['original_description']}",
                r["sequence"],
            )
            for r in records
        ],
    )
    fields = [
        "joint_id",
        "sample_id",
        "original_id",
        "original_description",
        "length",
        "sequence_sha256",
        "source_fasta",
    ]
    table(members, fields, [{k: r[k] for k in fields} for r in records])


def database_stage(allseq, directory, log):
    directory = Path(directory).resolve()
    work = attempt(directory)
    candidates_sha256 = sha(allseq)
    count = len(fasta(allseq))
    prefix = None
    if count:
        prefix = work / "database"
        run(["makeblastdb", "-in", allseq, "-dbtype", "nucl", "-out", prefix], log)
        for suffix in ("nhr", "nin", "nsq"):
            path = prefix.with_suffix(f".{suffix}")
            if not path.is_file() or not path.stat().st_size:
                raise ValueError(f"Missing BLAST index volume: {path}")
    if sha(allseq) != candidates_sha256:
        raise ValueError("Catalog candidates changed while building the BLAST index")
    result = work / "status.json"
    status(
        result,
        "completed" if count else "empty_candidates",
        candidate_count=count,
        candidates_sha256=candidates_sha256,
        database_prefix=str(prefix.relative_to(directory)) if prefix else None,
    )
    result.replace(directory / "status.json")


def shard_database(database, allseq):
    directory = Path(database).resolve()
    record_path = directory / "status.json"
    record = json.loads(record_path.read_text()) if record_path.is_file() else {}
    if "database_prefix" not in record:
        # Earlier standalone callers used a plain makeblastdb directory.
        return directory / "database", len(fasta(allseq))
    if record.get("candidates_sha256") != sha(allseq):
        raise ValueError("BLAST index was built from different catalog candidates")
    count = record["candidate_count"]
    relative = record["database_prefix"]
    if type(count) is int and count == 0 and relative is None:
        return None, 0
    if type(count) is not int or count < 1 or not isinstance(relative, str) or not relative:
        raise ValueError(f"Invalid catalog BLAST index record: {record_path}")
    prefix = directory / relative
    if not prefix.resolve().is_relative_to(directory.resolve()):
        raise ValueError(f"BLAST index prefix escapes the catalog database directory: {relative}")
    return prefix, count


def shard_stage(query, allseq, database, output, threads, log):
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    if not fasta(query):
        output.write_text("")
        return
    prefix, count = shard_database(database, allseq)
    if not count:
        raise ValueError("Nonempty query requires candidates")
    with tempfile.TemporaryDirectory(prefix=".blast-", dir=output.parent) as native:
        result = Path(native) / output.name
        run(
            [
                "blastn",
                "-task",
                "megablast",
                "-query",
                query,
                "-db",
                prefix,
                "-outfmt",
                "6 " + " ".join(BLAST_FIELDS),
                "-max_target_seqs",
                count,
                "-out",
                result,
                "-num_threads",
                threads,
            ],
            log,
        )
        if not result.is_file():
            raise ValueError("BLAST did not produce its output")
        result.replace(output)


def select_columns(source, destination, names):
    """Copy the named columns of a table with a header line, in the order given, without the header."""
    with Path(source).open() as handle, Path(destination).open("w") as out:
        header = handle.readline().rstrip("\n").split("\t")
        index = [header.index(name) for name in names]
        for number, line in enumerate(handle, start=2):
            fields = line.rstrip("\n").split("\t")
            if fields == [""]:
                continue
            if len(fields) != len(header):
                raise ValueError(
                    f"{source} line {number}: {len(fields)} columns, the header names {len(header)}"
                )
            out.write("\t".join(fields[i] for i in index) + "\n")


def cluster_members(path):
    """representative -> frozenset of members, from an aniclust output (one line per cluster)."""
    return {rep: frozenset(members) for rep, members in membership.read_clusters(path, native=True)}


def verify_candidate_manifest(by_id, path):
    declared = membership.read_manifest(path)
    if declared.keys() != by_id.keys():
        raise ValueError(f"Candidate manifest IDs differ from the candidate FASTA: {path}")
    for identifier, record in by_id.items():
        sequence = record["sequence"]
        expected = declared[identifier]
        if str(len(sequence)) != expected.get("length") or (
            hashlib.sha256(sequence.encode()).hexdigest() != expected.get("sequence_sha256")
        ):
            raise ValueError(f"Candidate manifest identity differs for {identifier}: {path}")


def order_sensitive_clustering(reversed_outcomes, ani, clusters, work, cluster):
    """Whether the order-sensitive pairs change the vOTUs (decision B4-D3).

    ``cluster(ani_table, output)`` runs aniclust as the catalog does. It runs once more on ``ani`` with
    every order-sensitive pair given its other outcome (``pair_ani.reversed_values``), all at once, and
    the result is compared with ``clusters``. aniclust lets each centroid, from the longest sequence
    down, take the unassigned sequences it has an edge to. So if reversing all those pairs together
    leaves the clusters unchanged, reversing any one of them, or any subset, leaves them unchanged too;
    if it changes them, reversing one of them alone already does (tests/test_catalog_order_sensitive.py
    checks both against aniclust on random graphs). One rerun therefore answers whether any
    order-sensitive pair changes a vOTU.
    """
    summary = dict(
        pairs=len(reversed_outcomes),
        rerun=bool(reversed_outcomes),
        changes_clustering=False,
        clusters_differing=0,
        sequences_moved=0,
        reversed_clusters=None,
    )
    if not reversed_outcomes:
        return summary
    reversed_ani = work / "ani.order_reversed.tsv"
    found = 0
    with Path(ani).open() as source, reversed_ani.open("w") as out:
        out.write(source.readline())
        for line in source:
            fields = line.rstrip("\n").split("\t")
            values = reversed_outcomes.get((fields[0], fields[1]))
            if values is not None:
                fields[3:6] = [str(value) for value in values]
                found += 1
            out.write("\t".join(fields) + "\n")
    if found != len(reversed_outcomes):
        raise ValueError(f"{ani}: {len(reversed_outcomes) - found} order-sensitive pairs have no ANI row")
    reversed_clusters = work / "clusters.order_reversed.tsv"
    cluster(reversed_ani, reversed_clusters)
    before, after = cluster_members(clusters), cluster_members(reversed_clusters)
    owner_before = {member: rep for rep, members in before.items() for member in members}
    owner_after = {member: rep for rep, members in after.items() for member in members}
    summary.update(
        changes_clustering=before != after,
        votus=len(before),
        votus_with_outcomes_reversed=len(after),
        clusters_differing=sum(after.get(rep) != members for rep, members in before.items()),
        sequences_moved=sum(owner_after.get(member) != rep for member, rep in owner_before.items()),
        reversed_clusters=str(reversed_clusters),
    )
    return summary


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--step", required=True, choices=["collect", "database", "shard", "finish"])
    p.add_argument("--samples", default="{}")
    p.add_argument(
        "--unattributed", action="append", default=[], help="candidate FASTA of no sample (collect step)"
    )
    p.add_argument("--allseq", required=True)
    p.add_argument("--members")
    p.add_argument("--output")
    p.add_argument("--work")
    p.add_argument("--log", required=True)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--settings", help="Module settings as JSON; required by the finish step only")
    p.add_argument("--query")
    p.add_argument("--database")
    p.add_argument("--shards", nargs="*", default=[])
    a = p.parse_args()
    if a.step == "finish" and a.settings is None:
        p.error("--settings is required for --step finish")
    settings = json.loads(a.settings) if a.settings is not None else {}
    if a.step == "collect":
        collect_stage(json.loads(a.samples), a.allseq, a.members, a.unattributed)
        return
    if a.step == "database":
        database_stage(a.allseq, a.output, a.log)
        return
    if a.step == "shard":
        shard_stage(a.query, a.allseq, a.database, a.output, a.threads, a.log)
        return
    method = settings.get("ani_method")
    if method not in ANI_METHODS:
        raise ValueError(f"viral_catalog.ani_method must be one of {', '.join(ANI_METHODS)}, not {method!r}")
    out = Path(a.output)
    out.mkdir(parents=True, exist_ok=True)
    work = attempt(a.work)
    by_id = {i: dict(description=description, sequence=seq) for i, description, seq in fasta(a.allseq)}
    if a.members:
        verify_candidate_manifest(by_id, a.members)
    allseq = Path(a.allseq)
    audit = out / "pair_ani_audit.tsv"
    if not by_id:
        write_fasta(out / "representatives.fna", [])
        (out / "clusters.tsv").write_text("")
        table(out / "membership.tsv", ["representative_id", "member_id"], [])
        if method == "unique_columns":
            table(audit, pair_ani.AUDIT_FIELDS, [])
        status(
            out / "status.json",
            "empty_candidates",
            candidate_count=0,
            representative_count=0,
            ani_method=method,
        )
        return
    names = ("anicalc_script", "aniclust_script") if method == "checkv_anicalc" else ("aniclust_script",)
    scripts = [Path(settings.get(k) or "") for k in names]
    if not all(x.is_file() for x in scripts):
        raise ValueError(f"Provide verified {' and '.join(names)} from the selected CheckV release")
    aniclust = scripts[-1]
    blast = work / "alignments.tsv"
    ani = work / "ani.tsv"
    clusters = work / "clusters.tsv"
    with blast.open("wb") as merged:
        merged.write(("\t".join(BLAST_FIELDS) + "\n").encode())
        for shard in a.shards:
            with Path(shard).open("rb") as source:
                shutil.copyfileobj(source, merged)

    def cluster(ani_table, output):
        run(
            [
                sys.executable,
                aniclust,
                "--fna",
                allseq,
                "--ani",
                ani_table,
                "--out",
                output,
                "--min_ani",
                settings["ani_percent"],
                "--min_tcov",
                settings["shorter_sequence_coverage_percent"],
                "--min_qcov",
                0,
            ],
            a.log,
        )
        partition = membership.read_clusters(output, native=True)
        membership.check(partition, by_id, output, a.members or allseq)
        if {member for _, members in partition for member in members} != by_id.keys():
            raise ValueError("Clustering did not represent every input candidate")
        return partition

    pair_summary = None
    reversed_outcomes = {}
    if method == "unique_columns":
        pair_summary = pair_ani.compute(
            blast,
            ani,
            work / "audit.tsv",
            min_ani=settings["ani_percent"],
            min_qcov=0,
            min_tcov=settings["shorter_sequence_coverage_percent"],
            reversed_outcomes=reversed_outcomes,
            # aniclust's order on equal length, for the audit's reverse-only pairs (audit V33 (a))
            rank={name: i for i, name in enumerate(by_id)},
        )
        pair_summary["audit"] = str(audit)
        scripts.insert(0, Path(pair_ani.__file__).resolve())
    else:
        projected = work / "alignments.checkv_anicalc.tsv"
        select_columns(blast, projected, CHECKV_ANICALC_FIELDS)
        run([sys.executable, scripts[0], "-i", projected, "-o", ani], a.log)
    partition = cluster(ani, clusters)
    if pair_summary is not None:
        pair_summary["order_sensitive_clustering"] = order_sensitive_clustering(
            reversed_outcomes, ani, clusters, work, cluster
        )
        with Path(a.log).open("a") as handle:
            handle.write("\npair_ani: " + json.dumps(pair_summary, sort_keys=True) + "\n")
    copy(clusters, out / "clusters.tsv")
    if pair_summary is not None:
        copy(work / "audit.tsv", audit)
    write_fasta(
        out / "representatives.fna",
        [(by_id[name]["description"], by_id[name]["sequence"]) for name, _ in partition],
    )
    table(
        out / "membership.tsv",
        ["representative_id", "member_id"],
        (dict(representative_id=rep, member_id=member) for rep, members in partition for member in members),
    )
    status(
        out / "status.json",
        "completed",
        candidate_count=len(by_id),
        representative_count=len(partition),
        method="blast_megablast_checkv_ani"
        if method == "checkv_anicalc"
        else "blast_megablast_unique_columns_ani",
        ani_method=method,
        blast_fields=list(BLAST_FIELDS),
        **({"pair_ani": pair_summary} if pair_summary is not None else {}),
        parameters=settings,
        script_sha256={str(s): hashlib.sha256(s.read_bytes()).hexdigest() for s in scripts},
        native_work=str(work),
    )


if __name__ == "__main__":
    main()
