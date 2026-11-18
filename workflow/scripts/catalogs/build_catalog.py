"""Construct a candidate catalog and run the recorded BLAST/ANI clustering protocol."""

from __future__ import annotations
import argparse, hashlib, json, shutil, sys
from pathlib import Path
from common import fasta, table, write_fasta, run, attempt, status, copy
import pair_ani

# BLAST tabular fields of the catalog search, in output order: BLAST's `std` twelve, the two sequence
# lengths and the alignment trace-back (btop). The merged table carries these names as its header,
# and every reader finds its columns by name.
BLAST_FIELDS = (*pair_ani.STD_FIELDS, "qlen", "slen", "btop")
# The vendored CheckV anicalc reads `6 std qlen slen` by position; it gets exactly these columns.
CHECKV_ANICALC_FIELDS = (*pair_ani.STD_FIELDS, "qlen", "slen")
ANI_METHODS = ("unique_columns", "checkv_anicalc")


def collect(sample_files):
    records = []
    seen = set()
    for sample, source in sorted(sample_files.items()):
        for original, description, sequence in fasta(source):
            digest = hashlib.sha256(sequence.encode()).hexdigest()
            base = f"{sample}__{original}__{digest[:16]}"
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


def collect_stage(samples, allseq, members):
    records = collect(samples)
    write_fasta(
        allseq,
        [
            (f"{r['joint_id']} source={r['sample_id']} original={r['original_description']}", r["sequence"])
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
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    count = len(fasta(allseq))
    if count:
        run(["makeblastdb", "-in", allseq, "-dbtype", "nucl", "-out", directory / "database"], log)
        for suffix in ("nhr", "nin", "nsq"):
            path = directory / f"database.{suffix}"
            if not path.is_file() or not path.stat().st_size:
                raise ValueError(f"Missing BLAST index volume: {path}")
    status(directory / "status.json", "succeeded" if count else "no_candidates", candidate_count=count)


def shard_stage(query, allseq, database, output, threads, log):
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    if not fasta(query):
        output.write_text("")
        return
    count = len(fasta(allseq))
    if not count:
        raise ValueError("Nonempty query requires candidates")
    run(
        [
            "blastn",
            "-task",
            "megablast",
            "-query",
            query,
            "-db",
            Path(database) / "database",
            "-outfmt",
            "6 " + " ".join(BLAST_FIELDS),
            "-max_target_seqs",
            count,
            "-out",
            output,
            "-num_threads",
            threads,
        ],
        log,
    )
    if not output.is_file():
        raise ValueError("BLAST did not produce its output")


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


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--step", required=True, choices=["collect", "database", "shard", "finish"])
    p.add_argument("--samples", default="{}")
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
        collect_stage(json.loads(a.samples), a.allseq, a.members)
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
    records = [
        dict(joint_id=i, description=description, sequence=seq) for i, description, seq in fasta(a.allseq)
    ]
    allseq = Path(a.allseq)
    if not records:
        write_fasta(out / "representatives.fna", [])
        (out / "clusters.tsv").write_text("")
        table(out / "membership.tsv", ["representative_id", "member_id"], [])
        status(
            out / "status.json", "no_candidates", candidate_count=0, representative_count=0, ani_method=method
        )
        return
    names = ("anicalc_script", "aniclust_script") if method == "checkv_anicalc" else ("aniclust_script",)
    scripts = [Path(settings.get(k) or "") for k in names]
    if not all(x.is_file() for x in scripts):
        raise ValueError(f"Provide verified {' and '.join(names)} from the selected CheckV release")
    aniclust = scripts[-1]
    blast = work / "alignments.tsv"
    ani = work / "ani.tsv"
    clusters = out / "clusters.tsv"
    with blast.open("wb") as merged:
        merged.write(("\t".join(BLAST_FIELDS) + "\n").encode())
        for shard in a.shards:
            with Path(shard).open("rb") as source:
                shutil.copyfileobj(source, merged)
    pair_summary = None
    if method == "unique_columns":
        audit = work / "pair_ani_audit.tsv"
        pair_summary = pair_ani.compute(
            blast,
            ani,
            audit,
            min_ani=settings["ani_percent"],
            min_qcov=0,
            min_tcov=settings["shorter_sequence_coverage_percent"],
        )
        pair_summary["audit"] = str(audit)
        scripts.insert(0, Path(pair_ani.__file__).resolve())
        with Path(a.log).open("a") as handle:
            handle.write("\npair_ani: " + json.dumps(pair_summary, sort_keys=True) + "\n")
    else:
        projected = work / "alignments.checkv_anicalc.tsv"
        select_columns(blast, projected, CHECKV_ANICALC_FIELDS)
        run([sys.executable, scripts[0], "-i", projected, "-o", ani], a.log)
    run(
        [
            sys.executable,
            aniclust,
            "--fna",
            allseq,
            "--ani",
            ani,
            "--out",
            clusters,
            "--min_ani",
            settings["ani_percent"],
            "--min_tcov",
            settings["shorter_sequence_coverage_percent"],
            "--min_qcov",
            0,
        ],
        a.log,
    )
    by_id = {r["joint_id"]: r for r in records}
    representatives = []
    members = []
    seen_members = set()
    with clusters.open() as h:
        for line in h:
            values = line.rstrip("\n").split("\t")
            if len(values) != 2:
                raise ValueError(
                    "Unexpected ANI cluster output; expected representative and comma-separated members"
                )
            representative = values[0]
            cluster_members = values[1].split(",")
            if representative not in by_id or representative in representatives:
                raise ValueError("Invalid or duplicate representative ID")
            representatives.append(representative)
            for member in cluster_members:
                if member not in by_id or member in seen_members:
                    raise ValueError("Invalid or repeated cluster member")
                seen_members.add(member)
                members.append(dict(representative_id=representative, member_id=member))
    if seen_members != set(by_id):
        raise ValueError("Clustering did not represent every input candidate")
    write_fasta(
        out / "representatives.fna",
        [(by_id[name]["description"], by_id[name]["sequence"]) for name in representatives],
    )
    table(out / "membership.tsv", ["representative_id", "member_id"], members)
    status(
        out / "status.json",
        "succeeded",
        candidate_count=len(records),
        representative_count=len(representatives),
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
