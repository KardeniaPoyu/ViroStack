#!/usr/bin/env python3
"""Read-only check of synthetic catalog deliverables; no virus claim."""

import argparse
import csv
import hashlib
import json
import re
from pathlib import Path

# The state a finished catalog reports; runs made before 2026-12-05 say "succeeded".
FINISHED = ("completed", "succeeded")


def require(value, message):
    if not value:
        raise ValueError(message)


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def table(path, required):
    with Path(path).open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        require(
            reader.fieldnames
            and set(required) <= set(reader.fieldnames)
            and len(reader.fieldnames) == len(set(reader.fieldnames)),
            f"Invalid header: {path}",
        )
        rows = list(reader)
        require(
            not any(None in row or any(v is None for v in row.values()) for row in rows),
            f"Malformed table: {path}",
        )
        return rows


def fasta(path):
    result = {}
    identifier = None
    parts = []

    def finish():
        if identifier is not None:
            sequence = "".join(parts).upper()
            require(bool(sequence), f"Empty FASTA record: {identifier}")
            result[identifier] = sequence

    with Path(path).open() as stream:
        for line in stream:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                finish()
                identifier = line[1:].split()[0] if line[1:].strip() else ""
                require(
                    bool(identifier) and identifier not in result,
                    f"Duplicate or blank FASTA ID: {identifier}",
                )
                parts = []
            else:
                require(identifier is not None, "FASTA sequence before header")
                parts.append(line)
    finish()
    return result


def check(project, run):
    project = Path(project).resolve()
    run = Path(run)
    if not run.is_absolute():
        run = project / run
    writer = run / ".writer"
    require(not writer.exists() and not writer.is_symlink(), "Run has an active or unresolved writer")
    latest = json.loads((run / "provenance" / "latest-attempt.json").read_text())
    attempt = latest.get("attempt")
    require(
        isinstance(attempt, str) and re.fullmatch(r"[0-9a-f]{32}", attempt) is not None,
        "Invalid latest attempt identity",
    )
    require(latest.get("state") == "succeeded", "Latest workflow attempt did not succeed")
    record = json.loads((run / "provenance" / "attempts" / attempt / "record.json").read_text())
    require(
        record.get("attempt") == attempt and record.get("state") == "succeeded",
        "Latest attempt record is not a matching success",
    )
    expected = json.loads((project / "expected.json").read_text())
    for name, sha in expected["input_files"].items():
        require(digest(project / "inputs" / name) == sha, f"Synthetic input changed: {name}")
    out = run / "results" / "viral_catalog"
    status = json.loads((out / "status.json").read_text())
    require(status.get("state") in FINISHED, "Catalog did not report successful completion")
    require(
        status.get("candidate_count") == expected["candidate_count"]
        and status.get("representative_count") == expected["expected_clusters"],
        "Unexpected catalog counts",
    )
    members = table(
        out / "members.tsv", ["joint_id", "sample_id", "original_id", "length", "sequence_sha256"]
    )
    require(len(members) == expected["candidate_count"], "Unexpected member rows")
    by_joint = {}
    observed = {}
    for row in members:
        joint = row["joint_id"]
        key = row["sample_id"] + "/" + row["original_id"]
        require(joint and joint not in by_joint and key not in observed, "Duplicate candidate identity")
        require(
            key in expected["members"]
            and row["sequence_sha256"] == expected["members"][key]
            and int(row["length"]) == expected["sequence_length"],
            "Candidate mapping or sequence hash mismatch: " + key,
        )
        by_joint[joint] = key
        observed[key] = joint
    require(set(observed) == set(expected["members"]), "Input candidate coverage mismatch")
    membership = table(out / "membership.tsv", ["representative_id", "member_id"])
    require(len(membership) == len(members), "Unexpected membership rows")
    groups = {}
    seen = set()
    for row in membership:
        rep, member = row["representative_id"], row["member_id"]
        require(
            rep in by_joint and member in by_joint and member not in seen, "Unknown/duplicate cluster member"
        )
        seen.add(member)
        groups.setdefault(rep, set()).add(member)
    require(seen == set(by_joint), "Cluster membership is incomplete")
    require(all(rep in group for rep, group in groups.items()), "Representative absent from its own cluster")
    actual = {frozenset(by_joint[x] for x in group) for group in groups.values()}
    require(
        actual == {frozenset(group) for group in expected["groups"]},
        "Cluster membership differs from synthetic expectation",
    )
    raw = {}
    with (out / "clusters.tsv").open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            require(len(fields) == 2, "Malformed native cluster row")
            native_members = fields[1].split(",")
            require(
                all(native_members) and len(native_members) == len(set(native_members)),
                "Duplicate or blank member in native cluster row",
            )
            require(fields[0] not in raw, "Duplicate native cluster representative")
            raw[fields[0]] = set(native_members)
    require(raw == groups, "Native clusters disagree with membership table")
    representatives = fasta(out / "representatives.fna")
    require(set(representatives) == set(groups), "Representative FASTA IDs differ from clusters")
    for rep, sequence in representatives.items():
        require(
            hashlib.sha256(sequence.encode()).hexdigest() == expected["members"][by_joint[rep]],
            "Representative sequence differs from source",
        )
    require(not writer.exists() and not writer.is_symlink(), "Run writer appeared during verification")
    require(
        json.loads((run / "provenance" / "latest-attempt.json").read_text()) == latest,
        "Latest attempt changed during verification",
    )
    print(
        "Synthetic catalog outputs verified: 3 inputs, 2 clusters, exact membership and representative sequences. Verify scheduler terminal state separately."
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--project", type=Path, default=Path(__file__).resolve().parent)
    p.add_argument("--run", type=Path, default=Path("runs/catalog-01"))
    a = p.parse_args()
    check(a.project, a.run)


if __name__ == "__main__":
    main()
