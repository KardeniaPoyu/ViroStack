#!/usr/bin/env python3
"""Score a finished Mock15 run against expected.yaml.

Independent of the workflow: it imports no ViroStack code and reads only finished products of the run
plus a BLAST table of the vOTU representatives against the mock reference genomes. It is read-only.

Inputs read from RUN:
  results/viral_catalog/representatives.fna     vOTU identifiers and lengths
  results/viral_catalog/members.tsv              joint_id -> sample_id, original_id
  results/viral_quality/<sample>/decisions.tsv   CheckV class per candidate (contig_id)
  results/viral_abundance/POLICY_FOLDER/votu_tpm.tsv
                                                 TPM per vOTU and sample of the run's default policy
                                                 (breadth_filtered/ or coverm_POLICY/; breadth_filtered
                                                 at the unprefixed name in runs of earlier releases)
  results/viral_abundance/status.json            whether the run has one folder per policy
  provenance/latest-attempt.json, provenance/attempts/<attempt>/effective-config.json
                                                 the run's viral_abundance.default_policy

Exit status: 0 all scored checks pass, 1 at least one scored check differs from expected.yaml,
2 the inputs are missing or malformed.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from itertools import combinations
from pathlib import Path

import yaml

HERE = Path(__file__).resolve().parent
HIT_COLUMNS = ["qseqid", "sseqid", "pident", "length", "qstart", "qend", "sstart", "send", "qlen", "slen"]
EXPECT_KINDS = {"near_complete", "recovered", "uncertain", "absent"}


class InputError(Exception):
    pass


# ---------- readers ----------


def default_policy_tpm(run: Path) -> tuple[str, Path]:
    """(policy, path) of the TPM matrix the run's own consumers read: its recorded default policy.

    Mirrors the workflow's rule (workflow/scripts/control/config.py, recorded_abundance), which this
    checker does not import: a configuration without default_policy is breadth_filtered (unless it records
    another protocol, a release before abundance policies: an input error); a CoverM policy
    is under coverm_<policy>/; breadth_filtered is under breadth_filtered/ when the run has one folder per
    policy (that folder exists, or the unprefixed status.json names default_policy) and at the unprefixed
    name otherwise. tests/test_abundance_consumers_policy.py checks that the two agree."""
    latest = run / "provenance" / "latest-attempt.json"
    if not latest.is_file():
        raise InputError(f"missing {latest}: the run's abundance policy is not recorded")
    attempt = json.loads(latest.read_text()).get("attempt")
    config = run / "provenance" / "attempts" / str(attempt) / "effective-config.json"
    if not attempt or not config.is_file():
        raise InputError(f"missing {config}: the run's abundance policy is not recorded")
    module = (json.loads(config.read_text()).get("modules") or {}).get("viral_abundance") or {}
    if not module.get("enabled"):
        raise InputError(f"{config}: viral_abundance is not enabled")
    parameters = module.get("parameters") or {}
    policy = parameters.get("default_policy")
    if not policy:
        protocol = parameters.get("protocol", "bwa_samtools_breadth_filtered")
        if protocol != "bwa_samtools_breadth_filtered":
            raise InputError(
                f"{config} records no default_policy and protocol {protocol} (not breadth_filtered)"
            )
        policy = "breadth_filtered"
    folder = run / "results" / "viral_abundance"
    if policy != "breadth_filtered":
        return policy, folder / f"coverm_{policy}" / "votu_tpm.tsv"
    try:
        record = json.loads((folder / "status.json").read_text())
    except (OSError, ValueError):
        record = {}
    split = (folder / "breadth_filtered").is_dir() or (
        isinstance(record, dict) and "default_policy" in record
    )
    return policy, (folder / "breadth_filtered" if split else folder) / "votu_tpm.tsv"


def read_tsv(path: Path, required: list[str]) -> list[dict[str, str]]:
    if not path.is_file():
        raise InputError(f"missing table: {path}")
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = [c for c in required if c not in (reader.fieldnames or [])]
        if missing:
            raise InputError(f"{path}: missing columns {missing}")
        return list(reader)


def fasta_lengths(path: Path) -> dict[str, int]:
    if not path.is_file():
        raise InputError(f"missing FASTA: {path}")
    lengths: dict[str, int] = {}
    name = None
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                if name in lengths:
                    raise InputError(f"{path}: duplicate FASTA ID {name}")
                lengths[name] = 0
            elif name is None:
                raise InputError(f"{path}: sequence before the first header")
            else:
                lengths[name] += len(line)
    return lengths


def read_hits(path: Path) -> list[dict]:
    """BLAST outfmt 6 with HIT_COLUMNS first; extra trailing columns (evalue, bitscore) are ignored."""
    if not path.is_file():
        raise InputError(f"missing hit table: {path}")
    hits = []
    with path.open() as handle:
        for number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < len(HIT_COLUMNS):
                raise InputError(f"{path}:{number}: expected at least {len(HIT_COLUMNS)} columns")
            row = dict(zip(HIT_COLUMNS, parts))
            try:
                hits.append(
                    {
                        "q": row["qseqid"],
                        "s": row["sseqid"],
                        "pident": float(row["pident"]),
                        "qint": tuple(sorted((int(row["qstart"]), int(row["qend"])))),
                        "sint": tuple(sorted((int(row["sstart"]), int(row["send"])))),
                        "slen": int(row["slen"]),
                    }
                )
            except ValueError as error:
                raise InputError(f"{path}:{number}: {error}") from None
    return hits


def load_expected(path: Path) -> dict:
    data = yaml.safe_load(path.read_text())
    if not isinstance(data, dict) or data.get("schema_version") != 1:
        raise InputError(f"{path}: not an expected.yaml with schema_version 1")
    seen = set()
    for genome in data["genomes"]:
        if genome["expect"] not in EXPECT_KINDS:
            raise InputError(f"{path}: {genome['name']}: unknown expect {genome['expect']!r}")
        for ref in genome["reference_ids"]:
            if ref in seen:
                raise InputError(f"{path}: reference id {ref} listed twice")
            seen.add(ref)
    return data


# ---------- interval helpers ----------


def covered(intervals) -> int:
    """Number of positions covered by 1-based inclusive intervals."""
    total, end = 0, 0
    for start, stop in sorted(intervals):
        if stop <= end:
            continue
        total += stop - max(start, end + 1) + 1
        end = stop
    return total


# ---------- scoring ----------


def assign(hits, rep_lengths, expected) -> tuple[dict, dict]:
    """Return (rep -> genome or None, per (rep, genome) best single-reference subject fraction)."""
    match = expected["matching"]
    ref_to_genome = {ref: g["name"] for g in expected["genomes"] for ref in g["reference_ids"]}
    qint: dict = {}
    sint: dict = {}
    slen: dict = {}
    for hit in hits:
        if hit["pident"] < match["min_identity_percent"] or hit["q"] not in rep_lengths:
            continue
        genome = ref_to_genome.get(hit["s"])
        if genome is None:
            continue
        qint.setdefault((hit["q"], genome), []).append(hit["qint"])
        sint.setdefault((hit["q"], hit["s"]), []).append(hit["sint"])
        slen[hit["s"]] = hit["slen"]
    assignment = {}
    for rep, length in rep_lengths.items():
        best, best_bp = None, 0
        for (q, genome), intervals in qint.items():
            if q == rep and covered(intervals) > best_bp:
                best, best_bp = genome, covered(intervals)
        assignment[rep] = best if best and best_bp / length >= match["min_query_fraction"] else None
    fraction = {}
    for (rep, ref), intervals in sint.items():
        genome = ref_to_genome[ref]
        if assignment.get(rep) != genome:
            continue
        value = covered(intervals) / slen[ref]
        fraction[(rep, genome)] = max(fraction.get((rep, genome), 0.0), value)
    return assignment, fraction


def checkv_classes(run: Path, members_rows) -> dict[str, dict]:
    """Representative joint_id -> CheckV row of the candidate it came from."""
    by_sample: dict[str, dict] = {}
    result = {}
    for row in members_rows:
        sample = row["sample_id"]
        if sample not in by_sample:
            rows = read_tsv(
                run / "results" / "viral_quality" / sample / "decisions.tsv",
                ["contig_id", "checkv_quality", "completeness"],
            )
            by_sample[sample] = {r["contig_id"]: r for r in rows}
        if row["original_id"] in by_sample[sample]:
            result[row["joint_id"]] = by_sample[sample][row["original_id"]]
    return result


def spearman(xs, ys) -> float | None:
    if len(xs) < 3:
        return None

    def ranks(values):
        order = sorted(range(len(values)), key=lambda i: values[i])
        out = [0.0] * len(values)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
                j += 1
            for k in range(i, j + 1):
                out[order[k]] = (i + j) / 2 + 1
            i = j + 1
        return out

    rx, ry = ranks(xs), ranks(ys)
    mx, my = sum(rx) / len(rx), sum(ry) / len(ry)
    sxy = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    sxx = sum((a - mx) ** 2 for a in rx)
    syy = sum((b - my) ** 2 for b in ry)
    return sxy / (sxx * syy) ** 0.5 if sxx and syy else None


def score(run: Path, hits_path: Path, expected: dict, sample: str | None = None) -> dict:
    sample = sample or expected["sample"]["id"]
    tol = expected["tolerances"]
    catalog = run / "results" / "viral_catalog"
    rep_lengths = fasta_lengths(catalog / "representatives.fna")
    members = read_tsv(catalog / "members.tsv", ["joint_id", "sample_id", "original_id"])
    policy, tpm_path = default_policy_tpm(run)
    tpm_rows = read_tsv(tpm_path, ["vOTU", sample])
    tpm = {r["vOTU"]: float(r[sample]) for r in tpm_rows}
    quality = checkv_classes(run, [m for m in members if m["joint_id"] in rep_lengths])
    assignment, fraction = assign(read_hits(hits_path), rep_lengths, expected)

    genomes = []
    for g in expected["genomes"]:
        reps = sorted(r for r, name in assignment.items() if name == g["name"])
        best_rep, best_fraction = None, 0.0
        for rep in reps:
            if fraction.get((rep, g["name"]), 0.0) > best_fraction:
                best_rep, best_fraction = rep, fraction[(rep, g["name"])]
        if best_fraction >= expected["matching"]["near_complete_fraction"]:
            observed = "near_complete"
        elif reps:
            observed = "partial"
        else:
            observed = "missed"
        q = quality.get(best_rep, {}) if best_rep else {}
        genomes.append(
            {
                "name": g["name"],
                "expect": g["expect"],
                "observed": observed,
                "votus": reps,
                "best_votu": best_rep,
                "best_single_fraction": round(best_fraction, 4),
                "checkv_quality": q.get("checkv_quality"),
                "checkv_completeness": q.get("completeness"),
                "tpm": round(sum(tpm.get(r, 0.0) for r in reps), 4),
                "paper_depth": g.get("lib3_read_depth"),
            }
        )

    checks = []
    by_kind = lambda kind: [x for x in genomes if x["expect"] == kind]  # noqa: E731

    near = by_kind("near_complete")
    met = [x["name"] for x in near if x["observed"] == "near_complete"]
    checks.append(
        {
            "check": "near_complete_recovery",
            "passed": len(met) >= tol["near_complete_min"],
            "detail": f"{len(met)} of {len(near)} near-complete (need >= {tol['near_complete_min']}): "
            + (", ".join(met) or "none"),
        }
    )
    lost = [x["name"] for x in by_kind("recovered") if x["observed"] == "missed"]
    checks.append(
        {
            "check": "recovered_present",
            "passed": not (tol["recovered_required"] and lost),
            "detail": "missing: " + ", ".join(lost) if lost else "all present",
        }
    )
    found = [x["name"] for x in by_kind("absent") if x["votus"]]
    checks.append(
        {
            "check": "absent_not_detected",
            "passed": len(found) <= tol["absent_max_detected"],
            "detail": "assigned vOTUs for: " + ", ".join(found) if found else "none detected",
        }
    )
    allowed = {g["name"]: g.get("checkv_quality", []) for g in expected["genomes"]}
    wrong = [
        f"{x['name']}={x['checkv_quality']}"
        for x in near
        if x["observed"] == "near_complete" and x["checkv_quality"] not in allowed[x["name"]]
    ]
    checks.append(
        {
            "check": "checkv_class",
            "passed": len(wrong) <= tol["checkv_mismatch_max"],
            "detail": "outside expected class: " + ", ".join(wrong) if wrong else "all within expected class",
        }
    )
    scored = [
        x
        for x in genomes
        if x["expect"] in expected["abundance_rank"]["scored_expect"] and x["tpm"] > 0 and x["paper_depth"]
    ]
    violations, pairs = [], 0
    for a, b in combinations(scored, 2):
        hi, lo = (a, b) if a["paper_depth"] >= b["paper_depth"] else (b, a)
        if hi["paper_depth"] < tol["rank_min_depth_ratio"] * lo["paper_depth"]:
            continue
        pairs += 1
        if not hi["tpm"] > lo["tpm"]:
            violations.append(f"{hi['name']} (TPM {hi['tpm']}) <= {lo['name']} (TPM {lo['tpm']})")
    rho = spearman([x["paper_depth"] for x in scored], [x["tpm"] for x in scored])
    checks.append(
        {
            "check": "abundance_rank",
            "passed": pairs > 0 and len(violations) <= tol["rank_max_violations"],
            "detail": (
                f"{pairs} pair(s) scored, {len(violations)} out of order"
                + (": " + "; ".join(violations) if violations else "")
                + (f"; Spearman rho {rho:.3f} over {len(scored)} genomes" if rho is not None else "")
                + ("" if pairs else "; no scorable pair (no recovered genomes with TPM > 0)")
            ),
        }
    )

    unassigned = sorted(r for r, name in assignment.items() if name is None)
    return {
        "run": str(run),
        "sample": sample,
        "abundance_policy": policy,
        "tpm_source": str(tpm_path.relative_to(run)),
        "passed": all(c["passed"] for c in checks),
        "checks": checks,
        "genomes": genomes,
        "report_only": {
            "votu_count": len(rep_lengths),
            "unassigned_votus": len(unassigned),
            "unassigned_votu_ids": unassigned,
            **expected.get("report_only", {}),
        },
    }


def render(report: dict) -> str:
    lines = [
        f"Mock15 comparison for {report['run']} (sample {report['sample']})",
        f"TPM from {report['tpm_source']} (abundance policy {report['abundance_policy']})",
        "",
    ]
    for c in report["checks"]:
        lines.append(f"{'PASS' if c['passed'] else 'DIFF'}  {c['check']}: {c['detail']}")
    lines += ["", "genome\texpect\tobserved\tbest_fraction\tcheckv\ttpm\tpaper_depth\tvotus"]
    for g in report["genomes"]:
        lines.append(
            "\t".join(
                str(v)
                for v in (
                    g["name"],
                    g["expect"],
                    g["observed"],
                    g["best_single_fraction"],
                    g["checkv_quality"] or "-",
                    g["tpm"],
                    g["paper_depth"],
                    ",".join(g["votus"]) or "-",
                )
            )
        )
    r = report["report_only"]
    lines += [
        "",
        f"report only: {r['votu_count']} vOTUs, {r['unassigned_votus']} not assigned to a mock genome",
        "RESULT: "
        + ("all scored checks match expected.yaml" if report["passed"] else "differs from expected.yaml"),
    ]
    return "\n".join(lines)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--run", required=True, type=Path, help="finished run directory")
    parser.add_argument(
        "--hits", required=True, type=Path, help="blastn table of representatives vs references"
    )
    parser.add_argument("--expected", type=Path, default=HERE / "expected.yaml")
    parser.add_argument("--sample", help="sample column (default: sample.id in expected.yaml)")
    parser.add_argument("--json", type=Path, help="also write the report as JSON here")
    args = parser.parse_args(argv)
    try:
        report = score(args.run, args.hits, load_expected(args.expected), args.sample)
    except (InputError, KeyError, yaml.YAMLError, json.JSONDecodeError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    print(render(report))
    if args.json:
        args.json.write_text(json.dumps(report, indent=2) + "\n")
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
