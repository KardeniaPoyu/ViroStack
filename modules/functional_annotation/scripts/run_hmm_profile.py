#!/usr/bin/env python3
"""Run the retained HMMER protein-profile search for a declared resource.

By default hmmsearch runs with its default reporting thresholds (sequence and domain E-value at most
10). No gathering, trusted or noise cut-off (--cut_ga/--cut_tc/--cut_nc) is applied, so a reported row is
a similarity hit, not a family assignment; the status table says so for every search.

With ``--cut-ga`` (module setting ``functional_annotation.hmm_gathering_cutoff``) hmmsearch gets
``--cut_ga``: the profile database's own gathering cutoff of each profile replaces the E-value
thresholds. hmmsearch refuses ``--cut_ga`` when a profile has no GA line, so the profile file is checked
first and a file with profiles lacking GA stops the search (error code CFG019, docs/usage/errors.md).
"""

from __future__ import annotations
import argparse
import csv
from pathlib import Path
import shutil
import subprocess

REPORTING_THRESHOLD = "hmmsearch default: sequence E-value <= 10 and domain E-value <= 10"
FAMILY_ASSIGNMENT = "none: no --cut_ga/--cut_tc/--cut_nc; a reported hit is not a family assignment"
GATHERING_THRESHOLD = (
    "hmmsearch --cut_ga: the gathering cutoff (GA) of each profile, on sequence and domain scores"
)
GATHERING_ASSIGNMENT = (
    "profile database's own gathering cutoff (--cut_ga) applied; "
    "a reported hit meets the profile's own family threshold"
)


def profiles_with_gathering_cutoff(path):
    """(profiles, profiles with a GA line) of a HMMER3 profile file, counted by NAME and GA line starts."""
    names = gathers = 0
    tail = b""
    with open(path, "rb") as handle:
        while True:
            chunk = handle.read(1 << 24)
            data = tail + chunk
            tail = b""
            if chunk:
                cut = data.rfind(b"\n") + 1
                if not cut:
                    tail = data
                    continue
                data, tail = data[:cut], data[cut:]
            body = b"\n" + data
            names += body.count(b"\nNAME ")
            gathers += body.count(b"\nGA ")
            if not chunk:
                return names, gathers


def require_gathering_cutoffs(path):
    names, gathers = profiles_with_gathering_cutoff(path)
    if not names or gathers < names:
        lacking = f"{names - gathers} of {names}" if names else "no"
        raise ValueError(
            f"[CFG019] {path}: {lacking} profiles have a GA (gathering cutoff) line, so hmmsearch --cut_ga "
            "cannot be applied; set functional_annotation.hmm_gathering_cutoff to false or use a profile "
            "database that defines gathering cutoffs (see docs/usage/errors.md#cfg019)"
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--query", type=Path, required=True)
    parser.add_argument("--profile", type=Path, required=True)
    parser.add_argument("--tblout", type=Path, required=True)
    parser.add_argument("--status", type=Path, required=True)
    parser.add_argument("--label", required=True)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--cut-ga", action="store_true", help="apply each profile's gathering cutoff")
    args = parser.parse_args()
    if not args.query.is_file():
        raise ValueError("Missing protein query: " + str(args.query))
    args.tblout.parent.mkdir(parents=True, exist_ok=True)
    args.status.parent.mkdir(parents=True, exist_ok=True)
    status = "no_query_sequences"
    if args.query.stat().st_size:
        if not args.profile.is_file() or not args.profile.stat().st_size:
            raise ValueError("Missing or empty HMM profile: " + str(args.profile))
        executable = shutil.which("hmmsearch")
        if not executable:
            raise ValueError("hmmsearch is not available in the rule environment")
        if args.cut_ga:
            require_gathering_cutoffs(args.profile)
        subprocess.run(
            [
                executable,
                "--cpu",
                str(args.threads),
                *(["--cut_ga"] if args.cut_ga else []),
                "--tblout",
                str(args.tblout),
                str(args.profile),
                str(args.query),
            ],
            check=True,
        )
        if not args.tblout.is_file():
            raise ValueError("HMMER did not create its declared table")
        status = "completed"
    else:
        args.tblout.write_text("")
    with args.status.open("w") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "database",
                "profile",
                "query",
                "status",
                "reporting_threshold",
                "family_assignment",
                "gathering_cutoff",
            ]
        )
        writer.writerow(
            [
                args.label,
                args.profile,
                args.query,
                status,
                GATHERING_THRESHOLD if args.cut_ga else REPORTING_THRESHOLD,
                GATHERING_ASSIGNMENT if args.cut_ga else FAMILY_ASSIGNMENT,
                "applied" if args.cut_ga else "not_applied",
            ]
        )


if __name__ == "__main__":
    main()
