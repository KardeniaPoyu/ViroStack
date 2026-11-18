#!/usr/bin/env python3
"""Run the retained HMMER protein-profile search for a declared resource.

hmmsearch runs with its default reporting thresholds (sequence and domain E-value at most 10). No
gathering, trusted or noise cut-off (--cut_ga/--cut_tc/--cut_nc) is applied, so a reported row is a
profile hit, not a family assignment; the status table says so for every search.
"""

from __future__ import annotations
import argparse
import csv
from pathlib import Path
import shutil
import subprocess

REPORTING_THRESHOLD = "hmmsearch default: sequence E-value <= 10 and domain E-value <= 10"
FAMILY_ASSIGNMENT = "none: no --cut_ga/--cut_tc/--cut_nc; a reported hit is not a family assignment"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--query", type=Path, required=True)
    parser.add_argument("--profile", type=Path, required=True)
    parser.add_argument("--tblout", type=Path, required=True)
    parser.add_argument("--status", type=Path, required=True)
    parser.add_argument("--label", required=True)
    parser.add_argument("--threads", type=int, default=1)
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
        subprocess.run(
            [
                executable,
                "--cpu",
                str(args.threads),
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
            ["database", "profile", "query", "status", "reporting_threshold", "family_assignment"]
        )
        writer.writerow(
            [args.label, args.profile, args.query, status, REPORTING_THRESHOLD, FAMILY_ASSIGNMENT]
        )


if __name__ == "__main__":
    main()
