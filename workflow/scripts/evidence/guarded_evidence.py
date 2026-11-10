"""Check evidence prerequisites while retaining the original analysis helpers."""

import argparse
import csv
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from evidence.amg_context import add_context, likely_bacterial  # noqa: E402


def amg(args):
    args.demote_likely_bacterial = args.demote_likely_bacterial == "true"
    # Stage all three artifacts so an unsupported tier cannot be published.
    target = Path(args.output)
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as tmp:
        temp = Path(tmp)
        genes, votu, qc = (temp / "genes.tsv", temp / "votu.tsv", temp / "qc.tsv")
        demote = []
        if args.demote_likely_bacterial:
            # Opt-in tier change: genes on vOTUs flagged likely_bacterial=true cannot be high_confidence.
            if not args.flags:
                raise ValueError("demote_likely_bacterial requires contamination flags")
            listed = temp / "demote.txt"
            listed.write_text("".join(f"{name}\n" for name in sorted(likely_bacterial(Path(args.flags)))))
            demote = ["--demote-scaffolds", str(listed)]
        subprocess.run(
            [
                sys.executable,
                args.script,
                "--annotations",
                args.annotations,
                "--checkv",
                args.checkv,
                "--abundance",
                args.abundance,
                "--output",
                str(genes),
                "--votu-summary",
                str(votu),
                "--qc-summary",
                str(qc),
                "--max-contamination",
                str(args.max_contamination),
                *demote,
            ],
            check=True,
        )
        with genes.open(newline="") as f:
            reader = csv.DictReader(f, delimiter="\t")
            if not reader.fieldnames or not {"evidence_tier", "context_status"} <= set(reader.fieldnames):
                raise ValueError("AMG evidence missing tier or context status")
            for row in reader:
                if (
                    row["evidence_tier"] == "high_confidence"
                    and row["context_status"] != "exact_sequence_verified"
                ):
                    raise ValueError(
                        "High-confidence AMG requires exact_sequence_verified DRAM-v context; ordinary or unknown context is insufficient"
                    )
        # Report-only context columns; tiers above are final and are not read again.
        add_context(
            genes,
            Path(args.annotations),
            Path(args.catalog) if args.catalog else None,
            Path(args.flags) if args.flags else None,
            args.end_window,
            args.mobile_window,
            args.mobile_pattern,
        )
        for src, dest in ((genes, args.output), (votu, args.votu_summary), (qc, args.qc_summary)):
            Path(dest).parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(src, dest)


def check_ko_sources(path):
    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        fields = reader.fieldnames or []
        if len(fields) != len(set(fields)) or "votu" not in fields:
            raise ValueError("Invalid master annotation header")
        sources = [("dramv_state", "dramv_ko_ids"), ("eggnog_state", "eggnog_ko")]
        if not any(state in fields for state, _ in sources):
            raise ValueError("KEGG master must declare DRAM-v or eggNOG source state")
        rows = list(reader)
        if not rows:
            raise ValueError("Empty annotation catalog")
        if any(None in row or any(v is None for v in row.values()) for row in rows):
            raise ValueError("Malformed master annotation rows")
        for state, column in sources:
            if state not in fields:
                continue
            values = {row[state] for row in rows}
            if len(values) != 1:
                raise ValueError("KO source state must be consistent across catalog rows")
            value = next(iter(values))
            if value not in {"not_run", "no_candidates", "all_filtered", "succeeded", "no_hits", "provided"}:
                raise ValueError("Unknown KO source state")
        for state, column in sources:
            if column in fields and (state not in fields or rows[0][state] not in {"succeeded", "provided"}):
                if any(re.search(r"(?<![A-Za-z0-9])K\d{5}(?!\d)", row[column] or "") for row in rows):
                    raise ValueError("KO values contradict their source state")
        valid = any(
            state in fields
            and (
                rows[0][state] == "no_hits"
                or (rows[0][state] in {"succeeded", "provided"} and column in fields)
            )
            for state, column in sources
        )
        if not valid:
            raise ValueError(
                "KEGG requires a completed or explicitly provided KO source; not_run is not a zero-hit result"
            )


def kegg(args):
    check_ko_sources(args.master)
    subprocess.run(
        [
            sys.executable,
            args.script,
            "--master",
            args.master,
            "--abundance",
            args.abundance,
            "--metadata",
            args.metadata,
            "--kofam-dir",
            args.kofam_dir,
            "--outdir",
            args.outdir,
        ],
        check=True,
    )


def main():
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest="mode", required=True)
    p = sub.add_parser("amg")
    for name in ("script", "annotations", "checkv", "abundance", "output", "votu-summary", "qc-summary"):
        p.add_argument("--" + name, required=True)
    p.add_argument("--max-contamination", type=float, required=True)
    p.add_argument("--catalog", required=True, help="catalog FASTA for contig lengths; empty: not_applicable")
    p.add_argument("--flags", required=True, help="contamination_flags votu_flags.tsv; empty: not_run")
    p.add_argument("--end-window", type=int, required=True)
    p.add_argument("--mobile-window", type=int, required=True)
    p.add_argument("--mobile-pattern", required=True)
    p.add_argument("--demote-likely-bacterial", choices=("true", "false"), required=True)
    p = sub.add_parser("kegg")
    for name in ("script", "master", "abundance", "metadata", "kofam-dir", "outdir"):
        p.add_argument("--" + name, required=True)
    args = parser.parse_args()
    (amg if args.mode == "amg" else kegg)(args)


if __name__ == "__main__":
    main()
