#!/usr/bin/env python3
"""Join selected MetaPhlAn/HUMAnN outputs without renormalizing their values."""

import argparse
import json
import shutil
import subprocess
import tempfile
from pathlib import Path


def status(path, sample, allowed):
    data = json.loads(Path(path).read_text())
    if data.get("status") not in allowed:
        raise ValueError(f"Invalid completed status for {sample}: {path}")
    if data.get("sample", sample) != sample:
        raise ValueError(f"Status sample does not match {sample}: {path}")


def inputs(samples, paths, label):
    if not samples or len(samples) != len(paths) or len(set(samples)) != len(samples):
        raise ValueError(f"{label}: require one file for each unique sample")
    if len(set(map(str, paths))) != len(paths):
        raise ValueError(f"{label}: duplicate source paths")
    return dict(zip(samples, map(Path, paths)))


def metaphlan(samples, profiles, statuses, output):
    profiles = inputs(samples, profiles, "MetaPhlAn profiles")
    statuses = inputs(samples, statuses, "MetaPhlAn statuses")
    for sample in samples:
        status(statuses[sample], sample, {"completed", "no_species_detected"})
        if not profiles[sample].is_file() or not profiles[sample].stat().st_size:
            raise ValueError(f"Missing MetaPhlAn profile for {sample}")
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="metaphlan-join-", dir=output.parent) as tmp:
        merged = Path(tmp) / output.name
        # The original command is retained, using only declared sample profiles.
        subprocess.run(
            ["merge_metaphlan_tables.py", "-o", str(merged), *(str(profiles[s]) for s in sorted(samples))],
            check=True,
        )
        if not merged.is_file() or not merged.stat().st_size:
            raise ValueError("merge_metaphlan_tables.py produced no table")
        merged.replace(output)


def humann(samples, statuses, genes, abundance, coverage, outdir):
    statuses = inputs(samples, statuses, "HUMAnN statuses")
    sources = {
        "genefamilies": inputs(samples, genes, "HUMAnN genefamilies"),
        "pathabundance": inputs(samples, abundance, "HUMAnN pathabundance"),
        "pathcoverage": inputs(samples, coverage, "HUMAnN pathcoverage"),
    }
    features = {"genefamilies": "# Gene Family", "pathabundance": "# Pathway", "pathcoverage": "# Pathway"}
    suffixes = {"genefamilies": "_Abundance-RPKs", "pathabundance": "_Abundance", "pathcoverage": "_Coverage"}
    ordered = sorted(samples)
    output = Path(outdir)
    output.mkdir(parents=True, exist_ok=True)
    existing = [output / f"{kind}_joined.tsv" for kind in sources if (output / f"{kind}_joined.tsv").exists()]
    if existing:
        raise FileExistsError(
            "Refusing to overwrite existing HUMAnN joined tables: " + ", ".join(map(str, existing))
        )
    with (
        tempfile.TemporaryDirectory(prefix="humann-join-inputs-", dir=output) as incoming,
        tempfile.TemporaryDirectory(prefix="humann-join-outputs-", dir=output) as outgoing,
    ):
        incoming, outgoing = Path(incoming), Path(outgoing)
        for sample in ordered:
            status(statuses[sample], sample, {"completed"})
            view = incoming / sample
            view.mkdir()
            for kind in sources:
                source = sources[kind][sample]
                if not source.is_file() or not source.stat().st_size:
                    raise ValueError(f"Missing HUMAnN {kind} table for {sample}")
                with source.open(encoding="utf-8") as handle:
                    header = handle.readline().rstrip("\r\n").split("\t")
                if header != [features[kind], sample + suffixes[kind]]:
                    raise ValueError(f"Invalid HUMAnN {kind} source header for {sample}: {header}")
                (view / f"{sample}_{kind}.tsv").symlink_to(source.resolve())
        for kind in sources:
            staged = outgoing / f"{kind}_joined.tsv"
            # Same native join command and per-kind staging as the source rule.
            subprocess.run(
                [
                    "humann_join_tables",
                    "--input",
                    str(incoming),
                    "--file_name",
                    kind,
                    "--search-subdirectories",
                    "--output",
                    str(staged),
                ],
                check=True,
            )
            if not staged.is_file() or not staged.stat().st_size:
                raise ValueError(f"humann_join_tables produced no {kind} table")
            with staged.open(encoding="utf-8") as handle:
                header = handle.readline().rstrip("\r\n").split("\t")
                if header != [features[kind], *(sample + suffixes[kind] for sample in ordered)]:
                    raise ValueError(f"HUMAnN joined {kind} columns differ from selected samples")
                count = 0
                for count, line in enumerate(handle, 1):
                    if len(line.rstrip("\r\n").split("\t")) != len(ordered) + 1:
                        raise ValueError(f"Malformed HUMAnN joined {kind} row {count + 1}")
                if not count:
                    raise ValueError(f"HUMAnN joined {kind} table contains no feature rows")
        for kind in sources:
            (outgoing / f"{kind}_joined.tsv").replace(output / f"{kind}_joined.tsv")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    p = sub.add_parser("metaphlan")
    for name in ("samples", "profiles", "statuses"):
        p.add_argument("--" + name, nargs="+", required=True)
    p.add_argument("--output", required=True)
    p = sub.add_parser("humann")
    for name in ("samples", "statuses", "genes", "abundance", "coverage"):
        p.add_argument("--" + name, nargs="+", required=True)
    p.add_argument("--outdir", required=True)
    a = parser.parse_args()
    if a.mode == "metaphlan":
        metaphlan(a.samples, a.profiles, a.statuses, a.output)
    else:
        humann(a.samples, a.statuses, a.genes, a.abundance, a.coverage, a.outdir)


if __name__ == "__main__":
    main()
