#!/usr/bin/env python3
"""Optional per-homologous-family trees with quality/orthology input audit.

No universal virome tree. Explicit curated mapping, CheckV labels and reference
version required. MAFFT -> deterministic gap filter -> IQ-TREE. Absent/too few
sequences produce applicability, not an empty Newick success marker.
"""

from __future__ import annotations
import argparse
import subprocess
import tempfile
import shutil
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from comparison_io import fasta, read, unique, write, provenance


def run(a):
    proteins = fasta(a.proteins)
    references = fasta(a.references)
    qualities = unique(read(a.quality, ["contig_id", "checkv_quality"])[0], "contig_id")
    mappings, _ = read(a.mapping, ["protein_id", "votu", "family", "homology_status"])
    chosen = []
    audit = []
    seen = set()
    for row in mappings:
        if row["family"] != a.family:
            continue
        pid = row["protein_id"]
        v = row["votu"]
        if pid not in proteins or v not in qualities or pid in seen:
            raise ValueError("unknown/duplicate marker mapping")
        seen.add(pid)
        reason = ""
        if row["homology_status"] != "curated_homolog":
            reason = "homology_not_curated"
        elif qualities[v]["checkv_quality"] not in a.quality_labels:
            reason = "quality_excluded"
        elif len(proteins[pid]) < a.min_length:
            reason = "too_short"
        audit.append(dict(protein_id=pid, votu=v, status=reason or "selected"))
        if not reason:
            chosen.append((pid, v))
    if len({v for _, v in chosen}) != len(chosen):
        raise ValueError("multiple query paralogs per vOTU; explicit ortholog selection required")
    if not a.reference_version:
        raise ValueError("reference version required")
    records = {}
    names = []
    for i, (pid, v) in enumerate(chosen):
        records[f"Q{i}"] = proteins[pid].rstrip("*")
        names.append(dict(tip=f"Q{i}", source_id=pid, votu=v, kind="query"))
    for i, (rid, seq) in enumerate(references.items()):
        records[f"R{i}"] = seq.rstrip("*")
        names.append(dict(tip=f"R{i}", source_id=rid, votu="", kind="reference"))
    if any(not seq or set(seq) - set("ABCDEFGHIKLMNPQRSTVWXYZUO") for seq in records.values()):
        raise ValueError("invalid unaligned protein FASTA")
    status = "insufficient_taxa_or_references"
    sites = 0
    versions = {}
    with tempfile.TemporaryDirectory(prefix="marker-tree-") as td:
        tmp = Path(td)
        (tmp / "input.faa").write_text("".join(f">{k}\n{s}\n" for k, s in records.items()))
        if chosen and references and len(records) >= 4:
            for tool in (a.mafft, a.iqtree):
                if not shutil.which(tool):
                    raise ValueError("missing tree executable: " + tool)
            versions["mafft"] = subprocess.run(
                [a.mafft, "--version"], capture_output=True, text=True, check=True
            ).stderr
            versions["iqtree"] = subprocess.run(
                [a.iqtree, "--version"], capture_output=True, text=True, check=True
            ).stdout
            with (tmp / "aligned.faa").open("w") as out, (tmp / "mafft.log").open("w") as log:
                subprocess.run(
                    [a.mafft, "--thread", str(a.threads), "--auto", str(tmp / "input.faa")],
                    stdout=out,
                    stderr=log,
                    check=True,
                )
            aln = fasta(tmp / "aligned.faa")
            if set(aln) != set(records) or len({len(s) for s in aln.values()}) != 1:
                raise ValueError("alignment IDs/lengths mismatch")
            n = len(next(iter(aln.values())))
            keep = [j for j in range(n) if sum(s[j] in "-." for s in aln.values()) / len(aln) <= a.max_gap]
            sites = len(keep)
            (tmp / "filtered.faa").write_text(
                "".join(f">{k}\n" + "".join(s[j] for j in keep) + "\n" for k, s in aln.items())
            )
            if sites < a.min_sites:
                status = "insufficient_aligned_sites"
            else:
                cmd = [
                    a.iqtree,
                    "-s",
                    str(tmp / "filtered.faa"),
                    "-st",
                    "AA",
                    "-m",
                    a.model,
                    "-B",
                    str(a.bootstrap),
                    "-nt",
                    str(a.threads),
                    "-seed",
                    str(a.seed),
                    "-pre",
                    str(tmp / "tree"),
                ]
                with (tmp / "iqtree.log").open("w") as log:
                    subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
                tree = tmp / "tree.treefile"
                if not tree.is_file() or not tree.read_text().strip().endswith(";"):
                    raise ValueError("missing/invalid Newick")
                status = "tree_inferred"
        if a.outdir.exists() and any(a.outdir.iterdir()):
            raise ValueError("refuse mixing tree outputs; use fresh versioned outdir")
        shutil.copytree(tmp, a.outdir, dirs_exist_ok=True)
    write(a.outdir / "selection.tsv", audit, ["protein_id", "votu", "status"])
    write(a.outdir / "tips.tsv", names, ["tip", "source_id", "votu", "kind"])
    write(
        a.outdir / "tree_manifest.tsv",
        [
            dict(
                family=a.family,
                status=status,
                query_count=len(chosen),
                reference_count=len(references),
                filtered_sites=sites,
                interpretation="unrooted homologous-marker tree; not universal virome phylogeny",
            )
        ],
        ["family", "status", "query_count", "reference_count", "filtered_sites", "interpretation"],
    )
    provenance(
        a.outdir,
        [a.proteins, a.references, a.mapping, a.quality],
        dict(
            family=a.family,
            reference_version=a.reference_version,
            model=a.model,
            bootstrap=a.bootstrap,
            seed=a.seed,
            max_gap=a.max_gap,
            min_sites=a.min_sites,
            quality_labels=a.quality_labels,
        ),
        __file__,
        software=versions,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("proteins", "references", "mapping", "quality", "outdir"):
        p.add_argument("--" + k, type=Path, required=True)
    p.add_argument("--family", required=True)
    p.add_argument("--reference-version", required=True)
    p.add_argument("--quality-labels", nargs="+", default=["Complete", "High-quality"])
    p.add_argument("--min-length", type=int, default=30)
    p.add_argument("--max-gap", type=float, default=0.5)
    p.add_argument("--min-sites", type=int, default=30)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--seed", type=int, default=20260909)
    p.add_argument("--bootstrap", type=int, default=1000)
    p.add_argument("--model", default="MFP")
    p.add_argument("--mafft", default="mafft")
    p.add_argument("--iqtree", default="iqtree2")
    a = p.parse_args()
    if not 0 <= a.max_gap <= 1 or min(a.min_length, a.min_sites, a.threads) < 1 or a.bootstrap < 1000:
        p.error("invalid alignment/tree parameters")
    run(a)


if __name__ == "__main__":
    main()
