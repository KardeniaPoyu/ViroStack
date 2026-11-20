"""Run QC, host depletion or assembly in isolated native tool directories."""

from __future__ import annotations

import sys as _owner_sys
from pathlib import Path as _OwnerPath

_SOURCE_CONTEXT = _OwnerPath(__file__).resolve().parents[3] / "workflow/scripts/reads/process.py"
_owner_sys.path.insert(0, str(_SOURCE_CONTEXT.parent))

import argparse, json, subprocess, sys
from pathlib import Path

sys.path.insert(0, str(_SOURCE_CONTEXT.resolve().parents[1] / "catalogs"))
from common import attempt, copy, run, status, require


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--task", choices=["qc", "host_filter", "assembly"], required=True)
    p.add_argument("--read1", required=True)
    p.add_argument("--read2", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--work", required=True)
    p.add_argument("--log", required=True)
    p.add_argument("--reference")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--memory-mb", type=int)
    p.add_argument("--settings", required=True)
    a = p.parse_args()
    settings = json.loads(a.settings)
    out = Path(a.output)
    out.mkdir(parents=True, exist_ok=True)
    work = attempt(a.work)
    if a.task == "qc":
        run(
            [
                "fastp",
                "-i",
                a.read1,
                "-I",
                a.read2,
                "-o",
                out / "reads_1.fq.gz",
                "-O",
                out / "reads_2.fq.gz",
                "--thread",
                a.threads,
                "--length_required",
                settings["min_length_bp"],
                "--qualified_quality_phred",
                settings["qualified_quality_phred"],
                "--n_base_limit",
                settings["n_base_limit"],
                "--json",
                out / "fastp.json",
                "--html",
                out / "fastp.html",
            ],
            a.log,
        )
    elif a.task == "assembly":
        if a.memory_mb is None or a.memory_mb <= 0:
            raise ValueError("assembly requires a positive --memory-mb resource budget")
        native = work / "assembly"
        run(
            [
                "megahit",
                "-1",
                a.read1,
                "-2",
                a.read2,
                "-o",
                native,
                "-t",
                a.threads,
                "-m",
                a.memory_mb * 1000000 * 4 // 5,
                "--min-count",
                settings["min_count"],
                "--k-list",
                settings["k_list"],
                "--min-contig-len",
                settings["min_contig_length_bp"],
            ],
            a.log,
        )
        copy(native / "final.contigs.fa", out / "contigs.fna")
    else:
        if not a.reference:
            raise ValueError("host_filter requires an explicit host reference")
        # Build indexes in the run, never beside a shared external reference.
        reference = work / "host.fna"
        copy(a.reference, reference)
        run(["bwa", "index", reference], a.log)
        sam = work / "host.sam"
        Path(a.log).parent.mkdir(parents=True, exist_ok=True)
        with sam.open("w") as output, Path(a.log).open("a") as log:
            subprocess.run(
                ["bwa", "mem", "-t", str(a.threads), str(reference), a.read1, a.read2],
                stdout=output,
                stderr=log,
                check=True,
            )
        bam = work / "unmapped.namesorted.bam"
        run(["samtools", "sort", "-n", "-@", a.threads, "-o", bam, sam], a.log)
        run(
            [
                "samtools",
                "fastq",
                "-@",
                a.threads,
                "-f",
                "12",
                "-F",
                "256",
                "-1",
                out / "reads_1.fq.gz",
                "-2",
                out / "reads_2.fq.gz",
                "-0",
                "/dev/null",
                "-s",
                "/dev/null",
                "-n",
                bam,
            ],
            a.log,
        )
    expected = ["contigs.fna"] if a.task == "assembly" else ["reads_1.fq.gz", "reads_2.fq.gz"]
    for name in expected:
        require(out / name)
    status(out / "status.json", "succeeded", task=a.task, native_work=str(work))


if __name__ == "__main__":
    main()
