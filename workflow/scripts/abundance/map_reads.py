"""Map paired reads with BWA-MEM into a sorted BAM with samtools summaries; optional CoverM profiles."""

from __future__ import annotations
import argparse, json, subprocess, sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "catalogs"))
from common import attempt, copy, fasta, run, status, table

COVERM_LABELS = ("Read Count", "TPM", "RPKM", "Mean", "Covered Fraction")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--task", choices=["index", "map", "coverm"], required=True)
    p.add_argument("--reference", required=True)
    p.add_argument("--read1")
    p.add_argument("--read2")
    p.add_argument("--prefix")
    p.add_argument("--output", required=True)
    p.add_argument("--work", required=True)
    p.add_argument("--mapping-output")
    p.add_argument("--log", required=True)
    p.add_argument("--sample")
    p.add_argument("--policies", default="")
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--settings", help="Module settings as JSON; required by map and coverm, unused by index")
    a = p.parse_args()
    out = Path(a.output)
    out.mkdir(parents=True, exist_ok=True)
    if a.task != "index" and a.settings is None:
        p.error(f"--settings is required for --task {a.task}")
    settings = json.loads(a.settings) if a.settings is not None else {}
    records = fasta(a.reference)
    if a.task == "index":
        reference = out / "reference.fna"
        copy(a.reference, reference)
        if records:
            run(["bwa", "index", reference], a.log)
        status(
            out / "status.json", "succeeded" if records else "no_candidates", reference_records=len(records)
        )
        return
    if a.task == "coverm":
        coverm_profiles(a, settings)
        return
    if not a.read1 or not a.read2 or not a.sample or not a.mapping_output:
        raise ValueError("Mapping requires reads, sample ID and mapping output directory")
    mapping = Path(a.mapping_output)
    mapping.mkdir(parents=True, exist_ok=True)
    if settings["protocol"] != "bwa_samtools_breadth_filtered":
        raise ValueError("Unsupported abundance protocol")
    if not records:
        status(mapping / "status.json", "no_candidates")
        return
    bam = mapping / "reads.sorted.bam"
    Path(a.log).parent.mkdir(parents=True, exist_ok=True)
    sort_threads = min(8, max(1, a.threads // 2))
    map_threads = max(1, a.threads - sort_threads)
    with Path(a.log).open("a") as log:
        mapper = subprocess.Popen(
            ["bwa", "mem", "-t", str(map_threads), a.prefix, a.read1, a.read2],
            stdout=subprocess.PIPE,
            stderr=log,
        )
        try:
            sorted_process = subprocess.run(
                ["samtools", "sort", "-@", str(sort_threads), "-m", "2G", "-o", str(bam), "-"],
                stdin=mapper.stdout,
                stdout=log,
                stderr=log,
            )
        finally:
            if mapper.stdout:
                mapper.stdout.close()
        mapper_code = mapper.wait()
        if mapper_code or sorted_process.returncode:
            raise RuntimeError(f"BWA/samtools failed: {mapper_code}/{sorted_process.returncode}")
    run(["samtools", "index", "-@", sort_threads, bam], a.log)
    for command, name in (
        (["samtools", "idxstats", bam], "idxstats.tsv"),
        (["samtools", "coverage", bam], "coverage.tsv"),
        (["samtools", "flagstat", "-@", sort_threads, bam], "flagstat.txt"),
    ):
        with (mapping / name).open("w") as result, Path(a.log).open("a") as log:
            subprocess.run([str(x) for x in command], stdout=result, stderr=log, check=True)
    for name in ("reads.sorted.bam", "reads.sorted.bam.bai", "idxstats.tsv", "coverage.tsv", "flagstat.txt"):
        if not (mapping / name).is_file() or not (mapping / name).stat().st_size:
            raise ValueError(f"Missing mapping output: {name}")
    status(mapping / "status.json", "succeeded")


def coverm_profiles(a, settings: dict) -> None:
    """Run CoverM on the existing BAM for each requested optional policy."""
    out = Path(a.output)
    mapping = Path(a.mapping_output)
    policies = [name for name in a.policies.split(",") if name]
    for policy in policies:
        if policy not in ("primary", "strict"):
            raise ValueError(f"Unknown CoverM policy: {policy}")
    if not fasta(a.reference):
        for policy in policies:
            fields = ["Contig"] + [f"{a.sample} {label}" for label in COVERM_LABELS]
            table(out / f"{a.sample}.{policy}.coverm.tsv", fields, [])
        return
    bam = mapping / "reads.sorted.bam"
    for policy in policies:
        values = settings[policy]
        run(
            [
                "coverm",
                "contig",
                "--bam-files",
                bam,
                "--threads",
                a.threads,
                "--methods",
                "count",
                "tpm",
                "rpkm",
                "mean",
                "covered_fraction",
                "--min-read-percent-identity",
                values["identity_percent"],
                "--min-read-aligned-percent",
                values["aligned_percent"],
                "--min-mapq",
                values["mapq"],
                "--exclude-supplementary",
                "--output-file",
                out / f"{a.sample}.{policy}.coverm.tsv",
            ],
            a.log,
        )


if __name__ == "__main__":
    main()
