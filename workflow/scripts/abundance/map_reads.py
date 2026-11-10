"""Map paired reads against a private index, then emit primary/strict CoverM profiles."""

from __future__ import annotations
import argparse, json, subprocess, sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "catalogs"))
from common import attempt, copy, fasta, run, status, table


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--task", choices=["index", "map"], required=True)
    p.add_argument("--reference", required=True)
    p.add_argument("--read1")
    p.add_argument("--read2")
    p.add_argument("--prefix")
    p.add_argument("--output", required=True)
    p.add_argument("--work", required=True)
    p.add_argument("--mapping-output")
    p.add_argument("--log", required=True)
    p.add_argument("--sample")
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--settings", default="{}")
    a = p.parse_args()
    out = Path(a.output)
    out.mkdir(parents=True, exist_ok=True)
    settings = json.loads(a.settings)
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
    if not a.read1 or not a.read2 or not a.sample or not a.mapping_output:
        raise ValueError("Mapping requires reads, sample ID and mapping output directory")
    mapping = Path(a.mapping_output)
    mapping.mkdir(parents=True, exist_ok=True)
    if settings.get("protocol", "bwa_coverm_primary_strict") != "bwa_coverm_primary_strict":
        raise ValueError("Unsupported abundance protocol")
    if not records:
        for policy in ("primary", "strict"):
            table(
                out / f"{a.sample}.{policy}.coverm.tsv",
                [
                    "Contig",
                    a.sample + " Read Count",
                    a.sample + " TPM",
                    a.sample + " RPKM",
                    a.sample + " Mean",
                    a.sample + " Covered Fraction",
                ],
                [],
            )
        status(mapping / "status.json", "no_candidates")
        status(out / f"{a.sample}.status.json", "no_candidates")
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
    for policy in ("primary", "strict"):
        values = settings[policy]
        result = out / f"{a.sample}.{policy}.coverm.tsv"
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
                result,
            ],
            a.log,
        )
    status(
        out / f"{a.sample}.status.json",
        "succeeded",
        protocol="bwa_coverm_primary_strict",
        mapping_output=str(mapping),
    )


if __name__ == "__main__":
    main()
