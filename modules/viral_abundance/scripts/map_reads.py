"""Map paired reads with BWA-MEM into a sorted BAM with samtools summaries; optional CoverM profiles."""

from __future__ import annotations
import argparse, json, subprocess, sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "workflow/scripts" / "catalogs"))
from common import attempt, copy_fasta, fasta, run, status, table

COVERM_LABELS = ("Read Count", "TPM", "RPKM", "Mean", "Covered Fraction")
# Records the samtools summaries skip, so counts, breadth and depth describe one record set: the
# primary alignment of each mapped read (each mate is a read). Secondary (0x100) and supplementary
# (0x800) records are other alignments of a read that is already counted; QCFAIL and DUP are never
# set by BWA-MEM and stay excluded as samtools coverage excludes them by default.
PRIMARY_EXCLUDED_FLAGS = "UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY"
COUNTED_RECORDS = "primary"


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
        copy_fasta(a.reference, reference)
        if records:
            run(["bwa", "index", reference], a.log)
        status(
            out / "status.json",
            "completed" if records else "empty_candidates",
            reference_records=len(records),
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
        status(mapping / "status.json", "empty_candidates")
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
    summarise(bam, mapping, a.log, sort_threads)
    for name in ("reads.sorted.bam", "reads.sorted.bam.bai", "idxstats.tsv", "coverage.tsv", "flagstat.txt"):
        if not (mapping / name).is_file() or not (mapping / name).stat().st_size:
            raise ValueError(f"Missing mapping output: {name}")
    status(
        mapping / "status.json",
        "completed",
        counted_records=COUNTED_RECORDS,
        excluded_flags=PRIMARY_EXCLUDED_FLAGS,
    )


def summarise(bam: Path, mapping: Path, log_path: str, threads: int) -> None:
    """idxstats and coverage of the primary alignments only; flagstat of every record.

    samtools idxstats reads counts from the BAM index, which counts every mapped record, including
    secondary and supplementary ones; so idxstats reads the filtered record stream instead (without an
    index samtools says it reverts to its slow method, a full pass, and logs that). samtools coverage
    gets the same exclusion list through --ff (its default list keeps supplementary records).
    """
    log = Path(log_path)
    with (mapping / "idxstats.tsv").open("w") as result, log.open("a") as handle:
        view_command = ["samtools", "view", "-@", str(threads), "-u", "-F", PRIMARY_EXCLUDED_FLAGS, str(bam)]
        handle.write("\ncommand: " + json.dumps(view_command + ["|", "samtools", "idxstats", "-"]) + "\n")
        handle.flush()
        view = subprocess.Popen(view_command, stdout=subprocess.PIPE, stderr=handle)
        try:
            counted = subprocess.run(
                ["samtools", "idxstats", "-"], stdin=view.stdout, stdout=result, stderr=handle
            )
        finally:
            if view.stdout:
                view.stdout.close()
        view_code = view.wait()
        if view_code or counted.returncode:
            raise RuntimeError(f"samtools view/idxstats failed: {view_code}/{counted.returncode}")
    for command, name in (
        (["samtools", "coverage", "--ff", PRIMARY_EXCLUDED_FLAGS, bam], "coverage.tsv"),
        (["samtools", "flagstat", "-@", threads, bam], "flagstat.txt"),
    ):
        with (mapping / name).open("w") as result, log.open("a") as handle:
            handle.write("\ncommand: " + json.dumps([str(x) for x in command]) + "\n")
            handle.flush()
            subprocess.run([str(x) for x in command], stdout=result, stderr=handle, check=True)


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
