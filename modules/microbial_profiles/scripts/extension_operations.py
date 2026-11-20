"""Existing extension operations owned by this module."""

from __future__ import annotations

import gzip
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

from lib.extension_runtime import require, run, state


def concat_reads(reads, output):
    """Write one consistent gzip stream, supporting plain or gzipped inputs."""
    with gzip.open(output, "wb") as writer:
        for path in reads:
            with open(path, "rb") as probe:
                compressed = probe.read(2) == b"\x1f\x8b"
            with gzip.open(path, "rb") if compressed else open(path, "rb") as reader:
                shutil.copyfileobj(reader, writer)


def metaphlan(args):
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="mapping-", dir=out.parent) as temp:
        profile = Path(temp) / "profile.tsv"
        cmd = [
            "metaphlan",
            ",".join(args.reads),
            "--input_type",
            "fastq",
            "--db_dir",
            args.database,
            "--index",
            args.index,
            "--nproc",
            args.threads,
            "--sample_id",
            args.sample,
            "--mapout",
            str(Path(temp) / "mapping.bz2"),
            "--output_file",
            profile,
        ]
        result = subprocess.run(list(map(str, cmd)), check=False)
        require(profile)
        if result.returncode:
            text = profile.read_text()
            # Inspect this attempt's output, never a stale previous profile.
            data = [line.split("\t") for line in text.splitlines() if line and not line.startswith("#")]
            valid_empty = bool(data) and all(row[0] == "UNCLASSIFIED" for row in data)
            if not valid_empty:
                raise subprocess.CalledProcessError(result.returncode, cmd)
            state(args.status, "no_species_detected", native_returncode=result.returncode)
        else:
            state(args.status, "completed")
        shutil.copyfile(profile, out)


def humann(args):
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    executable = shutil.which("metaphlan")
    if not executable:
        raise ValueError("MetaPhlAn is not present in the HUMAnN rule environment")
    with tempfile.TemporaryDirectory(prefix="humann-", dir=out) as temporary:
        temp = Path(temporary)
        reads = temp / (args.sample + ".fq.gz")
        concat_reads(args.reads, reads)
        wrapper_dir = temp / "bin"
        wrapper_dir.mkdir()
        # Retain the existing HUMAnN 3.9 / MetaPhlAn 4.2 compatibility adaptation.
        wrapper = wrapper_dir / "metaphlan"
        wrapper.write_text(
            "#!/usr/bin/env python3\nimport subprocess,sys\n"
            'args=["--mapout" if x=="--bowtie2out" else x for x in sys.argv[1:]]\n'
            f"exe={executable!r}\n"
            'if args in (["--version"],["-v"]):\n'
            " p=subprocess.run([exe,*args],text=True,stdout=subprocess.PIPE)\n"
            ' print(p.stdout.splitlines()[0] if p.stdout.splitlines() else "")\n'
            " sys.exit(p.returncode)\n"
            "sys.exit(subprocess.call([exe,*args]))\n"
        )
        wrapper.chmod(0o755)
        environment = dict(os.environ, PATH=str(wrapper_dir) + os.pathsep + os.environ.get("PATH", ""))
        import shlex

        mp_opts = shlex.join(["--db_dir", args.database, "--index", args.index])
        run(
            [
                "humann",
                "--input",
                reads,
                "--output",
                out,
                "--nucleotide-database",
                args.nucleotide,
                "--protein-database",
                args.protein,
                "--metaphlan-options",
                mp_opts,
                "--threads",
                args.threads,
            ],
            env=environment,
        )
    for name in ("genefamilies", "pathabundance", "pathcoverage"):
        require(out / f"{args.sample}_{name}.tsv")
    state(args.status, "completed", sample=args.sample)


EXTENSION_ACTIONS = (
    (1, "metaphlan", "metaphlan"),
    (2, "humann", "humann"),
)
