#!/usr/bin/env python3
"""Small checked adapters for independent extension tools; no scheduler logic."""

from __future__ import annotations
import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lib.fasta import copy_fasta, read_fasta, tool_input  # noqa: E402
from lib.producer_states import producer_record  # noqa: E402


def run(argv, **kwargs):
    print("+", " ".join(map(str, argv)), flush=True)
    return subprocess.run(list(map(str, argv)), check=True, **kwargs)


def state(path, status, **details):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(producer_record(status, **details), indent=2) + "\n")


def require(path):
    path = Path(path)
    if not path.is_file() or not path.stat().st_size:
        raise ValueError("Missing or empty tool output: " + str(path))
    return path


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


def minced(args):
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".minced-", dir=out) as temporary:
        stage = Path(temporary)
        assembly = tool_input(args.input, stage / "assembly.fna")
        report, arrays = stage / "crisprs.txt", stage / "arrays.gff"
        run(
            [
                "minced",
                "-minNR",
                args.min_repeats,
                "-spacers",
                "-gffFull",
                assembly,
                report,
                arrays,
            ]
        )
        if not report.is_file() or not arrays.is_file():
            raise ValueError("MinCED did not produce its native report and GFF")
        raw_spacers = stage / "crisprs_spacers.fa"
        normalized = stage / "spacers.fna"
        count = 0
        with normalized.open("w") as target:
            if raw_spacers.is_file():
                for line in raw_spacers.read_text().splitlines():
                    if line.startswith(">"):
                        line = ">" + args.sample + "|" + line[1:]
                        count += 1
                    target.write(line + "\n")
        for artifact in (report, arrays, normalized):
            artifact.replace(out / artifact.name)
        if raw_spacers.is_file():
            raw_spacers.replace(out / raw_spacers.name)
        else:
            (out / raw_spacers.name).unlink(missing_ok=True)
    state(out / "status.json", "completed" if count else "no_spacers_detected", spacers=count)


SPACER_BLAST_FIELDS = (
    "qseqid sseqid pident length mismatch gapopen qlen qstart qend sstart send evalue bitscore".split()
)
# Measured per HSP from the BLAST coordinates; written after the native columns of hits.tsv.
SPACER_MEASURES = ["spacer_aligned_bases", "spacer_unaligned_bases", "gap_columns", "differences"]


def spacer_measures(row):
    """Spacer bases inside the HSP (query coordinates), gap columns and mismatches + gap columns.

    An HSP column pairs a spacer base with a target base (match or mismatch), or holds a gap in
    one of them. Its query span therefore lacks the gaps in the spacer and its target span the
    gaps in the target: gap columns = 2 * length - query span - target span.
    """
    hit = dict(zip(SPACER_BLAST_FIELDS, row))
    length, mismatch, qlen = int(hit["length"]), int(hit["mismatch"]), int(hit["qlen"])
    query_span = abs(int(hit["qend"]) - int(hit["qstart"])) + 1
    target_span = abs(int(hit["send"]) - int(hit["sstart"])) + 1
    gaps = 2 * length - query_span - target_span
    if query_span > qlen or query_span > length or target_span > length or mismatch + gaps > length:
        raise ValueError(f"Spacer HSP coordinates disagree with its length: {hit['qseqid']} {hit['sseqid']}")
    return {
        "spacer_aligned_bases": query_span,
        "spacer_unaligned_bases": qlen - query_span,
        "gap_columns": gaps,
        "differences": mismatch + gaps,
    }


def filter_spacer_hits(source, destination, min_identity=95, max_mismatch=1):
    """Keep HSPs with identity >= min_identity, at most one spacer base outside the alignment
    (query coordinates, not the gapped HSP length) and at most max_mismatch differences, where a
    difference is a mismatch or a gap column. Threshold values are those of the original protocol."""
    hits = 0
    with open(source) as reader, open(destination, "w") as writer:
        writer.write("\t".join(SPACER_BLAST_FIELDS + SPACER_MEASURES) + "\n")
        for row in csv.reader(reader, delimiter="\t"):
            if len(row) != len(SPACER_BLAST_FIELDS):
                raise ValueError("Unexpected spacer BLAST column count")
            measured = spacer_measures(row)
            if (
                float(row[2]) >= min_identity
                and measured["spacer_unaligned_bases"] <= 1
                and measured["differences"] <= max_mismatch
            ):
                writer.write("\t".join(row + [str(measured[key]) for key in SPACER_MEASURES]) + "\n")
                hits += 1
    return hits


def reference_has_sequences(path):
    """Read the whole reference so malformed records cannot be taken for an empty result."""
    seen = set()
    for name, sequence in read_fasta(path):
        if name in seen or not sequence:
            raise ValueError(f"{path}: duplicate ID or empty sequence for {name}")
        seen.add(name)
    return bool(seen)


def spacer_match(args):
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    combined = out / "spacers.fna"
    with combined.open("wb") as writer:
        for path in args.inputs:
            with open(path, "rb") as reader:
                shutil.copyfileobj(reader, writer)
    raw, filtered = out / "raw.tsv", out / "hits.tsv"
    if not combined.stat().st_size:
        raw.write_text("")
        filtered.write_text("\t".join(SPACER_BLAST_FIELDS + SPACER_MEASURES) + "\n")
        state(out / "status.json", "no_spacers_detected", hits=0)
        return
    # A valid empty reference is a distinct result. Missing or malformed FASTA raises before BLAST.
    if not reference_has_sequences(args.catalog):
        raw.write_text("")
        filtered.write_text("\t".join(SPACER_BLAST_FIELDS + SPACER_MEASURES) + "\n")
        state(
            out / "status.json",
            "empty_candidates",
            hits=0,
            reason="spacers were found but the virus reference has no virus sequence to match them against",
        )
        return
    catalog = tool_input(args.catalog, out / "reference.fna")
    run(["makeblastdb", "-in", catalog, "-dbtype", "nucl", "-out", out / "viral_db"])
    with raw.open("w") as handle:
        run(
            [
                "blastn",
                "-task",
                "blastn-short",
                "-query",
                combined,
                "-db",
                out / "viral_db",
                "-outfmt",
                "6 " + " ".join(SPACER_BLAST_FIELDS),
                "-evalue",
                "1e-3",
                "-max_target_seqs",
                "50",
                "-num_threads",
                args.threads,
            ],
            stdout=handle,
        )
    count = filter_spacer_hits(raw, filtered, args.min_identity, args.max_mismatch)
    state(
        out / "status.json",
        "completed" if count else "no_matches",
        hits=count,
        criteria={
            "min_identity": args.min_identity,
            "max_spacer_unaligned_bases": 1,
            "max_differences": args.max_mismatch,
            "difference": "mismatch or gap column",
            "spacer_coverage": "query coordinates",
        },
        evidence="spacer_sequence_similarity;not_experimental_infection",
    )


def protein_records(path):
    """Number of FASTA records in an existing protein file (0 for an empty file)."""
    with open(path, "rb") as handle:
        return sum(1 for line in handle if line.startswith(b">"))


def defense(args):
    """DefenseFinder per protein input; an input without protein records is not run and is listed as
    ``no_proteins``. With no protein at all, tables.json states ``no_candidates`` and lists no table."""
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    if args.target == "viruses":
        inputs = [("viruses", Path(args.input))]
    else:
        with open(args.input) as handle:
            records = list(csv.DictReader(handle, delimiter="\t"))
        ids = [r["genome_id"] for r in records]
        if not ids or len(ids) != len(set(ids)):
            raise ValueError("Defense protein manifest requires unique genome_id values")
        import re

        if any(not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", identifier) for identifier in ids):
            raise ValueError("Unsafe genome identifier in defense manifest")
        inputs = [(r["genome_id"], Path(r["proteins"])) for r in records]
        # Resolve relative manifest input paths against an explicit project root.
        inputs = [(name, path if path.is_absolute() else Path(args.project) / path) for name, path in inputs]
    with tempfile.TemporaryDirectory(prefix=".defense-", dir=out) as temp:
        stage = Path(temp)
        staged_native = stage / "native"
        staged_native.mkdir()
        published_native = out / ("native-" + stage.name.removeprefix(".defense-"))
        tables = []
        records = []
        for name, proteins in inputs:
            if not proteins.is_file():
                raise ValueError("Missing protein input: " + str(proteins))
            with proteins.open("rb") as handle:
                protein_sha256 = hashlib.file_digest(handle, "sha256").hexdigest()
            count = protein_records(proteins)
            records.append(
                {
                    "input_id": name,
                    "proteins": str(proteins),
                    "protein_records": count,
                    "protein_sha256": protein_sha256,
                    "state": "completed" if count else "no_proteins",
                }
            )
            if not count:
                continue
            native = staged_native / name
            argv = ["defense-finder", "run", "-o", native, "-w", args.threads, "--models-dir", args.database]
            if args.target == "viruses":
                argv += ["--db-type", "gembase"]
            if args.antidefense:
                argv += ["--antidefensefinder"]
            run([*argv, proteins])
            with proteins.open("rb") as handle:
                if hashlib.file_digest(handle, "sha256").hexdigest() != protein_sha256:
                    raise ValueError("DefenseFinder protein input changed while running: " + str(proteins))
            found = sorted(native.glob("*.tsv"))
            systems = [path for path in found if path.name.endswith("defense_finder_systems.tsv")]
            if len(systems) != 1 or any(path.is_symlink() or not path.is_file() for path in found):
                raise ValueError("DefenseFinder did not create one native systems table: " + str(native))
            require(systems[0])
            for path in found:
                with path.open("rb") as handle:
                    tables.append(
                        {
                            "input_id": name,
                            "path": str(published_native / path.relative_to(staged_native)),
                            "sha256": hashlib.file_digest(handle, "sha256").hexdigest(),
                        }
                    )
        state(
            stage / "tables.json",
            "completed" if tables else "no_candidates",
            tables=tables,
            inputs=records,
            native_dir=str(published_native) if tables else None,
            evidence="predicted_defense_system;not_experimental_activity",
        )
        if tables:
            staged_native.rename(published_native)
        (stage / "tables.json").replace(out / "tables.json")


def manifest(args):
    records = []
    for path in args.inputs:
        p = Path(path)
        if not p.is_file():
            raise ValueError("Missing selected module result: " + str(p))
        records.append(
            {"path": str(p), "size": p.stat().st_size, "sha256": hashlib.sha256(p.read_bytes()).hexdigest()}
        )
    state(args.out, "completed", files=records)


def bowtie_index(args):
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    prefix = out / "catalog"
    run(["bowtie2-build", "--threads", args.threads, args.input, prefix])
    suffixes = [".1", ".2", ".3", ".4", ".rev.1", ".rev.2"]
    files = None
    for extension in (".bt2", ".bt2l"):
        candidates = [Path(str(prefix) + suffix + extension) for suffix in suffixes]
        if all(path.is_file() and path.stat().st_size for path in candidates):
            files = candidates
            break
    if files is None:
        raise ValueError("Bowtie2 did not produce all six small or large index files")
    state(
        out / "index.json",
        "completed",
        prefix=str(prefix),
        files=[{"path": str(path), "size": path.stat().st_size} for path in files],
    )


def stage_fasta(args):
    copy_fasta(args.input, args.out)


def resfinder(args):
    for suffix in ("nhr", "nin", "nsq"):
        require(f"{args.database}.{suffix}")
    with tempfile.TemporaryDirectory(prefix="resfinder-") as stage:
        query = tool_input(args.input, Path(stage) / "catalog.fna")
        run(
            [
                "blastn",
                "-query",
                query,
                "-db",
                args.database,
                "-out",
                args.out,
                "-outfmt",
                "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovs",
                "-evalue",
                "1e-5",
                "-num_threads",
                args.threads,
            ]
        )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    functions = {
        "metaphlan": metaphlan,
        "humann": humann,
        "minced": minced,
        "spacer-match": spacer_match,
        "defense": defense,
        "manifest": manifest,
        "bowtie-index": bowtie_index,
        "stage-fasta": stage_fasta,
        "resfinder": resfinder,
    }
    p.add_argument("action", choices=functions)
    p.add_argument("--out", required=True)
    p.add_argument("--input")
    p.add_argument("--inputs", nargs="*", default=[])
    p.add_argument("--reads", nargs=2)
    p.add_argument("--database")
    p.add_argument("--index")
    p.add_argument("--nucleotide")
    p.add_argument("--protein")
    p.add_argument("--sample")
    p.add_argument("--status")
    p.add_argument("--catalog")
    p.add_argument("--project")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--min-repeats", type=int, default=3)
    p.add_argument("--min-identity", type=float, default=95)
    p.add_argument("--max-mismatch", type=int, default=1)
    p.add_argument("--target", choices=["viruses", "mags"], default="viruses")
    p.add_argument("--antidefense", action="store_true")
    a = p.parse_args()
    if a.threads < 1:
        p.error("--threads must be positive")
    functions[a.action](a)


if __name__ == "__main__":
    main()
