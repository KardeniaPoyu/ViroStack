#!/usr/bin/env python3
"""Native-environment MAG operations; algorithms retained from the source workflow.

The binning protocol explicitly uses an exact-sequence union reference. Selecting
another assembly/binning strategy is a method change, not a resource adjustment.
Each invocation runs inside its Snakemake rule's declared environment.
"""

from __future__ import annotations

import sys as _owner_sys
from pathlib import Path as _OwnerPath

_SOURCE_CONTEXT = _OwnerPath(__file__).resolve().parents[3] / "workflow/scripts/mag/operations.py"
_owner_sys.path.insert(0, str(_SOURCE_CONTEXT.parent))

import argparse
import csv
import hashlib
import json
import os
import re
from pathlib import Path
import shutil
import subprocess
import sys
from fasta_qc import fasta, validate
from attempts import stage_attempt

sys.path.insert(0, str(_SOURCE_CONTEXT.resolve().parents[1]))
from lib.producer_states import producer_record  # noqa: E402


def table(path, header, rows, delimiter="\t"):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter=delimiter)
        writer.writerow(header)
        writer.writerows(rows)


def rows(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def check_depth_header(header, bams):
    """Refuse a JGI depth table whose columns are not the given BAMs, in the given order.

    The table is read by position (mean depth of sample i in column 3 + 2i), so a table written
    for other BAMs or in another order would give every sample another sample's depth.
    """
    if len(header) != 3 + 2 * len(bams):
        raise ValueError("Unexpected JGI depth schema/sample count")
    for i, bam in enumerate(bams):
        name = Path(str(bam)).name
        mean, variance = header[3 + 2 * i], header[4 + 2 * i]
        if Path(mean).name != name or Path(variance).name != name + "-var":
            raise ValueError(
                f"JGI depth columns {mean!r}, {variance!r} are not those of {name} (sample {i + 1})"
            )


def bins(directory, allow_empty=False):
    directory = Path(directory)
    if not directory.is_dir():
        raise ValueError(f"Missing genome directory: {directory}")
    result = sorted(p for p in directory.glob("*") if p.is_file() and p.suffix in {".fa", ".fna", ".fasta"})
    if not result and not allow_empty:
        raise ValueError(f"No bins: {directory}; no empty success marker is published")
    return result


def require(path):
    p = Path(path)
    if not p.is_file() or not p.stat().st_size:
        raise ValueError(f"missing/empty required resource or output: {p}")
    return p


# CoverM genome's row of the reads that mapped to no genome (written with relative_abundance).
COVERM_UNMAPPED = "unmapped"


def check_coverm_genomes(path, names):
    """Refuse a CoverM genome table whose genome rows are not exactly ``names``, each once (audit V51).

    CoverM 0.8.0 prints a row for every genome of its reference unless ``--no-zeros`` is given, so a
    listed genome without a row, or a row naming no listed genome, means the reference was not the list.
    """
    rows_seen = [r["Genome"] for r in rows(path)]
    genomes = [name for name in rows_seen if name != COVERM_UNMAPPED]
    missing = sorted(set(names) - set(genomes))
    unexpected = sorted(set(genomes) - set(names))
    repeated = sorted({name for name in genomes if genomes.count(name) > 1})
    if missing or unexpected or repeated:
        raise ValueError(
            f"CoverM table {path} does not have one row per listed MAG: missing {missing or 'none'}, "
            f"not listed {unexpected or 'none'}, repeated {repeated or 'none'}"
        )


# dRep's -l: the source workflow's minimum genome length (bp) for dereplication.
DREP_MIN_LENGTH = 50000

# The MAGs whose proteins are predicted and annotated, chosen by mag_annotation.annotated_set:
# `hq_marker_candidate` (default) the representatives that mag_quality labelled hq_marker_candidate
# (marker-gene quality, not MIMAG HQ), or `all_representatives`. Abundance covers every representative.
ANNOTATED_MAG_SETS = {
    "hq_marker_candidate": "representatives_hq_marker_candidate",
    "all_representatives": "representatives_all",
}
ANNOTATED_MAG_SET_INTERPRETATION = {
    "hq_marker_candidate": "marker_quality_candidates_only;not_MIMAG_HQ",
    "all_representatives": "all_representatives;not_MIMAG_HQ",
}
# orf_mag_set.tsv: one row per representative; `annotated` says whether it is in that set.
ORF_MAG_SET_FIELDS = ["mag_id", "hq_marker_candidate", "annotated", "proteins"]


def drep_quality_filters(parameters):
    """dRep's -comp/-con: mag_catalog.dereplication when set, otherwise mag_quality's thresholds.

    An explicit 0 is refused: dRep 3.7.1 skips a -comp/-con of 0 and keeps every genome (``check``
    refuses it first, as CFG018; this guards an effective configuration written without it).
    """
    explicit = parameters.get("dereplication") or {}
    values = []
    for name, fallback in (("min_completeness", "completeness"), ("max_contamination", "contamination")):
        value = explicit.get(name)
        if value is None:
            value = parameters[fallback]
        elif isinstance(value, bool) or not isinstance(value, (int, float)) or not 0 < value <= 100:
            raise ValueError(
                f"modules.mag_catalog.dereplication.{name} must be a percentage above 0 and at most 100 "
                "(dRep skips a filter of 0; max_contamination: 100 switches the contamination filter off), "
                f"or null to use mag_quality's threshold (got {value!r})"
            )
        values.append(value)
    return tuple(values)


class Pipeline:
    def __init__(self, cfg, root, threads):
        self.cfg, self.root, self.threads = cfg, Path(root), int(threads)
        self.mag = cfg["parameters"]
        self.samples = list(cfg.get("samples", []))
        self.focus_sample = cfg.get("focus_sample")
        if self.focus_sample is not None:
            if self.focus_sample not in self.samples or not re.fullmatch(
                r"[A-Za-z0-9][A-Za-z0-9_.-]*", self.focus_sample
            ):
                raise ValueError("Unknown/unsafe focus assembly sample")
            coverage = cfg.get("coverage_samples", [])
            if (
                not coverage
                or len(set(coverage)) != len(coverage)
                or not set(coverage) <= set(self.samples)
                or self.focus_sample not in coverage
            ):
                raise ValueError(
                    "Declare unique coverage samples including focus; never infer coverage groups"
                )
            self.samples = list(coverage)
        self.id_prefix = self.mag["id_prefix"]
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", self.id_prefix):
            raise ValueError("Invalid MAG identifier prefix")
        if self.focus_sample is not None:
            self.id_prefix += "_" + self.focus_sample

    def run(self, environment, argv, stdout=None, extra_env=None):
        # The rule, not this helper, owns software activation.
        command = list(map(str, argv))
        print("+", " ".join(command), flush=True)
        env = dict(
            os.environ,
            OMP_NUM_THREADS="1",
            OPENBLAS_NUM_THREADS="1",
            MKL_NUM_THREADS="1",
            NUMEXPR_NUM_THREADS="1",
            GOMAXPROCS="1",
        )
        env.update(extra_env or {})
        if stdout:
            with open(stdout, "w") as handle:
                subprocess.run(command, check=True, stdout=handle, env=env)
        else:
            subprocess.run(command, check=True, env=env)

    def genomes(self, kind):
        return Path(self.cfg[kind + "_genomes"])

    def path(self, value):
        value = self.mag.get(value)
        if not value:
            raise ValueError("Required MAG database path is unset")
        return Path(value)

    def clean_reads(self, sample):
        # Paths are injected from the producer rule, never reconstructed from raw reads.
        return self.cfg["reads"][sample]

    def reference(self, out):
        seen = {}
        with open(out / "contigs.fa", "w") as handle, open(out / "contig_sources.tsv", "w") as sources:
            writer = csv.writer(sources, delimiter="\t")
            writer.writerow(["contig_id", "sample_id", "source_contig", "length", "sha256"])
            for sample in [self.focus_sample] if self.focus_sample is not None else self.samples:
                for name, seq in fasta(self.cfg["assemblies"][sample]):
                    if len(seq) < self.mag["min_contig_bp"]:
                        continue
                    digest = hashlib.sha256(seq.encode()).hexdigest()
                    cid = seen.get(digest)
                    if cid is None:
                        cid = f"{self.id_prefix}_c{len(seen)+1:09d}"
                        seen[digest] = cid
                        handle.write(f">{cid}\n{seq}\n")
                    writer.writerow([cid, sample, name, len(seq), digest])
        require(out / "contigs.fa")
        self.run("core", ["bwa", "index", out / "contigs.fa"])
        self.run(
            "binning",
            [
                "cut_up_fasta.py",
                out / "contigs.fa",
                "-c",
                "10000",
                "-o",
                "0",
                "--merge_last",
                "-b",
                out / "cut.bed",
            ],
            out / "cut.fa",
        )

    def mapping(self, out, sample):
        r1, r2 = self.clean_reads(sample)
        # Budget bwa + samtools concurrently inside the declared CPU allocation.
        bwa_threads = max(1, self.threads - 4)
        self.run(
            "core",
            [
                "bash",
                "-c",
                'set -eo pipefail; bwa mem -t "$1" "$2" "$3" "$4" | samtools sort -@ 2 -m 1G -o "$5" -',
                "map",
                bwa_threads,
                self.root / "reference/contigs.fa",
                r1,
                r2,
                out / "reads.bam",
            ],
        )
        self.run("core", ["samtools", "index", "-@", "2", out / "reads.bam"])

    def coverage(self, out):
        # RefineM keys coverage by BAM basename. Every native BAM is reads.bam:
        # use sample-labelled read-only aliases so independent coverage columns do not collapse.
        aliases = out / "bam_inputs"
        aliases.mkdir(exist_ok=True)
        bams = []
        for sample in self.samples:
            bam = require(self.root / f"mapping/{sample}/reads.bam").resolve()
            index = require(self.root / f"mapping/{sample}/reads.bam.bai").resolve()
            alias = aliases / (sample + ".bam")
            for target, source in [(alias, bam), (Path(str(alias) + ".bai"), index)]:
                if target.is_symlink():
                    if target.resolve() != source:
                        raise ValueError("RefineM BAM alias changed: " + str(target))
                elif target.exists():
                    raise ValueError("RefineM BAM alias occupied: " + str(target))
                else:
                    target.symlink_to(source)
            bams.append(alias)
        self.run("binning", ["jgi_summarize_bam_contig_depths", "--outputDepth", out / "metabat.tsv", *bams])
        table(out / "samples.tsv", ["sample_id", "bam"], zip(self.samples, bams))
        (out / "sample_names.txt").write_text("\n".join(self.samples) + "\n")
        self.run(
            "binning",
            [
                "concoct_coverage_table.py",
                self.root / "reference/cut.bed",
                *bams,
                "--samplenames",
                out / "sample_names.txt",
            ],
            out / "concoct.tsv",
        )
        with open(out / "metabat.tsv") as handle:
            data = csv.reader(handle, delimiter="\t")
            header = next(data)
            check_depth_header(header, bams)
            matrix = list(data)
        table(
            out / "contig_coverage_matrix.tsv",
            ["contig_id", *self.samples],
            ([r[0], *r[3::2]] for r in matrix),
        )
        abundance_paths = []
        for i, sample in enumerate(self.samples):
            path = out / f"{sample}.abund"
            # MaxBin abundance: no header, contig<TAB>mean depth, one file/sample.
            with open(path, "w") as handle:
                csv.writer(handle, delimiter="\t").writerows((r[0], r[3 + 2 * i]) for r in matrix)
            abundance_paths.append(str(path.resolve()))
        (out / "maxbin_abund_list.txt").write_text("\n".join(abundance_paths) + "\n")

    def binning(self, out, method):
        ref = self.root / "reference/contigs.fa"
        cov = self.root / "coverage"
        (out / "status.json").unlink(missing_ok=True)
        if method == "metabat2":
            self.run(
                "binning",
                [
                    "metabat2",
                    "-i",
                    ref,
                    "-a",
                    cov / "metabat.tsv",
                    "-o",
                    out / "bin",
                    "-m",
                    self.mag["min_contig_bp"],
                    "-t",
                    self.threads,
                ],
            )
        elif method == "maxbin2":
            self.run(
                "binning",
                [
                    "run_MaxBin.pl",
                    "-contig",
                    ref,
                    "-abund_list",
                    cov / "maxbin_abund_list.txt",
                    "-out",
                    out / "bin",
                    "-thread",
                    self.threads,
                    "-min_contig_length",
                    self.mag["min_contig_bp"],
                ],
            )
        else:
            options = []
            for key, flag in [("clusters", "--clusters"), ("iterations", "--iterations")]:
                value = self.mag["concoct"].get(key)
                if value is not None:
                    if type(value) is not int or value < 1:
                        raise ValueError("Invalid CONCOCT " + key)
                    options += [flag, value]
            self.run(
                "binning",
                [
                    "concoct",
                    "--composition_file",
                    self.root / "reference/cut.fa",
                    "--coverage_file",
                    cov / "concoct.tsv",
                    "-b",
                    str(out) + "/",
                    "-t",
                    self.threads,
                    *options,
                ],
            )
            self.run(
                "binning",
                ["merge_cutup_clustering.py", out / "clustering_gt1000.csv"],
                out / "clustering_merged.csv",
            )
            self.run(
                "binning", ["extract_fasta_bins.py", ref, out / "clustering_merged.csv", "--output_path", out]
            )
        genomes = bins(out, allow_empty=True)
        with open(out / "contigs2bin.tsv", "w") as handle:
            writer = csv.writer(handle, delimiter="\t")
            for genome in genomes:
                records = list(fasta(genome))
                if not records or any(not seq for _, seq in records):
                    raise ValueError(f"Empty or invalid bin: {genome}")
                for cid, _ in records:
                    writer.writerow([cid, method + "_" + genome.stem])
        write_status(out, "completed" if genomes else "no_bins", genomes=len(genomes))

    def dastool(self, out):
        maps, labels = [], []
        for method in ("metabat2", "concoct", "maxbin2"):
            assignment = self.root / f"binning/{method}/contigs2bin.tsv"
            if not assignment.is_file():
                raise ValueError(f"Missing bin assignment: {assignment}")
            if assignment.stat().st_size:
                maps.append(assignment)
                labels.append(method)
            else:
                status = require(assignment.parent / "status.json")
                if json.loads(status.read_text()).get("status") != "no_bins":
                    raise ValueError(f"Empty bin assignment without no_bins state: {assignment}")
        target = out / "bins"
        target.mkdir(exist_ok=True)
        members = []
        native = out / "ensemble_DASTool_bins"
        if maps:
            self.run(
                "binning",
                [
                    "DAS_Tool",
                    "-i",
                    ",".join(map(str, maps)),
                    "-l",
                    ",".join(labels),
                    "-c",
                    self.root / "reference/contigs.fa",
                    "-o",
                    out / "ensemble",
                    "-t",
                    self.threads,
                    "--write_bins",
                    "--search_engine",
                    "diamond",
                ],
            )
            if not native.is_dir():
                raise ValueError("DAS Tool did not produce its bin directory")
        for i, genome in enumerate(bins(native, allow_empty=True) if maps else [], 1):
            mag = f"{self.id_prefix}_MAG_{i:06d}"
            records = list(fasta(genome))
            if not records or any(not seq for _, seq in records):
                raise ValueError(f"Empty or invalid DAS Tool bin: {genome}")
            shutil.copyfile(genome, target / f"{mag}.fa")
            members.extend((cid, mag, genome.stem) for cid, _ in records)
        table(out / "contig_to_bin.tsv", ["contig_id", "mag_id", "dastool_bin"], members)
        write_status(
            out, "completed" if members else "empty_candidates", genomes=len(bins(target, allow_empty=True))
        )

    def refinem(self, out):
        # Audit-only: no automatic deletion of putative mobile/viral contigs.
        # RefineM keys coverage by BAM basename. Every native BAM is reads.bam:
        # use sample-labelled read-only aliases so independent coverage columns do not collapse.
        aliases = out / "bam_inputs"
        aliases.mkdir(exist_ok=True)
        bams = []
        for sample in self.samples:
            bam = require(self.root / f"mapping/{sample}/reads.bam").resolve()
            index = require(self.root / f"mapping/{sample}/reads.bam.bai").resolve()
            alias = aliases / (sample + ".bam")
            for target, source in [(alias, bam), (Path(str(alias) + ".bai"), index)]:
                if target.is_symlink():
                    if target.resolve() != source:
                        raise ValueError("RefineM BAM alias changed: " + str(target))
                elif target.exists():
                    raise ValueError("RefineM BAM alias occupied: " + str(target))
                else:
                    target.symlink_to(source)
            bams.append(alias)
        self.run(
            "refinem",
            [
                "refinem",
                "scaffold_stats",
                self.root / "reference/contigs.fa",
                self.root / "dastool/bins",
                out / "stats",
                *bams,
                "-x",
                "fa",
                "-c",
                self.threads,
            ],
        )
        self.run("refinem", ["refinem", "outliers", out / "stats/scaffold_stats.tsv", out / "outliers"])
        require(out / "stats/scaffold_stats.tsv")

    def checkm2(self, out):
        if not bins(self.genomes("candidates"), allow_empty=True):
            table(out / "quality_report.tsv", ["Name", "Completeness", "Contamination"], [])
            write_status(out, "empty_candidates", genomes=0)
            return
        db = require(self.path("checkm2_database"))
        command = [
            "checkm2",
            "predict",
            "--input",
            self.genomes("candidates"),
            "-x",
            "fa",
            "--output-directory",
            out,
            "--database_path",
            db,
            "--threads",
            self.threads,
        ]
        self.run("quality", command)
        require(out / "quality_report.tsv")

    def gunc(self, out):
        if not bins(self.genomes("candidates"), allow_empty=True):
            table(out / "gunc.tsv", ["genome", "pass.GUNC"], [])
            write_status(out, "empty_candidates", genomes=0)
            return
        db = require(self.path("gunc_database"))
        self.run(
            "gunc",
            [
                "gunc",
                "run",
                "--input_dir",
                self.genomes("candidates"),
                "--file_suffix",
                ".fa",
                "--db_file",
                db,
                "--out_dir",
                out,
                "--threads",
                self.threads,
                "--detailed_output",
            ],
        )
        summary = list(out.glob("GUNC.*.maxCSS_level.tsv"))
        if len(summary) != 1:
            raise ValueError("Expected exactly one GUNC maxCSS summary")
        shutil.copyfile(summary[0], out / "gunc.tsv")

    def select(self, out):
        gunc = {}
        for r in rows(self.root / "gunc/gunc.tsv"):
            if r["genome"] in gunc:
                raise ValueError("Duplicate GUNC genome: " + r["genome"])
            gunc[r["genome"]] = r
        refinem_policy = "not_assessed"
        if self.mag["refinem_audit"]:
            require(self.root / "refinem/stats/scaffold_stats.tsv")
            if not (self.root / "refinem/outliers/outliers.tsv").exists():
                raise ValueError("Missing RefineM outlier output")
            refinem_policy = "audited_not_filtered"
        accepted = out / "bins"
        accepted.mkdir(exist_ok=True)
        quality, info = [], []
        observed = set()
        for row in rows(self.root / "checkm2/quality_report.tsv"):
            name = row["Name"]
            name = name.removesuffix(".fa")
            if name in observed:
                raise ValueError("Duplicate CheckM2 genome: " + name)
            observed.add(name)
            genome = require(self.genomes("candidates") / f"{name}.fa")
            c, x = float(row["Completeness"]), float(row["Contamination"])
            g = gunc.get(name, gunc.get(name + ".fa"))
            if g is None or "pass.GUNC" not in g:
                raise ValueError(f"Missing GUNC audit for {name}")
            passed = g["pass.GUNC"].lower() in {"true", "1"}
            keep = c >= self.mag["completeness"] and x < self.mag["contamination"] and passed
            hq = c >= self.mag["hq_completeness"] and x < self.mag["hq_contamination"] and passed
            # Marker-quality candidate is NOT MIMAG HQ (rRNA/tRNA completeness not assessed).
            quality.append(
                [
                    name,
                    c,
                    x,
                    g["pass.GUNC"],
                    keep,
                    hq,
                    refinem_policy,
                    "MIMAG_not_assessed",
                    hashlib.sha256(genome.read_bytes()).hexdigest(),
                ]
            )
            if keep:
                shutil.copyfile(require(self.genomes("candidates") / f"{name}.fa"), accepted / f"{name}.fa")
                info.append([name + ".fa", c, x])
        table(
            out / "mag_quality.tsv",
            [
                "mag_id",
                "completeness",
                "contamination",
                "pass_GUNC",
                "selected",
                "hq_marker_candidate",
                "refinem_policy",
                "MIMAG_status",
                "genome_sha256",
            ],
            quality,
        )
        if observed != {p.stem for p in bins(self.genomes("candidates"), allow_empty=True)}:
            raise ValueError("CheckM2 quality report does not cover the input genome set")
        table(out / "genomeInfo.csv", ["genome", "completeness", "contamination"], info, ",")
        write_status(
            out,
            "selected" if info else ("no_qualifying_genomes" if observed else "no_candidates"),
            genomes=len(info),
        )

    def drep(self, out):
        if not bins(self.genomes("selected"), allow_empty=True):
            (out / "dereplicated_genomes").mkdir(exist_ok=True)
            table(out / "candidate_to_representative.tsv", MEMBERSHIP_FIELDS, [])
            write_status(out, "no_qualifying_genomes", genomes=0)
            return
        completeness, contamination = drep_quality_filters(self.mag)
        self.run(
            "drep",
            [
                "dRep",
                "dereplicate",
                out,
                "-g",
                *bins(self.genomes("selected")),
                "--genomeInfo",
                Path(self.cfg["genome_info"]),
                "-p",
                self.threads,
                "-pa",
                self.mag["primary_ani"],
                "-sa",
                self.mag["secondary_ani"],
                "-nc",
                self.mag["aligned_fraction"],
                "--S_algorithm",
                "fastANI",
                "-l",
                DREP_MIN_LENGTH,
                "-comp",
                completeness,
                "-con",
                contamination,
            ],
        )
        bins(out / "dereplicated_genomes")
        filtered = representative_map(
            out,
            self.genomes("selected"),
            min_length=DREP_MIN_LENGTH,
            min_completeness=completeness,
            max_contamination=contamination,
        )
        write_status(
            out,
            "completed",
            genomes=len(bins(out / "dereplicated_genomes")),
            filters={
                "min_length": DREP_MIN_LENGTH,
                "min_completeness": completeness,
                "max_contamination": contamination,
            },
            filtered={
                reason: list(filtered.values()).count(reason) for reason in sorted(set(filtered.values()))
            },
        )

    def taxonomy(self, out):
        if not bins(self.genomes("representatives"), allow_empty=True):
            table(out / "mag_taxonomy.tsv", ["mag_id", "taxonomy", "release"], [])
            write_status(out, "no_qualifying_genomes", genomes=0)
            return
        db = self.path("gtdb_database")
        metadata = require(db / "metadata/metadata.txt").read_text()
        if "VERSION_DATA=" + self.mag["gtdb_release"] not in metadata:
            raise ValueError("GTDB metadata does not match configured gtdb_release")
        self.run(
            "taxonomy",
            [
                "gtdbtk",
                "classify_wf",
                "--genome_dir",
                self.genomes("representatives"),
                "--out_dir",
                out,
                "--cpus",
                self.threads,
                "--pplacer_cpus",
                min(16, self.threads),
                "--extension",
                "fa",
            ],
            extra_env={"GTDBTK_DATA_PATH": str(db)},
        )
        files = sorted(out.glob("gtdbtk.*.summary.tsv"))
        if not files:
            raise ValueError("GTDB-Tk produced no summary")
        combined = [r for f in files for r in rows(f)]
        table(
            out / "mag_taxonomy.tsv",
            ["mag_id", "taxonomy", "release"],
            ((r["user_genome"], r["classification"], self.mag["gtdb_release"]) for r in combined),
        )

    def abundance(self, out, sample):
        """CoverM genome over the representatives that ``bins`` lists, every accepted suffix (audit V51).

        The files are given to CoverM one by one (``--genome-fasta-files``): a directory with an
        extension takes only the files ending in it, so ``.fna``/``.fasta`` MAGs of ``inputs.mags`` were
        left out of the reference before. CoverM names a genome by its file stem; the table is published
        only when it has one row for each listed genome (and CoverM's own ``unmapped`` row).
        """
        genomes = bins(self.genomes("representatives"), allow_empty=True)
        if not genomes:
            table(out / "abundance.tsv", ["Genome", "Relative Abundance (%)", "Mean", "Covered Fraction"], [])
            write_status(out, "no_qualifying_genomes", genomes=0)
            return
        names = [genome.stem for genome in genomes]
        clashing = [str(g) for g in genomes if names.count(g.stem) > 1 or g.stem == COVERM_UNMAPPED]
        if clashing:
            raise ValueError(
                "MAG files must give distinct genome names (file name without its suffix), none of them "
                f"{COVERM_UNMAPPED!r} (CoverM's row of unmapped reads): " + ", ".join(clashing)
            )
        self.run(
            "abundance",
            [
                "coverm",
                "genome",
                "--coupled",
                *self.clean_reads(sample),
                "--genome-fasta-files",
                *genomes,
                "--threads",
                self.threads,
                "--methods",
                *self.mag["methods"],
                "--output-file",
                out / "abundance.tsv",
            ],
        )
        check_coverm_genomes(require(out / "abundance.tsv"), names)

    def orfs(self, out):
        """Predict proteins of the annotated MAG set (``annotated_set``; audit V11, decision B4-D12).

        The set is the representatives labelled hq_marker_candidate (default) or every representative.
        Abundance covers every representative, so the set is written out (``orf_mag_set.tsv``: one row
        per representative) for the function tables to state which MAGs they cover and to take
        proportions over that set.
        """
        choice = self.mag["annotated_set"]
        if choice not in ANNOTATED_MAG_SETS:
            raise ValueError(f"annotated_set must be one of {sorted(ANNOTATED_MAG_SETS)}, got {choice!r}")
        q = {r["mag_id"]: r for r in rows(Path(self.cfg["quality_table"]))}
        mapping = []
        representatives = bins(self.genomes("representatives"), allow_empty=True)
        hq_count = 0
        mag_set = []
        with open(out / "proteins.faa", "w") as merged:
            for genome in representatives:
                if genome.stem not in q:
                    raise ValueError("Missing quality evidence for representative: " + genome.stem)
                if q[genome.stem].get("quality_sequence_binding", "") not in ("", "sha256_verified"):
                    raise ValueError(
                        "Quality sequence binding is unverified; revalidate QC or provide prior sequence identity: "
                        + genome.stem
                    )
                if q[genome.stem].get("genome_sha256") != hashlib.sha256(genome.read_bytes()).hexdigest():
                    raise ValueError("Quality table belongs to a different genome sequence: " + genome.stem)
                # The label is required only when it decides the set.
                hq = (
                    q[genome.stem]["hq_marker_candidate"]
                    if choice == "hq_marker_candidate"
                    else q[genome.stem].get("hq_marker_candidate", "NA")
                )
                if choice == "hq_marker_candidate" and hq.lower() != "true":
                    mag_set.append([genome.stem, hq, "false", 0])
                    continue
                hq_count += 1
                before = len(mapping)
                faa = out / (genome.stem + ".faa")
                self.run(
                    "core",
                    [
                        "prodigal",
                        "-p",
                        "single",
                        "-i",
                        genome,
                        "-a",
                        faa,
                        "-d",
                        out / (genome.stem + ".ffn"),
                        "-o",
                        out / (genome.stem + ".gff"),
                        "-f",
                        "gff",
                    ],
                )
                for name, seq in fasta(require(faa)):
                    protein = genome.stem + "__" + name
                    merged.write(f">{protein}\n{seq}\n")
                    mapping.append([protein, genome.stem, name.rsplit("_", 1)[0]])
                mag_set.append([genome.stem, hq, "true", len(mapping) - before])
        table(out / "protein_to_mag.tsv", ["protein_id", "mag_id", "contig_id"], mapping)
        table(out / "orf_mag_set.tsv", ORF_MAG_SET_FIELDS, mag_set)
        state = (
            "computed"
            if mapping
            else "observed_zero_proteins"
            if hq_count
            else "observed_zero_HQ_representatives"
            if representatives
            else "no_qualifying_genomes"
        )
        table(
            out / "orf_status.tsv",
            ["status", "proteins", "interpretation", "mag_set", "mags_in_set", "representatives"],
            [
                [
                    state,
                    len(mapping),
                    ANNOTATED_MAG_SET_INTERPRETATION[choice],
                    ANNOTATED_MAG_SETS[choice],
                    hq_count,
                    len(representatives),
                ]
            ],
        )

    def eggnog(self, out):
        if not (self.root / "orfs/proteins.faa").stat().st_size:
            (out / "mag.emapper.annotations").write_text("# no_proteins; annotation not run\n")
            write_status(out, "no_proteins", proteins=0)
            return
        db = self.mag["eggnog_database"]
        self.run(
            "eggnog",
            [
                "emapper.py",
                "-i",
                self.root / "orfs/proteins.faa",
                "--itype",
                "proteins",
                "--data_dir",
                db,
                "--cpu",
                self.threads,
                "--output",
                "mag",
                "--output_dir",
                out,
            ],
        )
        require(out / "mag.emapper.annotations")

    def kofam(self, out):
        if not (self.root / "orfs/proteins.faa").stat().st_size:
            (out / "kofam.tsv").write_text("# no_proteins; annotation not run\n")
            write_status(out, "no_proteins", proteins=0)
            return
        command = [
            "exec_annotation",
            "-o",
            out / "kofam.tsv",
            "-p",
            self.path("kofam_profiles"),
            "-k",
            require(self.path("kofam_ko_list")),
            "--cpu",
            self.threads,
            "-f",
            "detail-tsv",
            "--tmp-dir",
            out / "native_tmp",
            self.root / "orfs/proteins.faa",
        ]
        self.run("kofam", command)
        require(out / "kofam.tsv")

    def panel(self, out, panel):
        if not (self.root / "orfs/proteins.faa").stat().st_size:
            (out / "hits.tsv").touch()
            write_status(out, "no_proteins", proteins=0)
            return
        db = next(d for d in self.mag["functional_databases"] if d["id"] == panel and d.get("enabled", True))
        # Native homology evidence, not expression. Explicit strict identity/coverage cutoffs.
        self.run(
            "core",
            [
                "diamond",
                "blastp",
                "--query",
                self.root / "orfs/proteins.faa",
                "--db",
                db["path"],
                "--out",
                out / "hits.tsv",
                "--outfmt",
                "6",
                "qseqid",
                "sseqid",
                "pident",
                "evalue",
                "bitscore",
                "qcovhsp",
                "scovhsp",
                "--threads",
                self.threads,
                "--id",
                "60",
                "--query-cover",
                "70",
                "--subject-cover",
                "70",
                "--evalue",
                "1e-5",
                "--max-target-seqs",
                "1",
            ],
        )
        if not (out / "hits.tsv").is_file():
            raise ValueError("DIAMOND did not produce output")


def write_status(directory, status, **details):
    Path(directory, "status.json").write_text(json.dumps(producer_record(status, **details), indent=2) + "\n")


def import_genomes(source, destination):
    """Normalize only file extensions; retain genome and sequence identifiers."""
    source, destination = Path(source), Path(destination)
    files = bins(source)
    names = [p.stem for p in files]
    if len(set(names)) != len(names):
        raise ValueError("External genomes have duplicate basenames across extensions")
    destination.mkdir(parents=True, exist_ok=True)
    audit = []
    for path in files:
        records = list(fasta(path))
        ids = [name for name, _ in records]
        if not records or len(set(ids)) != len(ids) or any(not seq for _, seq in records):
            raise ValueError("Empty or duplicate sequence IDs in genome: " + str(path))
        target = destination / (path.stem + ".fa")
        if target.exists() and target.read_bytes() != path.read_bytes():
            raise ValueError("Refusing to overwrite a different genome: " + str(target))
        if not target.exists():
            shutil.copyfile(path, target)
        audit.append([path.stem, str(path), hashlib.sha256(path.read_bytes()).hexdigest()])
    table(destination.parent / "input_genomes.tsv", ["genome_id", "source", "sha256"], audit)


MEMBERSHIP_FIELDS = ["candidate_id", "cluster_id", "representative_id", "status", "filter_reason"]


def drep_genome_info(directory):
    """dRep's own record of the genomes it filtered on: data_tables/genomeInfo.csv, by file name."""
    path = Path(directory) / "data_tables/genomeInfo.csv"
    if not path.is_file():
        return {}
    with path.open() as handle:
        reader = csv.DictReader(handle)
        if not {"genome", "completeness", "contamination"} <= set(reader.fieldnames or []):
            raise ValueError("dRep genomeInfo.csv lacks genome/completeness/contamination: " + str(path))
        info = {}
        for row in reader:
            genome = Path(row["genome"]).name
            if genome in info:
                raise ValueError("Duplicate dRep genomeInfo genome: " + genome)
            info[genome] = row
    return info


def drep_filter_reasons(directory, candidates, missing, min_length, min_completeness, max_contamination):
    """Name the dRep filter that removed each selected genome absent from dRep's clustering.

    Mirrors dRep 3.7.1 (drep/d_filter.py): genomes shorter than -l (total FASTA length; applied when
    -l > 1) are dropped first; of the rest, those whose completeness as dRep recorded it in
    data_tables/genomeInfo.csv is below -comp, or whose contamination is above -con, are dropped.
    dRep skips a -comp or -con of 0, so such a threshold explains nothing. A genome no filter
    explains vanished without a recorded reason, which is an error.
    """
    reasons = {}
    info = None
    for genome in sorted(missing):
        length = sum(len(seq) for _, seq in fasta(candidates / genome))
        if min_length > 1 and length < min_length:
            reasons[genome] = "length"
            continue
        if info is None:
            info = drep_genome_info(directory)
        row = info.get(genome)
        failed = []
        if row is not None:
            try:
                completeness, contamination = float(row["completeness"]), float(row["contamination"])
            except ValueError:
                completeness = contamination = float("nan")
            if min_completeness and completeness < min_completeness:
                failed.append("completeness")
            if max_contamination and contamination > max_contamination:
                failed.append("contamination")
        if not failed:
            raise ValueError(
                f"Unexplained selected genome missing from dRep membership: {genome} ({length} bp; "
                "neither dRep's length filter nor its recorded completeness/contamination explains it)"
            )
        reasons[genome] = ";".join(failed)
    return reasons


def representative_map(
    directory, candidates, min_length=DREP_MIN_LENGTH, min_completeness=None, max_contamination=None
):
    """Publish dRep's native candidate/cluster/representative relation strictly.

    A selected genome absent from dRep's clustering is `dRep_filtered`, with the dRep filter that
    removed it in `filter_reason` (judged against the -l/-comp/-con passed to dRep; None = not
    passed). Returns those reasons by genome file name.
    """
    directory, candidates = Path(directory), Path(candidates)
    with (directory / "data_tables/Cdb.csv").open() as handle:
        clusters = list(csv.DictReader(handle))
    with (directory / "data_tables/Wdb.csv").open() as handle:
        winners = list(csv.DictReader(handle))
    cluster_by_genome = {}
    for row in clusters:
        genome = Path(row["genome"]).name
        if genome in cluster_by_genome:
            raise ValueError("Duplicate dRep candidate: " + genome)
        cluster_by_genome[genome] = str(row["secondary_cluster"])
    expected = {p.name for p in bins(candidates)}
    if not set(cluster_by_genome) <= expected:
        raise ValueError("dRep membership does not match the selected genome set")
    filtered = drep_filter_reasons(
        directory,
        candidates,
        expected - set(cluster_by_genome),
        min_length,
        min_completeness,
        max_contamination,
    )
    representative_by_cluster = {}
    for row in winners:
        genome = Path(row["genome"]).name
        if genome not in cluster_by_genome:
            raise ValueError("Unknown dRep representative: " + genome)
        cluster = cluster_by_genome[genome]
        if cluster in representative_by_cluster:
            raise ValueError("Multiple representatives for dRep cluster " + cluster)
        representative_by_cluster[cluster] = genome
    native = {p.name for p in bins(directory / "dereplicated_genomes")}
    if native != set(representative_by_cluster.values()):
        raise ValueError("dRep representative files do not match Wdb")
    if set(cluster_by_genome.values()) != set(representative_by_cluster):
        raise ValueError("dRep cluster has no representative")
    table(
        directory / "candidate_to_representative.tsv",
        MEMBERSHIP_FIELDS,
        [
            [
                Path(g).stem,
                cluster_by_genome.get(g, ""),
                Path(representative_by_cluster[cluster_by_genome[g]]).stem if g in cluster_by_genome else "",
                ("representative" if g == representative_by_cluster[cluster_by_genome[g]] else "member")
                if g in cluster_by_genome
                else "dRep_filtered",
                filtered.get(g, ""),
            ]
            for g in sorted(expected)
        ],
    )
    return filtered


def genome_info(genomes, quality_table, output):
    quality = rows(quality_table)
    by_id = {}
    for row in quality:
        if row["mag_id"] in by_id:
            raise ValueError("Duplicate MAG quality row: " + row["mag_id"])
        by_id[row["mag_id"]] = row
    records = []
    for path in bins(genomes, allow_empty=True):
        if path.stem not in by_id:
            raise ValueError("Missing quality row for genome: " + path.stem)
        row = by_id[path.stem]
        if row.get("quality_sequence_binding", "") not in ("", "sha256_verified"):
            raise ValueError(
                "Quality sequence binding is unverified; revalidate QC or provide prior sequence identity: "
                + path.stem
            )
        if row.get("genome_sha256") != hashlib.sha256(path.read_bytes()).hexdigest():
            raise ValueError("Quality table does not identify the current genome content: " + path.stem)
        if row.get("selected", "").lower() != "true":
            raise ValueError("Catalog input includes a genome not selected by quality: " + path.stem)
        records.append([path.name, float(row["completeness"]), float(row["contamination"])])
    table(output, ["genome", "completeness", "contamination"], records, ",")


def representative_quality(genomes, quality_table, output):
    """The quality table restricted to the catalog's representatives (``results/mag_catalog/mag_quality.tsv``).

    Columns and values are the quality table's own; one row per representative, in genome order. A
    representative without a quality row is an error: the table would no longer describe the catalog.
    """
    with open(quality_table) as handle:
        header = next(csv.reader(handle, delimiter="\t"), None)
    if not header or "mag_id" not in header:
        raise ValueError(f"Quality table has no mag_id column: {quality_table}")
    quality = {r["mag_id"]: r for r in rows(quality_table)}
    selected = []
    for genome in bins(genomes, allow_empty=True):
        if genome.stem not in quality:
            raise ValueError("Missing quality evidence for representative: " + genome.stem)
        selected.append([quality[genome.stem][column] for column in header])
    table(output, header, selected)


def publish_genomes(source, destination, mapping=None):
    source, destination = Path(source), Path(destination)
    destination.mkdir(parents=True, exist_ok=True)
    for genome in bins(source, allow_empty=True):
        target = destination / genome.name
        if target.exists() and target.read_bytes() != genome.read_bytes():
            raise ValueError("Refusing to replace a different genome: " + str(target))
        if not target.exists():
            shutil.copyfile(genome, target)
    if mapping:
        shutil.copyfile(mapping, destination.parent / "candidate_to_representative.tsv")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "action",
        choices=[
            "reference",
            "mapping",
            "coverage",
            "binning",
            "dastool",
            "refinem",
            "checkm2",
            "gunc",
            "select",
            "drep",
            "taxonomy",
            "abundance",
            "orfs",
            "eggnog",
            "kofam",
            "panel",
            "import",
            "genome-info",
            "publish",
            "representative-quality",
        ],
    )
    parser.add_argument("--config", type=Path)
    parser.add_argument("--root", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--key")
    parser.add_argument("--source", type=Path)
    parser.add_argument("--quality-table", type=Path)
    parser.add_argument("--mapping", type=Path)
    parser.add_argument("--expected", nargs="+", type=Path, default=[])
    args = parser.parse_args()
    if args.action == "import":
        import_genomes(args.source, args.out)
        return
    if args.action == "genome-info":
        genome_info(args.source, args.quality_table, args.out)
        return
    if args.action == "representative-quality":
        representative_quality(args.source, args.quality_table, args.out)
        return
    if args.action == "publish":
        publish_genomes(args.source, args.out, args.mapping)
        return
    if args.config is None or args.root is None:
        parser.error("--config and --root are required for this action")
    cfg = json.loads(args.config.read_text())
    key = args.key if args.action in {"mapping", "binning", "abundance", "panel"} else None
    if args.action in {"mapping", "binning", "abundance", "panel"} and not key:
        parser.error("--key is required for this action")
    pipeline = Pipeline(cfg, args.root, args.threads)
    with stage_attempt(args.root, args.action, key, args.expected, output_dir=args.out) as out:
        tmp = out / "tmp"
        tmp.mkdir(exist_ok=True)
        os.environ["TMPDIR"] = str(tmp.resolve())
        action = getattr(pipeline, args.action)
        if key:
            action(out, key)
        else:
            action(out)


if __name__ == "__main__":
    main()
