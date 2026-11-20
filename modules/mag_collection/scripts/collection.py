#!/usr/bin/env python3
"""Collect explicitly selected MAGs from completed focus runs, retaining identity."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
from fasta_qc import fasta
from lib.fasta import open_fasta


def read(path):
    with Path(path).open() as f:
        reader = csv.DictReader(f, delimiter="\t")
        if not reader.fieldnames or len(reader.fieldnames) != len(set(reader.fieldnames)):
            raise ValueError("Missing or duplicate table headers: " + str(path))
        data = list(reader)
        if any(None in r or any(v is None for v in r.values()) for r in data):
            raise ValueError("Ragged table: " + str(path))
        return reader.fieldnames, data


def write(path, fields, records):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(records)


def fasta_ids(path):
    ids = []
    with open_fasta(path) as stream:
        for line in stream:
            if line.startswith(">"):
                ids.append(line[1:].split()[0])
    if not ids or len(ids) != len(set(ids)):
        raise ValueError("Empty/duplicate FASTA identifiers: " + str(path))
    return set(ids)


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(4 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def collection_inputs(manifest, project_root, mode="selected"):
    manifest = Path(manifest).resolve()
    project_root = Path(project_root).resolve()
    fields, records = read(manifest)
    if mode not in {"selected", "candidates"}:
        raise ValueError("Unknown collection mode")
    third = "quality_table" if mode == "selected" else "contig_map"
    base_fields = ["focus_sample", "genomes_dir", third]
    allowed = [base_fields, base_fields + ["assembly_fasta"]] if mode == "candidates" else [base_fields]
    if fields not in allowed or not records:
        raise ValueError(
            "Collection TSV requires focus_sample, genomes_dir, "
            + third
            + " and at least one row; candidates may append assembly_fasta"
        )
    result = []
    seen = set()
    for row in records:
        sample = row["focus_sample"].strip()
        if not sample or sample in seen:
            raise ValueError("Missing/duplicate focus_sample: " + sample)
        seen.add(sample)

        def resolve(key):
            value = row[key].strip()
            if not value:
                raise ValueError("Missing " + key + " for " + sample)
            path = Path(value).expanduser()
            return (path if path.is_absolute() else project_root / path).resolve()

        genomes, quality = resolve("genomes_dir"), resolve(third)
        if not genomes.is_dir() or not quality.is_file():
            raise ValueError(
                "Missing "
                + (
                    "selected-genome directory or quality table"
                    if mode == "selected"
                    else "candidate directory or contig map"
                )
                + " for "
                + sample
            )
        files = sorted(p for p in genomes.iterdir() if p.is_file() and p.suffix in {".fa", ".fna", ".fasta"})
        assembly = resolve("assembly_fasta") if row.get("assembly_fasta", "").strip() else None
        if assembly is not None and not assembly.is_file():
            raise ValueError("Missing assembly_fasta for " + sample)
        result.append((sample, genomes, quality, files, assembly))
    return result


def collect(manifest, project_root, genomes_out, quality_out, mapping_out, provenance_out):
    inputs = collection_inputs(manifest, project_root)
    fields = None
    pooled = []
    records = []
    selected_rows = []
    seen = set()
    provenance = []
    for sample, directory, quality, files, _assembly in inputs:
        header, data = read(quality)
        required = {"mag_id", "selected", "completeness", "contamination", "hq_marker_candidate"}
        if not required <= set(header):
            raise ValueError("Quality table missing required evidence fields: " + str(quality))
        base_fields = [
            k
            for k in header
            if k not in {"genome_sha256", "observed_genome_sha256", "quality_sequence_binding"}
        ]
        if fields is not None and fields != base_fields:
            raise ValueError("QC table schema mismatch: " + str(quality))
        fields = base_fields
        by_id = {}
        for row in data:
            name = row["mag_id"]
            if not name or name in by_id:
                raise ValueError("Missing/duplicate quality MAG ID: " + name)
            if row["selected"].lower() not in {"true", "false", "1", "0"}:
                raise ValueError("Invalid selected value for " + name)
            by_id[name] = row
        file_ids = {g.stem for g in files}
        if len(file_ids) != len(files):
            raise ValueError("Duplicate genome basename within focus " + sample)
        selected = {name for name, row in by_id.items() if row["selected"].lower() in {"true", "1"}}
        if file_ids != selected:
            raise ValueError("Selected quality rows and genome files do not match for " + sample)
        provenance.append(
            {
                "focus_sample": sample,
                "genomes_dir": str(directory),
                "quality_table": str(quality),
                "quality_sha256": sha256(quality),
            }
        )
        for genome in files:
            name = genome.stem
            if name in seen:
                raise ValueError("Duplicate MAG ID across focus samples: " + name)
            seen.add(name)
            ids = fasta_ids(genome)
            sequences = list(fasta(genome))
            if len(sequences) != len(ids) or any(not seq for _, seq in sequences):
                raise ValueError("Empty or malformed FASTA sequence: " + str(genome))
            digest = sha256(genome)
            source_hash = by_id[name].get("genome_sha256", "")
            if source_hash and source_hash != digest:
                raise ValueError("Quality identity does not match genome: " + name)
            prior = by_id[name].get("quality_sequence_binding", "")
            if prior not in {"", "sha256_verified", "id_only_unverified"}:
                raise ValueError("Invalid quality sequence binding for " + name)
            verified = bool(source_hash) and prior != "id_only_unverified"
            row = {k: by_id[name][k] for k in fields}
            row.update(
                genome_sha256=source_hash if verified else "",
                observed_genome_sha256=digest,
                quality_sequence_binding="sha256_verified" if verified else "id_only_unverified",
            )
            selected_rows.append(row)
            pooled.append((genome, name, digest))
            records.append(
                {
                    "source_sample": sample,
                    "original_mag_id": name,
                    "new_mag_id": name,
                    "sequence_sha256": digest,
                }
            )
    dest = Path(genomes_out)
    dest.mkdir(parents=True, exist_ok=True)
    expected = {name + ".fa" for _, name, _ in pooled}
    if not {p.name for p in dest.iterdir()} <= expected:
        raise ValueError("Unexpected stale pooled genomes")
    for genome, name, digest in pooled:
        target = dest / (name + ".fa")
        if target.exists() and sha256(target) != digest:
            raise ValueError("Refusing to replace pooled genome: " + name)
        if not target.exists():
            shutil.copyfile(genome, target)
        if sha256(target) != digest:
            raise ValueError("Pooled genome copy mismatch: " + name)
    write(
        quality_out,
        [*fields, "genome_sha256", "observed_genome_sha256", "quality_sequence_binding"],
        selected_rows,
    )
    write(mapping_out, ["source_sample", "original_mag_id", "new_mag_id", "sequence_sha256"], records)
    Path(provenance_out).write_text(
        json.dumps(
            {
                "manifest": str(Path(manifest).resolve()),
                "manifest_sha256": sha256(manifest),
                "project_root": str(Path(project_root).resolve()),
                "focus_inputs": provenance,
                "genomes": [{"source": str(g), "sha256": digest} for g, _, digest in pooled],
                "sequence_sha256_semantics": "SHA256 of complete FASTA file bytes; sequence and headers are unchanged",
                "script_sha256": sha256(__file__),
            },
            indent=2,
        )
        + "\n"
    )


def collect_candidates(manifest, project_root, genomes_out, mapping_out, contig_out, provenance_out):
    # Source collect_candidates generalized to explicit paths and IDs, preserving FASTA bytes.
    inputs = collection_inputs(manifest, project_root, "candidates")
    members = []
    sources = []
    pooled = []
    seen = set()
    all_contigs = set()
    provenance = []
    for sample, directory, contig_map, files, assembly in inputs:
        # A focus run whose DAS Tool step kept no bin is a result, not a failure: its map has a
        # header and no rows, it adds nothing to the pool and is reported in the provenance.
        if not files:
            print("No DAS Tool candidates for focus sample " + sample + "; it adds none to the pool")
        binding = "not_verified"
        assembly_hash = ""
        assembly_sequences = None
        if assembly is not None:
            assembly_sequences = set()
            assembly_ids = set()
            for identifier, sequence in fasta(assembly):
                if not identifier or identifier in assembly_ids or not sequence:
                    raise ValueError("Empty or duplicate assembly sequence: " + str(assembly))
                assembly_ids.add(identifier)
                assembly_sequences.add(hashlib.sha256(sequence.encode()).hexdigest())
            if not assembly_ids:
                raise ValueError("Assembly FASTA has no sequences: " + str(assembly))
            assembly_hash = sha256(assembly)
            binding = "sequence_membership_verified"
        fields, data = read(contig_map)
        if fields != ["contig_id", "mag_id", "dastool_bin"]:
            raise ValueError("Unexpected DAS Tool map schema")
        mapped = {}
        for row in data:
            contig = row["contig_id"]
            mag = row["mag_id"]
            if not contig or contig in all_contigs:
                raise ValueError("Duplicate/empty pooled contig: " + contig)
            all_contigs.add(contig)
            mapped.setdefault(mag, set()).add(contig)
            members.append({**row, "source_sample": sample, "source_assembly_binding": binding})
        if set(mapped) != {g.stem for g in files}:
            raise ValueError("Candidate FASTA/map IDs mismatch")
        for genome in files:
            name = genome.stem
            if name in seen:
                raise ValueError("Duplicate MAG ID across focus samples: " + name)
            ids = fasta_ids(genome)
            if ids != mapped[name]:
                raise ValueError("Candidate FASTA/map contigs mismatch: " + name)
            sequences = list(fasta(genome))
            if len(sequences) != len(ids) or any(not seq for _, seq in sequences):
                raise ValueError("Empty or malformed FASTA sequence: " + str(genome))
            if assembly_sequences is not None:
                for contig, sequence in sequences:
                    if hashlib.sha256(sequence.encode()).hexdigest() not in assembly_sequences:
                        raise ValueError(
                            "Candidate contig sequence absent from supplied assembly: " + name + "/" + contig
                        )
            seen.add(name)
            digest = sha256(genome)
            pooled.append((genome, name, digest))
            sources.append(
                {
                    "source_sample": sample,
                    "original_mag_id": name,
                    "new_mag_id": name,
                    "sequence_sha256": digest,
                    "source_assembly_binding": binding,
                }
            )
        item = {
            "focus_sample": sample,
            "genomes_dir": str(directory),
            "contig_map": str(contig_map),
            "contig_map_sha256": sha256(contig_map),
            "source_assembly_binding": binding,
            "candidates": len(files),
        }
        if assembly is not None:
            item.update(assembly_fasta=str(assembly), assembly_fasta_sha256=assembly_hash)
        provenance.append(item)
    dest = Path(genomes_out)
    dest.mkdir(parents=True, exist_ok=True)
    expected = {name + ".fa" for _, name, _ in pooled}
    if not {p.name for p in dest.iterdir()} <= expected:
        raise ValueError("Unexpected stale pooled candidates")
    for genome, name, digest in pooled:
        target = dest / (name + ".fa")
        if target.exists() and sha256(target) != digest:
            raise ValueError("Refusing to replace pooled genome: " + name)
        if not target.exists():
            shutil.copyfile(genome, target)
        if sha256(target) != digest:
            raise ValueError("Pooled genome copy mismatch: " + name)
    write(
        mapping_out,
        ["source_sample", "original_mag_id", "new_mag_id", "sequence_sha256", "source_assembly_binding"],
        sources,
    )
    write(
        contig_out,
        ["contig_id", "mag_id", "dastool_bin", "source_sample", "source_assembly_binding"],
        members,
    )
    Path(provenance_out).write_text(
        json.dumps(
            {
                "mode": "candidates",
                # no_candidates: no focus sample had a DAS Tool bin; the pool is empty, as
                # mag_binning's dastool step states it for a single run.
                "status": "completed" if pooled else "no_candidates",
                "candidates": len(pooled),
                "focus_samples_without_candidates": [
                    i["focus_sample"] for i in provenance if not i["candidates"]
                ],
                "manifest": str(Path(manifest).resolve()),
                "manifest_sha256": sha256(manifest),
                "project_root": str(Path(project_root).resolve()),
                "focus_inputs": provenance,
                "genomes": [{"source": str(g), "sha256": digest} for g, _, digest in pooled],
                "sequence_sha256_semantics": "SHA256 of complete FASTA file bytes; sequence and headers are unchanged",
                "assembly_binding_semantics": "SHA256 of uppercase contig sequence matches a sequence in the supplied assembly; this does not establish historical stage or sample attribution",
                "script_sha256": sha256(__file__),
            },
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--mode", choices=["selected", "candidates"], default="selected")
    p.add_argument("--manifest", required=True)
    p.add_argument("--project-root", required=True)
    p.add_argument("--genomes-out", required=True)
    p.add_argument("--quality-out")
    p.add_argument("--contig-out")
    p.add_argument("--mapping-out", required=True)
    p.add_argument("--provenance-out", required=True)
    a = p.parse_args()
    if a.mode == "selected":
        if not a.quality_out:
            p.error("--quality-out required for selected mode")
        collect(a.manifest, a.project_root, a.genomes_out, a.quality_out, a.mapping_out, a.provenance_out)
    else:
        if not a.contig_out:
            p.error("--contig-out required for candidates mode")
        collect_candidates(
            a.manifest, a.project_root, a.genomes_out, a.mapping_out, a.contig_out, a.provenance_out
        )
