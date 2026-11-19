"""Execute one selected annotation tool; preserve native evidence without consensus."""

from __future__ import annotations
import argparse, csv, json, os, re, shlex, sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "catalogs"))
from common import attempt, copy, copy_fasta, fasta, run, status, table, require, tool_input


def imgvr_prefix(directory, relative):
    """Resolve a configured BLAST prefix and check complete nucleotide volumes."""
    root = Path(directory).resolve()
    if not root.is_dir():
        raise ValueError("IMG/VR database must be a directory")
    if not isinstance(relative, str) or not relative or Path(relative).is_absolute():
        raise ValueError("imgvr_index_prefix must be a nonempty relative path")
    prefix = (root / relative).resolve()
    if not prefix.is_relative_to(root) or prefix == root:
        raise ValueError("imgvr_index_prefix must stay inside the database directory")
    volumes = {}
    pattern = re.compile(re.escape(prefix.name) + r"(?:\.(\d+))?\.(nhr|nin|nsq)$")
    for path in prefix.parent.glob(prefix.name + "*"):
        match = pattern.fullmatch(path.name)
        if match:
            if not path.resolve().is_relative_to(root):
                raise ValueError("IMG/VR volume escapes database directory")
            if not path.is_file() or path.stat().st_size == 0:
                raise ValueError(f"Empty or missing IMG/VR volume: {path}")
            volumes.setdefault(match.group(1) or "", set()).add(match.group(2))
    if not volumes or any(parts != {"nhr", "nin", "nsq"} for parts in volumes.values()):
        raise ValueError(f"IMG/VR nucleotide index volumes are missing or incomplete: {prefix}")
    alias = prefix.parent / (prefix.name + ".nal")
    if "" not in volumes and not alias.is_file():
        raise ValueError(f"IMG/VR sharded index requires a BLAST alias: {alias}")
    if alias.exists():
        if not alias.resolve().is_relative_to(root) or not alias.is_file():
            raise ValueError("IMG/VR alias escapes database directory")
        lines = alias.read_text().replace("\\\n", " ").splitlines()
        databases = []
        for line in lines:
            words = shlex.split(line, comments=True)
            if words and words[0].upper() == "DBLIST":
                databases.extend(words[1:])
        if not databases:
            raise ValueError("IMG/VR BLAST alias has no DBLIST")
        for name in databases:
            volume = (alias.parent / name).resolve()
            if not volume.is_relative_to(root):
                raise ValueError("IMG/VR alias volume escapes database directory")
            for suffix in ("nhr", "nin", "nsq"):
                item = volume.parent / (volume.name + "." + suffix)
                if not item.resolve().is_relative_to(root) or not item.is_file() or not item.stat().st_size:
                    raise ValueError(f"IMG/VR alias references a missing or incomplete volume: {item}")
    return prefix


# Columns of the IMG/VR BLAST table (`-outfmt 6` fields), written as its first line. `btop` (decision
# B4-D15) lets result_summary count each query and each target base once in the identity; runs before
# it wrote the first 14 fields without a header line.
IMGVR_FIELDS = (
    "qseqid",
    "sseqid",
    "pident",
    "length",
    "mismatch",
    "gapopen",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "qlen",
    "slen",
    "btop",
)
GENOMAD_CLASSIFICATION = ("seq_name", "chromosome_score", "plasmid_score", "virus_score")
# parent_id/region_start/region_end: the input record an evidence row belongs to and the
# 1-based inclusive range of that record it describes (1..length for a whole record).
EVIDENCE_FIELDS = [
    "entity_id",
    "entity_type",
    "tool",
    "evidence_json",
    "parent_id",
    "region_start",
    "region_end",
]
# geNomad names a provirus it cut out of an input sequence PARENT|provirus_START_END.
GENOMAD_PROVIRUS = re.compile(r"(?P<parent>.+)\|provirus_(?P<start>\d+)_(?P<end>\d+)")


def genomad_identity(row, lengths):
    """(entity_type, parent_id, start, end) of a geNomad virus-summary row; unknown IDs are errors.

    A whole input sequence keeps its own ID. A provirus sub-region keeps geNomad's ID and is
    tied to its parent with the coordinates from that ID, which must lie inside the parent and
    agree with geNomad's ``coordinates`` column when the table has it.
    """
    name = row["seq_name"]
    if name in lengths:
        return "sequence", name, 1, lengths[name]
    match = GENOMAD_PROVIRUS.fullmatch(name)
    if not match or match["parent"] not in lengths:
        raise ValueError(f"genomad references unknown input ID: {name}")
    parent, start, end = match["parent"], int(match["start"]), int(match["end"])
    if not 1 <= start <= end <= lengths[parent]:
        raise ValueError(f"geNomad provirus {name} lies outside its parent ({lengths[parent]} bp)")
    coordinates = row.get("coordinates", "NA")
    if coordinates not in ("", "NA") and coordinates != f"{start}-{end}":
        raise ValueError(f"geNomad provirus {name} disagrees with its coordinates column {coordinates}")
    return "provirus_region", parent, start, end


def genomad_classification(path, allowed, destination):
    """Keep geNomAD's per-sequence chromosome/plasmid/virus scores (aggregated classification)."""
    if not path.is_file():
        raise ValueError("geNomAD did not produce its aggregated classification table")
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not set(GENOMAD_CLASSIFICATION) <= set(reader.fieldnames or []):
            raise ValueError("geNomAD aggregated classification is missing required columns")
        ids = [row["seq_name"] for row in reader]
    if len(ids) != len(set(ids)) or set(ids) - allowed:
        raise ValueError("geNomAD aggregated classification contains duplicate or unknown IDs")
    copy(path, destination)


def native_rows(path, tool):
    if tool == "imgvr":
        with Path(path).open() as handle:
            header = handle.readline().rstrip("\n").split("\t")
            if header != list(IMGVR_FIELDS):
                raise ValueError("IMG/VR BLAST table does not start with its column names")
            rows = []
            for line in handle:
                values = line.rstrip("\n").split("\t")
                if len(values) != len(IMGVR_FIELDS):
                    raise ValueError("Malformed IMG/VR BLAST row")
                rows.append(dict(zip(IMGVR_FIELDS, values)))
        return rows, "qseqid"
    with Path(path).open() as handle:
        lines = [line for line in handle if not line.startswith("##")]
    if tool == "eggnog":
        lines = [line for line in lines if not line.startswith("#") or line.startswith("#query\t")]
    reader = csv.DictReader(lines, delimiter="\t")
    keys = {"genomad": "seq_name", "phabox": "Accession", "eggnog": "#query", "dramv": "scaffold"}
    key = keys[tool]
    if key not in (reader.fieldnames or []):
        raise ValueError(f"{tool} missing required column: {key}")
    rows = list(reader)
    if any(None in row or any(value is None for value in row.values()) for row in rows):
        raise ValueError(f"Malformed {tool} table")
    return rows, key


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--tool", required=True, choices=["genomad", "phabox", "imgvr", "eggnog", "dramv"])
    p.add_argument("--input", required=True)
    p.add_argument("--proteins", default="")
    p.add_argument("--database", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--work", required=True)
    p.add_argument("--log", required=True)
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--settings", required=True)
    p.add_argument("--context-fasta")
    p.add_argument("--affi")
    a = p.parse_args()
    settings = json.loads(a.settings)
    out = Path(a.output)
    out.mkdir(parents=True, exist_ok=True)
    catalog = fasta(a.input)
    protein_records = fasta(a.proteins) if a.tool == "eggnog" else []
    lengths = {r[0]: len(r[2]) for r in (protein_records if a.tool == "eggnog" else catalog)}
    allowed = set(lengths)
    if not allowed:
        if a.tool == "genomad":
            table(out / "taxonomy.tsv", ["seq_name", "lineage", "agreement", "taxid"], [])
            table(out / "classification.tsv", list(GENOMAD_CLASSIFICATION), [])
        table(out / "evidence.tsv", EVIDENCE_FIELDS, [])
        table(out / "native.tsv", ["status"], [])
        status(out / "status.json", "no_candidates", tool=a.tool, records=0)
        return
    work = attempt(a.work)
    query = work / "query.fna"
    copy_fasta(a.input, query)
    if a.tool == "genomad":
        native = work / "genomad"
        run(["genomad", "end-to-end", "--threads", a.threads, query, native, a.database], a.log)
        result = native / "query_summary/query_virus_summary.tsv"
        taxonomy = native / "query_annotate/query_taxonomy.tsv"
        if not taxonomy.is_file():
            raise ValueError("geNomAD did not produce its taxonomy table")
        with taxonomy.open(newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if not {"seq_name", "lineage", "agreement", "taxid"} <= set(reader.fieldnames or []):
                raise ValueError("geNomAD taxonomy table is missing required columns")
            rows = list(reader)
        ids = [row["seq_name"] for row in rows]
        if len(ids) != len(set(ids)) or set(ids) - allowed:
            raise ValueError("geNomAD taxonomy contains duplicate or unknown IDs")
        copy(taxonomy, out / "taxonomy.tsv")
        genomad_classification(
            native / "query_aggregated_classification/query_aggregated_classification.tsv",
            allowed,
            out / "classification.tsv",
        )
    elif a.tool == "phabox":
        native = work / "phabox"
        native.mkdir()
        run(
            [
                "phabox2",
                "--task",
                "end_to_end",
                "--skip",
                "Y",
                "--len",
                settings["phabox_min_length_bp"],
                "--threads",
                a.threads,
                "--dbdir",
                a.database,
                "--contigs",
                query,
                "--outpth",
                native,
            ],
            a.log,
        )
        result = native / "final_prediction/final_prediction_summary.tsv"
    elif a.tool == "imgvr":
        raw = work / "hits.raw.tsv"
        result = work / "hits.tsv"
        index = imgvr_prefix(a.database, settings["imgvr_index_prefix"])
        run(
            [
                "blastn",
                "-query",
                query,
                "-db",
                index,
                "-out",
                raw,
                "-outfmt",
                "6 " + " ".join(IMGVR_FIELDS),
                "-max_target_seqs",
                settings["imgvr_max_targets"],
                "-evalue",
                settings["imgvr_evalue"],
                "-num_threads",
                a.threads,
            ],
            a.log,
        )
        # BLAST writes no header; the first line names the columns so readers find them by name.
        with result.open("w") as out_handle, require(raw).open() as raw_handle:
            out_handle.write("\t".join(IMGVR_FIELDS) + "\n")
            for line in raw_handle:
                out_handle.write(line)
    elif a.tool == "eggnog":
        native = work / "eggnog"
        native.mkdir()
        run(
            [
                "emapper.py",
                "-i",
                tool_input(a.proteins, work / "proteins.faa"),
                "--itype",
                "proteins",
                "--cpu",
                a.threads,
                "--data_dir",
                a.database,
                "-m",
                "diamond",
                "--override",
                "--output",
                "query",
                "--output_dir",
                native,
            ],
            a.log,
        )
        result = native / "query.emapper.annotations"
    else:
        config = Path(a.database) / "CONFIG"
        require(config)
        env = dict(os.environ, DRAM_CONFIG_LOCATION=str(config))
        native = work / "ordinary"
        run(
            [
                "DRAM-v.py",
                "annotate",
                "-i",
                query,
                "-o",
                native,
                "--threads",
                a.threads,
                "--config_loc",
                config,
                "--min_contig_size",
                settings["dramv_min_length_bp"],
            ],
            a.log,
            env=env,
        )
        result = native / "annotations.tsv"
        if settings["dramv_context"]:
            if not a.context_fasta or not a.affi:
                raise ValueError("DRAM-v context requires verified native FASTA and affi inputs")
            from dramv_context import prepare, normalize, merge

            context = work / "context"
            prepare(query, Path(a.context_fasta), Path(a.affi), context)
            subset = context / "exact_context_subset.fa"
            mapping = context / "id_map.tsv"
            # Names are the public outputs of the retained exact-sequence adapter.
            if not mapping.is_file():
                raise ValueError("Context preparation did not produce its declared mapping")
            context_native = work / "context_annotation"
            raw = context_native / "annotations.tsv"
            # DRAM-v skips sequences below --min_contig_size; with none left it has nothing to annotate.
            if any(len(record[2]) >= settings["dramv_min_length_bp"] for record in fasta(subset)):
                run(
                    [
                        "DRAM-v.py",
                        "annotate",
                        "-i",
                        subset,
                        "-v",
                        a.affi,
                        "-o",
                        context_native,
                        "--threads",
                        a.threads,
                        "--config_loc",
                        config,
                        "--min_contig_size",
                        settings["dramv_min_length_bp"],
                    ],
                    a.log,
                    env=env,
                )
            else:
                table(raw, ["scaffold", "start_position", "end_position", "amg_flags", "auxiliary_score"], [])
            normalized = work / "normalized.tsv"
            normalize(raw, mapping, query, normalized)
            merged = work / "merged.tsv"
            merge(
                result,
                normalized,
                mapping,
                query,
                merged,
                out / "context_receipt.json",
                min_length_bp=settings["dramv_min_length_bp"],
            )
            result = merged
            for item in context.iterdir():
                if item.is_file():
                    copy(item, out / item.name)
    copy(result, out / "native.tsv")
    rows, key = native_rows(result, a.tool)
    evidence = []
    for row in rows:
        identifier = row[key]
        if a.tool == "genomad":
            entity_type, parent, start, end = genomad_identity(row, lengths)
        elif identifier in allowed:
            entity_type = "protein" if a.tool == "eggnog" else "sequence"
            parent, start, end = identifier, 1, lengths[identifier]
        else:
            raise ValueError(f"{a.tool} references unknown input ID: {identifier}")
        evidence.append(
            dict(
                entity_id=identifier,
                entity_type=entity_type,
                tool=a.tool,
                # The IMG/VR alignment string stays in native.tsv only (it can be kilobytes per HSP).
                evidence_json=json.dumps({k: v for k, v in row.items() if k != "btop"}, sort_keys=True),
                parent_id=parent,
                region_start=start,
                region_end=end,
            )
        )
    details = {}
    if a.tool == "genomad":
        if len({row["entity_id"] for row in evidence}) != len(evidence):
            raise ValueError("geNomad virus summary lists a sequence or provirus twice")
        kinds = ("sequence", "provirus_region")
        details["virus_records"] = {
            kind: sum(row["entity_type"] == kind for row in evidence) for kind in kinds
        }
    table(out / "evidence.tsv", EVIDENCE_FIELDS, evidence)
    status(
        out / "status.json",
        "succeeded" if rows else "no_hits",
        tool=a.tool,
        records=len(rows),
        input_records=len(allowed),
        context_supported=bool(a.tool == "dramv" and settings["dramv_context"]),
        native_work=str(work),
        **details,
    )


if __name__ == "__main__":
    main()
