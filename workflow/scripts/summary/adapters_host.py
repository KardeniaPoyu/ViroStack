"""Validated iPHoP and paired IMG/VR inputs for result_summary."""

import csv
import hashlib
import io
import json
import math
from collections.abc import Mapping
from pathlib import Path

from control.identity import file_hash
from lib.fasta import read_fasta
from lib.states import COMPLETED, EMPTY_CANDIDATES, NO_HITS, public_state
import source_functions as source

GENUS = "Host_prediction_to_genus_m90.tsv"
GENOME = "Host_prediction_to_genome_m90.tsv"


def _table(path, handle, required):
    rows = csv.DictReader(handle, delimiter="\t", strict=True)
    columns = rows.fieldnames or []
    if any(not column.strip() for column in columns) or len(columns) != len(set(columns)):
        raise ValueError(f"{path}: blank or duplicate columns")
    missing = sorted(set(required) - set(columns))
    if missing:
        raise ValueError(f"{path}: missing required columns {missing}")
    for row in rows:
        if None in row or any(value is None for value in row.values()):
            raise ValueError(f"{path}:{rows.line_num}: ragged row")
        yield rows.line_num, row


def _iphop_rows(path, handle):
    seen = set()
    for number, row in _table(path, handle, ("Virus", "Host genus")):
        virus, genus = row["Virus"].strip(), row["Host genus"].strip()
        if not virus:
            raise ValueError(f"{path}:{number}: empty Virus")
        if (virus, genus) in seen:
            raise ValueError(f"{path}:{number}: duplicate virus/genus pair {virus!r}, {genus!r}")
        seen.add((virus, genus))
        score = row.get("Confidence score", "").strip()
        if score and score.lower() not in {"na", "n/a", "-"}:
            try:
                value = float(score)
            except ValueError:
                raise ValueError(f"{path}:{number}: invalid confidence score {score!r}") from None
            if not math.isfinite(value) or not 0.0 <= value <= 100.0:
                raise ValueError(f"{path}:{number}: invalid confidence score {score!r}")
        yield row


def read_iphop_tsv(path):
    """Read imported native-format genus predictions."""
    path = Path(path)
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return source.iphop_records(_iphop_rows(path, handle))


def _prediction_state(record, path):
    def normalize(label):
        return EMPTY_CANDIDATES if label == "no_viral_sequences" else public_state(label)

    words = [record[key] for key in ("status", "state") if key in record]
    states = {normalize(word) for word in words if isinstance(word, str)}
    if not words or any(not isinstance(word, str) for word in words) or len(states) != 1:
        raise ValueError(f"{path}: missing or conflicting iPHoP prediction states")
    state = states.pop()
    if state not in {COMPLETED, EMPTY_CANDIDATES, NO_HITS}:
        raise ValueError(f"{path}: unusable iPHoP prediction state {state}")
    return state


def _prediction_files(record, path, native):
    files = record.get("files")
    if not isinstance(files, list):
        raise ValueError(f"{path}: prediction record needs a files array")
    verified = {}
    for item in files:
        if not isinstance(item, dict) or not isinstance(item.get("path"), str) or not item["path"]:
            raise ValueError(f"{path}: malformed prediction file entry")
        file = (path.parent / item["path"]).resolve()
        if file.name not in {GENUS, GENOME} or file != native / file.name or file.name in verified:
            raise ValueError(f"{path}: unexpected, repeated or unsafe iPHoP output {file}")
        if not file.is_file():
            raise ValueError(f"{path}: missing iPHoP output {file}")
        # The genus parser uses the same snapshot of bytes that the receipt validates.
        contents = file.read_bytes() if file.name == GENUS else None
        actual = file_hash(file) if contents is None else hashlib.sha256(contents).hexdigest()
        if actual != item.get("sha256"):
            raise ValueError(f"{path}: iPHoP output checksum differs for {file}")
        verified[file.name] = contents
    return verified


def read_iphop_record(path, catalog, *, native_dir=None):
    """Read a native prediction manifest and bind predictions to the original catalog bytes."""
    path = Path(path).resolve()
    record = json.loads(path.read_text(encoding="utf-8"))
    if (
        not isinstance(record, dict)
        or type(record.get("schema_version")) is not int
        or record["schema_version"] != 1
    ):
        raise ValueError(f"{path}: expected iPHoP prediction schema version 1")
    if record.get("query_sha256") != file_hash(catalog):
        raise ValueError(f"{path}: iPHoP query checksum differs from the selected catalog")
    state = _prediction_state(record, path)
    native = (path.parent / "native" if native_dir is None else Path(native_dir)).resolve()
    if native.parent != path.parent or native.name != "native":
        raise ValueError(f"{path}: expected its own native prediction directory")
    if native_dir is not None and not native.is_dir():
        raise ValueError(f"{path}: missing iPHoP native directory {native}")
    has_queries = next(read_fasta(catalog), None) is not None
    if state == EMPTY_CANDIDATES:
        if record.get("files") != [] or has_queries:
            raise ValueError(f"{path}: iPHoP empty-candidate state disagrees with the catalog or files")
        return {}, state
    if not has_queries:
        raise ValueError(f"{path}: iPHoP {state} state disagrees with the empty catalog")
    files = _prediction_files(record, path, native)
    if set(files) != {GENUS, GENOME}:
        raise ValueError(f"{path}: iPHoP record must name both genus and genome outputs")
    genus = source.iphop_records(_iphop_rows(native / GENUS, io.StringIO(files[GENUS].decode("utf-8-sig"))))
    if state == NO_HITS and genus:
        raise ValueError(f"{path}: iPHoP no-hit state has genus predictions")
    return genus, state


def _validate_alignments(path, rows, use_btop, expected):
    query_lengths, subject_lengths = {}, {}
    for row in rows:
        query, target = row["qseqid"], row["sseqid"]
        line = row["_line"]
        if query not in expected or not target.split("|", 1)[0].strip():
            raise ValueError(f"{path}:{line}: unknown catalog ID or blank subject {query!r}, {target!r}")

        try:
            qlen, slen, length = (int(row[key]) for key in ("qlen", "slen", "length"))
            qstart, qend, sstart, send = (int(row[key]) for key in ("qstart", "qend", "sstart", "send"))
            pident, bitscore, evalue = (float(row[key]) for key in ("pident", "bitscore", "evalue"))
        except ValueError:
            raise ValueError(f"{path}:{line}: invalid numeric BLAST column") from None
        if not (
            length > 0
            and 1 <= qstart <= qlen
            and 1 <= qend <= qlen
            and 1 <= sstart <= slen
            and 1 <= send <= slen
            and 0 <= pident <= 100
            and math.isfinite(bitscore)
            and bitscore >= 0
            and math.isfinite(evalue)
            and evalue >= 0
        ):
            raise ValueError(f"{path}:{line}: invalid BLAST score, length or alignment coordinates")
        if (
            (isinstance(expected, Mapping) and qlen != expected[query])
            or query_lengths.get(query, qlen) != qlen
            or subject_lengths.get(target, slen) != slen
        ):
            raise ValueError(f"{path}:{line}: inconsistent query or subject length")
        query_lengths[query], subject_lengths[target] = qlen, slen
        if use_btop:
            try:
                row["_hsp"] = source.pair_ani.Hsp(row, line)
            except (KeyError, ValueError) as error:
                raise ValueError(f"{path}:{line}: invalid BTOP alignment: {error}") from None


def _selected_metadata(path, wanted):
    found = {}
    with path.open(newline="", encoding="utf-8-sig") as handle:
        for line, row in _table(path, handle, ("UVIG",)):
            key = row["UVIG"]
            if not key.strip():
                raise ValueError(f"{path}:{line}: blank UVIG")
            if key not in wanted:
                continue
            if key in found:
                raise ValueError(f"{path}:{line}: duplicate UVIG {key}")
            found[key] = row
    missing = wanted - found.keys()
    if missing:
        raise ValueError(f"{path}: missing metadata for designated UVIGs {sorted(missing)[:10]}")
    return found


def read_imgvr_bundle(alignments, metadata, *, expected, identity_percent, query_coverage_percent, state):
    """Read compatible old/new BLAST and metadata as one source, preserving existing target ranking."""
    path = Path(alignments)
    empty = state == EMPTY_CANDIDATES
    if empty and expected:
        raise ValueError(f"{path}: IMG/VR empty-candidate state disagrees with the catalog")
    table, use_btop = source.imgvr_rows(path, strict=True, allow_empty_marker=empty)
    if table and state in {EMPTY_CANDIDATES, NO_HITS}:
        raise ValueError(f"{path}: IMG/VR {state} state has alignment rows")
    _validate_alignments(path, table, use_btop, expected)
    hits = source.imgvr_records(
        path,
        table,
        use_btop,
        identity_percent=identity_percent,
        query_coverage_percent=query_coverage_percent,
    )
    selected = _selected_metadata(Path(metadata), {row["imgvr_uvig"] for row in hits.values()})
    return hits, selected
