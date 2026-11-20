"""iPHoP prediction receipts and paired IMG/VR file adapters."""

import gzip
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow/scripts"
sys.path.insert(0, str(SCRIPTS))
sys.path.insert(0, str(SCRIPTS / "summary"))
sys.path.insert(0, str(SCRIPTS / "tables"))
import adapters_host as adapters  # noqa: E402
from lib.states import COMPLETED, EMPTY_CANDIDATES, NO_HITS  # noqa: E402
from tables import source_functions as source  # noqa: E402

HOST_HEADER = "Virus\tHost genus\tConfidence score\tList of methods\n"
HOST_ROWS = "v1\tg__A\t92\tmethod A\nv1\tg__B\t98\tmethod B\n"
IMGVR_HEADER = "\t".join((*source.IMGVR_LEGACY_FIELDS, "btop")) + "\n"
META_HEADER = "UVIG\tTaxonomic classification\tHost taxonomy prediction\n"
LEGACY_HSP = "v1\tuvig1|rep\t100\t4\t0\t0\t1\t4\t4\t1\t1e-20\t90\t4\t4"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def manifest(tmp_path, *, state="completed", rows=HOST_ROWS):
    catalog = tmp_path / "catalog.fna"
    catalog.write_text("" if state in {"no_viral_sequences", EMPTY_CANDIDATES} else ">v1\nACGT\n")
    record = tmp_path / "predictions.json"
    native = tmp_path / "native"
    native.mkdir()
    files = []
    if catalog.stat().st_size:
        genus = native / adapters.GENUS
        genus.write_text(HOST_HEADER + rows)
        genome = native / adapters.GENOME
        genome.write_text("Virus\tHost genome\n")
        files = [
            {"path": str(genus), "sha256": digest(genus)},
            {"path": f"native/{genome.name}", "sha256": digest(genome)},
        ]
    record.write_text(
        json.dumps({"schema_version": 1, "status": state, "query_sha256": digest(catalog), "files": files})
    )
    return record, catalog, native


def test_iphop_adapter_preserves_ranking_and_legacy_completed_state(tmp_path):
    record, catalog, native = manifest(tmp_path, state="succeeded")
    genus = native / adapters.GENUS
    expected = source.read_iphop(genus)
    assert expected["v1"]["iphop_host_genus"] == "B"
    assert expected["v1"]["iphop_candidate_count"] == "2"
    assert adapters.read_iphop_tsv(genus) == expected
    assert adapters.read_iphop_record(record, catalog, native_dir=native) == (expected, COMPLETED)


@pytest.mark.parametrize(
    "change,message",
    [
        ("catalog", "query checksum"),
        ("genus", "output checksum"),
        ("genome", "output checksum"),
        ("malformed", "schema version"),
        ("missing_member", "both genus and genome"),
        ("wrong_root", "unsafe iPHoP output"),
    ],
)
def test_iphop_unchanged_ids_do_not_hide_bad_receipts(tmp_path, change, message):
    record, catalog, native = manifest(tmp_path)
    if change in {"catalog", "genus", "genome"}:
        replaced = {"catalog": catalog, "genus": native / adapters.GENUS, "genome": native / adapters.GENOME}
        file = replaced[change]
        data = file.read_text()
        replacement = {"catalog": ("ACGT", "AAAT"), "genus": ("g__B", "g__C"), "genome": ("genome", "tissue")}
        file.write_text(data.replace(*replacement[change]))
        assert file.stat().st_size == len(data)
    else:
        data = json.loads(record.read_text())
        if change == "malformed":
            data["schema_version"] = True
        elif change == "missing_member":
            data["files"].pop()
        else:
            file = tmp_path / adapters.GENUS
            file.write_bytes((native / adapters.GENUS).read_bytes())
            data["files"][0]["path"] = str(file)
        record.write_text(json.dumps(data))
    with pytest.raises(ValueError, match=message):
        adapters.read_iphop_record(record, catalog, native_dir=native)


@pytest.mark.parametrize(
    "status,state", [("no_viral_sequences", EMPTY_CANDIDATES), (NO_HITS, NO_HITS), (COMPLETED, COMPLETED)]
)
def test_iphop_reads_header_only_and_native_empty_inputs(tmp_path, status, state):
    record, catalog, native = manifest(tmp_path, state=status, rows="")
    assert adapters.read_iphop_record(record, catalog, native_dir=native) == ({}, state)


def test_iphop_binds_empty_producer_manifest_to_original_gzip_bytes(tmp_path):
    catalog, out = tmp_path / "catalog.fna.gz", tmp_path / "prediction"
    catalog.write_bytes(gzip.compress(b"\n", mtime=0))
    subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "host/iphop.py"),
            "predict",
            "--query",
            str(catalog),
            "--database",
            "unused",
            "--out",
            str(out),
        ],
        check=True,
        capture_output=True,
    )
    record = out / "predictions.json"
    assert adapters.read_iphop_record(record, catalog, native_dir=out / "native") == ({}, EMPTY_CANDIDATES)
    # Same parsed catalog after recompression, but the producer committed to the original bytes.
    catalog.write_bytes(gzip.compress(b"\n", mtime=1))
    with pytest.raises(ValueError, match="query checksum"):
        adapters.read_iphop_record(record, catalog, native_dir=out / "native")


@pytest.mark.parametrize(
    "body,message",
    [
        ("Virus\tHost genome\nv1\tx\n", "Host genus"),
        (HOST_HEADER + "v1\tg__A\t95\n", "ragged"),
        (HOST_HEADER + "v1\tg__A\tNaN\tx\n", "confidence score"),
        (HOST_HEADER + "v1\tg__A\t95\tx\nv1\tg__A\t90\ty\n", "duplicate virus/genus"),
    ],
)
def test_imported_iphop_rejects_malformed_or_ambiguous_rows(tmp_path, body, message):
    file = tmp_path / "iphop.tsv"
    file.write_text(body)
    with pytest.raises(ValueError, match=message):
        adapters.read_iphop_tsv(file)


def read_imgvr(blast, metadata, state=COMPLETED, *, expected=None):
    return adapters.read_imgvr_bundle(
        blast,
        metadata,
        expected={"v1": 4} if expected is None else expected,
        identity_percent=95,
        query_coverage_percent=85,
        state=state,
    )


@pytest.mark.parametrize("kind", ["btop", "legacy", "named_legacy"])
def test_paired_imgvr_preserves_old_and_new_alignment_arithmetic(tmp_path, kind):
    blast = tmp_path / "alignments.tsv"
    header = {
        "btop": IMGVR_HEADER,
        "legacy": "",
        "named_legacy": "\t".join(source.IMGVR_LEGACY_FIELDS) + "\n",
    }
    blast.write_text(header[kind] + LEGACY_HSP + ("\t4" if kind == "btop" else "") + "\n")
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text(META_HEADER + "uvig1\tr__Realm;f__Family\tHostA\nuvig2\t\t\n")
    hits, paired = read_imgvr(blast, metadata)
    assert hits == source.best_imgvr_hits(blast)
    assert paired == source.imgvr_metadata(metadata, {"uvig1"})
    assert hits["v1"]["imgvr_identity_method"] == (
        source.IMGVR_COLUMNS if kind == "btop" else source.IMGVR_QUERY_SIDE
    )


@pytest.mark.parametrize(
    "case,message",
    [
        ("truncated", "legacy BLAST columns"),
        ("malformed_btop", "invalid BTOP alignment"),
        ("low_identity_unknown_query", "unknown catalog ID"),
        ("wrong_query_length", "inconsistent query or subject length"),
        ("duplicate_metadata", "duplicate UVIG"),
        ("absent_metadata", "missing metadata"),
        ("false_no_hits", "no_hits state has alignment rows"),
    ],
)
def test_paired_imgvr_rejects_malformed_alignments_or_metadata(tmp_path, case, message):
    blast = tmp_path / "alignments.tsv"
    metadata = tmp_path / "metadata.tsv"
    alignment = LEGACY_HSP + "\n"
    meta = "uvig1\tr__Realm;f__Family\tHostA\n"
    state = NO_HITS if case == "false_no_hits" else COMPLETED
    if case == "truncated":
        alignment = "failed\ttool\n"
    elif case == "malformed_btop":
        alignment = IMGVR_HEADER + LEGACY_HSP + "\t5\n"
    elif case == "low_identity_unknown_query":
        alignment = alignment.replace("v1\t", "v9\t").replace("\t100\t", "\t25\t")
    elif case == "wrong_query_length":
        alignment = LEGACY_HSP.removesuffix("\t4\t4") + "\t5\t4\n"
    elif case == "duplicate_metadata":
        meta *= 2
    elif case == "absent_metadata":
        meta = "uvig2\t\t\n"
    blast.write_text(alignment)
    metadata.write_text(META_HEADER + meta)
    with pytest.raises(ValueError, match=message):
        read_imgvr(blast, metadata, state)


@pytest.mark.parametrize("alignment", ["", IMGVR_HEADER])
def test_imgvr_reads_legacy_empty_and_header_only_no_hits(tmp_path, alignment):
    blast = tmp_path / "alignments.tsv"
    metadata = tmp_path / "metadata.tsv"
    blast.write_text(alignment)
    metadata.write_text(META_HEADER)
    assert read_imgvr(blast, metadata, NO_HITS) == ({}, {})


def test_imgvr_accepts_real_producer_empty_candidate_placeholder(tmp_path):
    catalog, metadata, native = tmp_path / "catalog.fna", tmp_path / "metadata.tsv", tmp_path / "native"
    catalog.touch()
    metadata.write_text(META_HEADER)
    subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "annotation/run_tool.py"),
            "--tool",
            "imgvr",
            "--input",
            str(catalog),
            "--database",
            "unused",
            "--output",
            str(native),
            "--work",
            str(tmp_path / "work"),
            "--log",
            str(tmp_path / "run.log"),
            "--settings",
            "{}",
        ],
        check=True,
        capture_output=True,
    )
    assert (native / "native.tsv").read_text().splitlines() == ["status"]
    assert read_imgvr(native / "native.tsv", metadata, EMPTY_CANDIDATES, expected={}) == ({}, {})
    with pytest.raises(ValueError, match="empty-candidate state disagrees"):
        read_imgvr(native / "native.tsv", metadata, EMPTY_CANDIDATES, expected={"v1": 4})
