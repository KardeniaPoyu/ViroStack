"""Byte equality for the retained taxonomy and reference report branches."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
# Recorded from the b0d1969 legacy entrypoint on saved_tables only.
GOLD = {
    "taxonomy": {
        "taxonomy_composition_by_sample.tsv": "f81f9b11f6c1673f0d03d2ab256cef250825f37be3ae2dd25ea436ab3a1bcc34",
        "taxonomy_status.json": "56c26aa039e2a6278a0108e12b03b274de5de40135682e38fed61e17321cf53f",
    },
    "taxonomy-empty": {
        "taxonomy_composition_by_sample.tsv": "515a68090c8177e86e6f798ab9a0b7ac907459f807423595fc011cbb651e9312",
        "taxonomy_status.json": "8ca6f82a132989fd8610a7b1ac20002455edf3b1c0d6791a306965f1bbc64d84",
    },
    "imgvr": {
        "imgvr_status.json": "56c26aa039e2a6278a0108e12b03b274de5de40135682e38fed61e17321cf53f",
        "novelty_by_sample.tsv": "4257cd0490acba04723cac3b64929bf961a197c25bcaffb6638a6031b30dcb7c",
        "novelty_by_votu.tsv": "f554c7f749626cb114ec5b3d10e111c6113a2e0a4a2b215dddef5d2433882126",
        "novelty_threshold_manifest.tsv": "e71451259a551b93f0219fc835b6be3e8e71bf9f04f410c0b4a35f794133b880",
    },
    "imgvr-empty": {
        "imgvr_status.json": "8ca6f82a132989fd8610a7b1ac20002455edf3b1c0d6791a306965f1bbc64d84",
        "novelty_by_sample.tsv": "44681a2dc00875c00f9187fb8594eb4dcead7897693e639f039a579b0d4af8d8",
        "novelty_by_votu.tsv": "89b50f321fef3a6727ac30704b7f268731bafc6244a5aff75024caffe4ae1111",
        "novelty_threshold_manifest.tsv": "9cf405fcb6ca84d051d9be3f9869a965b849f3d8993d0ec8b3122e9dac70659e",
    },
}


def saved_tables(tmp_path, *, empty=False):
    annotation = tmp_path / "annotation.tsv"
    abundance = tmp_path / "abundance.tsv"
    summary = tmp_path / "summary.json"
    sources = tmp_path / "sources.tsv"
    annotation.write_text(
        "votu\tconsensus_family\tconsensus_genus\tconsensus_source\tconsensus_family_source\t"
        "imgvr_uvig\timgvr_pident\timgvr_qcov\timgvr_scov\timgvr_evalue\timgvr_bitscore\n"
        + (
            ""
            if empty
            else "v2\tUnclassified\tUnclassified\tunclassified\tnone\tToyB\t80\t0.70\t0.2\t1e-4\t25\n"
            "v1\tFamilyOne\tFamilyOne_Unclassified\tgeNomAD\tPhaBOX2\tToyA\t96\t0.9\t0.8\t2e-9\t50\n"
            "v3\tFamilyOne\tGenusThree\tPhaBOX2\tPhaBOX2\t\t\t\t\t\t\n"
        )
    )
    abundance.write_text(
        "sample_id\tvotu\ttpm\n"
        + ("" if empty else "S2\tv2\t0\nS1\tv3\t0\nS1\tv1\t2.25\nS2\tv1\t0\nS1\tv2\t4\nS2\tv3\t1\n")
    )
    summary.write_text(
        json.dumps({"state": "no_candidates" if empty else "succeeded", "abundance": "provided"})
    )
    state = "no_candidates" if empty else "succeeded"
    sources.write_text(f"source\tstate\ngenomad\t{state}\nphabox\t{state}\nimgvr\t{state}\n")
    return (
        "--annotation",
        str(annotation),
        "--abundance",
        str(abundance),
        "--summary-status",
        str(summary),
        "--sources",
        str(sources),
    )


def standalone(module, output, inputs, options=()):
    script = ROOT / "modules" / module / "scripts/run.py"
    return subprocess.run(
        [sys.executable, str(script), *inputs, "--output", str(output), *options],
        capture_output=True,
        text=True,
        check=False,
    )


@pytest.mark.parametrize(
    ("module", "case", "empty", "options"),
    [
        ("taxonomy_composition", "taxonomy", False, ()),
        ("taxonomy_composition", "taxonomy-empty", True, ()),
        ("reference_novelty", "imgvr", False, ("--identity", "97", "--coverage", "85")),
        ("reference_novelty", "imgvr-empty", True, ()),
    ],
)
def test_new_modules_preserve_the_pre_refactor_outputs_byte_for_byte(tmp_path, module, case, empty, options):
    inputs = saved_tables(tmp_path, empty=empty)
    output = tmp_path / "out"
    result = standalone(module, output, inputs, options)
    assert result.returncode == 0, result.stderr
    hashes = {path.name: hashlib.sha256(path.read_bytes()).hexdigest() for path in output.iterdir()}
    assert hashes == GOLD[case]


@pytest.mark.parametrize(
    ("module", "diagnostic"),
    [
        ("taxonomy_composition", "requires a selected taxonomy source"),
        ("reference_novelty", "requires an observed IMG/VR search"),
    ],
)
def test_unobserved_source_is_not_a_no_hit(tmp_path, module, diagnostic):
    inputs = saved_tables(tmp_path)
    Path(inputs[-1]).write_text("source\tstate\nimgvr\tnot_run\n")
    output = tmp_path / "out"
    result = standalone(module, output, inputs)
    assert result.returncode != 0 and diagnostic in result.stderr
    assert not output.exists()
