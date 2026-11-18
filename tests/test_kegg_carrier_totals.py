"""KEGG category sums count a carrier vOTU once (audit V10).

A target's row counts each carrier once however many KOs it carries (unchanged). A carrier in several
targets of a layer is in each of their rows, so the rows of a matrix are not a total; the new
``kegg_layer_totals.tsv`` counts it once per layer and sample. The detail table repeats a vOTU's value
on every KO/target row; its columns now say so (``votu_tpm_repeated``, ``votu_mapped_reads_repeated``).

Case: vX carries K00001 (DRAM-v) and K00002 (eggNOG), both in map00010; vY carries K00003, in map00020
and map00030; vZ has no KO. Sample s1: vX TPM 10 (4 reads), vY 30 (6), vZ 60 (9).
"""

import csv
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "workflow/scripts/evidence/aggregate_kegg_modules.py"
MAPPING = {"K00001": ["10"], "K00002": ["10"], "K00003": ["20", "30"]}
PREFIX = {"pathway": "map000", "module": "M000", "brite": "br000"}


def read(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def aggregate(tmp_path):
    (tmp_path / "master.tsv").write_text(
        "votu\tdramv_ko_ids\teggnog_ko\nvX\tK00001\tK00002\nvY\tK00003\t\nvZ\t\t\n"
    )
    (tmp_path / "abundance.tsv").write_text(
        "sample_id\tvotu\ttpm\tmapped_reads\n"
        "s1\tvX\t10\t4\ns1\tvY\t30\t6\ns1\tvZ\t60\t9\n"
        "s2\tvX\t0\t0\ns2\tvY\t100\t20\ns2\tvZ\t0\t0\n"
    )
    (tmp_path / "metadata.tsv").write_text("sample_id\ns1\ns2\n")
    kegg = tmp_path / "mapping"
    kegg.mkdir()
    for layer, prefix in PREFIX.items():
        pairs = [(ko, prefix + target) for ko, targets in MAPPING.items() for target in targets]
        (kegg / f"ko_to_{layer}.tsv").write_text("".join(f"{ko}\t{t}\n" for ko, t in pairs))
        (kegg / f"{layer}_list.tsv").write_text(
            "".join(f"{t}\tname {t}\n" for t in sorted({t for _, t in pairs}))
        )
    out = tmp_path / "out"
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--master",
            str(tmp_path / "master.tsv"),
            "--abundance",
            str(tmp_path / "abundance.tsv"),
            "--metadata",
            str(tmp_path / "metadata.tsv"),
            "--kofam-dir",
            str(kegg),
            "--outdir",
            str(out),
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    return out


def test_a_carrier_with_two_kos_of_one_target_counts_once(tmp_path):
    # Guard: this already held before the fix.
    out = aggregate(tmp_path)
    for layer, prefix in PREFIX.items():
        for metric, expected in (("tpm", "10.0"), ("mapped_reads", "4.0")):
            rows = {row[layer]: row for row in read(out / f"kegg_{layer}_{metric}.tsv")}
            assert rows[prefix + "10"]["s1"] == expected, (layer, metric)
            assert rows[prefix + "20"]["s1"] == rows[prefix + "30"]["s1"], (layer, metric)


def test_layer_totals_count_a_carrier_in_two_targets_once(tmp_path):
    out = aggregate(tmp_path)
    totals = {(row["layer"], row["sample"]): row for row in read(out / "kegg_layer_totals.tsv")}
    for layer in PREFIX:
        s1 = totals[layer, "s1"]
        # Summing the matrix rows gives 10 + 30 + 30 = 70 TPM and 16 reads: vY counted twice.
        assert (s1["unique_carrier_tpm"], s1["unique_carrier_mapped_reads"]) == ("40.0", "10.0")
        assert (s1["carrier_votu_count"], s1["multi_target_carrier_count"]) == ("2", "1")
        s2 = totals[layer, "s2"]
        assert (s2["unique_carrier_tpm"], s2["unique_carrier_mapped_reads"]) == ("100.0", "20.0")


def test_detail_columns_say_the_value_is_the_votus_and_repeated(tmp_path):
    out = aggregate(tmp_path)
    rows = read(out / "kegg_ko_pathway_module_brite_detail.tsv")
    assert "tpm" not in rows[0] and "mapped_reads" not in rows[0]
    vx = [row for row in rows if row["votu"] == "vX" and row["sample"] == "s1" and row["layer"] == "pathway"]
    assert sorted(row["ko"] for row in vx) == ["K00001", "K00002"]  # one row per KO
    assert {row["votu_tpm_repeated"] for row in vx} == {"10.0"}  # the vOTU's TPM on each
    manifest = json.loads((out / "kegg_aggregation_manifest.json").read_text())
    assert "never summed" in manifest["detail_scope"]
    assert "counted once" in manifest["layer_totals"]
    assert "kegg_layer_totals.tsv" in manifest["output_sha256"]
