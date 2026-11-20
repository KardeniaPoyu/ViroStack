"""annotation.tsv and amg_host_summary.tsv count AMG genes as the AMG tables do (decision B4-D7, audit V31).

``annotation.tsv``'s ``dramv_amg_gene_count`` counted every DRAM-v gene with a flag other than F alone,
also genes that carry only T, V or A, and ``amg_host_summary.tsv`` listed every vOTU of the AMG gene
table as an AMG carrier, without a tier. A synthetic carrier whose only candidate is a transposon (T)
gene had 1 in the main table and a row in the host table, while its AMG gene count was 0.

Now ``annotation.tsv`` has three counts: DRAM-v flagged genes (``dramv_flagged_gene_count``, flags
other than F alone), metabolic genes (``dramv_metabolic_gene_count``, flag M) and genes counted as AMG
(``dramv_amg_gene_count``: M and none of A, V, P, T, as ``counted_as_amg_gene``). The host table keeps
vOTUs with at least one gene counted as AMG and states their best evidence tier.

Case: vT carries one T gene (and an F gene); vM a high-confidence M gene, an MT gene and a V gene;
vR one M gene in review.
"""

import csv
import json
import subprocess
import sys
from pathlib import Path

from retained_summary_test_support import retained_input_args

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow/scripts"
sys.path.insert(0, str(SCRIPTS / "tables"))
import source_functions  # noqa: E402

DRAMV = [
    # scaffold, gene_position, amg_flags
    ("vT", "1", "T"),
    ("vT", "2", "F"),
    ("vM", "1", "M"),
    ("vM", "2", "MT"),
    ("vM", "3", "V"),
    ("vR", "1", "M"),
    ("vN", "1", ""),
]
GENES = [
    # scaffold, gene_position, amg_flags, tier, counted_as_amg_gene
    ("vT", "1", "T", "review", "false"),
    ("vM", "1", "M", "high_confidence", "true"),
    ("vM", "2", "MT", "review", "false"),
    ("vM", "3", "V", "review", "false"),
    ("vR", "1", "M", "review", "true"),
]


def write(path, fields, rows):
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(fields)
        writer.writerows(rows)
    return path


def read(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def dramv_table(tmp_path):
    return write(
        tmp_path / "dramv.tsv",
        ["scaffold", "gene_position", "start_position", "end_position", "amg_flags"],
        [[s, p, str(int(p) * 1000), str(int(p) * 1000 + 600), f] for s, p, f in DRAMV],
    )


COUNTS = (
    "dramv_flagged_gene_count",
    "dramv_metabolic_gene_count",
    "dramv_amg_gene_count",
)


def test_annotation_counts_flagged_metabolic_and_amg_genes_apart(tmp_path):
    counts = source_functions.read_dramv(dramv_table(tmp_path))
    got = {votu: tuple(counts[votu][key] for key in COUNTS) for votu in counts}
    # Before: dramv_amg_gene_count was 1 for vT (its T gene) and 3 for vM.
    assert got == {"vT": (1, 0, 0), "vM": (3, 2, 1), "vR": (1, 1, 1), "vN": (0, 0, 0)}
    assert counts["vT"]["dramv_amg_flags"] == "T"  # the flagged genes' flags stay listed


def test_annotation_table_carries_the_three_counts(tmp_path):
    catalog = tmp_path / "catalog.fna"
    catalog.write_text("".join(f">{votu}\nACGT\n" for votu in ("vM", "vN", "vR", "vT")))
    out = tmp_path / "summary"
    result = subprocess.run(
        [
            sys.executable,
            str(ROOT / "modules/result_summary/scripts/retained_build.py"),
            "--catalog",
            str(catalog),
            *retained_input_args({"dramv": str(dramv_table(tmp_path))}),
            "--out",
            str(out),
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    rows = {row["votu"]: row for row in read(out / "annotation.tsv")}
    assert tuple(rows["vT"][key] for key in COUNTS) == ("1", "0", "0")
    assert tuple(rows["vM"][key] for key in COUNTS) == ("3", "2", "1")


def test_host_table_keeps_amg_carriers_only_and_states_their_best_tier(tmp_path):
    annotation = write(
        tmp_path / "annotation.tsv",
        ["votu", "iphop_host_lineage"],
        [[votu, "d__Bacteria;g__Vibrio"] for votu in ("vM", "vN", "vR", "vT")],
    )
    abundance = write(
        tmp_path / "abundance.tsv",
        ["sample_id", "votu", "tpm"],
        [["S1", votu, value] for votu, value in (("vM", "4"), ("vN", "0"), ("vR", "0"), ("vT", "9"))],
    )
    tpm = {"vM": "4", "vR": "0", "vT": "9"}
    genes = write(
        tmp_path / "genes.tsv",
        [
            "scaffold",
            "gene_position",
            "amg_flags",
            "evidence_tier",
            "counted_as_amg_gene",
        ]
        + ["max_tpm", "mean_tpm", "sample_count", "detected_in_samples"],
        [
            [
                s,
                p,
                f,
                tier,
                counted,
                tpm[s],
                tpm[s],
                str(int(tpm[s] != "0")),
                str(tpm[s] != "0").lower(),
            ]
            for s, p, f, tier, counted in GENES
        ],
    )
    status = tmp_path / "status.json"
    status.write_text(json.dumps({"state": "succeeded", "abundance": "provided"}))
    sources = write(tmp_path / "sources.tsv", ["source", "state"], [["iphop", "provided"]])
    out = tmp_path / "out"
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "summary/extensions.py"),
            "--mode",
            "amg-host",
            "--annotation",
            str(annotation),
            "--abundance",
            str(abundance),
            "--summary-status",
            str(status),
            "--sources",
            str(sources),
            "--amg",
            str(genes),
            "--output",
            str(out),
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    rows = {row["votu"]: row for row in read(out / "amg_host_summary.tsv")}
    # Before: vT (T gene only) had a row as "present_in_amg_input", and no row had a tier.
    assert set(rows) == {"vM", "vR"}
    got = {votu: (row["best_evidence_tier"], row["amg_gene_count"]) for votu, row in rows.items()}
    assert got == {"vM": ("high_confidence", "1"), "vR": ("review", "1")}
    assert {row["candidate_host"] for row in rows.values()} == {"Vibrio"}
    assert rows["vM"]["detected_in_samples"] == "true" and rows["vR"]["detected_in_samples"] == "false"
