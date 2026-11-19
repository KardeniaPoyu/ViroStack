"""The KO summary counts only genes counted as AMG genes, in both tiers (decision B3-D5, audit V09).

After V09 the review rows of ``amg_ko_summary.tsv`` still counted genes with a non-metabolic flag
(A, V, P or T, or no M): their carriers, samples and TPM entered the row, and a KO carried only by
such genes had a row of its own. Now both tiers count only genes with ``counted_as_amg_gene`` true;
the others stay listed in ``genes.tsv``.

Case: vA carries K00001 at high confidence (TPM S1 5, S2 0); vB K00001 in review (S1 0, S2 50); vC
``K00001,K00002`` (M, review) and K00002 on an MT gene (S1 2, S2 0); vD K00002 on an MV gene and
K00003 on an AM gene, both review (S1 0, S2 100).
"""

import csv
import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow/scripts"
sys.path.insert(0, str(SCRIPTS))
from summary import source_branches as branch  # noqa: E402

TPM = {
    "vA": {"S1": 5, "S2": 0},
    "vB": {"S1": 0, "S2": 50},
    "vC": {"S1": 2, "S2": 0},
    "vD": {"S1": 0, "S2": 100},
}
GENES = [
    # scaffold, gene_position, flags, ko_id, tier
    ("vA", "1", "M", "K00001", "high_confidence"),
    ("vB", "1", "M", "K00001", "review"),
    ("vC", "1", "M", "K00001,K00002", "review"),
    ("vC", "2", "MT", "K00002", "review"),
    ("vD", "1", "MV", "K00002", "review"),
    ("vD", "2", "AM", "K00003", "review"),
]


def read(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def amg_rows(with_column=False):
    rows = []
    for scaffold, position, flags, ko, tier in GENES:
        row = {
            "scaffold": scaffold,
            "gene_position": position,
            "amg_flags": flags,
            "ko_id": ko,
            "evidence_tier": tier,
            # The carrier's numbers in the matrix the summary reads (checked by the extension, B4-D6).
            "max_tpm": str(max(TPM[scaffold].values())),
            "mean_tpm": str(sum(TPM[scaffold].values()) / len(TPM[scaffold])),
            "sample_count": str(sum(value > 0 for value in TPM[scaffold].values())),
        }
        if with_column:
            row["counted_as_amg_gene"] = "true" if flags in ("M",) else "false"
        rows.append(row)
    return rows


def abundance():
    return [
        {"sample_id": sample, "votu": votu, "tpm": str(value)}
        for votu, values in TPM.items()
        for sample, value in values.items()
    ]


def ko_table(tmp_path, rows):
    branch.summarize_amg(rows, abundance(), [{"votu": votu} for votu in TPM], tmp_path)
    return {
        (row["ko_id"], row["evidence_tier"]): (
            row["gene_count"],
            row["amg_gene_count"],
            row["scaffold_count"],
            row["positive_sample_count"],
            row["max_tpm_across_samples"],
        )
        for row in read(tmp_path / "amg_ko_summary.tsv")
    }


EXPECTED = {
    ("K00001", "high_confidence"): ("1", "1", "1", "1", "5"),
    ("K00001", "review"): ("2", "2", "2", "2", "50"),
    # carriers, samples and TPM: vC's composite gene only, not vC's MT gene, not vD's MV gene (S2, TPM
    # 100); gene_count counts all three genes with K00002 (B4-D16 item 3; B3-D5 gave 1)
    ("K00002", "review"): ("3", "1", "1", "1", "2"),
    # K00003 is carried only by an AM gene: no row
}


@pytest.mark.parametrize("with_column", [False, True], ids=["flags", "counted_as_amg_gene"])
def test_review_rows_count_only_amg_genes(tmp_path, with_column):
    # Before: ("K00002", "review") was ("3", "1", "2", "2", "100") and K00003 had a review row.
    assert ko_table(tmp_path, amg_rows(with_column)) == EXPECTED


def test_the_gene_table_column_decides_when_present(tmp_path):
    rows = amg_rows(with_column=True)
    rows[1]["counted_as_amg_gene"] = "false"  # vB's M gene, as a producer with another rule would say
    got = ko_table(tmp_path, rows)
    assert got[("K00001", "review")] == ("2", "1", "1", "1", "2")  # gene_count: vB and vC (B4-D16 item 3)
    rows[1]["counted_as_amg_gene"] = "maybe"
    with pytest.raises(ValueError, match="counted_as_amg_gene"):
        branch.summarize_amg(rows, abundance(), [{"votu": votu} for votu in TPM], tmp_path)


def test_carrier_table_keeps_every_candidate_and_counts_amg_genes_apart(tmp_path):
    branch.summarize_amg(amg_rows(), abundance(), [{"votu": votu} for votu in TPM], tmp_path)
    vd = {row["scaffold"]: row for row in read(tmp_path / "amg_risk.tsv")}["vD"]
    assert (vd["amg_gene_count"], vd["candidate_gene_count"], vd["ko_ids"]) == ("0", "2", "K00002;K00003")


def test_extension_status_states_the_scope_and_the_genes_left_out(tmp_path):
    annotation = tmp_path / "annotation.tsv"
    annotation.write_text("votu\n" + "".join(f"{votu}\n" for votu in TPM))
    ab = tmp_path / "abundance.tsv"
    ab.write_text(
        "sample_id\tvotu\ttpm\n"
        + "".join(f"{r['sample_id']}\t{r['votu']}\t{r['tpm']}\n" for r in abundance())
    )
    status = tmp_path / "status.json"
    status.write_text(json.dumps({"state": "succeeded", "abundance": "provided"}))
    sources = tmp_path / "sources.tsv"
    sources.write_text("source\tstate\n")
    genes = tmp_path / "genes.tsv"
    fields = list(amg_rows()[0])
    genes.write_text(
        "\t".join(fields) + "\n" + "".join("\t".join(row[f] for f in fields) + "\n" for row in amg_rows())
    )
    out = tmp_path / "out"
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "summary/extensions.py"),
            "--mode",
            "amg-summary",
            "--annotation",
            str(annotation),
            "--abundance",
            str(ab),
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
    record = json.loads((out / "amg-summary_status.json").read_text())
    assert (record["ko_genes_in_summary"], record["ko_genes_not_counted_as_amg"]) == (3, 3)
    assert {row["ko_id"] for row in read(out / "amg_ko_summary.tsv")} == {"K00001", "K00002"}
