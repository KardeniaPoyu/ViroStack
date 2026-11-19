"""The KO table's gene_count counts every gene with the KO, next to amg_gene_count (B4-D16 item 3).

Since B3-D5 both columns of ``amg_ko_summary.tsv`` counted the same genes (those counted as AMG genes).
Per row (one KO and one evidence tier) ``gene_count`` now counts every gene of ``genes.tsv`` in that
tier with that KO, flag-excluded ones included, and ``amg_gene_count`` those counted as AMG genes; the
carriers, positive samples and maximum TPM of the row still come from the AMG genes only, and a KO with
no AMG gene in a tier still has no row there.

Case: vA K00001 M, high confidence (S1 5); vB K00001 M, review (S2 50); vC K00001 on an MT gene,
review (S1 7, S2 80); vD K00009 on an AM gene only, review.
"""

import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from summary import source_branches as branch  # noqa: E402

TPM = {
    "vA": {"S1": 5, "S2": 0},
    "vB": {"S1": 0, "S2": 50},
    "vC": {"S1": 7, "S2": 80},
    "vD": {"S1": 1, "S2": 0},
}
GENES = [
    ("vA", "M", "K00001", "high_confidence"),
    ("vB", "M", "K00001", "review"),
    ("vC", "MT", "K00001", "review"),
    ("vD", "AM", "K00009", "review"),
]


def read(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_gene_count_counts_every_gene_with_the_ko_and_amg_gene_count_the_amg_genes(tmp_path):
    amg = [
        {"scaffold": s, "amg_flags": f, "ko_id": ko, "evidence_tier": tier, "abundance_policy": "primary"}
        for s, f, ko, tier in GENES
    ]
    abundance = [
        {"sample_id": sample, "votu": votu, "tpm": str(value)}
        for votu, values in TPM.items()
        for sample, value in values.items()
    ]
    branch.summarize_amg(amg, abundance, [{"votu": votu} for votu in TPM], tmp_path)
    got = {
        (row["ko_id"], row["evidence_tier"]): (
            row["gene_count"],
            row["amg_gene_count"],
            row["scaffold_count"],
            row["positive_sample_count"],
            row["max_tpm_across_samples"],
        )
        for row in read(tmp_path / "amg_ko_summary.tsv")
    }
    assert got == {
        ("K00001", "high_confidence"): ("1", "1", "1", "1", "5"),
        # vB and vC's MT gene have K00001; carriers, samples and TPM are vB's (not vC's S1 and 80).
        # Before (B3-D5): gene_count 1.
        ("K00001", "review"): ("2", "1", "1", "1", "50"),
        # K00009 only on an AM gene: no row, as since B3-D5
    }
    assert {row["abundance_policy"] for row in read(tmp_path / "amg_ko_summary.tsv")} == {"primary"}
