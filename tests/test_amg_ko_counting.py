"""AMG gene counts and the KO summary count one set at a time (audit V09).

* ``amg_gene_count`` counted every candidate, also genes whose flags say they are not metabolic
  (A, V, P or T, or no M). It now counts M without A/V/P/T; the others stay listed with their flags.
* A composite ``ko_id`` (DRAM joins several hits of one gene with commas) was one KO of its own.
* Per KO, carriers, positive samples and maximum TPM pooled every tier, so a reader taking the
  high-confidence KOs got numbers from review carriers. The KO table now has one row per KO and tier.

Audit case: two KOs, two tiers, two samples. vA carries K00001 at high confidence (TPM S1 5, S2 0);
vB carries K00001 in review (S1 0, S2 50); vC carries ``K00001,K00002`` (M) and K00002 on a gene
flagged MT, both review (S1 2, S2 0).
"""

import csv
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow/scripts"
sys.path.insert(0, str(SCRIPTS))
from summary import source_branches as branch  # noqa: E402
from summary.source_extensions import build_amg_context  # noqa: E402

TPM = {"vA": {"S1": 5, "S2": 0}, "vB": {"S1": 0, "S2": 50}, "vC": {"S1": 2, "S2": 0}}
GENES = [
    # scaffold, gene_position, flags, ko_id, tier
    ("vA", "1", "M", "K00001", "high_confidence"),
    ("vB", "1", "M", "K00001", "review"),
    ("vC", "1", "M", "K00001,K00002", "review"),
    ("vC", "2", "MT", "K00002", "review"),
]


def read(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def amg_rows():
    return [
        {
            "scaffold": scaffold,
            "gene_position": position,
            "start_position": str(int(position) * 1000),
            "end_position": str(int(position) * 1000 + 600),
            "amg_flags": flags,
            "ko_id": ko,
            "evidence_tier": tier,
            "review_reason": "",
            "max_tpm": str(max(TPM[scaffold].values())),
            "mean_tpm": "1",
            "sample_count": "1",
        }
        for scaffold, position, flags, ko, tier in GENES
    ]


def abundance():
    return [
        {"sample_id": sample, "votu": votu, "tpm": str(value)}
        for votu, values in TPM.items()
        for sample, value in values.items()
    ]


def summaries(tmp_path):
    branch.summarize_amg(amg_rows(), abundance(), [{"votu": votu} for votu in TPM], tmp_path)
    return read(tmp_path / "amg_ko_summary.tsv"), read(tmp_path / "amg_risk.tsv")


def test_composite_ko_strings_are_split_into_single_kos(tmp_path):
    ko_rows, _ = summaries(tmp_path)
    assert {row["ko_id"] for row in ko_rows} == {"K00001", "K00002"}


def test_high_confidence_ko_numbers_come_from_high_confidence_genes_only(tmp_path):
    ko_rows, _ = summaries(tmp_path)
    # The row a reader takes for K00001 at high confidence (before the fix: the one row of K00001).
    row = next(
        row
        for row in ko_rows
        if row["ko_id"] == "K00001" and row.get("evidence_tier", "high_confidence") == "high_confidence"
    )
    got = (row["scaffold_count"], row["positive_sample_count"], row["max_tpm_across_samples"])
    assert got == ("1", "1", "5")  # vA only: positive in S1, maximum 5 (not vB's S2 and 50)


def test_ko_numbers_come_from_one_tier_and_composite_kos_are_split(tmp_path):
    ko_rows, _ = summaries(tmp_path)
    got = {
        (row["ko_id"], row["evidence_tier"]): (
            row["gene_count"],
            row["amg_gene_count"],
            row["scaffold_count"],
            row["positive_sample_count"],
            row["max_tpm_across_samples"],
        )
        for row in ko_rows
    }
    assert got == {
        # high confidence: vA alone, positive only in S1, maximum 5 (not vB's 50)
        ("K00001", "high_confidence"): ("1", "1", "1", "1", "5"),
        ("K00001", "review"): ("2", "2", "2", "2", "50"),
        # the composite string counts for K00002; the MT gene is not an AMG gene, so its carrier, samples
        # and TPM are in no KO row (B3-D5), but gene_count counts it (B4-D16 item 3; B3-D5 gave 1)
        ("K00002", "review"): ("2", "1", "1", "1", "2"),
    }


def test_carrier_tables_count_only_metabolic_genes_and_single_kos(tmp_path):
    _, carriers = summaries(tmp_path)
    vc = {row["scaffold"]: row for row in carriers}["vC"]
    assert (vc["amg_gene_count"], vc["candidate_gene_count"]) == ("1", "2")
    assert (vc["ko_count"], vc["ko_ids"]) == ("2", "K00001;K00002")
    dram = [{key: row[key] for key in ("scaffold", "gene_position", "amg_flags")} for row in amg_rows()]
    tpm = {(sample, votu): value for votu, values in TPM.items() for sample, value in values.items()}
    build_amg_context(amg_rows(), dram, tpm, tmp_path, 1)
    rows = [row for row in read(tmp_path / "amg_carrier_abundance.tsv") if row["votu"] == "vC"]
    assert {(row["amg_gene_count"], row["candidate_gene_count"]) for row in rows} == {("1", "2")}


def test_votu_summary_amg_gene_count_keeps_flagged_genes_for_review(tmp_path):
    header = "\tscaffold\tstart_position\tend_position\tamg_flags\tauxiliary_score\tko_id\n"
    genes = "".join(
        f"g{i}\tv1\t{i * 1000}\t{i * 1000 + 600}\t{flags}\t\tK0000{i}\n"
        for i, flags in enumerate(["M", "MT", "MKV", "AF", "MB"], start=1)
    )
    (tmp_path / "annotations.tsv").write_text(header + genes)
    (tmp_path / "quality.tsv").write_text("contig_id\tcheckv_quality\tcontamination\nv1\tHigh-quality\t0\n")
    (tmp_path / "tpm.tsv").write_text("vOTU\tS1\nv1\t3\n")
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "evidence/build_joint_amg_evidence.py"),
            "--annotations",
            str(tmp_path / "annotations.tsv"),
            "--checkv",
            str(tmp_path / "quality.tsv"),
            "--abundance",
            str(tmp_path / "tpm.tsv"),
            "--abundance-policy",
            "explicit",
            "--output",
            str(tmp_path / "genes.tsv"),
            "--votu-summary",
            str(tmp_path / "votu.tsv"),
            "--qc-summary",
            str(tmp_path / "qc.tsv"),
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    votu = read(tmp_path / "votu.tsv")[0]
    assert votu["amg_gene_count"] == "2"  # M and MB; MT, MKV and AF carry a non-metabolic flag
    assert (votu["candidate_gene_count"], votu["non_metabolic_flag_gene_count"]) == ("5", "3")
    genes = {row["amg_flags"]: row["counted_as_amg_gene"] for row in read(tmp_path / "genes.tsv")}
    assert genes == {"M": "true", "MT": "false", "MKV": "false", "AF": "false", "MB": "true"}
