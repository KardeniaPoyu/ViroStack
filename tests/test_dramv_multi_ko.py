"""One parser for multi-KO cells, shared by `read_dramv` and the KEGG branch (audit V45).

DRAM-v writes every KO of a gene into its `ko_id` cell, so one ORF with two KOs reads `K00001,K00002`.
`read_dramv` put the whole cell into a set: that ORF gave `dramv_ko_count` 1 in annotation.tsv, while
the KEGG branch found two KOs in the same field. Both now read KO cells with `lib.cells.ko_ids`.

DRAM-v rows of the fixture and the counts worked out by hand (distinct single KOs per vOTU):

- vA: ORF a1 `K00001,K00002`                   -> 2 (was 1)
- vB: ORF b1 `K00003`, ORF b2 `K00003`         -> 1 (the same KO on two ORFs counts once)
- vC: ORF c1 `K00004,K00005`, ORF c2 `K00005`  -> 2 (was 2, but listed `K00004,K00005;K00005`)
- vD: ORF d1 without a KO                      -> 0
"""

import csv
import subprocess
import sys
from pathlib import Path

import pytest

from retained_summary_test_support import retained_input_args

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow/scripts"
sys.path.insert(0, str(SCRIPTS))

ORFS = [
    # scaffold, gene_position, ko_id
    ("vA", "1", "K00001,K00002"),
    ("vB", "1", "K00003"),
    ("vB", "2", "K00003"),
    ("vC", "1", "K00004,K00005"),
    ("vC", "2", "K00005"),
    ("vD", "1", ""),
]
EXPECTED_COUNT = {"vA": "2", "vB": "1", "vC": "2", "vD": "0"}
EXPECTED_IDS = {"vA": "K00001;K00002", "vB": "K00003", "vC": "K00004;K00005", "vD": ""}
KOS = ("K00001", "K00002", "K00003", "K00004", "K00005")


def read(path):
    with Path(path).open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_dramv(path: Path) -> Path:
    header = (
        "scaffold\tgene_position\tstart_position\tend_position\tamg_flags\tauxiliary_score\tko_id\tkegg_hit"
    )
    header += "\tis_transposon\tcontext_status\n"
    rows = [
        f"{scaffold}\t{gene}\t{int(gene) * 100 - 99}\t{int(gene) * 100}\tM\t2\t{ko}\thit\tfalse"
        "\texact_sequence_verified\n"
        for scaffold, gene, ko in ORFS
    ]
    path.write_text(header + "".join(rows))
    return path


def summarize(tmp_path: Path) -> Path:
    """annotation.tsv from the result_summary entry, as the rule calls it, with DRAM-v imported."""
    catalog = tmp_path / "catalog.fna"
    catalog.write_text("".join(f">{name}\n{'ACGT' * 100}\n" for name in EXPECTED_COUNT))
    dramv = write_dramv(tmp_path / "dramv.tsv")
    out = tmp_path / "summary"
    result = subprocess.run(
        [
            sys.executable,
            str(ROOT / "modules/result_summary/scripts/retained_build.py"),
            "--catalog",
            str(catalog),
            *retained_input_args({"dramv": str(dramv)}),
            "--metadata",
            "",
            "--out",
            str(out),
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    return out / "annotation.tsv"


@pytest.mark.parametrize(
    "cell,expected",
    [
        ("K00001,K00002", ["K00001", "K00002"]),
        ("K00002;K00001,K00002", ["K00001", "K00002"]),
        ("ko:K00001,ko:K00002", ["K00001", "K00002"]),
        ("K00001", ["K00001"]),
        ("", []),
        (None, []),
        ("-", []),
        ("NA", []),
        ("K000011", []),
    ],
)
def test_ko_cell_parser(cell, expected):
    from lib.cells import ko_ids

    assert ko_ids(cell) == expected


def test_result_summary_counts_single_kos_per_votu(tmp_path):
    rows = {row["votu"]: row for row in read(summarize(tmp_path))}
    assert {votu: row["dramv_ko_count"] for votu, row in rows.items()} == EXPECTED_COUNT
    assert {votu: row["dramv_ko_ids"] for votu, row in rows.items()} == EXPECTED_IDS
    # Genes are still counted per ORF.
    assert {votu: row["dramv_gene_count"] for votu, row in rows.items()} == {
        "vA": "1",
        "vB": "2",
        "vC": "2",
        "vD": "1",
    }


def test_kegg_branch_counts_the_same_kos_from_the_same_field(tmp_path):
    annotation = summarize(tmp_path)
    (tmp_path / "abundance.tsv").write_text(
        "sample_id\tvotu\ttpm\tmapped_reads\n" + "".join(f"s1\t{votu}\t10\t4\n" for votu in EXPECTED_COUNT)
    )
    (tmp_path / "metadata.tsv").write_text("sample_id\ns1\n")
    kegg = tmp_path / "mapping"
    kegg.mkdir()
    for layer, prefix in (
        ("pathway", "map0000"),
        ("module", "M0000"),
        ("brite", "br0000"),
    ):
        (kegg / f"ko_to_{layer}.tsv").write_text("".join(f"{ko}\t{prefix}1\n" for ko in KOS))
        (kegg / f"{layer}_list.tsv").write_text(f"{prefix}1\tname\n")
    out = tmp_path / "kegg"
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "evidence/guarded_evidence.py"),
            "kegg",
            "--script",
            str(SCRIPTS / "evidence/aggregate_kegg_modules.py"),
            "--master",
            str(annotation),
            "--abundance",
            str(tmp_path / "abundance.tsv"),
            "--metadata",
            str(tmp_path / "metadata.tsv"),
            "--kofam-dir",
            str(kegg),
            "--outdir",
            str(out),
            "--likely-bacterial-carriers",
            "keep",
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    carriers = {row["votu"]: row["ko_count"] for row in read(out / "kegg_carrier_selection.tsv")}
    summary = {row["votu"]: row["dramv_ko_count"] for row in read(annotation)}
    # vD has no KO, so it carries none in the KEGG branch either.
    assert carriers == {votu: count for votu, count in summary.items() if count != "0"}
    assert carriers == {"vA": "2", "vB": "1", "vC": "2"}


def test_per_orf_ko_cell_is_kept_in_the_gene_table(tmp_path):
    # Guard (held before the fix): the per-ORF source keeps DRAM-v's own cell; only vOTU counts parse it.
    dramv = write_dramv(tmp_path / "dramv.tsv")
    quality = tmp_path / "quality.tsv"
    quality.write_text(
        "contig_id\tcheckv_quality\tcontamination\n"
        + "".join(f"{votu}\tHigh-quality\t0\n" for votu in EXPECTED_COUNT)
    )
    wide = tmp_path / "wide.tsv"
    wide.write_text("vOTU\ts1\n" + "".join(f"{votu}\t2\n" for votu in EXPECTED_COUNT))
    out = tmp_path / "amg"
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "evidence/build_joint_amg_evidence.py"),
            "--annotations",
            str(dramv),
            "--checkv",
            str(quality),
            "--abundance",
            str(wide),
            "--abundance-policy",
            "explicit",
            "--output",
            str(out / "genes.tsv"),
            "--votu-summary",
            str(out / "votu.tsv"),
            "--qc-summary",
            str(out / "qc.tsv"),
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    genes = [(row["scaffold"], row["gene_position"], row["ko_id"]) for row in read(out / "genes.tsv")]
    assert sorted(genes) == sorted(ORFS)
