"""DRAM-v T flag re-derivation follows DRAM's own scaffold-wide rule (audit V06).

DRAM 1.4.6 ``get_metabolic_flags`` (``mag_annotator/annotate_vgfs.py``) gives ``T`` to every gene
of a scaffold on which any gene ``is_transposon``; ``F`` (within 5 kb of a contig end) is set
independently. The correction used to add ``T`` only to the gene with a bare transposon PFAM hit,
replaced a lone ``F`` by ``T`` and left that gene's ``is_transposon`` as ``False``. Audit case: two
genes ``F`` (the transposon ORF) and ``M`` on one scaffold gave ``T``, ``M``; DRAM's meaning is
``FT``, ``MT``. The consumers that read ``is_transposon`` (AMG neighbour columns, the result-summary
AMG context and the MGE summary) must then see the transposon gene, and only it.
"""

import csv
import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow/scripts"
sys.path.insert(0, str(SCRIPTS))
from annotation.dramv_flags import correct_flags  # noqa: E402
from evidence.amg_context import add_context  # noqa: E402
from summary.source_extensions import build_amg_context  # noqa: E402

CELL_ENTRY = {"GH23"}
TRANSPOSON = {"PF01609"}
FIELDS = [
    "",
    "scaffold",
    "gene_position",
    "start_position",
    "end_position",
    "kegg_hit",
    "pfam_hits",
    "cazy_best_hit",
    "is_transposon",
    "amg_flags",
]


def gene(name, scaffold, position, flags, pfam="", cazy="", transposon="False"):
    start = 1 + (position - 1) * 1000
    return {
        "": name,
        "scaffold": scaffold,
        "gene_position": str(position),
        "start_position": str(start),
        "end_position": str(start + 899),
        "kegg_hit": "",
        "pfam_hits": pfam,
        "cazy_best_hit": cazy,
        "is_transposon": transposon,
        "amg_flags": flags,
    }


def audit_rows():
    """The audit's two genes on v1 (the F gene is the transposon ORF), plus an untouched scaffold v2."""
    return [
        gene("v1_1", "v1", 1, "F", pfam="PF01609"),
        gene("v1_2", "v1", 2, "M"),
        gene("v2_1", "v2", 1, "M", cazy="GH23.hmm"),
        gene("v2_2", "v2", 2, "F"),
    ]


def by_gene(rows, column):
    return {row[""]: row[column] for row in rows}


def test_audit_case_gives_t_to_the_whole_scaffold_and_keeps_f():
    result = correct_flags(audit_rows(), FIELDS, CELL_ENTRY, TRANSPOSON)
    assert by_gene(result.rows, "amg_flags") == {"v1_1": "FT", "v1_2": "MT", "v2_1": "MA", "v2_2": "F"}
    assert by_gene(result.rows, "amg_flags_native") == {"v1_1": "F", "v1_2": "M", "v2_1": "M", "v2_2": "F"}


def test_is_transposon_names_the_transposon_gene_and_keeps_the_native_value():
    result = correct_flags(audit_rows(), FIELDS, CELL_ENTRY, TRANSPOSON)
    assert by_gene(result.rows, "is_transposon") == {
        "v1_1": "True",
        "v1_2": "False",
        "v2_1": "False",
        "v2_2": "False",
    }
    assert set(by_gene(result.rows, "is_transposon_native").values()) == {"False"}
    # Every T lies on a scaffold with an is_transposon gene, and every such scaffold is all T.
    transposon_scaffolds = {row["scaffold"] for row in result.rows if row["is_transposon"] == "True"}
    assert {row["scaffold"] for row in result.rows if "T" in row["amg_flags"]} == transposon_scaffolds
    assert all("T" in row["amg_flags"] for row in result.rows if row["scaffold"] in transposon_scaffolds)


def test_audit_trail_names_the_transposon_gene_behind_each_gained_t():
    result = correct_flags(audit_rows(), FIELDS, CELL_ENTRY, TRANSPOSON)
    gained = {row["gene"]: row for row in result.gained}
    assert gained["v1_2"]["gained_flags"] == "T" and gained["v1_2"]["scaffold_transposon_genes"] == "v1_1"
    assert gained["v2_1"]["gained_flags"] == "A" and gained["v2_1"]["scaffold_transposon_genes"] == ""
    counts = {flag: (result.native_counts[flag], result.corrected_counts[flag]) for flag in "FMTA"}
    assert counts == {"F": (2, 2), "M": (2, 2), "T": (0, 2), "A": (0, 1)}


def test_native_bracketed_transposon_and_existing_t_are_unchanged_and_idempotent():
    rows = [
        gene("v3_1", "v3", 1, "T", pfam="Transposase DDE [PF01609.24]", transposon="True"),
        gene("v3_2", "v3", 2, "MT"),
    ]
    once = correct_flags(rows, FIELDS, CELL_ENTRY, TRANSPOSON)
    assert by_gene(once.rows, "amg_flags") == {"v3_1": "T", "v3_2": "MT"} and not once.gained
    twice = correct_flags(
        correct_flags(audit_rows(), FIELDS, CELL_ENTRY, TRANSPOSON).rows,
        FIELDS + ["amg_flags_native", "is_transposon_native"],
        CELL_ENTRY,
        TRANSPOSON,
    )
    assert by_gene(twice.rows, "amg_flags") == {"v1_1": "FT", "v1_2": "MT", "v2_1": "MA", "v2_2": "F"}
    assert by_gene(twice.rows, "amg_flags_native")["v1_1"] == "F" and not twice.gained
    assert by_gene(twice.rows, "is_transposon_native")["v1_1"] == "False"


def write_tsv(path, fields, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    return path


def read_tsv(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def corrected_table(tmp_path):
    """dramv_flags.py as the rule runs it, against DRAM's constants from a stand-in mag_annotator."""
    site = tmp_path / "site/mag_annotator"
    site.mkdir(parents=True)
    (site / "__init__.py").write_text("")
    (site / "annotate_vgfs.py").write_text("CELL_ENTRY_CAZYS = {'GH23'}\nTRANSPOSON_PFAMS = {'PF01609'}\n")
    native = write_tsv(tmp_path / "native.tsv", FIELDS, audit_rows())
    out = tmp_path / "annotations.tsv"
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "annotation/dramv_flags.py"),
            "--native",
            str(native),
            "--output",
            str(out),
            "--audit",
            str(tmp_path / "flag_correction"),
        ],
        capture_output=True,
        text=True,
        env={**os.environ, "PYTHONPATH": str(tmp_path / "site")},
    )
    assert result.returncode == 0, result.stderr
    return out


def test_cli_writes_scaffold_t_native_columns_and_counts(tmp_path):
    out = corrected_table(tmp_path)
    rows = read_tsv(out)
    assert [(row["amg_flags"], row["is_transposon"]) for row in rows] == [
        ("FT", "True"),
        ("MT", "False"),
        ("MA", "False"),
        ("F", "False"),
    ]
    assert list(rows[0])[-2:] == ["amg_flags_native", "is_transposon_native"]
    status = json.loads((tmp_path / "flag_correction/status.json").read_text())
    assert status["transposon_scaffolds"] == 1 and status["is_transposon_set"] == 1
    delta = {row["flag"]: row for row in read_tsv(tmp_path / "flag_correction/flag_delta.tsv")}
    assert (delta["T"]["native_count"], delta["T"]["corrected_count"]) == ("0", "2")
    assert (delta["F"]["native_count"], delta["F"]["corrected_count"]) == ("2", "2")


def test_neighbour_columns_see_the_transposon_gene(tmp_path):
    out = corrected_table(tmp_path)
    genes = write_tsv(
        tmp_path / "genes.tsv",
        ["scaffold", "start_position", "end_position"],
        [{"scaffold": "v1", "start_position": "1001", "end_position": "1900"}],
    )
    # A bare accession does not match the mobile-gene text; only is_transposon names the ORF.
    add_context(genes, out, None, None, 5000, 1, "transpos|integrase")
    context = read_tsv(genes)[0]
    assert context["near_mobile_gene"] == "true" and context["nearby_mobile_genes"] == "1-900"
    amg = [{"scaffold": "v1", "gene_position": "2", "amg_flags": "MT", "evidence_tier": "review"}]
    build_amg_context(amg, read_tsv(out), {}, tmp_path, 1)
    left = read_tsv(tmp_path / "amg_context.tsv")[0]["left_neighbors"]
    assert left == "1|||PF01609|FT|True"


def test_mge_summary_counts_the_transposon_gene_only(tmp_path):
    out = corrected_table(tmp_path)
    abundance = tmp_path / "wide.tsv"
    abundance.write_text("vOTU\ts1\nv1\t2\nv2\t3\n")
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "evidence/build_mge_evidence.py"),
            "--annotation",
            str(out),
            "--abundance",
            str(abundance),
            "--outdir",
            str(tmp_path / "mge"),
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    genes = read_tsv(tmp_path / "mge/mge_gene_evidence.tsv")
    assert [(row["votu"], row["is_transposon"]) for row in genes] == [("v1", "True")]
    votu = {row["votu"]: row for row in read_tsv(tmp_path / "mge/mge_votu_summary.tsv")}
    assert votu["v1"]["dram_transposon_gene_count"] == "1" and votu["v1"]["mge_candidate_gene_count"] == "1"
