"""DRAM-v 1.4.6 auxiliary-flag correction: A (cell-entry CAZy) and T (transposon PFAM)."""

import csv
import json
import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from control.modules import all_rule_files  # noqa: E402

SCRIPT = ROOT / "workflow/scripts/annotation/dramv_flags.py"
sys.path.insert(0, str(ROOT / "workflow/scripts/annotation"))
from dramv_flags import NATIVE_FLAG_COLUMN, cazy_family, correct_flags, delta_rows, pfam_description_form  # noqa: E402

CELL_ENTRY = {"GH23", "GH24"}
TRANSPOSON = {"PF01609"}
FIELDS = ["", "scaffold", "amg_flags", "auxiliary_score", "cazy_best_hit", "pfam_hits"]
HEADER = "\t".join(FIELDS) + "\n"


def gene(name, flags="", cazy="", pfam=""):
    return {
        "": name,
        "scaffold": "v1",
        "amg_flags": flags,
        "auxiliary_score": "2",
        "cazy_best_hit": cazy,
        "pfam_hits": pfam,
    }


def test_cazy_family_strips_hmm_suffix_and_subfamily():
    assert cazy_family("GH23.hmm") == "GH23"
    assert cazy_family("GH23_1.hmm") == "GH23"
    assert cazy_family("GH23") == "GH23"
    assert cazy_family("nan") == "" and cazy_family("") == ""


def test_a_and_t_flags_are_added_from_dram_constants():
    rows = [
        gene("g1", "M", cazy="GH23.hmm"),
        gene("g2", "", pfam="Transposase DDE [PF01609.24]; other"),
        gene("g3", "F", pfam="PF01609"),
        gene("g4", "MK", cazy="GT2.hmm", pfam="PF00001"),
    ]
    result = correct_flags(rows, FIELDS, CELL_ENTRY, TRANSPOSON)
    # All four genes share scaffold v1, which carries transposon genes: DRAM gives T to each (V06).
    assert [row["amg_flags"] for row in result.rows] == ["MAT", "T", "FT", "MKT"]
    assert [row[NATIVE_FLAG_COLUMN] for row in result.rows] == ["M", "", "F", "MK"]
    assert [row["gained_flags"] for row in result.gained] == ["AT", "T", "T", "T"]
    assert rows[0]["amg_flags"] == "M"  # input rows untouched


def test_correction_never_removes_flags_and_is_idempotent():
    rows = [gene("g1", "MKE", cazy="GH24_3.hmm")]
    once = correct_flags(rows, FIELDS, CELL_ENTRY, TRANSPOSON)
    twice = correct_flags(once.rows, FIELDS + [NATIVE_FLAG_COLUMN], CELL_ENTRY, TRANSPOSON)
    assert once.rows == twice.rows
    assert once.rows[0]["amg_flags"] == "MKEA" and once.rows[0][NATIVE_FLAG_COLUMN] == "MKE"
    assert not twice.gained


def test_missing_source_columns_are_reported_not_guessed():
    fields = ["", "scaffold", "amg_flags", "auxiliary_score"]
    rows = [{"": "g1", "scaffold": "v1", "amg_flags": "M", "auxiliary_score": "1"}]
    result = correct_flags(rows, fields, CELL_ENTRY, TRANSPOSON)
    assert result.checks == {"A": "not_applicable_no_cazy_column", "T": "not_applicable_no_pfam_column"}
    assert result.rows[0]["amg_flags"] == "M"
    with pytest.raises(ValueError):
        correct_flags(rows, ["", "scaffold"], CELL_ENTRY, TRANSPOSON)


def test_delta_counts_per_flag():
    rows = [gene("g1", "M", cazy="GH24.hmm"), gene("g2", "M")]
    delta = {row["flag"]: row for row in delta_rows(correct_flags(rows, FIELDS, CELL_ENTRY, TRANSPOSON))}
    assert (delta["A"]["native_count"], delta["A"]["corrected_count"], delta["A"]["gained"]) == (0, 1, 1)
    assert delta["M"]["gained"] == 0 and delta["M"]["check"] == "unchanged_by_correction"


@pytest.mark.parametrize(
    "values,form",
    [
        (["Transposase [PF01609.24]"], "bracketed"),
        (["PF01609"], "bare"),
        (["PF01609", "x [PF00001.2]"], "mixed"),
        (["", "nan"], "absent"),
    ],
)
def test_pfam_description_form_flags_missing_description_database(values, form):
    rows = [gene(f"g{i}", pfam=value) for i, value in enumerate(values)]
    assert pfam_description_form(rows, FIELDS) == form


def fake_dram_site(tmp_path):
    package = tmp_path / "site/mag_annotator"
    package.mkdir(parents=True)
    (package / "__init__.py").write_text("")
    (package / "annotate_vgfs.py").write_text("CELL_ENTRY_CAZYS = {'GH23'}\nTRANSPOSON_PFAMS = {'PF01609'}\n")
    return {**os.environ, "PYTHONPATH": str(tmp_path / "site")}


def correct_file(tmp_path, text):
    native = tmp_path / "native.tsv"
    native.write_text(text)
    out = tmp_path / "annotations.tsv"
    audit = tmp_path / "flag_correction"
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--native", str(native), "--output", str(out), "--audit", str(audit)],
        capture_output=True,
        text=True,
        env=fake_dram_site(tmp_path),
    )
    return result, out, audit


def test_cli_writes_corrected_table_audit_and_status(tmp_path):
    result, out, audit = correct_file(
        tmp_path, HEADER + "g1\tv1\tM\t2\tGH23.hmm\tPF00001\ng2\tv1\tM\t1\tnan\tnan\n"
    )
    assert result.returncode == 0, result.stderr
    with out.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert [(row["amg_flags"], row[NATIVE_FLAG_COLUMN]) for row in rows] == [("MA", "M"), ("M", "M")]
    assert (audit / "gained_genes.tsv").read_text().splitlines()[1].startswith("g1\tv1\tM\tA")
    record = json.loads((audit / "status.json").read_text())
    assert record["state"] == "completed" and record["genes_gained"] == 1
    assert record["pfam_description_form"] == "bare" and record["checks"]["A"] == "rederived"


def test_cli_passes_empty_table_through_as_no_hits(tmp_path):
    result, out, audit = correct_file(tmp_path, HEADER)
    assert result.returncode == 0, result.stderr
    assert out.read_text() == HEADER.rstrip("\n") + "\t" + NATIVE_FLAG_COLUMN + "\n"
    assert json.loads((audit / "status.json").read_text())["state"] == "no_hits"


def test_cli_fails_on_missing_required_column_without_output(tmp_path):
    result, out, audit = correct_file(tmp_path, "\tscaffold\tauxiliary_score\ng1\tv1\t2\n")
    assert result.returncode != 0 and "amg_flags" in result.stderr
    assert not out.exists() and not audit.exists()


def test_amg_consumer_excludes_cell_entry_gene_after_correction(tmp_path):
    """Reproducer: DRAM 1.4.6 writes only M for a GH23 lysozyme, so it passed the no-AVPT gate."""
    header = (
        "\tscaffold\tstart_position\tend_position\tamg_flags\tauxiliary_score\tcazy_best_hit\tpfam_hits\n"
    )
    _, out, _ = correct_file(tmp_path, header + "g1\tv1\t1\t30\tM\t2\tGH23.hmm\t\n")
    quality = tmp_path / "quality.tsv"
    quality.write_text("contig_id\tcheckv_quality\tcontamination\nv1\tHigh-quality\t1\n")
    abundance = tmp_path / "wide.tsv"
    abundance.write_text("vOTU\ts1\nv1\t2\n")
    genes = tmp_path / "genes.tsv"
    result = subprocess.run(
        [
            sys.executable,
            str(ROOT / "workflow/scripts/evidence/build_joint_amg_evidence.py"),
            "--annotations",
            str(out),
            "--checkv",
            str(quality),
            "--abundance",
            str(abundance),
            "--abundance-policy",
            "explicit",
            "--output",
            str(genes),
            "--votu-summary",
            str(tmp_path / "votu.tsv"),
            "--qc-summary",
            str(tmp_path / "qc.tsv"),
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    with genes.open() as handle:
        row = next(csv.DictReader(handle, delimiter="\t"))
    assert row["evidence_tier"] != "high_confidence"
    assert "excluded_viral_structure_or_transposon_flag" in row["review_reason"]


def test_every_dramv_consumer_reads_the_corrected_table():
    """Single source of truth: rules may name the native DRAM-v table only as the correction input."""
    offenders = []
    for path in all_rule_files(ROOT):
        for number, line in enumerate(path.read_text().splitlines(), start=1):
            if (
                re.search(r"""['"]dramv['"]\s*,\s*['"]native\.tsv['"]""", line)
                and "DRAMV_NATIVE ==" not in line
            ):
                offenders.append(f"{path.relative_to(ROOT)}:{number}")
    assert offenders == []
    for name in ("annotations", "dramv_annotations"):
        for path in all_rule_files(ROOT):
            assert f"CTX.data_path(_virome_ext['{name}'])" not in path.read_text()
