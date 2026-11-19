"""AMG evidence tiers come from the gene's own evidence (audit V07).

* An auxiliary score 1 to 3 that does not come from exact-sequence VirSorter2 context made the helper
  write ``high_confidence``; only the outer guard then stopped the whole run. The helper itself must
  put such a gene in ``review``.
* The tier read only CheckV's whole-sequence contamination. A gene inside a CheckV host region
  (``contamination.tsv`` region coordinates) of a sequence with 2% contamination passed. It must not
  be high confidence; a gene in the viral region of the same parent still is.
* The tier needed TPM > 0 in a sample, so adding or removing samples changed a gene's tier. Detection
  is now its own column, ``detected_in_samples``, and the tier stays.
"""

import csv
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow/scripts/evidence"
AMG = yaml.safe_load((ROOT / "config/modules/amg_evidence.yaml").read_text())
HEADER = ["", "scaffold", "start_position", "end_position", "amg_flags", "auxiliary_score", "context_status"]
EXACT = "exact_sequence_verified"
# CheckV 1.0 contamination.tsv; region_coords_bp is 1-based inclusive, "NA" without a host region.
CONTAMINATION = [
    "contig_id",
    "contig_length",
    "total_genes",
    "viral_genes",
    "host_genes",
    "provirus",
    "proviral_length",
    "host_length",
    "region_types",
    "region_lengths",
    "region_coords_bp",
    "region_coords_genes",
    "region_viral_genes",
    "region_host_genes",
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


def inputs(tmp_path, genes, quality, tpm):
    """DRAM-v genes (name, scaffold, start, end, flags, aux, context), CheckV quality and a TPM matrix."""
    annotations = write(tmp_path / "annotations.tsv", HEADER, genes)
    checkv = write(
        tmp_path / "quality_summary.tsv",
        ["contig_id", "checkv_quality", "completeness", "contamination"],
        [[name, label, "95", contamination] for name, (label, contamination) in quality.items()],
    )
    samples = sorted({sample for values in tpm.values() for sample in values})
    abundance = write(
        tmp_path / "votu_tpm.tsv",
        ["vOTU", *samples],
        [[votu, *(values[sample] for sample in samples)] for votu, values in tpm.items()],
    )
    return annotations, checkv, abundance


def wrapper(tmp_path, annotations, checkv, abundance, regions=""):
    """guarded_evidence.py amg with the arguments of rule evidence_amg."""
    out = tmp_path / "amg"
    command = [
        sys.executable,
        str(SCRIPTS / "guarded_evidence.py"),
        "amg",
        "--script",
        str(SCRIPTS / "build_joint_amg_evidence.py"),
        "--annotations",
        str(annotations),
        "--checkv",
        str(checkv),
        "--abundance",
        str(abundance),
        "--abundance-policy",
        "explicit",
        "--output",
        str(out / "genes.tsv"),
        "--votu-summary",
        str(out / "votu_summary.tsv"),
        "--qc-summary",
        str(out / "qc_summary.tsv"),
        "--carriers",
        str(out / "carrier_selection.tsv"),
        "--status",
        str(out / "status.json"),
        "--max-contamination",
        str(AMG["max_contamination"]),
        "--catalog=",
        f"--checkv-regions={regions}",
        "--flags=",
        "--end-window",
        str(AMG["contig_end_window_bp"]),
        "--mobile-window",
        str(AMG["mobile_gene_window"]),
        "--mobile-pattern",
        AMG["mobile_gene_pattern"],
        "--demote-likely-bacterial",
        "false",
        "--likely-bacterial-carriers",
        "keep",
    ]
    return subprocess.run(command, capture_output=True, text=True), out


def helper(tmp_path, annotations, checkv, abundance):
    """build_joint_amg_evidence.py alone, without the outer guard."""
    command = [
        sys.executable,
        str(SCRIPTS / "build_joint_amg_evidence.py"),
        "--annotations",
        str(annotations),
        "--checkv",
        str(checkv),
        "--abundance",
        str(abundance),
        "--abundance-policy",
        "explicit",
        "--output",
        str(tmp_path / "helper_genes.tsv"),
        "--votu-summary",
        str(tmp_path / "helper_votu.tsv"),
        "--qc-summary",
        str(tmp_path / "helper_qc.tsv"),
    ]
    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    return read(tmp_path / "helper_genes.tsv")


@pytest.mark.parametrize("context", ["ordinary_annotation_only", "not_supplied", ""])
def test_helper_itself_puts_a_non_exact_context_gene_in_review(tmp_path, context):
    genes = [["g1", "v1", "100", "900", "M", "2", context]]
    annotations, checkv, abundance = inputs(tmp_path, genes, {"v1": ("High-quality", "0")}, {"v1": {"S1": 5}})
    row = helper(tmp_path, annotations, checkv, abundance)[0]
    assert row["evidence_tier"] == "review"
    assert row["review_reason"] == "context_not_exact_sequence_verified"
    result, out = wrapper(tmp_path, annotations, checkv, abundance)
    assert result.returncode == 0, result.stderr
    assert [row["evidence_tier"] for row in read(out / "genes.tsv")] == ["review"]


def test_exact_context_gene_with_the_same_evidence_stays_high_confidence(tmp_path):
    genes = [["g1", "v1", "100", "900", "M", "2", EXACT]]
    annotations, checkv, abundance = inputs(tmp_path, genes, {"v1": ("High-quality", "0")}, {"v1": {"S1": 5}})
    row = helper(tmp_path, annotations, checkv, abundance)[0]
    assert (row["evidence_tier"], row["review_reason"]) == ("high_confidence", "")


def host_flank(tmp_path):
    """v1: 10 kb provirus parent, CheckV host flank 1-200 (2%, contamination 2 passes the 5% cut)."""
    genes = [
        ["g1", "v1", "20", "180", "M", "2", EXACT],  # inside the host flank
        ["g2", "v1", "150", "450", "M", "2", EXACT],  # crosses the host/viral boundary
        ["g3", "v1", "5000", "5600", "M", "2", EXACT],  # viral region
        ["g4", "v2", "100", "900", "M", "2", EXACT],  # no host region on v2
    ]
    quality = {"v1": ("High-quality", "2.0"), "v2": ("High-quality", "0.0")}
    files = inputs(tmp_path, genes, quality, {"v1": {"S1": 5}, "v2": {"S1": 5}})
    regions = write(
        tmp_path / "contamination.tsv",
        CONTAMINATION,
        [
            ["v1", "10000", "12", "10", "2", "Yes", "9800", "200", "host,viral", "200,9800"]
            + ["1-200,201-10000", "1-2,3-12", "0,10", "2,0"],
            ["v2", "1000", "1", "1", "0", "No", *["NA"] * 8],
        ],
    )
    return files, regions


def test_gene_in_a_checkv_host_flank_is_not_high_confidence(tmp_path):
    (annotations, checkv, abundance), regions = host_flank(tmp_path)
    result, out = wrapper(tmp_path, annotations, checkv, abundance, regions)
    assert result.returncode == 0, result.stderr
    rows = {row["start_position"]: row for row in read(out / "genes.tsv")}
    got = {start: (row["checkv_region"], row["evidence_tier"]) for start, row in rows.items()}
    assert got == {
        # B4-D8 (audit V32) named the four states; before: host, host, viral, viral.
        "20": ("host_region", "review"),
        "150": ("host_region", "review"),
        "5000": ("viral_region", "high_confidence"),
        "100": ("no_host_region", "high_confidence"),
    }
    assert rows["20"]["review_reason"] == "gene_in_checkv_host_region"
    status = yaml.safe_load((out / "status.json").read_text())
    assert status["checkv_regions"] == "checked" and status["genes_in_checkv_host_region"] == 2
    votu = {row["scaffold"]: row for row in read(out / "votu_summary.tsv")}
    assert votu["v1"]["high_confidence_gene_count"] == "1" and votu["v1"]["review_gene_count"] == "2"


def test_without_region_table_the_check_is_stated_not_checked(tmp_path):
    (annotations, checkv, abundance), _ = host_flank(tmp_path)
    result, out = wrapper(tmp_path, annotations, checkv, abundance)
    assert result.returncode == 0, result.stderr
    assert {row["checkv_region"] for row in read(out / "genes.tsv")} == {"not_checked"}
    assert yaml.safe_load((out / "status.json").read_text())["checkv_regions"] == "not_checked"


def test_region_table_must_cover_the_candidates_and_be_well_formed(tmp_path):
    (annotations, checkv, abundance), regions = host_flank(tmp_path)
    lines = regions.read_text().splitlines()
    regions.write_text("\n".join(lines[:2]) + "\n")  # v2 missing
    result, _ = wrapper(tmp_path, annotations, checkv, abundance, regions)
    assert result.returncode != 0 and "missing from the CheckV contamination table" in result.stderr
    regions.write_text("\n".join([lines[0], lines[1].replace("1-200,", "200-1,"), lines[2]]) + "\n")
    result, _ = wrapper(tmp_path, annotations, checkv, abundance, regions)
    assert result.returncode != 0 and "invalid CheckV region coordinates" in result.stderr


def test_adding_or_removing_samples_does_not_change_the_tier(tmp_path):
    genes = [
        ["g1", "v1", "100", "900", "M", "2", EXACT],  # high confidence
        ["g2", "v2", "100", "900", "M", "", "ordinary_annotation_only"],  # review
        ["g3", "v3", "100", "900", "M", "2", EXACT],  # Low-quality: review
    ]
    quality = {"v1": ("High-quality", "0"), "v2": ("High-quality", "0"), "v3": ("Low-quality", "0")}
    tiers = {}
    for name, tpm in {
        "two_samples": {"v1": {"S1": 5, "S2": 0}, "v2": {"S1": 0, "S2": 3}, "v3": {"S1": 1, "S2": 0}},
        "only_S1": {"v1": {"S1": 5}, "v2": {"S1": 0}, "v3": {"S1": 1}},
        "only_S2": {"v1": {"S2": 0}, "v2": {"S2": 3}, "v3": {"S2": 0}},
    }.items():
        folder = tmp_path / name
        folder.mkdir()
        rows = helper(folder, *inputs(folder, genes, quality, tpm))
        # The tier first: the same three genes, whichever samples the run has.
        assert {row["scaffold"]: row["evidence_tier"] for row in rows} == {
            "v1": "high_confidence",
            "v2": "review",
            "v3": "review",
        }, name
        assert all("no_detectable_tpm" not in row["review_reason"] for row in rows)
        tiers[name] = rows
    # Detection, separately.
    tiers = {
        name: {row["scaffold"]: (row["evidence_tier"], row["detected_in_samples"]) for row in rows}
        for name, rows in tiers.items()
    }
    assert tiers["two_samples"] == {
        "v1": ("high_confidence", "true"),
        "v2": ("review", "true"),
        "v3": ("review", "true"),
    }
    assert tiers["only_S1"] == {
        "v1": ("high_confidence", "true"),
        "v2": ("review", "false"),
        "v3": ("review", "true"),
    }
    assert tiers["only_S2"] == {
        "v1": ("high_confidence", "false"),
        "v2": ("review", "true"),
        "v3": ("review", "false"),
    }
    votu = {row["scaffold"]: row for row in read(tmp_path / "only_S2/helper_votu.tsv")}
    assert (votu["v1"]["votu_evidence_tier"], votu["v1"]["detected_in_samples"]) == (
        "high_confidence",
        "false",
    )


@pytest.mark.skipif(not shutil.which("snakemake"), reason="Snakemake is not installed")
def test_rule_passes_catalog_quality_regions_only_with_its_own_quality_table(tmp_path):
    from test_contamination_flags import dry_run, job

    checkv = {"checkv": {"path": "db", "version": "fixture"}}
    amg = {"annotations": "dram.tsv", "abundance": "tpm.tsv"}
    modules = {"catalog_quality": {"enabled": True}, "amg_evidence": {"enabled": True, "parameters": amg}}
    result = dry_run(tmp_path, modules, checkv)
    assert result.returncode == 0, result.stdout + result.stderr
    amg_job = job(result.stdout, "evidence_amg")
    assert "--checkv-regions=" in amg_job and "catalog_quality/contamination.tsv" in amg_job
    amg["quality_summary"] = "quality.tsv"  # another CheckV run: its regions are not catalog_quality's
    result = dry_run(tmp_path, modules, checkv)
    assert result.returncode == 0, result.stdout + result.stderr
    amg_job = job(result.stdout, "evidence_amg")
    assert "--checkv-regions= " in amg_job and "contamination.tsv" not in amg_job
    amg["checkv_contamination"] = "quality.tsv"
    result = dry_run(tmp_path, modules, checkv)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "--checkv-regions=" in job(result.stdout, "evidence_amg")
    assert "--checkv-regions= " not in job(result.stdout, "evidence_amg")


def test_methods_state_the_region_rule_and_that_detection_does_not_change_tiers():
    from test_methods import run_config, settings, text

    rendered = text("amg_evidence", settings("amg_evidence"), run_config(enabled=["catalog_quality"]))
    assert "the gene not overlapping a host region that CheckV delimited on it" in rendered
    assert "did not change its tier" in rendered and "not supported" not in rendered
    supplied = settings("amg_evidence", quality_summary="q.tsv")
    assert "host region" not in text("amg_evidence", supplied, run_config(enabled=["catalog_quality"]))
    named = settings("amg_evidence", quality_summary="q.tsv", checkv_contamination="c.tsv")
    assert "host region" in text("amg_evidence", named, run_config())
