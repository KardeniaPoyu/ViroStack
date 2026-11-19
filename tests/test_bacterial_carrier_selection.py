"""Keep or exclude carriers flagged likely bacterial in the AMG and KEGG summaries (audit V08).

The contamination flag ``likely_bacterial`` only travelled along as a column: the AMG tables and the
KEGG category matrices counted a function carried only by a flagged vOTU like any other. A setting
now keeps (default, unchanged results) or excludes such carriers, and both summaries list every
carrier as included, excluded or unknown (flag unresolved or not run; unknown carriers are kept).

Fixture: vA (likely_bacterial true) is the only carrier of K00001 / map00001, vB (false) carries
K00002 / map00002, vC (unresolved) carries K00003 / map00003, vD has no KO.
"""

import csv
import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow/scripts"
sys.path.insert(0, str(SCRIPTS))
from summary import source_branches as branch  # noqa: E402

AMG = yaml.safe_load((ROOT / "config/modules/amg_evidence.yaml").read_text())
FLAGS = {"vA": "true", "vB": "false", "vC": "unresolved", "vD": "false"}
KOS = {"vA": "K00001", "vB": "K00002", "vC": "K00003", "vD": ""}


def write(path, text):
    path.write_text(text)
    return path


def read(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def amg_inputs(tmp_path):
    header = "\tscaffold\tstart_position\tend_position\tamg_flags\tauxiliary_score\tko_id\tcontext_status\n"
    genes = "".join(
        f"{votu}_1\t{votu}\t100\t900\tM\t2\t{ko}\texact_sequence_verified\n" for votu, ko in KOS.items() if ko
    )
    annotations = write(tmp_path / "annotations.tsv", header + genes)
    quality = write(
        tmp_path / "quality.tsv",
        "contig_id\tcheckv_quality\tcontamination\n" + "".join(f"{v}\tHigh-quality\t0\n" for v in KOS),
    )
    tpm = write(tmp_path / "tpm.tsv", "vOTU\tS1\tS2\n" + "".join(f"{v}\t5\t1\n" for v in KOS))
    flags = write(
        tmp_path / "votu_flags.tsv",
        "votu\tlikely_bacterial\tplasmid_like\n" + "".join(f"{v}\t{f}\tfalse\n" for v, f in FLAGS.items()),
    )
    return annotations, quality, tpm, flags


def amg(tmp_path, policy, flags=True, name="amg"):
    annotations, quality, tpm, flag_table = amg_inputs(tmp_path)
    out = tmp_path / name
    command = [
        sys.executable,
        str(SCRIPTS / "evidence/guarded_evidence.py"),
        "amg",
        "--script",
        str(SCRIPTS / "evidence/build_joint_amg_evidence.py"),
        "--annotations",
        str(annotations),
        "--checkv",
        str(quality),
        "--abundance",
        str(tpm),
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
        "--checkv-regions=",
        f"--flags={flag_table if flags else ''}",
        "--end-window",
        str(AMG["contig_end_window_bp"]),
        "--mobile-window",
        str(AMG["mobile_gene_window"]),
        "--mobile-pattern",
        AMG["mobile_gene_pattern"],
        "--demote-likely-bacterial",
        "false",
        "--likely-bacterial-carriers",
        policy,
    ]
    return subprocess.run(command, capture_output=True, text=True), out


def carriers(path, key):
    return {row[key]: (row["likely_bacterial"], row["carrier_set"]) for row in read(path)}


def test_amg_default_keeps_every_carrier_and_reports_the_sets(tmp_path):
    result, out = amg(tmp_path, "keep")
    assert result.returncode == 0, result.stderr
    assert sorted(row["scaffold"] for row in read(out / "genes.tsv")) == ["vA", "vB", "vC"]
    assert carriers(out / "carrier_selection.tsv", "scaffold") == {
        "vA": ("true", "included"),
        "vB": ("false", "included"),
        "vC": ("unresolved", "unknown"),
    }
    status = json.loads((out / "status.json").read_text())
    assert status["likely_bacterial_carriers"] == "keep"
    assert status["carriers"] == {"included": 2, "excluded": 0, "unknown": 1}
    # keep is today's result: the same rows and tiers as a run without contamination flags
    result, bare = amg(tmp_path, "keep", flags=False, name="bare")
    assert result.returncode == 0, result.stderr
    tiers = [(row["scaffold"], row["evidence_tier"]) for row in read(out / "genes.tsv")]
    assert tiers == [(row["scaffold"], row["evidence_tier"]) for row in read(bare / "genes.tsv")]
    assert (out / "votu_summary.tsv").read_bytes() == (bare / "votu_summary.tsv").read_bytes()
    assert set(carriers(bare / "carrier_selection.tsv", "scaffold").values()) == {("not_run", "unknown")}


def test_amg_exclusion_removes_a_function_carried_only_by_a_flagged_carrier(tmp_path):
    result, out = amg(tmp_path, "exclude")
    assert result.returncode == 0, result.stderr
    genes = read(out / "genes.tsv")
    assert sorted((row["scaffold"], row["ko_id"]) for row in genes) == [("vB", "K00002"), ("vC", "K00003")]
    assert sorted(row["scaffold"] for row in read(out / "votu_summary.tsv")) == ["vB", "vC"]
    assert carriers(out / "carrier_selection.tsv", "scaffold")["vA"] == ("true", "excluded")
    status = json.loads((out / "status.json").read_text())
    assert status["carriers"] == {"included": 1, "excluded": 1, "unknown": 1}
    assert status["candidate_genes"] == 2
    # the result_summary AMG KO table reads genes.tsv: K00001 is gone, only legitimate carriers count
    abundance = [{"sample_id": s, "votu": v, "tpm": "5"} for s in ("S1", "S2") for v in KOS]
    branch.summarize_amg(genes, abundance, [{"votu": v} for v in KOS], tmp_path)
    kos = {row["ko_id"] for row in read(tmp_path / "amg_ko_summary.tsv")}
    assert "K00001" not in kos and {"K00002", "K00003"} <= kos


def test_amg_exclusion_needs_contamination_flags(tmp_path):
    result, _ = amg(tmp_path, "exclude", flags=False)
    assert result.returncode != 0 and "requires contamination flags" in result.stderr


def kegg_inputs(tmp_path, flagged=True):
    columns = "votu\tdramv_state\tdramv_ko_ids"
    if flagged:
        columns += "\tlikely_bacterial\tcontamination_flags_state"
    rows = []
    for votu, ko in KOS.items():
        row = f"{votu}\tsucceeded\t{ko}"
        if flagged:
            row += f"\t{FLAGS[votu]}\tsucceeded"
        rows.append(row)
    master = write(tmp_path / "master.tsv", columns + "\n" + "\n".join(rows) + "\n")
    abundance = write(
        tmp_path / "abundance.tsv",
        "sample_id\tvotu\ttpm\tmapped_reads\n"
        + "".join(f"{s}\t{v}\t{t}\t{t * 10}\n" for s, t in (("s1", 4), ("s2", 6)) for v in KOS),
    )
    metadata = write(tmp_path / "metadata.tsv", "sample_id\ns1\ns2\n")
    mapping = tmp_path / "mapping"
    mapping.mkdir(exist_ok=True)
    for layer, prefix in (("pathway", "map"), ("module", "M"), ("brite", "br")):
        write(mapping / f"ko_to_{layer}.tsv", "".join(f"K0000{i}\t{prefix}0000{i}\n" for i in (1, 2, 3)))
        write(mapping / f"{layer}_list.tsv", "".join(f"{prefix}0000{i}\tname{i}\n" for i in (1, 2, 3)))
    return master, abundance, metadata, mapping


def kegg(tmp_path, policy, flagged=True, name="kegg"):
    master, abundance, metadata, mapping = kegg_inputs(tmp_path, flagged)
    out = tmp_path / name
    command = [
        sys.executable,
        str(SCRIPTS / "evidence/guarded_evidence.py"),
        "kegg",
        "--script",
        str(SCRIPTS / "evidence/aggregate_kegg_modules.py"),
        "--master",
        str(master),
        "--abundance",
        str(abundance),
        "--metadata",
        str(metadata),
        "--kofam-dir",
        str(mapping),
        "--outdir",
        str(out),
        "--likely-bacterial-carriers",
        policy,
    ]
    return subprocess.run(command, capture_output=True, text=True), out


MATRICES = [
    f"kegg_{layer}_{metric}.tsv"
    for layer in ("pathway", "module", "brite")
    for metric in ("tpm", "mapped_reads")
]


def test_kegg_default_keeps_every_carrier_and_matches_an_unflagged_master(tmp_path):
    result, out = kegg(tmp_path, "keep")
    assert result.returncode == 0, result.stderr
    pathway = {row["pathway"]: row for row in read(out / "kegg_pathway_tpm.tsv")}
    assert set(pathway) == {"map00001", "map00002", "map00003"} and pathway["map00001"]["s2"] == "6.0"
    assert carriers(out / "kegg_carrier_selection.tsv", "votu") == {
        "vA": ("true", "included"),
        "vB": ("false", "included"),
        "vC": ("unresolved", "unknown"),
    }
    manifest = json.loads((out / "kegg_aggregation_manifest.json").read_text())
    assert manifest["likely_bacterial_carriers"] == "keep"
    assert manifest["carriers"] == {"included": 2, "excluded": 0, "unknown": 1}
    unflagged = tmp_path / "unflagged"
    unflagged.mkdir()
    result, bare = kegg(unflagged, "keep", flagged=False)
    assert result.returncode == 0, result.stderr
    for name in [*MATRICES, "kegg_ko_pathway_module_brite_detail.tsv"]:
        assert (out / name).read_bytes() == (bare / name).read_bytes(), name
    assert set(carriers(bare / "kegg_carrier_selection.tsv", "votu").values()) == {("not_run", "unknown")}


def test_kegg_exclusion_removes_a_category_carried_only_by_a_flagged_carrier(tmp_path):
    result, kept = kegg(tmp_path, "keep", name="kept")
    assert result.returncode == 0, result.stderr
    result, out = kegg(tmp_path, "exclude")
    assert result.returncode == 0, result.stderr
    for name in MATRICES:
        rows = {row[name.split("_")[1]]: row for row in read(out / name)}
        assert not any(target.endswith("00001") for target in rows), name
        before = {row[name.split("_")[1]]: row for row in read(kept / name)}
        assert all(rows[target] == before[target] for target in rows), name  # legitimate carriers unchanged
    assert "vA" not in {row["votu"] for row in read(out / "kegg_ko_pathway_module_brite_detail.tsv")}
    assert carriers(out / "kegg_carrier_selection.tsv", "votu")["vA"] == ("true", "excluded")
    manifest = json.loads((out / "kegg_aggregation_manifest.json").read_text())
    assert manifest["carriers"] == {"included": 1, "excluded": 1, "unknown": 1}


def test_kegg_exclusion_needs_flags_in_the_master_table(tmp_path):
    result, _ = kegg(tmp_path, "exclude", flagged=False)
    assert result.returncode != 0 and "needs likely_bacterial flags" in result.stderr


@pytest.mark.skipif(not shutil.which("snakemake"), reason="Snakemake is not installed")
def test_rules_pass_the_setting_and_refuse_exclusion_without_flags(tmp_path):
    from test_contamination_flags import dry_run, job

    amg_settings = {"annotations": "dram.tsv", "quality_summary": "quality.tsv", "abundance": "tpm.tsv"}
    modules = {"amg_evidence": {"enabled": True, "parameters": amg_settings}}
    result = dry_run(tmp_path, modules)
    assert result.returncode == 0, result.stdout + result.stderr
    amg_job = job(result.stdout, "evidence_amg")
    assert "--likely-bacterial-carriers keep" in amg_job and "carrier_selection.tsv" in amg_job
    amg_settings["likely_bacterial_carriers"] = "exclude"
    result = dry_run(tmp_path, modules)
    assert result.returncode != 0
    assert "likely_bacterial_carriers: exclude needs contamination flags" in result.stdout + result.stderr
    amg_settings["contamination_flags"] = "classification.tsv"
    result = dry_run(tmp_path, modules)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "--likely-bacterial-carriers exclude" in job(result.stdout, "evidence_amg")

    kegg_settings = {"enabled": True, "likely_bacterial_carriers": "exclude"}
    modules = {
        "result_summary": {"enabled": True},
        "functional_summary": {"enabled": True, "parameters": {"kegg": kegg_settings}},
    }
    databases = {"kegg_mapping": {"path": "db", "version": "fixture"}}
    for layer in ("pathway", "module", "brite"):
        write(tmp_path / f"db/ko_to_{layer}.tsv", "K00001\tx\n")
        write(tmp_path / f"db/{layer}_list.tsv", "x\tname\n")
    kegg_settings.update({"abundance": "tpm.tsv", "metadata": "tpm.tsv"})
    result = dry_run(tmp_path, modules, databases)
    assert result.returncode != 0
    assert (
        "kegg.likely_bacterial_carriers: exclude needs contamination flags" in result.stdout + result.stderr
    )
    modules["result_summary"]["parameters"] = {"imports": {"contamination_flags": "classification.tsv"}}
    result = dry_run(tmp_path, modules, databases)
    assert result.returncode == 0, result.stdout + result.stderr
    kegg_job = job(result.stdout, "evidence_kegg")
    assert "--likely-bacterial-carriers exclude" in kegg_job and "kegg_carrier_selection.tsv" in kegg_job


def test_methods_state_the_exclusion_only_when_chosen():
    from test_methods import settings, text

    assert "excluded from the AMG tables" not in text("amg_evidence", settings("amg_evidence"))
    chosen = settings("amg_evidence", likely_bacterial_carriers="exclude")
    assert "likely bacterial were excluded from the AMG tables" in text("amg_evidence", chosen)
    kegg = settings("functional_summary", kegg={"enabled": True})
    assert "contributed no orthologs" not in text("functional_summary", kegg)
    kegg = settings("functional_summary", kegg={"enabled": True, "likely_bacterial_carriers": "exclude"})
    assert "likely bacterial contributed no orthologs" in text("functional_summary", kegg)
