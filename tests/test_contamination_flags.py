"""contamination_flags (likely-bacterial / plasmid-like vOTUs) and the AMG context columns.

Fixtures are hand-made geNomAD aggregated-classification and DRAM-v tables; every expected
value below is worked out from the rule, not from running the code.
"""

import csv
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

from retained_summary_test_support import retained_input_args

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from contamination import flags  # noqa: E402
from evidence import amg_context as context  # noqa: E402

SCRIPTS = ROOT / "workflow/scripts"
TEMPLATE = yaml.safe_load((ROOT / "modules/contamination_flags/config.yaml").read_text())
AMG_TEMPLATE = yaml.safe_load((ROOT / "modules/amg_evidence/config.yaml").read_text())
PATTERN = re.compile(TEMPLATE["ribosomal_protein_pattern"])
GENOMAD_HEADER = "seq_name\tchromosome_score\tplasmid_score\tvirus_score\tn_genes\n"
DRAM_HEADER = "\tscaffold\tgene_position\tstart_position\tend_position\tkegg_hit\tpfam_hits\n"


def read(path):
    with Path(path).open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def scores(virus, chromosome, plasmid):
    return {
        "virus_score": virus,
        "chromosome_score": chromosome,
        "plasmid_score": plasmid,
    }


def test_template_holds_the_original_rule():
    assert TEMPLATE["min_ribosomal_protein_genes"] == 3
    assert TEMPLATE["ribosomal_protein_columns"] == ["kegg_hit", "pfam_hits"]


@pytest.mark.parametrize(
    "text,expected",
    [
        ("50S ribosomal protein L2 [K02886]", True),
        ("Ribosomal_S7", True),
        ("30S ribosomal protein S12", True),
        ("ribosomal RNA small subunit methyltransferase", False),
        ("RIBOSOMAL PROTEIN L2", False),
        ("ribosomal protein L", False),
    ],
)
def test_ribosomal_pattern_is_the_original_expression(text, expected):
    assert bool(PATTERN.search(text)) is expected


@pytest.mark.parametrize(
    "values,genes,likely,plasmid,flag_text",
    [
        (scores(0.2, 0.7, 0.1), 0, "true", "false", "likely_bacterial"),
        (scores(0.9, 0.05, 0.05), 3, "true", "false", "likely_bacterial"),
        (scores(0.3, 0.1, 0.6), 2, "false", "true", "plasmid_like"),
        (scores(0.9, 0.05, 0.05), 2, "false", "false", "none"),
        # chromosome == virus is not "exceeds"
        (scores(0.5, 0.5, 0.0), 0, "false", "false", "none"),
        # bacterial wins over plasmid: plasmid_like requires not likely_bacterial
        (scores(0.1, 0.5, 0.4), 0, "true", "false", "likely_bacterial"),
    ],
)
def test_rule_with_both_sources(values, genes, likely, plasmid, flag_text):
    row = flags.classify("v1", {"v1": values}, {"v1": genes}, 3)
    assert (row["likely_bacterial"], row["plasmid_like"], row["flags"]) == (
        likely,
        plasmid,
        flag_text,
    )
    assert row["genomad_criterion"] == row["ribosomal_criterion"] == "completed"
    assert row["ribosomal_protein_genes"] == genes


def test_genomad_unavailable_is_unresolved_not_negative():
    row = flags.classify("v1", None, {"v1": 1}, 3)
    assert row["genomad_criterion"] == "not_applicable"
    assert row["likely_bacterial"] == "unresolved"
    assert row["plasmid_like"] == "not_applicable"
    assert row["genomad_virus_score"] is None
    assert "geNomAD not_applicable" in row["reason"]
    hit = flags.classify("v1", None, {"v1": 4}, 3)
    assert hit["likely_bacterial"] == "true" and "4 ribosomal-protein genes >= 3" in hit["reason"]


def test_dramv_unavailable_is_unresolved_not_negative():
    row = flags.classify("v1", {"v1": scores(0.9, 0.05, 0.05)}, None, 3)
    assert row["ribosomal_criterion"] == "not_applicable"
    assert row["ribosomal_protein_genes"] is None
    assert (row["likely_bacterial"], row["plasmid_like"], row["flags"]) == (
        "unresolved",
        "false",
        "none",
    )
    plasmid = flags.classify("v1", {"v1": scores(0.2, 0.1, 0.7)}, None, 3)
    assert plasmid["plasmid_like"] == "unresolved"
    chromosome = flags.classify("v1", {"v1": scores(0.2, 0.7, 0.1)}, None, 3)
    assert chromosome["likely_bacterial"] == "true"


def test_vOTU_absent_from_genomad_is_not_applicable():
    row = flags.classify("v2", {"v1": scores(0.9, 0.05, 0.05)}, {"v2": 0}, 3)
    assert row["genomad_criterion"] == "not_applicable" and row["likely_bacterial"] == "unresolved"
    assert row["ribosomal_protein_genes"] == 0 and row["ribosomal_criterion"] == "completed"
    assert "vOTU absent from classification" in row["reason"]


def test_vOTU_absent_from_dramv_is_not_applicable_not_zero():
    # DRAM-v skips contigs below its minimum size; the source script counted them as 0 genes.
    row = flags.classify("v1", {"v1": scores(0.9, 0.05, 0.05)}, {"v2": 5}, 3)
    assert row["ribosomal_criterion"] == "not_applicable" and row["ribosomal_protein_genes"] is None
    assert row["likely_bacterial"] == "unresolved"
    assert "vOTU absent from DRAM-v annotation" in row["reason"]
    chromosome = flags.classify("v1", {"v1": scores(0.2, 0.7, 0.1)}, {"v2": 5}, 3)
    assert chromosome["likely_bacterial"] == "true"


def test_count_ribosomal_keeps_annotated_zero(tmp_path):
    dram = tmp_path / "dram.tsv"
    rows = [
        ("v1", "terminase", ""),
        ("v1", "", "Ribosomal_L2"),
        ("v2", "portal protein", ""),
    ]
    lines = [f"g{i}\t{v}\t{i}\t1\t3\t{k}\t{p}" for i, (v, k, p) in enumerate(rows)]
    dram.write_text(DRAM_HEADER + "\n".join(lines) + "\n")
    counts = flags.count_ribosomal(dram, {"v1", "v2", "v3"}, PATTERN, ["kegg_hit", "pfam_hits"])
    assert counts == {"v1": 1, "v2": 0}


def write_inputs(tmp_path):
    catalog = tmp_path / "catalog.fna"
    catalog.write_text(">v1\nACGT\n>v2\nACGT\n>v3\nACGT\n>v4\nACGT\n")
    genomad = tmp_path / "classification.tsv"
    genomad.write_text(
        GENOMAD_HEADER + "v1\t0.6000\t0.1000\t0.3000\t5\nv2\t0.0500\t0.0500\t0.9000\t9\n"
        "v3\t0.0100\t0.6000\t0.3900\t4\nv4\t0.0100\t0.0100\t0.9800\t2\n"
    )
    dram = tmp_path / "dram.tsv"
    # v4 has no DRAM-v rows (as for a contig below DRAM-v's minimum size)
    genes = [
        ("v1", "DNA polymerase", ""),
        ("v2", "50S ribosomal protein L2", ""),
        ("v2", "", "Ribosomal_S7"),
        ("v2", "30S ribosomal protein S12", "Ribosomal_S12"),
        ("v2", "terminase", ""),
        ("v3", "ribosomal protein L7", ""),
    ]
    lines = [f"g{i}\t{v}\t{i}\t1\t3\t{k}\t{p}" for i, (v, k, p) in enumerate(genes)]
    dram.write_text(DRAM_HEADER + "\n".join(lines) + "\n")
    return catalog, genomad, dram


def execute(tmp_path, catalog, genomad="", dram=""):
    out = tmp_path / "out"
    command = [
        sys.executable,
        str(SCRIPTS / "contamination/flags.py"),
        "--catalog",
        str(catalog),
        "--genomad",
        str(genomad),
        "--dramv",
        str(dram),
        "--min-ribosomal-genes",
        "3",
        "--ribosomal-pattern",
        TEMPLATE["ribosomal_protein_pattern"],
        "--ribosomal-columns",
        *TEMPLATE["ribosomal_protein_columns"],
        "--outdir",
        str(out),
    ]
    return subprocess.run(command, capture_output=True, text=True), out


def test_cli_both_sources(tmp_path):
    catalog, genomad, dram = write_inputs(tmp_path)
    result, out = execute(tmp_path, catalog, genomad, dram)
    assert result.returncode == 0, result.stderr
    rows = {row["votu"]: row for row in read(out / "votu_flags.tsv")}
    assert list(read(out / "votu_flags.tsv")[0]) == flags.FIELDS
    assert (rows["v4"]["likely_bacterial"], rows["v4"]["ribosomal_protein_genes"]) == (
        "unresolved",
        "NA",
    )
    assert (rows["v4"]["plasmid_like"], rows["v4"]["flags"]) == ("false", "none")
    assert rows["v1"]["flags"] == "likely_bacterial" and rows["v1"]["ribosomal_protein_genes"] == "0"
    assert rows["v2"]["flags"] == "likely_bacterial" and rows["v2"]["ribosomal_protein_genes"] == "3"
    assert rows["v2"]["reason"] == "3 ribosomal-protein genes >= 3"
    assert rows["v3"]["flags"] == "plasmid_like" and rows["v3"]["ribosomal_protein_genes"] == "1"
    assert rows["v3"]["genomad_plasmid_score"] == "0.6"
    status = json.loads((out / "status.json").read_text())
    assert status["state"] == "completed" and status["likely_bacterial"] == 2 and status["plasmid_like"] == 1
    assert (
        status["unresolved"],
        status["genomad_scored"],
        status["dramv_annotated"],
    ) == (1, 4, 3)


def test_cli_one_source_marks_the_other_not_applicable(tmp_path):
    catalog, genomad, dram = write_inputs(tmp_path)
    result, out = execute(tmp_path, catalog, genomad=genomad)
    assert result.returncode == 0, result.stderr
    rows = {row["votu"]: row for row in read(out / "votu_flags.tsv")}
    assert rows["v2"]["likely_bacterial"] == "unresolved" and rows["v2"]["ribosomal_protein_genes"] == "NA"
    assert rows["v1"]["likely_bacterial"] == "true"
    assert json.loads((out / "status.json").read_text())["ribosomal_criterion"] == "not_applicable"
    result, out = execute(tmp_path, catalog, dram=dram)
    assert result.returncode == 0, result.stderr
    rows = {row["votu"]: row for row in read(out / "votu_flags.tsv")}
    assert rows["v1"]["likely_bacterial"] == "unresolved" and rows["v1"]["genomad_virus_score"] == "NA"
    assert rows["v2"]["likely_bacterial"] == "true"
    assert rows["v3"]["plasmid_like"] == "not_applicable"


def test_cli_rejects_no_source_unknown_ids_and_bad_scores(tmp_path):
    catalog, genomad, dram = write_inputs(tmp_path)
    result, _ = execute(tmp_path, catalog)
    assert result.returncode != 0 and "needs a geNomAD classification or a DRAM-v table" in result.stderr
    genomad.write_text(GENOMAD_HEADER + "other\t0.1\t0.1\t0.8\t1\n")
    result, _ = execute(tmp_path, catalog, genomad=genomad)
    assert result.returncode != 0 and "not a catalog representative" in result.stderr
    genomad.write_text(GENOMAD_HEADER + "v1\tNA\t0.1\t0.8\t1\n")
    result, _ = execute(tmp_path, catalog, genomad=genomad)
    assert result.returncode != 0 and "not a number" in result.stderr
    dram.write_text(DRAM_HEADER + "g1\tother\t1\t1\t3\t\t\n")
    result, _ = execute(tmp_path, catalog, dram=dram)
    assert result.returncode != 0 and "not a catalog representative" in result.stderr


def test_cli_empty_catalog(tmp_path):
    catalog = tmp_path / "empty.fna"
    catalog.write_text("")
    genomad = tmp_path / "classification.tsv"
    genomad.write_text(GENOMAD_HEADER)
    result, out = execute(tmp_path, catalog, genomad=genomad)
    assert result.returncode == 0, result.stderr
    assert read(out / "votu_flags.tsv") == []
    assert json.loads((out / "status.json").read_text())["state"] == "empty_candidates"


def run_summary(tmp_path, sources, statuses):
    catalog = tmp_path / "catalog.fna"
    out = tmp_path / "summary"
    command = [
        sys.executable,
        str(ROOT / "modules/result_summary/scripts/retained_build.py"),
        "--catalog",
        str(catalog),
        *retained_input_args(sources, statuses),
        "--metadata",
        "",
        "--out",
        str(out),
    ]
    return subprocess.run(command, capture_output=True, text=True), out


def test_result_summary_appends_flag_columns_without_filtering(tmp_path):
    catalog, genomad, dram = write_inputs(tmp_path)
    _, flags_out = execute(tmp_path, catalog, genomad, dram)
    result, out = run_summary(tmp_path, {}, {})
    assert result.returncode == 0, result.stderr
    baseline = read(out / "annotation.tsv")
    assert {row["contamination_flags_state"] for row in baseline} == {"disabled"}
    assert {row["likely_bacterial"] for row in baseline} == {""}
    sources = {"contamination_flags": str(flags_out / "votu_flags.tsv")}
    statuses = {"contamination_flags": str(flags_out / "status.json")}
    result, out = run_summary(tmp_path, sources, statuses)
    assert result.returncode == 0, result.stderr
    rows = read(out / "annotation.tsv")
    header = list(rows[0])
    old = list(baseline[0])
    assert header[: len(old) - 5] == old[: len(old) - 5]
    assert header[-5:] == [
        "likely_bacterial",
        "plasmid_like",
        "contamination_flags",
        "contamination_flag_reason",
        "contamination_flags_state",
    ]
    assert [row["votu"] for row in rows] == ["v1", "v2", "v3", "v4"]
    by_votu = {row["votu"]: row for row in rows}
    assert by_votu["v3"]["plasmid_like"] == "true" and by_votu["v3"]["contamination_flags"] == "plasmid_like"
    assert by_votu["v2"]["contamination_flag_reason"] == "3 ribosomal-protein genes >= 3"
    # The producer's public state is copied as it is (before 2026-11-20 it was rewritten as succeeded).
    assert {row["contamination_flags_state"] for row in rows} == {"completed"}
    states = {row["source"]: (row["state"], row["origin"]) for row in read(out / "sources.tsv")}
    assert states["contamination_flags"] == ("completed", "this_run")


def test_result_summary_rejects_flags_for_another_catalog(tmp_path):
    catalog, genomad, dram = write_inputs(tmp_path)
    _, flags_out = execute(tmp_path, catalog, genomad, dram)
    catalog.write_text(">v1\nACGT\n")
    result, _ = run_summary(tmp_path, {"contamination_flags": str(flags_out / "votu_flags.tsv")}, {})
    assert result.returncode != 0 and "contamination_flags and catalog IDs differ" in result.stderr


# AMG context: one 10 kb contig; genes in coordinate order g1..g5.
#   g1 1-300        AMG (M), 0 bp from the left end           -> at_contig_end true
#   g2 1000-1600    transposase
#   g3 3000-3600    AMG (M), 2999 bp from the left end; neighbour g2 -> near_mobile_gene true
#   g4 5000-5600    AMG (M), 4400 bp from the right end       -> at end only with a 5000 bp window
#   g5 9000-9900    AMG (M), 100 bp from the right end; neighbours g3, g4 are not mobile
AMG_GENES = [
    ("1", "300", "M", "metabolic enzyme", ""),
    ("1000", "1600", "", "transposase [K07497]", ""),
    ("3000", "3600", "M", "metabolic enzyme", ""),
    ("5000", "5600", "M", "metabolic enzyme", ""),
    ("9000", "9900", "M", "metabolic enzyme", ""),
]


def amg_inputs(tmp_path):
    """Write the fixture once; a test may change a file before the next run."""
    header = "scaffold\tstart_position\tend_position\tamg_flags\tauxiliary_score\tko_id\tkegg_hit\tpfam_hits"
    lines = [
        f"v1\t{s}\t{e}\t{f}\t2\tK00001\t{k}\t{p}\texact_sequence_verified" for s, e, f, k, p in AMG_GENES
    ]
    files = {
        "amg_catalog.fna": ">v1\n" + "A" * 10000 + "\n",
        "annotation.tsv": header + "\tcontext_status\n" + "\n".join(lines) + "\n",
        # Contamination 0: without CheckV region coordinates, above 0 keeps genes in review (B4-D8).
        "quality.tsv": "contig_id\tcheckv_quality\tcontamination\nv1\tHigh-quality\t0\n",
        "wide.tsv": "vOTU\ts1\nv1\t2\n",
        "votu_flags.tsv": "votu\tlikely_bacterial\tplasmid_like\nv1\ttrue\tfalse\n",
    }
    paths = []
    for name, data in files.items():
        path = tmp_path / name
        if not path.exists():
            path.write_text(data)
        paths.append(path)
    return tuple(paths)


def run_amg(
    tmp_path,
    catalog="",
    flag_table="",
    end_window=None,
    mobile_window=None,
    demote=False,
):
    _, annotation, quality, abundance, _ = amg_inputs(tmp_path)
    out = tmp_path / "amg"
    command = [
        sys.executable,
        str(SCRIPTS / "evidence/guarded_evidence.py"),
        "amg",
        "--script",
        str(SCRIPTS / "evidence/build_joint_amg_evidence.py"),
        "--annotations",
        str(annotation),
        "--checkv",
        str(quality),
        "--abundance",
        str(abundance),
        "--abundance-policy",
        "explicit",
        "--output",
        str(out / "genes.tsv"),
        "--votu-summary",
        str(out / "votu.tsv"),
        "--qc-summary",
        str(out / "qc.tsv"),
        "--carriers",
        str(out / "carriers.tsv"),
        "--status",
        str(out / "status.json"),
        "--max-contamination",
        "5",
        "--catalog",
        str(catalog),
        "--checkv-regions",
        "",
        "--flags",
        str(flag_table),
        "--end-window",
        str(AMG_TEMPLATE["contig_end_window_bp"] if end_window is None else end_window),
        "--mobile-window",
        str(AMG_TEMPLATE["mobile_gene_window"] if mobile_window is None else mobile_window),
        "--mobile-pattern",
        AMG_TEMPLATE["mobile_gene_pattern"],
        "--demote-likely-bacterial",
        str(demote).lower(),
        "--likely-bacterial-carriers",
        "keep",
    ]
    result = subprocess.run(command, capture_output=True, text=True)
    return result, out


def test_amg_context_columns(tmp_path):
    catalog, *_, flag_table = amg_inputs(tmp_path)
    result, out = run_amg(tmp_path, catalog, flag_table, end_window=1000, mobile_window=1)
    assert result.returncode == 0, result.stderr
    rows = {row["start_position"]: row for row in read(out / "genes.tsv")}
    assert set(rows) == {"1", "3000", "5000", "9000"}
    expected = {
        "1": ("0", "true", "1000-1600", "true"),
        "3000": ("2999", "false", "1000-1600", "true"),
        "5000": ("4400", "false", "none", "false"),
        "9000": ("100", "true", "none", "false"),
    }
    for start, (distance, at_end, mobile, near) in expected.items():
        row = rows[start]
        got = (
            row["distance_to_contig_end_bp"],
            row["at_contig_end"],
            row["nearby_mobile_genes"],
            row["near_mobile_gene"],
        )
        assert got == (distance, at_end, mobile, near), start
        assert row["contig_length"] == "10000"
        assert (row["votu_likely_bacterial"], row["votu_plasmid_like"]) == (
            "true",
            "false",
        )
    # default 5000 bp window: the gene 4400 bp from the end is at the end too
    result, out = run_amg(tmp_path, catalog, flag_table)
    assert result.returncode == 0, result.stderr
    assert {row["start_position"]: row["at_contig_end"] for row in read(out / "genes.tsv")}["5000"] == "true"


def test_amg_context_is_report_only(tmp_path):
    catalog, *_, flag_table = amg_inputs(tmp_path)
    result, out = run_amg(tmp_path, catalog, flag_table)
    assert result.returncode == 0, result.stderr
    with_context = read(out / "genes.tsv")
    result, out = run_amg(tmp_path)
    assert result.returncode == 0, result.stderr
    without = read(out / "genes.tsv")
    assert [row["evidence_tier"] for row in with_context] == [row["evidence_tier"] for row in without]
    assert {row["evidence_tier"] for row in with_context} == {"high_confidence"}
    assert (out / "votu.tsv").read_text().count("high_confidence") >= 1
    row = without[0]
    assert (
        row["contig_length"],
        row["distance_to_contig_end_bp"],
        row["at_contig_end"],
    ) == (
        "NA",
        "NA",
        "not_applicable",
    )
    assert (row["votu_likely_bacterial"], row["votu_plasmid_like"]) == (
        "not_run",
        "not_run",
    )


def test_amg_context_rejects_mismatched_catalog_and_flags(tmp_path):
    catalog, *_, flag_table = amg_inputs(tmp_path)
    catalog.write_text(">v1\n" + "A" * 5000 + "\n")
    result, out = run_amg(tmp_path, catalog)
    assert result.returncode != 0 and "extends past the contig length" in result.stderr
    assert not (out / "genes.tsv").exists()
    flag_table.write_text("votu\tlikely_bacterial\tplasmid_like\nv9\ttrue\tfalse\n")
    result, _ = run_amg(tmp_path, flag_table=flag_table)
    assert result.returncode != 0 and "absent from the contamination flags" in result.stderr


def test_mobile_gene_match_uses_kegg_pfam_and_dram_transposon_column():
    pattern = re.compile(AMG_TEMPLATE["mobile_gene_pattern"], re.IGNORECASE)
    assert context.is_mobile({"kegg_hit": "", "pfam_hits": "Phage integrase family [PF00589.25]"}, pattern)
    assert context.is_mobile({"kegg_hit": "Transposase [K07497]", "pfam_hits": ""}, pattern)
    assert context.is_mobile({"kegg_hit": "", "pfam_hits": "PF01609", "is_transposon": "True"}, pattern)
    assert not context.is_mobile({"kegg_hit": "glutamine amidotransferase", "pfam_hits": ""}, pattern)


def test_amg_demotion_is_opt_in_and_only_for_likely_bacterial(tmp_path):
    catalog, *_, flag_table = amg_inputs(tmp_path)
    result, out = run_amg(tmp_path, catalog, flag_table, demote=True)
    assert result.returncode == 0, result.stderr
    rows = read(out / "genes.tsv")
    assert {row["evidence_tier"] for row in rows} == {"review"}
    assert all(row["review_reason"] == "carrier_votu_likely_bacterial" for row in rows)
    assert read(out / "votu.tsv")[0]["votu_evidence_tier"] == "review"
    assert {row["metric"]: row["count"] for row in read(out / "qc.tsv")}["review"] == "4"
    # unresolved and false flags never demote
    for value in ("unresolved", "false"):
        flag_table.write_text(f"votu\tlikely_bacterial\tplasmid_like\nv1\t{value}\tfalse\n")
        result, out = run_amg(tmp_path, catalog, flag_table, demote=True)
        assert result.returncode == 0, result.stderr
        assert {row["evidence_tier"] for row in read(out / "genes.tsv")} == {"high_confidence"}
    result, out = run_amg(tmp_path, catalog, demote=True)
    assert result.returncode != 0 and "demote_likely_bacterial requires contamination flags" in result.stderr


def dry_run(tmp_path, modules, databases=None):
    for name, data in {
        "catalog.fna": ">v1\nACGT\n",
        "classification.tsv": GENOMAD_HEADER + "v1\t0.1\t0.1\t0.8\t1\n",
        "dram.tsv": DRAM_HEADER + "g1\tv1\t1\t1\t3\t\t\n",
        "quality.tsv": "contig_id\tcheckv_quality\tcontamination\nv1\tHigh-quality\t1\n",
        "tpm.tsv": "vOTU\tS1\nv1\t1\n",
    }.items():
        (tmp_path / name).write_text(data)
    (tmp_path / "db").mkdir(exist_ok=True)
    (tmp_path / "databases.yaml").write_text(yaml.safe_dump(databases or {}))
    config = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "metagenome",
        "run": {"directory": "runs/a"},
        "databases": "databases.yaml",
        "inputs": {"viral_catalog": "catalog.fna"},
        "modules": modules,
    }
    path = tmp_path / "config.yaml"
    path.write_text(yaml.safe_dump(config))
    command = shutil.which("snakemake")
    if not command:
        pytest.skip("Snakemake is not installed")
    return subprocess.run(
        [
            command,
            "-s",
            str(ROOT / "workflow/Snakefile"),
            "--configfile",
            str(path),
            "--directory",
            str(tmp_path / "runs/a"),
            "--runtime-source-cache-path",
            str(tmp_path / "cache"),
            "--cores",
            "1",
            "--rerun-triggers",
            "mtime",
            "--dry-run",
            "--printshellcmds",
        ],
        capture_output=True,
        text=True,
    )


def job(stdout, rule):
    start = stdout.index(f"rule {rule}:")
    end = stdout.find("\n\n", start)
    return stdout[start : end if end > 0 else None]


def test_dag_enabled_feeds_summary_and_amg_evidence(tmp_path):
    amg = {
        "annotations": "dram.tsv",
        "quality_summary": "quality.tsv",
        "abundance": "tpm.tsv",
    }
    modules = {
        "contamination_flags": {
            "enabled": True,
            "parameters": {"genomad_classification": "classification.tsv"},
        },
        "result_summary": {"enabled": True},
        "amg_evidence": {"enabled": True, "parameters": amg},
    }
    result = dry_run(tmp_path, modules)
    assert result.returncode == 0, result.stdout + result.stderr
    flags_job = job(result.stdout, "contamination_flags")
    assert "classification.tsv" in flags_job and "dramv_import/annotations.tsv" in flags_job
    assert "--min-ribosomal-genes 3" in flags_job
    summary = job(result.stdout, "publish_typed_summary")
    assert "contamination_flags/products/flags.tsv" in summary.split("output:")[0]
    assert "contamination_flags/votu_flags.tsv" in summary
    amg_job = job(result.stdout, "evidence_amg")
    assert re.search(r"--flags=\S*contamination_flags/votu_flags\.tsv", amg_job)
    assert "catalog.fna" in amg_job and "--end-window 5000 --mobile-window 2" in amg_job


def test_dag_genomad_from_viral_annotation(tmp_path):
    modules = {
        "contamination_flags": {"enabled": True},
        "viral_annotation": {
            "enabled": True,
            "parameters": {"tools": {"genomad": True}},
        },
    }
    result = dry_run(tmp_path, modules, {"genomad": {"path": "db", "version": "fixture"}})
    assert result.returncode == 0, result.stdout + result.stderr
    flags_job = job(result.stdout, "contamination_flags")
    assert "viral_annotation/genomad/classification.tsv" in flags_job
    assert "--dramv= " in flags_job


def test_dag_disabled_runs_nothing_and_consumers_say_not_run(tmp_path):
    amg = {
        "annotations": "dram.tsv",
        "quality_summary": "quality.tsv",
        "abundance": "tpm.tsv",
    }
    modules = {
        "result_summary": {"enabled": True},
        "amg_evidence": {"enabled": True, "parameters": amg},
    }
    result = dry_run(tmp_path, modules)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "rule contamination_flags" not in result.stdout
    assert "votu_flags.tsv" not in result.stdout
    amg_job = job(result.stdout, "evidence_amg")
    assert "--flags= " in amg_job and "--demote-likely-bacterial false" in amg_job


def test_dag_demotion_opt_in(tmp_path):
    amg = {
        "annotations": "dram.tsv",
        "quality_summary": "quality.tsv",
        "abundance": "tpm.tsv",
        "demote_likely_bacterial": True,
    }
    result = dry_run(tmp_path, {"amg_evidence": {"enabled": True, "parameters": amg}})
    assert result.returncode != 0
    assert "demote_likely_bacterial needs contamination flags" in result.stdout + result.stderr
    amg["contamination_flags"] = "classification.tsv"
    result = dry_run(tmp_path, {"amg_evidence": {"enabled": True, "parameters": amg}})
    assert result.returncode == 0, result.stdout + result.stderr
    amg_job = job(result.stdout, "evidence_amg")
    assert "--demote-likely-bacterial true" in amg_job and "rule contamination_flags" not in result.stdout


def test_dag_without_any_source_is_refused(tmp_path):
    result = dry_run(tmp_path, {"contamination_flags": {"enabled": True}})
    assert result.returncode != 0
    assert "contamination_flags needs geNomAD" in result.stdout + result.stderr
