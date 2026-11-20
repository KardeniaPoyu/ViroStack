"""Synthetic evidence-state and source-derived virome extension contracts."""

import csv, json, subprocess, sys
from pathlib import Path
import pytest, yaml

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = {
    "taxonomy": "modules/taxonomy_composition/scripts/run.py",
    "imgvr": "modules/reference_novelty/scripts/run.py",
    "lifestyle": "modules/lifestyle_summary/scripts/evidence.py",
    "host": "modules/host_summary/scripts/evidence.py",
    "amg-context": "modules/amg_summary/scripts/context.py",
    "amg-summary": "modules/amg_summary/scripts/tiers.py",
    "amg-host": "modules/amg_summary/scripts/hosts.py",
}


def write(path, fields, records):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(records)


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def fixture(tmp_path):
    annotation = tmp_path / "annotation.tsv"
    abundance = tmp_path / "abundance.tsv"
    status = tmp_path / "status.json"
    sources = tmp_path / "sources.tsv"
    write(
        annotation,
        [
            "votu",
            "consensus_family",
            "consensus_genus",
            "consensus_source",
            "imgvr_pident",
            "imgvr_qcov",
            "phabox_lifestyle",
            "phabox_host",
            "iphop_host_lineage",
        ],
        [
            {
                "votu": "v1",
                "consensus_family": "F",
                "consensus_genus": "G",
                "consensus_source": "geNomAD",
                "imgvr_pident": "96",
                "imgvr_qcov": "0.9",
                "phabox_lifestyle": "temperate",
                "phabox_host": "A",
                "iphop_host_lineage": "B",
            },
            {
                "votu": "v2",
                "consensus_family": "Unclassified",
                "consensus_genus": "Unclassified",
                "consensus_source": "unclassified",
            },
        ],
    )
    write(
        abundance,
        ["sample_id", "votu", "tpm"],
        [{"sample_id": "S1", "votu": "v1", "tpm": "4"}, {"sample_id": "S1", "votu": "v2", "tpm": "0"}],
    )
    status.write_text(json.dumps({"state": "succeeded", "abundance": "provided"}))
    write(
        sources,
        ["source", "state"],
        [{"source": x, "state": "succeeded"} for x in ["genomad", "imgvr", "phabox", "iphop"]],
    )
    amg = tmp_path / "amg.tsv"
    write(
        amg,
        [
            "scaffold",
            "gene_position",
            "start_position",
            "end_position",
            "amg_flags",
            "evidence_tier",
            "review_reason",
            "ko_id",
            "max_tpm",
            "mean_tpm",
            "sample_count",
        ],
        [
            {
                "scaffold": "v1",
                "gene_position": "2",
                "start_position": "21",
                "end_position": "30",
                "amg_flags": "M",
                "evidence_tier": "review",
                "ko_id": "K00001",
                "max_tpm": "4",
                "mean_tpm": "4",
                "sample_count": "1",
            }
        ],
    )
    dram = tmp_path / "dram.tsv"
    write(
        dram,
        [
            "scaffold",
            "gene_position",
            "start_position",
            "end_position",
            "rank",
            "ko_id",
            "pfam_hits",
            "amg_flags",
            "is_transposon",
        ],
        [
            {
                "scaffold": "v1",
                "gene_position": str(x),
                "start_position": str(x * 10 + 1),
                "end_position": str(x * 10 + 10),
                "rank": "A",
                "ko_id": "K00001" if x == 2 else "",
            }
            for x in (1, 2, 3)
        ],
    )
    return annotation, abundance, status, sources, amg, dram


def run(mode, tmp_path, inputs):
    ann, abun, status, sources, amg, dram = inputs
    out = tmp_path / "out"
    result = subprocess.run(
        [
            sys.executable,
            str(ROOT / SCRIPTS[mode]),
            "--annotation",
            str(ann),
            "--abundance",
            str(abun),
            "--summary-status",
            str(status),
            "--sources",
            str(sources),
            *(("--amg", str(amg), "--dramv", str(dram)) if mode.startswith("amg-") else ()),
            "--output",
            str(out),
        ],
        capture_output=True,
        text=True,
    )
    return result, out


def test_source_extensions_thresholds_host_conflict_and_amg(tmp_path):
    inputs = fixture(tmp_path)
    for mode in ("taxonomy", "imgvr", "lifestyle", "host", "amg-context", "amg-summary", "amg-host"):
        result, out = run(mode, tmp_path, inputs)
        assert result.returncode == 0, result.stdout + result.stderr
    tax = read(out / "taxonomy_composition_by_sample.tsv")
    assert any(x["rank"] == "family" and x["taxon"] == "F" and float(x["tpm_sum"]) == 4 for x in tax)
    novelty = read(out / "novelty_by_votu.tsv")
    assert novelty[0]["imgvr_status"] == "imgvr_match_at_audited_threshold"
    assert novelty[1]["imgvr_status"] == "no_imgvr_hit_at_search_threshold"
    assert read(out / "novelty_threshold_manifest.tsv")[0]["identity_threshold_percent"] == "95"
    assert read(out / "lifestyle_consensus.tsv")[0]["consensus_rule"] == "single_source_phabox2"
    assert read(out / "host_consensus.tsv")[0]["consensus_status"] == "conflicting"
    context = read(out / "amg_context.tsv")[0]
    assert context["left_neighbor_count"] == "1" and context["right_neighbor_count"] == "1"
    assert read(out / "amg_carrier_abundance.tsv")[0]["tpm"] == "4"
    assert read(out / "amg_tier_summary.tsv")[0]["tier_status"] == "review"
    assert read(out / "amg_ko_summary.tsv")[0]["ko_id"] == "K00001"
    assert read(out / "amg_host_summary.tsv")[0]["consensus_status"] == "conflicting"


def test_unrun_imgvr_cannot_be_classified_as_no_hit(tmp_path):
    inputs = fixture(tmp_path)
    write(inputs[3], ["source", "state"], [{"source": "imgvr", "state": "not_run"}])
    result, _ = run("imgvr", tmp_path, inputs)
    assert result.returncode != 0 and "requires an observed IMG/VR search" in result.stderr


def test_absent_abundance_not_filled_with_zero(tmp_path):
    inputs = fixture(tmp_path)
    inputs[2].write_text(json.dumps({"state": "succeeded", "abundance": "not_run"}))
    result, _ = run("amg-summary", tmp_path, inputs)
    assert result.returncode != 0 and "requires observed abundance" in result.stderr


def test_enabled_branches_form_acyclic_dag(tmp_path):
    import shutil

    command = shutil.which("snakemake")
    if not command:
        pytest.skip("Snakemake unavailable")
    for name, content in {
        "catalog.fa": ">v1\nACGT\n",
        "phabox.tsv": "Accession\n",
        "imgvr.tsv": "",
        "imgvr_metadata.tsv": "UVIG\n",
        "amg.tsv": "scaffold\n",
        "dramv.tsv": "scaffold\n",
    }.items():
        (tmp_path / name).write_text(content)
    for name in ("counts", "tpm", "rpkm", "mean_depth"):
        (tmp_path / (name + ".tsv")).write_text("vOTU\tS1\nv1\t0\n")
    imports = {
        k: k + ".tsv" for k in ("phabox", "imgvr", "imgvr_metadata", "counts", "tpm", "rpkm", "mean_depth")
    }
    options = {
        "imports": imports,
        "extensions": {
            k: True
            for k in (
                "taxonomy_composition",
                "imgvr_comparison",
                "lifestyle_evidence",
                "host_evidence",
                "amg_context",
                "amg_summary",
                "amg_host",
            )
        },
    }
    options["extensions"].update(amg_genes="amg.tsv", dramv_annotations="dramv.tsv")
    config = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "metagenome",
        "run": {"directory": "run"},
        "inputs": {"viral_catalog": "catalog.fa"},
        "modules": {"result_summary": {"enabled": True, "parameters": options}},
    }
    file = tmp_path / "config.yaml"
    file.write_text(yaml.safe_dump(config))
    command = [
        command,
        "-s",
        str(ROOT / "workflow/Snakefile"),
        "--configfile",
        str(file),
        "--directory",
        str(tmp_path / "run"),
        "--runtime-source-cache-path",
        str(tmp_path / "cache"),
        "--cores",
        "1",
        "--rerun-triggers",
        "mtime",
        "--dry-run",
    ]
    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    for name in (
        "build_result_summary",
        "summary_taxonomy_composition",
        "summary_imgvr_comparison",
        "summary_lifestyle_evidence",
        "summary_host_evidence",
        "summary_amg_context",
        "summary_amg_tiers",
        "summary_amg_host",
    ):
        assert f"rule {name}:" in result.stdout
    assert "rule viral_annotation_tool:" not in result.stdout and "rule evidence_amg:" not in result.stdout


@pytest.mark.parametrize("tool", ["refseq_viral", "envhogdb_mmseqs", "ictv_join"])
@pytest.mark.parametrize("external_proteins", [False, True])
def test_reference_proteins_only_trigger_needed_gene_producer(tmp_path, tool, external_proteins):
    import shutil

    command = shutil.which("snakemake")
    if not command:
        pytest.skip("Snakemake unavailable")
    (tmp_path / "catalog.fa").write_text(">v1\nACGT\n")
    (tmp_path / "proteins.faa").write_text(">v1_1\nMAA\n")
    (tmp_path / "taxonomy.tsv").write_text("name\na\n")
    db = {
        k: {"path": "taxonomy.tsv" if k == "ictv_tsv" else k, "version": "fixture"}
        for k in ("refseq_viral", "envhogdb_mmseqs", "ictv_tsv")
    }
    (tmp_path / "databases.yaml").write_text(yaml.safe_dump(db))
    params = {tool: {"enabled": True}}
    if tool == "ictv_join":
        params[tool].update(taxonomy_table="taxonomy.tsv", join_key_left="name", join_key_right="name")
    inputs = {"viral_catalog": "catalog.fa"}
    if external_proteins:
        inputs["proteins"] = "proteins.faa"
    config = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "metagenome",
        "run": {"directory": "run"},
        "inputs": inputs,
        "databases": "databases.yaml",
        "modules": {"reference_annotation": {"enabled": True, "parameters": params}},
    }
    file = tmp_path / "config.yaml"
    file.write_text(yaml.safe_dump(config))
    result = subprocess.run(
        [
            command,
            "-s",
            str(ROOT / "workflow/Snakefile"),
            "--configfile",
            str(file),
            "--directory",
            str(tmp_path / "run"),
            "--runtime-source-cache-path",
            str(tmp_path / "cache"),
            "--cores",
            "1",
            "--rerun-triggers",
            "mtime",
            "--dry-run",
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert ("rule predict_viral_genes:" in result.stdout) == (not external_proteins and tool != "ictv_join")


def test_single_host_source_and_unrun_lifestyle_remain_distinct(tmp_path):
    inputs = fixture(tmp_path)
    write(
        inputs[0],
        ["votu", "iphop_host_lineage"],
        [{"votu": "v1", "iphop_host_lineage": "host"}, {"votu": "v2"}],
    )
    write(
        inputs[3],
        ["source", "state"],
        [
            {"source": "iphop", "state": "provided"},
            {"source": "phabox", "state": "not_run"},
            {"source": "genomad", "state": "not_run"},
            {"source": "imgvr", "state": "not_run"},
        ],
    )
    result, out = run("host", tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    first = read(out / "host_consensus.tsv")[0]
    assert first["consensus_status"] == "supported" and first["support_scope"] == "single_source"
    # A sources.tsv of an earlier release (provided, not_run) is read through lib/states.py; the
    # Sankey writes the public words since 2026-11-20 (decision B5-D4).
    sankey = read(out / "host_sankey.tsv")[0]
    assert sankey["lifestyle"] == "" and sankey["lifestyle_source_state"] == "disabled"
    assert sankey["virus_family"] == "" and sankey["taxonomy_source_state"] == "disabled"


@pytest.mark.parametrize("scaffold", ["other", ""])
def test_amg_host_rejects_missing_catalog_scaffold(tmp_path, scaffold):
    inputs = fixture(tmp_path)
    # amg_flags: the host table keeps carriers of genes counted as AMG only (B4-D7), so it needs the flags.
    write(
        inputs[4],
        ["scaffold", "evidence_tier", "amg_flags"],
        [{"scaffold": scaffold, "evidence_tier": "review", "amg_flags": "M"}],
    )
    result, out = run("amg-host", tmp_path, inputs)
    assert result.returncode != 0 and "AMG scaffold absent from catalog annotation" in result.stderr
    assert not (out / "amg-host_status.json").exists()


@pytest.mark.parametrize("mode", ["amg-context", "amg-summary", "amg-host"])
def test_amg_extensions_reject_incomplete_empty_table(tmp_path, mode):
    inputs = fixture(tmp_path)
    inputs[4].write_text("scaffold\n")
    result, out = run(mode, tmp_path, inputs)
    assert result.returncode != 0 and "Missing required columns" in result.stderr
    assert not (out / (mode + "_status.json")).exists()


@pytest.mark.parametrize("position", ["22", ""])
def test_amg_context_rejects_mismatched_or_missing_gene_coordinates(tmp_path, position):
    inputs = fixture(tmp_path)
    amg = read(inputs[4])
    amg[0]["start_position"] = position
    write(inputs[4], list(amg[0]), amg)
    result, out = run("amg-context", tmp_path, inputs)
    assert result.returncode != 0
    assert "coordinate mismatch" in result.stderr if position else "missing numeric value" in result.stderr
    assert not (out / "amg-context_status.json").exists()


def test_crispropendb_is_listed_but_never_voted_into_host_consensus(tmp_path):
    inputs = fixture(tmp_path)
    ann = inputs[0]
    base = read(ann)
    plain, out = run("host", tmp_path, inputs)
    assert plain.returncode == 0, plain.stdout + plain.stderr
    before = read(out / "host_consensus.tsv")
    sankey_before = read(out / "host_sankey.tsv")
    extra = [
        "crispropendb_host",
        "crispropendb_native_level",
        "crispropendb_host_rank",
        "crispropendb_status",
    ]
    hit = {"v1": ("Escherichia", "2", "genus"), "v2": ("Bacillus", "4", "family_or_order_unresolved")}
    rows = [dict(r, **dict(zip(extra, hit[r["votu"]] + ("predicted",)))) for r in base]
    write(ann, list(base[0]) + extra, rows)
    write(
        inputs[3],
        ["source", "state"],
        [
            {"source": x, "state": "succeeded"}
            for x in ["genomad", "imgvr", "phabox", "iphop", "crispropendb"]
        ],
    )
    result, out = run("host", tmp_path, inputs)
    assert result.returncode == 0, result.stdout + result.stderr
    assert read(out / "host_consensus.tsv") == before and read(out / "host_sankey.tsv") == sankey_before
    evidence = read(out / "host_evidence.tsv")
    crispr = {e["votu"]: e for e in evidence if e["source"] == "crispropendb"}
    assert (crispr["v1"]["candidate_host"], crispr["v1"]["native_level"], crispr["v1"]["host_rank"]) == (
        "Escherichia",
        "2",
        "genus",
    )
    assert crispr["v2"]["host_rank"] == "family_or_order_unresolved"
    assert {e["counted_in_consensus"] for e in crispr.values()} == {"false"}
    assert {e["counted_in_consensus"] for e in evidence if e["source"] != "crispropendb"} == {"true"}


def test_crispropendb_alone_is_enough_for_host_evidence_and_unrun_is_not(tmp_path):
    inputs = fixture(tmp_path)
    write(inputs[3], ["source", "state"], [{"source": "crispropendb", "state": "no_hits"}])
    result, _ = run("host", tmp_path, inputs)
    assert result.returncode == 0, result.stdout + result.stderr
    write(inputs[3], ["source", "state"], [{"source": "crispropendb", "state": "not_run"}])
    result, _ = run("host", tmp_path, inputs)
    assert result.returncode != 0 and "requires an observed prediction source" in result.stderr


def test_host_consensus_compares_genera_across_formats_and_ignores_no_prediction(tmp_path):
    # Before: PhaBOX's "-" counted as a host and lineage strings of different tools never matched, so a
    # vOTU with iPHoP and IMG/VR hosts could never be "supported" (source study: 0 of 11300).
    inputs = fixture(tmp_path)
    gtdb = "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Pseudomonadales;f__Pseudomonadaceae"
    ncbi = "d__Bacteria;p__Proteobacteria;c__Gammaproteobacteria;o__Pseudomonadales;f__Pseudomonadaceae"
    write(
        inputs[0],
        ["votu", "iphop_host_lineage", "phabox_host", "imgvr_host"],
        [
            {
                "votu": "agree",
                "iphop_host_lineage": f"{gtdb};g__Pseudomonas_E",
                "phabox_host": "species:Pseudomonas aeruginosa",
                "imgvr_host": f"{ncbi};g__Pseudomonas;s__",
            },
            {
                "votu": "dash",
                "iphop_host_lineage": f"{gtdb};g__Azotobacter",
                "phabox_host": "-",
                "imgvr_host": ";;;;;;",
            },
            {"votu": "none", "phabox_host": "-", "imgvr_host": ";;;;;;"},
            {
                "votu": "differ",
                "iphop_host_lineage": f"{gtdb};g__Azotobacter",
                "phabox_host": "genus:Pseudomonas",
            },
        ],
    )
    write(
        inputs[1],
        ["sample_id", "votu", "tpm"],
        [{"sample_id": "S1", "votu": v, "tpm": "1"} for v in ("agree", "dash", "none", "differ")],
    )
    result, out = run("host", tmp_path, inputs)
    assert result.returncode == 0, result.stdout + result.stderr
    consensus = {row["votu"]: row for row in read(out / "host_consensus.tsv")}
    assert consensus["agree"]["consensus_status"] == "supported"
    assert consensus["agree"]["candidate_host_consensus"] == "Pseudomonas"
    assert consensus["agree"]["source_count"] == "3"
    assert consensus["dash"]["consensus_status"] == "supported"
    assert consensus["dash"]["candidate_host_consensus"] == "Azotobacter"
    assert consensus["none"]["consensus_status"] == "insufficient_evidence"
    assert consensus["differ"]["consensus_status"] == "conflicting"
    evidence = read(out / "host_evidence.tsv")
    assert not [row for row in evidence if row["candidate_host"] in ("-", ";;;;;;")]
