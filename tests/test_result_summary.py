"""Small source-priority, evidence-state, and catalog quality fixtures."""

import csv, importlib.util, json, subprocess, sys
from pathlib import Path

import pytest
import yaml

from retained_summary_test_support import module_reports, retained_input_args

ROOT = Path(__file__).resolve().parents[1]
SUMMARY = ROOT / "modules/result_summary/scripts/retained_build.py"
sys.path.insert(0, str(ROOT / "workflow/scripts/catalogs"))


def run_summary(tmp_path, files, metadata="", extra=(), *, readers=None, statuses=None, binding=None):
    catalog = tmp_path / "catalog.fna"
    if not catalog.exists():
        catalog.write_text(">v1\nACGT\n>v2\nAAAA\n")
    out = tmp_path / "out"
    args = (
        retained_input_args(files, statuses, readers=readers)
        if binding is None
        else ("--retained-inputs", binding)
    )
    result = subprocess.run(
        [
            sys.executable,
            str(SUMMARY),
            "--catalog",
            str(catalog),
            *args,
            "--metadata",
            metadata,
            "--out",
            str(out),
            *extra,
        ],
        capture_output=True,
        text=True,
    )
    return result, out


def module_settings(name):
    """The module's template defaults, as the rule passes them to a script."""
    return json.dumps(yaml.safe_load((ROOT / "modules" / name / "config.yaml").read_text()))


def read(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_incomplete_report_staging_keeps_existing_files(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "workflow/scripts"))
    from lib.report_output import stage_report

    previous = {"table.tsv": b"column\nold\n", "status.json": b'{"state":"completed"}\n'}
    for name, content in previous.items():
        (tmp_path / name).write_bytes(content)

    with pytest.raises(ValueError, match="Report writer did not finish status.json"):
        with stage_report(tmp_path, "status.json") as stage:
            (stage / "table.tsv").write_bytes(b"column\nnew\n")

    assert {path.name: path.read_bytes() for path in tmp_path.iterdir()} == previous


def test_unselected_sources_remain_disabled(tmp_path):
    # Public state words since 2026-11-20 (decision B5-D4): an unselected source is disabled, not not_run.
    result, out = run_summary(tmp_path, {})
    assert result.returncode == 0, result.stdout + result.stderr
    rows = read(out / "annotation.tsv")
    assert all(
        row["phabox_state"] == "disabled" and row["phabox_lifestyle"] == "" and row["consensus_source"] == ""
        for row in rows
    )
    status = json.loads((out / "status.json").read_text())
    assert (
        status["state"],
        status["abundance"],
        status["lifestyle"],
        status["host"],
    ) == (
        "completed",
        "disabled",
        "disabled",
        "disabled",
    )
    assert read(out / "host_coupling.tsv") == [] and read(out / "lifestyle_by_sample.tsv") == []


def test_source_priority_and_host_lifestyle_summaries(tmp_path):
    phabox = tmp_path / "phabox.tsv"
    phabox.write_text(
        "Accession\tLineage\tTYPE\tPhaTYPScore\tHost\tCHERRYScore\tMethod\nv1\tfamily:PhageFamily\ttemperate\t0.9\tHostA\t80\tCHERRY\n"
    )
    genomad = tmp_path / "genomad.tsv"
    genomad.write_text("seq_name\tlineage\tagreement\ttaxid\nv1\tViruses;realm;kingdom;phylum;class\t1\t1\n")
    imgvr = tmp_path / "imgvr.tsv"
    imgvr.write_text("v1\tu1|x\t96\t4\t0\t0\t1\t4\t1\t4\t1e-20\t200\t4\t4\n")
    meta = tmp_path / "imgvr_meta.tsv"
    meta.write_text(
        "UVIG\tTaxonomic classification\tHost taxonomy prediction\tHost prediction method\nu1\tr__Realm;p__P\tHostB\tmethod\n"
    )
    files = {
        k: str(v)
        for k, v in [
            ("phabox", phabox),
            ("genomad", genomad),
            ("imgvr", imgvr),
            ("imgvr_metadata", meta),
        ]
    }
    for name in ("counts", "tpm", "rpkm", "mean_depth"):
        path = tmp_path / (name + ".tsv")
        path.write_text("vOTU\tS1\nv1\t2\nv2\t0\n")
        files[name] = str(path)
    result, out = run_summary(tmp_path, files)
    assert result.returncode == 0, result.stdout + result.stderr
    rows = read(out / "annotation.tsv")
    assert rows[0]["consensus_source"] == "IMGVR_strict"
    assert rows[0]["phabox_lifestyle"] == "temperate" and rows[1]["iphop_state"] == "disabled"
    abundance = read(out / "abundance.tsv")
    assert [(x["sample_id"], x["votu"], x["tpm"]) for x in abundance] == [
        ("S1", "v1", "2"),
        ("S1", "v2", "0"),
    ]
    # The summary itself writes the old report paths as empty headers; the modules write the reports.
    assert read(out / "host_coupling.tsv") == [] and read(out / "lifestyle_by_sample.tsv") == []
    copies = module_reports(out, tmp_path / "modules")
    host = read(Path(copies["host"]["host_coupling.tsv"]))
    assert {(x["source"], x["host"]) for x in host} == {
        ("phabox2", "HostA"),
        ("imgvr", "HostB"),
    }
    lifestyle = read(Path(copies["lifestyle"]["lifestyle_by_sample.tsv"]))
    assert {x["lifestyle"] for x in lifestyle} == {"temperate", "Unresolved"}
    assert all(
        "not confirmed infection" in x["evidence"]
        for x in read(Path(copies["host"]["host_coupling_aggregates.tsv"]))
    )

    view = tmp_path / "split-output"
    handoff = tmp_path / "report-input.json"
    projected, _ = run_summary(tmp_path, files, extra=("--out", str(view), "--report-handoff", str(handoff)))
    assert projected.returncode == 0, projected.stdout + projected.stderr
    assert (view / "annotation.tsv").read_bytes() == (out / "annotation.tsv").read_bytes()
    assert not (view / "status.json").exists()
    command = ROOT / "modules/result_summary/scripts/publish_summary_reports.py"
    subprocess.run(
        [
            sys.executable,
            str(command),
            "--handoff",
            str(handoff),
            "--outdir",
            str(view),
            "--copies",
            json.dumps(copies),
        ],
        check=True,
    )
    # The old report paths are byte copies of the modules' products (owner decision 2026-12-21).
    for files_of_branch in copies.values():
        for name, path in files_of_branch.items():
            assert (view / name).read_bytes() == Path(path).read_bytes(), name
    assert (view / "sources.tsv").read_bytes() == (out / "sources.tsv").read_bytes()
    # A branch with an imported input keeps the old calculation (owner question 3), from the same view.
    recomputed = tmp_path / "recomputed"
    again = tmp_path / "report-input-2.json"
    projected, _ = run_summary(
        tmp_path, files, extra=("--out", str(recomputed), "--report-handoff", str(again))
    )
    assert projected.returncode == 0, projected.stdout + projected.stderr
    subprocess.run(
        [
            sys.executable,
            str(command),
            "--handoff",
            str(again),
            "--outdir",
            str(recomputed),
            "--recompute",
            "lifestyle",
            "--recompute",
            "host",
        ],
        check=True,
    )
    for files_of_branch in copies.values():
        for name, path in files_of_branch.items():
            assert (recomputed / name).read_bytes() == Path(path).read_bytes(), name
    assert (recomputed / "status.json").read_bytes() == (view / "status.json").read_bytes()
    status = json.loads((view / "status.json").read_text())
    assert (status["lifestyle"], status["host"]) == ("completed", "completed")
    assert {**status, "lifestyle": "disabled", "host": "disabled"} == json.loads(
        (out / "status.json").read_text()
    )
    original = phabox.read_bytes()
    rejected, _ = run_summary(tmp_path, files, extra=("--out", str(view), "--report-handoff", str(phabox)))
    assert rejected.returncode != 0 and "Report handoff must be separate" in rejected.stderr
    assert phabox.read_bytes() == original


def test_lifestyle_detection_counts_only_positive_tpm(tmp_path):
    phabox = tmp_path / "phabox.tsv"
    phabox.write_text(
        "Accession\tLineage\tTYPE\tPhaTYPScore\tHost\tCHERRYScore\tMethod\n"
        "v1\tfamily:F\ttemperate\t0.9\t\t\t\n"
        "v2\tfamily:F\tNA\t\t\t\t\n"
    )
    files = {"phabox": str(phabox)}
    for metric in ("counts", "tpm", "rpkm", "mean_depth"):
        path = tmp_path / f"{metric}.tsv"
        path.write_text("vOTU\tS1\tS2\nv1\t3\t0\nv2\t0\t0\n")
        files[metric] = str(path)

    result, out = run_summary(tmp_path, files)
    assert result.returncode == 0, result.stderr
    copies = module_reports(out, tmp_path / "modules")
    observed = {
        (row["sample_id"], row["lifestyle"]): (
            row["votu_count"],
            row["denominator_votu_count"],
            row["tpm_sum"],
            row["unresolved_denominator"],
        )
        for row in read(Path(copies["lifestyle"]["lifestyle_by_sample.tsv"]))
    }
    assert observed == {
        ("S1", "temperate"): ("1", "1", "3", "no"),
        ("S2", "temperate"): ("0", "1", "0", "no"),
        ("S1", "Unresolved"): ("0", "1", "0", "yes"),
        ("S2", "Unresolved"): ("0", "1", "0", "yes"),
    }


def test_rejects_unmatched_matrix_ids(tmp_path):
    files = {}
    for name in ("counts", "tpm", "rpkm", "mean_depth"):
        path = tmp_path / (name + ".tsv")
        path.write_text("vOTU\tS1\nv1\t2\n")
        files[name] = str(path)
    result, _ = run_summary(tmp_path, files)
    assert result.returncode != 0 and "matrix/catalog ID mismatch" in result.stderr


def test_catalog_quality_uses_same_catalog_ids(tmp_path, monkeypatch):
    spec = importlib.util.spec_from_file_location(
        "catalog_quality", ROOT / "modules/catalog_quality/scripts/catalog_quality.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    source = tmp_path / "catalog.fa"
    source.write_text(">v1\nACGT\n")

    def fake_run(argv, log):
        native = Path(argv[3])
        native.mkdir(parents=True)
        (native / "quality_summary.tsv").write_text("contig_id\tcheckv_quality\nv1\tHigh-quality\n")
        (native / "complete_genomes.tsv").write_text("contig_id\n")
        (native / "contamination.tsv").write_text("contig_id\n")

    monkeypatch.setattr(module, "run", fake_run)
    out = tmp_path / "quality"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "quality",
            "--input",
            str(source),
            "--database",
            str(tmp_path),
            "--output",
            str(out),
            "--work",
            str(tmp_path / "work"),
            "--log",
            str(tmp_path / "log"),
        ],
    )
    module.main()
    assert read(out / "quality_summary.tsv")[0]["contig_id"] == "v1"
    assert json.loads((out / "status.json").read_text())["scope"] == "catalog_representatives"


def test_summary_and_catalog_quality_are_independent_in_dag(tmp_path):
    import shutil

    command = shutil.which("snakemake")
    if not command:
        pytest.skip("Snakemake unavailable")
    (tmp_path / "catalog.fna").write_text(">v1\nACGT\n")
    (tmp_path / "db").mkdir()
    (tmp_path / "databases.yaml").write_text(yaml.safe_dump({"checkv": {"path": "db", "version": "fixture"}}))
    config = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "metagenome",
        "run": {"directory": "run"},
        "inputs": {"viral_catalog": "catalog.fna"},
        "databases": "databases.yaml",
        "modules": {"result_summary": {"enabled": True}},
    }
    config_file = tmp_path / "config.yaml"
    config_file.write_text(yaml.safe_dump(config))

    def inspect():
        return subprocess.run(
            [
                command,
                "-s",
                str(ROOT / "workflow/Snakefile"),
                "--configfile",
                str(config_file),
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

    first = inspect()
    assert first.returncode == 0, first.stdout + first.stderr
    assert "rule publish_typed_summary" in first.stdout and "rule assess_catalog_quality" not in first.stdout
    config["modules"]["catalog_quality"] = {"enabled": True}
    config_file.write_text(yaml.safe_dump(config))
    second = inspect()
    assert second.returncode == 0, second.stdout + second.stderr
    assert "rule assess_catalog_quality" in second.stdout and "quality_summary.tsv" in second.stdout


def test_taxonomy_priority_uses_genomad_when_imgvr_below_strict_cutoff(tmp_path):
    phabox = tmp_path / "phabox.tsv"
    phabox.write_text("Accession\tLineage\nv1\tfamily:PhageFamily\n")
    genomad = tmp_path / "genomad.tsv"
    genomad.write_text("seq_name\tlineage\nv1\tViruses;realm;kingdom;phylum;class\n")
    imgvr = tmp_path / "imgvr.tsv"
    imgvr.write_text("v1\tu1|x\t94\t4\t0\t0\t1\t4\t1\t4\t1e-20\t200\t4\t4\n")
    meta = tmp_path / "meta.tsv"
    meta.write_text("UVIG\tTaxonomic classification\nu1\tr__Realm;p__P\n")
    result, out = run_summary(
        tmp_path,
        {
            k: str(v)
            for k, v in [
                ("phabox", phabox),
                ("genomad", genomad),
                ("imgvr", imgvr),
                ("imgvr_metadata", meta),
            ]
        },
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert read(out / "annotation.tsv")[0]["consensus_source"] == "geNomAD"
    # The cutoff is taxonomy_consensus's imgvr_identity_percent / imgvr_query_coverage_percent, not a constant:
    # the same 94% hit is taken once the identity setting is 90, and dropped again by a 100.5% coverage.
    files = {
        k: str(v)
        for k, v in [
            ("phabox", phabox),
            ("genomad", genomad),
            ("imgvr", imgvr),
            ("imgvr_metadata", meta),
        ]
    }
    (tmp_path / "lower").mkdir()
    (tmp_path / "lower/catalog.fna").write_text(">v1\nACGT\n>v2\nAAAA\n")
    result, out = run_summary(tmp_path / "lower", files, extra=["--imgvr-identity", "90"])
    assert result.returncode == 0, result.stdout + result.stderr
    assert read(out / "annotation.tsv")[0]["consensus_source"] == "IMGVR_strict"
    (tmp_path / "stricter").mkdir()
    (tmp_path / "stricter/catalog.fna").write_text(">v1\nACGT\n>v2\nAAAA\n")
    result, out = run_summary(
        tmp_path / "stricter",
        files,
        extra=["--imgvr-identity", "90", "--imgvr-coverage", "100.5"],
    )
    assert read(out / "annotation.tsv")[0]["consensus_source"] == "geNomAD"


def test_summary_rule_passes_the_configured_imgvr_thresholds():
    """The thresholds are taxonomy_consensus's; result_summary has no copy of them (owner, 2026-12-21)."""
    rule = (ROOT / "modules/result_summary/annotation_view.smk").read_text()
    block = rule.split("rule build_result_summary:", 1)[1].split("if not _needs_legacy:", 1)[0]
    assert "CTX.taxonomy_thresholds()[0]" in block
    assert "--imgvr-identity {params.identity} --imgvr-coverage {params.coverage}" in block


def test_summary_dag_uses_only_selected_annotation_source(tmp_path):
    import shutil

    command = shutil.which("snakemake")
    if not command:
        pytest.skip("Snakemake unavailable")
    (tmp_path / "catalog.fna").write_text(">v1\nACGT\n")
    (tmp_path / "db").mkdir()
    (tmp_path / "databases.yaml").write_text(yaml.safe_dump({"phabox": {"path": "db", "version": "fixture"}}))
    config = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "metagenome",
        "run": {"directory": "run"},
        "inputs": {"viral_catalog": "catalog.fna"},
        "databases": "databases.yaml",
        "modules": {
            "result_summary": {"enabled": True},
            # The consensus columns of a this-run taxonomy source come from taxonomy_consensus (CFG026).
            "taxonomy_consensus": {"enabled": True},
            "viral_annotation": {
                "enabled": True,
                "parameters": {"tools": {"phabox": True}},
            },
        },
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
    assert "wildcards: tool=phabox" in result.stdout
    for name in ("genomad", "imgvr", "dramv", "eggnog"):
        assert f"wildcards: tool={name}" not in result.stdout
    assert "rule assess_catalog_quality" not in result.stdout


def test_genomad_producer_taxonomy_supplies_consensus(tmp_path, monkeypatch):
    spec = importlib.util.spec_from_file_location(
        "genomad_test_adapter", ROOT / "modules/viral_annotation/scripts/run_tool.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    catalog = tmp_path / "catalog.fna"
    catalog.write_text(">v1\nACGT\n")

    def fake_run(argv, log):
        native = Path(argv[5])
        (native / "query_summary").mkdir(parents=True)
        (native / "query_annotate").mkdir()
        (native / "query_summary/query_virus_summary.tsv").write_text(
            "seq_name\tlength\tvirus_score\nv1\t4\t0.99\n"
        )
        (native / "query_annotate/query_taxonomy.tsv").write_text(
            "seq_name\tlineage\tagreement\ttaxid\nv1\tViruses;realm;kingdom;phylum;class\t0.9\t123\n"
        )
        (native / "query_aggregated_classification").mkdir()
        (native / "query_aggregated_classification/query_aggregated_classification.tsv").write_text(
            "seq_name\tchromosome_score\tplasmid_score\tvirus_score\tn_genes\nv1\t0.01\t0.02\t0.97\t1\n"
        )

    monkeypatch.setattr(module, "run", fake_run)
    output = tmp_path / "genomad"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "run_tool.py",
            "--tool",
            "genomad",
            "--input",
            str(catalog),
            "--database",
            str(tmp_path),
            "--output",
            str(output),
            "--work",
            str(tmp_path / "work"),
            "--log",
            str(tmp_path / "log"),
            "--settings",
            module_settings("viral_annotation"),
        ],
    )
    module.main()
    assert (output / "classification.tsv").read_text().startswith("seq_name\tchromosome_score")
    result, out = run_summary(tmp_path, {"genomad": str(output / "taxonomy.tsv")})
    assert result.returncode == 0, result.stdout + result.stderr
    row = read(out / "annotation.tsv")[0]
    assert row["consensus_source"] == "geNomAD" and row["genomad_class"] == "class"
    assert row["genomad_agreement"] == "0.9" and row["genomad_taxid"] == "123"


def test_low_breadth_count_and_tpm_are_both_filtered(tmp_path):
    spec = importlib.util.spec_from_file_location(
        "coverm_for_summary", ROOT / "workflow/scripts/abundance/aggregate_coverm.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    data = {
        "S1": {
            "v1": {
                "counts": 25,
                "tpm": 10,
                "rpkm": 8,
                "mean_depth": 3,
                "breadth_fraction": 0.2,
            },
            "v2": {
                "counts": 5,
                "tpm": 2,
                "rpkm": 1,
                "mean_depth": 1,
                "breadth_fraction": 0.9,
            },
        }
    }
    files = {}
    for name, metric in [
        ("counts", "counts"),
        ("tpm", "tpm"),
        ("rpkm", "rpkm"),
        ("mean_depth", "mean_depth"),
    ]:
        path = tmp_path / (name + ".tsv")
        module.matrix(path, ["v1", "v2"], ["S1"], data, metric, 0.75)
        files[name] = str(path)
    raw = tmp_path / "raw_counts.tsv"
    module.matrix(raw, ["v1", "v2"], ["S1"], data, "counts", None)
    assert read(raw)[0]["S1"] == "25.000000"
    result, out = run_summary(tmp_path, files)
    assert result.returncode == 0, result.stdout + result.stderr
    rows = read(out / "abundance.tsv")
    assert [row["tpm"] for row in rows] == [row["S1"] for row in read(Path(files["tpm"]))]
    assert float(rows[0]["count"]) == 0 and float(rows[0]["tpm"]) == 0
    assert float(rows[1]["count"]) == 5 and float(rows[1]["tpm"]) == 2


def test_dag_declares_genomad_taxonomy_and_breadth_filtered_counts(tmp_path):
    import shutil

    command = shutil.which("snakemake")
    if not command:
        pytest.skip("Snakemake unavailable")
    (tmp_path / "catalog.fna").write_text(">v1\nACGT\n")
    (tmp_path / "samples.tsv").write_text("sample\tread1\tread2\nS1\tr1.fq\tr2.fq\n")
    for name in ("r1.fq", "r2.fq"):
        (tmp_path / name).write_text("@r\nACGT\n+\nIIII\n")
    (tmp_path / "db").mkdir()
    (tmp_path / "databases.yaml").write_text(
        yaml.safe_dump({"genomad": {"path": "db", "version": "fixture"}})
    )
    config = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "run": {"directory": "run"},
        "inputs": {"viral_catalog": "catalog.fna"},
        "databases": "databases.yaml",
        "modules": {
            "result_summary": {"enabled": True},
            "taxonomy_consensus": {"enabled": True},
            "viral_abundance": {"enabled": True},
            "viral_annotation": {
                "enabled": True,
                "parameters": {"tools": {"genomad": True}},
            },
        },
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
    assert "rule viral_annotation_genomad" in result.stdout
    assert "viral_annotation/genomad/taxonomy.tsv" in result.stdout
    for tool in ("phabox", "imgvr", "dramv", "eggnog"):
        assert f"wildcards: tool={tool}" not in result.stdout
    start = result.stdout.index("rule publish_typed_summary:")
    job = result.stdout[start : result.stdout.index("\n\n", start)]
    assert "viral_annotation/genomad/features.tsv" in job
    assert "votu_counts_breadth_filtered.tsv" in job
    assert "votu_read_filtered_counts.tsv" not in job


CRISPR_FIELDS = "virus_id\thost\tnative_level\thost_rank\tmethod\tstatus\tevidence\tlimitation\n"
CATALOG3 = ">v1\nACGT\n>v2\nAAAA\n>v3\nCCCC\n"
CRISPR_ROWS = [
    [
        "v1",
        "Escherichia",
        "2",
        "genus",
        "CrisprOpenDB",
        "predicted",
        "database_spacer_based_host_prediction",
        "x",
    ],
    [
        "v2",
        "Bacillaceae",
        "4",
        "family_or_order_unresolved",
        "CrisprOpenDB",
        "predicted",
        "database_spacer_based_host_prediction",
        "x",
    ],
    [
        "v3",
        "",
        "",
        "",
        "CrisprOpenDB",
        "no_alignment_hit_reported",
        "no_supported_host",
        "x",
    ],
]


def crispr_table(tmp_path, rows):
    path = tmp_path / "crispr_host_evidence.tsv"
    path.write_text(CRISPR_FIELDS + "".join("\t".join(r) + "\n" for r in rows))
    return str(path)


def crispr_files(tmp_path, rows):
    files = {"crispropendb": crispr_table(tmp_path, rows)}
    for name in ("counts", "tpm", "rpkm", "mean_depth"):
        path = tmp_path / (name + ".tsv")
        path.write_text("vOTU\tS1\nv1\t2\nv2\t3\nv3\t0\n")
        files[name] = str(path)
    return files


def test_crispropendb_columns_state_and_parallel_host_edges(tmp_path):
    (tmp_path / "catalog.fna").write_text(CATALOG3)
    result, out = run_summary(tmp_path, crispr_files(tmp_path, CRISPR_ROWS))
    assert result.returncode == 0, result.stdout + result.stderr
    rows = {r["votu"]: r for r in read(out / "annotation.tsv")}
    assert (
        rows["v1"]["crispropendb_host"],
        rows["v1"]["crispropendb_native_level"],
        rows["v1"]["crispropendb_host_rank"],
    ) == ("Escherichia", "2", "genus")
    assert (
        rows["v2"]["crispropendb_host_rank"] == "family_or_order_unresolved"
        and rows["v2"]["crispropendb_native_level"] == "4"
    )
    assert (
        rows["v3"]["crispropendb_host"] == ""
        and rows["v3"]["crispropendb_status"] == "no_alignment_hit_reported"
    )
    assert all(r["crispropendb_state"] == "completed" for r in rows.values())
    states = {r["source"]: (r["state"], r["origin"]) for r in read(out / "sources.tsv")}
    assert states["crispropendb"] == ("completed", "imported") and states["phabox"] == (
        "disabled",
        "",
    )
    copies = module_reports(out, tmp_path / "modules")
    edges = read(Path(copies["host"]["host_coupling.tsv"]))
    assert {(e["source"], e["host"], e["votu"]) for e in edges} == {
        ("crispropendb", "Escherichia", "v1"),
        ("crispropendb", "Bacillaceae", "v2"),
    }
    assert "native_level=2;host_rank=genus" in [e for e in edges if e["votu"] == "v1"][0]["method"]
    assert {e["source"] for e in read(Path(copies["host"]["host_coupling_aggregates.tsv"]))} == {
        "crispropendb"
    }


def test_crispropendb_unresolved_host_keeps_method_status_without_edge(tmp_path):
    (tmp_path / "catalog.fna").write_text(CATALOG3)
    rows = [
        [
            "v1",
            "UNKNOWN",
            "3",
            "",
            "CrisprOpenDB",
            "unresolved_host",
            "no_supported_host",
            "x",
        ],
        [
            "v2",
            "",
            "",
            "",
            "CrisprOpenDB",
            "no_spacer_match_at_threshold",
            "no_supported_host",
            "x",
        ],
        [
            "v3",
            "",
            "",
            "",
            "CrisprOpenDB",
            "no_alignment_hit_reported",
            "no_supported_host",
            "x",
        ],
    ]
    result, out = run_summary(tmp_path, crispr_files(tmp_path, rows))
    assert result.returncode == 0, result.stdout + result.stderr
    got = {
        r["votu"]: (r["crispropendb_host"], r["crispropendb_status"]) for r in read(out / "annotation.tsv")
    }
    assert got == {
        "v1": ("", "unresolved_host"),
        "v2": ("", "no_spacer_match_at_threshold"),
        "v3": ("", "no_alignment_hit_reported"),
    }
    assert read(out / "host_coupling.tsv") == []


def test_crispropendb_no_hits_state_is_distinct_from_not_run(tmp_path):
    (tmp_path / "catalog.fna").write_text(CATALOG3)
    rows = [
        [
            v,
            "",
            "",
            "",
            "CrisprOpenDB",
            "no_alignment_hit_reported",
            "no_supported_host",
            "x",
        ]
        for v in ("v1", "v2", "v3")
    ]
    files = crispr_files(tmp_path, rows)
    status = tmp_path / "crispr_status.json"
    status.write_text(json.dumps({"state": "no_hits"}))
    out = tmp_path / "out"
    result = subprocess.run(
        [
            sys.executable,
            str(SUMMARY),
            "--catalog",
            str(tmp_path / "catalog.fna"),
            *retained_input_args(files, {"crispropendb": str(status)}),
            "--metadata",
            "",
            "--out",
            str(out),
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert {r["source"]: r["state"] for r in read(out / "sources.tsv")}["crispropendb"] == "no_hits"
    assert read(out / "host_coupling.tsv") == []
    assert {r["crispropendb_status"] for r in read(out / "annotation.tsv")} == {"no_alignment_hit_reported"}


def test_crispropendb_disabled_is_disabled_with_empty_columns(tmp_path):
    result, out = run_summary(tmp_path, {})
    assert result.returncode == 0, result.stdout + result.stderr
    assert {r["source"]: r["state"] for r in read(out / "sources.tsv")}["crispropendb"] == "disabled"
    rows = read(out / "annotation.tsv")
    assert all(
        r["crispropendb_state"] == "disabled"
        and r["crispropendb_host"] == ""
        and r["crispropendb_status"] == ""
        for r in rows
    )


def test_crispropendb_rejects_unknown_row_status(tmp_path):
    rows = [["v1", "Escherichia", "2", "genus", "CrisprOpenDB", "guess", "x", "x"]]
    result, _ = run_summary(tmp_path, {"crispropendb": crispr_table(tmp_path, rows)})
    assert result.returncode != 0 and "Unknown CrisprOpenDB row status" in result.stderr


def test_summary_dag_takes_crispr_evidence_as_input(tmp_path):
    import shutil

    command = shutil.which("snakemake")
    if not command:
        pytest.skip("Snakemake unavailable")
    (tmp_path / "catalog.fna").write_text(">v1\nACGT\n")
    (tmp_path / "cli").mkdir()
    (tmp_path / "cli/CL_Interface.py").write_text("# fixture\n")
    (tmp_path / "db").mkdir()
    (tmp_path / "databases.yaml").write_text(
        yaml.safe_dump({"crispropendb": {"path": "db", "version": "fixture"}})
    )
    modules = {
        "result_summary": {"enabled": True},
        "crispr_host_prediction": {
            "enabled": True,
            "parameters": {"cli": "cli/CL_Interface.py"},
        },
    }
    config = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "metagenome",
        "run": {"directory": "run"},
        "inputs": {"viral_catalog": "catalog.fna"},
        "databases": "databases.yaml",
        "modules": modules,
    }
    config_file = tmp_path / "config.yaml"
    config_file.write_text(yaml.safe_dump(config))
    result = subprocess.run(
        [
            command,
            "-s",
            str(ROOT / "workflow/Snakefile"),
            "--configfile",
            str(config_file),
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
    block = result.stdout.split("rule publish_typed_summary:")[1].split("\n\n")[0]
    inputs = next(line for line in block.splitlines() if line.strip().startswith("input:"))
    assert (
        "crispr_host_prediction/products/features.tsv" in inputs
        and "crispr_host_prediction/products/features.status.json" in inputs
    )
    # sources.tsv still names the native evidence table the product was made from.
    assert "crispr_host_prediction/host_evidence.tsv" in block
    assert "rule crispr_host_evidence:" in result.stdout


def test_result_summary_template_has_null_flag_and_crispr_imports():
    imports = yaml.safe_load((ROOT / "modules/result_summary/config.yaml").read_text())["imports"]
    assert imports["crispropendb"] is None and imports["contamination_flags"] is None


def test_imported_flags_and_crispr_evidence_are_completed_imports_without_a_status(
    tmp_path,
):
    (tmp_path / "catalog.fna").write_text(CATALOG3)
    rows = [
        [
            v,
            "",
            "",
            "",
            "CrisprOpenDB",
            "no_alignment_hit_reported",
            "no_supported_host",
            "x",
        ]
        for v in ("v1", "v2", "v3")
    ]
    files = crispr_files(tmp_path, rows)
    flags = tmp_path / "votu_flags.tsv"
    flags.write_text(
        "votu\tlikely_bacterial\tplasmid_like\tflags\treason\n"
        + "".join(f"{v}\tno\tno\t\tnone\n" for v in ("v1", "v2", "v3"))
    )
    files["contamination_flags"] = str(flags)
    result, out = run_summary(tmp_path, files)
    assert result.returncode == 0, result.stdout + result.stderr
    # An import is completed once read, and imported is its origin, not its state (decision B5-D4).
    states = {r["source"]: (r["state"], r["origin"]) for r in read(out / "sources.tsv")}
    assert states["crispropendb"] == ("completed", "imported")
    assert states["contamination_flags"] == ("completed", "imported")
    assert {r["contamination_flags_state"] for r in read(out / "annotation.tsv")} == {"completed"}


def test_summary_dag_reads_imported_crispr_evidence_and_flags(tmp_path):
    import shutil

    command = shutil.which("snakemake")
    if not command:
        pytest.skip("Snakemake unavailable")
    (tmp_path / "catalog.fna").write_text(">v1\nACGT\n")
    (tmp_path / "old").mkdir()
    (tmp_path / "old/host_evidence.tsv").write_text("votu\n")
    (tmp_path / "old/votu_flags.tsv").write_text("votu\n")
    (tmp_path / "cli").mkdir()
    (tmp_path / "cli/CL_Interface.py").write_text("# fixture\n")
    (tmp_path / "db").mkdir()
    (tmp_path / "databases.yaml").write_text(
        yaml.safe_dump({"crispropendb": {"path": "db", "version": "fixture"}})
    )
    imports = {
        "crispropendb": "old/host_evidence.tsv",
        "contamination_flags": "old/votu_flags.tsv",
    }
    config = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "metagenome",
        "run": {"directory": "run"},
        "inputs": {"viral_catalog": "catalog.fna"},
        "databases": "databases.yaml",
        "modules": {
            "result_summary": {"enabled": True, "parameters": {"imports": imports}},
            # an enabled producer is not read when its import is set
            "crispr_host_prediction": {
                "enabled": True,
                "parameters": {"cli": "cli/CL_Interface.py"},
            },
        },
    }
    config_file = tmp_path / "config.yaml"
    config_file.write_text(yaml.safe_dump(config))
    result = subprocess.run(
        [
            command,
            "-s",
            str(ROOT / "workflow/Snakefile"),
            "--configfile",
            str(config_file),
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
    block = result.stdout.split("rule build_result_summary:")[1].split("\n\n")[0]
    assert "old/host_evidence.tsv" in block and "old/votu_flags.tsv" in block
    inputs = next(line for line in block.splitlines() if line.strip().startswith("input:"))
    assert "crispr_host_prediction" not in inputs
    assert "rule contamination_flags:" not in result.stdout


@pytest.mark.parametrize("empty", [False, True], ids=["populated", "empty"])
def test_named_result_table_adapters_match_legacy_outputs(tmp_path, empty):
    phabox = tmp_path / "PhaBOX native.tsv"
    genomad = tmp_path / "geNomad=result.tsv"
    phabox.write_text("Accession\tLineage\tTYPE\n" + ("" if empty else "v1\tclass:C;family:F\ttemperate\n"))
    genomad.write_text("seq_name\tlineage\n" + ("" if empty else "v1\tViruses;R;K;P;C\n"))
    if empty:
        (tmp_path / "catalog.fna").touch()
    status = tmp_path / "geNomad state.json"
    status.write_text(json.dumps({"state": "empty_candidates" if empty else "completed"}))
    statuses = {"genomad": str(status)}
    files = {}
    if not empty:
        for metric in ("counts", "tpm", "rpkm", "mean_depth"):
            matrix = tmp_path / f"{metric}.tsv"
            matrix.write_text("vOTU\tS1\nv1\t2\nv2\t0\n")
            files[metric] = str(matrix)

    legacy, expected = run_summary(
        tmp_path,
        {**files, "phabox": str(phabox), "genomad": str(genomad)},
        statuses=statuses,
        readers=(),
    )
    assert legacy.returncode == 0, legacy.stderr
    baseline = {path.name: path.read_bytes() for path in expected.iterdir()}
    for names in (("phabox",), ("phabox", "genomad"), None):
        specific = {"phabox": str(phabox), "genomad": str(genomad)}
        named = tmp_path / "-".join(names or ("default",))
        result, _ = run_summary(
            tmp_path,
            {**files, **specific},
            statuses=statuses,
            readers=names,
            extra=("--out", str(named)),
        )
        assert result.returncode == 0, result.stderr
        assert {p.name: p.read_bytes() for p in named.iterdir()} == baseline


@pytest.mark.parametrize(
    "tables,bundles,error",
    [
        ('{"phabox":{"reader":"native"}}', "{}", "requires path and reader"),
        (
            '{"tool":{"path":"/source.tsv","reader":"native"}}',
            "{}",
            "no named native table reader",
        ),
        (
            '{"phabox":{"path":"/one.tsv","reader":"native"},"phabox":{"path":"/two.tsv","reader":"native"}}',
            "{}",
            "duplicate JSON key",
        ),
        (
            '{"iphop":{"path":"/genus.tsv","reader":"saved"}}',
            '{"iphop":{"files":{"iphop_record":"/predictions.json"}}}',
            "listed twice",
        ),
    ],
)
def test_invalid_adapter_selection_leaves_no_result_directory(tmp_path, tables, bundles, error):
    binding = f'{{"schema_version":1,"tables":{tables},"bundles":{bundles},"statuses":{{}}}}'
    result, out = run_summary(tmp_path, {}, binding=binding)
    assert result.returncode == 2 and error in result.stderr
    assert not out.exists()


def test_named_adapter_rejects_wrong_native_header(tmp_path):
    malformed = tmp_path / "phabox.tsv"
    malformed.write_text("Unrelated\tStatus\nv1\tprevious tool failure\n")
    process, out = run_summary(tmp_path, {"phabox": str(malformed)})
    assert process.returncode != 0 and "Accession" in process.stderr
    assert not (out / "status.json").exists()


def test_named_empty_catalog_status_cannot_mask_stale_taxonomy_rows(tmp_path):
    (tmp_path / "catalog.fna").touch()
    table = tmp_path / "taxonomy.tsv"
    table.write_text("seq_name\tlineage\nold\tViruses;Realm\n")
    status = tmp_path / "genomad.json"
    status.write_text(json.dumps({"state": "empty_candidates"}))
    process, out = run_summary(
        tmp_path,
        {"genomad": str(table)},
        statuses={"genomad": str(status)},
    )
    assert process.returncode != 0 and "empty_candidates disagrees" in process.stderr
    assert not (out / "status.json").exists()


def test_opt_in_phabox_fallback_keeps_source_fields_distinct(tmp_path):
    genomad = tmp_path / "genomad.tsv"
    genomad.write_text(
        "seq_name\tlineage\n" "v1\tViruses;Realm;Kingdom;Phylum\n" "v2\tViruses;Realm;Kingdom;Phylum;Class\n"
    )
    phabox = tmp_path / "phabox.tsv"
    phabox.write_text("Accession\tLineage\nv1\tclass:Other;family:Fam\nv2\tclass:Other;family:OtherFam\n")
    files = {"genomad": str(genomad), "phabox": str(phabox)}
    result, legacy = run_summary(tmp_path, files)
    assert result.returncode == 0, result.stderr
    assert read(legacy / "annotation.tsv")[0]["consensus_source"] == "geNomAD"

    alternative = tmp_path / "alternative"
    result, _ = run_summary(
        tmp_path,
        files,
        extra=(
            "--taxonomy-policy",
            "phabox_without_genomad_class",
            "--out",
            str(alternative),
        ),
    )
    assert result.returncode == 0, result.stderr
    first, second = read(alternative / "annotation.tsv")
    assert (
        first["genomad_class"],
        first["consensus_family"],
        first["consensus_family_source"],
    ) == (
        "Phylum_Unclassified",
        "Fam",
        "PhaBOX2",
    )
    assert second["consensus_source"] == "geNomAD" and second["phabox_family_check"] == "class_conflict"
    assert (
        json.loads((alternative / "status.json").read_text())["taxonomy_policy"]
        == "phabox_without_genomad_class"
    )


def test_genomad_virus_summary_is_not_a_taxonomy_table(tmp_path):
    virus_summary = tmp_path / "query_virus_summary.tsv"
    virus_summary.write_text("seq_name\ttaxonomy\tdummy_column\nv1\tViruses;R;K;P;Class\t0.8\n")
    result, out = run_summary(tmp_path, {"genomad": str(virus_summary)})
    assert result.returncode != 0 and "lineage" in result.stderr
    assert not (out / "status.json").exists()
