"""Kraken source-summary regressions and explicit FAPROTAX DAG wiring."""

import csv
import importlib.util
import shutil
import subprocess
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location(
    "kraken_summary", ROOT / "workflow/scripts/microbial/kraken_summary.py"
)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def report(path, rows):
    path.write_text(
        "".join(
            f"{pct}\t{clade}\t{direct}\t{rank}\t{taxid}\t{name}\n"
            for pct, clade, direct, rank, taxid, name in rows
        )
    )


def test_summary_keeps_long_rows_and_single_rank_clade_counts(tmp_path):
    a, b = tmp_path / "a.report", tmp_path / "b.report"
    common = [
        ("100", 100, 0, "R", 1, "root"),
        ("90", 90, 1, "D", 2, "  Bacteria"),
        ("60", 60, 1, "P", 3, "    Firmicutes"),
        ("30", 30, 5, "G", 4, "      Bacillus"),
    ]
    report(
        a,
        common
        + [
            ("20", 20, 3, "S", 5, "        Bacillus alpha"),
            ("12", 12, 12, "S1", 6, "          Bacillus alpha strain"),
            ("10", 10, 10, "S", 7, "        Bacillus beta"),
        ],
    )
    report(b, common + [("7", 7, 2, "S", 5, "        Bacillus alpha")])
    merged, taxa = tmp_path / "merged.tsv", tmp_path / "taxa.tsv"
    module.summarize(["A", "B"], [a, b], "S", merged, taxa, tmp_path / "totals.tsv", "read_pairs")
    with merged.open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert len(rows) == 12 and any(r["rank_code"] == "S1" and r["clade_reads"] == "12" for r in rows)
    assert [r["taxon_reads"] for r in rows if r["taxid"] == "5"] == ["3", "2"]
    with taxa.open() as f:
        result = list(csv.DictReader(f, delimiter="\t"))
    assert result == [
        {"taxonomy": "Rroot|k__Bacteria|p__Firmicutes|g__Bacillus|s__Bacillus alpha", "A": "20", "B": "7"},
        {"taxonomy": "Rroot|k__Bacteria|p__Firmicutes|g__Bacillus|s__Bacillus beta", "A": "10", "B": "0"},
    ]
    module.summarize(["A", "B"], [a, b], "G", merged, taxa, tmp_path / "totals.tsv", "read_pairs")
    with taxa.open() as f:
        genus = list(csv.DictReader(f, delimiter="\t"))
    assert genus == [{"taxonomy": "Rroot|k__Bacteria|p__Firmicutes|g__Bacillus", "A": "30", "B": "30"}]
    with pytest.raises(ValueError, match="rank"):
        module.summarize(["A"], [a], "S1", merged, taxa, tmp_path / "totals.tsv", "read_pairs")


def test_missing_or_truncated_report_fails_but_unclassified_is_valid(tmp_path):
    normal = tmp_path / "normal.report"
    report(normal, [("100", 10, 0, "R", 1, "root"), ("80", 8, 8, "S", 2, "  species")])
    broken = tmp_path / "broken.report"
    merged = tmp_path / "merged.tsv"
    taxa = tmp_path / "taxa.tsv"
    for content in (
        "",
        "incomplete\tline\n",
        "100\t10\t10\tU\t0\tunclassified\ntruncated\n",
        "100\t10\t10\tU\t0\tunclassified\textra\n",
    ):
        broken.write_text(content)
        with pytest.raises(ValueError, match="Kraken2 report"):
            module.summarize(
                ["a", "b"], [normal, broken], "S", merged, taxa, tmp_path / "totals.tsv", "read_pairs"
            )
    report(broken, [("100", 10, 10, "U", 0, "unclassified")])
    module.summarize(["a", "b"], [normal, broken], "S", merged, taxa, tmp_path / "totals.tsv", "read_pairs")
    with taxa.open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert rows[0]["a"] == "8" and rows[0]["b"] == "0"


def test_duplicate_lineage_does_not_silently_overwrite_taxids(tmp_path):
    sample = tmp_path / "sample.report"
    report(
        sample,
        [
            ("100", 10, 0, "R", 1, "root"),
            ("90", 9, 0, "G", 10, "  genus"),
            ("40", 4, 2, "S", 11, "    same species"),
            ("50", 5, 3, "S", 12, "    same species"),
        ],
    )
    with pytest.raises(ValueError, match="Duplicate Kraken2 lineage.*taxid 12"):
        module.summarize(
            ["a"], [sample], "S", tmp_path / "merged", tmp_path / "taxa", tmp_path / "totals", "read_pairs"
        )


SNAKEMAKE = shutil.which("snakemake")


@pytest.mark.skipif(not SNAKEMAKE, reason="Snakemake unavailable")
@pytest.mark.parametrize(
    "source,enable_kraken,expect_success",
    [("kraken2", True, True), ("kraken2", False, False), ("external", False, True)],
)
def test_faprotax_source_explicit_native_dag(tmp_path, source, enable_kraken, expect_success):
    (tmp_path / "samples.tsv").write_text("sample\tread1\tread2\ns\tr1.fq\tr2.fq\n")
    for n in ("r1.fq", "r2.fq"):
        (tmp_path / n).write_text("@r\nACGT\n+\nIIII\n")
    (tmp_path / "taxonomy.tsv").write_text("taxonomy\ts\nk__Bacteria\t1\n")
    for name in ("kraken2", "faprotax"):
        (tmp_path / name).mkdir()
    (tmp_path / "databases.yaml").write_text(
        yaml.safe_dump({name: {"path": name, "version": "fixture"} for name in ("kraken2", "faprotax")})
    )
    fap = {"enabled": True, "taxonomy_source": source}
    if source == "external":
        fap["taxonomy_table"] = "taxonomy.tsv"
    modules = {"reference_annotation": {"enabled": True, "parameters": {"faprotax": fap}}}
    if enable_kraken:
        modules["microbial_profiles"] = {"enabled": True, "parameters": {"tools": {"kraken2": True}}}
    cfg = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "run": {"directory": "runs/one"},
        "databases": "databases.yaml",
        "modules": modules,
    }
    config = tmp_path / "config.yaml"
    config.write_text(yaml.safe_dump(cfg))
    cmd = [
        SNAKEMAKE,
        "-s",
        str(ROOT / "workflow/Snakefile"),
        "--configfile",
        str(config),
        "--directory",
        str(tmp_path),
        "--runtime-source-cache-path",
        str(tmp_path / "cache"),
        "--cores",
        "2",
        "--dry-run",
        "--rerun-triggers",
        "mtime",
    ]
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=90)
    if expect_success:
        assert result.returncode == 0, result.stdout + result.stderr
        assert "rule reference_faprotax:" in result.stdout
        assert ("rule microbial_kraken2_summary:" in result.stdout) == enable_kraken
        if enable_kraken:
            assert "rule microbial_kraken2:" in result.stdout
    else:
        assert (
            result.returncode != 0
            and "requires an explicitly enabled Kraken2 profile" in result.stdout + result.stderr
        )
