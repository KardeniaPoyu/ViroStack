"""The default abundance policy (breadth_filtered) on a hand-computed fixture and its resolver."""

from __future__ import annotations

import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "workflow/scripts/abundance/breadth_filtered.py"
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from control.config import ConfigError, load_context  # noqa: E402

spec = importlib.util.spec_from_file_location("breadth_filtered_under_test", SCRIPT)
bf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bf)

LENGTHS = {"A": 1000, "B": 2000}
COVERAGE_HEADER = "#rname\tstartpos\tendpos\tnumreads\tcovbases\tcoverage\tmeandepth\tmeanbaseq\tmeanmapq"
# sample -> vOTU -> (mapped reads, breadth percent, mean depth). B in s1 sits exactly on the 90 floor,
# A in s2 sits just under it.
MAPPING = {
    "s1": {"A": (100, 95.0, 3.5), "B": (50, 90.0, 1.25)},
    "s2": {"A": (10, 89.99, 0.5), "B": (40, 100.0, 7.0)},
}


def write_fixture(root: Path) -> tuple[Path, Path, Path]:
    samples = root / "samples.tsv"
    samples.write_text("sample\tread1\tread2\ns2\tx\ty\ns1\tx\ty\n")
    catalog = root / "catalog.fna"
    catalog.write_text("".join(f">{name}\n{'ACGT' * (length // 4)}\n" for name, length in LENGTHS.items()))
    mapping = root / "mapping"
    for sample, rows in MAPPING.items():
        folder = mapping / sample
        folder.mkdir(parents=True)
        idx = [f"{name}\t{LENGTHS[name]}\t{rows[name][0]}\t0" for name in LENGTHS] + ["*\t0\t0\t7"]
        (folder / "idxstats.tsv").write_text("\n".join(idx) + "\n")
        cov = [COVERAGE_HEADER]
        for name in LENGTHS:
            reads, breadth, depth = rows[name]
            cov.append(f"{name}\t1\t{LENGTHS[name]}\t{reads}\t0\t{breadth}\t{depth}\t30\t60")
        (folder / "coverage.tsv").write_text("\n".join(cov) + "\n")
        (folder / "status.json").write_text(json.dumps({"state": "succeeded", "counted_records": "primary"}))
    return samples, catalog, mapping


def reference_formula(sample: str, floor: float) -> dict[str, dict[str, float]]:
    """Direct, independent statement of the study's formula."""
    rows = MAPPING[sample]
    kept = {n: (rows[n][0] if rows[n][1] >= floor else 0) for n in LENGTHS}
    total = sum(kept.values())
    rate = {n: kept[n] / (LENGTHS[n] / 1000) for n in LENGTHS}
    rate_sum = sum(rate.values())
    return {
        "counts": {n: float(kept[n]) for n in LENGTHS},
        "tpm": {n: rate[n] / rate_sum * 1e6 if rate_sum else 0.0 for n in LENGTHS},
        "rpkm": {n: kept[n] * 1e9 / (total * LENGTHS[n]) if total else 0.0 for n in LENGTHS},
        "depth": {n: rows[n][2] if kept[n] else 0.0 for n in LENGTHS},
        "breadth": {n: rows[n][1] for n in LENGTHS},
    }


def read_matrix(path: Path) -> dict[str, dict[str, str]]:
    lines = path.read_text().splitlines()
    header = lines[0].split("\t")
    assert header[0] == "vOTU"
    return {row.split("\t")[0]: dict(zip(header[1:], row.split("\t")[1:])) for row in lines[1:]}


def run_default(root: Path, floor: str = "90") -> Path:
    samples, catalog, mapping = write_fixture(root)
    out = root / "out"
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--samples",
            str(samples),
            "--catalog",
            str(catalog),
            "--mapping-dir",
            str(mapping),
            "--output",
            str(out),
            "--min-reference-coverage-percent",
            floor,
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    return out


def test_hand_computed_literals(tmp_path):
    out = run_default(tmp_path)
    counts = read_matrix(out / "votu_counts_breadth_filtered.tsv")
    assert counts["A"] == {"s1": "100.000000", "s2": "0.000000"}
    assert counts["B"] == {"s1": "50.000000", "s2": "40.000000"}
    tpm = read_matrix(out / "votu_tpm.tsv")
    # s1 rates: A 100/1.0, B 50/2.0 -> 100:25 -> 800000:200000. s2: only B survives.
    assert tpm["A"] == {"s1": "800000.000000", "s2": "0.000000"}
    assert tpm["B"] == {"s1": "200000.000000", "s2": "1000000.000000"}
    rpkm = read_matrix(out / "votu_rpkm.tsv")
    assert rpkm["A"]["s1"] == "666666.666667" and rpkm["B"]["s1"] == "166666.666667"
    assert rpkm["B"]["s2"] == "500000.000000"
    depth = read_matrix(out / "votu_mean_depth.tsv")
    assert depth["A"] == {"s1": "3.500000", "s2": "0.000000"}
    assert depth["B"] == {"s1": "1.250000", "s2": "7.000000"}
    breadth = read_matrix(out / "votu_reference_breadth_percent.tsv")
    assert breadth["A"] == {"s1": "95.000000", "s2": "89.990000"}
    assert breadth["B"] == {"s1": "90.000000", "s2": "100.000000"}
    raw = read_matrix(out / "unfiltered/votu_raw_mapped_reads.tsv")
    assert raw["A"] == {"s1": "100.000000", "s2": "10.000000"}
    assert not (out / "votu_read_filtered_counts.tsv").exists()
    summary = (out / "sample_mapping_summary.tsv").read_text().splitlines()
    assert summary[1].split("\t") == ["s1", "150", "150", "2", "2", "90.000000"]
    assert summary[2].split("\t") == ["s2", "50", "40", "2", "1", "90.000000"]
    record = json.loads((out / "status.json").read_text())
    assert record["state"] == "succeeded" and record["policy"] == "breadth_filtered"
    assert record["min_reference_coverage_percent"] == 90.0 and record["breadth_filtered"] is True


@pytest.mark.parametrize("floor", [0.0, 90.0, 95.0, 100.0])
def test_matches_direct_formula_at_any_floor(tmp_path, floor):
    out = run_default(tmp_path, str(floor))
    files = {
        "counts": "votu_counts_breadth_filtered.tsv",
        "tpm": "votu_tpm.tsv",
        "rpkm": "votu_rpkm.tsv",
        "depth": "votu_mean_depth.tsv",
        "breadth": "votu_reference_breadth_percent.tsv",
    }
    for sample in MAPPING:
        expected = reference_formula(sample, floor)
        for key, name in files.items():
            observed = read_matrix(out / name)
            for votu in LENGTHS:
                assert observed[votu][sample] == f"{expected[key][votu]:.6f}", (key, votu, sample, floor)


def test_floor_is_inclusive(tmp_path):
    # B in s1 is exactly 90.0: kept at floor 90, dropped when the floor rises a hair.
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    kept = read_matrix(run_default(tmp_path / "a", "90") / "votu_counts_breadth_filtered.tsv")
    assert kept["B"]["s1"] == "50.000000"
    dropped = read_matrix(run_default(tmp_path / "b", "90.01") / "votu_counts_breadth_filtered.tsv")
    assert dropped["B"]["s1"] == "0.000000"


def test_equals_source_aggregator(tmp_path):
    source = os.environ.get("VIROME_SOURCE_AGGREGATOR")
    if not source or not Path(source).is_file():
        pytest.skip("set VIROME_SOURCE_AGGREGATOR to the migration-source aggregator to compare")
    out = run_default(tmp_path)
    flat = tmp_path / "flat"
    flat.mkdir()
    for sample in MAPPING:
        for name in ("idxstats", "coverage"):
            text = (tmp_path / "mapping" / sample / f"{name}.tsv").read_text()
            (flat / f"{sample}.{name}.tsv").write_text(text)
    (tmp_path / "meta.tsv").write_text("sample_id\ns1\ns2\n")
    ref = tmp_path / "ref"
    ref.mkdir()
    names = ["raw", "counts", "tpm", "rpkm", "depth", "breadth", "summary"]
    argv = [sys.executable, source, "--metadata", str(tmp_path / "meta.tsv"), "--mapping-dir", str(flat)]
    flags = ["--raw-counts", "--counts", "--tpm", "--rpkm", "--mean-depth", "--breadth", "--sample-summary"]
    for flag, name in zip(flags, names):
        argv += [flag, str(ref / f"{name}.tsv")]
    result = subprocess.run(argv + ["--min-reference-coverage-percent", "90"], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    pairs = {
        "raw": "unfiltered/votu_raw_mapped_reads.tsv",
        "counts": "votu_counts_breadth_filtered.tsv",
        "tpm": "votu_tpm.tsv",
        "rpkm": "votu_rpkm.tsv",
        "depth": "votu_mean_depth.tsv",
        "breadth": "votu_reference_breadth_percent.tsv",
        "summary": "sample_mapping_summary.tsv",
    }
    for name, ours in pairs.items():
        assert (out / ours).read_bytes() == (ref / f"{name}.tsv").read_bytes(), name


def test_empty_catalog_is_its_own_state(tmp_path):
    samples = tmp_path / "samples.tsv"
    samples.write_text("sample\ns1\n")
    catalog = tmp_path / "catalog.fna"
    catalog.write_text("")
    folder = tmp_path / "mapping" / "s1"
    folder.mkdir(parents=True)
    (folder / "status.json").write_text(json.dumps({"state": "no_candidates"}))
    state = bf.aggregate(str(samples), str(catalog), tmp_path / "mapping", tmp_path / "out", 90.0)
    assert state == "no_candidates"
    assert (tmp_path / "out/votu_tpm.tsv").read_text() == "vOTU\ts1\n"
    assert json.loads((tmp_path / "out/status.json").read_text())["state"] == "no_candidates"


def test_mapping_must_describe_the_catalog(tmp_path):
    samples, catalog, mapping = write_fixture(tmp_path)
    (mapping / "s1" / "idxstats.tsv").write_text("A\t1000\t5\t0\n*\t0\t0\t0\n")
    with pytest.raises(ValueError, match="differ from the catalog"):
        bf.aggregate(str(samples), str(catalog), mapping, tmp_path / "out", 90.0)


def test_invalid_floor_is_rejected(tmp_path):
    samples, catalog, mapping = write_fixture(tmp_path)
    with pytest.raises(ValueError, match="between 0 and 100"):
        bf.aggregate(str(samples), str(catalog), mapping, tmp_path / "out", 900.0)


def context(tmp_path: Path, parameters: dict | None):
    (tmp_path / "samples.tsv").write_text("sample\tread1\tread2\ns1\ta\tb\n")
    (tmp_path / "v.fna").write_text(">v\nACGT\n")
    entry: dict = {"enabled": True}
    if parameters is not None:
        entry["parameters"] = parameters
    config = {
        "schema_version": 1,
        "project": {"id": "x", "root": str(tmp_path)},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "run": {"directory": "run"},
        "inputs": {"viral_catalog": "v.fna"},
        "modules": {"viral_abundance": entry},
    }
    file = tmp_path / "config.yaml"
    file.write_text(yaml.safe_dump(config))
    return load_context(file, ROOT)


def test_resolver_breadth_filtered_paths(tmp_path):
    ctx = context(tmp_path, {"default_policy": "breadth_filtered", "coverm_policies": []})
    base = Path(ctx.result("viral_abundance"))
    assert ctx.viral_abundance_policies() == ["breadth_filtered"]
    # Consumers read the policy's own folder (B4-D5); the unprefixed names hold copies of the default.
    assert Path(ctx.viral_abundance("tpm")) == base / "breadth_filtered/votu_tpm.tsv"
    assert Path(ctx.viral_abundance("counts")) == base / "breadth_filtered/votu_counts_breadth_filtered.tsv"
    breadth = "breadth_filtered/votu_reference_breadth_percent.tsv"
    assert Path(ctx.viral_abundance("breadth")) == base / breadth
    assert Path(ctx.viral_abundance_copy("tpm")) == base / "votu_tpm.tsv"
    assert Path(ctx.viral_abundance_copy("breadth")) == base / "votu_reference_breadth_percent.tsv"
    with pytest.raises(ConfigError, match="not computed"):
        ctx.viral_abundance("tpm", "strict")


def test_resolver_coverm_policies_are_optional_and_prefixed(tmp_path):
    ctx = context(tmp_path, {"coverm_policies": ["primary", "strict"]})
    base = Path(ctx.result("viral_abundance"))
    assert Path(ctx.viral_abundance("tpm", "strict")) == base / "coverm_strict/votu_tpm.tsv"
    assert Path(ctx.viral_abundance("tpm", "primary")) == base / "coverm_primary/votu_tpm.tsv"
    assert Path(ctx.viral_abundance("tpm", "breadth_filtered")) == base / "breadth_filtered/votu_tpm.tsv"
    assert Path(ctx.viral_abundance("tpm")) == base / "coverm_primary/votu_tpm.tsv"
    assert Path(ctx.viral_abundance_copy("breadth")) == base / "votu_reference_breadth_fraction.tsv"


def test_resolver_follows_default_policy_and_rejects_bad_settings(tmp_path):
    ctx = context(tmp_path, {"coverm_policies": ["strict"], "default_policy": "strict"})
    assert ctx.viral_abundance("tpm").endswith("coverm_strict/votu_tpm.tsv")
    (tmp_path / "bad").mkdir()
    with pytest.raises(ConfigError, match="coverm_policies"):
        context(tmp_path / "bad", {"coverm_policies": ["loose"]}).viral_abundance("tpm")


def test_reuse_products_match_the_resolver(tmp_path):
    ctx = context(tmp_path, {"coverm_policies": ["primary", "strict"]})
    table = yaml.safe_load((ROOT / "config/reuse.yaml").read_text())["modules"]["viral_abundance"]
    expected = {
        f"{prefix}{metric}": ctx.viral_abundance(metric, policy)
        for prefix, policy in (("", "breadth_filtered"), ("primary_", "primary"), ("strict_", "strict"))
        for metric in ("counts", "tpm", "rpkm", "mean_depth")
    }
    products = {item["id"]: item["path"] for item in table["products"]}
    assert products.keys() == expected.keys()
    for name, path in products.items():
        assert expected[name].endswith("/" + path.removeprefix("results/")), name
