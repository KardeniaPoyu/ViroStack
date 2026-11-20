"""KEGG finishes on legal empty inputs with its own state and header-only tables (audit V34, goal
audit-batch5 A5).

Audit case: an empty viral catalog gives a header-only annotation.tsv and abundance; the KEGG entry
(`guarded_evidence.py kegg`) and the helper (`aggregate_kegg_modules.py`) stopped with `Empty annotation
catalog`, while one representative with a DRAM-v `no_hits` finished. Each case here goes from the
result_summary entry to the KEGG entry as the rules call them:

* zero representatives: `empty_candidates`;
* representatives without a KO (DRAM-v ran and found none, or recorded no_hits): `no_hits`;
* no KO source ran (DRAM-v and eggNOG disabled): `unavailable`, never a zero-hit result.

The manifest's `state` says which; the category and detail tables are header-only, and the layer totals
list zero carriers only after a search (no_hits), not when nothing was searched.
"""

import csv
import json
import subprocess
import sys
from pathlib import Path

import pytest

from retained_summary_test_support import retained_input_args

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow/scripts"
DRAMV_HEADER = "scaffold\tgene_position\tstart_position\tend_position\tamg_flags\tko_id\tkegg_hit\n"
TABLES = [
    f"kegg_{layer}_{metric}.tsv"
    for layer in ("pathway", "module", "brite")
    for metric in ("tpm", "mapped_reads")
]
TABLES += ["kegg_ko_pathway_module_brite_detail.tsv", "kegg_carrier_selection.tsv"]


def run(command):
    return subprocess.run([str(part) for part in command], capture_output=True, text=True)


def master(tmp_path: Path, votus: list[str], dramv_rows: str | None, dramv_state: str | None) -> Path:
    """result_summary's annotation.tsv from its own entry, with DRAM-v as the rule binds it (or none)."""
    catalog = tmp_path / "catalog.fna"
    catalog.write_text("".join(f">{v}\n{'ACGT' * 50}\n" for v in votus))
    sources, statuses = {}, {}
    if dramv_rows is not None:
        (tmp_path / "dramv.tsv").write_text(DRAMV_HEADER + dramv_rows)
        sources["dramv"] = str(tmp_path / "dramv.tsv")
    if dramv_state:
        (tmp_path / "dramv_status.json").write_text(json.dumps({"state": dramv_state}))
        statuses["dramv"] = str(tmp_path / "dramv_status.json")
    out = tmp_path / "summary"
    result = run(
        [
            sys.executable,
            ROOT / "modules/result_summary/scripts/retained_build.py",
            "--catalog",
            catalog,
        ]
        + [*retained_input_args(sources, statuses), "--metadata", "", "--out", out]
    )
    assert result.returncode == 0, result.stderr
    return out / "annotation.tsv"


def kegg_inputs(tmp_path: Path, votus: list[str]) -> tuple[Path, Path, Path]:
    abundance = tmp_path / "abundance.tsv"
    abundance.write_text("sample_id\tvotu\ttpm\tmapped_reads\n" + "".join(f"S1\t{v}\t5\t3\n" for v in votus))
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text("sample_id\nS1\n")
    mapping = tmp_path / "mapping"
    mapping.mkdir()
    for layer, target in (
        ("pathway", "map00001"),
        ("module", "M00001"),
        ("brite", "br00001"),
    ):
        (mapping / f"ko_to_{layer}.tsv").write_text(f"K00001\t{target}\n")
        (mapping / f"{layer}_list.tsv").write_text(f"{target}\tname\n")
    return abundance, metadata, mapping


def guarded_kegg(
    tmp_path: Path, annotation: Path, votus: list[str], carriers: str = "keep"
) -> tuple[subprocess.CompletedProcess, Path]:
    abundance, metadata, mapping = kegg_inputs(tmp_path, votus)
    out = tmp_path / "kegg"
    command = [sys.executable, SCRIPTS / "evidence/guarded_evidence.py", "kegg"]
    command += [
        "--script",
        SCRIPTS / "evidence/aggregate_kegg_modules.py",
        "--master",
        annotation,
    ]
    command += [
        "--abundance",
        abundance,
        "--metadata",
        metadata,
        "--kofam-dir",
        mapping,
        "--outdir",
        out,
    ]
    command += ["--likely-bacterial-carriers", carriers]
    return run(command), out


def lines(path: Path) -> list[str]:
    return path.read_text().splitlines()


CASES = {
    "zero_representatives": ([], "", "empty_candidates", "empty_candidates"),
    "dramv_ran_without_a_ko": (
        ["v1"],
        "v1\t1\t1\t300\tM\t\thit\n",
        "completed",
        "no_hits",
    ),
    "dramv_no_hits": (["v1"], "", "no_hits", "no_hits"),
    "no_ko_source": (["v1"], None, None, "unavailable"),
}


@pytest.mark.parametrize("case", sorted(CASES))
def test_kegg_finishes_with_its_state_and_header_only_tables(tmp_path, case):
    votus, dramv_rows, dramv_state, expected = CASES[case]
    annotation = master(tmp_path, votus, dramv_rows, dramv_state)
    result, out = guarded_kegg(tmp_path, annotation, votus)
    assert result.returncode == 0, result.stderr
    manifest = json.loads((out / "kegg_aggregation_manifest.json").read_text())
    assert manifest["state"] == expected
    for name in TABLES:
        assert len(lines(out / name)) == 1, name
    totals = lines(out / "kegg_layer_totals.tsv")
    if expected == "no_hits":  # a search ran: zero carriers per layer and sample, as before
        assert totals[1:] == [f"{layer}\tS1\t0\t0\t0.0\t0.0" for layer in ("pathway", "module", "brite")]
    else:  # nothing was searched (no representative, no KO source): no count at all
        assert totals == [
            "layer\tsample\tcarrier_votu_count\tmulti_target_carrier_count\tunique_carrier_tpm\tunique_carrier_mapped_reads"
        ]


def test_the_helper_alone_takes_an_empty_catalog(tmp_path):
    annotation = master(tmp_path, [], "", "empty_candidates")
    abundance, metadata, mapping = kegg_inputs(tmp_path, [])
    result = run(
        [
            sys.executable,
            SCRIPTS / "evidence/aggregate_kegg_modules.py",
            "--master",
            annotation,
        ]
        + [
            "--abundance",
            abundance,
            "--metadata",
            metadata,
            "--kofam-dir",
            mapping,
            "--outdir",
            tmp_path / "k",
        ]
    )
    assert result.returncode == 0, result.stderr
    assert (
        json.loads((tmp_path / "k/kegg_aggregation_manifest.json").read_text())["state"] == "empty_candidates"
    )
    assert lines(tmp_path / "k/kegg_pathway_tpm.tsv") == ["pathway\tname\tS1"]


def test_a_ko_still_counts_with_state_completed(tmp_path):
    # Positive control: one representative with K00001 (5 TPM in S1) puts 5 TPM into map00001.
    annotation = master(tmp_path, ["v1"], "v1\t1\t1\t300\tM\tK00001\thit\n", "completed")
    result, out = guarded_kegg(tmp_path, annotation, ["v1"])
    assert result.returncode == 0, result.stderr
    assert json.loads((out / "kegg_aggregation_manifest.json").read_text())["state"] == "completed"
    with (out / "kegg_pathway_tpm.tsv").open() as handle:
        assert list(csv.reader(handle, delimiter="\t")) == [
            ["pathway", "name", "S1"],
            ["map00001", "name", "5.0"],
        ]


def test_every_carrier_excluded_is_filtered_all(tmp_path):
    # The study excludes likely-bacterial carriers and the only KO carrier is one: a search ran, so the
    # layer totals list zero carriers; the state says the carriers were excluded, not that none had a KO.
    annotation = tmp_path / "annotation.tsv"
    annotation.write_text("votu\tdramv_state\tdramv_ko_ids\tlikely_bacterial\nv1\tcompleted\tK00001\ttrue\n")
    result, out = guarded_kegg(tmp_path, annotation, ["v1"], "exclude")
    assert result.returncode == 0, result.stderr
    assert json.loads((out / "kegg_aggregation_manifest.json").read_text())["state"] == "filtered_all"
    assert lines(out / "kegg_pathway_tpm.tsv") == ["pathway\tname\tS1"]
    assert lines(out / "kegg_carrier_selection.tsv")[1:] == ["v1\ttrue\texcluded\t1"]
    assert lines(out / "kegg_layer_totals.tsv")[1].startswith("pathway\tS1\t0\t0\t")
