"""Delivery scope and empty inputs (audit V27).

* `export` copies the MAG function long table, the KEGG matrices, the HUMAnN joined tables and the AMG/KEGG
  carrier tables when the run has them;
* the HTML report reads each producer's own status record (`state` or `status`, module-level or per step);
* DefenseFinder with no protein, gene sharing and the public-catalog comparison with an empty catalog end in a
  stated empty result taken from the real input instead of an error.

Tools (DefenseFinder, vConTACT3, BLAST+) are not run: the empty paths never call them, and a stand-in fails
the test if they do.
"""

import argparse
import csv
import hashlib
import importlib.util
import json
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
sys.path.insert(0, str(ROOT / "workflow/scripts/clusters"))
from control.export import write_export  # noqa: E402
from control.products import record_products  # noqa: E402


def module(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    loaded = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(loaded)
    return loaded


methods_tests = module("test_methods_fixture_v27", "tests/test_methods.py")
report = module("report_v27", "workflow/scripts/control/report.py")
ext = module("ext_ops_v27", "workflow/scripts/extensions/operations.py")
vc = module("vcontact3_products", "workflow/scripts/clusters/vcontact3_products.py")
runner = module("run_vcontact3_v27", "workflow/scripts/clusters/run_vcontact3.py")
PUBLIC = ROOT / "workflow/scripts/comparison/public_catalog.py"


def read(path):
    with Path(path).open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


NEW_TABLES = [
    "results/mag_annotation/mag_function.tsv",
    "results/functional_summary/kegg/kegg_pathway_tpm.tsv",
    "results/functional_summary/kegg/kegg_pathway_mapped_reads.tsv",
    "results/functional_summary/kegg/kegg_module_tpm.tsv",
    "results/functional_summary/kegg/kegg_module_mapped_reads.tsv",
    "results/functional_summary/kegg/kegg_brite_tpm.tsv",
    "results/functional_summary/kegg/kegg_brite_mapped_reads.tsv",
    "results/microbial_profiles/humann/genefamilies_joined.tsv",
    "results/microbial_profiles/humann/pathabundance_joined.tsv",
    "results/microbial_profiles/humann/pathcoverage_joined.tsv",
    "results/amg_evidence/carrier_selection.tsv",
    "results/functional_summary/kegg/kegg_carrier_selection.tsv",
]


def test_export_copies_function_kegg_humann_and_carrier_tables(tmp_path):
    run = methods_tests.fake_run(tmp_path, enable_all=False)
    for relative in NEW_TABLES:
        table = run / relative
        table.parent.mkdir(parents=True, exist_ok=True)
        table.write_text("id\tvalue\nx\t1\n")
    out = tmp_path / "export"
    record_products(SimpleNamespace(run=run), [run / "results"])  # receipts, as a finished attempt records
    write_export(run, out, ROOT)
    manifest = read(out / "supplementary/manifest.tsv")
    assert set(NEW_TABLES) <= {row["source"] for row in manifest}
    for row in manifest:
        assert (out / "supplementary" / row["file"]).read_text() == (run / row["source"]).read_text()


def test_every_new_export_path_is_an_output_a_rule_declares():
    rules = "".join(path.read_text() for path in (ROOT / "modules").glob("*/rules.smk"))
    for relative in NEW_TABLES:
        assert f'"{Path(relative).name}"' in rules, relative


def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value))


def test_report_reads_the_producers_status_records(tmp_path):
    run = tmp_path / "project/runs/r1"
    modules = {"crispr": {}, "amg_evidence": {}, "microbial_profiles": {}, "assembly": {}}
    write_json(run / "provenance/run.json", {"scientific_identity": {"modules": modules}})
    write_json(run / "provenance/latest-attempt.json", {"attempt": "a1", "state": "succeeded"})
    write_json(run / "provenance/attempts/a1/record.json", {"state": "succeeded"})
    # extensions write `status`, lib/states.py writes `state`; crispr has per-sample and shared records.
    write_json(run / "results/crispr/S1/status.json", {"schema_version": 1, "status": "no_spacers_detected"})
    write_json(run / "results/crispr/S2/status.json", {"schema_version": 1, "status": "completed"})
    write_json(run / "results/crispr/shared/status.json", {"schema_version": 1, "status": "completed"})
    write_json(run / "results/amg_evidence/status.json", {"output_schema_version": 1, "state": "no_hits"})
    write_json(run / "results/microbial_profiles/metaphlan/S1.status.json", {"status": "no_species_detected"})
    page = report.render(run, output_dir=tmp_path / "preview").read_text()
    assert "<td>crispr</td><td>completed (2), no_spacers_detected (1)</td>" in page
    assert "<td>amg_evidence</td><td>no_hits</td>" in page
    assert "<td>microbial_profiles</td><td>no_species_detected (1)</td>" in page
    assert "<td>assembly</td><td>unknown (no readable module status file)</td>" in page
    assert "S1.status.json</a></td><td>no_species_detected</td>" in page
    assert "crispr/S1/status.json</a></td><td>no_spacers_detected</td>" in page


def defense_args(tmp_path, target, source, project=None):
    return SimpleNamespace(
        out=str(tmp_path / "defense"),
        target=target,
        input=str(source),
        project=str(project or tmp_path),
        threads=1,
        database=str(tmp_path / "models"),
        antidefense=False,
    )


def test_defensefinder_without_proteins_states_no_candidates(tmp_path, monkeypatch):
    proteins = tmp_path / "proteins.faa"
    proteins.write_text("")
    monkeypatch.setattr(
        ext, "run", lambda *a, **k: pytest.fail("DefenseFinder must not run without proteins")
    )
    ext.defense(defense_args(tmp_path, "viruses", proteins))
    record = json.loads((tmp_path / "defense/tables.json").read_text())
    assert record["status"] == "no_candidates" and record["tables"] == []
    assert record["inputs"] == [
        {
            "input_id": "viruses",
            "proteins": str(proteins),
            "protein_records": 0,
            "state": "no_proteins",
            "protein_sha256": hashlib.sha256(b"").hexdigest(),
        }
    ]


def test_defensefinder_runs_the_genomes_with_proteins_and_lists_the_empty_one(tmp_path, monkeypatch):
    (tmp_path / "a.faa").write_text(">a_1\nMAAA\n")
    (tmp_path / "b.faa").write_text("")
    manifest = tmp_path / "manifest.tsv"
    manifest.write_text("genome_id\tproteins\na\ta.faa\nb\tb.faa\n")
    calls = []

    def fake(argv, **kwargs):
        calls.append(argv)
        native = Path(argv[argv.index("-o") + 1])
        native.mkdir(parents=True, exist_ok=True)
        (native / "virus_defense_finder_systems.tsv").write_text("sys_id\n")

    monkeypatch.setattr(ext, "run", fake)
    ext.defense(defense_args(tmp_path, "mags", manifest))
    record = json.loads((tmp_path / "defense/tables.json").read_text())
    assert record["status"] == "completed" and len(calls) == 1
    assert [(r["input_id"], r["state"], r["protein_records"]) for r in record["inputs"]] == [
        ("a", "completed", 1),
        ("b", "no_proteins", 0),
    ]
    (tmp_path / "b.faa").unlink()
    with pytest.raises(ValueError, match="Missing protein input"):
        ext.defense(defense_args(tmp_path, "mags", manifest))


def test_defensefinder_retry_cannot_publish_previous_native_tables(tmp_path, monkeypatch):
    proteins = tmp_path / "proteins.faa"
    proteins.write_text(">votu_1\nMAAA\n")
    args = defense_args(tmp_path, "viruses", proteins)

    def first_attempt(argv):
        native = Path(argv[argv.index("-o") + 1])
        native.mkdir(parents=True)
        (native / "virus_defense_finder_systems.tsv").write_text("sys_id\nold\n")

    monkeypatch.setattr(ext, "run", first_attempt)
    ext.defense(args)
    receipt = Path(args.out) / "tables.json"
    previous = receipt.read_bytes()
    proteins.write_text(">votu_1\nMTTT\n")
    monkeypatch.setattr(ext, "run", lambda argv: None)
    with pytest.raises(ValueError, match="did not create one native systems table"):
        ext.defense(args)
    assert receipt.read_bytes() == previous


def vcontact_args(tmp_path, catalog):
    refs = tmp_path / "refs.txt"
    refs.write_text("ref1\n")
    return argparse.Namespace(
        catalog=str(catalog),
        database=str(tmp_path / "db"),
        references=str(refs),
        native=str(tmp_path / "native"),
        accepted=str(tmp_path / "accepted"),
        input_receipt=str(tmp_path / "input.json"),
        log=str(tmp_path / "logs/native.log"),
        threads=2,
    )


def test_gene_sharing_on_an_empty_catalog_states_no_candidates(tmp_path, monkeypatch):
    catalog = tmp_path / "catalog.fna"
    catalog.write_text("")
    args = vcontact_args(tmp_path, catalog)

    def fake(argv, **kwargs):
        if argv[1] == "version":
            return argparse.Namespace(stdout="vConTACT3 3.2.4")
        pytest.fail("vConTACT3 must not run on an empty catalog")

    monkeypatch.setattr(runner.subprocess, "run", fake)
    runner.run(args)
    accepted = Path(args.accepted) / "vcontact3_accepted.json"
    record = json.loads(accepted.read_text())
    assert (record["status"], record["catalog_sequences"]) == ("no_candidates", 0)
    assert record["catalog_sha256"] == hashlib.sha256(b"").hexdigest() and Path(args.native).is_dir()
    summary = tmp_path / "summary"
    vc.summarize(catalog, args.native, args.references, accepted, summary)
    assert json.loads((summary / "summary.json").read_text())["status"] == "no_candidates"
    for name in ("query_assignments.tsv", "reference_assignments.tsv", "prediction_evidence.tsv"):
        lines = (summary / name).read_text().splitlines()
        assert len(lines) == 1 and lines[0]
    # The state belongs to the input it was made from: a catalog that gained a sequence is refused.
    catalog.write_text(">v1\nACGT\n")
    with pytest.raises(ValueError, match="Summary input changed"):
        vc.summarize(catalog, args.native, args.references, accepted, summary)


def public(arguments):
    return subprocess.run([sys.executable, str(PUBLIC), *map(str, arguments)], capture_output=True, text=True)


def test_public_comparison_of_an_empty_catalog_states_no_candidates(tmp_path):
    query, reference = tmp_path / "query.fa", tmp_path / "ref.fa"
    query.write_text("")
    reference.write_text(">r1\n" + "A" * 50 + "\n")
    search = tmp_path / "search"
    # No blastn or makeblastdb is needed: with an empty query the search does not call them.
    result = public(
        ["search", "--query", query, "--reference", reference, "--catalog", "public", "--version", "v1"]
        + ["--threads", "1", "--outdir", search, "--executable", tmp_path / "no-blastn"]
    )
    assert result.returncode == 0, result.stderr
    receipt = read(search / "catalog.tsv")
    assert [row["search_status"] for row in receipt] == ["no_candidates"]
    assert json.loads((search / "provenance.json").read_text())["status"] == "no_candidates"
    out = tmp_path / "out"
    result = public(["compare", "--query", query, "--catalogs", search / "catalog.tsv", "--outdir", out])
    assert result.returncode == 0, result.stderr
    assert json.loads((out / "provenance.json").read_text())["status"] == "no_candidates"
    for name in ("public_catalog_pair_audit.tsv", "public_catalog_overlap.tsv", "novelty_by_votu.tsv"):
        assert len((out / name).read_text().splitlines()) == 1
    # A receipt that says no_candidates for a catalog with sequences is refused.
    query.write_text(">q1\n" + "A" * 50 + "\n")
    rows = read(search / "catalog.tsv")
    rows[0]["query_sha256"] = hashlib.sha256(query.read_bytes()).hexdigest()
    with (search / "catalog.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    result = public(
        ["compare", "--query", query, "--catalogs", search / "catalog.tsv", "--outdir", tmp_path / "o2"]
    )
    assert result.returncode != 0 and "search receipt/hash mismatch" in result.stderr
