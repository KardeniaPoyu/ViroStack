"""`export` carries the tables batch 3 added (goal audit-batch3 I1).

V15 added `virus_mag_edges.tsv` (count virus-MAG links here, not in the per-sample table), V10
`kegg_layer_totals.tsv` (each carrier vOTU once per layer and sample) and V11 `mag_function_status.tsv`
and `mag_function_summary.tsv` (the annotated MAG set). `export` copies each one when the run has it,
like its neighbours, and every path it lists is an output the workflow declares.
"""

import csv
import importlib.util
import json
import re
import sys
from pathlib import Path
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.export import SUPPLEMENTARY, write_export  # noqa: E402
from control.products import record_products  # noqa: E402

spec = importlib.util.spec_from_file_location("test_methods_fixture_i1", ROOT / "tests/test_methods.py")
methods_tests = importlib.util.module_from_spec(spec)
spec.loader.exec_module(methods_tests)

NEW_TABLES = [
    "results/mag_virus_integration/virus_mag_edges.tsv",
    "results/functional_summary/kegg/kegg_layer_totals.tsv",
    "results/mag_annotation/mag_function_status.tsv",
    "results/mag_annotation/mag_function_summary.tsv",
]


def read(path):
    with Path(path).open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def declared_outputs():
    """Run-relative result paths the workflow declares: literal CTX.result(...) calls in the rule files,
    and the outputs of the recorded plans (paths built by resolvers such as CTX.viral_abundance)."""
    rules = [*(ROOT / "modules").glob("*/rules.smk"), *(ROOT / "workflow/rules").glob("*.smk")]
    text = "".join(path.read_text() for path in rules)
    declared = set()
    for call in re.finditer(r'CTX\.result\(\s*((?:"[^"]*"\s*,?\s*)+)\)', text):
        declared.add("results/" + "/".join(re.findall(r'"([^"]*)"', call.group(1))))
    for baseline in (ROOT / "tests/fingerprints").glob("*.json"):
        for job in json.loads(baseline.read_text()).get("jobs", []):
            if job["rule"] != "all":
                declared |= {
                    path.removeprefix("<PROJECT>/runs/a/")
                    for path in job.get("output", [])
                    if path.startswith("<PROJECT>/runs/a/")
                }
    return declared


def test_export_lists_and_copies_the_batch3_tables(tmp_path):
    assert set(NEW_TABLES) <= set(SUPPLEMENTARY)
    run = methods_tests.fake_run(tmp_path, enable_all=False)
    for relative in NEW_TABLES:
        table = run / relative
        table.parent.mkdir(parents=True, exist_ok=True)
        table.write_text(f"id\tvalue\n{table.stem}\t1\n")
    out = tmp_path / "export"
    record_products(SimpleNamespace(run=run), [run / "results"])  # receipts, as a finished attempt records
    write_export(run, out, ROOT)
    manifest = {row["source"]: row for row in read(out / "supplementary/manifest.tsv")}
    assert set(NEW_TABLES) <= set(manifest)
    for relative in NEW_TABLES:
        copied = out / "supplementary" / manifest[relative]["file"]
        assert copied.read_text() == (run / relative).read_text()


def test_a_table_the_run_does_not_have_is_left_out(tmp_path):
    run = methods_tests.fake_run(tmp_path, enable_all=False)
    (run / NEW_TABLES[0]).parent.mkdir(parents=True, exist_ok=True)
    (run / NEW_TABLES[0]).write_text("virus_id\tmag_id\n")
    out = tmp_path / "export"
    record_products(SimpleNamespace(run=run), [run / "results"])  # receipts, as a finished attempt records
    write_export(run, out, ROOT)
    sources = {row["source"] for row in read(out / "supplementary/manifest.tsv")}
    assert NEW_TABLES[0] in sources and not set(NEW_TABLES[1:]) & sources


def test_every_listed_path_is_an_output_the_workflow_declares():
    declared = declared_outputs()
    assert [relative for relative in SUPPLEMENTARY if relative not in declared] == []
