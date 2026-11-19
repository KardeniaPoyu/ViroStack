"""Integration follow-ups found while merging audit batch 4 (goal audit-batch4 I2).

* `export` copies `results/viral_catalog/pair_ani_audit.tsv`, which B4-D3 made a delivered result.
* The methods draft of a run describes that run's own provirus region rule: a run whose viral_quality
  decisions predate B4-D2 (no `proviral_in_rerun` column) is not described with the second CheckV pass
  for every region, as B4-D16 item 7 already does for the abundance method.
"""

import csv
import sys
from pathlib import Path
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
sys.path.insert(0, str(ROOT / "tests"))

from control.export import write_export  # noqa: E402
from control.products import record_products  # noqa: E402
from control.methods import write_methods  # noqa: E402
from test_methods import fake_run  # noqa: E402

AUDIT = "results/viral_catalog/pair_ani_audit.tsv"


def test_export_copies_the_pair_ani_audit_table(tmp_path):
    run = fake_run(tmp_path, enable_all=False)
    table = run / AUDIT
    table.parent.mkdir(parents=True, exist_ok=True)
    table.write_text("qname\ttname\torder_sensitive\na\tb\tfalse\n")
    out = tmp_path / "export"
    record_products(SimpleNamespace(run=run), [run / "results"])  # receipts, as a finished attempt records
    write_export(run, out, ROOT)
    with (out / "supplementary/manifest.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert AUDIT in {row["source"] for row in rows}
    rules = (ROOT / "modules/viral_catalog/rules.smk").read_text()
    assert '"pair_ani_audit.tsv"' in rules


def quality_paragraph(tmp_path, header=None):
    run = fake_run(tmp_path)
    if header is not None:
        decisions = run / "results/viral_quality/S1/decisions.tsv"
        decisions.parent.mkdir(parents=True, exist_ok=True)
        decisions.write_text("\t".join(header) + "\n")
    methods, _, _ = write_methods(run, tmp_path / "out", ROOT)
    return next(line for line in methods.read_text().splitlines() if line.startswith("**viral_quality.**"))


CURRENT = "every region, also the only one of its sequence, was assessed again with CheckV"


def test_methods_describe_the_region_rule_of_the_run(tmp_path):
    # A run made with B4-D2 records proviral_in_rerun; the draft states the second pass for every region.
    assert CURRENT in quality_paragraph(tmp_path / "new", ["candidate_id", "scope", "proviral_in_rerun"])
    # No viral_quality results yet: the draft describes the configured (current) method.
    assert CURRENT in quality_paragraph(tmp_path / "none")
    # A run of an earlier release: decisions without the column. The draft says so instead.
    old = quality_paragraph(tmp_path / "old", ["candidate_id", "scope"])
    assert CURRENT not in old
    assert "release before" in old and "whole sequence" in old
