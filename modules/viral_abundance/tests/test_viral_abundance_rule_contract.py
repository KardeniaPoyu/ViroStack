"""Regression for the Snakemake abundance summary command interface."""

import csv
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[3]
RULE = ROOT / "modules/viral_abundance/rules.smk"
SUMMARIZE = ROOT / "workflow/scripts/abundance/summarize.py"


class AbundanceRuleContractTest(unittest.TestCase):
    def test_coverm_rule_invokes_summary_with_supported_breadth_option(self):
        rule = RULE.read_text()
        match = re.search(r"--policy \{wildcards\.policy\} (--breadth) \{params\.breadth\}", rule)
        self.assertIsNotNone(match, "CoverM summary rule must pass its policy and configured breadth")
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            (root / "samples.tsv").write_text("sample_id\nfixture\nzero\n")
            (root / "catalog.fna").write_text(">v1\nACGT\n>v2\nTGCA\n")
            profiles = root / "profiles"
            profiles.mkdir()
            for sample, counts in (("fixture", (2, 4)), ("zero", (2, 0))):
                for policy in ("primary", "strict"):
                    with (profiles / f"{sample}.{policy}.coverm.tsv").open("w", newline="") as handle:
                        writer = csv.writer(handle, delimiter="\t")
                        writer.writerow(
                            ["Contig", "x Read Count", "x TPM", "x RPKM", "x Mean", "x Covered Fraction"]
                        )
                        for identifier, count in zip(("v1", "v2"), counts):
                            writer.writerow([identifier, count, count * 10, count * 5, count, int(count > 0)])
            output = root / "output"
            result = subprocess.run(
                [
                    sys.executable,
                    str(SUMMARIZE),
                    "--samples",
                    str(root / "samples.tsv"),
                    "--catalog",
                    str(root / "catalog.fna"),
                    "--profiles",
                    str(profiles),
                    "--output",
                    str(output),
                    "--log",
                    str(root / "summary.log"),
                    "--policy",
                    "strict",
                    match.group(1),
                    "0.9",
                ],
                text=True,
                capture_output=True,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            with (output / "votu_tpm.tsv").open(newline="") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(rows[1]["zero"], "0.000000")
            self.assertEqual(rows[0]["fixture"], "20.000000")
            self.assertFalse((output / "votu_read_filtered_counts.tsv").exists())


if __name__ == "__main__":
    unittest.main()
