"""Regression for the Snakemake abundance summary command interface."""

import csv
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
RULE = ROOT / "workflow/rules/abundance.smk"
SUMMARIZE = ROOT / "workflow/scripts/abundance/summarize.py"


class AbundanceRuleContractTest(unittest.TestCase):
    def test_rule_invokes_summary_with_supported_strict_breadth_option(self):
        rule = RULE.read_text()
        match = re.search(r"(--strict-breadth(?:-value)?) \{params\.strict\}", rule)
        self.assertIsNotNone(match, "summary rule must pass the configured strict breadth")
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
                    "--primary-breadth",
                    "0.75",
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
            self.assertTrue((output / "strict_votu_tpm.tsv").is_file())


if __name__ == "__main__":
    unittest.main()
