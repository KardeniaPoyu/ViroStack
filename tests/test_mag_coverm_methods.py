"""Audit V12: the methods draft describes CoverM genome relative abundance as CoverM computes it.

The MAG paragraph said "Relative abundance is a share of reads". CoverM genome's relative abundance
(Aroney et al. 2025, Bioinformatics 41:btaf147, eq. 1; the citation key ``coverm``) is a MAG's mean
coverage over the sum of the mean coverages of the reference set, times the percentage of reads that
mapped to the set; CoverM's ``unmapped`` row holds the rest. The paragraph now says that, names the
MAG reference set, CoverM's default thresholds (no read identity/aligned-fraction filter; minimum
covered fraction 10%) and the unit of every reported metric.
"""

import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.config import MODULES, load_module_defaults  # noqa: E402
from control.methods import paragraph  # noqa: E402

DEFAULTS = load_module_defaults(ROOT)


def rendered(methods=None, enabled=()):
    p = json.loads(json.dumps(DEFAULTS["mag_abundance"]))
    if methods is not None:
        p["methods"] = methods
    config = {
        "modules": {name: {"enabled": name in enabled, "parameters": DEFAULTS[name]} for name in MODULES},
        "inputs": {},
    }
    return paragraph("mag_abundance", p, {"coverm": {"0.8.0"}}, config)


def test_relative_abundance_is_coverage_share_scaled_by_mapped_reads_not_a_share_of_reads():
    text = rendered(enabled=("mag_catalog",))
    assert "share of reads" not in text
    assert (
        "its mean coverage divided by the sum of the mean coverages of all MAGs in the reference set, "
        "multiplied by the percentage of the sample's reads that CoverM counted as mapped to that set"
    ) in text
    assert "`unmapped` row is the remaining percentage of reads" in text and "sum to 100% per sample" in text
    assert "citation key coverm" in text and "CoverM 0.8.0 genome" in text


def test_reference_set_thresholds_and_units_are_stated():
    text = rendered(enabled=("mag_catalog",))
    assert (
        "reference set of the representative MAGs of mag_catalog (one genome per dRep secondary cluster)"
        in text
    )
    assert "no minimum read identity or aligned fraction" in text
    assert "less than 10% of its length covered by reads was given zero coverage" in text
    assert "relative abundance in percent" in text
    assert "average number of aligned reads over each position of the genome" in text
    assert "fraction of the genome covered by at least one read (0 to 1)" in text
    assert "the MAGs supplied as inputs.mags" in rendered()


def test_without_relative_abundance_the_definition_is_left_out():
    text = rendered(methods=["mean"])
    assert "reporting mean." in text and "Units: mean coverage" in text
    assert "unmapped" not in text and "share of reads" not in text and "not a cell count" in text
