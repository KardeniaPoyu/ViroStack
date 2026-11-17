"""Audit of evidence/catalog scripts for values that silently change meaning."""

import importlib.util
from pathlib import Path
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parents[1]


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


PARAMS = SimpleNamespace(
    community_min_length=10,
    genome_min_length=10,
    community_max_contamination=5.0,
    genome_max_contamination=5.0,
    allow_complete_below_length=False,
    min_viral_genes=1,
    genome_min_quality="medium-quality",
)


def test_checkv_na_contamination_is_not_reported_as_zero():
    policy = load("audit_checkv_policy", "workflow/scripts/catalogs/checkv_policy.py")
    row = {"checkv_quality": "Not-determined", "contamination": "NA", "viral_genes": "0", "host_genes": "0"}
    reported = policy.classify("A" * 50, row, "VIBRANT,VirSorter2", PARAMS)[3]
    assert reported == "NA"


def test_checkv_numeric_contamination_is_kept():
    policy = load("audit_checkv_policy", "workflow/scripts/catalogs/checkv_policy.py")
    row = {"checkv_quality": "High-quality", "contamination": "2.5", "viral_genes": "9", "host_genes": "0"}
    assert policy.classify("A" * 50, row, "VIBRANT", PARAMS)[3] == 2.5
