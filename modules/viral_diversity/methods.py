"""Describe the abundance source recorded for the diversity tables."""

from control.methods import listing, tpm_source
from lib.contracts import read_json


def _matrix_description(settings, run, source_run):
    legacy, policy = settings["abundance"], settings["policy"]
    if legacy:
        return tpm_source(legacy, run, policy)
    owner, separator, key = policy.partition(".")
    if separator:
        if owner == "viral_abundance":
            return tpm_source(None, run, key)
        return f"the TPM matrix of the selected abundance set ({policy})"
    imports = run.inputs.get("products") or {}
    if any(item["type"] == "abundance_set@1" for item in imports.values()):
        return "the TPM matrix of an imported abundance set"
    if source_run is not None:
        status = source_run / "results/viral_diversity/status.json"
        if status.is_file() and read_json(status).get("policy") == "explicit":
            return "the TPM matrix of the selected abundance set"
    return tpm_source(None, run, policy)


def paragraph(p, n, run, source_run=None):
    source = _matrix_description(p, run, source_run)
    thresholds = listing([f"{value:g}" for value in p["core_prevalence_thresholds"]])
    return (
        f"Diversity was computed from {source}, converted to relative abundance per sample: observed vOTUs, "
        "Shannon index (natural logarithm), Gini-Simpson index and Bray-Curtis dissimilarity, with classical "
        f"principal coordinates analysis ({p['pcoa_axes']} axes reported, negative eigenvalues not corrected). "
        "From presence and absence, a vOTU accumulation curve (mean and standard deviation over "
        f"{p['accumulation_permutations']} random sample orders, seed {p['accumulation_seed']}), Chao2 and "
        "first- and second-order jackknife richness, the Baselga partition of Sorensen dissimilarity into "
        f"turnover and nestedness, prevalence and core vOTUs at prevalence thresholds {thresholds} were "
        "computed. Samples with zero total abundance were left out; no sample grouping was used."
    )
