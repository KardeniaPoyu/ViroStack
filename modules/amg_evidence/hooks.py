"""Configuration hooks owned by the amg_evidence module."""

from pathlib import Path

from control.config import ConfigError
from control.product_bindings import select_bundle_for_member

ABUNDANCE = "abundance_set@1"


def amg_abundance(self):
    """(TPM matrix, policy) amg_evidence reads: amg_evidence.abundance (policy ``explicit``), else
    the TPM of the run's abundance source (CTX.abundance_source): an imported set (policy
    ``explicit``) or the viral_abundance matrix of default_policy. Every AMG deliverable takes
    detection, positive samples and maximum TPM from this matrix and names the policy (decision
    B4-D6, audit V30)."""
    explicit = self.module("amg_evidence")["abundance"]
    if explicit:
        return self.data_path(explicit), "explicit"
    if any(item.origin == "imported" for item in self.products(ABUNDANCE)):
        try:
            _, files = select_bundle_for_member(self, ABUNDANCE, "tpm")
        except ConfigError:
            raise
        except (KeyError, OSError, TypeError, ValueError) as exc:
            raise ConfigError(str(exc), code="CFG022") from exc
        return files["tpm"], "explicit"
    if self.enabled("viral_abundance"):
        return self.viral_abundance("tpm"), self.viral_abundance_default()
    raise ConfigError(
        "amg_evidence needs viral_abundance or an explicit amg_evidence.abundance TPM matrix",
        code="CFG015",
    )


def amg_summary_abundance(self, summary_tpm):
    """The policy of the abundance result_summary's AMG tables share with amg_evidence (B4-D6).

    ``summary_tpm`` is result_summary's TPM matrix (imports.tpm or viral_abundance's default), None
    when the summary has no abundance. A matrix other than amg_evidence's would give the AMG gene
    table and the KO, carrier and host tables detection from two sources (audit V30): CFG020."""
    amg_tpm, policy = self.amg_abundance()
    if summary_tpm is not None and Path(summary_tpm).resolve() != Path(amg_tpm).resolve():
        raise ConfigError(
            f"result_summary's AMG tables would read the TPM matrix {summary_tpm}, but amg_evidence "
            f"reads {amg_tpm} (policy {policy}); detection, positive samples and maximum TPM of the "
            "AMG gene, KO, carrier and host tables must come from one matrix",
            code="CFG020",
        )
    return policy


def evidence_annotations(self, settings):
    """Flag-corrected DRAM-v annotations; explicit imports are corrected the same way."""
    return self.dramv_annotations()


def evidence_abundance(self, settings):
    if settings.get("abundance"):
        return self.data_path(settings["abundance"])
    if self.enabled("viral_abundance"):
        return self.viral_abundance("tpm")
    raise ValueError("Select viral abundance or provide abundance explicitly")


def amg_context_settings(self, settings):
    """Catalog for contig lengths (None when no catalog is configured), flags table, context windows
    and the two likely-bacterial choices (demote, keep or exclude carriers)."""
    try:
        catalog = self.catalog()
    except ConfigError:
        catalog = None
    if settings["contamination_flags"]:
        flags = self.data_path(settings["contamination_flags"])
    elif self.enabled("contamination_flags"):
        flags = self.result("contamination_flags", "votu_flags.tsv")
    else:
        flags = None
    end_window, mobile_window = settings["contig_end_window_bp"], settings["mobile_gene_window"]
    pattern, demote = settings["mobile_gene_pattern"], settings["demote_likely_bacterial"]
    carriers = settings["likely_bacterial_carriers"]
    if type(demote) is not bool:
        raise ValueError("amg_evidence.demote_likely_bacterial must be true or false")
    if carriers not in ("keep", "exclude"):
        raise ValueError("amg_evidence.likely_bacterial_carriers must be keep or exclude")
    if carriers == "exclude" and flags is None:
        raise ValueError(
            "amg_evidence.likely_bacterial_carriers: exclude needs contamination flags: enable "
            "contamination_flags or set amg_evidence.contamination_flags"
        )
    if demote and flags is None:
        raise ValueError(
            "amg_evidence.demote_likely_bacterial needs contamination flags: enable contamination_flags "
            "or set amg_evidence.contamination_flags"
        )
    if type(end_window) is not int or end_window < 0:
        raise ValueError("amg_evidence.contig_end_window_bp must be a non-negative integer")
    if type(mobile_window) is not int or mobile_window < 1:
        raise ValueError("amg_evidence.mobile_gene_window must be a positive integer")
    if not isinstance(pattern, str) or not pattern:
        raise ValueError("amg_evidence.mobile_gene_pattern must be a nonempty expression")
    return catalog, flags, (end_window, mobile_window, pattern, str(demote).lower(), carriers)
