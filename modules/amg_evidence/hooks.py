"""Configuration hooks owned by the amg_evidence module."""

from pathlib import Path

from control.config import ConfigError


def amg_abundance(self):
    """(TPM matrix, policy) amg_evidence reads: amg_evidence.abundance (policy ``explicit``), else
    the viral_abundance matrix of default_policy. Every AMG deliverable takes detection, positive
    samples and maximum TPM from this matrix and names the policy (decision B4-D6, audit V30)."""
    explicit = self.module("amg_evidence")["abundance"]
    if explicit:
        return self.data_path(explicit), "explicit"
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
