from __future__ import annotations

from control.config import recorded_default_policy


def run_default_policy(parameters: dict | None) -> str | None:
    """The default abundance policy of a run's recorded viral_abundance settings (B4-D5: breadth_filtered
    when a configuration of the breadth_filtered protocol names none); None when they do not say."""
    if parameters is None:
        return None
    effective = {"modules": {"viral_abundance": {"enabled": True, "parameters": parameters}}}
    try:
        return recorded_default_policy(effective)
    except ValueError:
        return None


def tpm_source(explicit, run: RunContext, policy: str | None = None) -> str:
    """Where an evidence module reads vOTU TPM: an explicit table first, else viral_abundance.

    No policy (or "default") is the run's own default policy (run_default_policy), which the consumers'
    rules resolved in that run, or the imported abundance set the run read instead (CFG023)."""
    if explicit:
        return "the supplied abundance table"
    if policy in (None, "default") and (imported := run.imported_abundance_set()):
        return f"the TPM matrix of the imported abundance set ({imported})"
    if policy in (None, "default"):
        policy = run_default_policy(run.parameters("viral_abundance")) or policy
    if policy is None:
        return "the vOTU TPM matrix of viral_abundance"
    return f"the vOTU TPM matrix of viral_abundance ({policy} policy)"
