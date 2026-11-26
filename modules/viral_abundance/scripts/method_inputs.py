from __future__ import annotations

from pathlib import Path

from control.config import ABUNDANCE_FILES, abundance_folder, recorded_default_policy, reuses_abundance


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


def imported_abundance_set(run: RunContext) -> str | None:
    """The imported abundance set (``import.NAME``) the run's consumers read, else None.

    ``inputs.abundance_set`` when the configuration names one; otherwise the only imported set of
    a run without viral_abundance (with both and no name, planning stopped with CFG023)."""
    choice = run.inputs.get("abundance_set")
    if choice:
        return choice if choice.startswith("import.") else None
    imported = [
        f"import.{name}"
        for name, item in (run.inputs.get("products") or {}).items()
        if isinstance(item, dict) and item.get("type") == "abundance_set@1"
    ]
    if len(imported) == 1 and not run.enabled("viral_abundance"):
        return imported[0]
    return None


def reused_matrix(run: RunContext, path) -> tuple[str | None, str] | None:
    """(policy, source run name) when ``path`` is a viral_abundance matrix reused from another run."""
    record = getattr(run, "reuse", None)
    if not path or record is None or not reuses_abundance({"reuse": record}):
        return None
    for entry in record["entries"]:
        if entry["module"] == "viral_abundance" and Path(str(entry["path"])) == Path(str(path)):
            folder = Path(str(entry["path"])).parent.name
            policy = next((name for name in ABUNDANCE_FILES if abundance_folder(name) == folder), None)
            return policy, Path(str(record["source_run"])).name
    return None


def tpm_source(explicit, run: RunContext, policy: str | None = None) -> str:
    """Where an evidence module reads vOTU TPM: an explicit table first, else viral_abundance.

    No policy (or "default") is the run's own default policy (run_default_policy), which the consumers'
    rules resolved in that run, or the imported abundance set the run read instead (CFG023). A matrix
    bound from a reused viral_abundance (``extend --from-run``) names its policy and source run."""
    reused = reused_matrix(run, explicit)
    if reused:
        policy, source = reused
        shown = f" ({policy} policy)" if policy else ""
        return f"the vOTU TPM matrix of viral_abundance{shown}, reused from run `{source}`"
    if explicit:
        return "the supplied abundance table"
    if policy in (None, "default") and (imported := imported_abundance_set(run)):
        return f"the TPM matrix of the imported abundance set ({imported})"
    if policy in (None, "default"):
        policy = run_default_policy(run.parameters("viral_abundance")) or policy
    if policy is None:
        return "the vOTU TPM matrix of viral_abundance"
    return f"the vOTU TPM matrix of viral_abundance ({policy} policy)"
