"""Bind the cluster-generic adapter to the exact immutable execution release."""

from __future__ import annotations

import json
import os
import shlex
from pathlib import Path
import yaml

from control.identity import IdentityError, file_hash
from control.release import verify_release

ADAPTERS = {
    "profiles/slurm-generic/submit.py",
    "profiles/slurm-generic/status-sacct.sh",
    "profiles/slurm-generic/jobscript.sh",
}


def verify_profile(profile, release, *, require_generic=False, effective=None, effective_jobscript=None):
    profile = Path(profile).resolve()
    config_path = profile / "config.yaml" if profile.is_dir() else profile
    try:
        config = yaml.safe_load(config_path.read_text())
    except (OSError, yaml.YAMLError) as exc:
        raise IdentityError(f"Cannot read execution profile: {config_path}", code="PRF001") from exc
    if not isinstance(config, dict):
        raise IdentityError("Execution profile must be a mapping", code="PRF001")
    if config.get("no-hooks"):
        raise IdentityError("Execution profile cannot disable workflow hooks", code="PRF002")
    alternatives = list(config_path.parent.glob("profile*.yaml")) + list(
        config_path.parent.glob("config.v*.yaml")
    )
    for alternative in alternatives:
        if alternative == config_path:
            continue
        try:
            other = yaml.safe_load(alternative.read_text())
        except (OSError, yaml.YAMLError) as exc:
            raise IdentityError(
                "Cannot inspect alternative profile: " + str(alternative), code="PRF001"
            ) from exc
        if isinstance(other, dict) and (other.get("no-hooks") or other.get("executor") == "cluster-generic"):
            raise IdentityError(
                "Alternative profile cannot disable hooks or configure cluster-generic execution",
                code="PRF002",
            )
    if config.get("executor") != "cluster-generic":
        if require_generic:
            raise IdentityError(
                "Cluster-generic executor requires a bound cluster-generic profile", code="PRF003"
            )
        return False
    directory = config_path.parent
    if alternatives or config_path.name != "config.yaml":
        raise IdentityError("Bound cluster-generic profile must use only config.yaml", code="PRF003")
    try:
        binding = json.loads((directory / "profile-binding.json").read_text())
    except (OSError, ValueError) as exc:
        raise IdentityError(
            "Cluster-generic profile is missing a valid release binding", code="PRF003"
        ) from exc
    release = Path(release).resolve()
    record = verify_release(release)
    if (
        binding.get("schema_version") != 1
        or binding.get("release_root") != str(release)
        or binding.get("release_id") != record["release_id"]
    ):
        raise IdentityError(
            "Cluster-generic profile is bound to a different release; generate a profile for this release",
            code="PRF003",
        )
    assets = binding.get("adapter_files", {})
    if not isinstance(assets, dict) or set(assets) != ADAPTERS:
        raise IdentityError("Invalid cluster-generic adapter binding", code="PRF003")
    for relative, expected in assets.items():
        if record["files"].get(relative) != expected or file_hash(release / relative) != expected:
            raise IdentityError(f"Cluster-generic adapter differs from release: {relative}", code="PRF003")
    python = binding.get("python")
    if not isinstance(python, str) or not Path(python).is_absolute():
        raise IdentityError("Cluster-generic profile needs an absolute controller Python", code="PRF003")
    submit = shlex.join([python, str(release / "profiles/slurm-generic/submit.py")])
    status = shlex.join(["bash", str(release / "profiles/slurm-generic/status-sacct.sh")])
    jobscript = str(release / "profiles/slurm-generic/jobscript.sh")
    if config.get("no-hooks") or config.get("cluster-generic-sidecar-cmd"):
        raise IdentityError(
            "Cluster-generic profile cannot disable hooks or run an unbound sidecar", code="PRF002"
        )
    if (
        config.get("cluster-generic-submit-cmd") != submit
        or config.get("cluster-generic-status-cmd") != status
        or config.get("cluster-generic-cancel-cmd") != "scancel"
        or config.get("jobscript") != jobscript
    ):
        raise IdentityError("Cluster-generic commands differ from the bound adapter", code="PRF003")
    if effective is not None:
        if (
            getattr(effective, "submit_cmd", None) != submit
            or getattr(effective, "status_cmd", None) != status
            or getattr(effective, "cancel_cmd", None) != "scancel"
            or getattr(effective, "sidecar_cmd", None)
        ):
            raise IdentityError(
                "Effective cluster-generic commands differ from the bound profile", code="PRF003"
            )
        if effective_jobscript is None or str(effective_jobscript) != jobscript:
            raise IdentityError(
                "Effective cluster-generic jobscript differs from the bound profile", code="PRF003"
            )
    return True


def cli_profiles(argv):
    profiles = []
    for index, arg in enumerate(argv):
        if arg == "--profile":
            if index + 1 >= len(argv):
                raise IdentityError("--profile requires a path", code="PRF004")
            profiles.append(argv[index + 1])
        elif arg.startswith("--profile="):
            profiles.append(arg.split("=", 1)[1])
    if not profiles and os.environ.get("SNAKEMAKE_PROFILE"):
        profiles = [os.environ["SNAKEMAKE_PROFILE"]]
    return [value for value in profiles if value != "none"]


def verify_native_profile(argv, release, *, effective=None, effective_jobscript=None, require_generic=False):
    profiles = cli_profiles(argv)
    # Multiple or workflow profiles can override adapter settings; reject rather
    # than guessing which merged source is authoritative.
    if require_generic and (
        len(profiles) != 1
        or any(a == "--workflow-profile" or a.startswith("--workflow-profile=") for a in argv)
    ):
        raise IdentityError(
            "Cluster-generic execution requires one explicit bound --profile and no workflow profile",
            code="PRF004",
        )
    if not profiles:
        if require_generic:
            raise IdentityError("Cluster-generic execution requires a bound --profile", code="PRF004")
        return False
    if len(profiles) != 1:
        raise IdentityError(
            "Execution requires one explicit profile to verify adapter and hook settings", code="PRF004"
        )
    verified = verify_profile(
        profiles[0],
        release,
        require_generic=require_generic,
        effective=effective,
        effective_jobscript=effective_jobscript,
    )
    if verified and any(a == "--workflow-profile" or a.startswith("--workflow-profile=") for a in argv):
        raise IdentityError("Bound cluster-generic execution cannot merge a workflow profile", code="PRF004")
    return verified


def guard_workflow_profile(argv, release):
    """Reject workflow-profile hook bypasses before Snakemake can skip onstart."""
    chosen = None
    for index, arg in enumerate(argv):
        if arg == "--workflow-profile":
            if index + 1 >= len(argv):
                raise IdentityError("--workflow-profile requires a path", code="PRF004")
            chosen = argv[index + 1]
        elif arg.startswith("--workflow-profile="):
            chosen = arg.split("=", 1)[1]
    if chosen == "none":
        return
    name = chosen or "default"
    raw = Path(name)
    candidates = [raw, Path("profiles") / raw, Path(release) / "workflow/profiles" / raw]
    found = False
    for candidate in candidates:
        if candidate.is_file():
            files = [candidate]
        elif candidate.is_dir():
            files = list(candidate.glob("profile*.yaml")) + list(candidate.glob("config*.yaml"))
        else:
            continue
        for file in files:
            found = True
            try:
                data = yaml.safe_load(file.read_text())
            except (OSError, yaml.YAMLError) as exc:
                raise IdentityError("Cannot inspect workflow profile: " + str(file), code="PRF001") from exc
            if isinstance(data, dict) and (data.get("no-hooks") or data.get("executor") == "cluster-generic"):
                raise IdentityError(
                    "Workflow profile cannot disable hooks or configure cluster-generic execution",
                    code="PRF002",
                )
    if chosen and not found:
        raise IdentityError("Workflow profile must be an inspectable explicit path", code="PRF001")
