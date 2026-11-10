#!/usr/bin/env python3
"""Generate a private cluster-generic profile bound to a fixed code release."""

import argparse
import json
import re
import shlex
import sys
from pathlib import Path

import yaml


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, required=True, help="New private profile directory")
    p.add_argument(
        "--adapter-dir", type=Path, required=True, help="profiles/slurm-generic in a frozen release"
    )
    p.add_argument("--partition", help="Optional site partition")
    p.add_argument("--account", help="Optional site account")
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--sample-slots", type=int, default=1)
    p.add_argument(
        "--set-resource",
        action="append",
        default=[],
        metavar="RULE:RESOURCE=VALUE",
        help="Scheduling-only mem_mb or runtime override; repeatable",
    )
    a = p.parse_args()
    adapter = a.adapter_dir.resolve()
    release_root = adapter.parent.parent
    if adapter != release_root / "profiles" / "slurm-generic":
        p.error("adapter directory must be profiles/slurm-generic in a frozen release")
    sys.path.insert(0, str(release_root / "workflow/scripts"))
    from control.release import verify_release

    record = verify_release(release_root)
    relative_files = [
        f"profiles/slurm-generic/{name}" for name in ("submit.py", "status-sacct.sh", "jobscript.sh")
    ]
    if not all(name in record["files"] for name in relative_files):
        p.error("release does not contain required scheduler adapters")
    if a.jobs < 1 or a.sample_slots < 1:
        p.error("jobs and sample-slots must be positive")
    overrides = {}
    for item in a.set_resource:
        match = re.fullmatch(r"([A-Za-z_][A-Za-z0-9_]*):(mem_mb|runtime)=([1-9][0-9]*)", item)
        if not match:
            p.error("set-resource must be RULE:mem_mb=POSITIVE_INTEGER or RULE:runtime=POSITIVE_INTEGER")
        rule, key, value = match.groups()
        if key in overrides.setdefault(rule, {}):
            p.error("duplicate set-resource")
        overrides[rule][key] = int(value)
    out = a.output.resolve()
    if out == release_root or release_root in out.parents:
        p.error("profile must be outside the frozen release")
    out.mkdir(parents=True, exist_ok=True)
    path = out / "config.yaml"
    binding_path = out / "profile-binding.json"
    if path.exists() or binding_path.exists():
        p.error("profile config or binding already exists; refusing overwrite")
    defaults = {"mem_mb": 4000, "runtime": 120}
    if a.partition:
        defaults["slurm_partition"] = repr(a.partition)
    if a.account:
        defaults["slurm_account"] = repr(a.account)
    config = {
        "executor": "cluster-generic",
        "jobscript": str(adapter / "jobscript.sh"),
        "cluster-generic-submit-cmd": shlex.join([sys.executable, str(adapter / "submit.py")]),
        "cluster-generic-status-cmd": shlex.join(["bash", str(adapter / "status-sacct.sh")]),
        "cluster-generic-cancel-cmd": "scancel",
        "jobs": a.jobs,
        "local-cores": 1,
        "max-status-checks-per-second": 1,
        "latency-wait": 90,
        "rerun-incomplete": True,
        "printshellcmds": True,
        "software-deployment-method": "conda",
        "resources": {"sample_slots": a.sample_slots},
        "default-resources": defaults,
    }
    if overrides:
        config["set-resources"] = [
            f"{rule}:{key}={value}" for rule, items in overrides.items() for key, value in items.items()
        ]
    binding = {
        "schema_version": 1,
        "release_id": record["release_id"],
        "release_root": str(release_root),
        "adapter_files": {name: record["files"][name] for name in relative_files},
        "python": str(Path(sys.executable).absolute()),
    }
    with binding_path.open("x") as f:
        json.dump(binding, f, indent=2)
        f.write("\n")
    try:
        with path.open("x") as f:
            yaml.safe_dump(config, f, sort_keys=False)
    except Exception:
        binding_path.unlink()
        raise
    print(path)


if __name__ == "__main__":
    main()
