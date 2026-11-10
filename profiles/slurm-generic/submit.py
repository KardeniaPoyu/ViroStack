#!/usr/bin/env python3
"""Translate Snakemake job properties into one sbatch submission."""

from pathlib import Path
import hashlib
import json
import os
import re
import subprocess
import sys
import uuid

from snakemake.utils import read_job_properties


def command(properties, script, workdir):
    resources = properties.get("resources", {})

    def positive(value, label):
        if isinstance(value, bool) or not str(value).isdigit() or int(value) < 1:
            raise ValueError(f"{label} must be a positive integer")
        return str(value)

    threads = positive(properties.get("threads", 1), "threads")
    memory = positive(resources.get("mem_mb", 4000), "mem_mb")
    runtime = positive(resources.get("runtime", 120), "runtime")
    name = re.sub(r"[^A-Za-z0-9_-]", "_", properties.get("rule", "job"))[:60] or "job"
    logdir = Path(workdir) / "logs" / "scheduler"
    cmd = [
        "sbatch",
        "--parsable",
        "--nodes",
        "1",
        "--ntasks",
        "1",
        "--cpus-per-task",
        threads,
        "--mem",
        memory,
        "--time",
        runtime,
        "--job-name",
        name,
        "--output",
        str(logdir / "%j.log"),
        "--chdir",
        str(workdir),
    ]
    for key, flag in (("slurm_account", "--account"), ("slurm_partition", "--partition")):
        value = resources.get(key)
        if value is not None and str(value).strip():
            if not re.fullmatch(r"[A-Za-z0-9_.-]+", str(value)):
                raise ValueError(f"Invalid {key}")
            cmd.extend([flag, str(value)])
    return cmd + [str(script)]


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def save_receipt(path, data):
    temp = path.with_name("receipt.tmp")
    with temp.open("w") as handle:
        json.dump(data, handle, indent=2, sort_keys=True)
        handle.write("\n")
        handle.flush()
        os.fsync(handle.fileno())
    os.replace(temp, path)


def main():
    if len(sys.argv) != 2:
        raise ValueError("Expected one Snakemake jobscript")
    script = Path(sys.argv[1]).resolve()
    workdir = Path.cwd().resolve()
    submission = workdir / "provenance" / "submissions" / uuid.uuid4().hex
    submission.mkdir(parents=True, exist_ok=False)
    receipt_path = submission / "receipt.json"
    receipt = {"schema_version": 1, "state": "preparing", "source_jobscript": str(script)}
    save_receipt(receipt_path, receipt)
    invoked = False
    try:
        run_record = workdir / "provenance/run.json"
        owner = json.loads((workdir / ".writer/owner.json").read_text())
        run_bytes = run_record.read_bytes()
        run_info = json.loads(run_bytes)
        attempt = owner["attempt"]
        if not re.fullmatch(r"[a-f0-9]{32}", attempt):
            raise ValueError("Invalid current attempt identity")
        config = workdir / "provenance/attempts" / attempt / "effective-config.json"
        config_bytes = config.read_bytes()
        if not run_info.get("identity"):
            raise ValueError("Missing run identity")
        receipt.update(
            run_identity=run_info["identity"],
            attempt=attempt,
            run_record={"path": str(run_record), "sha256": sha256(run_bytes)},
            effective_config={"path": str(config), "sha256": sha256(config_bytes)},
        )
        data = script.read_bytes()
        archived = submission / "jobscript.sh"
        with archived.open("xb") as target:
            target.write(data)
            target.flush()
            os.fsync(target.fileno())
        os.chmod(archived, 0o444)
        fingerprint = sha256(data)
        if sha256(archived.read_bytes()) != fingerprint or sha256(script.read_bytes()) != fingerprint:
            raise ValueError("Jobscript changed while creating the submission snapshot")
        properties = read_job_properties(str(archived))
        argv = command(properties, archived, workdir)
        receipt.update(
            jobscript={"path": str(archived), "sha256": fingerprint},
            job_properties=properties,
            sbatch_argv=argv,
            state="prepared",
        )
        save_receipt(receipt_path, receipt)
        (workdir / "logs" / "scheduler").mkdir(parents=True, exist_ok=True)
        receipt["state"] = "submitting"
        save_receipt(receipt_path, receipt)
        invoked = True
        result = subprocess.run(argv, text=True, capture_output=True, check=False)
        receipt.update(
            sbatch_returncode=result.returncode, sbatch_stdout=result.stdout, sbatch_stderr=result.stderr
        )
        match = re.fullmatch(r"([0-9]+)(?:;[A-Za-z0-9_.-]+)?", result.stdout.strip())
        if result.returncode != 0 or not match:
            raise ValueError("Uncertain sbatch submission; inspect the receipt and scheduler before retrying")
        receipt.update(state="submitted", job_id=match.group(1))
        save_receipt(receipt_path, receipt)
        print(match.group(1))
    except Exception as exc:
        receipt.update(state="unknown" if invoked else "error", error=str(exc))
        save_receipt(receipt_path, receipt)
        raise


if __name__ == "__main__":
    main()
