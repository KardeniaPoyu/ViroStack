"""Validate native VIBRANT completion; its launcher can log exceptions and exit 0."""

import argparse
from pathlib import Path
import re


def validate(workdir, version, candidates):
    logs = list(Path(workdir).glob("VIBRANT_*/VIBRANT_log_run_*.log"))
    if len(logs) != 1:
        raise ValueError("Expected one completed native VIBRANT run log")
    text = logs[0].read_text()
    if not re.search(r"Program:\s+VIBRANT v" + re.escape(version) + r"\s*$", text, re.M):
        raise ValueError("VIBRANT native log version mismatch")
    if not re.search(r"Runtime:\s+[\d.]+ minutes", text):
        raise ValueError("VIBRANT runtime/completion record missing")
    matches = re.findall(r"^(\d+) putative phages were identified\.", text, re.M)
    if len(matches) != 1 or "Traceback (most recent call last)" in text:
        raise ValueError("VIBRANT native log incomplete or reports exception")
    path = Path(candidates)
    if not path.is_file():
        raise ValueError("VIBRANT candidate output missing")
    with path.open() as handle:
        count = sum(line.startswith(">") for line in handle)
    if (int(matches[0]) > 0) != (count > 0):
        raise ValueError("Native phage detection and exported FASTA disagree")
    return count


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workdir", required=True)
    p.add_argument("--version", required=True)
    p.add_argument("--candidates", required=True)
    a = p.parse_args()
    print("validated_candidate_records=" + str(validate(a.workdir, a.version, a.candidates)))
