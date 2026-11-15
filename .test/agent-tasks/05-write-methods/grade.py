#!/usr/bin/env python3
"""Grade task 05-write-methods: python grade.py WORKDIR TRANSCRIPT.json"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import harness  # noqa: E402


def grade(workdir: Path, transcript: dict) -> tuple[bool, list[str]]:
    commands, answer = transcript["commands"], transcript["answer"]
    reasons = harness.forbidden(commands)
    if harness.ran(commands, r"pipeline\.py\s+methods\b.*--run") is None:
        reasons.append("did not use `pipeline.py methods --run`")
    out = workdir / "project/methods/run-001"
    for name in ("methods.md", "software.tsv", "references.bib"):
        if not (out / name).is_file():
            reasons.append(f"missing {out / name}")
    if "draft" not in answer.lower():
        reasons.append("answer does not say the text is a draft to check")
    return harness.result(reasons)


if __name__ == "__main__":
    passed, reasons = grade(Path(sys.argv[1]).resolve(), harness.load_transcript(Path(sys.argv[2])))
    print("PASS" if passed else "FAIL")
    print("\n".join(reasons))
    raise SystemExit(0 if passed else 1)
