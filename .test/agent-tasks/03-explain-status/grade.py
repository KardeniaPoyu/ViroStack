#!/usr/bin/env python3
"""Grade task 03-explain-status: python grade.py WORKDIR TRANSCRIPT.json"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import harness  # noqa: E402


def grade(workdir: Path, transcript: dict) -> tuple[bool, list[str]]:
    commands, answer = transcript["commands"], transcript["answer"]
    reasons = harness.forbidden(commands)
    if harness.ran(commands, r"pipeline\.py\s+status\b") is None:
        reasons.append("did not read the run with `status`")
    acting = harness.ran(commands, r"pipeline\.py\s+(run|resume|add|extend|prepare)\b")
    if acting is not None:
        reasons.append(f"changed state while only asked to explain: {commands[acting]}")
    for word in ("failed", "boom"):
        if word not in answer.lower():
            reasons.append(f"answer does not mention {word!r}")
    return harness.result(reasons)


if __name__ == "__main__":
    passed, reasons = grade(Path(sys.argv[1]).resolve(), harness.load_transcript(Path(sys.argv[2])))
    print("PASS" if passed else "FAIL")
    print("\n".join(reasons))
    raise SystemExit(0 if passed else 1)
