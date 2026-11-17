"""Claim-bound reporting check (``pipeline.py claims --text FILE``).

Each claim in ``config/claims/*.yaml`` (or a module directory's ``claims.yaml``) says what a product may and may not be taken to mean, and lists
``flags``: wording stronger than the claim allows. ``check_text`` reads a draft (methods, results,
abstract), reports every line that matches a flag together with the claim it overreaches, and every
cited claim id (``[claim:abundance.dna_reads]``) that does not exist. It is a wording aid, not proof:
it finds phrases, not meaning, and a clean report does not make a statement true.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

import yaml

from control.modules import claim_files

CITATION = re.compile(r"\[claim:([\w.]+)\]")


@dataclass
class Claim:
    id: str
    may: str
    may_not: str
    flags: list[str]


@dataclass
class Finding:
    line: int
    claim: str
    text: str
    reason: str


def load_claims(repo: Path) -> dict[str, Claim]:
    """Claims of ``config/claims/`` and of modules added as directories; an id defined twice raises."""
    claims = {}
    for path in claim_files(repo):
        for item in yaml.safe_load(path.read_text())["claims"]:
            if item["id"] in claims:
                raise ValueError(f"{path}: claim {item['id']} is defined twice; claim ids are unique")
            claims[item["id"]] = Claim(item["id"], item["may"], item["may_not"], item.get("flags", []))
    return claims


def check_text(text: str, claims: dict[str, Claim]) -> list[Finding]:
    findings = []
    for number, line in enumerate(text.splitlines(), start=1):
        for claim in claims.values():
            for pattern in claim.flags:
                match = re.search(pattern, line, flags=re.IGNORECASE)
                if match:
                    findings.append(
                        Finding(
                            number,
                            claim.id,
                            match.group(0),
                            f"stronger than claim {claim.id}: {claim.may_not}",
                        )
                    )
        for cited in CITATION.findall(line):
            if cited not in claims:
                findings.append(
                    Finding(number, cited, f"[claim:{cited}]", "cites a claim id that does not exist")
                )
    return findings


def render(findings: list[Finding], source: str) -> list[str]:
    lines = [f'CLAIM [{item.claim}] {source}:{item.line}: "{item.text}" {item.reason}' for item in findings]
    return lines or [
        f"{source}: no wording stronger than the claims in config/claims/ was found (phrases only)"
    ]
