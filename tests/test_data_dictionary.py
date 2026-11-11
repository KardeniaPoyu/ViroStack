"""Every column in docs/usage/data-dictionary.md is written by the script its table names."""

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DOC = ROOT / "docs/usage/data-dictionary.md"


def documented_tables():
    """(script, [columns]) for each table preceded by a `<!-- columns: SCRIPT -->` marker."""
    text = DOC.read_text()
    tables = []
    for match in re.finditer(r"<!-- columns: (\S+) -->\n\n((?:\|.*\n)+)", text):
        rows = match.group(2).splitlines()[2:]
        columns = [re.match(r"\| `([^`]+)` \|", row).group(1) for row in rows]
        tables.append((match.group(1), columns))
    return tables


def test_documented_columns_exist_in_their_scripts():
    tables = documented_tables()
    assert len(tables) >= 7
    missing = []
    for script, columns in tables:
        source = (ROOT / script).read_text()
        missing += [
            f"{script}: {column}"
            for column in columns
            if f'"{column}"' not in source and f"'{column}'" not in source and f"{column}=" not in source
        ]
    assert missing == []


def test_dictionary_is_linked_from_the_outputs_guide():
    assert "data-dictionary.md" in (ROOT / "docs/usage/outputs.md").read_text()
