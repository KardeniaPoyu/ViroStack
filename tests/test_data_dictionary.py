"""Keep the generated product contracts and existing result-table appendix current."""

import json
import re
import runpy
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DOC = ROOT / "docs/usage/data-dictionary.md"
GENERATOR = runpy.run_path(str(ROOT / "scripts/generate_data_dictionary.py"))


def test_product_contract_section_is_current():
    text = DOC.read_text()
    assert GENERATOR["update"](ROOT, text) == text


def test_product_contract_generation_preserves_metadata_and_appendix(tmp_path):
    schemas = tmp_path / "schemas"
    schemas.mkdir()
    (schemas / "measurements.json").write_text(
        json.dumps(
            {
                "schema_version": 1,
                "kind": "measurements@1",
                "description": "Measurements grouped by record.",
                "format": "bundle",
                "fields": [{"name": "origin", "type": "string", "enum": ["this_run", "imported"]}],
                "members": {
                    "table": {
                        "format": "matrix",
                        "row_id": "record_id",
                        "type": "number",
                        "unit": "fraction",
                        "nullable": True,
                        "foreign_keys": [
                            {
                                "columns": ["record_id"],
                                "kind": "records@1",
                                "member": "representatives",
                                "references": ["id"],
                            }
                        ],
                    }
                },
            }
        )
    )
    module = tmp_path / "modules/example"
    module.mkdir(parents=True)
    (module / "module.yaml").write_text(
        """name: example
provides:
  measures:
    type: measurements@1
    files:
      table: measures.tsv
  composition:
    type: features@1
    table: composition.tsv
    status: status.json
    fields:
      fraction:
        type: number
        unit: fraction
        compatibility_name: legacy_fraction
        description: Share of eligible records.
"""
    )
    begin, end = GENERATOR["BEGIN"], GENERATOR["END"]
    appendix = "\n\n## Compatibility appendix\n\nOriginal columns.\n"
    generated = GENERATOR["update"](tmp_path, f"# Dictionary\n\n{begin}\nstale\n{end}{appendix}")
    assert generated.endswith(end + appendix)
    assert GENERATOR["update"](tmp_path, generated) == generated
    assert "### `measurements@1`" in generated
    assert "`record_id` references `id` in `records@1` member `representatives`." in generated
    assert "one of `this_run`, `imported`" in generated
    assert "Matrix cells contain `number` values in fraction or missing values." in generated
    assert "### `example.measures`" in generated
    assert "`table` is `measures.tsv`." in generated
    assert (
        "| `fraction` | `number` | fraction | `legacy_fraction` | Share of eligible records. |" in generated
    )


def documented_tables():
    """(script, [columns]) for each annotated table in the compatibility appendix."""
    text = DOC.read_text().split(GENERATOR["END"], 1)[1]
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
        source = "\n".join((ROOT / path).read_text() for path in script.split(","))
        missing += [
            f"{script}: {column}"
            for column in columns
            if f'"{column}"' not in source
            and f"'{column}'" not in source
            and f"{column}=" not in source
            and re.search(rf"compatibility_name: {re.escape(column)}(?:[}},\s]|$)", source) is None
        ]
    assert missing == []


def test_dictionary_is_linked_from_the_outputs_guide():
    assert "data-dictionary.md" in (ROOT / "docs/usage/outputs.md").read_text()
