#!/usr/bin/env python3
"""Regenerate the product contract section of the data dictionary."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parents[1]
DICTIONARY = Path("docs/usage/data-dictionary.md")
BEGIN = "<!-- BEGIN GENERATED PRODUCT CONTRACTS -->"
END = "<!-- END GENERATED PRODUCT CONTRACTS -->"


def code(value: str) -> str:
    return f"`{value}`"


def terms(values: list[str]) -> str:
    return ", ".join(map(code, values))


def row(*cells: str) -> str:
    return "| " + " | ".join(cell.replace("|", r"\|").replace("\n", " ") for cell in cells) + " |"


def field_constraints(field: dict) -> str:
    details = []
    if "enum" in field:
        details.append("one of " + terms([str(value) for value in field["enum"]]))
    if "pattern" in field:
        details.append("matches " + code(field["pattern"]))
    if "minimum" in field:
        details.append(f"minimum {field['minimum']}")
    if "maximum" in field:
        details.append(f"maximum {field['maximum']}")
    if "delimiter" in field:
        details.append("separator " + code(field["delimiter"]))
    return ", ".join(details)


def layout_lines(layout: dict) -> list[str]:
    lines = []
    if layout.get("primary_key"):
        lines += ["Primary key is " + terms(layout["primary_key"]) + ".", ""]
    for key in layout.get("foreign_keys", []):
        destination = code(key["kind"])
        if key.get("member"):
            destination += " member " + code(key["member"])
        lines += [
            terms(key["columns"]) + " references " + terms(key["references"]) + " in " + destination + ".",
            "",
        ]
    for part in ("columns", "fields"):
        key = f"allow_extra_{part}"
        if key in layout:
            extra = "are allowed" if layout[key] else "must be declared"
            lines += [f"Additional {part} {extra}.", ""]
    if layout.get("producer_fields"):
        lines += ["Every additional column must have a producer field declaration.", ""]
    for related in layout.get("paired_fields", []):
        lines += [terms(related) + " are present together or all missing.", ""]
    for first, last in layout.get("ordered_fields", []):
        lines += [code(first) + " is at or before " + code(last) + ".", ""]
    if layout.get("format") == "bytes":
        lines += ["File bytes match the bundle digest " + code(layout["digest_field"]) + ".", ""]
    if layout.get("format") == "matrix":
        missing = " or missing values" if layout.get("nullable", False) else ""
        unit = f" in {layout['unit']}" if layout.get("unit") else ""
        lines += [
            f"The row identifier is {code(layout['row_id'])}. "
            f"Matrix cells contain {code(layout['type'])} values{unit}{missing}.",
            "",
        ]
        constraints = field_constraints(layout)
        if constraints:
            lines += [f"Matrix value constraints are {constraints}.", ""]
    fields = layout.get("columns", layout.get("fields", []))
    if fields:
        lines += [
            "| Field | Type | Unit | Required | Nullable | Constraints | Meaning |",
            "| --- | --- | --- | --- | --- | --- | --- |",
        ]
        lines.extend(
            row(
                code(field["name"]),
                code(field["type"]),
                field.get("unit") or "",
                "yes" if field.get("required", True) else "no",
                "yes" if field.get("nullable", False) else "no",
                field_constraints(field),
                field.get("description", ""),
            )
            for field in fields
        )
        lines.append("")
    return lines


def schema_lines(schema: dict) -> list[str]:
    layout = schema["format"]
    lines = [f"### {code(schema['kind'])}", "", schema["description"], "", f"Format is {code(layout)}.", ""]
    if layout == "bundle":
        lines += [
            "The manifest contains `metadata` and `files`. Each file path is relative to the manifest.",
            "",
        ]
    lines += layout_lines(schema)
    if "column_axis_field" in schema:
        lines += [f"Matrix columns follow the order of {code(schema['column_axis_field'])}.", ""]
    if schema.get("shared_row_axis"):
        lines += ["All matrices share the same ordered row identifiers.", ""]
    if "digest_field" in schema:
        lines += [f"Member file digests are recorded in {code(schema['digest_field'])}.", ""]
    for name, member in sorted(schema.get("members", {}).items()):
        lines += [f"#### {code(name)}", ""]
        if member.get("description"):
            lines += [member["description"], ""]
        lines += [f"Format is {code(member['format'])}.", ""]
        lines += layout_lines(member)
    return lines


def product_lines(repo: Path) -> list[str]:
    lines = ["## Module product declarations", ""]
    for manifest in sorted((repo / "modules").glob("*/module.yaml")):
        metadata = yaml.safe_load(manifest.read_text(encoding="utf-8"))
        for name, product in sorted(metadata.get("provides", {}).items()):
            lines += [
                f"### {code(metadata['name'] + '.' + name)}",
                "",
                f"Product type is {code(product['type'])}.",
                "",
            ]
            files = product.get("files", {})
            files = {**files, **{role: product[role] for role in ("table", "status") if role in product}}
            lines += [f"- {code(role)} is {code(path)}." for role, path in sorted(files.items())]
            if files:
                lines.append("")
            fields = product.get("fields", {})
            if fields:
                lines += [
                    "| Field | Type | Unit | Compatibility name | Meaning |",
                    "| --- | --- | --- | --- | --- |",
                ]
                lines.extend(
                    row(
                        code(field_name),
                        code(field["type"]),
                        field.get("unit") or "",
                        code(field["compatibility_name"]) if "compatibility_name" in field else "",
                        field.get("description", ""),
                    )
                    for field_name, field in fields.items()
                )
                lines.append("")
    if len(lines) == 2:
        lines += ["Declarations appear here as modules adopt the product contracts.", ""]
    return lines


def render(repo: Path) -> str:
    """Render versioned schemas and declared module products in file order."""
    schemas = sorted((repo / "schemas").glob("*.json"))
    if not schemas:
        raise ValueError("No product schemas found")
    lines = [
        "## Product contracts",
        "",
        "Nullable TSV fields can use an empty cell or `NA`. Nullable JSON fields can use `null`.",
        "",
    ]
    for schema in schemas:
        lines += schema_lines(json.loads(schema.read_text(encoding="utf-8")))
    lines += product_lines(repo)
    return "\n".join(lines).rstrip()


def update(repo: Path, existing: str) -> str:
    """Replace exactly the generated section and leave the appendix in place."""
    if existing.count(BEGIN) != 1 or existing.count(END) != 1 or existing.index(BEGIN) > existing.index(END):
        raise ValueError("The data dictionary must contain one ordered generated section")
    prefix = existing.split(BEGIN, 1)[0]
    suffix = existing.split(END, 1)[1]
    return f"{prefix}{BEGIN}\n\n{render(repo)}\n\n{END}{suffix}"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Check that the generated section is current")
    args = parser.parse_args()
    target = REPO / DICTIONARY
    existing = target.read_text(encoding="utf-8")
    expected = update(REPO, existing)
    if args.check:
        if existing != expected:
            parser.exit(1, f"{DICTIONARY} is stale. Run python scripts/generate_data_dictionary.py.\n")
    else:
        target.write_text(expected, encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
