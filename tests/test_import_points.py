"""No hidden imports (decision T-D6): every configuration field and samples column that names a path is a
declared import point (control/import_points.py) or is named, with a reason, as not one."""

import re
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control import import_points  # noqa: E402
from control.config import INPUTS, MODULES, SAMPLE_COLUMNS  # noqa: E402
from control.modules import all_rule_files  # noqa: E402


def declared():
    found, excluded, problems = import_points.load(ROOT)
    assert not problems, problems
    return found, excluded


def path_fields_of_templates() -> set[str]:
    """MODULE.PARAMETER for every template leaf that may name a file."""
    fields = set()
    for module in MODULES:
        for parameter, value in import_points.template_leaves(
            import_points.module_template(ROOT, module)
        ).items():
            if import_points.looks_like_path(value):
                fields.add(f"{module}.{'.'.join(parameter)}")
    return fields


def schema_path_fields() -> set[str]:
    """Fields of the configuration schema whose value is a path (the schema's shared path type)."""
    schema = yaml.safe_load((ROOT / "workflow/schemas/config.schema.yaml").read_text())
    path_type = schema["properties"]["project"]["properties"]["root"]
    found = set()

    def walk(node, where):
        if node == path_type or (isinstance(node, dict) and path_type in node.get("anyOf", [])):
            found.add(re.sub(r"^modules\.[a-z_]+\.config$", "modules.*.config", where))
            return
        for key, child in (node.get("properties") or {}).items() if isinstance(node, dict) else ():
            walk(child, f"{where}.{key}" if where else key)

    walk(schema, "")
    return found


def test_declarations_are_well_formed_and_unique():
    found, _ = declared()
    assert len(found) == len({point.binds for point in found.values()})


def test_every_module_parameter_that_names_a_path_is_an_import_point():
    found, excluded = declared()
    undeclared = sorted(path_fields_of_templates() - set(found) - set(excluded))
    assert not undeclared, (
        "declare these in the module's module.yaml under imports: (or not_imports: with a reason): "
        + ", ".join(undeclared)
    )


def test_every_samples_column_and_input_is_an_import_point():
    found, _ = declared()
    columns = {f"samples.{column}" for column in SAMPLE_COLUMNS - {"sample"}}
    inputs = {f"inputs.{name}" for name in INPUTS}
    assert columns | inputs <= set(found)
    registry = {name for name, point in found.items() if point.owner == "registry"}
    assert registry <= columns | inputs, "the registry declares a field the configuration does not accept"


def test_every_path_field_of_the_schema_is_an_import_point_or_named_as_none():
    _, structural, problems = import_points.registry_declarations(ROOT)
    assert not problems, problems
    fields = schema_path_fields()
    inputs = {f"inputs.{name}" for name in INPUTS}
    assert {field for field in fields if field.startswith("inputs.")} == inputs
    assert fields - inputs == set(structural)


def test_every_parameter_a_rule_reads_as_a_data_path_is_declared():
    """A rule that passes a parameter to CTX.data_path reads an external file: it must be declared."""
    found, _ = declared()
    names = {}
    readers = set()  # a rule file may read a parameter of another module, which declares it with this reader
    for point in found.values():
        if point.module:
            readers.add((point.reader.partition(":")[0], point.parameter[-1]))
            # The parameter, the path fields of its rows, or a column of a manifest it names.
            fields = {point.parameter[-1], *(point.rows["paths"] if point.rows else ())}
            fields |= set(point.contract.get("columns", []))
            names.setdefault(point.module, set()).update(fields)
    missing = []
    for path in all_rule_files(ROOT):
        module = path.parent.name if path.parent.parent.name == "modules" else None
        if module is None:
            continue
        for key in re.findall(r"CTX\.data_path\(\s*\w+\[\s*[\"'](\w+)[\"']\s*\]", path.read_text()):
            owned = key in names.get(module, set())
            if not owned and (path.relative_to(ROOT).as_posix(), key) not in readers:
                missing.append(f"{module}: {key}")
    assert not missing, missing


GOOD = {
    "scope": "run",
    "kind": "file",
    "contract": {"format": "JSON manifest"},
    "reader": "modules/crispr/hooks.py:def crispr_array_imports",
}


def problems_of(declaration: dict, key: str = "import_arrays") -> list[str]:
    _, _, problems = import_points.module_declarations(
        ROOT, "crispr", {"imports": {key: declaration}}, set(MODULES)
    )
    return problems


def test_a_well_formed_declaration_has_no_problem():
    assert problems_of(GOOD) == []


def test_conformance_reports_a_malformed_import_declaration(tmp_path):
    """scripts/module_conformance.py runs these checks for every module directory (control.modules)."""
    from control.modules import import_problems

    directory = tmp_path / "crispr"
    directory.mkdir()
    (directory / "module.yaml").write_text(
        yaml.safe_dump({"name": "crispr", "imports": {"import_arrays": {**GOOD, "kind": "spreadsheet"}}})
    )
    assert any("kind must be one of" in item for item in import_problems(directory, ROOT))


def test_declaration_problems_name_what_is_wrong():
    assert any("not a parameter of the crispr template" in p for p in problems_of(GOOD, "no_such_field"))
    assert any("does not occur in" in p for p in problems_of({**GOOD, "reader": GOOD["reader"] + "_gone"}))
    assert any("does not exist" in p for p in problems_of({**GOOD, "reader": "nowhere.py:x"}))
    assert any("scope run" in p for p in problems_of({**GOOD, "scope": "sample"}))
    assert any("contract" in p for p in problems_of({**GOOD, "contract": {"shape": "round"}}))
    assert any("needs reader" in p for p in problems_of({k: v for k, v in GOOD.items() if k != "reader"}))
    assert any("needed_by belongs to the registry" in p for p in problems_of({**GOOD, "needed_by": ["qc"]}))
    assert any("unknown modules" in p for p in problems_of({**GOOD, "stands_in_for": ["trimming"]}))
