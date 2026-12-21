"""result_summary's rules read producers through their declarations, never by module name."""

import re
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
SUMMARY = ROOT / "modules/result_summary"
CALL = re.compile(r"""CTX\.(?:enabled|result|module|work|log)\(\s*["'](\w+)["']""")
# A product name (MODULE.PRODUCT), not a file name.
PRODUCT = re.compile(r"""["'](\w+)\.(?!(?:tsv|json|log|txt)["'])\w+["']""")


def test_summary_rules_name_no_other_module():
    others = {path.parent.name for path in ROOT.glob("modules/*/module.yaml")} - {"result_summary"}
    found = {}
    for path in sorted(SUMMARY.glob("*.smk")):
        text = path.read_text()
        named = {name for name in CALL.findall(text) + PRODUCT.findall(text) if name in others}
        if named:
            found[path.name] = sorted(named)
    assert not found


def test_declared_sources_have_a_table_or_a_hook():
    declared = {}
    for path in sorted(ROOT.glob("modules/*/module.yaml")):
        entries = yaml.safe_load(path.read_text()).get("legacy_summary_sources", {})
        for role, spec in entries.items():
            assert ("table" in spec) != ("hook" in spec), f"{path.parent.name}.{role}"
            assert role not in declared, role
            declared[role] = path.parent.name
    # The roles the retained summary reads from producers of this run.
    assert {"iphop_record", "crispropendb", "contamination_flags", "checkv", "members", "clusters"} <= set(
        declared
    )
