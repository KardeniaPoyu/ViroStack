"""`pipeline.py methods` writes a methods draft, software list and citations from a run's records."""

import csv
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.config import MODULES, load_module_defaults  # noqa: E402
from control.methods import EXTRA_CITATIONS, TOOLS, write_methods  # noqa: E402

BIB = (ROOT / "docs/references/references.bib").read_text()


def fake_run(tmp_path, enable_all=True):
    run = tmp_path / "project/runs/run-001"
    attempt = run / "provenance/attempts/a1"
    attempt.mkdir(parents=True)
    defaults = load_module_defaults(ROOT)
    modules = {}
    for name in MODULES:
        parameters = json.loads(json.dumps(defaults[name]))
        for key in ("tools",):
            if isinstance(parameters.get(key), dict):
                parameters[key] = {tool: True for tool in parameters[key]}
        modules[name] = {"enabled": enable_all or name in ("qc", "assembly"), "parameters": parameters}
    (attempt / "effective-config.json").write_text(json.dumps({"modules": modules}))
    (attempt / "record.json").write_text(json.dumps({"attempt": "a1", "started": None}))
    environments = {
        "fastp": {"conda": [{"name": "fastp", "version": "1.3.4"}], "python_distributions": []},
        "megahit": {"conda": [{"name": "megahit", "version": "1.2.9"}], "python_distributions": []},
        "vcontact3": {"conda": [], "python_distributions": [{"name": "vcontact3", "version": "3.2.4"}]},
    }
    record = {
        "identity": "f" * 64,
        # The key identity.scientific_identity writes (an earlier fixture said "resources", which hid a bug).
        "scientific_identity": {
            "environments": environments,
            "databases": {"checkv": {"version": "v1.5", "content_identity": "c" * 64}},
        },
    }
    (run / "provenance/run.json").write_text(json.dumps(record))
    (run / "provenance/latest-attempt.json").write_text(json.dumps({"attempt": "a1", "state": "succeeded"}))
    return run


def test_every_module_renders_with_its_default_settings(tmp_path):
    run = fake_run(tmp_path)
    methods, software, bib = write_methods(run, tmp_path / "out", ROOT)
    text = methods.read_text()
    for name in MODULES:
        assert f"**{name}.**" in text
    assert "fastp 1.3.4" in text and "MEGAHIT 1.2.9" in text and "vConTACT3 3.2.4" in text
    assert "minimum length 50 bp" in text and "95% average nucleotide identity" in text
    assert "| checkv | v1.5 |" in text
    rows = list(csv.DictReader(software.open(), delimiter="\t"))
    assert {"fastp", "MEGAHIT"} <= {row["tool"] for row in rows}


def test_citations_are_only_the_tools_used_and_all_verified(tmp_path):
    run = fake_run(tmp_path, enable_all=False)
    _, _, bib = write_methods(run, tmp_path / "out", ROOT)
    keys = set(re.findall(r"@\w+\{([^,]+),", bib.read_text()))
    assert keys == {"snakemake", "fastp", "megahit", "checkv"}


def test_every_citation_key_exists_in_the_verified_bibliography():
    known = set(re.findall(r"@\w+\{([^,]+),", BIB))
    used = {key for _, _, key in TOOLS.values() if key}
    used |= {key for keys in EXTRA_CITATIONS.values() for key in keys}
    assert used - known == set()
    for entry in re.split(r"\n(?=@)", BIB)[1:]:
        assert re.search(r"doi\s*=\s*\{10\.", entry, re.IGNORECASE), entry[:60]


def test_deepvirfinder_shows_the_pytorch_version_as_such():
    from control.methods import version_of

    assert version_of("deepvirfinder", {"pytorch": {"2.5.1"}}) == "PyTorch 2.5.1"


def detection_run(tmp_path, tools, script=None):
    run = fake_run(tmp_path, enable_all=False)
    effective = run / "provenance/attempts/a1/effective-config.json"
    config = json.loads(effective.read_text())
    detection = config["modules"]["viral_detection"]
    detection["enabled"] = True
    detection["parameters"]["tools"] = tools
    detection["parameters"]["deepvirfinder_script"] = script
    effective.write_text(json.dumps(config))
    return write_methods(run, tmp_path / "out", ROOT)


def test_deepvirfinder_cites_method_and_protocol_and_names_the_upstream_commit(tmp_path):
    tools = {"vibrant": True, "virsorter2": True, "deepvirfinder": True}
    methods, software, bib = detection_run(tmp_path, tools)
    text = methods.read_text()
    assert "DeepVirFinder PyTorch protocol (version 1.2" in text and "commit 6bc7895" in text
    keys = set(re.findall(r"@\w+\{([^,]+),", bib.read_text()))
    assert {"deepvirfinder", "deepvirfinder_protocol"} <= keys
    rows = {row["tool"]: row for row in csv.DictReader(software.open(), delimiter="\t")}
    assert rows["DeepVirFinder protocol"]["citation"] == "deepvirfinder; deepvirfinder_protocol"


def test_a_user_supplied_deepvirfinder_script_is_not_attributed_to_the_protocol(tmp_path):
    tools = {"vibrant": False, "virsorter2": False, "deepvirfinder": True}
    methods, _, _ = detection_run(tmp_path, tools, script="/opt/dvf/dvf.py")
    text = methods.read_text()
    assert "a user-supplied DeepVirFinder script" in text and "6bc7895" not in text


def test_methods_name_deepvirfinder_only_when_it_ran(tmp_path):
    tools = {"vibrant": True, "virsorter2": True, "deepvirfinder": False}
    methods, software, bib = detection_run(tmp_path, tools)
    text = methods.read_text() + software.read_text() + bib.read_text()
    assert "DeepVirFinder" not in text
    assert "VIBRANT" in text and "VirSorter2" in text
