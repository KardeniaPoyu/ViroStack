import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.config import ConfigError, load_context


def project(tmp_path, name="study", module=None):
    base = tmp_path / name
    (base / "configs").mkdir(parents=True)
    (base / "samples.tsv").write_text("sample\tread1\tread2\tcontigs\nS1\t\t\tassembly.fa\n")
    (base / "assembly.fa").write_text(">original_identifier\nACGTACGT\n")
    config = {
        "schema_version": 1,
        "project": {"id": name, "root": ".."},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "run": {"directory": "runs/one"},
        "modules": module or {},
    }
    file = base / "configs/config.yaml"
    file.write_text(yaml.safe_dump(config))
    return file


def test_two_external_projects_same_sample_do_not_share_paths(tmp_path, monkeypatch):
    a, b = project(tmp_path, "a"), project(tmp_path, "b")
    monkeypatch.chdir("/")
    x, y = load_context(a, ROOT), load_context(b, ROOT)
    assert x.samples == y.samples == ["S1"]
    assert x.contigs("S1") != y.contigs("S1")
    assert x.run != y.run
    assert not x.run.exists()  # parsing/dry-run is read-only


def test_missing_disabled_producer_is_an_input_error(tmp_path):
    ctx = load_context(project(tmp_path), ROOT)
    with pytest.raises(ConfigError, match="viral_catalog"):
        ctx.catalog()
    assert not ctx.requirements


def test_unknown_main_key_is_rejected(tmp_path):
    file = project(tmp_path)
    cfg = yaml.safe_load(file.read_text())
    cfg["moduels"] = {}
    file.write_text(yaml.safe_dump(cfg))
    with pytest.raises(ConfigError, match="moduels"):
        load_context(file, ROOT)


def test_duplicate_samples_and_unsafe_ids_rejected(tmp_path):
    file = project(tmp_path)
    samples = file.parent.parent / "samples.tsv"
    for content in ["sample\nS1\nS1\n", "sample\n../escape\n"]:
        samples.write_text(content)
        with pytest.raises(ConfigError):
            load_context(file, ROOT)


def test_imported_sequences_are_not_internal_outputs(tmp_path):
    file = project(tmp_path)
    cfg = yaml.safe_load(file.read_text())
    cfg["inputs"] = {"viral_catalog": "runs/one/results/viral_catalog/representatives.fna"}
    file.write_text(yaml.safe_dump(cfg))
    with pytest.raises(ConfigError, match="run"):
        load_context(file, ROOT)


def test_schema_version_cannot_be_silently_upgraded(tmp_path):
    file = project(tmp_path)
    cfg = yaml.safe_load(file.read_text())
    cfg["schema_version"] = 2
    file.write_text(yaml.safe_dump(cfg))
    with pytest.raises(ConfigError, match="schema_version"):
        load_context(file, ROOT)


def test_integer_fields_reject_floats_and_open_mappings_reject_injection():
    from control.config import merge_settings

    for invalid in (1.5, 1.0, True):
        with pytest.raises(ConfigError):
            merge_settings({"shards": 1}, {"shards": invalid}, "test")
    with pytest.raises(ConfigError):
        merge_settings({"registry": {}}, {"registry": {"injected": 1}}, "test")


def test_schema_and_runtime_agree_on_top_level_module_names(tmp_path):
    import jsonschema
    from control.config import MODULES

    schema = yaml.safe_load((ROOT / "workflow/schemas/config.schema.yaml").read_text())
    assert set(schema["properties"]["modules"]["properties"]) == set(MODULES)
    file = project(tmp_path, module={"reference_annotation": {"enabled": False}})
    config = yaml.safe_load(file.read_text())
    jsonschema.validate(config, schema)
    load_context(file, ROOT)
    config["modules"]["reference_annotaion"] = {"enabled": False}
    with pytest.raises(jsonschema.ValidationError):
        jsonschema.validate(config, schema)
    file.write_text(yaml.safe_dump(config))
    with pytest.raises(ConfigError):
        load_context(file, ROOT)


@pytest.mark.parametrize(
    "module", sorted(__import__("control.config", fromlist=["SAMPLE_MODULES"]).SAMPLE_MODULES)
)
@pytest.mark.parametrize("samples", [None, "empty.tsv"])
def test_per_sample_modules_reject_empty_samples(tmp_path, module, samples):
    file = project(tmp_path)
    (file.parent.parent / "empty.tsv").write_text("sample\tread1\tread2\n")
    cfg = yaml.safe_load(file.read_text())
    cfg["samples"] = samples
    cfg["modules"] = {module: {"enabled": True}}
    file.write_text(yaml.safe_dump(cfg))
    with pytest.raises(ConfigError, match="require at least one sample"):
        load_context(file, ROOT)


def test_global_modules_allow_null_or_empty_samples_but_not_missing_path(tmp_path):
    import jsonschema
    from control.snapshot import freeze_configuration, verify_configuration

    file = project(tmp_path)
    cfg = yaml.safe_load(file.read_text())
    cfg["modules"] = {"report": {"enabled": True}}
    schema = yaml.safe_load((ROOT / "workflow/schemas/config.schema.yaml").read_text())
    for value in (None, "empty.tsv"):
        (file.parent.parent / "empty.tsv").write_text("sample\n")
        cfg["samples"] = value
        jsonschema.validate(cfg, schema)
        file.write_text(yaml.safe_dump(cfg))
        ctx = load_context(file, ROOT)
        assert ctx.samples == []
        frozen = freeze_configuration(ctx)
        verify_configuration(frozen)
        assert (frozen.parent / "samples.tsv").read_text() == "sample\n"
        assert load_context(frozen, ROOT).samples == []
    cfg["samples"] = "does-not-exist.tsv"
    file.write_text(yaml.safe_dump(cfg))
    with pytest.raises(ConfigError, match="Cannot read samples table"):
        load_context(file, ROOT)


@pytest.mark.parametrize(
    "module",
    [
        "viral_annotation",
        "functional_annotation",
        "host_prediction",
        "mag_quality",
        "mag_catalog",
        "mag_annotation",
        "reference_annotation",
        "gene_sharing",
        "report",
    ],
)
def test_global_capabilities_do_not_require_placeholder_samples(tmp_path, module):
    file = project(tmp_path)
    cfg = yaml.safe_load(file.read_text())
    cfg.pop("samples")
    cfg["modules"] = {module: {"enabled": True}}
    file.write_text(yaml.safe_dump(cfg))
    assert load_context(file, ROOT).samples == []


def test_controller_version_accepts_snakemake_9_from_9_23_1():
    from control.config import check_controller_version

    for accepted in ("9.23.1", "9.24.0", "9.27.1", "9.100.0"):
        check_controller_version(accepted)
    for version in ("9.0.0", "9.23.0", "8.30.0", "10.0.0", "9.24.0rc1", "9.24"):
        with pytest.raises(ConfigError, match="from 9.23.1 on is required"):
            check_controller_version(version)


def test_init_rejects_repo_overlap_before_creating_any_directory(tmp_path, monkeypatch):
    import importlib.util
    from types import SimpleNamespace

    spec = importlib.util.spec_from_file_location("pipeline_init_boundary_test", ROOT / "scripts/pipeline.py")
    pipeline = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(pipeline)
    repo = tmp_path / "parent/source"
    (repo / "config/modules").mkdir(parents=True)
    monkeypatch.setattr(pipeline, "REPO", repo)
    for project_path in (repo, repo / "private-project", repo.parent):
        config_dir = project_path / "configs/default"
        with pytest.raises(ConfigError, match="separate from the source repository"):
            pipeline.initialize(SimpleNamespace(project=project_path, id=None, assay="metagenome"))
        assert not config_dir.exists()
    outside = tmp_path / "other-project"
    pipeline.initialize(SimpleNamespace(project=outside, id=None, assay="metagenome"))
    assert (outside / "configs/default/config.yaml").is_file()


def test_retired_defaults_contract_is_accepted_and_ignored(tmp_path):
    file = project(tmp_path)
    plain = load_context(file, ROOT)
    assert plain.notices == [] and "defaults_contract" not in plain.config
    cfg = yaml.safe_load(file.read_text())
    for value in (4, 1):
        cfg["defaults_contract"] = value
        file.write_text(yaml.safe_dump(cfg))
        old = load_context(file, ROOT)
        assert old.config == plain.config
        assert len(old.notices) == 1 and "defaults_contract" in old.notices[0]


def test_effective_configuration_materialises_template_defaults(tmp_path):
    import shutil

    file = project(tmp_path, module={"qc": {"enabled": True, "parameters": {"min_length_bp": 60}}})
    ctx = load_context(file, ROOT)
    template = yaml.safe_load((ROOT / "modules/qc/config.yaml").read_text())
    assert ctx.config["modules"]["qc"]["parameters"] == {**template, "min_length_bp": 60}
    repo = tmp_path / "upgraded"
    shutil.copytree(ROOT / "config", repo / "config")
    from control.config import load_module_defaults
    from control.modules import builtin_names, module_template

    # Reconstruct an archived release with no owner-local template directories.
    old_templates = repo / "config/modules"
    old_templates.mkdir()
    builtins = builtin_names(ROOT)
    for name in builtins:
        shutil.copyfile(module_template(ROOT, name), old_templates / f"{name}.yaml")
    current = load_module_defaults(ROOT)
    assert load_module_defaults(repo) == {name: current[name] for name in builtins}
    changed = old_templates / "qc.yaml"
    key = next(name for name, value in template.items() if type(value) is int and name != "min_length_bp")
    changed.write_text(yaml.safe_dump({**template, key: template[key] + 1}))
    upgraded = load_context(file, repo)
    from control.modules import discover

    discovered = {item["name"] for item in discover(ROOT, builtins)}
    assert discovered and discovered <= ctx.config["modules"].keys()
    assert set(upgraded.config["modules"]) == set(builtins)
    assert upgraded.config["modules"]["qc"]["parameters"][key] == template[key] + 1
    assert upgraded.config["modules"]["qc"] != ctx.config["modules"]["qc"]


def test_init_writes_no_defaults_contract(tmp_path):
    import importlib.util
    import jsonschema
    from types import SimpleNamespace

    spec = importlib.util.spec_from_file_location("pipeline_init_test", ROOT / "scripts/pipeline.py")
    pipeline = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(pipeline)
    destination = tmp_path / "new-project"
    pipeline.initialize(SimpleNamespace(project=destination, id=None, assay="metagenome"))
    config = yaml.safe_load((destination / "configs/default/config.yaml").read_text())
    assert config["schema_version"] == 1 and "defaults_contract" not in config
    schema = yaml.safe_load((ROOT / "workflow/schemas/config.schema.yaml").read_text())
    jsonschema.validate(config, schema)
    jsonschema.validate({**config, "defaults_contract": 4}, schema)
    assert load_context(destination / "configs/default/config.yaml", ROOT).notices == []


def test_moved_checkout_template_accepts_only_its_own_legacy_path(tmp_path):
    file = project(tmp_path, module={"qc": {"enabled": True}})
    original = load_context(file, ROOT)
    cfg = yaml.safe_load(file.read_text())
    cfg["modules"]["qc"]["config"] = str(ROOT / "config/modules/qc.yaml")
    file.write_text(yaml.safe_dump(cfg))
    alias = load_context(file, ROOT)
    assert alias.config == original.config
    assert ROOT / "modules/qc/config.yaml" in alias.config_sources
    cfg["modules"]["qc"]["config"] = str(tmp_path / "config/modules/qc.yaml")
    file.write_text(yaml.safe_dump(cfg))
    with pytest.raises(ConfigError, match="Cannot read configuration") as error:
        load_context(file, ROOT)
    assert error.value.code == "CFG001"
