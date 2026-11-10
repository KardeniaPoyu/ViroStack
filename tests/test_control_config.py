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
        "defaults_contract": 3,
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


def test_controller_version_must_match_pinned_version():
    from control.config import check_controller_version

    check_controller_version("9.23.1")
    for version in ("9.0.0", "9.23.0", "9.24.0"):
        with pytest.raises(ConfigError, match="9.23.1 is required"):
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
    monkeypatch.setattr(pipeline, "load_defaults_contract", lambda _repo: (1, {}))
    for project_path in (repo, repo / "private-project", repo.parent):
        config_dir = project_path / "configs/default"
        with pytest.raises(ConfigError, match="separate from the source repository"):
            pipeline.initialize(SimpleNamespace(project=project_path, id=None, assay="metagenome"))
        assert not config_dir.exists()
    outside = tmp_path / "other-project"
    pipeline.initialize(SimpleNamespace(project=outside, id=None, assay="metagenome"))
    assert (outside / "configs/default/config.yaml").is_file()


def test_defaults_contract_is_semantic_and_missing_fails(tmp_path):
    import hashlib
    import json
    import shutil
    from control.config import HISTORICAL_DEFAULTS_HASHES, MODULES, load_defaults_contract

    file = project(tmp_path)
    assert load_context(file, ROOT).config["defaults_contract"] == 3
    cfg = yaml.safe_load(file.read_text())
    cfg.pop("defaults_contract")
    file.write_text(yaml.safe_dump(cfg))
    with pytest.raises(ConfigError, match="defaults_contract is required"):
        load_context(file, ROOT)
    cfg["defaults_contract"] = 3
    file.write_text(yaml.safe_dump(cfg))
    assert load_context(file, ROOT).config["defaults_contract"] == 3
    cfg["defaults_contract"] = 1
    file.write_text(yaml.safe_dump(cfg))
    with pytest.raises(ConfigError, match="defaults_contract"):
        load_context(file, ROOT)
    repo = tmp_path / "other-repo"
    shutil.copytree(ROOT / "config", repo / "config")
    contract = json.loads((repo / "config/defaults_contract.json").read_text())
    assert HISTORICAL_DEFAULTS_HASHES[1] == "364f7c1292b72d49e3938329a3f444fe8871fb578dbec55f350560dee2481e9d"
    assert contract["id"] == 3 == load_defaults_contract(repo)[0]
    template = repo / "config/modules/qc.yaml"
    template.write_text(template.read_text() + "\n# comment-only change\n")
    assert load_defaults_contract(repo)[0] == 3
    template.write_text(template.read_text().replace("min_length_bp: 50", "min_length_bp: 51"))
    with pytest.raises(ConfigError, match="defaults differ"):
        load_defaults_contract(repo)
    values = {
        name: yaml.safe_load((repo / "config/modules" / f"{name}.yaml").read_text()) for name in MODULES
    }
    contract["semantic_sha256"] = hashlib.sha256(
        json.dumps(values, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()
    (repo / "config/defaults_contract.json").write_text(json.dumps(contract))
    with pytest.raises(ConfigError, match="historical hash"):
        load_defaults_contract(repo)


def test_migrate_writes_new_explicit_config_and_diff_without_overwrite(tmp_path):
    import importlib.util
    import jsonschema
    from types import SimpleNamespace

    spec = importlib.util.spec_from_file_location("pipeline_migration_test", ROOT / "scripts/pipeline.py")
    pipeline = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(pipeline)
    file = project(tmp_path)
    database = file.parent / "databases.yaml"
    database.write_text("{}\n")
    cfg = yaml.safe_load(file.read_text())
    cfg["databases"] = "databases.yaml"
    cfg["modules"] = {"qc": {"enabled": False, "parameters": {"min_length_bp": 60}}}
    file.write_text(yaml.safe_dump(cfg, sort_keys=False))
    original = file.read_bytes()
    old = load_context(file, ROOT)
    output = tmp_path / "migrated/config.yaml"
    args = SimpleNamespace(config=file, output=output, run=Path("runs/migrated"))
    pipeline.migrate(args)
    assert file.read_bytes() == original
    assert output.is_file() and output.with_name("config.yaml.diff").is_file()
    proposed = yaml.safe_load(output.read_text())
    jsonschema.validate(proposed, yaml.safe_load((ROOT / "workflow/schemas/config.schema.yaml").read_text()))
    assert (proposed["schema_version"], proposed["defaults_contract"]) == (1, 3)
    assert proposed["project"]["root"] == str(old.project)
    assert proposed["samples"] == old.config["samples"]
    assert proposed["databases"] == str(database.resolve())
    assert all("parameters" in entry for entry in proposed["modules"].values())
    migrated = load_context(output, ROOT)
    expected = dict(old.config, run={"directory": str(old.project / "runs/migrated")})
    assert migrated.config == expected
    with pytest.raises(ConfigError, match="refusing overwrite"):
        pipeline.migrate(args)
    old.run.mkdir(parents=True)
    marker = old.run / "keep.txt"
    marker.write_text("existing run evidence\n")
    inside_old_run = old.run / "configs/forbidden.yaml"
    with pytest.raises(ConfigError, match="outside both old and new run"):
        pipeline.migrate(SimpleNamespace(config=file, output=inside_old_run, run=Path("runs/another")))
    assert marker.read_text() == "existing run evidence\n" and not inside_old_run.exists()
    for overlap in ("runs/one", "runs/one/child", "runs"):
        with pytest.raises(ConfigError, match="nonoverlapping run.directory"):
            pipeline.migrate(
                SimpleNamespace(
                    config=file, output=tmp_path / f'{overlap.replace("/", "-")}.yaml', run=Path(overlap)
                )
            )
    cfg["defaults_contract"] = 1
    file.write_text(yaml.safe_dump(cfg))
    with pytest.raises(ConfigError, match="defaults_contract"):
        pipeline.migrate(
            SimpleNamespace(config=file, output=tmp_path / "other/config.yaml", run=Path("runs/other"))
        )
    assert not (tmp_path / "other/config.yaml").exists()


def test_init_writes_explicit_defaults_contract(tmp_path):
    import importlib.util
    from types import SimpleNamespace

    spec = importlib.util.spec_from_file_location("pipeline_contract_init_test", ROOT / "scripts/pipeline.py")
    pipeline = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(pipeline)
    destination = tmp_path / "new-project"
    pipeline.initialize(SimpleNamespace(project=destination, id=None, assay="metagenome"))
    config = yaml.safe_load((destination / "configs/default/config.yaml").read_text())
    assert (config["schema_version"], config["defaults_contract"]) == (1, 3)
    assert load_context(destination / "configs/default/config.yaml", ROOT).config["defaults_contract"] == 3
