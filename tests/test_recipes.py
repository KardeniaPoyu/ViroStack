"""Recipes generate a plain project config; these tests exercise init, loading and planning."""

import hashlib
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
PIPELINE = ROOT / "scripts/pipeline.py"
RECIPE = "reads-to-votu-abundance"
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from control.config import load_context  # noqa: E402
from control.recipes import available_recipes  # noqa: E402

SUBCOMMANDS = {
    "init",
    "check",
    "plan",
    "prepare",
    "run",
    "resume",
    "status",
    "snapshot",
    "migrate",
    "release",
    "diagnose",
    "skills",
    "doctor",
    "envs",
    "intake",
    "methods",
}
KNOWN_TOOLS = {"cp", "python", "cd", "git", "pip", "conda", "mamba", "snakemake", "ssh"}
MANAGER_ACTIONS = {"list", "plan", "fetch", "build", "register", "tool-setup"}


def init_project(project: Path, *extra: str) -> subprocess.CompletedProcess:
    command = [sys.executable, str(PIPELINE), "init", "--project", str(project), *extra]
    return subprocess.run(command, capture_output=True, text=True)


def fill_project(project: Path) -> Path:
    """Replace the samples and database placeholders with tiny existing files."""
    for name in ("r1.fq", "r2.fq"):
        (project / name).write_text("@read\nACGT\n+\nIIII\n")
    (project / "samples.tsv").write_text(
        "sample\tread1\tread2\tcontigs\tviral_candidates\nS1\tr1.fq\tr2.fq\t\t\n"
    )
    (project / "db").mkdir()
    # DeepVirFinder's upstream dvf.py is not bundled; the run reads it next to the models directory.
    (project / "dvf.py").write_text("# structural fixture only\n")
    config_dir = project / "configs" / RECIPE
    databases = yaml.safe_load((config_dir / "databases.yaml").read_text())
    filled = {name: {"path": "db", "version": "fixture-not-a-real-db"} for name in databases}
    (config_dir / "databases.yaml").write_text(yaml.safe_dump(filled))
    return config_dir / "config.yaml"


def dry_run(project: Path, config: Path) -> subprocess.CompletedProcess:
    command = shutil.which("snakemake")
    if not command:
        pytest.skip("Snakemake is not installed")
    arguments = [
        command,
        "-s",
        str(ROOT / "workflow/Snakefile"),
        "--configfile",
        str(config),
        "--directory",
        str(project / "runs/a"),
        "--runtime-source-cache-path",
        str(project / "cache"),
        "--cores",
        "1",
        "--rerun-triggers",
        "mtime",
        "--dry-run",
    ]
    return subprocess.run(arguments, capture_output=True, text=True)


def test_init_writes_complete_skeleton(tmp_path):
    project = tmp_path / "study"
    result = init_project(project, "--recipe", RECIPE)
    assert result.returncode == 0, result.stderr
    header = (project / "samples.tsv").read_text().split("\n")[0]
    assert header == "sample\tread1\tread2\tcontigs\tviral_candidates"
    config = yaml.safe_load((project / "configs" / RECIPE / "config.yaml").read_text())
    assert "defaults_contract" not in config
    enabled = {name for name, entry in config["modules"].items() if entry["enabled"]}
    assert enabled == {
        "qc",
        "assembly",
        "viral_detection",
        "viral_quality",
        "viral_catalog",
        "viral_abundance",
        "report",
    }
    assert config["modules"]["host_filter"]["enabled"] is False
    databases = yaml.safe_load((project / "configs" / RECIPE / "databases.yaml").read_text())
    assert set(databases) == {"vibrant", "vibrant_models", "virsorter2", "dvf_models", "checkv"}
    steps = (project / "NEXT-STEPS.md").read_text()
    for word in (
        "check --config",
        "plan --config",
        "prepare --config",
        "--execute",
        "run --config",
        "--profile",
    ):
        assert word in steps


def test_generated_config_loads_and_plans_with_three_tools(tmp_path):
    project = tmp_path / "study"
    assert init_project(project, "--recipe", RECIPE).returncode == 0
    config = fill_project(project)
    tools = load_context(config, ROOT).module("viral_detection")["tools"]
    assert tools == {"vibrant": True, "virsorter2": True, "deepvirfinder": True}
    result = dry_run(project, config)
    assert result.returncode == 0, result.stdout + result.stderr
    for rule in (
        "rule qc_reads",
        "rule assemble_reads",
        "rule viral_caller",
        "rule assess_viral_quality",
        "rule build_viral_catalog",
        "rule summarize_viral_abundance",
        "rule report",
    ):
        assert rule in result.stdout
    for tool in ("vibrant", "virsorter2", "deepvirfinder"):
        assert f"tool={tool}" in result.stdout
    assert "host_filter" not in result.stdout


def test_flipping_deepvirfinder_off_still_plans(tmp_path):
    project = tmp_path / "study"
    assert init_project(project, "--recipe", RECIPE).returncode == 0
    config = fill_project(project)
    text = config.read_text()
    assert "deepvirfinder: true" in text
    config.write_text(text.replace("deepvirfinder: true", "deepvirfinder: false"))
    result = dry_run(project, config)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "tool=vibrant" in result.stdout
    assert "tool=deepvirfinder" not in result.stdout


def test_unknown_recipe_lists_available(tmp_path):
    result = init_project(tmp_path / "study", "--recipe", "nope")
    assert result.returncode == 2
    assert "Unknown recipe 'nope'" in result.stderr
    assert RECIPE in result.stderr
    assert not (tmp_path / "study").exists()


def test_recipe_init_refuses_overwrite(tmp_path):
    project = tmp_path / "study"
    assert init_project(project, "--recipe", RECIPE).returncode == 0
    again = init_project(project, "--recipe", RECIPE)
    assert again.returncode == 2
    assert "Refusing to overwrite" in again.stderr


def test_init_without_recipe_is_unchanged(tmp_path):
    project = tmp_path / "plain"
    result = init_project(project)
    assert result.returncode == 0, result.stderr
    assert (project / "configs/default/config.yaml").is_file()
    assert (project / "configs/default/modules/qc.yaml").is_file()
    expected = "sample\tread1\tread2\tcontigs\tviral_candidates\n"
    assert (project / "samples.tsv").read_text() == expected
    assert not (project / "NEXT-STEPS.md").exists()
    config = yaml.safe_load((project / "configs/default/config.yaml").read_text())
    assert all(entry["enabled"] is False for entry in config["modules"].values())


def quick_start_commands() -> list[str]:
    readme = (ROOT / "README.md").read_text()
    section = re.search(r"^## Quick start\n(.*?)(?=^## )", readme, re.S | re.M)
    assert section, "README needs a '## Quick start' section"
    blocks = re.findall(r"```bash\n(.*?)```", section.group(1), re.S)
    assert blocks, "Quick start needs fenced bash blocks"
    commands = []
    for block in blocks:
        joined = block.replace("\\\n", " ")
        for line in joined.splitlines():
            if line.strip() and not line.strip().startswith("#"):
                commands.append(line.strip())
    return commands


def test_quick_start_commands_are_known():
    for command in quick_start_commands():
        words = command.split()
        assert words[0] in KNOWN_TOOLS, command
        if words[:2] == ["python", "scripts/pipeline.py"]:
            assert words[2] in SUBCOMMANDS, command
        if words[:2] == ["python", "workflow/scripts/databases/manage.py"]:
            assert words[2] in MANAGER_ACTIONS, command


def test_quick_start_init_command_runs(tmp_path):
    init = [command for command in quick_start_commands() if " init " in command]
    assert init, "Quick start must show the init command"
    words = init[0].split()
    project = tmp_path / "study"
    words[words.index("--project") + 1] = str(project)
    result = subprocess.run([sys.executable, *words[1:]], capture_output=True, text=True, cwd=ROOT)
    assert result.returncode == 0, result.stderr
    assert (project / "NEXT-STEPS.md").is_file()


def test_readme_module_count_matches_registry():
    from control.config import MODULES

    text = (ROOT / "README.md").read_text()
    pairs = re.findall(r"\b(\d+) (?:independent )?modules\b|modules-(\d+)-", text)
    counts = {int(number) for pair in pairs for number in pair if number}
    assert counts == {len(MODULES)}


ECOLOGY = "reads-to-virome-ecology"


def test_every_recipe_lists_exactly_the_databases_its_modules_ask_for(tmp_path):
    # A recipe's databases.yaml is the user's checklist: no database the selected tools need may be
    # missing from it, and none the selection does not need may be listed.
    for recipe in available_recipes(ROOT):
        project = tmp_path / recipe
        assert init_project(project, "--recipe", recipe).returncode == 0
        config_dir = project / "configs" / recipe
        listed = set(yaml.safe_load((config_dir / "databases.yaml").read_text()))
        (config_dir / "databases.yaml").write_text("{}\n")
        config_file = config_dir / "config.yaml"
        config_file.write_text(
            config_file.read_text().replace("viral_catalog: ''", "viral_catalog: votus.fna")
        )
        (project / "samples.tsv").write_text(
            "sample\tread1\tread2\tcontigs\tviral_candidates\nS1\tr1.fq\tr2.fq\t\t\n"
        )
        # With an empty databases.yaml, check names every database the selected tools ask for (RES001).
        result = subprocess.run(
            [sys.executable, str(PIPELINE), "check", "--config", str(config_dir / "config.yaml")],
            capture_output=True,
            text=True,
        )
        assert "ERROR [RES001]" in result.stderr, result.stderr
        needed = set(
            re.findall(r"databases\.([a-z0-9_]+)\.path is required by a selected tool", result.stderr)
        )
        assert listed == needed, recipe


def test_ecology_recipe_plans_the_viral_host_amg_and_mag_lines(tmp_path):
    project = tmp_path / "study"
    assert init_project(project, "--recipe", ECOLOGY).returncode == 0
    for name in ("r1.fq", "r2.fq"):
        (project / name).write_text("@read\nACGT\n+\nIIII\n")
    (project / "samples.tsv").write_text(
        "sample\tread1\tread2\tcontigs\tviral_candidates\nS1\tr1.fq\tr2.fq\t\t\nS2\tr1.fq\tr2.fq\t\t\n"
    )
    (project / "db/v232").mkdir(parents=True)
    (project / "db/v232/RefSeq.232.g2g.parquet").write_text("fixture")
    (project / "dvf.py").write_text("# structural fixture only\n")
    config_dir = project / "configs" / ECOLOGY
    databases = yaml.safe_load((config_dir / "databases.yaml").read_text())
    (config_dir / "databases.yaml").write_text(
        yaml.safe_dump(
            {name: {"path": "db", "version": "232" if name == "vcontact3" else "x"} for name in databases}
        )
    )
    result = dry_run(project, config_dir / "config.yaml")
    assert result.returncode == 0, result.stdout + result.stderr
    for rule in (
        "rule viral_caller",
        "rule viral_annotation_tool",
        "rule host_prediction",
        "rule gene_sharing_run",
        "rule evidence_amg",
        "rule mag_checkm2",
        "rule viral_diversity",
        "rule report",
    ):
        assert rule in result.stdout, rule


CATALOG = "catalog-to-virome-ecology"


def fill_catalog_project(project: Path) -> Path:
    """A catalog FASTA, two samples with reads and fixture databases for the catalog recipe."""
    (project / "votus.fna").write_text(">vOTU_1\nACGTACGTAC\n>vOTU_2\nTTGACCAGTA\n")
    for name in ("r1.fq", "r2.fq"):
        (project / name).write_text("@read\nACGT\n+\nIIII\n")
    (project / "samples.tsv").write_text(
        "sample\tread1\tread2\tcontigs\tviral_candidates\nS1\tr1.fq\tr2.fq\t\t\nS2\tr1.fq\tr2.fq\t\t\n"
    )
    (project / "db/v232").mkdir(parents=True)
    (project / "db/v232/RefSeq.232.g2g.parquet").write_text("fixture")
    config_dir = project / "configs" / CATALOG
    databases = yaml.safe_load((config_dir / "databases.yaml").read_text())
    (config_dir / "databases.yaml").write_text(
        yaml.safe_dump(
            {name: {"path": "db", "version": "232" if name == "vcontact3" else "x"} for name in databases}
        )
    )
    config = config_dir / "config.yaml"
    text = config.read_text()
    assert "  viral_catalog: ''\n" in text
    config.write_text(text.replace("  viral_catalog: ''\n", "  viral_catalog: votus.fna\n"))
    return config


def test_catalog_recipe_asks_for_the_catalog_and_check_stops_until_it_is_set(tmp_path):
    project = tmp_path / "study"
    result = init_project(project, "--recipe", CATALOG)
    assert result.returncode == 0, result.stderr
    config_path = project / "configs" / CATALOG / "config.yaml"
    config = yaml.safe_load(config_path.read_text())
    assert config["inputs"] == {"viral_catalog": ""}
    enabled = {name for name, entry in config["modules"].items() if entry["enabled"]}
    assert enabled == {
        "catalog_quality",
        "viral_abundance",
        "viral_diversity",
        "viral_annotation",
        "contamination_flags",
        "host_prediction",
        "gene_sharing",
        "amg_evidence",
        "result_summary",
        "taxonomy_consensus",
        "lifestyle_summary",
        "host_summary",
        "report",
    }
    steps = (project / "NEXT-STEPS.md").read_text()
    assert "`inputs.viral_catalog`" in steps
    assert "virsorter2" not in steps  # only the databases this recipe lists
    # Samples and databases filled, catalog still empty: check names the missing input.
    filled = fill_catalog_project(project)
    filled.write_text(filled.read_text().replace("viral_catalog: votus.fna", "viral_catalog: ''"))
    check = subprocess.run(
        [sys.executable, str(PIPELINE), "check", "--config", str(config_path)], capture_output=True, text=True
    )
    assert check.returncode != 0
    assert "inputs.viral_catalog" in check.stderr, check.stderr


def test_catalog_recipe_plans_from_the_imported_catalog_without_upstream_steps(tmp_path):
    project = tmp_path / "study"
    assert init_project(project, "--recipe", CATALOG).returncode == 0
    config = fill_catalog_project(project)
    assert Path(load_context(config, ROOT).catalog()).resolve() == (project / "votus.fna").resolve()
    result = dry_run(project, config)
    assert result.returncode == 0, result.stdout + result.stderr
    for rule in (
        "rule viral_read_mapping",
        "rule summarize_viral_abundance",
        "rule viral_annotation_tool",
        "rule host_prediction",
        "rule gene_sharing_run",
        "rule evidence_amg",
        "rule viral_diversity",
        "rule report",
    ):
        assert rule in result.stdout, rule
    assert "result_summary" in result.stdout
    for absent in (
        "rule qc_reads",
        "rule assemble_reads",
        "rule viral_caller",
        "rule assess_viral_quality",
        "rule build_viral_catalog",
        "rule mag_",
    ):
        assert absent not in result.stdout, absent


def write_products(folder: Path, foreign: bool = False) -> Path:
    """A two-vOTU catalog and the four matrices another pipeline would hand over."""
    folder.mkdir(parents=True)
    (folder / "votus.fna").write_text(">vOTU_1 len=10\nACGTACGTAC\n>vOTU_2\nTTGACCAGTA\n")
    for name in (
        "votu_counts_breadth_filtered.tsv",
        "votu_tpm.tsv",
        "votu_rpkm.tsv",
        "votu_mean_depth.tsv",
    ):
        (folder / name).write_text("vOTU\tS1\tS2\nvOTU_1\t1\t0\nvOTU_2\t0\t3\n")
    if foreign:
        (folder / "votu_rpkm.tsv").write_text("vOTU\tS1\tS2\nvOTU_1\t1\t0\nvOTU_9\t0\t3\n")
    return folder


def init_with_products(project: Path, products: Path, recipe: str = CATALOG) -> subprocess.CompletedProcess:
    catalog = str(products / "votus.fna")
    return init_project(project, "--recipe", recipe, "--catalog", catalog, "--abundance-dir", str(products))


def test_init_imports_catalog_and_matrices_and_plans_without_read_mapping(tmp_path):
    products = write_products(tmp_path / "old")
    project = tmp_path / "study"
    result = init_with_products(project, products)
    assert result.returncode == 0, result.stderr
    config_dir = project / "configs" / CATALOG
    config = yaml.safe_load((config_dir / "config.yaml").read_text())
    tpm = str((products / "votu_tpm.tsv").resolve())
    assert config["inputs"] == {"viral_catalog": str((products / "votus.fna").resolve())}
    assert config["modules"]["viral_abundance"]["enabled"] is False
    assert config["modules"]["viral_diversity"]["parameters"]["abundance"] == tpm
    assert config["modules"]["amg_evidence"]["parameters"]["abundance"] == tpm
    imports = config["modules"]["result_summary"]["parameters"]["imports"]
    assert set(imports) == {"counts", "tpm", "rpkm", "mean_depth"}
    assert imports["counts"].endswith("votu_counts_breadth_filtered.tsv")
    assert (project / "samples.tsv").read_text() == (
        "sample\tread1\tread2\tcontigs\tviral_candidates\nS1\t\t\t\t\nS2\t\t\t\t\n"
    )
    (project / "db/v232").mkdir(parents=True)
    (project / "db/v232/RefSeq.232.g2g.parquet").write_text("fixture")
    databases = yaml.safe_load((config_dir / "databases.yaml").read_text())
    (config_dir / "databases.yaml").write_text(
        yaml.safe_dump(
            {name: {"path": "db", "version": "232" if name == "vcontact3" else "x"} for name in databases}
        )
    )
    context = load_context(config_dir / "config.yaml", ROOT)
    assert Path(context.catalog()).resolve() == (products / "votus.fna").resolve()
    plan = dry_run(project, config_dir / "config.yaml")
    assert plan.returncode == 0, plan.stdout + plan.stderr
    assert "viral_read_mapping" not in plan.stdout
    for rule in ("build_result_summary", "rule viral_diversity"):
        assert rule in plan.stdout, rule


def test_init_stops_on_a_foreign_votu_id_and_writes_nothing(tmp_path):
    products = write_products(tmp_path / "old", foreign=True)
    project = tmp_path / "study"
    result = init_with_products(project, products)
    assert result.returncode == 2
    assert "ERROR [CFG006]" in result.stderr, result.stderr
    assert "votu_rpkm.tsv" in result.stderr and "vOTU_9" in result.stderr
    assert not (project / "configs").exists()


def test_catalog_flag_needs_a_recipe_that_declares_the_input(tmp_path):
    products = write_products(tmp_path / "old")
    result = init_with_products(tmp_path / "study", products, recipe=RECIPE)
    assert result.returncode == 2
    assert "inputs.viral_catalog" in result.stderr
    assert not (tmp_path / "study").exists()


def recipe_copy(folder: Path, source: str = RECIPE, name: str = "my-variant", **changes) -> Path:
    """A built-in recipe saved outside the checkout under another name (the file stem differs too)."""
    data = yaml.safe_load((ROOT / "config/recipes" / f"{source}.yaml").read_text())
    data.update(name=name, **changes)
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / "lab-recipe.yaml"
    path.write_text(yaml.safe_dump(data, sort_keys=False))
    return path


def test_recipe_file_outside_the_checkout_inits_checks_and_plans(tmp_path):
    recipe = recipe_copy(tmp_path / "elsewhere")
    project = tmp_path / "study"
    result = init_project(project, "--recipe", str(recipe))
    assert result.returncode == 0, result.stderr
    config_dir = project / "configs/my-variant"
    text = (config_dir / "config.yaml").read_text()
    digest = hashlib.sha256(recipe.read_bytes()).hexdigest()
    head = text.split("schema_version:", 1)[0]
    assert f"from the recipe file {recipe}" in head and f"SHA-256 {digest}" in head, head
    assert "# Next steps for study (my-variant)" in (project / "NEXT-STEPS.md").read_text()
    for name in ("r1.fq", "r2.fq"):
        (project / name).write_text("@read\nACGT\n+\nIIII\n")
    (project / "samples.tsv").write_text(
        "sample\tread1\tread2\tcontigs\tviral_candidates\nS1\tr1.fq\tr2.fq\t\t\n"
    )
    (project / "db").mkdir()
    (project / "dvf.py").write_text("# structural fixture only\n")
    databases = yaml.safe_load((config_dir / "databases.yaml").read_text())
    (config_dir / "databases.yaml").write_text(
        yaml.safe_dump({name: {"path": "db", "version": "fixture-not-a-real-db"} for name in databases})
    )
    if not shutil.which("snakemake"):
        pytest.skip("Snakemake is not installed")
    for command in ("check", "plan"):
        done = subprocess.run(
            [sys.executable, str(PIPELINE), command, "--config", str(config_dir / "config.yaml")],
            capture_output=True,
            text=True,
        )
        assert done.returncode == 0, (command, done.stdout + done.stderr)
    assert "rule build_viral_catalog" in done.stdout


def test_relative_recipe_path_is_read_from_the_current_directory(tmp_path):
    recipe_copy(tmp_path / "recipes", name="relative-one")
    project = tmp_path / "study"
    command = [sys.executable, str(PIPELINE), "init", "--project", str(project)]
    result = subprocess.run(
        [*command, "--recipe", "recipes/lab-recipe.yaml"], capture_output=True, text=True, cwd=tmp_path
    )
    assert result.returncode == 0, result.stderr
    text = (project / "configs/relative-one/config.yaml").read_text()
    assert f"from the recipe file {(tmp_path / 'recipes/lab-recipe.yaml').resolve()}" in text


@pytest.mark.parametrize(
    "content, code, words",
    [
        (None, "PRJ006", "no recipe file"),
        ("name: [unclosed\n", "PRJ004", "is malformed"),
        ("- just\n- a list\n", "PRJ004", "not a mapping"),
        ({"name": None}, "PRJ004", "lower-case"),
        ({"flavour": "sweet"}, "PRJ004", "unknown field 'flavour'"),
        ({"assay": "soil"}, "PRJ004", "metagenome or virome"),
        ({"modules": [{"name": "not_a_module", "enabled": True}]}, "PRJ004", "unknown modules not_a_module"),
        ({"modules": [{"name": "qc", "enabled": "yes"}]}, "PRJ004", "enabled must be true or false"),
        ({"resources": [{"id": "checkv"}]}, "PRJ004", "no 'tool'"),
    ],
)
def test_bad_recipe_file_is_refused_with_a_coded_error(tmp_path, content, code, words):
    path = tmp_path / "recipes/bad.yaml"
    if isinstance(content, dict):
        path = recipe_copy(tmp_path / "recipes", **content)
    elif isinstance(content, str):
        path.parent.mkdir(parents=True)
        path.write_text(content)
    project = tmp_path / "study"
    result = init_project(project, "--recipe", str(path))
    assert result.returncode == 2, result.stdout + result.stderr
    assert f"ERROR [{code}]" in result.stderr and words in result.stderr, result.stderr
    assert f"errors.md#{code.lower()}" in result.stderr
    assert not project.exists()


def test_a_value_without_a_directory_or_yaml_suffix_is_still_a_recipe_name(tmp_path):
    result = init_project(tmp_path / "study", "--recipe", "lab-recipe")
    assert result.returncode == 2
    assert "ERROR [PRJ003]" in result.stderr and "path to a recipe .yaml file" in result.stderr
    result = init_project(tmp_path / "study", "--recipe", str(tmp_path / "notes.txt"))
    assert "ERROR [PRJ006]" in result.stderr


def test_recipe_without_resources_writes_an_empty_mapping_and_checks(tmp_path):
    """`resources: []` is valid; init must still write a databases.yaml that parses (audit V29)."""
    modules = [
        {"name": name, "enabled": name in {"qc", "assembly", "report"}}
        for name in ("qc", "host_filter", "assembly", "viral_detection", "viral_quality")
    ] + [
        {"name": name, "enabled": name == "report"} for name in ("viral_catalog", "viral_abundance", "report")
    ]
    recipe = recipe_copy(tmp_path / "elsewhere", name="no-databases", resources=[], modules=modules)
    project = tmp_path / "study"
    result = init_project(project, "--recipe", str(recipe))
    assert result.returncode == 0, result.stderr
    config_dir = project / "configs/no-databases"
    assert yaml.safe_load((config_dir / "databases.yaml").read_text()) == {}
    for name in ("r1.fq", "r2.fq"):
        (project / name).write_text("@read\nACGT\n+\nIIII\n")
    (project / "samples.tsv").write_text(
        "sample\tread1\tread2\tcontigs\tviral_candidates\nS1\tr1.fq\tr2.fq\t\t\n"
    )
    if not shutil.which("snakemake"):
        pytest.skip("Snakemake is not installed")
    for command in ("check", "plan"):
        done = subprocess.run(
            [sys.executable, str(PIPELINE), command, "--config", str(config_dir / "config.yaml")],
            capture_output=True,
            text=True,
        )
        assert done.returncode == 0, (command, done.stdout + done.stderr)
    assert "results/assembly/S1/status.json" in done.stdout, done.stdout[-2000:]
