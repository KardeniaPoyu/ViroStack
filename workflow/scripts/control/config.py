"""Versioned project configuration shared by native Snakemake and the CLI.

Loading has no filesystem mutations and never searches for an implicit project.
Data paths resolve against project.root; config references against their owner.
"""

from __future__ import annotations

import copy
import csv
import importlib.util
import json
import re
from pathlib import Path

import yaml

from control.errors import ControlError
from control.modules import discover as _discover
from control.modules import environment_index, environment_path, rule_paths
from lib.abundance_bundle import check_external_policies
from lib.feature_products import declared_products, declared_requirements, external_product, name_ok
from lib.result_adapters import ABUNDANCE_METRICS, RESULT_ADAPTERS, TAXONOMY_POLICIES, bound_adapters

BUILTIN_MODULES = (
    "qc",
    "host_filter",
    "assembly",
    "viral_detection",
    "viral_quality",
    "viral_catalog",
    "viral_abundance",
    "viral_annotation",
    "mag_binning",
    "mag_quality",
    "mag_collection",
    "mag_catalog",
    "mag_abundance",
    "mag_annotation",
    "host_prediction",
    "gene_sharing",
    "functional_annotation",
    "microbial_profiles",
    "crispr",
    "defense",
    "microdiversity",
    "reference_annotation",
    "euk_rrna",
    "catalog_quality",
    "contamination_flags",
    "result_summary",
    "amg_evidence",
    "functional_summary",
    "mag_virus_integration",
    "reference_comparison",
    "marker_tree",
    "sample_summary",
    "viral_diversity",
    "crispr_host_prediction",
    "report",
)
# Modules added as directories under modules/ (control/modules.py), after the built-in ones.
DISCOVERED = _discover(Path(__file__).resolve().parents[3], BUILTIN_MODULES)
MODULES = BUILTIN_MODULES + tuple(module["name"] for module in DISCOVERED)
INPUTS = {"viral_catalog", "viral_candidates", "proteins", "gff", "mags"}
SAMPLE_MODULES = {
    "qc",
    "host_filter",
    "assembly",
    "viral_detection",
    "viral_quality",
    "viral_catalog",
    "viral_abundance",
    "mag_binning",
    "mag_abundance",
    "microbial_profiles",
    "crispr",
    "microdiversity",
    "euk_rrna",
}
SAMPLE_COLUMNS = {"sample", "read1", "read2", "contigs", "viral_candidates", "viral_candidates_provenance"}
BREADTH_POLICY = "breadth_filtered"
# viral_abundance.protocol since abundance policies (and default_policy) were introduced; a release before
# them recorded bwa_coverm_primary_strict and wrote CoverM primary at the unprefixed names.
BREADTH_PROTOCOL = "bwa_samtools_breadth_filtered"
COVERM_POLICIES = ("primary", "strict")
_COVERM_FILES = {
    "counts": "votu_counts_breadth_filtered.tsv",
    "tpm": "votu_tpm.tsv",
    "rpkm": "votu_rpkm.tsv",
    "mean_depth": "votu_mean_depth.tsv",
    "breadth": "votu_reference_breadth_fraction.tsv",
    "summary": "sample_mapping_summary.tsv",
    "status": "status.json",
}
# Product -> file name per abundance policy. Every policy writes its own subdirectory
# (abundance_folder); the default policy's tables are also copied to the unprefixed names.
ABUNDANCE_FILES = {
    BREADTH_POLICY: _COVERM_FILES | {"breadth": "votu_reference_breadth_percent.tsv"},
    "primary": _COVERM_FILES,
    "strict": _COVERM_FILES,
}
# Products of the default policy copied to results/viral_abundance/ itself (with a status.json that
# names the policy): the run's main abundance tables, under the policy's own file names.
DEFAULT_ABUNDANCE_COPIES = ("counts", "tpm", "rpkm", "mean_depth", "breadth", "summary")
# The four matrices result_summary joins into one long abundance table, from one set (audit V48).
SUMMARY_MATRICES = ABUNDANCE_METRICS
# A configuration written before defaults_contract was retired may still name it; it is ignored
# because each run records its materialised effective configuration (module defaults merged).
RETIRED_FIELDS = {"defaults_contract"}


class ConfigError(ControlError):
    """An actionable configuration or input-contract error."""


def abundance_policies(settings):
    """Policies a viral_abundance configuration computes; breadth_filtered is always one."""
    extra = settings["coverm_policies"]
    if not isinstance(extra, list) or any(name not in COVERM_POLICIES for name in extra):
        raise ConfigError(
            f"viral_abundance.coverm_policies may only list {list(COVERM_POLICIES)}", code="CFG015"
        )
    if len(set(extra)) != len(extra):
        raise ConfigError("viral_abundance.coverm_policies lists a policy twice", code="CFG015")
    return [BREADTH_POLICY] + extra


def abundance_default(settings):
    """The policy consumers read when they name none; it must be one the configuration computes."""
    policies = abundance_policies(settings)
    default = settings["default_policy"]
    if default not in policies:
        raise ConfigError(
            f"viral_abundance.default_policy {default!r} is not computed (computed: {policies}); "
            f"list it in viral_abundance.coverm_policies or choose a computed default_policy",
            code="CFG015",
        )
    return default


def abundance_folder(policy):
    """A policy's own subdirectory of results/viral_abundance/: breadth_filtered/ or coverm_<policy>/."""
    if policy == BREADTH_POLICY:
        return BREADTH_POLICY
    if policy in COVERM_POLICIES:
        return f"coverm_{policy}"
    raise ConfigError(f"Unknown viral_abundance policy {policy!r}", code="CFG015")


def abundance_file(settings, metric, policy=None):
    """A matrix's path relative to results/viral_abundance/; policy None means default_policy.

    The only rule that maps a policy to its files in a run of this release: every policy in its own
    subdirectory (abundance_folder). The workflow's consumers (Context.viral_abundance) read these;
    the unprefixed copies of the default policy (default_abundance_file) are for people and exports."""
    policies = abundance_policies(settings)
    policy = policy or abundance_default(settings)
    if policy not in policies:
        raise ConfigError(
            f"viral_abundance policy {policy!r} is not computed; computed: {policies}", code="CFG015"
        )
    if metric not in ABUNDANCE_FILES[policy]:
        raise ConfigError(f"Unknown abundance product {metric!r} for policy {policy}", code="CFG015")
    return f"{abundance_folder(policy)}/{ABUNDANCE_FILES[policy][metric]}"


def default_abundance_file(settings, metric):
    """The unprefixed copy of a default-policy product, relative to results/viral_abundance/ (B4-D5).

    The file keeps the policy's own name (the breadth table is ..._percent for breadth_filtered,
    ..._fraction for CoverM); ``status`` is the record that names the policy the copies came from."""
    policy = abundance_default(settings)
    if metric != "status" and metric not in DEFAULT_ABUNDANCE_COPIES:
        raise ConfigError(f"{metric!r} is not copied to the unprefixed abundance names", code="CFG015")
    return ABUNDANCE_FILES[policy][metric]


def abundance_layout_split(folder):
    """True when a run's results/viral_abundance/ has one subdirectory per policy (B4-D5 on).

    Runs of earlier releases kept breadth_filtered at the unprefixed names and had no breadth_filtered/
    subdirectory; their unprefixed status.json is breadth_filtered's own record. From B4-D5 on, the
    unprefixed status.json is the record of the default-policy copies and names ``default_policy``."""
    folder = Path(folder)
    if (folder / BREADTH_POLICY).is_dir():
        return True
    try:
        record = json.loads((folder / "status.json").read_text())
    except (OSError, ValueError):
        return False
    return isinstance(record, dict) and "default_policy" in record


def recorded_policy_file(run, policy, metric):
    """Path of one policy's ``metric`` in a finished run, whichever release wrote it.

    A CoverM policy is under coverm_<policy>/ in every release. breadth_filtered is under
    breadth_filtered/ in a run with per-policy subdirectories (abundance_layout_split) and at the
    unprefixed names in a run of an earlier release."""
    if policy not in ABUNDANCE_FILES:
        raise ValueError(f"unknown viral_abundance policy {policy!r}")
    if metric not in ABUNDANCE_FILES[policy]:
        raise ValueError(f"unknown abundance product {metric!r} for policy {policy}")
    folder = Path(run) / "results/viral_abundance"
    name = ABUNDANCE_FILES[policy][metric]
    if policy == BREADTH_POLICY and not abundance_layout_split(folder):
        return folder / name
    return folder / abundance_folder(policy) / name


def recorded_default_policy(effective):
    """The default abundance policy a finished run's consumers read, from its recorded configuration.

    ``effective`` is the run's recorded effective configuration (``provenance/attempts/ID/
    effective-config.json``), so the answer is the run's own policy, not today's template. A run
    whose configuration names no ``default_policy`` is read as breadth_filtered (decision B4-D5: its
    default at the time), unless the configuration itself contradicts that: a recorded protocol other
    than the breadth_filtered one (bwa_coverm_primary_strict, a release before abundance policies, wrote
    CoverM primary at the unprefixed names). ValueError with the reason when the record cannot say: no
    configuration, viral_abundance not enabled, or such a protocol."""
    if not isinstance(effective, dict):
        raise ValueError("the run records no effective configuration")
    module = (effective.get("modules") or {}).get("viral_abundance") or {}
    if not module.get("enabled"):
        raise ValueError("viral_abundance is not enabled in the run's recorded configuration")
    settings = module.get("parameters") or {}
    if "default_policy" not in settings:
        protocol = settings.get("protocol", BREADTH_PROTOCOL)
        if protocol != BREADTH_PROTOCOL:
            raise ValueError(
                "the run's recorded configuration names no viral_abundance.default_policy and records "
                f"protocol {protocol!r} (a release before abundance policies, whose unprefixed matrices are "
                "CoverM's), so it is not read as breadth_filtered"
            )
        return BREADTH_POLICY
    policy = settings["default_policy"]
    if policy not in ABUNDANCE_FILES:
        raise ValueError(f"the run's recorded viral_abundance.default_policy {policy!r} is not a policy")
    return policy


def recorded_abundance(effective, run, metric, policy=None):
    """(policy, path) of the matrix a finished run's consumers read for ``metric``.

    Policy None is the run's recorded default (recorded_default_policy: breadth_filtered when the
    configuration names none); the path is that policy's own file (recorded_policy_file), so a run of
    an earlier release, whose unprefixed files were always breadth_filtered, is read correctly too."""
    policy = policy or recorded_default_policy(effective)
    return policy, recorded_policy_file(run, policy, metric)


class AbundanceProducer:
    """The run whose ``results/viral_abundance`` holds a finished run's abundance set.

    A run that computed viral_abundance is its own producer. A run made by ``extend --from-run`` that
    reused viral_abundance (the module is off in it and its consumers are bound to the source run's
    matrices) has the source run as producer: ``run`` and ``effective`` are the source run and the
    configuration of the attempt the reuse record names, so its recorded default policy is the one
    ``config/reuse.yaml`` bound to the consumers. ``record`` is the extended run's reuse record."""

    def __init__(self, run, effective, record=None):
        self.run = Path(run)
        self.effective = effective
        self.record = record

    @property
    def reused(self):
        return self.record is not None

    def parameters(self):
        """The recorded viral_abundance settings of the run that computed the matrices."""
        return ((self.effective.get("modules") or {}).get("viral_abundance") or {}).get("parameters") or {}

    def bound(self):
        """Paths of the viral_abundance products the extended run bound (empty for a run's own set)."""
        if not self.reused:
            return set()
        return {
            str(entry["path"]) for entry in self.record["entries"] if entry["module"] == "viral_abundance"
        }


def reuses_abundance(effective):
    """True when a run's recorded configuration reuses viral_abundance of another run (its reuse record)."""
    record = effective.get("reuse") if isinstance(effective, dict) else None
    entries = record.get("entries") if isinstance(record, dict) else None
    return any(
        isinstance(entry, dict) and entry.get("module") == "viral_abundance" for entry in entries or ()
    )


def abundance_producer(effective, run):
    """AbundanceProducer of a finished run from its recorded effective configuration.

    ValueError with the reason when the run has no abundance set: no configuration, viral_abundance
    neither enabled nor reused, or a reused source run whose recorded configuration cannot be read."""
    if not isinstance(effective, dict):
        raise ValueError("the run records no effective configuration")
    module = (effective.get("modules") or {}).get("viral_abundance") or {}
    if module.get("enabled"):
        return AbundanceProducer(run, effective)
    if not reuses_abundance(effective):
        raise ValueError("viral_abundance is not enabled in the run's recorded configuration")
    record = effective["reuse"]
    source = Path(str(record.get("source_run")))
    path = source / "provenance/attempts" / str(record.get("source_attempt")) / "effective-config.json"
    try:
        recorded = json.loads(path.read_text())
    except (OSError, ValueError) as exc:
        raise ValueError(
            f"viral_abundance is reused from run {source}, whose recorded configuration cannot be read: {exc}"
        ) from None
    if not isinstance(recorded, dict):
        raise ValueError(
            f"viral_abundance is reused from run {source}, whose recorded configuration is not a mapping"
        )
    return AbundanceProducer(source, recorded, record)


def run_abundance(effective, run, metric, policy=None):
    """(policy, path) of the matrix a finished run's consumers read, also when the run reused it.

    recorded_abundance on the run's own viral_abundance, or on the source run's when the run was made
    by ``extend --from-run`` with viral_abundance reused (abundance_producer)."""
    producer = abundance_producer(effective, run)
    return recorded_abundance(producer.effective, producer.run, metric, policy)


def rule_files(repo, entries):
    """The Snakefile's rule files in order (control.modules.rule_paths), or CFG017."""
    try:
        return rule_paths(Path(repo), tuple(entries), BUILTIN_MODULES)
    except ValueError as exc:
        raise ConfigError(str(exc), code="CFG017") from exc


def read_yaml(path):
    path = Path(path)
    try:
        value = yaml.safe_load(path.read_text())
    except (OSError, yaml.YAMLError) as exc:
        raise ConfigError(f"Cannot read configuration {path}: {exc}", code="CFG001") from exc
    if not isinstance(value, dict):
        raise ConfigError(f"Expected a YAML mapping in {path}", code="CFG001")
    return value


def load_module_defaults(repo):
    """The module templates of this checkout: the only source of default values."""
    repo = Path(repo)
    defaults = {}
    for name in MODULES:
        template = repo / "config/modules" / f"{name}.yaml"
        if name not in BUILTIN_MODULES:
            template = repo / "modules" / name / "config.yaml"
        if not template.is_file():
            raise ConfigError(f"Missing module defaults template: {template}", code="CFG002")
        defaults[name] = read_yaml(template)
    return defaults


# Accepted from 9.23.1 (the version of the recorded real-tool runs); workflow/envs/controller.yaml installs
# 9.27.1 and CI also runs the newest 9.x release.
MIN_SNAKEMAKE = (9, 23, 1)


def check_controller_version(installed=None):
    """Accept a final Snakemake 9 release from 9.23.1 on; Snakemake 10 may change the APIs used here."""
    from importlib.metadata import version

    installed = installed if installed is not None else version("snakemake")
    parts = installed.split(".")
    numeric = len(parts) == 3 and all(part.isdigit() for part in parts)
    release = tuple(int(part) for part in parts) if numeric else None
    if release is None or release[0] != 9 or release < MIN_SNAKEMAKE:
        raise ConfigError(
            f"Snakemake 9 from 9.23.1 on is required (a final release); detected {installed}", code="CFG003"
        )


def require_explicit_config(effective, source):
    """Reject command-line overrides: only the named configuration is authoritative."""
    declared = read_yaml(source)

    def same(left, right):
        if type(left) is not type(right):
            return False
        if isinstance(left, dict):
            return left.keys() == right.keys() and all(same(left[key], right[key]) for key in left)
        if isinstance(left, list):
            return len(left) == len(right) and all(same(a, b) for a, b in zip(left, right))
        return left == right

    if not same(effective, declared):
        raise ConfigError(
            "Snakemake config overrides are not supported; edit the explicit config file and create a new snapshot",
            code="CFG004",
        )


def keys(value, allowed, label):
    if not isinstance(value, dict):
        raise ConfigError(f"{label} must be a mapping", code="CFG005")
    unexpected = set(value) - set(allowed)
    if unexpected:
        raise ConfigError(f"Unknown {label} field(s): {', '.join(sorted(unexpected))}", code="CFG005")


def resolve(value, base):
    if not isinstance(value, str) or not value.strip():
        raise ConfigError("A nonempty path string is required", code="CFG006")
    path = Path(value).expanduser()
    return (path if path.is_absolute() else Path(base) / path).resolve()


def merge_settings(defaults, override, label):
    """Merge explicitly supplied settings, rejecting misspelled template fields."""
    if not isinstance(override, dict):
        raise ConfigError(f"{label} must be a mapping", code="CFG005")
    result = copy.deepcopy(defaults)
    for name, value in override.items():
        if name not in defaults:
            raise ConfigError(f"Unknown {label}.{name}; see the module configuration template", code="CFG005")
        original = defaults[name]
        if isinstance(original, dict):
            # Mapping keys come from the declared template, including an empty template.
            result[name] = merge_settings(original, value, f"{label}.{name}")
        else:
            if original is not None:
                valid = (
                    type(value) is int
                    if type(original) is int
                    else type(value) in (int, float)
                    if type(original) is float
                    else isinstance(value, type(original))
                )
                if isinstance(original, bool):
                    valid = isinstance(value, bool)
                if not valid:
                    raise ConfigError(f"{label}.{name} has an invalid type", code="CFG006")
            result[name] = copy.deepcopy(value)
    return result


REUSE_KEYS = {
    "schema_version",
    "source_run",
    "source_run_identity",
    "source_attempt",
    "source_release",
    "entries",
    "not_reused",
    "modules_disabled",
}
REUSE_ENTRY_KEYS = {"module", "product", "relative_path", "path", "sha256", "bytes", "binds"}


def load_reuse_record(value, base, sources):
    """The reuse record of an extended run: a path to its JSON file or the same mapping inline."""
    if isinstance(value, str):
        file = resolve(value, base)
        sources.append(file)
        try:
            value = json.loads(file.read_text())
        except (OSError, ValueError) as exc:
            raise ConfigError(f"Cannot read reuse record {file}: {exc}", code="REU010") from exc
    value = (
        {key: item for key, item in value.items() if key != "created"} if isinstance(value, dict) else value
    )
    keys(value, REUSE_KEYS, "reuse")
    if value.get("schema_version") != 1 or not isinstance(value.get("entries"), list):
        raise ConfigError("reuse record needs schema_version 1 and an entries list", code="REU010")
    for entry in value["entries"]:
        keys(entry, REUSE_ENTRY_KEYS, "reuse entry")
        if not entry.get("sha256") or not entry.get("path"):
            raise ConfigError("every reuse entry needs a path and sha256", code="REU010")
    return value


# mag_annotation.annotated_set: which representative MAGs get proteins predicted and annotated.
ANNOTATED_SETS = ("hq_marker_candidate", "all_representatives")


class Context:
    def __init__(self, raw, source, repo):
        self.repo = Path(repo).resolve()
        self.source = Path(source).resolve()
        self.config_sources = [self.source]
        keys(
            raw,
            {
                "schema_version",
                "project",
                "assay",
                "samples",
                "run",
                "modules",
                "inputs",
                "databases",
                "reuse",
            }
            | RETIRED_FIELDS,
            "config",
        )
        if type(raw.get("schema_version")) is not int or raw["schema_version"] != 1:
            raise ConfigError(
                "schema_version must be 1; this release reads only version-1 configurations", code="CFG007"
            )
        self.notices = [
            f"NOTICE: {name} in {self.source} is no longer used and was ignored; "
            "the run records its effective configuration instead. You may delete the line."
            for name in sorted(RETIRED_FIELDS & set(raw))
        ]
        module_defaults = load_module_defaults(self.repo)
        keys(raw.get("project"), {"id", "root"}, "project")
        self.project = resolve(raw["project"].get("root"), self.source.parent)
        project_id = raw["project"].get("id")
        if not isinstance(project_id, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", project_id):
            raise ConfigError("project.id must be a safe nonempty identifier", code="CFG006")
        if raw.get("assay") not in {"metagenome", "virome"}:
            raise ConfigError("assay must be metagenome or virome", code="CFG006")
        keys(raw.get("run"), {"directory"}, "run")
        self.run = resolve(raw["run"].get("directory"), self.project)
        if self.run == self.project or self.run == self.repo or self.repo in self.run.parents:
            raise ConfigError(
                "run.directory must be separate from the project root and source repository", code="CFG010"
            )
        if self.run in self.source.parents:
            raise ConfigError("Editable config must be outside the run directory", code="CFG010")
        self.targets = []
        self.requirements = []
        self.input_paths = set()
        self.sample_rows = {}
        self._modules = {}
        self._inputs = raw.get("inputs") or {}
        keys(self._inputs, INPUTS, "inputs")
        self._inputs = {k: self._external(v) for k, v in self._inputs.items() if v}
        samples_path = None
        if raw.get("samples") is not None:
            samples_path = resolve(raw["samples"], self.project)
            self.input_paths.add(samples_path)
            try:
                with samples_path.open(newline="") as handle:
                    reader = csv.DictReader(handle, delimiter="\t")
                    if not reader.fieldnames or "sample" not in reader.fieldnames:
                        raise ConfigError("samples table requires a sample column", code="CFG011")
                    if len(reader.fieldnames) != len(set(reader.fieldnames)):
                        raise ConfigError("samples table has duplicate column names", code="CFG011")
                    for row in reader:
                        if None in row:
                            raise ConfigError("samples table row has extra fields", code="CFG011")
                        name = row.get("sample", "").strip()
                        if not name or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name):
                            raise ConfigError(f"Unsafe or empty sample ID: {name!r}", code="CFG011")
                        if name in self.sample_rows:
                            raise ConfigError(f"Duplicate sample ID: {name}", code="CFG011")
                        normalized = {key: (value or "").strip() for key, value in row.items()}
                        for key in SAMPLE_COLUMNS - {"sample"}:
                            if normalized.get(key):
                                normalized[key] = self._external(normalized[key])
                        self.sample_rows[name] = normalized
            except OSError as exc:
                raise ConfigError(f"Cannot read samples table {samples_path}: {exc}", code="CFG011") from exc
        self.samples = list(self.sample_rows)
        choices = raw.get("modules") or {}
        keys(choices, MODULES, "modules")
        for name in MODULES:
            entry = choices.get(name, {"enabled": False})
            keys(entry, {"enabled", "config", "parameters"}, f"modules.{name}")
            if type(entry.get("enabled", False)) is not bool:
                raise ConfigError(f"modules.{name}.enabled must be true or false", code="CFG006")
            if "config" in entry and "parameters" in entry:
                raise ConfigError(f"modules.{name}: choose config or parameters, not both", code="CFG006")
            defaults = module_defaults[name]
            settings = entry.get("parameters", {})
            if entry.get("config"):
                file = resolve(entry["config"], self.source.parent)
                self.config_sources.append(file)
                settings = read_yaml(file)
            self._modules[name] = {
                "enabled": entry.get("enabled", False),
                "parameters": merge_settings(defaults, settings, f"modules.{name}"),
            }
        self._contributed = {module["name"]: module for module in _discover(self.repo, BUILTIN_MODULES)}
        try:
            self._product_needs = {
                name: declared_requirements(module)
                for name, module in self._contributed.items()
                if name in self._modules and self.enabled(name)
            }
        except ValueError as exc:
            raise ConfigError(str(exc), code="CFG006") from exc
        annotated = self._modules["mag_annotation"]["parameters"].get("annotated_set")
        if annotated not in ANNOTATED_SETS:
            raise ConfigError(
                f"modules.mag_annotation.annotated_set must be one of {', '.join(ANNOTATED_SETS)} "
                f"(got {annotated!r})",
                code="CFG006",
            )
        if not self.samples:
            needing_samples = sorted(
                {name for name in SAMPLE_MODULES if self.enabled(name)}
                | {name for name, needs in self._product_needs.items() if "sample_assembly" in needs}
            )
            if needing_samples:
                raise ConfigError(
                    "These enabled modules require at least one sample: " + ", ".join(needing_samples),
                    code="CFG012",
                )
        catalog = self._modules["viral_catalog"]
        if (
            catalog["enabled"]
            and catalog["parameters"].get("anicalc_script")
            and catalog["parameters"].get("ani_method") == "unique_columns"
        ):
            # Owner decision B4-D16 (10): a warning, not an error; the rule neither reads nor snapshots it.
            self.notices.append(
                "WARNING: modules.viral_catalog.parameters.anicalc_script is set, but ani_method is "
                "unique_columns: the script is ignored (it runs only with ani_method: checkv_anicalc)."
            )
        if raw["assay"] == "virome" and any(self.enabled(x) for x in ("mag_binning", "microbial_profiles")):
            raise ConfigError(
                "MAG construction/community profiling require assay: metagenome; do not infer community representation from enriched viromes",
                code="CFG013",
            )
        self.databases = {}
        # Names a selected tool asked for without a configured path, in the order asked (db()).
        self.missing_databases = []
        if raw.get("databases"):
            file = resolve(raw["databases"], self.source.parent)
            self.config_sources.append(file)
            database_data = read_yaml(file)
            for name, entry in database_data.items():
                keys(entry, {"path", "version", "manifest"}, f"databases.{name}")
                if not entry.get("path"):
                    continue
                self.databases[name] = {**entry, "path": self._external(entry["path"])}
                if entry.get("manifest"):
                    self.databases[name]["manifest"] = self._external(entry["manifest"])
        self.reuse = None
        if raw.get("reuse"):
            self.reuse = load_reuse_record(raw["reuse"], self.source.parent, self.config_sources)
        self.config = {
            "schema_version": 1,
            "project": {"id": project_id, "root": str(self.project)},
            "assay": raw["assay"],
            "samples": str(samples_path) if samples_path is not None else None,
            "run": {"directory": str(self.run)},
            "inputs": self._inputs,
            "databases": self.databases,
            "modules": self._modules,
        }
        if self.reuse is not None:
            self.config["reuse"] = self.reuse
        requirements = {kind for needs in self._product_needs.values() for kind in needs}
        if "viral_catalog" in requirements:
            self.input_product("viral_catalog")
        if "sample_assembly" in requirements:
            for sample in self.samples:
                self.input_product("sample_assembly", sample)
        self._summary_features = (
            self._collect_summary_feature_inputs() if self.enabled("result_summary") else ({}, [])
        )

    def _external(self, value):
        path = resolve(value, self.project)
        if path == self.run or self.run in path.parents:
            raise ConfigError(f"External input cannot be inside this run: {path}", code="CFG010")
        return str(path)

    def enabled(self, name):
        if name not in self._modules:
            raise ConfigError(f"Unknown module {name}", code="CFG014")
        return self._modules[name]["enabled"]

    def module(self, name):
        return copy.deepcopy(self._modules[name]["parameters"])

    def chunk_count(self, module, step):
        """How many chunks ``step`` of ``module`` is split into: ``chunks.STEP`` of its template (default 1,
        operational). 1 means the module's unsplit rule; see ``workflow/scripts/lib/chunks.py``."""
        chunks = self._modules[module]["parameters"].get("chunks")
        if not isinstance(chunks, dict) or step not in chunks:
            raise ConfigError(
                f"modules.{module}.parameters.chunks.{step} is not in the module template", code="CFG005"
            )
        count = chunks[step]
        if isinstance(count, bool) or not isinstance(count, int) or count < 1:
            raise ConfigError(
                f"modules.{module}.parameters.chunks.{step} must be a positive integer", code="CFG006"
            )
        return count

    def result(self, module, *parts):
        return str(self.run.joinpath("results", module, *parts))

    def work(self, module, *parts):
        return str(self.run.joinpath("work", module, *parts))

    def log(self, module, *parts):
        return str(self.run.joinpath("logs", module, *parts))

    def script(self, relative):
        return str(self.repo / "workflow/scripts" / relative)

    def _require(self, kind, name, path):
        item = {"kind": kind, "name": name, "path": str(path)}
        if item not in self.requirements:
            self.requirements.append(item)
        return str(path)

    def env(self, name):
        # workflow/envs or a module directory's envs/ (control.modules); read once per context.
        if getattr(self, "_environments", None) is None:
            try:
                self._environments = environment_index(self.repo)
            except ValueError as exc:
                raise ConfigError(str(exc), code="ENV004") from exc
        return self._require("environment", name, environment_path(self.repo, name, self._environments))

    def data_path(self, value):
        path = self._external(value)
        self.input_paths.add(Path(path))
        return path

    def db(self, name):
        # A missing database is collected rather than raised, so the Snakefile can name every one the
        # selected modules need in a single RES001 (missing_database_error) once all modules are read.
        if name not in self.databases:
            if name not in self.missing_databases:
                self.missing_databases.append(name)
            return f"<databases.{name}.path is not set>"
        return self._require("database", name, self.databases[name]["path"])

    def missing_database_error(self):
        """RES001 naming every database a selected tool asked for, or None."""
        if not self.missing_databases:
            return None
        return ConfigError(
            "\n".join(
                f"databases.{name}.path is required by a selected tool" for name in self.missing_databases
            ),
            code="RES001",
        )

    require_db = db

    def reads(self, sample, before=None):
        if self.enabled("host_filter") and before not in {"qc", "host_filter"}:
            return tuple(self.result("host_filter", sample, f"reads_{i}.fq.gz") for i in (1, 2))
        if self.enabled("qc") and before != "qc":
            return tuple(self.result("qc", sample, f"reads_{i}.fq.gz") for i in (1, 2))
        row = self.sample_rows[sample]
        if not row.get("read1") or not row.get("read2"):
            raise ConfigError(
                f"sample {sample}: paired read1/read2 are required for the selected module", code="CFG015"
            )
        return tuple(self.data_path(row[key]) for key in ("read1", "read2"))

    def contigs(self, sample):
        if self.enabled("assembly"):
            return self.result("assembly", sample, "contigs.fna")
        path = self.sample_rows[sample].get("contigs")
        if not path:
            raise ConfigError(f"sample {sample}: provide contigs or enable assembly", code="CFG015")
        return self.data_path(path)

    def input_product(self, kind, sample=None):
        """Resolve a declared product through the existing native or explicit import routes."""
        if kind == "viral_catalog" and sample is None:
            return self.catalog()
        if kind == "sample_assembly" and sample in self.sample_rows:
            return self.contigs(sample)
        raise ConfigError(f"Unknown requested product or missing sample for {kind!r}", code="CFG015")

    def crispr_array_imports(self):
        """Declare a receipt and all archived MinCED files for the selected samples."""
        from lib.crispr_arrays import array_paths, read_array_manifest

        settings = self.module("crispr")
        if not settings["import_arrays"]:
            return None, {}
        manifest = self.data_path(settings["import_arrays"])
        if not Path(manifest).is_file():
            raise ConfigError(f"Missing CRISPR array manifest: {manifest}", code="CFG015")
        try:
            records = read_array_manifest(manifest)
        except (OSError, ValueError) as exc:
            raise ConfigError(str(exc), code="CFG006") from exc
        missing = sorted(set(self.samples) - records.keys())
        if missing:
            raise ConfigError(f"CRISPR array manifest lacks samples: {', '.join(missing)}", code="CFG015")
        inputs = {}
        for sample in self.samples:
            if records[sample]["min_repeats"] != settings["min_repeats"]:
                raise ConfigError(f"CRISPR archive min_repeats differs for {sample}", code="CFG006")
            inputs[sample] = {
                role: self.data_path(str(path))
                for role, path in array_paths(manifest, records[sample]).items()
            }
        return manifest, inputs

    def genomad_candidate_imports(self):
        """Resolve receipt and FASTA paths for explicitly imported whole-contig calls."""
        from lib.candidate_import import candidate_path, read_candidate_import

        setting = self.module("viral_detection")["genomad_candidate_import"]
        if not setting:
            return None, {}
        manifest = self.data_path(setting)
        try:
            entries = read_candidate_import(manifest)["samples"]
        except (OSError, ValueError) as exc:
            raise ConfigError(str(exc), code="CFG006") from exc
        missing = sorted(set(self.samples) - entries.keys())
        if missing:
            raise ConfigError(f"geNomad candidate import lacks samples: {', '.join(missing)}", code="CFG015")
        return manifest, {
            sample: self.data_path(str(candidate_path(manifest, entries[sample]))) for sample in self.samples
        }

    def candidates(self, sample):
        if self.enabled("viral_detection"):
            return self.result("viral_detection", sample, "candidates.fna")
        path = self.sample_rows[sample].get("viral_candidates") or self._inputs.get("viral_candidates")
        if not path:
            raise ConfigError(
                f"sample {sample}: provide viral_candidates or enable viral_detection", code="CFG015"
            )
        return self.data_path(path)

    def candidate_provenance(self, sample):
        """Selected caller support for viral_quality. Only the imported opt-in reads external evidence."""
        imported = self.module("viral_quality")["use_imported_candidate_support"]
        if self.enabled("viral_detection"):
            if imported:
                raise ConfigError(
                    "Imported candidate support requires viral_detection to be disabled", code="CFG015"
                )
            return self.result("viral_detection", sample, "sources.tsv")
        if not imported:
            return None
        path = self.sample_rows[sample].get("viral_candidates_provenance")
        if not path:
            raise ConfigError(
                f"sample {sample}: imported candidate support requires viral_candidates_provenance",
                code="CFG015",
            )
        return self.data_path(path)

    def candidate_fallback_samples(self):
        """Samples whose ``candidates`` is inputs.viral_candidates, in sample order (audit V50).

        That file names no sample, so it is not any one sample's candidates: viral_catalog collects it once,
        without a sample, and viral_quality refuses it (``per_sample_candidates``).
        """
        if self.enabled("viral_detection") or not self._inputs.get("viral_candidates"):
            return []
        return [s for s in self.samples if not self.sample_rows[s].get("viral_candidates")]

    def per_sample_candidates(self, module):
        """CFG015 when a sample would judge inputs.viral_candidates as its own candidates (audit V50)."""
        fallback = self.candidate_fallback_samples()
        if fallback:
            raise ConfigError(
                f"samples {', '.join(fallback)}: {module} judges each sample's own candidates, but "
                "inputs.viral_candidates names no sample, so it cannot stand for theirs. Fill their "
                "viral_candidates column in the samples table (a merged FASTA of unknown samples gets a "
                "samples-table row of its own) and leave inputs.viral_candidates empty, enable viral_detection, "
                f"or disable {module} so that viral_catalog collects inputs.viral_candidates once, without a sample",
                code="CFG015",
            )

    def imported_membership(self, members, clusters):
        """CFG021 when imported clusters and members break the vOTU membership rules (audit V54).

        Checked once both files exist; the summary applies the same rules when it reads them. The summary
        reads a member by `joint_id` and its sample from `sample_id` (or `sample`): a manifest with other
        column names (an import layout may name its own) is refused here too, not left to fail in the
        summary job or to count no source sample.
        """
        if not (Path(members).is_file() and Path(clusters).is_file()):
            return
        message = imported_membership_error(members, clusters)
        if message:
            raise ConfigError(message, code="CFG021")

    def catalog(self):
        if self.enabled("viral_catalog"):
            return self.result("viral_catalog", "representatives.fna")
        path = self._inputs.get("viral_catalog")
        if not path:
            raise ConfigError("Provide inputs.viral_catalog or enable viral_catalog", code="CFG015")
        return self.data_path(path)

    def dramv_native(self):
        """DRAM-v table before flag correction: one explicit import, else the enabled producer, else None.

        An import counts only where something reads it: its module is enabled and, for a key that belongs
        to one feature of the module, that feature is on (functional_summary.mge.enabled,
        result_summary.extensions.amg_context). A path left under a disabled feature takes no part in
        the choice; otherwise it would replace the run's own DRAM-v for every consumer (audit V49).
        """
        keys = (
            ("amg_evidence", None, ("annotations",)),
            ("result_summary", None, ("imports", "dramv")),
            ("result_summary", ("extensions", "amg_context"), ("extensions", "dramv_annotations")),
            ("functional_summary", ("mge", "enabled"), ("mge", "annotations")),
            ("contamination_flags", None, ("dramv_annotations",)),
        )
        imported = set()
        for module, feature, path in keys:
            if not self.enabled(module):
                continue
            if feature and not self.module(module)[feature[0]][feature[1]]:
                continue
            value = self.module(module)
            for key in path:
                value = value.get(key) if isinstance(value, dict) else None
            if value:
                imported.add(self.data_path(value))
        if len(imported) > 1:
            raise ConfigError(
                "DRAM-v annotation imports name different files; supply one table", code="CFG016"
            )
        if imported:
            return imported.pop()
        if self.enabled("viral_annotation") and self.module("viral_annotation")["tools"]["dramv"]:
            return self.result("viral_annotation", "dramv", "native.tsv")
        return None

    def dramv_annotations(self):
        """Flag-corrected DRAM-v annotations: the only DRAM-v table downstream rules may read."""
        native = self.dramv_native()
        if native is None:
            raise ConfigError(
                "Select DRAM-v in viral_annotation or import one DRAM-v annotation table", code="CFG016"
            )
        if native == self.result("viral_annotation", "dramv", "native.tsv"):
            return self.result("viral_annotation", "dramv", "annotations.tsv")
        return self.work("dramv_import", "annotations.tsv")

    def viral_abundance_policies(self):
        """Policies the enabled viral_abundance module computes; breadth_filtered is always one."""
        return abundance_policies(self.module("viral_abundance"))

    def viral_abundance_default(self):
        """The policy consumers read when they name none; it must be one the module computes."""
        return abundance_default(self.module("viral_abundance"))

    def viral_abundance(self, metric, policy=None):
        """The only way a consumer finds an abundance matrix; policy None means default_policy."""
        if not self.enabled("viral_abundance"):
            raise ConfigError("viral_abundance is not enabled; provide the matrix explicitly", code="CFG015")
        return self.result(
            "viral_abundance", *abundance_file(self.module("viral_abundance"), metric, policy).split("/")
        )

    def summary_adapters(self, sources):
        """Validate the opt-in readers and taxonomy policy before a result-summary job is planned."""
        settings = self.module("result_summary")
        names = settings["table_adapters"]
        if any(not isinstance(name, str) or name not in RESULT_ADAPTERS for name in names) or len(
            names
        ) != len(set(names)):
            raise ConfigError(
                f"result_summary.table_adapters requires distinct names from {', '.join(RESULT_ADAPTERS)}",
                code="CFG006",
            )
        if settings["taxonomy_policy"] not in TAXONOMY_POLICIES:
            raise ConfigError(
                f"result_summary.taxonomy_policy must be one of {', '.join(TAXONOMY_POLICIES)}", code="CFG006"
            )
        try:
            return bound_adapters(names, sources)
        except ValueError as exc:
            raise ConfigError(str(exc), code="CFG006") from exc

    def summary_feature_inputs(self):
        return self._summary_features

    def _collect_summary_feature_inputs(self):
        """Select declared module products or explicit imports with the same feature contract."""
        settings = self.module("result_summary")
        names = settings["feature_products"]
        imports = settings["feature_imports"]
        for values in (names, imports):
            if not isinstance(values, list) or any(not isinstance(v, str) or not v.strip() for v in values):
                raise ConfigError("Summary feature options require lists of nonempty strings", code="CFG006")
            if len(set(values)) != len(values):
                raise ConfigError("Summary feature options cannot list a source twice", code="CFG006")
        selected, manifests = {}, []
        try:
            for item in names:
                module, _, product = item.partition(".")
                if (
                    not name_ok(module)
                    or not name_ok(product)
                    or module == "import"
                    or module not in self._contributed
                ):
                    raise ValueError(f"Unknown contributed product {item!r}; use MODULE.PRODUCT")
                contract = declared_products(self._contributed[module])
                if product not in contract:
                    raise ValueError(f"{item}: product is not declared in module.yaml")
                spec = contract[product]
                if self.enabled(module):
                    paths = {key: self.result(module, spec[key]) for key in ("table", "status")}
                else:
                    from control.reuse_source import reused_feature_paths

                    paths = {
                        key: self.data_path(path)
                        for key, path in reused_feature_paths(self.reuse, module, product, spec).items()
                    }
                selected[item] = {**spec, **paths}
            for entry in imports:
                manifest = self.data_path(entry)
                name, spec = external_product(manifest)
                if name in selected:
                    raise ValueError(f"Duplicate imported feature source {name}")
                manifests.append(manifest)
                selected[name] = {**spec, **{key: self.data_path(spec[key]) for key in ("table", "status")}}
        except (OSError, ValueError) as exc:
            raise ConfigError(str(exc), code="CFG006") from exc
        return selected, manifests

    def summary_abundance_markers(self, inputs, imported):
        """Choose and declare provenance files the named abundance adapter will read."""
        if not imported:
            return self.viral_abundance("status"), {}
        from lib.abundance_bundle import check_external_abundance_origins, external_abundance_markers

        matrices = {metric: inputs[metric] for metric in SUMMARY_MATRICES}
        try:
            check_external_abundance_origins(matrices)
            markers = external_abundance_markers(matrices)
        except ValueError as exc:
            raise ConfigError(str(exc), code="CFG022") from exc
        return None, {folder: self.data_path(path) for folder, path in markers.items()}

    def summary_abundance(self, imports):
        """The matrices of result_summary's long abundance table: one set, never a mix (audit V48).

        All four of ``imports`` (counts, tpm, rpkm, mean_depth) when the configuration imports them; with
        none imported, all four of viral_abundance's default policy when it is enabled; otherwise none.
        Importing some of the four would put one set's values beside another's in each abundance.tsv row
        (the imported TPM next to the run's own counts, RPKM and depth): CFG022.
        """
        named = [name for name in SUMMARY_MATRICES if imports.get(name)]
        if named and len(named) < len(SUMMARY_MATRICES):
            missing = [name for name in SUMMARY_MATRICES if name not in named]
            rest = (
                f"viral_abundance's {self.viral_abundance_default()} matrices"
                if self.enabled("viral_abundance")
                else "nothing"
            )
            raise ConfigError(
                f"result_summary.imports sets {', '.join(named)} but not {', '.join(missing)}: one "
                f"abundance.tsv row would join the imported {named[0]} with {rest} for the rest. Import all "
                "four of one abundance set, or none",
                code="CFG022",
            )
        if named:
            paths = {name: self.data_path(imports[name]) for name in SUMMARY_MATRICES}
            try:
                check_external_policies(paths)
            except ValueError as exc:
                raise ConfigError(str(exc), code="CFG022") from exc
            return paths
        if self.enabled("viral_abundance"):
            return {name: self.viral_abundance(name) for name in SUMMARY_MATRICES}
        return {}

    def viral_abundance_copies(self):
        """Products of the default policy copied to the unprefixed names (B4-D5)."""
        return DEFAULT_ABUNDANCE_COPIES

    def viral_abundance_copy(self, metric):
        """The unprefixed copy of a default-policy product (B4-D5); consumers read viral_abundance()."""
        if not self.enabled("viral_abundance"):
            raise ConfigError("viral_abundance is not enabled", code="CFG015")
        return self.result("viral_abundance", default_abundance_file(self.module("viral_abundance"), metric))

    def viral_coverm_pattern(self, metric):
        """Rule-output pattern with a {policy} wildcard for the optional CoverM policies."""
        return self.result("viral_abundance", "coverm_{policy}", ABUNDANCE_FILES["primary"][metric])

    def amg_abundance(self):
        """(TPM matrix, policy) amg_evidence reads: amg_evidence.abundance (policy ``explicit``), else
        the viral_abundance matrix of default_policy. Every AMG deliverable takes detection, positive
        samples and maximum TPM from this matrix and names the policy (decision B4-D6, audit V30)."""
        explicit = self.module("amg_evidence")["abundance"]
        if explicit:
            return self.data_path(explicit), "explicit"
        if self.enabled("viral_abundance"):
            return self.viral_abundance("tpm"), self.viral_abundance_default()
        raise ConfigError(
            "amg_evidence needs viral_abundance or an explicit amg_evidence.abundance TPM matrix",
            code="CFG015",
        )

    def amg_summary_abundance(self, summary_tpm):
        """The policy of the abundance result_summary's AMG tables share with amg_evidence (B4-D6).

        ``summary_tpm`` is result_summary's TPM matrix (imports.tpm or viral_abundance's default), None
        when the summary has no abundance. A matrix other than amg_evidence's would give the AMG gene
        table and the KO, carrier and host tables detection from two sources (audit V30): CFG020."""
        amg_tpm, policy = self.amg_abundance()
        if summary_tpm is not None and Path(summary_tpm).resolve() != Path(amg_tpm).resolve():
            raise ConfigError(
                f"result_summary's AMG tables would read the TPM matrix {summary_tpm}, but amg_evidence "
                f"reads {amg_tpm} (policy {policy}); detection, positive samples and maximum TPM of the "
                "AMG gene, KO, carrier and host tables must come from one matrix",
                code="CFG020",
            )
        return policy

    def mags(self):
        if self.enabled("mag_catalog"):
            return self.result("mag_catalog", "genomes")
        path = self._inputs.get("mags")
        if not path:
            raise ConfigError("Provide inputs.mags or enable mag_catalog", code="CFG015")
        return self.data_path(path)

    def drep_quality_filters(self):
        """The mag_catalog.dereplication values set explicitly; null keeps mag_quality's threshold.

        They become dRep's -comp/-con (workflow/rules/mag.smk). dRep 3.7.1 skips a filter of 0
        (``if min_comp != False``), so 0 would mean no filter at all, not 0% contamination: CFG018.
        """
        explicit = {}
        for name, value in (self.module("mag_catalog").get("dereplication") or {}).items():
            if value is None:
                continue
            if isinstance(value, bool) or not isinstance(value, (int, float)) or not 0 <= value <= 100:
                raise ConfigError(
                    f"modules.mag_catalog.dereplication.{name} must be a percentage above 0 and at most 100, "
                    f"or null to use mag_quality's threshold (got {value!r})",
                    code="CFG006",
                )
            if value == 0:
                flag = "-comp" if name == "min_completeness" else "-con"
                raise ConfigError(
                    f"modules.mag_catalog.dereplication.{name} is 0: dRep skips a {flag} of 0 and keeps every "
                    "genome, so 0 is refused",
                    code="CFG018",
                )
            explicit[name] = value
        return explicit

    def hmm_gathering_cutoff(self, profiles):
        """functional_annotation.hmm_gathering_cutoff: whether hmmsearch gets --cut_ga.

        When on, every profile of every selected HMM database that is already a file here must carry a GA
        (gathering cutoff) line, because hmmsearch refuses --cut_ga otherwise: CFG019. A database that is
        not yet readable is checked again by the search itself (workflow/scripts/extensions/run_hmm_profile.py).
        """
        value = self.module("functional_annotation")["hmm_gathering_cutoff"]
        if not isinstance(value, bool):
            raise ConfigError(
                f"modules.functional_annotation.hmm_gathering_cutoff must be true or false (got {value!r})",
                code="CFG006",
            )
        if value:
            script = Path(self.script("extensions/run_hmm_profile.py"))
            spec = importlib.util.spec_from_file_location("run_hmm_profile", script)
            helper = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(helper)
            for profile in profiles:
                if Path(profile).is_file():
                    try:
                        helper.require_gathering_cutoffs(profile)
                    except ValueError as exc:
                        raise ConfigError(str(exc).removeprefix("[CFG019] "), code="CFG019") from exc
        return value

    def proteins(self):
        path = self._inputs.get("proteins")
        return self.data_path(path) if path else self.work("genes", "proteins.faa")


def load_context(source, repo):
    return Context(read_yaml(source), source, repo)


def imported_membership_error(members, clusters, id_column="joint_id"):
    """What breaks the vOTU membership rules in imported clusters and their member manifest, or None.

    The rules are workflow/scripts/catalogs/membership.py of this release (audit V54), the ones the
    summary applies when it reads the tables; callers raise with their own code.
    """
    path = Path(__file__).resolve().parents[1] / "catalogs/membership.py"
    spec = importlib.util.spec_from_file_location("virostack_membership", path)
    rules = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(rules)
    try:
        rules.check(rules.read_clusters(clusters), rules.read_manifest(members, id_column), clusters, members)
    except ValueError as exc:
        return str(exc).removeprefix(f"[{rules.CODE}] ")
    return None


class OtherWildcard(Exception):
    """An input function needs a wildcard other than `sample`; inspection cannot resolve it."""


class SampleWildcards:
    """Wildcards for inspection: `sample` (when the rule has one) and nothing else."""

    def __init__(self, sample=None):
        self._sample = sample

    def __getattr__(self, name):
        if name == "sample" and self._sample is not None:
            return self._sample
        raise OtherWildcard(name)

    def __getitem__(self, name):
        return self.__getattr__(name)


def input_functions(rule):
    """The callables among a rule's inputs, including ones wrapped by ancient(), directory() etc."""
    found = []
    for item in rule.input:
        function = item if callable(item) else getattr(getattr(item, "_file", None), "callable", None)
        if function is not None:
            found.append(function)
    return found


def stop_reading_modules(problem, inspect_file=None):
    """Raise a module file's ConfigError, handing its code to check/plan's inspection file.

    Without the inspection record, check reports any Snakemake failure as RUN001.
    """
    if inspect_file:
        from control.identity import atomic_json

        atomic_json(inspect_file, {"error": {"code": problem.code, "message": str(problem)}})
    raise problem


def module_file_error(exc, rule_path, repo):
    """The ConfigError for an exception raised while a module file is read, or None to re-raise it.

    A module's own parameter check (``raise ValueError`` in its rules.smk) becomes CFG006 naming the file.
    """
    if isinstance(exc, ConfigError):
        return exc
    if isinstance(exc, ValueError):
        return ConfigError(f"{exc} ({Path(rule_path).relative_to(repo)})", code="CFG006")
    return None


def database_inputs(ctx, rules):
    """Fixed rule inputs inside a configured database directory (e.g. vConTACT3's reference parquet).

    No rule makes them, so they must exist before the run; recording them in ctx.input_paths lets
    check and plan list them as RES005 instead of Snakemake failing on a missing input. Input
    functions and wildcard paths are left to the jobs.
    """
    roots = [Path(entry["path"]) for entry in ctx.databases.values()]
    for rule in rules:
        for item in rule.input:
            if callable(item) or getattr(getattr(item, "_file", None), "callable", None) is not None:
                continue
            path = Path(str(item))
            if "{" in str(item) or any(path == root for root in roots):
                continue
            if any(path.is_relative_to(root) for root in roots):
                ctx.input_paths.add(path)


def resolve_input_functions(ctx, rules):
    """Call every rule's input functions once per sample, as a job would.

    Snakemake evaluates input functions only when it builds jobs, so `--list-rules` alone never
    registers the reads, contigs or candidates they ask for. Calling them here records those paths
    in ctx.input_paths (and raises the same ConfigError a job would), for every rule of every
    enabled module, without a hand-kept list of modules. A function that needs another wildcard
    (tool, policy, ...) is skipped: sample inputs are only reached through `wc.sample`. Any other
    exception propagates, as it would when Snakemake builds that job.
    """
    for rule in rules:
        functions = input_functions(rule)
        samples = ctx.samples if "sample" in rule.wildcard_names else [None]
        for sample in samples if functions else []:
            for function in functions:
                try:
                    function(SampleWildcards(sample))
                except OtherWildcard:
                    continue
