"""Compatibility and current abundance policy path decisions."""

import json
from pathlib import Path

from control.config import ConfigError
from control.modules import describe
from lib.feature_products import declared_products, stable_path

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


def _declared_policy_file(release, run, policy, metric):
    """Resolve a saved policy member in releases that declared its bundle."""
    directory = Path(release) / "modules/viral_abundance"
    if not (directory / "module.yaml").is_file():
        return None
    owner = describe(directory)
    route = owner.get("legacy_bundle_selections", {}).get("abundance_set@1")
    if route is None:
        return None
    name = route["products"].get(policy)
    selected = declared_products(owner, include_unrouted=True).get(name, {})
    if selected.get("type") != "abundance_set@1":
        raise ValueError(f"the recorded abundance policy {policy!r} has no declared abundance bundle")
    folder = Path(run) / "results" / directory.name
    files = selected["files"]
    if metric in files:
        return folder / files[metric]
    if metric == "summary" and owner.get("legacy_comparison_summary"):
        report = stable_path(owner["legacy_comparison_summary"], relative=True)
        return (folder / files["tpm"]).parent / report
    return None


def recorded_abundance(effective, run, metric, policy=None, *, release=None):
    """Resolve one saved policy file, preserving the paths of older releases."""
    policy = policy or recorded_default_policy(effective)
    declared = _declared_policy_file(release, run, policy, metric) if release is not None else None
    return policy, declared if declared is not None else recorded_policy_file(run, policy, metric)


class AbundanceProducer:
    """The run whose ``results/viral_abundance`` holds a finished run's abundance set.

    A run that computed viral_abundance is its own producer. A run made by ``extend --from-run`` that
    reused viral_abundance (the module is off in it and its consumers are bound to the source run's
    matrices) has the source run as producer: ``run`` and ``effective`` are the source run and the
    configuration of the attempt the reuse record names, so its recorded default policy is the one
    this module's ``reuse`` declaration bound to the consumers. ``record`` is the extended run's reuse record."""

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


def run_abundance(effective, run, metric, policy=None, *, release=None):
    """(policy, path) of the matrix a finished run's consumers read, also when the run reused it.

    recorded_abundance on the run's own viral_abundance, or on the source run's when the run was made
    by ``extend --from-run`` with viral_abundance reused (abundance_producer)."""
    producer = abundance_producer(effective, run)
    return recorded_abundance(producer.effective, producer.run, metric, policy, release=release)
