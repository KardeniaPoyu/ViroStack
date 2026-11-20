"""Methods draft, software list and citations, written from a run's own records.

``pipeline.py methods --run RUN`` reads ``provenance/run.json`` (installed packages of every
environment, database versions) and the latest attempt's ``effective-config.json`` (enabled
modules with their merged settings). It writes ``methods.md`` (one paragraph per enabled
module that computes something, stating what it did and with which settings; the offline report
has none), then software, databases and all settings), ``software.tsv`` and ``references.bib``
(the subset of ``docs/references/references.bib`` the run used). Versions and settings come
from the run, never from today's defaults. The text is a draft for the authors to edit.
"""

from __future__ import annotations

import csv
import json
import re
from pathlib import Path

from control.config import (
    ConfigError,
    moved_parameters,
    recorded_default_policy,
)
from control.modules import builtin_names, describe
from control.method_registry import load_method_registry

TOOLS, DATABASE_CITATIONS, VERSION_PREFIX, EXTRA_CITATIONS, DVF_PROTOCOL = load_method_registry(
    Path(__file__).resolve().parents[3]
)

# tool key -> (display name, package names to look up, citation key or None)


class RunContext:
    """What the rest of the run supplies to a module: enabled modules and declared inputs.

    Built from the attempt's effective configuration. Without one (a paragraph rendered on its own),
    no other module is enabled and no input file is declared.
    """

    def __init__(self, config: dict | None = None):
        self.has_config = config is not None
        config = config or {}
        self.modules = config.get("modules") or {}
        self.inputs = config.get("inputs") or {}

    def enabled(self, module: str) -> bool:
        return bool((self.modules.get(module) or {}).get("enabled"))

    def parameters(self, module: str) -> dict | None:
        return (self.modules.get(module) or {}).get("parameters")

    def predicts_proteins(self) -> bool:
        """workflow/rules/genes.smk runs Prodigal unless inputs.proteins names a protein file."""
        return not self.inputs.get("proteins")

    def reads(self) -> str:
        """The reads CTX.reads() hands to read-based modules."""
        if self.enabled("host_filter"):
            return "host-depleted reads"
        if self.enabled("qc"):
            return "quality-filtered reads"
        return "the supplied reads"


def _owned_method(module, hook):
    """Resolve a formatter from its owner directory in this release."""
    owners = Path(__file__).resolve().parents[3] / "modules"
    path = (owners / module / "methods.py").resolve()
    if not path.is_relative_to(owners) or not path.is_file():
        return None
    from control.module_hooks import load_hooks

    return getattr(load_hooks(path), hook, None)


def module_tools(module: str, p: dict, config: dict | None = None) -> list[str]:
    """The recorded software choices of a module's own formatter."""
    selection = _owned_method(module, "tools")
    return selection(p, RunContext(config)) if selection is not None else []


def mag_annotation(p, n, run):
    """Compatibility call for the module-owned method formatter."""
    return _owned_method("mag_annotation", "paragraph")(p, n, run)


def microdiversity(p, n, run):
    """Compatibility call for the module-owned method formatter."""
    return _owned_method("microdiversity", "paragraph")(p, n, run)


def load_run(run: Path) -> dict:
    record_path = run / "provenance/run.json"
    latest_path = run / "provenance/latest-attempt.json"
    if not record_path.is_file() or not latest_path.is_file():
        raise ConfigError(f"{run} has no recorded run identity or attempt", code="RUN003")
    record = json.loads(record_path.read_text())
    attempt = json.loads(latest_path.read_text())
    directory = run / "provenance/attempts" / attempt["attempt"]
    effective = json.loads((directory / "effective-config.json").read_text())
    attempt_record = json.loads((directory / "record.json").read_text())
    return {
        "record": record,
        "attempt": attempt,
        "attempt_record": attempt_record,
        "effective": effective,
        "snakemake": snakemake_version(run, attempt_record.get("started")),
    }


def snakemake_version(run: Path, started: str | None) -> str | None:
    """The Snakemake version the attempt ran with, from the header of its own log."""
    from control.failures import find_snakemake_log

    log = find_snakemake_log(run, started)
    found = re.search(r"Snakemake version: (\S+)", log.read_text(errors="replace")[:4096]) if log else None
    return found.group(1) if found else None


def installed_versions(environments: dict) -> dict[str, set[str]]:
    versions: dict[str, set[str]] = {}
    for packages in environments.values():
        listed = (
            packages
            if isinstance(packages, list)
            else packages.get("conda", []) + packages.get("python_distributions", [])
        )
        for package in listed:
            versions.setdefault(str(package.get("name", "")).lower(), set()).add(str(package.get("version")))
    return versions


# Further citations for a tool: DeepVirFinder is cited for the method and for the protocol it runs.
# Upstream of the pinned and patched script (workflow/scripts/vendor/deepvirfinder/README.md).


def version_of(tool: str, versions: dict[str, set[str]]) -> str:
    for name in TOOLS[tool][1]:
        found = versions.get(name.lower())
        if found:
            return VERSION_PREFIX.get(tool, "") + ", ".join(sorted(found))
    return "version not recorded"


def named(tool: str, versions: dict[str, set[str]]) -> str:
    display, _, _ = TOOLS[tool]
    version = version_of(tool, versions)
    return display if version == "version not recorded" else f"{display} {version}"


def percent(fraction: float) -> str:
    return f"{fraction * 100:g}%"


def listing(items: list[str]) -> str:
    return items[0] if len(items) == 1 else ", ".join(items[:-1]) + " and " + items[-1]


def proteins_of_catalog(n, run: RunContext) -> str:
    if run.predicts_proteins():
        return f"proteins predicted from the vOTU representatives with {n('prodigal')} (metagenome mode)"
    return "the supplied protein file"


def run_default_policy(parameters: dict | None) -> str | None:
    """The default abundance policy of a run's recorded viral_abundance settings (B4-D5: breadth_filtered
    when a configuration of the breadth_filtered protocol names none); None when they do not say."""
    if parameters is None:
        return None
    effective = {"modules": {"viral_abundance": {"enabled": True, "parameters": parameters}}}
    try:
        return recorded_default_policy(effective)
    except ValueError:
        return None


def tpm_source(explicit, run: RunContext, policy: str | None = None) -> str:
    """Where an evidence module reads vOTU TPM: an explicit table first, else viral_abundance.

    No policy (or "default") is the run's own default policy (run_default_policy), which the consumers'
    rules resolved in that run."""
    if explicit:
        return "the supplied abundance table"
    if policy in (None, "default"):
        policy = run_default_policy(run.parameters("viral_abundance")) or policy
    if policy is None:
        return "the vOTU TPM matrix of viral_abundance"
    return f"the vOTU TPM matrix of viral_abundance ({policy} policy)"


# The rules refuse to enable these modules with nothing selected; the sentence only covers a bare template.
NOTHING_SELECTED = "No step of this module was selected."


# Paragraphs of the modules beyond the core chain. Each reads the module's settings `p` (template keys
# with p[key]), names tools through `n` so recorded versions appear, and asks `run` what other modules
# supplied. The wording stays within the claims (config/claims/, docs/usage/results.md): host
# predictions are computational associations, AMG and other annotations are genes carried, not expressed.


# What CoverM genome reports per MAG and sample, with its unit (audit V12).


# The offline HTML preview renders products that exist; it computes nothing, so it has no methods paragraph.
NO_PARAGRAPH = {"report"}


def paragraph(
    module: str, p: dict, v: dict[str, set[str]], config: dict | None = None, run: Path | None = None
) -> str | None:
    """One methods paragraph stating behaviour and settings; None for a module with no scientific step.

    ``config`` is the attempt's effective configuration, for what other modules supplied (read source,
    gene prediction, thresholds a module takes from another one). ``run`` is the run directory, for
    what the run's own records say it did (the abundance record set); without it a paragraph describes
    this release.
    """
    n = lambda tool: named(tool, v)  # noqa: E731
    writer = _owned_method(module, "paragraph")
    if writer is not None:
        return writer(p, n, RunContext(config), run)
    if module in NO_PARAGRAPH:
        return None
    from control.config import DISCOVERED

    for discovered in DISCOVERED:
        if discovered["name"] == module:
            return str(discovered["methods"]).strip()
    tools = module_tools(module, p)
    if not tools:
        return f"The {module} module summarised results of other modules (ViroStack scripts)."
    return f"The {module} module used " + ", ".join(n(tool) for tool in tools) + "."


# Sentences a paragraph takes from the run's own results, appended by write_methods.


def flatten(value, prefix=""):
    if isinstance(value, dict):
        for key, inner in value.items():
            yield from flatten(inner, f"{prefix}{key}.")
    else:
        yield prefix.rstrip("."), value


def recorded_setting_rows(repo, name, modules):
    """Keep the historical display position for recorded parameters that moved."""
    parameters = modules[name]["parameters"]
    directory = repo / "modules" / name
    declaration = describe(directory) if (directory / "module.yaml").is_file() else {}
    display_defaults = declaration.get("moved_parameter_display_defaults", {})
    rows = list(flatten(parameters))
    names = [name for name, _ in rows]
    canonical = names == sorted(names)
    for old, entry in moved_parameters(declaration).items():
        if old in parameters:
            continue
        if entry["to"] is None:
            if old not in display_defaults:
                continue
            value = display_defaults[old]
        else:
            owner, key = entry["to"].split(".")
            target = modules.get(owner, {}).get("parameters", {})
            if key in target:
                value = target[key]
            elif owner not in modules and old in display_defaults:
                value = display_defaults[old]
            else:
                continue
        position = next(
            (index + 1 for index in range(len(rows) - 1, -1, -1) if rows[index][0] in entry["after"]),
            len(rows),
        )
        if not canonical and "template_before" in entry:
            first = next(
                (index for index, row in enumerate(rows) if row[0] in entry["template_before"]),
                position,
            )
            position = first
        rows.insert(position, (old, value))
    yield from rows


def bibliography(bib: Path) -> dict[str, str]:
    text = bib.read_text()
    entries = re.split(r"\n(?=@)", text)
    return {
        match.group(1): entry.strip()
        for entry in entries
        if (match := re.match(r"@\w+\{([^,]+),", entry.strip()))
    }


def bib_entries(keys: set[str], bib: Path) -> str:
    return "\n\n".join(entry for key, entry in bibliography(bib).items() if key in keys) + "\n"


def contributed_methods(data, enabled):
    if not enabled:
        return {}, {}
    from control.modules import discover
    from control.release import verify_release
    from control.status import code_digest

    recorded = data["attempt_record"].get("release")
    if not recorded or not Path(recorded).is_absolute():
        raise ConfigError(
            "Contributed module methods require the run's recorded frozen release", code="RUN003"
        )
    release = Path(recorded)
    manifest = verify_release(release)
    code = (data["record"].get("scientific_identity") or {}).get("code")
    if code and code_digest(manifest["files"]) != code:
        raise ConfigError(
            "Contributed module methods source differs from the run's recorded code", code="RUN003"
        )
    declarations = {item["name"]: item for item in discover(release, builtin_names(release))}
    statements, references = {}, {}
    shared = bibliography(release / "docs/references/references.bib")
    for name in enabled:
        declaration = declarations.get(name, {})
        method = declaration.get("methods")
        if not isinstance(method, str) or not method.strip():
            raise ConfigError(f"{name} has no methods in the recorded frozen release", code="RUN003")
        statements[name] = method.strip()
        keys = declaration.get("citations", [])
        if not isinstance(keys, list) or any(not isinstance(key, str) or not key.strip() for key in keys):
            raise ConfigError(f"{name} module.yaml citations must list bibliography keys", code="RUN003")
        own_file = declaration["dir"] / "references.bib"
        own = bibliography(own_file) if own_file.is_file() else {}
        for key in keys:
            entry = own.get(key) or shared.get(key)
            if entry is None or any(
                key in source and source[key] != entry for source in (references, shared)
            ):
                raise ConfigError(f"{name} cites missing or conflicting reference {key!r}", code="RUN003")
            references[key] = entry
    return statements, references


def write_methods(run: Path, out: Path, repo: Path) -> list[Path]:
    data = load_run(run)
    identity = data["record"].get("scientific_identity", {})
    versions = installed_versions(identity.get("environments", {}))
    if data["snakemake"]:
        versions["snakemake"] = {data["snakemake"]}
    modules = data["effective"]["modules"]
    builtin = builtin_names(repo)
    contributed = sorted(
        name for name, entry in modules.items() if name not in builtin and entry.get("enabled")
    )
    statements, references = contributed_methods(data, contributed)
    enabled = [name for name in builtin if modules.get(name, {}).get("enabled")] + contributed
    used = ["snakemake"] + [
        tool
        for name in enabled
        for tool in module_tools(name, modules[name]["parameters"], data["effective"])
    ]
    used = list(dict.fromkeys(used))
    resources = identity.get("databases", {})
    lines = [
        "# Methods draft",
        "",
        # The run's directory name, not its absolute path: the draft goes into submission packages.
        f"Generated by `pipeline.py methods` from run `{Path(run).resolve().name}` (run identity `{data['record'].get('identity', '?')[:12]}`, "
        f"attempt `{data['attempt']['attempt'][:12]}`). Versions and settings are those this run recorded. Edit freely; "
        "check every sentence against your study before publication.",
        "",
        "## Workflow",
        "",
        f"Analyses were run with ViroStack, a modular Snakemake workflow ({named('snakemake', versions)}), with one Conda "
        "environment per tool.",
        "",
        "## Steps",
        "",
    ]
    for name in enabled:
        text = (
            statements.get(name)
            if name in statements
            else paragraph(name, modules[name]["parameters"], versions, data["effective"], run)
        )
        if text is not None:
            result_sentence = _owned_method(name, "result_sentence") if name not in statements else None
            if result_sentence is not None:
                text += result_sentence(run)
            lines += [f"**{name}.** " + text, ""]
    lines += ["## Software", "", "| Tool | Version | Citation key |", "|---|---|---|"]
    rows = []
    for tool in used:
        display, packages, key = TOOLS[tool]
        if key and tool in EXTRA_CITATIONS:
            key = "; ".join([key, *EXTRA_CITATIONS[tool]])
        rows.append(
            {
                "tool": display,
                "packages": ",".join(packages),
                "version": version_of(tool, versions),
                "citation": key or "",
            }
        )
        lines.append(f"| {display} | {version_of(tool, versions)} | {key or 'see the tool documentation'} |")
    lines += ["", "## Databases", "", "| Database | Version |", "|---|---|"]
    lines += [f"| {name} | {entry.get('version', '?')} |" for name, entry in sorted(resources.items())]
    lines += ["", "## Settings of the enabled modules", ""]
    for name in enabled:
        lines += [f"### {name}", "", "| Setting | Value |", "|---|---|"]
        lines += [
            f"| `{key}` | `{json.dumps(value)}` |"
            for key, value in recorded_setting_rows(repo, name, modules)
            if key
        ]
        lines.append("")
    out.mkdir(parents=True, exist_ok=True)
    methods, software, bib = out / "methods.md", out / "software.tsv", out / "references.bib"
    methods.write_text("\n".join(lines))
    with software.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=["tool", "packages", "version", "citation"], delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(rows)
    keys = {TOOLS[tool][2] for tool in used if TOOLS[tool][2]}
    keys |= {key for tool in used for key in EXTRA_CITATIONS.get(tool, [])}
    keys |= {DATABASE_CITATIONS[name] for name in resources if name in DATABASE_CITATIONS}
    for name in enabled:
        if name not in statements and (extra := _owned_method(name, "references")) is not None:
            keys.update(extra(modules[name]["parameters"], RunContext(data["effective"])))
    shared = bibliography(repo / "docs/references/references.bib")
    selected = {key: entry for key, entry in shared.items() if key in keys}
    selected.update(references)
    bib.write_text("\n\n".join(selected.values()) + "\n")
    return [methods, software, bib]
