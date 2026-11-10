#!/usr/bin/env python3
"""Small project/diagnostic helpers. All scientific scheduling stays in Snakemake."""

from __future__ import annotations

import argparse
import copy
import difflib
import json
import os
import platform
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "workflow/scripts"))
from control.config import (
    ConfigError,
    Context,
    MODULES,
    load_context,
    load_defaults_contract,
    read_yaml,
    resolve,
)
from control.dbguide import REQUIRED_MARKER, build_guidance, render_guidance
from control.detach import follow_instructions, start_detached
from control.errors import render_error
from control.identity import IdentityError
from control.intake import intake_errors
from control.preflight import disk_errors
from control.keepgoing import WARNING as KEEP_GOING_WARNING, keep_going_requested
from control.rehearse import DEFAULT_PAIRS, build_rehearsal, describe as describe_rehearsal
from control.release import create_release, verify_release
from control.profile import verify_profile
from control.smoke import smoke_environments
from control.snapshot import freeze_configuration
from control.status import build_report, recover_stale_guard, render_text


def snakemake(repo, source, directory, args):
    executable = shutil.which("snakemake")
    if not executable:
        raise ConfigError(
            "Install the pinned controller environment; snakemake is not on PATH", code="CFG003"
        )
    return [
        executable,
        "--snakefile",
        str(repo / "workflow/Snakefile"),
        "--configfile",
        str(source),
        "--directory",
        str(directory),
        "--runtime-source-cache-path",
        str(Path(directory) / ".snakemake/source-cache"),
        *cores_option(args),
    ]


def cores_option(args):
    """An explicit --cores wins; otherwise a profile decides, and without a profile one core is used."""
    if args.cores is not None:
        return ["--cores", str(args.cores)]
    return [] if args.profile else ["--cores", "1"]


def inspect_configuration(source, args):
    ctx = load_context(source, REPO)
    with tempfile.TemporaryDirectory(prefix="virome-inspect-") as tmp:
        metadata = Path(tmp) / "inspection.json"
        env = dict(os.environ, VIROME_INSPECT_FILE=str(metadata))
        command = snakemake(REPO, source, tmp, args) + ["--list-rules"]
        result = subprocess.run(command, text=True, capture_output=True, env=env)
        if result.returncode:
            raise ConfigError((result.stderr + result.stdout).strip(), code="RUN001")
        if not metadata.exists():
            raise ConfigError("Workflow did not produce inspection metadata", code="RUN001")
        data = json.loads(metadata.read_text())
    # Resolve sample-dependent inputs that Snakemake normally evaluates lazily.
    for sample in ctx.samples:
        if ctx.enabled("qc"):
            ctx.reads(sample, before="qc")
        if ctx.enabled("host_filter"):
            ctx.reads(sample, before="host_filter")
        if ctx.enabled("assembly"):
            ctx.reads(sample)
        if ctx.enabled("viral_detection"):
            ctx.contigs(sample)
        if ctx.enabled("viral_quality"):
            ctx.candidates(sample)
    data["input_paths"] = sorted(set(data["input_paths"]) | {str(path) for path in ctx.input_paths})
    missing = [path for path in data["input_paths"] if not Path(path).exists()]
    missing += [entry["path"] for entry in data["requirements"] if not Path(entry["path"]).exists()]
    data["missing_paths"] = sorted(set(missing))
    data["validation"] = "configuration_and_paths_only"
    return ctx, data


def databases_file_of(source):
    """The databases file a configuration points at, or None when it has none."""
    try:
        raw = read_yaml(source)
    except (ConfigError, OSError, ValueError):
        return None
    reference = raw.get("databases") if isinstance(raw, dict) else None
    return resolve(reference, Path(source).parent) if reference else None


def database_guidance(source, inspection=None, error_text=""):
    """Per-resource setup blocks for databases the project still needs (never raises)."""
    missing = {}
    for entry in (inspection or {}).get("requirements", []):
        if entry.get("kind") == "database" and not Path(entry["path"]).exists():
            missing[entry["name"]] = entry["path"]
    try:
        return build_guidance(
            REPO,
            databases_file_of(source),
            missing=missing,
            error_text=error_text,
            scan_file=inspection is None,
        )
    except (ConfigError, OSError, ValueError, KeyError):
        return []


def print_database_guidance(items):
    text = render_guidance(items, REPO)
    if text:
        print("\n".join(text), file=sys.stderr)


def report_problems(problems, config):
    """Print every preflight problem with its NEXT line; the caller decides whether to stop."""
    for problem in problems:
        print("\n".join(render_error(problem, config=config)), file=sys.stderr)


def initialize(args):
    import re

    project = args.project.resolve()
    repo = REPO.resolve()
    if project == repo or repo in project.parents or project in repo.parents:
        raise ConfigError(f"Project must be separate from the source repository: {project}", code="PRJ002")
    if getattr(args, "recipe", None):
        from control.recipes import write_recipe_project

        valid_name = re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", project.name)
        recipe_id = args.id or (project.name if valid_name else "study")
        config_path = write_recipe_project(REPO, project, args.recipe, recipe_id)
        print(config_path)
        print(f"Read {project / 'NEXT-STEPS.md'} for the exact commands; no analysis was launched.")
        return
    contract_id, _ = load_defaults_contract(REPO)
    config_dir = project / "configs/default"
    if (config_dir / "config.yaml").exists():
        raise ConfigError("Configuration already exists; refusing overwrite", code="PRJ001")
    config_dir.mkdir(parents=True, exist_ok=True)
    for path in (REPO / "config/modules").glob("*.yaml"):
        target = config_dir / "modules" / path.name
        target.parent.mkdir(exist_ok=True)
        if target.exists():
            raise ConfigError(f"Refusing overwrite: {target}", code="PRJ001")
        shutil.copyfile(path, target)
    project_id = args.id or (
        project.name if re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", project.name) else "study"
    )
    config = {
        "schema_version": 1,
        "defaults_contract": contract_id,
        "project": {"id": project_id, "root": "../.."},
        "assay": args.assay,
        "samples": "samples.tsv",
        "run": {"directory": "runs/run-001"},
        "databases": "databases.yaml",
        "inputs": {},
        "modules": {
            name: {"enabled": False, "config": f"modules/{name}.yaml"}
            for name in MODULES
            if (config_dir / f"modules/{name}.yaml").exists()
        },
    }
    (config_dir / "config.yaml").write_text(yaml.safe_dump(config, sort_keys=False))
    (config_dir / "databases.yaml").write_text("# Add only resources required by selected tools.\n{}\n")
    sample_file = project / "samples.tsv"
    if not sample_file.exists():
        sample_file.write_text("sample\tread1\tread2\tcontigs\tviral_candidates\n")
    print(config_dir / "config.yaml")
    print("Fill samples.tsv and explicitly enable desired modules; no analysis was launched.")


def migrate(args):
    """Materialize current-contract defaults into a new, reviewable config."""
    source = args.config.resolve()
    output = args.output.resolve()
    diff_path = output.with_name(output.name + ".diff")
    if output == source or output == REPO or REPO in output.parents:
        raise ConfigError("Migration output must be a new file outside the source repository", code="MIG001")
    if output.exists() or diff_path.exists():
        raise ConfigError("Migration output or diff already exists; refusing overwrite", code="MIG002")
    ctx = load_context(source, REPO)
    old = read_yaml(source)
    new_run = resolve(str(args.run), ctx.project)
    if new_run == ctx.run or ctx.run in new_run.parents or new_run in ctx.run.parents:
        raise ConfigError(
            "Migration needs a separate, nonoverlapping run.directory; the old run remains untouched",
            code="MIG003",
        )
    if output == ctx.run or ctx.run in output.parents or output == new_run or new_run in output.parents:
        raise ConfigError("Migration output must be outside both old and new run directories", code="MIG001")
    db_ref = str(resolve(old["databases"], source.parent)) if old.get("databases") else None
    proposed = {
        "schema_version": 1,
        "defaults_contract": ctx.config["defaults_contract"],
        "project": copy.deepcopy(ctx.config["project"]),
        "assay": ctx.config["assay"],
        "samples": ctx.config["samples"],
        "run": {"directory": str(new_run)},
        "inputs": copy.deepcopy(ctx.config["inputs"]),
        "modules": {name: copy.deepcopy(ctx.config["modules"][name]) for name in MODULES},
    }
    if db_ref:
        proposed["databases"] = db_ref
    candidate = Context(proposed, output, REPO)
    expected = copy.deepcopy(ctx.config)
    expected["run"] = {"directory": str(new_run)}
    if candidate.config != expected:
        raise ConfigError("Proposed migration changed effective settings; no file was written", code="MIG004")
    new_text = yaml.safe_dump(proposed, sort_keys=False)
    old_text = source.read_text()
    diff = "".join(
        difflib.unified_diff(
            old_text.splitlines(keepends=True),
            new_text.splitlines(keepends=True),
            fromfile=str(source),
            tofile=str(output),
        )
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("x") as handle:
        handle.write(new_text)
    try:
        with diff_path.open("x") as handle:
            handle.write(diff)
    except BaseException:
        output.unlink()
        raise
    print(output)
    print(diff_path)


def extend(args):
    """New run that adds modules and explicitly reuses verified products of a finished run."""
    from control.reuse_extend import extend_run

    lines = extend_run(REPO, args.from_run, args.config, args.output, args.run, args.reuse, args.dry_run)
    print("\n".join(lines))


def print_smoke(summary):
    """One line per outcome of the environment smoke test."""
    print(
        "Environment smoke test: tested "
        + (", ".join(summary["tested"]) or "none")
        + "; already passed "
        + (", ".join(summary["cached"]) or "none")
    )
    if summary["no_spec"]:
        print("No smoke commands in workflow/envs/smoke.yaml for: " + ", ".join(summary["no_spec"]))


def rehearse(args, source):
    """Run the selected DAG on a read subsample in a separate run; never touches the real run."""
    ctx = load_context(source, REPO)
    info = build_rehearsal(ctx, REPO, args.rehearse_pairs)
    print("\n".join(describe_rehearsal(info, ctx.run)))
    forwarded = ["run", "--config", str(info["config"])]
    for flag in ("cores", "profile", "conda_prefix"):
        value = getattr(args, flag)
        if value is not None:
            forwarded += ["--" + flag.replace("_", "-"), str(value)]
    forwarded += [flag for flag, on in (("--detach", args.detach), ("--keep-going", args.keep_going)) if on]
    return main(forwarded)


def show_status(args):
    report = build_report(args.run, args.config, REPO)
    print(json.dumps(report, indent=2) if args.json else render_text(report))
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    init = sub.add_parser("init", help="Create an editable project configuration without overwriting files")
    init.add_argument("--project", required=True, type=Path)
    init.add_argument("--id")
    init.add_argument("--assay", choices=["metagenome", "virome"], default="metagenome")
    init.add_argument(
        "--recipe", help="Start from a named recipe in config/recipes (for example reads-to-votu-abundance)"
    )
    release = sub.add_parser("release", help="Freeze execution sources outside the source tree")
    release.add_argument("--output", type=Path, required=True)
    migration = sub.add_parser(
        "migrate", help="Write a new current-contract configuration and reviewable diff"
    )
    migration.add_argument("--config", type=Path, required=True)
    migration.add_argument("--output", type=Path, required=True)
    migration.add_argument(
        "--run", type=Path, required=True, help="New run directory, relative to project.root or absolute"
    )
    extension = sub.add_parser("extend", help="New run that reuses verified products of a finished run")
    extension.add_argument("--from-run", required=True, type=Path, help="Finished source run directory")
    extension.add_argument("--config", type=Path, required=True, help="New editable configuration (input)")
    extension.add_argument("--output", type=Path, required=True, help="Extended configuration to write")
    extension.add_argument(
        "--run", type=Path, required=True, help="New run directory (relative to project.root)"
    )
    extension.add_argument(
        "--reuse", nargs="+", metavar="MODULE", help="Reuse only these modules; refuse if any cannot be"
    )
    extension.add_argument(
        "--dry-run", action="store_true", help="Report what would be reused; write nothing"
    )
    for name in ("check", "plan", "snapshot", "prepare", "run", "resume"):
        cmd = sub.add_parser(name)
        cmd.add_argument("--config", type=Path, required=True)
        cmd.add_argument(
            "--cores", type=int, help="Overrides the profile's cores; default 1 without a profile"
        )
        cmd.add_argument("--profile", type=Path)
        cmd.add_argument("--conda-prefix", type=Path)
        if name == "prepare":
            cmd.add_argument(
                "--execute",
                action="store_true",
                help="Create selected Conda environments, then smoke-test each once",
            )
        if name in ("run", "resume"):
            cmd.add_argument(
                "--detach",
                action="store_true",
                help="Start the controller in its own session so a closed terminal or dropped SSH connection does not stop it",
            )
            cmd.add_argument(
                "--keep-going",
                action="store_true",
                help="Let unrelated jobs continue after a failure (status then reports 'failing')",
            )
        if name == "run":
            cmd.add_argument(
                "--rehearse",
                action="store_true",
                help="Run the whole selected DAG on a read subsample in a separate rehearsal run; the real run is not touched",
            )
            cmd.add_argument(
                "--rehearse-pairs",
                type=int,
                default=DEFAULT_PAIRS,
                help="Read pairs per sample kept for --rehearse",
            )
    diagnose = sub.add_parser(
        "diagnose", help="Create a private case without exporting reads, env vars or complete logs"
    )
    diagnose.add_argument("--run", required=True, type=Path)
    diagnose.add_argument("--project", required=True, type=Path)
    diagnose.add_argument("--case", required=True)
    status = sub.add_parser("status", help="Read-only report of a run's state and the next safe command")
    status.add_argument("--run", required=True, type=Path)
    status.add_argument("--config", type=Path, help="Editable configuration, to detect changes since the run")
    status.add_argument("--json", action="store_true", help="Machine-readable report")
    if (argv if argv is not None else sys.argv[1:])[:1] == ["release-guard"]:
        print(
            "release-guard was removed: `resume` now records an interrupted attempt and clears a stale "
            "guard itself (same host, dead pid). Run `status` for the exact command.",
            file=sys.stderr,
        )
        return 2
    args = parser.parse_args(argv)
    try:
        if args.command == "status":
            return show_status(args)
        if args.command == "init":
            initialize(args)
            return 0
        if args.command == "release":
            print(create_release(REPO, args.output))
            return 0
        if args.command == "migrate":
            migrate(args)
            return 0
        if args.command == "extend":
            extend(args)
            return 0
        if args.command == "diagnose":
            from control.diagnostics import create_case

            print(create_case(args.project, args.run, args.case))
            return 0
        source = args.config.resolve()
        if args.cores is not None and args.cores < 1:
            raise ConfigError("--cores must be positive", code="RUN002")
        if getattr(args, "rehearse", False):
            return rehearse(args, source)
        ctx, inspection = inspect_configuration(source, args)
        if args.command == "snapshot":
            print(freeze_configuration(ctx))
            return 0
        if args.command == "check":
            inspection["database_guidance"] = database_guidance(source, inspection)
            problems = intake_errors(ctx)
            inspection["intake_problems"] = [{"code": item.code, "message": str(item)} for item in problems]
            print(json.dumps(inspection, indent=2))
            print_database_guidance(inspection["database_guidance"])
            report_problems(problems, source)
            return 2 if inspection["missing_paths"] or problems else 0
        if args.command == "prepare" and not args.execute:
            print(json.dumps(inspection, indent=2))
            print(
                "Use --execute to create environments. Prepare databases separately using the documented database workflow."
            )
            return 0
        if args.command == "resume" and not (ctx.run / "provenance/run.json").is_file():
            raise ConfigError("No owned run to resume; use run for a new run directory", code="RUN003")
        if inspection["missing_paths"] and args.command in ("plan", "run", "resume"):
            listing = "\n  ".join(inspection["missing_paths"])
            message = (
                f"{len(inspection['missing_paths'])} configured input or resource paths "
                f"do not exist:\n  {listing}"
            )
            error = ConfigError(message, code="RES005")
            print_database_guidance(database_guidance(source, inspection))
            if args.command != "plan":
                raise error
            print("WARNING: the plan below cannot run yet.", file=sys.stderr)
            print("\n".join(render_error(error, config=source)), file=sys.stderr)
        if args.command == "plan":
            with tempfile.TemporaryDirectory(prefix="virome-plan-") as tmp:
                command = snakemake(REPO, source, tmp, args) + ["--dry-run", "--printshellcmds"]
                if args.profile:
                    command += ["--profile", str(args.profile.resolve())]
                return subprocess.call(command)
        if args.command in ("run", "resume"):
            problems = disk_errors(ctx) or intake_errors(ctx)
            if problems:
                report_problems(problems[1:], source)
                raise problems[0]
        biological = any(ctx.enabled(name) for name in ctx.config["modules"] if name != "report")
        if biological and (
            platform.system() != "Linux" or platform.machine().lower() not in {"x86_64", "amd64"}
        ):
            raise ConfigError(
                "Scientific execution and environment creation require Linux x86_64", code="RUN004"
            )
        if (REPO / "release.json").is_file():
            verify_release(REPO)
            repo = REPO
        else:
            repo = create_release(REPO, ctx.project / ".workflow/releases")
        if args.command == "resume":
            event = recover_stale_guard(ctx.run)
            if event is not None:
                print(
                    f"Recorded the interrupted attempt and cleared its stale guard: {event}", file=sys.stderr
                )
        source = freeze_configuration(ctx)
        if args.profile:
            verify_profile(args.profile, repo)
        if args.command == "prepare":
            # Keep Conda's transient workflow metadata outside the future run identity.
            conda_prefix = (
                args.conda_prefix.resolve() if args.conda_prefix else ctx.project / ".workflow/environments"
            )
            with tempfile.TemporaryDirectory(prefix="virome-envs-") as tmp:
                command = snakemake(repo, source, tmp, args) + [
                    "--software-deployment-method",
                    "conda",
                    "--conda-create-envs-only",
                ]
                command += ["--conda-prefix", str(conda_prefix)]
                status = subprocess.call(command)
            if status:
                return status
            environments = [
                Path(item["path"]) for item in inspection["requirements"] if item["kind"] == "environment"
            ]
            print_smoke(smoke_environments(repo, ctx.project, conda_prefix, environments))
            return 0
        command = snakemake(repo, source, ctx.run, args) + [
            "--software-deployment-method",
            "conda",
            "--rerun-incomplete",
            "--printshellcmds",
        ]
        command += [
            "--conda-prefix",
            str(args.conda_prefix.resolve() if args.conda_prefix else ctx.project / ".workflow/environments"),
        ]
        if args.profile:
            command += ["--profile", str(args.profile.resolve())]
        if keep_going_requested(args.keep_going, args.profile):
            print(KEEP_GOING_WARNING, file=sys.stderr)
        if args.keep_going:
            command += ["--keep-going"]
        if args.detach:
            print("\n".join(follow_instructions(start_detached(command, ctx.run, args.config.resolve()))))
            return 0
        return subprocess.call(command)
    except (ConfigError, IdentityError, OSError, ValueError) as exc:
        config = getattr(args, "config", None)
        run = getattr(args, "run", None)
        print("\n".join(render_error(exc, config=config and config.resolve(), run=run)), file=sys.stderr)
        if config is not None and REQUIRED_MARKER in str(exc):
            print_database_guidance(database_guidance(config.resolve(), error_text=str(exc)))
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
