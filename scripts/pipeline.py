#!/usr/bin/env python3
"""Small project/diagnostic helpers. All scientific scheduling stays in Snakemake."""

from __future__ import annotations

import argparse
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
# The project lock goes first: a locked project's command is handed to its locked release here,
# before the control modules below (some run code at import) are loaded from this checkout.
# control.lock imports only the standard library and control.identity.
from control import lock as project_lock

if __name__ == "__main__":
    try:
        project_lock.dispatch(REPO, sys.argv[1:])
    except project_lock.IdentityError as _problem:
        from control.errors import render_error

        _config = project_lock.config_argument(sys.argv[1:])
        print("\n".join(render_error(_problem, config=_config)), file=sys.stderr)
        raise SystemExit(2)

from control.append import check_state, refuse_changed_resume, request_append
from control.config import (
    ConfigError,
    DISCOVERED,
    MODULES,
    load_context,
    read_yaml,
    resolve,
)
from control.dbguide import REQUIRED_MARKER, build_guidance, render_guidance
from control.detach import follow_instructions, start_detached
from control.errors import REGISTRY, render_error
from control.identity import IdentityError, execution_environment, execution_record
from control.intake import intake_errors
from control.preflight import disk_errors
from control.keepgoing import WARNING as KEEP_GOING_WARNING, keep_going_requested
from control.rehearse import DEFAULT_PAIRS, build_rehearsal, describe as describe_rehearsal
from control.release import create_release, verify_release
from control.profile import verify_profile
from control.smoke import smoke_environments
from control.snapshot import freeze_configuration, source_assets
from control import doctor, envlock, intake_scan, methods, skills_install
from control.inspection import inspect_workflow, snakemake_base
from control.audit import render as render_audit, audit as run_audit, write_audit
from control.export import write_export
from control.crate import write_crate
from control.status import render_suggestion
from control.suggestions import project_suggestions
from control.project_files import write_project_files
from control.stages import load_stages, until_arguments
from control.native import check_native, split_native
from control.status import build_report, orphaned_jobs, recover_stale_guard, render_text

REMOVED_COMMANDS = {
    "release-guard": "release-guard was removed: `resume` now records an interrupted attempt and clears a "
    "stale guard itself (same host, dead pid). Run `status` for the exact command.",
    "migrate": "migrate was removed: configurations no longer declare defaults_contract, and each run "
    "records its effective configuration. Use your configuration as it is; set a new run.directory "
    "for a new run.",
}


STAGES = load_stages(REPO, MODULES)


def snakemake(repo, source, directory, args, native=True):
    """The Snakemake command; ``native=False`` leaves out --stage and the flags given after --."""
    return [
        *snakemake_base(repo, source, directory),
        *cores_option(args),
        *(
            until_arguments(STAGES, getattr(args, "stage", None), getattr(args, "enabled", None))
            if native
            else []
        ),
        *(getattr(args, "native", []) if native else []),
    ]


def cores_option(args):
    """An explicit --cores wins; otherwise a profile decides, and without a profile one core is used."""
    if args.cores is not None:
        return ["--cores", str(args.cores)]
    return [] if args.profile else ["--cores", "1"]


CONDA_CACHE_OPERATION_REFUSED = 97


def plan_with_conda_prefix(command, prefix):
    """Guard the cache in the controller that applies native flags and profiles."""
    snakemake_bin = Path(command[0]).resolve()
    interpreters = [snakemake_bin.with_name(name) for name in ("python", "python3")]
    try:
        with snakemake_bin.open("rb") as launcher:
            shebang = launcher.readline(512).decode(errors="replace").strip()
    except OSError:
        shebang = ""
    if shebang.startswith("#!"):
        interpreter = Path(shebang[2:].strip())
        if interpreter.is_absolute() and interpreter.name.startswith("python"):
            interpreters.insert(0, interpreter)
    python = next(
        (str(path) for path in interpreters if path.is_file() and os.access(path, os.X_OK)), sys.executable
    )
    # Snakemake's maintenance commands bypass dry-run. Intercept its dispatch after the native CLI
    # has merged profiles and parsed flags. The regular entry point still owns all other behavior.
    guard = f"""
import sys

try:
    from snakemake import cli
except ImportError as error:
    sys.exit(f"Cannot load Snakemake in {{sys.executable}}: {{error}}")

dispatch = cli.args_to_api

def guarded_dispatch(args, parser):
    if args.conda_cleanup_envs or args.conda_create_envs_only:
        sys.exit({CONDA_CACHE_OPERATION_REFUSED})
    return dispatch(args, parser)

cli.args_to_api = guarded_dispatch
cli.main()
"""
    status = subprocess.call(
        [python, "-P", "-c", guard, *command[1:], "--conda-prefix", str(prefix.resolve())]
    )
    if status == CONDA_CACHE_OPERATION_REFUSED:
        raise ConfigError(
            "Conda environment creation or cleanup can modify the cache even on a dry run. "
            "Use --list-conda-envs to inspect the cache.",
            code="RUN008",
        )
    return status


def print_notices(ctx):
    for notice in getattr(ctx, "notices", []):
        print(notice, file=sys.stderr)


def inspect_configuration(source, args):
    ctx = load_context(source, REPO)
    print_notices(ctx)
    result, data = inspect_workflow(lambda tmp: snakemake(REPO, source, tmp, args, native=False))
    error = (data or {}).get("error")
    if error:
        # Relay the error an input function raised, with the registered code it was raised with.
        problem = ConfigError(error["message"], code="RUN001")
        problem.code = error["code"] if error["code"] in REGISTRY else "RUN001"
        raise problem
    if result.returncode:
        raise ConfigError((result.stderr + result.stdout).strip(), code="RUN001")
    if data is None:
        raise ConfigError("Workflow did not produce inspection metadata", code="RUN001")
    # The workflow evaluated every enabled rule's input functions; adopt the paths it saw, so
    # intake and disk checks look at the same reads the jobs would read.
    ctx.input_paths |= {Path(path) for path in data["input_paths"]}
    data["input_paths"] = sorted({str(path) for path in ctx.input_paths})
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


def unlocked_project(command, ctx, source):
    """True when this `run` should write the project's first lock; otherwise a notice if unlocked.

    resume and add continue a run that its identity already ties to its code (IDN002): no notice.
    """
    if command not in project_lock.DISPATCHED or command in ("resume", "add"):
        return False
    if project_lock.find_lock(source) is not None:
        return False
    reason = None
    if command == "run":
        project = getattr(ctx, "project", None)
        if project is None or project_lock.has_history(project, getattr(ctx, "run", None)):
            reason = None if project is None else "the project has earlier runs"
        elif project not in source.parents:
            reason = f"the configuration is outside the project root {project}"
        else:
            reason = project_lock.checkout_problem(REPO)
            if reason is None:
                return True
    if getattr(ctx, "project", None) is not None:
        print(project_lock.unlocked_notice(ctx.project, source, reason), file=sys.stderr)
    return False


def report_problems(problems, config):
    """Print every preflight problem with its NEXT line; the caller decides whether to stop."""
    for problem in problems:
        print("\n".join(render_error(problem, config=config)), file=sys.stderr)


def project_id_of(args, project):
    import re

    valid_name = re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", project.name)
    return args.id or (project.name if valid_name else "study")


def new_project_lock_line(project, config, packaged_release):
    if packaged_release is not None:
        from control.module_release import install_project_release

        return install_project_release(REPO, project, packaged_release)
    return project_lock.lock_line_for_new_project(REPO, project, config)


def import_layout(args, project, packaged_release=None):
    """`init --import-layout LAYOUT --from-run DIR --from-stage NAME`: continue an earlier workflow's run."""
    from control import layout_import

    layout = layout_import.check_options(args, project)
    found = layout_import.scan(layout, args.from_run, args.from_stage)
    lock_existed = (project / project_lock.LOCK_NAME).exists()
    result = layout_import.write_project(
        REPO,
        project,
        found,
        args.recipe or layout_import.DEFAULT_RECIPE,
        project_id_of(args, project),
        pilot_samples=args.pilot_samples,
        pilot_votus=args.pilot_votus,
        no_mags=args.no_mags,
        command=["python", "scripts/pipeline.py", *getattr(args, "argv", [])],
    )
    write_project_files(project)
    config = result["config"]
    votus = f", {result['votus']} vOTUs" if result["votus"] else ""
    print(config)
    print(
        f"Imported {result['samples']} samples{votus} from stage {args.from_stage} of {layout.name} "
        f"({found.run}), read in place; record: {result['record']}. No analysis was launched."
    )
    if result["next_steps"]:
        print(f"Read {result['next_steps']} for the exact commands.")
    else:
        print(f"NEXT: python scripts/pipeline.py check --config {config}")
    if not lock_existed or packaged_release is not None:
        print(new_project_lock_line(project, config, packaged_release), file=sys.stderr)


def initialize(args):
    project = args.project.resolve()
    repo = REPO.resolve()
    packaged_modules = DISCOVERED and (repo / "release.json").is_file()
    managed_package = packaged_modules and repo.parent == project_lock.releases_of(project)
    if repo == project or repo in project.parents or (project in repo.parents and not managed_package):
        raise ConfigError(f"Project must be separate from the source repository: {project}", code="PRJ002")
    from control import adopt_products, layout_import

    packaged_release = None
    if packaged_modules:
        from control.module_release import project_release

        packaged_release = project_release(repo, project)
    if layout_import.requested(args):
        return import_layout(args, project, packaged_release)
    product_flags = [name for name in adopt_products.FLAGS if getattr(args, name, None)]
    if product_flags and not getattr(args, "recipe", None):
        raise ConfigError(
            "--catalog and the matrix flags need --recipe catalog-to-virome-ecology", code="CFG006"
        )
    if getattr(args, "recipe", None):
        from control.recipes import load_recipe, write_recipe_project

        products = None
        if product_flags:
            adopt_products.check_recipe(load_recipe(REPO, args.recipe))
            products = adopt_products.collect(args)

        config_path = write_recipe_project(REPO, project, args.recipe, project_id_of(args, project), products)
        write_project_files(project)
        print(config_path)
        print(f"Read {project / 'NEXT-STEPS.md'} for the exact commands; no analysis was launched.")
        print(new_project_lock_line(project, config_path, packaged_release), file=sys.stderr)
        return
    config_dir = project / "configs/default"
    if (config_dir / "config.yaml").exists():
        raise ConfigError("Configuration already exists; refusing overwrite", code="PRJ001")
    config_dir.mkdir(parents=True, exist_ok=True)
    templates = {path.name: path for path in (REPO / "config/modules").glob("*.yaml")}
    templates.update({f"{mod['name']}.yaml": mod["dir"] / "config.yaml" for mod in DISCOVERED})
    for name, path in templates.items():
        target = config_dir / "modules" / name
        target.parent.mkdir(exist_ok=True)
        if target.exists():
            raise ConfigError(f"Refusing overwrite: {target}", code="PRJ001")
        shutil.copyfile(path, target)
    project_id = project_id_of(args, project)
    config = {
        "schema_version": 1,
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
    write_project_files(project)
    print(config_dir / "config.yaml")
    print("Fill samples.tsv and explicitly enable desired modules; no analysis was launched.")
    print(new_project_lock_line(project, config_dir / "config.yaml", packaged_release), file=sys.stderr)


ADOPTED_FILES = ("samples.tsv", "site.yaml", "PLAN.md", ".gitignore", "NEXT-STEPS.md", "virostack.lock")


def adopt_folder(args):
    """`adopt`: write what an existing folder lacks (configuration, project files) and a report."""
    from control.project_adopt import scan, write_report

    project = args.project.resolve()
    if not project.is_dir():
        raise ConfigError(f"No such folder to adopt: {project}", code="PRJ005")
    present = lambda: {  # noqa: E731
        path
        for path in [*project.glob("configs/*/*.yaml"), *(project / name for name in ADOPTED_FILES)]
        if path.is_file()
    }
    before = present()
    configs = sorted(project.glob("configs/*/config.yaml"))
    if not configs:
        initialize(args)
        configs = sorted(project.glob("configs/*/config.yaml"))
    else:
        write_project_files(project)
    found = scan(project)
    report = write_report(project, found, configs[0] if configs else None, sorted(present() - before))
    print(report)
    print(
        f"Read {report.name}: {len(found['reads'])} read files, {len(found['sequences'])} sequence files found; "
        "nothing was moved or deleted.",
        file=sys.stderr,
    )
    return 0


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
    for flag in ("cores", "profile", "conda_prefix", "stage"):
        value = getattr(args, flag)
        if value is not None:
            forwarded += ["--" + flag.replace("_", "-"), str(value)]
    forwarded += [flag for flag, on in (("--detach", args.detach), ("--keep-going", args.keep_going)) if on]
    return main(forwarded + (["--", *args.native] if args.native else []))


def show_status(args):
    """One report (text, --json or --brief), or --watch until the run stops running."""
    if args.watch:
        from control.monitor import watch

        try:
            return watch(lambda: build_report(args.run, args.config, REPO), args.interval)
        except KeyboardInterrupt:
            print()
            return 130
    report = build_report(args.run, args.config, REPO)
    if args.json:
        print(json.dumps(report, indent=2))
    else:
        print(report["brief"] if args.brief else render_text(report))
    return 0


def interval_seconds(value):
    from control.monitor import MIN_INTERVAL

    seconds = int(value)
    if seconds < MIN_INTERVAL:
        raise argparse.ArgumentTypeError(f"--interval must be at least {MIN_INTERVAL} seconds")
    return seconds


def manage_skills(args):
    chosen = args.assistants or list(skills_install.DEFAULT_TARGETS)
    targets = tuple(skills_install.TARGETS) if "all" in chosen else tuple(dict.fromkeys(chosen))
    if args.dir:
        targets = targets[:1]
    act = skills_install.install if args.action == "install" else skills_install.inspect
    items = act(REPO, targets, args.dir.expanduser().resolve() if args.dir else None)
    print("\n".join(skills_install.report(items)))
    if args.action == "status" and any(item.state != "current" for item in items):
        print("Install or refresh: python scripts/pipeline.py skills install")
        return 1
    return 0


def write_lock(args):
    """`lock --config C` freezes this clean checkout; `lock --from-run RUN` pins the run's release."""
    if args.config is not None:
        if args.project or args.commit:
            raise ConfigError("--project and --commit go with --from-run, not --config", code="LCK010")
        project = project_lock.project_of_config(args.config)
        existing = project_lock.find_lock(args.config)
        if existing is not None:
            raise IdentityError(f"The project already has a lock: {existing}", code="LCK006")
        path, data = project_lock.lock_checkout(REPO, project)
        print(project_lock.describe(path, data))
        return 0
    path, data, note = project_lock.lock_from_run(REPO, args.from_run, args.project, args.commit)
    print(project_lock.describe(path, data))
    if note:
        print(note, file=sys.stderr)
    return 0


def upgrade(args):
    """Preview a checkout or package upgrade; --accept rewrites the lock."""
    path = project_lock.find_lock(args.config)
    if path is None:
        raise IdentityError(f"No project lock above {args.config.resolve()}", code="LCK007")
    lock = project_lock.read_lock(path)
    source, package_id = REPO, None
    if args.module_release is not None:
        from control.module_release import package_release_id

        source = args.module_release.expanduser().resolve()
        package_id = package_release_id(source)
    locked = project_lock.ensure_release(path.parent, lock, REPO)
    print(
        "\n".join(
            project_lock.upgrade_report(
                source,
                args.config,
                path,
                lock,
                locked,
                require_compatible=args.accept and package_id is not None,
            )
        )
    )
    if args.accept and (package_id or project_lock.release_id_of(source)) != lock["release_id"]:
        path, data = project_lock.accept_upgrade(source, path, lock, package_id=package_id)
        print("Accepted: " + project_lock.describe(path, data))
    return 0


class Parser(argparse.ArgumentParser):
    """After a hand-over to a locked release, an unknown flag may be newer than that release."""

    def error(self, message):
        locked = os.environ.get(project_lock.GUARD)
        if locked:
            message += (
                f" (this project is locked to release {locked[:12]} in its virostack.lock; flags added "
                "after that release need `python scripts/pipeline.py upgrade --config CONFIG` first)"
            )
        super().error(message)


def main(argv=None):
    parser = Parser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    init = sub.add_parser("init", help="Create an editable project configuration without overwriting files")
    init.add_argument("--project", required=True, type=Path)
    init.add_argument("--id")
    init.add_argument("--assay", choices=["metagenome", "virome"], default="metagenome")
    init.add_argument(
        "--recipe",
        help="Start from a recipe: a name in config/recipes (for example reads-to-votu-abundance) "
        "or the path to a recipe .yaml file",
    )
    init.add_argument("--catalog", type=Path, help="Existing vOTU representatives FASTA (catalog recipes)")
    init.add_argument("--abundance-dir", type=Path, help="Directory with the four votu_*.tsv matrices")
    for flag in ("--counts", "--tpm", "--rpkm", "--mean-depth"):
        init.add_argument(flag, type=Path, help="Existing abundance matrix (all four or none)")
    init.add_argument(
        "--members",
        type=Path,
        help="Existing member manifest, members.tsv form (joint_id, sample_id; with --clusters)",
    )
    init.add_argument(
        "--clusters",
        type=Path,
        help="Existing clusters table: representative<TAB>members; each member once, with a manifest row (CFG021)",
    )
    init.add_argument(
        "--import-layout",
        type=Path,
        metavar="LAYOUT",
        help="Continue a run of an earlier workflow described by this layout file "
        "(docs/usage/import-layouts.md); its files are read in place",
    )
    init.add_argument("--from-run", type=Path, metavar="DIR", help="With --import-layout: the earlier run")
    init.add_argument(
        "--from-stage", metavar="NAME", help="With --import-layout: the layout's stage to continue from"
    )
    init.add_argument("--pilot-samples", type=int, help="With --import-layout: pilot on the first K samples")
    init.add_argument(
        "--pilot-votus", type=int, help="With --import-layout: pilot on the first N vOTUs of the catalog"
    )
    init.add_argument(
        "--no-mags", action="store_true", help="With --import-layout: leave the MAG modules off"
    )
    adopt_cmd = sub.add_parser(
        "adopt", help="Bring an existing analysis folder under the project layout; moves and deletes nothing"
    )
    adopt_cmd.add_argument("--project", required=True, type=Path)
    adopt_cmd.add_argument("--id")
    adopt_cmd.add_argument("--assay", choices=["metagenome", "virome"], default="metagenome")
    adopt_cmd.add_argument("--recipe", help="Configuration from this recipe when the folder has none")
    release = sub.add_parser("release", help="Freeze execution sources outside the source tree")
    release.add_argument("--output", type=Path, required=True)
    release.add_argument(
        "--module-dir",
        type=Path,
        action="append",
        default=[],
        metavar="PATH",
        help="Include a trusted local module directory in the frozen release; repeat as needed",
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
    helps = {"add": "Append newly enabled modules to a finished run (same run directory, new attempt)"}
    for name in ("check", "plan", "snapshot", "prepare", "run", "resume", "add"):
        cmd = sub.add_parser(name, help=helps.get(name))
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
        if name in ("plan", "run", "resume"):
            cmd.add_argument(
                "--stage",
                choices=[stage for stage, _ in STAGES],
                help="Stop once this stage and every earlier one are done (config/stages.yaml); "
                "continue later with resume --stage NEXT, or resume without --stage for the rest",
            )
        if name in ("run", "resume", "add"):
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
        if name in ("run", "resume"):
            cmd.add_argument(
                "--skip-orphan-check",
                action="store_true",
                help="Only after confirming with squeue that no job of the interrupted attempt runs, when sacct cannot be asked",
            )
        if name == "resume":
            cmd.add_argument(
                "--unlock",
                action="store_true",
                help="Remove a leftover Snakemake lock first; refused while a controller or its Slurm jobs are alive",
            )
            cmd.add_argument(
                "--adopt-release",
                action="store_true",
                help="Continue this unfinished run with the code resume uses now; refused unless the changed "
                "files belong only to modules without products and no environment changed",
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
        "diagnose",
        help="Write one private support bundle (PROJECT/support/CASE) without reads, env vars or full logs",
    )
    diagnose.add_argument("--run", required=True, type=Path)
    diagnose.add_argument(
        "--project", type=Path, help="Project directory; default: the project root the run recorded"
    )
    diagnose.add_argument("--case", help="Case name; default: case-<UTC time>")
    status = sub.add_parser("status", help="Read-only report of a run's state and the next safe command")
    status.add_argument("--run", required=True, type=Path)
    status.add_argument("--config", type=Path, help="Editable configuration, to detect changes since the run")
    shape = status.add_mutually_exclusive_group()
    shape.add_argument("--json", action="store_true", help="Report as JSON (docs/usage/status-schema.md)")
    shape.add_argument("--brief", action="store_true", help="One line for a progress update; ends with NEXT")
    shape.add_argument("--watch", action="store_true", help="Refresh the brief line until the run stops")
    status.add_argument(
        "--interval",
        type=interval_seconds,
        default=60,
        help="Seconds between --watch refreshes (default 60, at least 5)",
    )
    pin = sub.add_parser("lock", help="Pin a project to one frozen release (PROJECT/virostack.lock)")
    pin_source = pin.add_mutually_exclusive_group(required=True)
    pin_source.add_argument(
        "--config", type=Path, help="Freeze this clean checkout and lock the configuration's project to it"
    )
    pin_source.add_argument("--from-run", type=Path, help="Lock the project to the release this run used")
    pin.add_argument(
        "--project", type=Path, help="With --from-run: project directory (default: from the run's release)"
    )
    pin.add_argument(
        "--commit",
        help="With --from-run: git commit the run's release was frozen from (checked by rebuilding)",
    )
    move = sub.add_parser("upgrade", help="Preview a locked project's release upgrade")
    move.add_argument("--config", type=Path, required=True)
    move.add_argument(
        "--module-release", type=Path, metavar="RELEASE", help="Select a verified local module package"
    )
    move.add_argument(
        "--accept", action="store_true", help="Rewrite the lock to the selected release and record it"
    )
    intake = sub.add_parser("intake", help="Propose a sample table from a sequencing delivery, then build it")
    intake_actions = intake.add_subparsers(dest="action", required=True)
    scan_cmd = intake_actions.add_parser(
        "scan", help="Read-only: propose units.tsv and report.md for delivery folders"
    )
    scan_cmd.add_argument("directories", nargs="+", type=Path)
    scan_cmd.add_argument("--project", type=Path, required=True)
    scan_cmd.add_argument("--batch", help="Name of this delivery (default: the first folder's name)")
    build_cmd = intake_actions.add_parser(
        "build", help="Write samples.tsv from a confirmed units.tsv, merging multi-unit samples"
    )
    build_cmd.add_argument("--project", type=Path, required=True)
    build_cmd.add_argument("--units", type=Path, required=True)
    build_cmd.add_argument("--samples", type=Path, help="Sample table to write (default PROJECT/samples.tsv)")
    build_cmd.add_argument("--replace", action="store_true", help="Rewrite an existing sample table")
    methods_cmd = sub.add_parser(
        "methods", help="Methods draft, software list and citations from a run's records"
    )
    methods_cmd.add_argument("--run", type=Path, required=True)
    methods_cmd.add_argument(
        "--output", type=Path, help="Directory to write (default PROJECT/methods/RUN_NAME next to runs/)"
    )
    audit_cmd = sub.add_parser(
        "audit", help="Read-only checks over a finished run's product tables, with suggested wording"
    )
    audit_cmd.add_argument("--run", type=Path, required=True)
    audit_cmd.add_argument(
        "--output", type=Path, help="Directory to write (default PROJECT/audit/RUN_NAME next to runs/)"
    )
    export_cmd = sub.add_parser(
        "export", help="Submission package: methods, databases, audit, product tables, data availability"
    )
    export_cmd.add_argument("--run", type=Path, required=True)
    export_cmd.add_argument(
        "--output", type=Path, help="Directory to write (default PROJECT/export/RUN_NAME next to runs/)"
    )
    crate_cmd = sub.add_parser("crate", help="RO-Crate metadata of a finished run, from its records")
    crate_cmd.add_argument("--run", type=Path, required=True)
    crate_cmd.add_argument(
        "--output", type=Path, help="Directory to write (default PROJECT/crate/RUN_NAME next to runs/)"
    )
    crate_cmd.add_argument(
        "--license", help="Licence of the run's results, a URL or a name (default: a 'not stated' note)"
    )
    claims_cmd = sub.add_parser(
        "claims", help="Flag wording in a draft that is stronger than the claims allow"
    )
    claims_cmd.add_argument("--text", type=Path, required=True)
    sensitivity_cmd = sub.add_parser(
        "sensitivity",
        help="Write a configuration variant with one module setting changed (new run directory)",
    )
    sensitivity_cmd.add_argument("--config", type=Path, required=True)
    sensitivity_cmd.add_argument("--set", dest="setting", required=True, help="MODULE.KEY=VALUE (YAML value)")
    sensitivity_cmd.add_argument("--run", dest="run_dir", required=True, help="run.directory of the variant")
    sensitivity_cmd.add_argument(
        "--label", default="variant", help="Suffix of the new file (CONFIG.LABEL.yaml)"
    )
    compare_cmd = sub.add_parser("compare", help="Compare the headline results of two finished runs")
    compare_cmd.add_argument("--run", dest="runs", type=Path, action="append", required=True)
    compare_cmd.add_argument("--output", type=Path, required=True)
    compare_cmd.add_argument(
        "--samples", choices=("all", "shared"), default="all", help="Sample scope for statistics"
    )
    check_machine = sub.add_parser(
        "doctor", help="Read-only readiness check of this machine (and a project's site card)"
    )
    check_machine.add_argument("--project", type=Path, help="Project directory whose site.yaml to check")
    envs = sub.add_parser("envs", help="Lock rule environments into pin files, or show which are locked")
    envs.add_argument("action", choices=["lock", "status"])
    envs.add_argument("--conda-prefix", type=Path, help="Where Snakemake built the environments (lock)")
    envs.add_argument(
        "--platform", default="linux-64", help="Conda platform of the pin files (default linux-64)"
    )
    envs.add_argument("--only", action="append", help="Lock only this environment (repeatable)")
    skills = sub.add_parser(
        "skills", help="Install the assistant skills of this checkout, or show whether they are installed"
    )
    skills.add_argument("action", choices=["install", "status"])
    skills.add_argument(
        "--for",
        dest="assistants",
        choices=[*skills_install.TARGETS, "all"],
        action="append",
        help="Assistant skill directory: claude (~/.claude/skills), agents (~/.agents/skills, current Codex "
        "and others), codex-legacy (~/.codex/skills), all; default claude and agents",
    )
    skills.add_argument(
        "--dir",
        type=Path,
        help="Write into this skills directory instead (for example a project's .claude/skills)",
    )
    words = argv if argv is not None else sys.argv[1:]
    removed = REMOVED_COMMANDS.get(words[0]) if words else None
    if removed:
        print(removed, file=sys.stderr)
        return 2
    words, native = split_native(list(words))
    args = parser.parse_args(words)
    args.argv = list(words)
    args.native = []
    if native and args.command not in ("plan", "run", "resume", "add"):
        parser.error("native Snakemake flags after -- work only with plan, run, resume and add")
    known = {}
    try:
        args.native = check_native(native, args.command)
        if getattr(args, "stage", None) and any(
            word.split("=")[0] in ("--until", "-U") for word in args.native
        ):
            raise ConfigError("Use either --stage or a native --until, not both", code="RUN008")
        if args.command == "status":
            return show_status(args)
        if args.command == "skills":
            return manage_skills(args)
        if args.command == "lock":
            return write_lock(args)
        if args.command == "upgrade":
            return upgrade(args)
        if args.command == "claims":
            from control.claims import check_text, load_claims, render as render_claims

            findings = check_text(args.text.read_text(), load_claims(REPO))
            print("\n".join(render_claims(findings, str(args.text))))
            return 1 if findings else 0
        if args.command == "sensitivity":
            from control.sensitivity import vary

            setting, _, value = args.setting.partition("=")
            path = vary(args.config, setting, value, args.run_dir, args.label, REPO)
            print(path)
            print(
                f"NEXT: reuse what the change does not affect: {project_lock.PIPELINE} extend --from-run "
                f"FINISHED_RUN --config {path} --output EXTENDED.yaml --run {args.run_dir} --dry-run; after "
                f"both runs finish: {project_lock.PIPELINE} compare --run FINISHED_RUN --run {args.run_dir} "
                "--output DIR",
                file=sys.stderr,
            )
            return 0
        if args.command == "compare":
            from control.sensitivity import write_comparison

            if len(args.runs) != 2:
                parser.error("compare takes exactly two --run")
            print(
                "\n".join(
                    map(
                        str,
                        write_comparison(
                            *[r.resolve() for r in args.runs],
                            args.output.resolve(),
                            sample_scope=args.samples,
                        ),
                    )
                )
            )
            return 0
        if args.command in ("methods", "audit", "export", "crate"):
            run = args.run.resolve()
            out = args.output or (
                run.parent.parent / args.command / run.name if run.parent.name == "runs" else None
            )
            if out is None:
                parser.error(f"{args.command} needs --output when the run is not under PROJECT/runs/")
            write = {
                "methods": methods.write_methods,
                "audit": write_audit,
                "export": write_export,
                "crate": write_crate,
            }
            extra = {"licence": args.license} if args.command == "crate" else {}
            print("\n".join(map(str, write[args.command](run, out.resolve(), REPO, **extra))))
            if args.command == "audit":
                print("\n".join(render_audit(run_audit(run, REPO))), file=sys.stderr)
            return 0
        if args.command == "intake":
            project = args.project.resolve()
            if args.action == "scan":
                directories = [path.resolve() for path in args.directories]
                batch = args.batch or directories[0].name
                written = intake_scan.write_proposal(
                    intake_scan.scan(directories), directories, project / "intake" / batch
                )
                print("\n".join(map(str, written)))
                print("Resolve report.md with the user, edit units.tsv, then `intake build`.")
                return 0
            samples = (args.samples or project / "samples.tsv").resolve()
            print("\n".join(intake_scan.build(args.units.resolve(), project, samples, args.replace)))
            return 0
        if args.command == "doctor":
            findings = doctor.run_checks(REPO, args.project.resolve() if args.project else None)
            print("\n".join(doctor.render(findings)))
            return 1 if any(item.state == doctor.MISSING for item in findings) else 0
        if args.command == "envs":
            if args.action == "lock" and not args.conda_prefix:
                parser.error("envs lock needs --conda-prefix")
            items = (
                envlock.lock(REPO, args.conda_prefix.resolve(), args.platform, args.only)
                if args.action == "lock"
                else envlock.status(REPO, args.platform)
            )
            print("\n".join(envlock.report(items)))
            return 0
        if args.command == "init":
            initialize(args)
            return 0
        if args.command == "adopt":
            return adopt_folder(args)
        if args.command == "release":
            if args.module_dir:
                from control.module_release import release_with_modules

                print(release_with_modules(REPO, args.output, args.module_dir))
            else:
                print(create_release(REPO, args.output))
            return 0
        if args.command == "extend":
            extend(args)
            return 0
        if args.command == "diagnose":
            from control.diagnostics import create_case

            case = create_case(args.project, args.run, args.case, REPO)
            print(case)
            print(f"Read {case / 'summary.md'} first; review the bundle before sharing it.")
            return 0
        source = args.config.resolve()
        if args.cores is not None and args.cores < 1:
            raise ConfigError("--cores must be positive", code="RUN002")
        if getattr(args, "rehearse", False):
            return rehearse(args, source)
        ctx, inspection = inspect_configuration(source, args)
        args.enabled = inspection.get("modules")
        known["run"] = getattr(ctx, "run", None)
        first_lock = unlocked_project(args.command, ctx, source)
        if args.command == "snapshot":
            print(freeze_configuration(ctx))
            return 0
        if args.command == "check":
            inspection["database_guidance"] = database_guidance(source, inspection)
            problems = intake_errors(ctx)
            try:
                # The same external-source rules run and prepare apply, reported now rather than later.
                source_assets(ctx)
            except IdentityError as exc:
                problems.append(exc)
            inspection["intake_problems"] = [{"code": item.code, "message": str(item)} for item in problems]
            ok = not (inspection["missing_paths"] or problems)
            locked = project_lock.find_lock(source) is not None
            inspection["suggestions"] = project_suggestions("check", source, ok, locked)
            print(json.dumps(inspection, indent=2))
            print_database_guidance(inspection["database_guidance"])
            report_problems(problems, source)
            for item in inspection["suggestions"]:
                print(render_suggestion(item), file=sys.stderr)
            return 0 if ok else 2
        if args.command == "prepare" and not args.execute:
            print(json.dumps(inspection, indent=2))
            print(
                "Use --execute to create environments. Prepare databases separately using the documented database workflow."
            )
            return 0
        if args.command == "resume" and not (ctx.run / "provenance/run.json").is_file():
            raise ConfigError("No owned run to resume; use run for a new run directory", code="RUN003")
        if inspection["missing_paths"] and args.command in ("plan", "run", "resume", "add"):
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
                status = (
                    plan_with_conda_prefix(command, args.conda_prefix)
                    if args.conda_prefix is not None
                    else subprocess.call(command)
                )
            locked = project_lock.find_lock(source) is not None
            ok = status == 0 and not inspection["missing_paths"]
            for item in project_suggestions("plan", source, ok, locked):
                print(render_suggestion(item), file=sys.stderr)
            return status
        if args.command in ("run", "resume") and (ctx.run / "provenance/run.json").is_file():
            refuse_changed_resume(ctx.run, ctx)
        if args.command == "add":
            check_state(ctx.run)
        if args.command in ("run", "resume", "add"):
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
            if first_lock:
                data = project_lock.new_lock(repo.name, project_lock.head_commit(REPO))
                path = project_lock.write_lock(ctx.project, data)
                print(project_lock.describe(path, data) + " (first run of this project)", file=sys.stderr)
        if args.command == "add":
            added = request_append(ctx, repo)
            print("Appending to " + str(ctx.run) + ": " + ", ".join(added), file=sys.stderr)
        if args.command == "resume" and args.adopt_release:
            from control.adopt import request_adoption

            enabled = [name for name in ctx.config["modules"] if ctx.enabled(name)]
            adoption = request_adoption(ctx.run, repo, enabled, repo)
            moved = len(adoption.get("moved_files") or [])
            print(
                f"Adopting release {Path(adoption['to_release']).name[:12]} into {ctx.run} (changed: "
                + (", ".join(adoption["affected_modules"]) or "none")
                + (f"; {moved} files moved with the same content" if moved else "")
                + "); the attempt records it",
                file=sys.stderr,
            )
        if args.command == "resume":
            event = recover_stale_guard(ctx.run)
            if event is not None:
                print(
                    f"Recorded the interrupted attempt and cleared its stale guard: {event}", file=sys.stderr
                )
        if args.command in ("run", "resume") and (ctx.run / "provenance/run.json").is_file():
            active, unverified = orphaned_jobs(ctx.run)
            if active:
                raise IdentityError(
                    "Slurm jobs submitted by the interrupted attempt are still active: " + ", ".join(active),
                    code="IDN012",
                )
            if unverified and not args.skip_orphan_check:
                raise IdentityError(
                    "Slurm could not be asked (sacct missing or failed) about jobs of the interrupted "
                    f"attempt: {', '.join(unverified)}; confirm with `squeue -j {','.join(unverified)}` "
                    "that none is running, then rerun with --skip-orphan-check",
                    code="IDN012",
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
        if getattr(args, "unlock", False):
            # Reached only after the guard was recovered or found absent and no submitted job is alive.
            if (ctx.run / ".writer").exists():
                raise IdentityError("A writer guard is present; run status first", code="IDN005")
            unlocked = subprocess.call(snakemake(repo, source, ctx.run, args, native=False) + ["--unlock"])
            if unlocked:
                return unlocked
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
        if args.command in ("run", "resume"):
            from control.adopt import adopted_rerun_arguments

            command += adopted_rerun_arguments(ctx.run, getattr(args, "native", []))
        # The attempt records these, so `status` can print a resume or add that runs the same way.
        env = execution_environment(execution_record(args.profile, args.cores, args.conda_prefix))
        if args.detach:
            started = start_detached(command, ctx.run, args.config.resolve(), env=env)
            print("\n".join(follow_instructions(started)))
            return 0
        return subprocess.call(command, env=env)
    except (ConfigError, IdentityError, OSError, ValueError) as exc:
        config = getattr(args, "config", None)
        run = getattr(args, "run", None) or known.get("run")
        print("\n".join(render_error(exc, config=config and config.resolve(), run=run)), file=sys.stderr)
        if config is not None and REQUIRED_MARKER in str(exc):
            print_database_guidance(database_guidance(config.resolve(), error_text=str(exc)))
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
