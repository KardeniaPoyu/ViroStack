"""`pipeline.py extend --from-run`: a new run that explicitly reuses a finished run's products."""

from __future__ import annotations

from pathlib import Path

from control.config import ConfigError, Context, load_context, resolve
from control.identity import IdentityError
from control.reuse import decide_all
from control.reuse_source import load_source
from control.reuse_table import load_table
from control.reuse_write import (
    Outputs,
    accepted,
    build,
    output_paths,
    render_preview,
    render_summary,
    validate,
    write_all,
)


def inside(path: Path, parent: Path) -> bool:
    return path == parent or parent in path.parents


def check_locations(
    repo: Path, source_run: Path, new_run: Path, config_in: Path, outputs: Outputs, ctx: Context
) -> None:
    for path in (outputs.config, outputs.record, outputs.samples):
        if inside(path, repo) or inside(path, source_run) or inside(path, new_run) or path == config_in:
            raise ConfigError(
                f"Extension output must be a new file outside the repository and both " f"runs: {path}",
                code="REU005",
            )
    if inside(new_run, source_run) or inside(source_run, new_run) or inside(new_run, repo):
        raise ConfigError(
            f"The new run must not contain, sit inside or equal the source run " f"({source_run}): {new_run}",
            code="REU005",
        )
    if (new_run / "provenance").exists():
        raise ConfigError(f"The new run directory already holds a run: {new_run}", code="REU005")
    existing = [path for path in (outputs.config, outputs.record, outputs.samples) if path.exists()]
    if existing:
        raise ConfigError(
            "Extension output already exists; refusing overwrite: "
            + ", ".join(str(path) for path in existing),
            code="REU006",
        )


def extend_run(
    repo: Path,
    source_run: Path,
    config_in: Path,
    output: Path,
    run: Path,
    requested: list[str] | None,
    dry_run: bool = False,
    detail: bool = False,
) -> list[str]:
    """Plan, validate and (unless dry_run) write; returns the summary lines to print.

    A dry run returns one screen; ``detail`` adds the files, checksums and every reason to it."""
    repo = Path(repo).resolve()
    config_in = Path(config_in).resolve()
    outputs = output_paths(Path(output).resolve())
    source = load_source(source_run)
    ctx = load_context(config_in, repo)
    new_run = resolve(str(run), ctx.project)
    check_locations(repo, source.run, new_run, config_in, outputs, ctx)
    table = load_table(repo)
    decisions = decide_all(ctx, source, repo, table, requested)
    chosen = accepted(decisions)
    if not chosen:
        reasons = [f"{name}: {text}" for name, item in decisions.items() for _, text in item.reasons]
        raise IdentityError("Nothing could be reused:\n  " + "\n  ".join(reasons), code="REU009")
    proposed, samples_text, record = build(ctx, source, config_in, new_run, decisions, outputs)
    validate(proposed, samples_text, record, outputs.config, repo)
    lines = render_summary(source, new_run, decisions, outputs, dry_run, table)
    if dry_run:
        preview = render_preview(ctx, source, new_run, decisions, table)
        closing = ["", *lines] if detail else ["Files and every reason: add --detail.", lines[-1]]
        return preview + closing
    write_all(proposed, samples_text, record, outputs, source)
    return lines
