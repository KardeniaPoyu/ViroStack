"""Bring an existing analysis folder under the project layout (``pipeline.py adopt --project DIR``).

Nothing is moved, renamed or deleted. ``adopt`` writes what is missing (a configuration through
``init``, ``site.yaml``, ``PLAN.md``, ``.gitignore``) and ``ADOPT-REPORT.md``, which lists what the folder
already holds and the next steps: read files go through ``intake scan`` into ``samples.tsv``; existing
assemblies and viral catalogs become inputs in the configuration (``contigs`` column, ``inputs``); old
result folders stay where they are and are not treated as ViroStack products.
"""

from __future__ import annotations

from pathlib import Path

from lib.legacy_routing import route_for_method

READS = (".fastq", ".fq", ".fastq.gz", ".fq.gz")
SEQUENCES = (".fa", ".fna", ".fasta", ".fa.gz", ".fna.gz", ".fasta.gz")
TABLES = (".tsv", ".csv", ".txt")
SKIPPED = {".git", ".workflow", "runs", "support", ".snakemake", "configs", "__pycache__"}
REPORT = "ADOPT-REPORT.md"
SHOWN = 15


def kind(path: Path) -> str | None:
    name = path.name.lower()
    if name.endswith(READS):
        return "reads"
    if name.endswith(SEQUENCES):
        return "sequences"
    if name.endswith(TABLES):
        return "tables"
    return None


def scan(project: Path) -> dict[str, list[Path]]:
    """Read files, sequence files and tables under ``project`` (relative paths), skipping run state."""
    found: dict[str, list[Path]] = {"reads": [], "sequences": [], "tables": []}
    for path in sorted(project.rglob("*")):
        relative = path.relative_to(project)
        if any(part in SKIPPED for part in relative.parts) or not path.is_file():
            continue
        category = kind(path)
        if category:
            found[category].append(relative)
    return found


def listing(paths: list[Path]) -> list[str]:
    lines = [f"- `{path}`" for path in paths[:SHOWN]]
    if len(paths) > SHOWN:
        lines.append(f"- ... and {len(paths) - SHOWN} more")
    return lines or ["- none found"]


def write_report(
    project: Path, found: dict[str, list[Path]], config: Path | None, written: list[Path]
) -> Path:
    read_dirs = sorted({str(project / path.parent) for path in found["reads"]})
    lines = [
        "# Adoption report",
        "",
        "Written by `pipeline.py adopt`. Nothing in this folder was moved, renamed or deleted.",
        "",
        "## Written now",
        "",
        *([f"- `{path.relative_to(project)}`" for path in written] or ["- nothing (all files existed)"]),
        "",
        "## Found",
        "",
        f"Read files ({len(found['reads'])}):",
        "",
        *listing(found["reads"]),
        "",
        f"Sequence files ({len(found['sequences'])}; assemblies, candidates or catalogs?):",
        "",
        *listing(found["sequences"]),
        "",
        f"Tables ({len(found['tables'])}):",
        "",
        *listing(found["tables"]),
        "",
        "## Next steps",
        "",
        "1. Build `samples.tsv` from the read folders with "
        f"`python scripts/pipeline.py intake scan {' '.join(read_dirs) or 'DELIVERY_DIR'} --project {project}`, "
        "review `report.md` with the people who know the samples, then `intake build`.",
        "2. Existing assemblies go in the `contigs` column of `samples.tsv`; an existing viral catalog goes "
        f"in `inputs.{route_for_method('catalog')['name']}` of the configuration; old result folders are not ViroStack products.",
        f"3. Edit `{config.relative_to(project) if config else 'configs/NAME/config.yaml'}`, then "
        f"`python scripts/pipeline.py check --config {config or 'CONFIG'}`.",
        "4. Put the project under git if it is not (`git init`): commit `configs/`, `samples.tsv`, "
        "`PLAN.md`, `site.yaml` and `virostack.lock`; `.gitignore` keeps reads and runs out. Tag the commit "
        "a run starts from as `run/RUN_NAME` (see docs/usage/running.md, Project layout and git).",
        "",
    ]
    path = project / REPORT
    path.write_text("\n".join(lines))
    return path
