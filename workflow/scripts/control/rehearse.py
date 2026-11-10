"""Rehearsal: run the selected DAG to its end on a tiny subsample, in a separate project area.

Errors that appear only at the tail of a multi-day DAG (summaries, gates, wiring; P26) are cheap to
find if the whole DAG runs once on a few thousand read pairs. The rehearsal never writes into the
real run: it gets its own configuration, samples table, subsampled reads and run directory under
``PROJECT/.workflow/rehearsal/``.

Limits (also in the skills): only the ``read1``/``read2`` columns are subsampled; contigs,
viral candidates, other ``inputs`` and databases are used as given, so a module that needs a large
database still needs it. Tiny inputs can make a tool legitimately find nothing; a rehearsal
proves the wiring, not the science.
"""
from __future__ import annotations

import copy
import csv
import gzip
from datetime import datetime, timezone
from pathlib import Path
from typing import IO

import yaml

from control.config import ConfigError, Context

DEFAULT_PAIRS = 20000
AREA = ".workflow/rehearsal"
READ_COLUMNS = ("read1", "read2")


def open_text(path: Path) -> IO[str]:
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", errors="replace")
    return open(path, "rt", errors="replace")


def subsample_fastq(source: Path, target: Path, pairs: int) -> int:
    """Write the first ``pairs`` records of a FASTQ to a gzip file; returns the records written."""
    written = 0
    target.parent.mkdir(parents=True, exist_ok=True)
    try:
        with open_text(Path(source)) as handle, gzip.open(target, "wt") as out:
            while written < pairs:
                record = [handle.readline() for _ in range(4)]
                if not record[0]:
                    break
                if not record[0].startswith("@") or not record[3]:
                    raise ConfigError(f"{source} is not a FASTQ file near record {written + 1}",
                                      code="RUN007")
                out.writelines(record)
                written += 1
    except (OSError, EOFError) as exc:
        raise ConfigError(f"Cannot read reads {source}: {exc}", code="RUN007") from exc
    if written == 0:
        raise ConfigError(f"{source} has no FASTQ records", code="RUN007")
    return written


def sample_header(ctx: Context) -> list[str]:
    path = ctx.config.get("samples")
    with Path(path).open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t").fieldnames or [])


def write_samples(ctx: Context, area: Path, pairs: int) -> tuple[Path, dict[str, int]]:
    """Samples table whose read columns point at subsampled copies; returns the table and counts."""
    header = sample_header(ctx)
    rows = []
    counts = {}
    for name, row in ctx.sample_rows.items():
        new = dict(row)
        if row.get("read1") and row.get("read2"):
            for column in READ_COLUMNS:
                target = area / "reads" / f"{name}_{column}.fastq.gz"
                counts[name] = subsample_fastq(Path(row[column]), target, pairs)
                new[column] = str(target)
        rows.append(new)
    if not counts:
        raise ConfigError("No sample has both read1 and read2 to subsample", code="RUN007")
    table = area / "samples.tsv"
    with table.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=header, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    return table, counts


def rehearsal_config(ctx: Context, area: Path, samples: Path) -> dict:
    """The effective configuration with samples and run directory replaced; nothing else changes."""
    config = {
        "schema_version": 1,
        "defaults_contract": ctx.config["defaults_contract"],
        "project": copy.deepcopy(ctx.config["project"]),
        "assay": ctx.config["assay"],
        "samples": str(samples),
        "run": {"directory": str(area / "run")},
        "inputs": copy.deepcopy(ctx.config["inputs"]),
        "modules": copy.deepcopy(ctx.config["modules"]),
    }
    if ctx.config.get("databases"):
        databases = area / "databases.yaml"
        databases.write_text(yaml.safe_dump(copy.deepcopy(ctx.config["databases"]), sort_keys=True))
        config["databases"] = str(databases)
    if ctx.config.get("reuse"):
        config["reuse"] = copy.deepcopy(ctx.config["reuse"])
    return config


def build_rehearsal(ctx: Context, repo: Path, pairs: int = DEFAULT_PAIRS,
                    stamp: str | None = None) -> dict:
    """Create the rehearsal area and its configuration; returns paths and per-sample read counts."""
    stamp = stamp or datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    area = ctx.project / AREA / f"{ctx.run.name}-{stamp}"
    if area.exists():
        raise ConfigError(f"Rehearsal area already exists: {area}", code="RUN007")
    area.mkdir(parents=True)
    samples, counts = write_samples(ctx, area, pairs)
    config = rehearsal_config(ctx, area, samples)
    path = area / "config.yaml"
    path.write_text(yaml.safe_dump(config, sort_keys=False))
    Context(config, path, repo)
    return {"area": area, "config": path, "run": area / "run", "reads": counts, "pairs": pairs}


def describe(info: dict, real_run: Path) -> list[str]:
    reads = ", ".join(f"{name}: {count}" for name, count in sorted(info["reads"].items()))
    return [
        f"REHEARSAL on at most {info['pairs']} read pairs per sample ({reads}).",
        f"Rehearsal run directory: {info['run']}",
        f"The real run directory {real_run} is not touched.",
        "Limits: contigs, other inputs and databases are used as given; a pass proves wiring, "
        "not scientific results.",
    ]
