"""Continue an mp75 run in ViroStack: `init --from-mp75 MP75_RUN --from-stage {stage1,stage2}`.

stage1 imports mp75's per-sample Stage 1 products (reads, assembly, viral candidates) through the samples
table and turns off qc, host_filter, assembly and viral_detection; ViroStack runs its own CheckV and
clustering on the candidates. stage2 also imports the vOTU catalog, its clusters and members and the four
abundance matrices (bound as `init --catalog ... --abundance-dir ...` binds them, control.adopt_products)
and turns off viral_quality, viral_catalog, viral_abundance and sample_summary as well.

The layout is that of the mp75 workflow (workflow/microplastic_75/ in the mp75 repository):
rules/01_reads.smk writes samples/S/01_qc/clean_{1,2}.fq.gz and samples/S/02_host_filter/analysis_{1,2}.fq.gz
with host_filter.tsv (without a host reference the analysis files are links to the clean ones), 02_assembly.smk
samples/S/03_assembly/final.contigs.fa, 03_viruses.smk samples/S/04_viral_detection/viral_candidates.fa and
viral_candidates.provenance.tsv (an empty FASTA when no tool found a candidate), 04_catalog.smk catalog/,
05_abundance.smk abundance/, and compatibility.smk the markers stages/stage1_per_sample.done.tsv and
stages/stage2_catalog.done.tsv.

Everything is checked before anything is written. mp75 files are read where they are, never copied or
changed; a pilot writes subsets of the tables as new files under the project. The import is recorded in
inputs/imported-from-mp75.json (path, size, mtime; SHA-256 of the small tables).
"""

from __future__ import annotations

import csv
import json
import re
import shlex
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from types import SimpleNamespace
from typing import Any

from control.config import ConfigError
from control.identity import file_hash

DEFAULT_RECIPE = "reads-to-virome-ecology"
STAGES = ("stage1", "stage2")
STAGE_TITLE = {"stage1": "Stage 1", "stage2": "Stage 2"}
MARKERS = {
    "stage1": ("stages/stage1_per_sample.done.tsv", "stage1_per_sample"),
    "stage2": ("stages/stage2_catalog.done.tsv", "stage2_catalog"),
}
ANALYSIS_READS = "02_host_filter/analysis_{}.fq.gz"
CLEAN_READS = "01_qc/clean_{}.fq.gz"
HOST_REPORT = "02_host_filter/host_filter.tsv"
PASSTHROUGH = "passthrough_no_host_reference"
CONTIGS = "03_assembly/final.contigs.fa"
CANDIDATES = "04_viral_detection/viral_candidates.fa"
PROVENANCE = "04_viral_detection/viral_candidates.provenance.tsv"
CATALOG = "catalog/votu_representatives.fa"
CLUSTERS = "catalog/votu_clusters.tsv"
MEMBERS = "catalog/all_samples_viral_candidates.manifest.tsv"
ABUNDANCE = "abundance"
MATRIX_ROLES = ("counts", "tpm", "rpkm", "mean_depth")

# Modules whose work mp75 already did; their entries are switched off in the generated config.
UPSTREAM = ("qc", "host_filter", "assembly", "viral_detection")
STAGE2_OFF = ("viral_quality", "viral_catalog", "viral_abundance", "sample_summary")
# Recipe resources only one module asks for: left out of databases.yaml when that module is off
# (tests/test_mp75_import.py compares the file with what `check` asks for).
RESOURCE_OWNERS = {
    "vibrant": "viral_detection",
    "vibrant_models": "viral_detection",
    "virsorter2": "viral_detection",  # also viral_annotation with DRAM-v context: _dramv_context
    "dvf_models": "viral_detection",
    "checkm2": "mag_quality",
    "gunc": "mag_quality",
    "gtdb": "mag_catalog",
}
FULL_NAME, PILOT_NAME = "from-mp75", "from-mp75-pilot"
RECORD = "imported-from-mp75.json"
SAFE_SAMPLE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")
SHOWN = 8


def requested(args: Any) -> bool:
    """Whether any mp75 import option was given."""
    names = ("from_mp75", "from_stage", "pilot_samples", "pilot_votus", "no_mags")
    return any(getattr(args, name, None) not in (None, False) for name in names)


def check_options(args: Any, project: Path) -> None:
    """Refuse option combinations that cannot describe one import (MPI004)."""
    from control.adopt_products import FLAGS

    if not getattr(args, "from_mp75", None):
        raise ConfigError(
            "--from-stage, --pilot-samples, --pilot-votus and --no-mags need --from-mp75", code="MPI004"
        )
    if args.from_stage not in STAGES:
        raise ConfigError("--from-mp75 needs --from-stage stage1 or --from-stage stage2", code="MPI004")
    catalog_flags = ["--" + name.replace("_", "-") for name in FLAGS if getattr(args, name, None)]
    if catalog_flags:
        raise ConfigError(
            f"--from-mp75 finds the catalog and matrices itself; leave out {', '.join(catalog_flags)}",
            code="MPI004",
        )
    for flag, value in (("--pilot-samples", args.pilot_samples), ("--pilot-votus", args.pilot_votus)):
        if value is not None and value < 1:
            raise ConfigError(f"{flag} must be a positive number, not {value}", code="MPI004")
    if args.pilot_votus and args.from_stage != "stage2":
        raise ConfigError("--pilot-votus needs --from-stage stage2: Stage 1 has no vOTUs", code="MPI004")
    run = Path(args.from_mp75).expanduser().resolve()
    if project == run or run in project.parents:
        raise ConfigError(
            f"--project {project} is inside the mp75 run {run}; nothing may be written there", code="MPI004"
        )


@dataclass
class Found:
    """What a checked mp75 run offers: samples in table order and every file the import uses."""

    run: Path
    stage: str
    marker: dict[str, Any]
    samples: list[str]
    rows: dict[str, dict[str, str]]
    files: list[dict[str, Any]] = field(default_factory=list)
    products: dict[str, Any] | None = None
    fallback: list[str] = field(default_factory=list)
    without_candidates: list[str] = field(default_factory=list)


def _some(items: list[str]) -> str:
    more = f"\n  ... and {len(items) - SHOWN} more" if len(items) > SHOWN else ""
    return "\n  " + "\n  ".join(items[:SHOWN]) + more


def _usable(path: Path) -> bool:
    return path.is_file() and path.stat().st_size > 0


def _problem(path: Path) -> str:
    return f"empty: {path}" if path.is_file() else f"missing: {path}"


def _record(role: str, path: Path, sample: str | None = None, digest: bool = False, **extra: Any) -> dict:
    stat = path.stat()
    entry: dict[str, Any] = {"role": role}
    if sample:
        entry["sample"] = sample
    entry["path"] = str(path)
    if path.resolve() != path:
        entry["resolved"] = str(path.resolve())
    entry["bytes"] = stat.st_size
    entry["mtime"] = datetime.fromtimestamp(stat.st_mtime, timezone.utc).isoformat()
    if digest:
        entry["sha256"] = file_hash(path)
    entry.update(extra)
    return entry


def _table(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return list(reader.fieldnames or []), list(reader)


def _fasta_ids(path: Path) -> list[str]:
    with path.open() as handle:
        return [(line[1:].split() or [""])[0] for line in handle if line.startswith(">")]


def stage_marker(run: Path, stage: str) -> tuple[Path, dict[str, str]]:
    """The completion marker mp75 writes for the stage (stage1 also accepts a finished Stage 2)."""
    names = [stage] if stage == "stage2" else ["stage1", "stage2"]
    for name in names:
        relative, expected = MARKERS[name]
        path = run / relative
        if not path.is_file():
            continue
        _, rows = _table(path)
        row = next((r for r in rows if r.get("stage") == expected), None)
        if row is None or row.get("status") != "PASS":
            found = row.get("status") if row else "no row"
            raise ConfigError(
                f"{path} does not record {expected} with status PASS (found: {found})", code="MPI001"
            )
        return path, row
    wanted = " or ".join(str(run / MARKERS[name][0]) for name in names)
    hint = ""
    if stage == "stage2" and (run / MARKERS["stage1"][0]).is_file():
        hint = "; Stage 1 is finished, so `--from-stage stage1` would work"
    raise ConfigError(f"mp75 {STAGE_TITLE[stage]} is not finished: no {wanted}{hint}", code="MPI001")


def _host_mode(folder: Path) -> str:
    path = folder / HOST_REPORT
    if not path.is_file():
        return ""
    _, rows = _table(path)
    return rows[0].get("mode", "") if rows else ""


def _reads(folder: Path, missing: list[str]) -> tuple[list[Path], str] | None:
    """Host-filtered reads; mp75's QC reads stand in only when mp75 recorded no host subtraction.

    Without a host reference mp75 links analysis_*.fq.gz to the QC reads (mode
    passthrough_no_host_reference), so the QC reads are the same data; with any other recorded mode
    they still contain host reads and cannot replace missing analysis files.
    """
    analysis = [folder / ANALYSIS_READS.format(i) for i in (1, 2)]
    if all(_usable(path) for path in analysis):
        return analysis, "02_host_filter"
    clean = [folder / CLEAN_READS.format(i) for i in (1, 2)]
    mode = _host_mode(folder)
    if mode not in ("", PASSTHROUGH):
        missing += [
            f"{_problem(path)} (host_filter.tsv records mode {mode}, so 01_qc reads cannot stand in)"
            for path in analysis
            if not _usable(path)
        ]
        return None
    if all(_usable(path) for path in clean):
        return clean, "01_qc"
    missing += [_problem(path) for path in analysis + clean if not _usable(path)]
    return None


def _candidates(folder: Path, sample: str, missing: list[str], differing: list[str]) -> int | None:
    """Number of candidates, or None. An empty FASTA is accepted when the provenance lists none."""
    fasta, provenance = folder / CANDIDATES, folder / PROVENANCE
    if not _usable(provenance) or not fasta.is_file():
        missing += [_problem(path) for path in (provenance, fasta) if not _usable(path)]
        return None
    columns, rows = _table(provenance)
    if "candidate_id" not in columns:
        differing.append(f"{provenance}: no candidate_id column")
        return None
    listed = [row["candidate_id"] for row in rows]
    if fasta.stat().st_size == 0:
        if listed:
            missing.append(f"empty: {fasta} (its provenance table lists {len(listed)} candidates)")
            return None
        return 0
    found = _fasta_ids(fasta)
    if sorted(found) != sorted(listed):
        odd = sorted(set(found) ^ set(listed))[:3]
        differing.append(
            f"sample {sample}: {fasta.name} has {len(found)} sequences, {provenance.name} lists "
            f"{len(listed)}" + (f" (differing: {', '.join(odd)})" if odd else " (repeated ids)")
        )
        return None
    return len(found)


def _stage2_products(run: Path, folders: list[str]) -> dict[str, Any]:
    """The catalog tables, validated like `init --catalog` and against the sample folders."""
    from control import adopt_products

    try:
        products = adopt_products.collect(
            SimpleNamespace(
                catalog=run / CATALOG,
                abundance_dir=run / ABUNDANCE,
                members=run / MEMBERS,
                clusters=run / CLUSTERS,
                counts=None,
                tpm=None,
                rpkm=None,
                mean_depth=None,
            )
        )
    except ConfigError as exc:
        raise ConfigError(f"mp75 Stage 2 tables do not agree: {exc}", code="MPI003") from exc
    columns = products["samples"]
    if set(columns) != set(folders):
        odd = sorted(set(columns) ^ set(folders))
        raise ConfigError(
            f"the abundance matrices have sample columns {', '.join(columns)}; {run / 'samples'} has "
            f"folders {', '.join(folders)} (differing: {', '.join(odd)})",
            code="MPI003",
        )
    members: set[str] = set()
    named: set[str] = set()
    with (run / MEMBERS).open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not {"joint_id", "sample_id"} <= set(reader.fieldnames or []):
            raise ConfigError(f"{run / MEMBERS}: needs joint_id and sample_id columns", code="MPI003")
        for row in reader:
            members.add(row["joint_id"])
            named.add(row["sample_id"])
    foreign = sorted(named - set(folders))
    if foreign:
        raise ConfigError(
            f"{run / MEMBERS} names samples without a folder: {', '.join(foreign)}", code="MPI003"
        )
    with (run / CLUSTERS).open() as handle:
        listed = [
            m for line in handle if line.strip() for m in line.rstrip("\r\n").split("\t")[-1].split(",")
        ]
    unknown = sorted(set(listed) - members)
    if unknown:
        raise ConfigError(
            f"{run / CLUSTERS}: {len(unknown)} cluster members are not in {MEMBERS}: {', '.join(unknown[:5])}",
            code="MPI003",
        )
    products["votu_ids"] = adopt_products.catalog_ids(Path(products["catalog"]))
    products["votus"] = len(products["votu_ids"])
    return products


def scan(mp75_run: Path, stage: str) -> Found:
    """Check the mp75 run for the stage; raises MPI001-MPI003 and reads nothing more than it needs."""
    run = Path(mp75_run).expanduser().resolve()
    if not run.is_dir():
        raise ConfigError(f"--from-mp75: {run} is not a directory", code="MPI001")
    marker, row = stage_marker(run, stage)
    base = run / "samples"
    folders = sorted(p.name for p in base.iterdir() if p.is_dir()) if base.is_dir() else []
    if not folders:
        raise ConfigError(f"{base} has no sample folders: not an mp75 run directory", code="MPI001")
    unsafe = [name for name in folders if not SAFE_SAMPLE.fullmatch(name)]
    if unsafe:
        raise ConfigError(
            f"sample folders whose names ViroStack cannot use as sample ids: {', '.join(unsafe)}",
            code="MPI003",
        )
    recorded = (row.get("sample_count") or "").strip()
    if recorded.isdigit() and int(recorded) != len(folders):
        raise ConfigError(
            f"{marker} records {recorded} samples, {base} has {len(folders)} folders: "
            f"{', '.join(folders)}",
            code="MPI003",
        )
    found = Found(run, stage, {"path": str(marker), **row}, list(folders), {})
    found.files.append(_record("stage_marker", marker, digest=True))
    missing: list[str] = []
    differing: list[str] = []
    if stage == "stage2":
        for relative in (CATALOG, CLUSTERS, MEMBERS):
            if not _usable(run / relative):
                missing.append(_problem(run / relative))
        from control.adopt_products import ABUNDANCE_DIR_FILES

        for filename in ABUNDANCE_DIR_FILES.values():
            if not _usable(run / ABUNDANCE / filename):
                missing.append(_problem(run / ABUNDANCE / filename))
    for sample in folders:
        folder = base / sample
        reads = _reads(folder, missing)
        contigs = folder / CONTIGS
        if not _usable(contigs):
            missing.append(_problem(contigs))
        count = _candidates(folder, sample, missing, differing) if stage == "stage1" else None
        if reads is None or not _usable(contigs) or (stage == "stage1" and count is None):
            continue
        (read1, read2), source = reads
        if source == "01_qc":
            found.fallback.append(sample)
        row_paths = {
            "read1": str(read1),
            "read2": str(read2),
            "contigs": str(contigs),
            "viral_candidates": "",
        }
        found.files += [
            _record("read1", read1, sample, source=source),
            _record("read2", read2, sample, source=source),
            _record("contigs", contigs, sample),
        ]
        if (folder / HOST_REPORT).is_file():
            found.files.append(_record("host_filter_report", folder / HOST_REPORT, sample, digest=True))
        if stage == "stage1":
            row_paths["viral_candidates"] = str(folder / CANDIDATES)
            found.files.append(_record("viral_candidates", folder / CANDIDATES, sample, sequences=count))
            found.files.append(_record("candidate_provenance", folder / PROVENANCE, sample, digest=True))
            if count == 0:
                found.without_candidates.append(sample)
        found.rows[sample] = row_paths
    if missing:
        raise ConfigError(
            f"{len(missing)} mp75 files are missing or empty (run {run}):{_some(missing)}", code="MPI002"
        )
    if differing:
        raise ConfigError(
            f"mp75 viral candidates do not match their provenance tables:{_some(differing)}", code="MPI003"
        )
    if stage == "stage2":
        found.products = _stage2_products(run, folders)
        found.samples = list(found.products["samples"])
        roles = {"catalog": CATALOG, "clusters": CLUSTERS, "members": MEMBERS}
        found.files.append(_record("catalog", run / roles["catalog"]))
        found.files += [_record(role, run / roles[role], digest=True) for role in ("clusters", "members")]
        found.files += [_record(role, found.products["imports"][role], digest=True) for role in MATRIX_ROLES]
    return found


def _pilot_tables(found: Found, keep_samples: list[str], votus: int | None, out: Path) -> dict[str, Any]:
    """Write the pilot subset of the catalog tables to `out`; returns products naming the subsets."""
    products = found.products
    catalog = Path(products["catalog"])
    order = products["votu_ids"]
    wanted = set(order[:votus] if votus else order)
    out.mkdir(parents=True)
    with catalog.open() as source, (out / catalog.name).open("w") as target:
        keep = False
        for line in source:
            if line.startswith(">"):
                keep = (line[1:].split() or [""])[0] in wanted
            if keep:
                target.write(line)
    clusters = Path(products["imports"]["clusters"])
    with clusters.open() as source, (out / clusters.name).open("w") as target:
        target.writelines(line for line in source if line.strip() and line.split("\t", 1)[0] in wanted)
    imports = {"members": products["imports"]["members"], "clusters": out / clusters.name}
    for role in MATRIX_ROLES:
        path = Path(products["imports"][role])
        with path.open(newline="") as handle:
            rows = list(csv.reader(handle, delimiter="\t"))
        columns = [0] + [rows[0].index(sample) for sample in keep_samples]
        with (out / path.name).open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            for index, row in enumerate(rows):
                if index == 0 or (row and row[0] in wanted):
                    writer.writerow([row[c] for c in columns])
        imports[role] = out / path.name
    return {"catalog": out / catalog.name, "imports": imports, "samples": keep_samples, "votus": len(wanted)}


def _configure(recipe: dict[str, Any], found: Found, products: dict | None, no_mags: bool) -> dict:
    """The recipe with the mp75 products bound and the modules mp75 already ran switched off."""
    from control import adopt_products

    title = STAGE_TITLE[found.stage]
    off = {name: "Off: mp75 Stage 1 did this; imported, not rerun (top of this file)." for name in UPSTREAM}
    if found.stage == "stage2":
        inputs = [entry for entry in recipe.get("inputs") or [] if entry["name"] != "viral_catalog"]
        comment = "The vOTU representatives from mp75 Stage 2, read in place (top of this file)."
        recipe = dict(recipe, inputs=[{"name": "viral_catalog", "comment": comment}, *inputs])
        recipe = adopt_products.apply(recipe, products)
        for name in STAGE2_OFF:
            off[name] = f"Off: mp75 {title} did this; its products are imported (top of this file)."
        off["sample_summary"] = "Off: it summarises QC, assembly, detection and clustering, which mp75 ran."
    modules = []
    for entry in recipe["modules"]:
        entry = dict(entry)
        if entry["name"] in off:
            # Settings of a step mp75 ran would describe work that did not happen here.
            entry = {"name": entry["name"], "enabled": False, "comment": off[entry["name"]]}
        elif no_mags and entry["name"].startswith("mag_"):
            entry.update(enabled=False, comment="Off: --no-mags.")
        modules.append(entry)
    enabled = {entry["name"] for entry in modules if entry["enabled"]}
    resources = [
        item
        for item in recipe["resources"]
        if item["id"] not in RESOURCE_OWNERS
        or RESOURCE_OWNERS[item["id"]] in enabled
        or (item["id"] == "virsorter2" and _dramv_context(modules))
    ]
    return dict(recipe, modules=modules, resources=resources)


def _dramv_context(modules: list[dict[str, Any]]) -> bool:
    """viral_annotation runs VirSorter2 itself to give DRAM-v its context (modules/viral_annotation).

    Both settings default to false in config/modules/viral_annotation.yaml, so an absent key is off.
    """
    for entry in modules:
        if entry["name"] == "viral_annotation" and entry["enabled"]:
            parameters = entry.get("parameters") or {}
            return bool((parameters.get("tools") or {}).get("dramv") and parameters.get("dramv_context"))
    return False


def _ran(stage: str) -> tuple[str, ...]:
    """Modules whose work mp75 did before the stage the import continues from."""
    return UPSTREAM + (STAGE2_OFF if stage == "stage2" else ())


def _check_recipe(recipe: dict[str, Any], stage: str) -> None:
    enabled = {entry["name"] for entry in recipe["modules"] if entry["enabled"]}
    if stage == "stage1" and not enabled & {"viral_quality", "viral_catalog"}:
        raise ConfigError(
            f"recipe {recipe['name']!r} uses no viral candidates (viral_quality and viral_catalog are off); "
            "import Stage 2 (`--from-stage stage2`) or choose a recipe that builds the vOTU catalog",
            code="MPI004",
        )


def _preamble(
    found: Found, recipe: dict, samples: list[str], products: dict | None, pilot: str, project: Path
) -> list[str]:
    """The comment block that opens the config: what came from where in the mp75 run."""
    off = [e["name"] for e in recipe["modules"] if not e["enabled"] and e["name"] in _ran(found.stage)]

    def shown(path: Any) -> str:
        path = Path(path)
        if found.run in path.parents:
            return str(path.relative_to(found.run))
        if project in path.parents:
            return f"{path.relative_to(project)} (pilot subset, in the project)"
        return str(path)

    def item(target: str, source: str) -> str:
        return f"  {target:<30}{source}"

    lines = [
        f"Continues the mp75 run {found.run} from {STAGE_TITLE[found.stage]} (`pipeline.py init --from-mp75`).",
        f"Imported from mp75 and read in place, never copied or changed; sizes, times, checksums: {pilot}.",
        f"mp75 marker: {shown(found.marker['path'])} (status PASS). In that run:",
        item(
            "samples.tsv read1, read2",
            f"samples/SAMPLE/{ANALYSIS_READS.format('{1,2}')} ({len(samples)} samples)",
        ),
    ]
    fallback = [s for s in samples if s in found.fallback]
    if fallback:
        reads = CLEAN_READS.format("{1,2}")
        lines.append(item("", f"{len(fallback)} use samples/SAMPLE/{reads} (no host reference in mp75)"))
    lines.append(item("samples.tsv contigs", f"samples/SAMPLE/{CONTIGS}"))
    if found.stage == "stage1":
        lines.append(item("samples.tsv viral_candidates", f"samples/SAMPLE/{CANDIDATES} (detector union)"))
        none = [s for s in samples if s in found.without_candidates]
        if none:
            lines.append(item("", f"no candidates (empty FASTA, provenance lists none): {', '.join(none)}"))
    else:
        imports = products["imports"]
        lines.append(
            item("inputs.viral_catalog", f"{shown(products['catalog'])} ({products['votus']} vOTUs)")
        )
        consumers = {entry["name"] for entry in recipe["modules"]}
        if "result_summary" in consumers:
            lines.append(
                item("result_summary.imports", f"{shown(imports['clusters'])}, {shown(imports['members'])},")
            )
            matrices = [shown(imports[role]) for role in MATRIX_ROLES]
            lines.append(item("", f"{matrices[0]}, {matrices[1]},"))
            lines.append(item("", f"{matrices[2]}, {matrices[3]}"))
        else:
            lines.append(
                item("not bound", "clusters, members and matrices (the recipe has no result_summary)")
            )
        for name in sorted(consumers & {"viral_diversity", "amg_evidence"}):
            lines.append(item(f"{name} abundance", shown(imports["tpm"])))
    lines.append(f"Off because mp75 ran them: {', '.join(off)}.")
    if found.stage == "stage1":
        lines.append(
            "ViroStack runs its own CheckV (viral_quality) and clustering (viral_catalog) on the candidates."
        )
    return [f"# {line}".rstrip() for line in lines]


def write_project(
    repo: Path,
    project: Path,
    found: Found,
    recipe_name: str,
    project_id: str,
    *,
    pilot_samples: int | None = None,
    pilot_votus: int | None = None,
    no_mags: bool = False,
    command: list[str] | None = None,
) -> dict[str, Any]:
    """Write the samples table, configuration, databases file, next steps and the import record.

    Refuses (PRJ001) before writing anything when one of its files exists. A pilot writes its own
    samples table and subsets under inputs/mp75-pilot/ and its own configuration and run directory;
    pilot and full import share configs/from-mp75/databases.yaml (written by whichever comes first).
    """
    from control.recipes import SAMPLE_HEADER, load_recipe, render_config, render_databases, render_next_steps

    recipe = load_recipe(repo, recipe_name)
    _check_recipe(recipe, found.stage)
    pilot = bool(pilot_samples or pilot_votus)
    name = PILOT_NAME if pilot else FULL_NAME
    config = project / "configs" / name / "config.yaml"
    databases = project / "configs" / FULL_NAME / "databases.yaml"
    inputs = project / "inputs" / "mp75-pilot" if pilot else project / "inputs"
    samples_file = inputs / "samples.tsv" if pilot else project / "samples.tsv"
    record_file = inputs / RECORD
    required = [config, samples_file, record_file] + ([inputs] if pilot else [])
    existing = [str(path) for path in required if path.exists()]
    if existing:
        raise ConfigError("Refusing to overwrite: " + ", ".join(existing), code="PRJ001")

    samples = found.samples[:pilot_samples] if pilot_samples else list(found.samples)
    products = found.products
    if found.stage == "stage2" and pilot:
        products = _pilot_tables(found, samples, pilot_votus, inputs)
    configured = _configure(recipe, found, products, no_mags)
    record_name = record_file.relative_to(project).as_posix()
    preamble = _preamble(found, configured, samples, products, record_name, project)
    if pilot:
        extent = f"the first {len(samples)} samples"
        if pilot_votus:
            extent += f" and the first {products['votus']} vOTUs"
        preamble.append(f"# PILOT: {extent}; subsets and samples table in {inputs.relative_to(project)}/.")
    text = render_config(
        configured,
        project_id,
        samples=samples_file.relative_to(project).as_posix(),
        run_directory=f"runs/{name}-001",
        databases=f"../{FULL_NAME}/databases.yaml",
        preamble=preamble,
    )
    rows = ["\t".join(SAMPLE_HEADER)]
    rows += ["\t".join([s] + [found.rows[s][column] for column in SAMPLE_HEADER[1:]]) for s in samples]

    inputs.mkdir(parents=True, exist_ok=True)
    samples_file.write_text("\n".join(rows) + "\n")
    written = [samples_file]
    if not databases.exists():
        databases.parent.mkdir(parents=True, exist_ok=True)
        databases.write_text(render_databases(configured))
        written.append(databases)
    config.parent.mkdir(parents=True, exist_ok=True)
    config.write_text(text)
    written.append(config)
    steps = project / "NEXT-STEPS.md"
    if not steps.exists():
        first = (
            f"Review `{samples_file}`: it was filled from the mp75 run (read1, read2, contigs"
            + (", viral_candidates" if found.stage == "stage1" else "")
            + f"). Do not edit the mp75 files; the import is recorded in `{record_file}`."
        )
        steps.write_text(render_next_steps(configured, project, config, databases, first))
        written.append(steps)

    keep = set(samples)
    record: dict[str, Any] = {
        "format": "virostack-mp75-import/1",
        "written_at": datetime.now(timezone.utc).isoformat(),
        "command": shlex.join(command or []),
        "virostack": _virostack(repo),
        "mp75": {"run": str(found.run), "stage": found.stage, "marker": found.marker},
        "recipe": recipe_name,
        "configuration": config.relative_to(project).as_posix(),
        "samples": samples,
        "modules_mp75_ran": [e["name"] for e in configured["modules"] if e["name"] in _ran(found.stage)],
        "modules_enabled": [e["name"] for e in configured["modules"] if e["enabled"]],
        "files": [entry for entry in found.files if entry.get("sample") in (None, *keep)],
        "pilot": None,
    }
    if pilot:
        subsets = [] if found.stage == "stage1" else [products["catalog"], *products["imports"].values()]
        record["pilot"] = {
            "samples": pilot_samples,
            "votus": pilot_votus,
            "written": [
                _record("pilot_subset", Path(path), digest=True)
                for path in subsets
                if inputs in Path(path).parents
            ],
        }
    record_file.write_text(json.dumps(record, indent=2, ensure_ascii=False) + "\n")
    written.append(record_file)
    return {
        "config": config,
        "record": record_file,
        "written": written,
        "samples": len(samples),
        "votus": products["votus"] if products else None,
        "next_steps": steps if steps in written else None,
    }


def _virostack(repo: Path) -> dict[str, Any]:
    """Which code wrote the import: the git commit (and whether it was clean) or the frozen release."""
    from control import lock

    release = (Path(repo) / "release.json").is_file()
    problem = None if release else lock.checkout_problem(Path(repo))
    return {
        "checkout": str(repo),
        "commit": None if release else (lock.head_commit(Path(repo)) or None),
        "uncommitted_changes": problem,
        "release": Path(repo).name if release else None,
    }
