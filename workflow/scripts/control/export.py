"""Submission package of a finished run (``pipeline.py export --run RUN``).

Written from the run's own records, never from today's defaults:

* ``methods/``: the methods draft, ``software.tsv`` and ``references.bib`` of ``pipeline.py methods``;
* ``databases.tsv``: every database the run used, with its version and content identity (receipt);
* ``audit/``: the result audit of ``pipeline.py audit``;
* ``supplementary/``: copies of the main product tables that exist, with ``manifest.tsv`` (source path,
  size, SHA-256) so a reader can match each file to the run;
* ``data-availability.md``: a statement stub listing what must be deposited and what to fill in;
* ``export_manifest.tsv``: every other file of the package (path, size, SHA-256).

Deposit tables for sequence archives (MIUViG/MIxS fields) are not written: their current required
fields have to be confirmed and cited first (see docs/development/roadmap/work-plan.md, package D2).
The run directory is only read.

The folder holds exactly the files ``export_manifest.tsv`` lists (audit V52). ``--output`` must be
absent, empty, or hold an earlier ViroStack package unchanged: exactly the files its own
``export_manifest.tsv`` lists, with those checksums. That package is replaced (its listed files are
removed, never anything else); a folder with any other file, or with a listed file edited since (for
example a filled-in ``data-availability.md``), is refused (EXP001). The package is written into a
temporary folder beside ``--output`` first, so a refused or failed export leaves the folder as it was.

A product table is copied only when it matches the run's own completed-product receipt
(``provenance/products.json``, checked by ``control.products.verify_import``, as imports are): a table
changed after the run, one without a receipt, or a run whose writer is still active is refused (EXP002)
before anything is written.

A run made by ``extend --from-run`` that reused viral_abundance has no ``results/viral_abundance`` of its
own: its abundance tables are the source run's (``control.config.abundance_producer``), copied under the
same names, checked against the source run's receipt, and listed in ``manifest.tsv`` with their path
relative to this run (``../SOURCE/results/viral_abundance/...``). A reused set whose source run cannot be
read is refused (EXP002).
"""

from __future__ import annotations

import csv
import hashlib
import json
import os
import shutil
import tempfile
from pathlib import Path

from control.audit import write_audit
from control.config import ConfigError, abundance_producer, reuses_abundance
from control.identity import IdentityError
from control.methods import write_methods
from control.products import verify_import
from control.status import latest_effective_config

EXPORT_MANIFEST = "export_manifest.tsv"
EXPORT_FIELDS = ["file", "bytes", "sha256"]

# Product tables copied into supplementary/ when present (paths relative to the run directory).
SUPPLEMENTARY = (
    "results/viral_catalog/membership.tsv",
    "results/viral_catalog/members.tsv",
    # Per-pair ANI audit with the order-sensitive flag (ani_method unique_columns, decision B4-D3).
    "results/viral_catalog/pair_ani_audit.tsv",
    # viral_abundance: the run's default policy at the unprefixed names (copies, B4-D5; in runs of
    # releases before B4-D5 these names held breadth_filtered), then each policy's own folder: CoverM
    # primary (the template default) and breadth_filtered (always computed). The methods draft names
    # the default policy; the manifest's SHA-256 shows which folder the unprefixed copies match.
    "results/viral_abundance/votu_counts_breadth_filtered.tsv",
    "results/viral_abundance/votu_tpm.tsv",
    "results/viral_abundance/votu_rpkm.tsv",
    "results/viral_abundance/votu_mean_depth.tsv",
    "results/viral_abundance/sample_mapping_summary.tsv",
    "results/viral_abundance/coverm_primary/votu_counts_breadth_filtered.tsv",
    "results/viral_abundance/coverm_primary/votu_tpm.tsv",
    "results/viral_abundance/coverm_primary/votu_rpkm.tsv",
    "results/viral_abundance/coverm_primary/votu_mean_depth.tsv",
    "results/viral_abundance/coverm_primary/sample_mapping_summary.tsv",
    "results/viral_abundance/breadth_filtered/votu_counts_breadth_filtered.tsv",
    "results/viral_abundance/breadth_filtered/votu_tpm.tsv",
    "results/viral_abundance/breadth_filtered/votu_rpkm.tsv",
    "results/viral_abundance/breadth_filtered/votu_mean_depth.tsv",
    "results/viral_abundance/breadth_filtered/sample_mapping_summary.tsv",
    "results/catalog_quality/quality_summary.tsv",
    "results/contamination_flags/votu_flags.tsv",
    "results/result_summary/annotation.tsv",
    "results/viral_diversity/alpha.tsv",
    # Per-sample processing summaries.
    "results/sample_summary/qc.tsv",
    "results/sample_summary/assembly.tsv",
    "results/sample_summary/candidate_support.tsv",
    "results/sample_summary/viral_quality.tsv",
    "results/sample_summary/catalog.tsv",
    # Community structure.
    "results/viral_diversity/richness_estimates.tsv",
    "results/viral_diversity/bray_curtis.tsv",
    "results/viral_diversity/pcoa_scores.tsv",
    # Taxonomy, lifestyle, host and gene sharing of the vOTUs.
    "results/viral_annotation/genomad/taxonomy.tsv",
    "results/result_summary/lifestyle_summary.tsv",
    "results/result_summary/extensions/lifestyle_consensus.tsv",
    "results/result_summary/extensions/host_consensus.tsv",
    "results/host_prediction/virus_host_evidence.tsv",
    "results/crispr_host_prediction/host_evidence.tsv",
    "results/gene_sharing/summary/query_assignments.tsv",
    # Auxiliary metabolic genes (carried genes, not expression) and the carriers each summary used.
    "results/amg_evidence/votu_summary.tsv",
    "results/amg_evidence/genes.tsv",
    "results/amg_evidence/carrier_selection.tsv",
    "results/result_summary/extensions/amg_ko_summary.tsv",
    # KEGG categories of the vOTUs (carrier DNA abundance per category, not module completeness).
    "results/functional_summary/kegg/kegg_pathway_tpm.tsv",
    "results/functional_summary/kegg/kegg_pathway_mapped_reads.tsv",
    "results/functional_summary/kegg/kegg_module_tpm.tsv",
    "results/functional_summary/kegg/kegg_module_mapped_reads.tsv",
    "results/functional_summary/kegg/kegg_brite_tpm.tsv",
    "results/functional_summary/kegg/kegg_brite_mapped_reads.tsv",
    "results/functional_summary/kegg/kegg_ko_pathway_module_brite_detail.tsv",
    "results/functional_summary/kegg/kegg_carrier_selection.tsv",
    # Per layer and sample, each carrier vOTU once (a matrix column sum counts multi-target carriers again).
    "results/functional_summary/kegg/kegg_layer_totals.tsv",
    # Prokaryotic genomes and community profiles.
    "results/mag_catalog/mag_quality.tsv",
    "results/mag_catalog/taxonomy/mag_taxonomy.tsv",
    "results/mag_abundance/mag_abundance.tsv",
    "results/mag_annotation/mag_function.tsv",
    # The annotated MAG set: state per MAG and database (not run, no hit, KO, seed ortholog only), and
    # proportions over the set.
    "results/mag_annotation/mag_function_status.tsv",
    "results/mag_annotation/mag_function_summary.tsv",
    # Virus-MAG links: one row per unique link (count links here), then every link in every sample.
    "results/mag_virus_integration/virus_mag_edges.tsv",
    "results/mag_virus_integration/virus_mag_by_sample.tsv",
    "results/microbial_profiles/kraken2/kraken2_taxonomy_table.tsv",
    "results/microbial_profiles/kraken2/kraken2_sample_totals.tsv",
    "results/microbial_profiles/metaphlan/summary/merged_abundance_table.tsv",
    "results/microbial_profiles/humann/genefamilies_joined.tsv",
    "results/microbial_profiles/humann/pathabundance_joined.tsv",
    "results/microbial_profiles/humann/pathcoverage_joined.tsv",
    "results/microbial_profiles/humann/table_structure.tsv",
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def write_databases(identity: dict, path: Path) -> Path:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["database", "version", "content_identity"])
        for name, entry in sorted(identity.get("databases", {}).items()):
            writer.writerow([name, entry.get("version", ""), entry.get("content_identity", "")])
    return path


def table_sources(run: Path) -> list[tuple[str, Path, str]]:
    """(SUPPLEMENTARY name, file, its path relative to the run) of the tables the run has, own or reused.

    viral_abundance's tables come from the source run when the run reused them (abundance_producer)."""
    abundance_run = run
    effective = latest_effective_config(run)
    if reuses_abundance(effective):
        try:
            abundance_run = abundance_producer(effective, run).run
        except ValueError as exc:
            raise ConfigError(f"{run}: {exc}", code="EXP002") from None
    sources = []
    for relative in SUPPLEMENTARY:
        owner = abundance_run if relative.startswith("results/viral_abundance/") else run
        path = owner / relative
        if path.is_file():
            sources.append((relative, path, relative if owner == run else os.path.relpath(path, run)))
    return sources


def verified_tables(run: Path) -> list[tuple[str, Path, str]]:
    """The tables of table_sources, each matching its completed-product receipt; else EXP002."""
    present = table_sources(run)
    problems = []
    for _, path, shown in present:
        try:
            verify_import(path)
        except IdentityError as exc:
            problems.append(f"{shown} ({exc})")
    if problems:
        more = f"; and {len(problems) - 5} more" if len(problems) > 5 else ""
        raise ConfigError(
            f"{run}: {len(problems)} product table(s) do not match the run's completed-product record "
            f"(provenance/products.json): " + "; ".join(problems[:5]) + more,
            code="EXP002",
        )
    return present


def package_files(folder: Path) -> list[str]:
    """Every file under ``folder`` (symlinks included), relative to it."""
    return sorted(
        str(path.relative_to(folder)) for path in folder.rglob("*") if path.is_symlink() or not path.is_dir()
    )


def earlier_package(out: Path) -> list[str]:
    """Files of an earlier, unchanged ViroStack package in ``out`` (to replace); EXP001 for anything else."""
    if not out.exists():
        return []
    if not out.is_dir():
        raise ConfigError(f"The export destination is not a folder: {out}", code="EXP001")
    present = package_files(out)
    if not present:
        return []
    listed = {}
    manifest = out / EXPORT_MANIFEST
    if manifest.is_file() and not manifest.is_symlink():
        with manifest.open(newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if reader.fieldnames == EXPORT_FIELDS:
                listed = {row["file"]: row["sha256"] for row in reader}
    if not listed:
        shown = ", ".join(present[:5]) + (f" (and {len(present) - 5} more)" if len(present) > 5 else "")
        raise ConfigError(
            f"{out} is not empty and holds no ViroStack {EXPORT_MANIFEST}: {shown}", code="EXP001"
        )
    foreign = [
        name
        for name in present
        if name != EXPORT_MANIFEST and (name not in listed or (out / name).is_symlink())
    ]
    edited = [
        name
        for name in present
        if name in listed and name not in foreign and sha256(out / name) != listed[name]
    ]
    if foreign or edited:
        parts = [f"not in its {EXPORT_MANIFEST}: {', '.join(foreign[:5])}"] if foreign else []
        parts += [f"changed since it was exported: {', '.join(edited[:5])}"] if edited else []
        raise ConfigError(
            f"{out} holds an earlier package with other files; " + "; ".join(parts), code="EXP001"
        )
    return present


def remove_package(out: Path, names: list[str]) -> None:
    """Remove the earlier package's files, then the subfolders that are left empty."""
    for name in names:
        (out / name).unlink()
    for folder in sorted((path for path in out.rglob("*") if path.is_dir()), reverse=True):
        if not any(folder.iterdir()):
            folder.rmdir()


def write_export_manifest(folder: Path) -> Path:
    """``export_manifest.tsv``: every other file of the package with its size and SHA-256."""
    rows = [
        [name, (folder / name).stat().st_size, sha256(folder / name)]
        for name in package_files(folder)
        if name != EXPORT_MANIFEST
    ]
    manifest = folder / EXPORT_MANIFEST
    with manifest.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(EXPORT_FIELDS)
        writer.writerows(rows)
    return manifest


def write_supplementary(out: Path, tables: list[tuple[str, Path, str]]) -> list[Path]:
    """Copies of ``tables`` (verified_tables) with ``manifest.tsv`` (source path, size, SHA-256)."""
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for name, source, relative in tables:
        target = out / name.removeprefix("results/").replace("/", "__")
        shutil.copyfile(source, target)
        rows.append([target.name, relative, source.stat().st_size, sha256(source)])
    manifest = out / "manifest.tsv"
    with manifest.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["file", "source", "bytes", "sha256"])
        writer.writerows(rows)
    return [manifest, *(out / row[0] for row in rows)]


def write_data_availability(record: dict, path: Path) -> Path:
    identity = record.get("scientific_identity", {})
    samples = sorted(identity.get("samples", {}))
    lines = [
        "# Data availability (stub)",
        "",
        "Fill in the bracketed parts; nothing here has been deposited.",
        "",
        f"Raw sequencing reads of the {len(samples)} samples ({', '.join(samples) or 'none recorded'}) are "
        "available from [archive] under [accessions].",
        "The vOTU representative sequences (`results/viral_catalog/representatives.fna`) are available from "
        "[archive] under [accession].",
        "The workflow code is available at [repository URL], release [tag], archived at [DOI]; this run used "
        f"run identity `{record.get('identity', '?')[:12]}`.",
        "Database versions and receipts are listed in `databases.tsv`; software versions in "
        "`methods/software.tsv`.",
        "",
    ]
    path.write_text("\n".join(lines))
    return path


def write_export(run: Path, out: Path, repo: Path) -> list[Path]:
    run = Path(run).resolve()
    record_path = run / "provenance/run.json"
    if not record_path.is_file():
        raise ConfigError(f"{run} has no recorded run identity", code="RUN003")
    record = json.loads(record_path.read_text())
    tables = verified_tables(run)
    out = Path(out)
    replaced = earlier_package(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(prefix=f".{out.name}.", dir=out.parent))
    try:
        write_methods(run, staging / "methods", repo)
        write_databases(record.get("scientific_identity", {}), staging / "databases.tsv")
        write_audit(run, staging / "audit", repo)
        write_supplementary(staging / "supplementary", tables)
        write_data_availability(record, staging / "data-availability.md")
        write_export_manifest(staging)
        if replaced:
            remove_package(out, replaced)
        written = []
        for name in package_files(staging):
            target = out / name
            target.parent.mkdir(parents=True, exist_ok=True)
            (staging / name).replace(target)
            written.append(target)
    finally:
        shutil.rmtree(staging, ignore_errors=True)
    return written
