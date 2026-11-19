"""Submission package of a finished run (``pipeline.py export --run RUN``).

Written from the run's own records, never from today's defaults:

* ``methods/``: the methods draft, ``software.tsv`` and ``references.bib`` of ``pipeline.py methods``;
* ``databases.tsv``: every database the run used, with its version and content identity (receipt);
* ``audit/``: the result audit of ``pipeline.py audit``;
* ``supplementary/``: copies of the main product tables that exist, with ``manifest.tsv`` (source path,
  size, SHA-256) so a reader can match each file to the run;
* ``data-availability.md``: a statement stub listing what must be deposited and what to fill in.

Deposit tables for sequence archives (MIUViG/MIxS fields) are not written: their current required
fields have to be confirmed and cited first (see docs/development/roadmap/work-plan.md, package D2).
The run directory is only read.
"""

from __future__ import annotations

import csv
import hashlib
import json
import shutil
from pathlib import Path

from control.audit import write_audit
from control.config import ConfigError
from control.methods import write_methods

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


def write_supplementary(run: Path, out: Path) -> list[Path]:
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for relative in SUPPLEMENTARY:
        source = run / relative
        if not source.is_file():
            continue
        target = out / relative.removeprefix("results/").replace("/", "__")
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
    out.mkdir(parents=True, exist_ok=True)
    written = write_methods(run, out / "methods", repo)
    written.append(write_databases(record.get("scientific_identity", {}), out / "databases.tsv"))
    written += write_audit(run, out / "audit", repo)
    written += write_supplementary(run, out / "supplementary")
    written.append(write_data_availability(record, out / "data-availability.md"))
    return written
