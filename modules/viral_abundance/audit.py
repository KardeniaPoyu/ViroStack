"""Audit checks over the module’s recorded outputs."""

from __future__ import annotations

from pathlib import Path
from control.config import BREADTH_POLICY, abundance_producer, recorded_policy_file, run_abundance
from control.audit import Finding, read_tsv, relative
import json


def tpm_shares(run: Path, context: dict, votus: set[str], evidence: dict, key: str) -> None:
    """Per sample, the share of TPM carried by ``votus``, added to ``evidence`` under ``key``.

    The TPM matrix is the run's own default abundance policy (its recorded configuration; breadth_filtered
    when it names none), the one its consumers read; in a run made by ``extend --from-run`` that reused
    viral_abundance, the source run's default-policy matrix its consumers were bound to. A share is of the sample's TPM total in that matrix
    (under a CoverM policy the total can be below 1e6, as TPM below the breadth rule is 0 without
    renormalising). When the matrix cannot be named or is missing, ``tpm_share_not_computed`` says why."""
    try:
        producer = abundance_producer(context.get("effective"), run)
        policy, path = run_abundance(context.get("effective"), run, "tpm")
    except ValueError as exc:
        evidence["tpm_share_not_computed"] = str(exc)
        return
    rows = read_tsv(path)
    if rows is None:
        evidence["tpm_share_not_computed"] = f"missing {relative(run, path)}"
        return
    samples = [name for name in (rows[0].keys() if rows else []) if name != "vOTU"]
    shares = {}
    for sample in samples:
        total = sum(float(row[sample] or 0) for row in rows)
        part = sum(float(row[sample] or 0) for row in rows if row["vOTU"] in votus)
        shares[sample] = round(part / total, 4) if total else 0.0
    evidence[key] = shares
    evidence["tpm_source"] = relative(run, path)
    evidence["tpm_policy"] = policy
    if producer.reused:
        evidence["tpm_reused_from"] = str(producer.run)


def total_reads(run: Path, sample: str) -> int | None:
    path = run / f"results/qc/{sample}/fastp.json"
    if not path.is_file():
        return None
    return int(json.loads(path.read_text())["summary"]["after_filtering"]["total_reads"])


def read_proportion(run: Path, context: dict) -> Finding:
    # Reads mapped to the catalog come from the BWA mapping that every abundance policy reads, before
    # any policy's filters; only the breadth_filtered summary (computed in every run) counts them, and
    # they are the same whatever the run's default policy. It is in breadth_filtered/ from B4-D5 on and
    # at the unprefixed name in runs of earlier releases. A run made by `extend --from-run` that reused
    # viral_abundance reads the source run's summary, and that run's QC totals: the reads it mapped.
    claims = ["abundance.dna_reads"]
    try:
        producer = abundance_producer(context.get("effective"), run)
    except ValueError as exc:
        producer, reason = None, str(exc)
    else:
        reason = None
    mapped_run = producer.run if producer else run
    path = recorded_policy_file(mapped_run, BREADTH_POLICY, "summary")
    rows = read_tsv(path)
    if rows is None:
        # Without a readable abundance producer the run's own summary is looked for, as before reuse
        # existed; a reused set whose source cannot be read says so instead of "did not run".
        reused = reason is not None and "reused from run" in reason
        return Finding(
            "read_proportion",
            "not_assessed",
            (reason if reused else "viral_abundance did not run") + "; no read proportions",
            {"missing": relative(run, path)},
            claims=claims,
        )
    proportions = {}
    for row in rows:
        reads = total_reads(mapped_run, row["sample_id"])
        if reads:
            proportions[row["sample_id"]] = round(int(row["raw_mapped_reads_to_catalog"]) / reads, 4)
    evidence = {
        "source": relative(run, path),
        "denominator": "reads after QC (results/qc/<sample>/fastp.json)",
        "numerator": "reads mapped to the catalog by BWA, before any abundance policy's filters",
    }
    if producer and producer.reused:
        evidence["reused_from"] = str(producer.run)
        evidence["denominator"] = (
            "reads after QC in the run that mapped them (results/qc/<sample>/fastp.json there)"
        )
    evidence["mapped_read_proportion_by_sample"] = proportions
    if not proportions:
        evidence["note"] = "no QC read totals; proportions not computed"
    return Finding(
        "read_proportion",
        "caveat",
        "abundance values are DNA read proportions, not particle counts"
        + (f"; reads mapped to the catalog per sample: {proportions}" if proportions else ""),
        evidence,
        "Describe abundance as the proportion of sequenced DNA reads mapped to each vOTU, not as virus "
        "particle numbers or activity.",
        claims,
    )
