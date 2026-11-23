"""Read-only checks over a finished run's product tables (``pipeline.py audit --run RUN``).

Each check returns a finding: ``id``, ``state``, a one-line ``summary``, the ``evidence`` (numbers with
the files they come from), suggested ``wording`` for the authors, and the ``claims`` it rests on (ids in
``config/claims/*.yaml``). States:

* ``flag``: the products show something the text about these results must take into account;
* ``caveat``: a limit that always applies to this kind of result, with this run's numbers;
* ``ok``: the check ran and found nothing to report;
* ``not_assessed``: a product the check needs is missing; this is not a pass.

Nothing in the run directory is changed. Thresholds are listed below so that the wording can cite them.
"""

from __future__ import annotations

import csv
import json
from dataclasses import asdict, dataclass, field
from pathlib import Path

import yaml

from control.config import (
    BREADTH_POLICY,
    ConfigError,
    abundance_producer,
    recorded_policy_file,
    run_abundance,
)
from control.modules import claim_files
from control.status import latest_effective_config
from lib.states import DISABLED, EMPTY_CANDIDATES, public_state

# An unclassified share at or above this is reported as a flag; below it as a caveat.
UNCLASSIFIED_FLAG = 0.5
# Fewer samples than this cannot support statements about groups.
MIN_SAMPLES = 3

STATES = ("flag", "caveat", "ok", "not_assessed")


@dataclass
class Finding:
    id: str
    state: str
    summary: str
    evidence: dict = field(default_factory=dict)
    wording: str = ""
    claims: list[str] = field(default_factory=list)


def read_tsv(path: Path) -> list[dict[str, str]] | None:
    if not path.is_file():
        return None
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def relative(run: Path, path: Path) -> str:
    """A path inside the run relative to it; one outside it (a reused product of another run) as it is."""
    try:
        return str(path.relative_to(run))
    except ValueError:
        return str(path)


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


def non_viral_votus(run: Path, context: dict) -> Finding:
    path = run / "results/contamination_flags/votu_flags.tsv"
    rows = read_tsv(path)
    if rows is None:
        return Finding(
            "non_viral_votus",
            "not_assessed",
            "contamination_flags did not run; bacterial or plasmid-like vOTUs were not looked for",
            {"missing": relative(run, path)},
            claims=["catalog.candidates"],
        )
    bacterial = {row["votu"] for row in rows if row["likely_bacterial"] == "true"}
    plasmid = {row["votu"] for row in rows if row["plasmid_like"] == "true"}
    unresolved = {
        row["votu"] for row in rows if "unresolved" in (row["likely_bacterial"], row["plasmid_like"])
    }
    flagged = bacterial | plasmid
    evidence = {
        "source": relative(run, path),
        "votus": len(rows),
        "likely_bacterial": len(bacterial),
        "plasmid_like": len(plasmid),
        "unresolved": len(unresolved),
    }
    tpm_shares(run, context, flagged, evidence, "tpm_share_of_flagged_by_sample")
    if not flagged:
        return Finding(
            "non_viral_votus",
            "ok",
            f"no vOTU of {len(rows)} is flagged as likely bacterial or plasmid-like"
            + (f" ({len(unresolved)} unresolved)" if unresolved else ""),
            evidence,
            claims=["catalog.candidates"],
        )
    share = len(flagged) / len(rows)
    return Finding(
        "non_viral_votus",
        "flag",
        f"{len(flagged)} of {len(rows)} vOTUs ({share:.1%}) are flagged as likely bacterial or plasmid-like",
        evidence,
        "Report vOTU counts and abundance-based results with and without the flagged vOTUs, and state "
        f"that {len(flagged)} of {len(rows)} vOTUs were flagged as possible bacterial or plasmid sequences.",
        ["catalog.candidates"],
    )


def provirus_votus(run: Path) -> tuple[set[str], int, str] | None:
    """Provirus vOTUs, how many vOTUs had a CheckV row, and the source; None without CheckV output."""
    catalog = run / "results/catalog_quality/quality_summary.tsv"
    rows = read_tsv(catalog)
    if rows is not None:
        return (
            {row["contig_id"] for row in rows if row["provirus"] == "Yes"},
            len(rows),
            relative(run, catalog),
        )
    members = read_tsv(run / "results/viral_catalog/members.tsv")
    membership = read_tsv(run / "results/viral_catalog/membership.tsv")
    if members is None or membership is None:
        return None
    representatives = {row["representative_id"] for row in membership}
    origin = {row["joint_id"]: (row["sample_id"], row["original_id"]) for row in members}
    per_sample: dict[str, dict[str, str]] = {}
    proviruses, seen = set(), 0
    for votu in sorted(representatives):
        if votu not in origin:
            continue
        sample, original = origin[votu]
        if sample not in per_sample:
            table = read_tsv(run / f"results/viral_quality/{sample}/quality_summary.tsv") or []
            per_sample[sample] = {row["contig_id"]: row["provirus"] for row in table}
        if original in per_sample[sample]:
            seen += 1
            if per_sample[sample][original] == "Yes":
                proviruses.add(votu)
    if not seen:
        return None
    return (
        proviruses,
        seen,
        "results/viral_quality/<sample>/quality_summary.tsv via results/viral_catalog/members.tsv",
    )


def prophage_reads(run: Path, context: dict) -> Finding:
    claims = ["catalog.proviruses", "abundance.prophage_reads"]
    if context.get("assay") == "virome":
        return Finding(
            "prophage_reads",
            "ok",
            "virome (particle-enriched) assay: reads of integrated prophages are not expected to dominate",
            {"assay": "virome"},
            claims=claims,
        )
    found = provirus_votus(run)
    if found is None:
        return Finding(
            "prophage_reads",
            "not_assessed",
            "no CheckV provirus calls for the vOTUs (catalog_quality or viral_quality output missing)",
            {"assay": context.get("assay")},
            claims=claims,
        )
    proviruses, assessed, source = found
    evidence = {"assay": context.get("assay"), "source": source, "votus_assessed": assessed}
    evidence["provirus_votus"] = len(proviruses)
    tpm_shares(run, context, proviruses, evidence, "tpm_share_of_proviruses_by_sample")
    if not proviruses:
        return Finding(
            "prophage_reads", "ok", f"no provirus among {assessed} assessed vOTUs", evidence, claims=claims
        )
    return Finding(
        "prophage_reads",
        "flag",
        f"{len(proviruses)} of {assessed} assessed vOTUs are proviruses; in total-DNA data their reads also come "
        "from host genomes",
        evidence,
        "State that abundance of provirus vOTUs includes reads from host genomes carrying the prophage and "
        "is not a measure of free virus particles.",
        claims,
    )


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


def unclassified_fraction(run: Path, context: dict) -> Finding:
    path = run / "results/result_summary/annotation.tsv"
    rows = read_tsv(path)
    claims = ["catalog.taxonomy"]
    # State words: lib/states.py (disabled, empty_candidates); a run before 2026-11-20 wrote not_run and
    # no_candidates, which public_state translates.
    state = rows[0].get("genomad_state") if rows else None
    if not rows or "genomad_lineage" not in rows[0] or state is None or public_state(state) == DISABLED:
        return Finding(
            "unclassified_fraction",
            "not_assessed",
            "no geNomAD lineages in result_summary (result_summary or geNomAD did not run)",
            {"missing": relative(run, path)},
            claims=claims,
        )
    ran = [row for row in rows if public_state(row["genomad_state"]) != EMPTY_CANDIDATES]
    unclassified = [
        row
        for row in ran
        if not row["genomad_lineage"].strip() or row["genomad_lineage"].strip() == "Unclassified"
    ]
    share = len(unclassified) / len(ran) if ran else 0.0
    evidence = {"source": relative(run, path), "votus": len(ran), "unclassified": len(unclassified)}
    state = "flag" if share >= UNCLASSIFIED_FLAG else "caveat"
    return Finding(
        "unclassified_fraction",
        state,
        f"{len(unclassified)} of {len(ran)} vOTUs ({share:.1%}) have no geNomAD lineage",
        evidence,
        f"Report that {share:.0%} of vOTUs could not be assigned a lineage; do not describe them as novel taxa "
        "on that basis.",
        claims,
    )


def replicate_count(run: Path, context: dict) -> Finding:
    samples = context.get("samples", [])
    claims = ["abundance.replication"]
    evidence = {"samples": len(samples), "minimum_for_group_statements": MIN_SAMPLES}
    if len(samples) >= MIN_SAMPLES:
        return Finding(
            "replicate_count",
            "caveat",
            f"{len(samples)} samples; whether they are independent biological replicates per group is not "
            "recorded in the run",
            evidence,
            "State how many independent biological replicates each compared group has.",
            claims,
        )
    return Finding(
        "replicate_count",
        "flag",
        f"only {len(samples)} sample(s); between-sample or between-group statements are descriptive",
        evidence,
        "Present differences between samples as descriptive; no group-level conclusion follows from "
        f"{len(samples)} sample(s).",
        claims,
    )


CHECKS = (non_viral_votus, prophage_reads, read_proportion, unclassified_fraction, replicate_count)


def run_context(run: Path) -> dict:
    record_path = run / "provenance/run.json"
    if not record_path.is_file():
        raise ConfigError(f"{run} has no recorded run identity", code="RUN003")
    identity = json.loads(record_path.read_text()).get("scientific_identity", {})
    return {
        "assay": identity.get("assay"),
        "samples": sorted(identity.get("samples", {})),
        "effective": latest_effective_config(run),
    }


def claim_ids(repo: Path) -> set[str]:
    ids = set()
    for path in claim_files(repo):
        ids |= {item["id"] for item in yaml.safe_load(path.read_text())["claims"]}
    return ids


def audit(run: Path, repo: Path) -> list[Finding]:
    run = Path(run).resolve()
    context = run_context(run)
    findings = [check(run, context) for check in CHECKS]
    known = claim_ids(repo)
    for finding in findings:
        unknown = set(finding.claims) - known
        if unknown or finding.state not in STATES:
            raise ValueError(
                f"audit check {finding.id}: unknown claims {sorted(unknown)} or state {finding.state}"
            )
    return findings


def render(findings: list[Finding]) -> list[str]:
    lines = []
    for finding in findings:
        lines.append(f"AUDIT [{finding.id}] {finding.state}: {finding.summary}")
        if finding.wording:
            lines.append(f"  WORDING: {finding.wording}")
    return lines


def write_audit(run: Path, out: Path, repo: Path) -> list[Path]:
    findings = audit(run, repo)
    out.mkdir(parents=True, exist_ok=True)
    # The run's directory name and identity, not its absolute path: the audit goes into submission
    # packages, and a path would publish the machine's directory layout.
    record = Path(run) / "provenance/run.json"
    identity = json.loads(record.read_text()).get("identity", "") if record.is_file() else ""
    data = {
        "run": Path(run).resolve().name,
        "run_identity": identity,
        "findings": [asdict(item) for item in findings],
    }
    report, text = out / "audit.json", out / "audit.md"
    report.write_text(json.dumps(data, indent=2) + "\n")
    lines = [
        "# Result audit",
        "",
        f"Run `{data['run']}` (run identity `{identity[:12] or '?'}`). Read-only checks; see `config/claims/` "
        "for claim ids.",
        "",
    ]
    for finding in findings:
        lines += [f"## {finding.id}: {finding.state}", "", finding.summary, ""]
        if finding.wording:
            lines += [f"Suggested wording: {finding.wording}", ""]
        lines += [
            f"Claims: {', '.join(finding.claims)}",
            "",
            "```json",
            json.dumps(finding.evidence, indent=1),
            "```",
            "",
        ]
    text.write_text("\n".join(lines))
    return [report, text]
