"""Method reporting owned by the viral_abundance module."""

from control.config import BREADTH_POLICY, abundance_producer, recorded_policy_file, reuses_abundance
from pathlib import Path
import json


def paragraph(p, n, run, source_run=None):
    return abundance_paragraph(p, n, breadth_record_set(source_run))


def tools(p, run=None):
    return ["bwa", "samtools"] + (["coverm"] if p.get("coverm_policies") else [])


def breadth_record_set(run: Path | None) -> str | None:
    """Which alignment records a run's breadth_filtered counts used, from its own status record.

    ``primary`` (recorded as ``counted_records`` since the audit V04 fix: primary alignments only),
    ``all_mapped`` (a breadth_filtered record without it: samtools idxstats of every mapped record,
    samtools coverage without secondary records), None when the run has no readable record. Without a
    run (a paragraph rendered on its own) the answer is this release's, ``primary``."""
    if run is None:
        return "primary"
    path = recorded_policy_file(run, BREADTH_POLICY, "status")
    try:
        record = json.loads(path.read_text())
    except (OSError, ValueError):
        return None
    if not isinstance(record, dict) or record.get("policy") != BREADTH_POLICY:
        return None
    return record.get("counted_records") or "all_mapped"


def abundance_paragraph(p: dict, n, counted: str | None = "primary") -> str:
    """Mapping, then each computed policy with its record set, breadth rule and denominators.

    Everything comes from the run: ``p`` its recorded settings, ``counted`` the record set its
    breadth_filtered status record names (breadth_record_set), so a draft regenerated for a run of an
    earlier release describes that run's method (B4-D16 item 7)."""
    if "breadth_filtered" not in p or "coverm_policies" not in p:
        return (
            f"Reads were mapped to the vOTU representatives with {n('bwa')}, and abundance was computed with "
            f"the protocol {p.get('protocol', '(not recorded)')} of a ViroStack release before abundance "
            "policies, whose recorded settings are listed below. This draft does not describe that release's "
            "method; check it against that release's documentation."
        )
    floor = p["breadth_filtered"]["min_reference_coverage_percent"]
    coverm = p["coverm_policies"] or []
    mapping = (
        f"Reads were aligned to the vOTU representatives with {n('bwa')} (default settings) and sorted with "
        f"{n('samtools')}"
    )
    if counted == "primary":
        mapping += (
            "; each read (each mate of a pair) counted once, through its primary alignment, and "
            "secondary and supplementary alignments were not used."
        )
    else:
        mapping += "."
    text = [mapping]
    for policy in coverm:
        values = p[policy]
        text.append(
            f"{n('coverm')} (contig mode; {policy} policy) kept reads aligned with at least "
            f"{values['identity_percent']:g}% identity over at least {values['aligned_percent']:g}% of the read "
            f"with mapping quality at least {values['mapq']}; a vOTU was counted in a sample only where these reads "
            f"covered at least {values['breadth_fraction'] * 100:g}% of its length, and its count, TPM, RPKM and mean "
            "depth were set to zero elsewhere. TPM and RPKM are CoverM's, computed over all vOTUs before this "
            "breadth filter and not renormalised after it."
        )
    if coverm and counted != "primary":
        text.append(
            "CoverM counted each read once, through its primary alignment (CoverM leaves out secondary "
            "alignments, and supplementary alignments were excluded)."
        )
    breadth = (
        f"For the breadth_filtered policy, a vOTU was counted in a sample only where at least {floor}% of its "
        "length was covered (samtools coverage); counts, TPM (normalised over the retained vOTUs of the sample), "
        "RPKM (per million reads retained on the catalog after this filter) and mean depth were computed from "
        "these vOTU-sample pairs."
    )
    if counted == "all_mapped":
        breadth += (
            " Its read counts came from samtools idxstats, which counts every mapped alignment record, so a read "
            "with secondary or supplementary alignments was counted once for each of them, and its breadth and "
            "mean depth from samtools coverage, which leaves out secondary but keeps supplementary alignments."
        )
    elif counted is None:
        breadth += (
            " The run's records do not say which alignment records these counts used (no readable "
            "breadth_filtered status record): ViroStack releases before the audit V04 fix counted every mapped "
            "alignment record, later ones only primary alignments."
        )
    text.append(breadth)
    if "default_policy" in p:
        text.append(f"Downstream analyses used the {p['default_policy']} policy unless stated otherwise.")
    else:
        text.append(
            "Downstream analyses used the breadth_filtered policy unless stated otherwise (the run's "
            "configuration names no default policy; breadth_filtered was the default of its release)."
        )
    return " ".join(text)


def reused(effective: dict, run: Path) -> dict | None:
    """What a run made by ``extend --from-run`` records of the viral_abundance it reused; None otherwise.

    ``name``, ``identity`` and ``attempt`` of the source run come from the reuse record (the directory
    name, not the path: the draft goes into submission packages). ``parameters``, ``effective``,
    ``versions`` and ``run`` come from the source run's own records; ``error`` says why they could not be
    read (the paragraph then says so instead of describing a method)."""
    from control.methods import installed_versions

    if not reuses_abundance(effective):
        return None
    record = effective["reuse"]
    reuse = {
        "name": Path(str(record.get("source_run"))).name,
        "identity": str(record.get("source_run_identity") or "?")[:12],
        "attempt": str(record.get("source_attempt") or "?")[:12],
        "error": None,
    }
    try:
        producer = abundance_producer(effective, run)
        source_record = json.loads((producer.run / "provenance/run.json").read_text())
    except (OSError, ValueError) as exc:
        return {**reuse, "error": str(exc)}
    environments = (source_record.get("scientific_identity") or {}).get("environments", {})
    return {
        **reuse,
        "run": producer.run,
        "effective": producer.effective,
        "parameters": producer.parameters(),
        "versions": installed_versions(environments),
    }


def reused_paragraph(reuse: dict) -> str:
    """The viral_abundance paragraph of a run that reused the module's matrices from another run."""
    from control.methods import named

    text = (
        f"Abundance was not computed again in this run: the viral_abundance matrices of run `{reuse['name']}` "
        f"(run identity `{reuse['identity']}`, attempt `{reuse['attempt']}`) were reused with ViroStack's "
        "`extend --from-run`, which reuses a product only when the samples and the settings, inputs, "
        "databases and code of the module and of every module upstream of it are unchanged."
    )
    if reuse["error"] is not None:
        return text + (
            f" That run's records could not be read when this draft was written ({reuse['error']}); take "
            "the abundance method from that run's own methods draft."
        )
    n = lambda tool: named(tool, reuse["versions"])  # noqa: E731
    method = abundance_paragraph(reuse["parameters"], n, breadth_record_set(reuse["run"]))
    return f"{text} That run computed them as follows. {method}"
