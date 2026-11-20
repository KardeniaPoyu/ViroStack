"""Method reporting owned by the crispr module."""


def paragraph(p, n, run, source_run=None):
    if p.get("import_arrays"):
        text = (
            "Archived MinCED arrays and spacers were imported by sample. Their file hashes and the "
            "assembly SHA-256 were checked against the archive manifest "
            f"(recorded threshold of at least {p['min_repeats']} repeats)."
        )
    else:
        text = (
            f"CRISPR arrays were detected in each sample's contigs with {n('minced')} "
            f"(at least {p['min_repeats']} repeats)."
        )
    if p["match_viruses"]:
        text += (
            f" Spacers were matched to the vOTU representatives with {n('blast')} blastn-short (E-value at most "
            f"1e-3); a match needed at least {p['min_identity']:g}% identity, at most {p['max_mismatch']} "
            + ("difference" if p["max_mismatch"] == 1 else "differences")
            + " (mismatches and gap columns counted together) and an alignment whose spacer coordinates "
            "cover all but at most one base of the spacer."
        )
    return text


def tools(p, run=None):
    return ([] if p.get("import_arrays") else ["minced"]) + (["blast"] if p.get("match_viruses") else [])
