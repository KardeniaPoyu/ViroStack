"""Methods and tool choices recorded by the mag_virus_integration module."""


def paragraph(p, n, run, source_run=None):
    return (
        "A MAG-by-sample matrix of CoverM relative abundance was built for the representative MAGs with their "
        "GTDB taxonomy. Virus-MAG pairs were listed only for genome-level iPHoP predictions to this study's MAGs, "
        "with the vOTU TPM and MAG relative abundance in each sample; genus-level predictions were not converted "
        "into MAG links. Each pair was counted once, with the number of samples in which the vOTU, the MAG or "
        "both were detected; the per-sample rows include samples in which neither was detected. The pairs are "
        "computational host associations, not evidence of infection; detection in the same sample is not "
        "host support, and whether a prediction depends on a prophage in the MAG or on a shared assembly was "
        "not assessed."
    )
