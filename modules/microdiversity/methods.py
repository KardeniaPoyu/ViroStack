"""Method reporting owned by the microdiversity module."""


def paragraph(p, n, run, source_run=None):
    text = (
        f"For each sample, {run.reads()} were mapped to the vOTU representatives with {n('bowtie2')} "
        f"(unaligned reads discarded) and sorted with {n('samtools')}; {n('instrain')} profile computed "
        f"population microdiversity with a minimum coverage of {p['min_coverage']}."
    )
    if p["compare"]:
        text += (
            f" Profiles were compared between samples with inStrain compare at the same minimum coverage of "
            f"{p['min_coverage']}" + (" on the listed scaffolds." if p["compare_scaffolds"] else ".")
        )
    return text


def tools(p, run=None):
    return ["bowtie2", "samtools", "instrain"]
