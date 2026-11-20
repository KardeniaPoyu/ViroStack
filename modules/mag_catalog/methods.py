"""Methods and tool choices recorded by the mag_catalog module."""

from control.methods import percent


def paragraph(p, n, run, source_run=None):
    quality = run.parameters("mag_quality")
    explicit = p.get("dereplication") or {}
    parts, own = [], []
    for label, bound, key in (
        ("completeness", "at least", "min_completeness"),
        ("contamination", "at most", "max_contamination"),
    ):
        if explicit.get(key) is not None:
            parts.append(f"{label} {bound} {explicit[key]}%")
            own.append(label)
        elif quality:
            parts.append(f"{label} {bound} {quality[label]}%")
        else:
            parts.append(f"the {label} threshold of mag_quality")
    if not own and not quality:
        filters = "the completeness and contamination thresholds of mag_quality"
    else:
        filters = " and ".join(parts)
        if len(own) == 2:
            filters += ", both set in mag_catalog.dereplication"
        elif own:
            other = "contamination" if own == ["completeness"] else "completeness"
            filters += f", {own[0]} set in mag_catalog.dereplication and {other} taken from mag_quality"
        else:
            filters += ", both taken from the mag_quality thresholds"
    text = (
        f"Selected genomes were dereplicated with {n('drep')} (dereplicate; primary clustering at "
        f"{percent(p['primary_ani'])} ANI, secondary clustering at {percent(p['secondary_ani'])} ANI computed with "
        f"fastANI over an aligned fraction of at least {percent(p['aligned_fraction'])}; genomes of at least 50 kb "
        f"with {filters}), and one representative per secondary cluster was kept."
    )
    if p["taxonomy"]:
        text += f" Representatives were classified with {n('gtdbtk')} classify_wf (GTDB release {p['gtdb_release']})."
    return text


def tools(p, run=None):
    return ["drep"] + (["gtdbtk"] if p.get("taxonomy") else [])
