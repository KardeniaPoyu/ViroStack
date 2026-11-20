"""Reference carried by a saved candidate import."""

from control.methods import DVF_PROTOCOL


def references(p, run=None):
    return ["genomad"] if p.get("genomad_candidate_import") else []


def paragraph(p, n, run, source_run=None):
    parts = []
    tools = [name for name, on in p["tools"].items() if on]
    if "vibrant" in tools:
        parts.append(n("vibrant"))
    if "virsorter2" in tools:
        parts.append(f"{n('virsorter2')} (contigs of at least {p['virsorter2_min_length_bp']} bp)")
    if "deepvirfinder" in tools:
        source = (
            "a user-supplied DeepVirFinder script"
            if p.get("deepvirfinder_script")
            else f"the DeepVirFinder PyTorch protocol ({DVF_PROTOCOL}) and its models"
        )
        parts.append(
            f"DeepVirFinder, run with {source} (contigs of at least {p['deepvirfinder_min_length_bp']} bp, "
            f"score at least {p['deepvirfinder_score']} and p-value at most {p['deepvirfinder_pvalue']})"
        )
    detection = "Viral contigs were predicted with " + "; ".join(parts) + ". " if parts else ""
    if p.get("genomad_candidate_import"):
        detection += "Previously selected geNomad calls were imported and verified against the same sample assemblies. "
    return (
        detection + "Candidates of all selected tools were combined (union by sequence) and tool support was "
        "counted per identical sequence; tools whose calls overlapped on the same contig were recorded "
        "separately."
    )


def tools(p, run=None):
    return [name for name, on in (p.get("tools") or {}).items() if on]
