"""Methods draft, software list and citations, written from a run's own records.

``pipeline.py methods --run RUN`` reads ``provenance/run.json`` (installed packages of every
environment, database versions) and the latest attempt's ``effective-config.json`` (enabled
modules with their merged settings). It writes ``methods.md`` (one paragraph per enabled
module, then software, databases and all settings), ``software.tsv`` and ``references.bib``
(the subset of ``docs/references/references.bib`` the run used). Versions and settings come
from the run, never from today's defaults. The text is a draft for the authors to edit.
"""

from __future__ import annotations

import csv
import json
import re
from pathlib import Path

from control.config import ConfigError, MODULES

# tool key -> (display name, package names to look up, citation key or None)
TOOLS = {
    "snakemake": ("Snakemake", ["snakemake"], "snakemake"),
    "fastp": ("fastp", ["fastp"], "fastp"),
    "bwa": ("BWA-MEM", ["bwa"], "bwa"),
    "samtools": ("SAMtools", ["samtools"], "samtools"),
    "megahit": ("MEGAHIT", ["megahit"], "megahit"),
    "vibrant": ("VIBRANT", ["vibrant"], "vibrant"),
    "virsorter2": ("VirSorter2", ["virsorter"], "virsorter2"),
    "deepvirfinder": ("DeepVirFinder protocol", ["pytorch", "torch"], "deepvirfinder"),
    "checkv": ("CheckV", ["checkv"], "checkv"),
    "blast": ("BLAST+", ["blast"], "blast"),
    "coverm": ("CoverM", ["coverm"], "coverm"),
    "genomad": ("geNomad", ["genomad"], "genomad"),
    "phabox": ("PhaBOX", ["phabox"], "phabox"),
    "eggnog": ("eggNOG-mapper", ["eggnog-mapper"], "eggnogmapper"),
    "diamond": ("DIAMOND", ["diamond"], "diamond"),
    "dram": ("DRAM-v", ["dram"], "dram"),
    "iphop": ("iPHoP", ["iphop"], "iphop"),
    "gtdbtk": ("GTDB-Tk", ["gtdbtk"], "gtdbtk"),
    "crispropendb": ("CrisprOpenDB", [], "crispropendb"),
    "vcontact3": ("vConTACT3", ["vcontact3"], None),
    "metabat2": ("MetaBAT 2", ["metabat2"], "metabat2"),
    "concoct": ("CONCOCT", ["concoct"], "concoct"),
    "maxbin2": ("MaxBin 2", ["maxbin2"], "maxbin2"),
    "dastool": ("DAS Tool", ["das_tool"], "dastool"),
    "refinem": ("RefineM", ["refinem"], "refinem"),
    "checkm2": ("CheckM2", ["checkm2"], "checkm2"),
    "gunc": ("GUNC", ["gunc"], "gunc"),
    "drep": ("dRep", ["drep"], "drep"),
    "kofamscan": ("KofamScan", ["kofamscan"], "kofamkoala"),
    "hmmer": ("HMMER", ["hmmer"], "hmmer"),
    "amrfinderplus": ("AMRFinderPlus", ["ncbi-amrfinderplus"], "amrfinderplus"),
    "kraken2": ("Kraken 2", ["kraken2"], "kraken2"),
    "bracken": ("Bracken", ["bracken"], "bracken"),
    "metaphlan": ("MetaPhlAn", ["metaphlan"], "metaphlan"),
    "humann": ("HUMAnN", ["humann"], "humann"),
    "minced": ("MinCED", ["minced"], "crt"),
    "defensefinder": ("DefenseFinder", ["defense-finder", "mdmparis-defense-finder"], "defensefinder"),
    "bowtie2": ("Bowtie 2", ["bowtie2"], "bowtie2"),
    "instrain": ("inStrain", ["instrain"], "instrain"),
    "mmseqs2": ("MMseqs2", ["mmseqs2"], "mmseqs2"),
    "barrnap": ("barrnap", ["barrnap"], None),
    "mafft": ("MAFFT", ["mafft"], "mafft"),
    "iqtree": ("IQ-TREE", ["iqtree"], "iqtree"),
    "prodigal": ("Prodigal", ["prodigal"], "prodigal"),
    "pyrodigal": ("Pyrodigal", ["pyrodigal"], "pyrodigal"),
    "seqkit": ("SeqKit", ["seqkit"], "seqkit"),
}
DATABASE_CITATIONS = {"checkv": "checkv", "imgvr": "imgvr", "silva_ssu": "silva", "genomad": "genomad"}


def module_tools(module: str, p: dict) -> list[str]:
    """Tools a module ran with its effective settings."""
    selected = lambda key: [name for name, on in (p.get(key) or {}).items() if on]  # noqa: E731
    fixed = {
        "qc": ["fastp"],
        "host_filter": ["bwa", "samtools"],
        "assembly": ["megahit"],
        "viral_quality": ["checkv"],
        "catalog_quality": ["checkv"],
        "viral_catalog": ["blast", "checkv"],
        "amg_evidence": ["dram"],
        "crispr_host_prediction": ["crispropendb", "blast"],
        "gene_sharing": ["vcontact3"],
        "mag_quality": ["checkm2", "gunc"],
        "mag_abundance": ["coverm"],
        "mag_annotation": ["eggnog", "kofamscan", "hmmer"],
        "crispr": ["minced", "blast"],
        "defense": ["defensefinder"],
        "microdiversity": ["bowtie2", "instrain"],
        "euk_rrna": ["barrnap", "blast"],
        "reference_comparison": ["blast"],
        "marker_tree": ["mafft", "iqtree"],
        "functional_annotation": ["diamond", "hmmer", "amrfinderplus", "blast"],
        "reference_annotation": ["mmseqs2", "diamond"],
    }
    if module == "viral_detection":
        return selected("tools")
    if module == "viral_abundance":
        return ["bwa", "samtools"] + (["coverm"] if p.get("coverm_policies") else [])
    if module == "viral_annotation":
        mapping = {
            "genomad": ["genomad"],
            "phabox": ["phabox"],
            "imgvr": ["blast"],
            "eggnog": ["eggnog", "diamond"],
            "dramv": ["dram"],
        }
        return [tool for name in selected("tools") for tool in mapping.get(name, [])]
    if module == "host_prediction":
        return ["iphop"] + (["gtdbtk"] if p.get("mode") in ("custom", "both") else [])
    if module == "mag_binning":
        return ["bwa", "samtools", "metabat2", "concoct", "maxbin2", "dastool"] + (
            ["refinem"] if p.get("refinem_audit") else []
        )
    if module == "mag_catalog":
        return ["drep"] + (["gtdbtk"] if p.get("taxonomy") else [])
    if module == "microbial_profiles":
        return selected("tools")
    return fixed.get(module, [])


def load_run(run: Path) -> dict:
    record_path = run / "provenance/run.json"
    latest_path = run / "provenance/latest-attempt.json"
    if not record_path.is_file() or not latest_path.is_file():
        raise ConfigError(f"{run} has no recorded run identity or attempt", code="RUN003")
    record = json.loads(record_path.read_text())
    attempt = json.loads(latest_path.read_text())
    directory = run / "provenance/attempts" / attempt["attempt"]
    effective = json.loads((directory / "effective-config.json").read_text())
    started = json.loads((directory / "record.json").read_text()).get("started")
    return {
        "record": record,
        "attempt": attempt,
        "effective": effective,
        "snakemake": snakemake_version(run, started),
    }


def snakemake_version(run: Path, started: str | None) -> str | None:
    """The Snakemake version the attempt ran with, from the header of its own log."""
    from control.failures import find_snakemake_log

    log = find_snakemake_log(run, started)
    found = re.search(r"Snakemake version: (\S+)", log.read_text(errors="replace")[:4096]) if log else None
    return found.group(1) if found else None


def installed_versions(environments: dict) -> dict[str, set[str]]:
    versions: dict[str, set[str]] = {}
    for packages in environments.values():
        listed = (
            packages
            if isinstance(packages, list)
            else packages.get("conda", []) + packages.get("python_distributions", [])
        )
        for package in listed:
            versions.setdefault(str(package.get("name", "")).lower(), set()).add(str(package.get("version")))
    return versions


VERSION_PREFIX = {"deepvirfinder": "PyTorch "}  # the protocol has no version of its own
# Further citations for a tool: DeepVirFinder is cited for the method and for the protocol it runs.
EXTRA_CITATIONS = {"deepvirfinder": ["deepvirfinder_protocol"]}
# Upstream of the pinned and patched script (workflow/scripts/vendor/deepvirfinder/README.md).
DVF_PROTOCOL = "version 1.2, github.com/secdio/DeepVirFinder_protocol commit 6bc7895"


def version_of(tool: str, versions: dict[str, set[str]]) -> str:
    for name in TOOLS[tool][1]:
        found = versions.get(name.lower())
        if found:
            return VERSION_PREFIX.get(tool, "") + ", ".join(sorted(found))
    return "version not recorded"


def named(tool: str, versions: dict[str, set[str]]) -> str:
    display, _, _ = TOOLS[tool]
    version = version_of(tool, versions)
    return display if version == "version not recorded" else f"{display} {version}"


def paragraph(module: str, p: dict, v: dict[str, set[str]]) -> str:
    """One methods paragraph; core modules state the behaviour and settings, others list tools."""
    n = lambda tool: named(tool, v)  # noqa: E731
    if module == "qc":
        return (
            f"Reads were trimmed and filtered with {n('fastp')} (minimum length {p['min_length_bp']} bp, "
            f"qualified base quality Phred {p['qualified_quality_phred']}, at most {p['n_base_limit']} N bases per read)."
        )
    if module == "host_filter":
        return (
            f"Reads were aligned to the host reference with {n('bwa')}; only pairs in which neither mate aligned "
            f"were kept ({n('samtools')})."
        )
    if module == "assembly":
        return (
            f"Each sample was assembled separately with {n('megahit')} (k-mer list {p['k_list']}, minimum k-mer "
            f"count {p['min_count']}, contigs of at least {p['min_contig_length_bp']} bp)."
        )
    if module == "viral_detection":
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
        return (
            "Viral contigs were predicted with "
            + "; ".join(parts)
            + ". Candidates of all selected tools were combined (union by sequence)."
        )
    if module == "viral_quality":
        evidence = (
            ""
            if not p["min_viral_genes"]
            else f", supported by at least {p['min_viral_genes']} viral genes, more than one prediction tool or CheckV medium quality or better"
        )
        return (
            f"Candidates were assessed with {n('checkv')}. Community candidates were at least "
            f"{p['community_min_length']} bp long with contamination at most {p['community_max_contamination']}%{evidence}; "
            f"genome-quality candidates were at least {p['genome_min_length']} bp"
            + (" (or complete)" if p["allow_complete_below_length"] else "")
            + f", with contamination at most {p['genome_max_contamination']}% and CheckV quality {p['genome_min_quality']} or better."
        )
    if module == "viral_catalog":
        return (
            f"Sequences were clustered into vOTUs at {p['ani_percent']}% average nucleotide identity over at least "
            f"{p['shorter_sequence_coverage_percent']}% of the shorter sequence, from an all-versus-all {n('blast')} "
            "search and the anicalc and aniclust scripts of CheckV; the aniclust centroid represents each vOTU."
        )
    if module == "viral_abundance":
        floor = p["breadth_filtered"]["min_reference_coverage_percent"]
        text = (
            f"Reads were aligned to the vOTU representatives with {n('bwa')}. With {n('samtools')}, a vOTU was counted "
            f"in a sample only where at least {floor}% of its length was covered; read counts, TPM, RPKM and mean "
            "depth were computed from these vOTU-sample pairs."
        )
        if p.get("coverm_policies"):
            text += f" {n('coverm')} profiles were computed in addition ({', '.join(p['coverm_policies'])} policies)."
        return text
    from control.config import DISCOVERED

    for discovered in DISCOVERED:
        if discovered["name"] == module:
            return str(discovered["methods"]).strip()
    tools = module_tools(module, p)
    if not tools:
        return f"The {module} module summarised results of other modules (ViroStack scripts)."
    return f"The {module} module used " + ", ".join(n(tool) for tool in tools) + "."


def flatten(value, prefix=""):
    if isinstance(value, dict):
        for key, inner in value.items():
            yield from flatten(inner, f"{prefix}{key}.")
    else:
        yield prefix.rstrip("."), value


def bib_entries(keys: set[str], bib: Path) -> str:
    text = bib.read_text()
    entries = re.split(r"\n(?=@)", text)
    chosen = [
        entry.strip()
        for entry in entries
        if (m := re.match(r"@\w+\{([^,]+),", entry.strip())) and m.group(1) in keys
    ]
    return "\n\n".join(chosen) + "\n"


def write_methods(run: Path, out: Path, repo: Path) -> list[Path]:
    data = load_run(run)
    identity = data["record"].get("scientific_identity", {})
    versions = installed_versions(identity.get("environments", {}))
    if data["snakemake"]:
        versions["snakemake"] = {data["snakemake"]}
    modules = data["effective"]["modules"]
    enabled = [name for name in MODULES if modules.get(name, {}).get("enabled")]
    used = ["snakemake"] + [
        tool for name in enabled for tool in module_tools(name, modules[name]["parameters"])
    ]
    used = list(dict.fromkeys(used))
    resources = identity.get("databases", {})
    lines = [
        "# Methods draft",
        "",
        f"Generated by `pipeline.py methods` from run `{run}` (run identity `{data['record'].get('identity', '?')[:12]}`, "
        f"attempt `{data['attempt']['attempt'][:12]}`). Versions and settings are those this run recorded. Edit freely; "
        "check every sentence against your study before publication.",
        "",
        "## Workflow",
        "",
        f"Analyses were run with ViroStack, a modular Snakemake workflow ({named('snakemake', versions)}), with one Conda "
        "environment per tool.",
        "",
        "## Steps",
        "",
    ]
    for name in enabled:
        lines += [f"**{name}.** " + paragraph(name, modules[name]["parameters"], versions), ""]
    lines += ["## Software", "", "| Tool | Version | Citation key |", "|---|---|---|"]
    rows = []
    for tool in used:
        display, packages, key = TOOLS[tool]
        if key and tool in EXTRA_CITATIONS:
            key = "; ".join([key, *EXTRA_CITATIONS[tool]])
        rows.append(
            {
                "tool": display,
                "packages": ",".join(packages),
                "version": version_of(tool, versions),
                "citation": key or "",
            }
        )
        lines.append(f"| {display} | {version_of(tool, versions)} | {key or 'see the tool documentation'} |")
    lines += ["", "## Databases", "", "| Database | Version |", "|---|---|"]
    lines += [f"| {name} | {entry.get('version', '?')} |" for name, entry in sorted(resources.items())]
    lines += ["", "## Settings of the enabled modules", ""]
    for name in enabled:
        lines += [f"### {name}", "", "| Setting | Value |", "|---|---|"]
        lines += [
            f"| `{key}` | `{json.dumps(value)}` |"
            for key, value in flatten(modules[name]["parameters"])
            if key
        ]
        lines.append("")
    out.mkdir(parents=True, exist_ok=True)
    methods, software, bib = out / "methods.md", out / "software.tsv", out / "references.bib"
    methods.write_text("\n".join(lines))
    with software.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=["tool", "packages", "version", "citation"], delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(rows)
    keys = {TOOLS[tool][2] for tool in used if TOOLS[tool][2]}
    keys |= {key for tool in used for key in EXTRA_CITATIONS.get(tool, [])}
    keys |= {DATABASE_CITATIONS[name] for name in resources if name in DATABASE_CITATIONS}
    bib.write_text(bib_entries(keys, repo / "docs/references/references.bib"))
    return [methods, software, bib]
