"""Methods draft, software list and citations, written from a run's own records.

``pipeline.py methods --run RUN`` reads ``provenance/run.json`` (installed packages of every
environment, database versions) and the latest attempt's ``effective-config.json`` (enabled
modules with their merged settings). It writes ``methods.md`` (one paragraph per enabled
module that computes something, stating what it did and with which settings; the offline report
has none), then software, databases and all settings), ``software.tsv`` and ``references.bib``
(the subset of ``docs/references/references.bib`` the run used). Versions and settings come
from the run, never from today's defaults. The text is a draft for the authors to edit.

A run made by ``extend --from-run`` that reused viral_abundance has the module off in its own
configuration; its draft still gets a viral_abundance paragraph, written from the source run's records
(settings of the attempt the reuse record names, tool versions, breadth_filtered status record) and
naming that run by its directory name and identity, and the consumers bound to the reused matrices
say so instead of "the supplied abundance table".
"""

from __future__ import annotations

import csv
import json
import re
from pathlib import Path

from control.config import (
    ABUNDANCE_FILES,
    BREADTH_POLICY,
    BUILTIN_MODULES,
    ConfigError,
    abundance_folder,
    abundance_producer,
    recorded_default_policy,
    recorded_policy_file,
    reuses_abundance,
)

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


class RunContext:
    """What the rest of the run supplies to a module: enabled modules and declared inputs.

    Built from the attempt's effective configuration. Without one (a paragraph rendered on its own),
    no other module is enabled and no input file is declared.
    """

    def __init__(self, config: dict | None = None):
        config = config or {}
        self.modules = config.get("modules") or {}
        self.inputs = config.get("inputs") or {}
        self.reuse = config.get("reuse") if reuses_abundance(config) else None

    def reused_matrix(self, path) -> tuple[str | None, str] | None:
        """(policy, source run name) when ``path`` is a viral_abundance matrix reused from another run."""
        if not path or self.reuse is None:
            return None
        for entry in self.reuse["entries"]:
            if entry["module"] == "viral_abundance" and Path(str(entry["path"])) == Path(str(path)):
                folder = Path(str(entry["path"])).parent.name
                policy = next((name for name in ABUNDANCE_FILES if abundance_folder(name) == folder), None)
                return policy, Path(str(self.reuse["source_run"])).name
        return None

    def enabled(self, module: str) -> bool:
        return bool((self.modules.get(module) or {}).get("enabled"))

    def parameters(self, module: str) -> dict | None:
        return (self.modules.get(module) or {}).get("parameters")

    def predicts_proteins(self) -> bool:
        """workflow/rules/genes.smk runs Prodigal unless inputs.proteins names a protein file."""
        return not self.inputs.get("proteins")

    def reads(self) -> str:
        """The reads CTX.reads() hands to read-based modules."""
        if self.enabled("host_filter"):
            return "host-depleted reads"
        if self.enabled("qc"):
            return "quality-filtered reads"
        return "the supplied reads"


def module_tools(module: str, p: dict, config: dict | None = None) -> list[str]:
    """Tools a module ran with its effective settings (shared gene prediction counts for its users)."""
    run = RunContext(config)
    selected = lambda key: [name for name, on in (p.get(key) or {}).items() if on]  # noqa: E731
    genes = ["prodigal"] if run.predicts_proteins() else []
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
        "microdiversity": ["bowtie2", "samtools", "instrain"],
        "reference_comparison": ["blast"],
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
            "eggnog": genes + ["eggnog", "diamond"],
            "dramv": (["virsorter2"] if p.get("dramv_context") else []) + ["dram"],
        }
        return [tool for name in selected("tools") for tool in mapping.get(name, [])]
    if module == "host_prediction":
        custom = p.get("mode") in ("custom", "both") and p.get("build_trees")
        return ["iphop"] + (["gtdbtk"] if custom else [])
    if module == "mag_binning":
        # DAS Tool runs with --search_engine diamond (workflow/scripts/mag/operations.py).
        return ["bwa", "samtools", "metabat2", "concoct", "maxbin2", "dastool", "diamond"] + (
            ["refinem"] if p.get("refinem_audit") else []
        )
    if module == "mag_catalog":
        return ["drep"] + (["gtdbtk"] if p.get("taxonomy") else [])
    if module == "mag_annotation":
        tools = p.get("tools") or {}
        return (
            ["prodigal"]
            + (["eggnog"] if tools.get("eggnog") else [])
            + (["kofamscan", "hmmer"] if tools.get("kofam") else [])
            + (["diamond"] if p.get("databases") else [])
        )
    if module == "microbial_profiles":
        tools = selected("tools")
        # HUMAnN runs MetaPhlAn for its taxonomic prescreen.
        return tools + (["metaphlan"] if "humann" in tools and "metaphlan" not in tools else [])
    if module == "functional_annotation":
        # genes.smk predicts proteins whenever functional_annotation is enabled.
        return (
            genes
            + (["diamond"] if p.get("diamond_databases") else [])
            + (["hmmer"] if p.get("hmm_profiles") else [])
            + (["amrfinderplus"] if p.get("amrfinder") else [])
            + (["blast"] if p.get("resfinder") else [])
        )
    if module == "reference_annotation":
        envhog = (p.get("envhogdb_mmseqs") or {}).get("enabled")
        refseq = (p.get("refseq_viral") or {}).get("enabled")
        return (
            (genes if envhog or refseq else [])
            + (["mmseqs2"] if envhog else [])
            + (["diamond"] if refseq else [])
        )
    if module == "defense":
        return (genes if p.get("target") == "viruses" else []) + ["defensefinder"]
    if module == "marker_tree":
        return ([] if p.get("proteins") else genes) + ["mafft", "iqtree"]
    if module == "crispr":
        return ([] if p.get("import_arrays") else ["minced"]) + (["blast"] if p.get("match_viruses") else [])
    if module == "euk_rrna":
        return ["barrnap"] + (["seqkit", "blast"] if p.get("classify") else [])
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
    attempt_record = json.loads((directory / "record.json").read_text())
    return {
        "record": record,
        "attempt": attempt,
        "attempt_record": attempt_record,
        "effective": effective,
        "snakemake": snakemake_version(run, attempt_record.get("started")),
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


def module_versions(
    module: str, environments: dict, versions: dict[str, set[str]], repo: Path
) -> dict[str, set[str]]:
    """Versions for one module's paragraph.

    A package installed in the module's own environments (the ``CTX.env`` names of its rules) takes the
    versions found there, so a tool installed in several environments shows the one this module ran; any
    other package keeps the run-wide versions (tools of shared steps such as gene prediction, or a
    module whose environments cannot be read)."""
    from control.reuse_equiv import module_entries

    entry = module_entries(str(Path(repo).resolve())).get(module)
    if entry is None:
        return versions
    own = installed_versions({name: environments[name] for name in entry.envs if name in environments})
    for tool, environment in TOOL_ENVIRONMENT.get(module, {}).items():
        if environment in environments:
            exact = installed_versions({environment: environments[environment]})
            own.update(
                {
                    package.lower(): exact[package.lower()]
                    for package in TOOLS[tool][1]
                    if package.lower() in exact
                }
            )
    return {**versions, **own}


# A tool whose package is also a dependency in another environment of the same module: the environment its
# rule runs in. IMG/VR blastn runs in `catalog` (modules/viral_annotation/rules.smk, _annotation_envs);
# PhaBOX's environment carries another BLAST+.
TOOL_ENVIRONMENT = {"viral_annotation": {"blast": "catalog"}}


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


def percent(fraction: float) -> str:
    return f"{fraction * 100:g}%"


def listing(items: list[str]) -> str:
    return items[0] if len(items) == 1 else ", ".join(items[:-1]) + " and " + items[-1]


def proteins_of_catalog(n, run: RunContext) -> str:
    if run.predicts_proteins():
        return f"proteins predicted from the vOTU representatives with {n('prodigal')} (metagenome mode)"
    return "the supplied protein file"


def run_default_policy(parameters: dict | None) -> str | None:
    """The default abundance policy of a run's recorded viral_abundance settings (B4-D5: breadth_filtered
    when a configuration of the breadth_filtered protocol names none); None when they do not say."""
    if parameters is None:
        return None
    effective = {"modules": {"viral_abundance": {"enabled": True, "parameters": parameters}}}
    try:
        return recorded_default_policy(effective)
    except ValueError:
        return None


def tpm_source(explicit, run: RunContext, policy: str | None = None) -> str:
    """Where an evidence module reads vOTU TPM: an explicit table first, else viral_abundance.

    No policy (or "default") is the run's own default policy (run_default_policy), which the consumers'
    rules resolved in that run."""
    reused = run.reused_matrix(explicit)
    if reused:
        policy, source = reused
        shown = f" ({policy} policy)" if policy else ""
        return f"the vOTU TPM matrix of viral_abundance{shown}, reused from run `{source}`"
    if explicit:
        return "the supplied abundance table"
    if policy in (None, "default"):
        policy = run_default_policy(run.parameters("viral_abundance")) or policy
    if policy is None:
        return "the vOTU TPM matrix of viral_abundance"
    return f"the vOTU TPM matrix of viral_abundance ({policy} policy)"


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


# The rules refuse to enable these modules with nothing selected; the sentence only covers a bare template.
NOTHING_SELECTED = "No step of this module was selected."


# Paragraphs of the modules beyond the core chain. Each reads the module's settings `p` (template keys
# with p[key]), names tools through `n` so recorded versions appear, and asks `run` what other modules
# supplied. The wording stays within the claims (config/claims/, docs/usage/results.md): host
# predictions are computational associations, AMG and other annotations are genes carried, not expressed.


def viral_annotation(p, n, run):
    tools = [name for name, on in p["tools"].items() if on]
    parts = []
    if "genomad" in tools:
        parts.append(
            f"{n('genomad')} (end-to-end workflow; its taxonomy and aggregated chromosome, plasmid and virus "
            "scores were kept)"
        )
    if "phabox" in tools:
        parts.append(
            f"{n('phabox')} (PhaBOX2 end_to_end task with --skip Y, contigs of at least "
            f"{p['phabox_min_length_bp']} bp)"
        )
    if "imgvr" in tools:
        parts.append(
            f"{n('blast')} blastn against IMG/VR (at most {p['imgvr_max_targets']} target sequences per query, "
            f"E-value at most {p['imgvr_evalue']:g}; tabular output with the alignment trace-back string btop)"
        )
    if "eggnog" in tools:
        parts.append(f"{n('eggnog')} in DIAMOND mode on {proteins_of_catalog(n, run)}")
    if "dramv" in tools:
        parts.append(f"{n('dram')} (contigs of at least {p['dramv_min_length_bp']} bp)")
    text = (
        "The vOTU representatives were annotated with "
        + "; ".join(parts)
        + ". The native output of each tool was kept; no consensus was formed between tools."
    )
    if "dramv" in tools and p["dramv_context"]:
        text += (
            f" For auxiliary-gene context, {n('virsorter2')} was run separately on representatives of at least "
            f"{p['context_min_length_bp']} bp to prepare DRAM-v input; representatives whose complete sequence "
            "occurred exactly once in that output were annotated again by DRAM-v with this context, and these "
            "annotations replaced the ordinary ones for those representatives."
        )
    elif "dramv" in tools:
        text += " DRAM-v ran without VirSorter2 context input."
    if "dramv" in tools:
        text += (
            " The DRAM-v auxiliary flags for cell-entry CAZymes (A) and transposons (T), which DRAM 1.4.6 does "
            "not set, were re-derived from DRAM's own rules (T on every gene of a sequence that carries a "
            "transposon gene); flags were only added, never removed."
        )
    return text


def host_prediction(p, n, run):
    mode = p["mode"]
    trees = (
        f"GTDB trees built with {n('gtdbtk')} de_novo_wf (GTDB release {p['gtdb_release']})"
        if p["build_trees"]
        else "supplied GTDB trees"
    )
    custom = f"a database extended with this study's MAGs by iPHoP add_to_db ({trees})"
    database = {
        "default": "the iPHoP host database",
        "custom": custom,
        "both": f"the iPHoP host database and, in a separate run, {custom}",
    }[mode]
    text = (
        f"Prokaryotic hosts of the vOTU representatives were predicted with {n('iphop')} (predict, --no_qc) "
        f"against {database}. Genus-level predictions at iPHoP's default minimum score of 90 were reported"
        + (
            "; for the extended database, genome-level predictions to the study's MAGs were reported too"
            if mode != "default"
            else ""
        )
        + "."
    )
    text += (
        " The representatives were predicted in batches of up to 1000 sequences, run side by side in groups of up "
        "to 16 threads (WIsH with at most 8 workers per group); one list of host genome contigs covered by at "
        "least half of any query sequence was built over all batches and used for every batch, so the batching "
        "does not change the predictions."
    )
    if mode == "both":
        text += " Predictions from the two databases were kept as separate evidence, not combined."
    if p["tool_evidence"]:
        text += " The native WiSH and RaFAH outputs of iPHoP were collected alongside."
    return text + " These are computational host associations, not evidence of infection."


def gene_sharing(p, n, run):
    return (
        f"Gene-sharing networks of the vOTU representatives with prokaryotic virus references of NCBI RefSeq "
        f"release 232 were built with {n('vcontact3')} (nucleotide input, --db-domain prokaryotes, "
        "--reduce-memory). Its taxonomic predictions from realm to genus were reported per rank as given: "
        "blank predictions as unassigned and multiple predictions as ambiguous."
    )


def amg_evidence(p, n, run):
    flags = run.enabled("contamination_flags") or p["contamination_flags"]
    checkv = "a supplied CheckV quality summary" if p["quality_summary"] else "CheckV of catalog_quality"
    regions = p["checkv_contamination"] or (not p["quality_summary"] and run.enabled("catalog_quality"))
    text = (
        "Auxiliary metabolic gene (AMG) candidates were the genes with DRAM-v AMG flags (other than F alone) in "
        "the flag-corrected DRAM-v annotations of the vOTU representatives. A candidate was high confidence when "
        "DRAM-v assigned the metabolic flag M and none of the flags A, V, P or T, its auxiliary score was 1 to 3 "
        "and came from the exact-sequence VirSorter2 context, and its vOTU was CheckV Complete or High-quality "
        f"({checkv}) with contamination at most {p['max_contamination']:g}%"
        + (
            ", the gene not overlapping a host region that CheckV delimited on it, and contamination of 0 for a "
            "vOTU on which CheckV delimited none"
            if regions
            # B4-D8: without coordinates a gene on a vOTU with contamination above 0 may lie in a host flank.
            else ", and, without CheckV region coordinates, contamination of 0 (above 0 the gene could lie in "
            "a host flank)"
        )
        + ". All other candidates were labelled review, with the reasons recorded. Whether the vOTU had a TPM "
        f"above zero in at least one sample ({tpm_source(p['abundance'], run)}) was reported for each gene "
        "and did not change its tier."
    )
    if p["demote_likely_bacterial"]:
        text += " Genes on vOTUs flagged as likely bacterial could not be high confidence."
    if p["likely_bacterial_carriers"] == "exclude":
        text += " Genes on vOTUs flagged as likely bacterial were excluded from the AMG tables."
    text += (
        f" Genome context was reported without changing the tiers: whether a gene lies within "
        f"{p['contig_end_window_bp']} bp of a contig end, and whether one of the {p['mobile_gene_window']} "
        f"neighbouring genes on either side is a mobile-element gene (KEGG or Pfam text matching "
        f"'{p['mobile_gene_pattern']}', or DRAM-v transposon)"
        + ("; the contamination flags of the carrying vOTU were added." if flags else ".")
    )
    return text + " An AMG candidate is a gene carried on a viral sequence, not evidence of its expression."


def contamination_flags(p, n, run):
    return (
        "Each vOTU representative was flagged likely bacterial when its geNomad chromosome score exceeded its "
        f"virus score, or when it carried at least {p['min_ribosomal_protein_genes']} ribosomal-protein genes "
        f"(DRAM-v genes whose {' or '.join(p['ribosomal_protein_columns'])} text matched "
        f"'{p['ribosomal_protein_pattern']}', case-sensitive), and plasmid-like when it was not likely "
        "bacterial and its plasmid score exceeded its virus score. A criterion without its source (no geNomad score or no DRAM-v "
        "row for the vOTU) was not applicable, and a flag depending on it was unresolved rather than false. "
        "The flags mark sequences; no vOTU was removed."
    )


def catalog_quality(p, n, run):
    return (
        f"The vOTU representatives were assessed with {n('checkv')} (end_to_end) for completeness, "
        "contamination and quality tier."
    )


def viral_diversity(p, n, run):
    source = tpm_source(p["abundance"], run, p["policy"])
    thresholds = listing([f"{value:g}" for value in p["core_prevalence_thresholds"]])
    return (
        f"Diversity was computed from {source}, converted to relative abundance per sample: observed vOTUs, "
        "Shannon index (natural logarithm), Gini-Simpson index and Bray-Curtis dissimilarity, with classical "
        f"principal coordinates analysis ({p['pcoa_axes']} axes reported, negative eigenvalues not corrected). "
        "From presence and absence, a vOTU accumulation curve (mean and standard deviation over "
        f"{p['accumulation_permutations']} random sample orders, seed {p['accumulation_seed']}), Chao2 and "
        "first- and second-order jackknife richness, the Baselga partition of Sorensen dissimilarity into "
        f"turnover and nestedness, prevalence and core vOTUs at prevalence thresholds {thresholds} were "
        "computed. Samples with zero total abundance were left out; no sample grouping was used."
    )


def sample_summary(p, n, run):
    return (
        "Descriptive per-sample tables were compiled from the enabled upstream modules: read retention after "
        "quality control, assembly size and N50, candidate support by detection tool, CheckV quality counts "
        "of the final candidates (each CheckV viral region counted on its own) and catalog size."
    )


def imgvr_coverage_description(source_run):
    if source_run is not None:
        table = source_run / "results/result_summary/annotation.tsv"
        if not table.is_file():
            return " The recorded run has no summary annotation table documenting the IMG/VR coverage rule."
        if (source_run / "provenance/products.json").exists():
            from control.identity import IdentityError
            from control.products import verify_import

            try:
                product = verify_import(table)
            except IdentityError:
                product = None
            if not product or Path(product["run"]).resolve() != source_run.resolve():
                return " The IMG/VR coverage rule could not be verified from the recorded annotation table."
        with table.open(newline="", encoding="utf-8") as handle:
            columns = set(next(csv.reader(handle, delimiter="\t"), ()))
        if not {"imgvr_qcov_hsp_union", "imgvr_scov_hsp_union"} <= columns:
            if "imgvr_identity_method" in columns:
                return (
                    " IMG/VR coverage for thresholding was the merged HSP span on each sequence. "
                    "The annotation table states the separate identity rule."
                )
            return " The recorded annotation table does not identify the IMG/VR coverage rule."
    return (
        " With btop, query and subject coverage were the query and subject bases of the same counted "
        "columns; without btop, coverage was the merged span of the HSPs (the merged span is "
        "reported in both cases, outside the thresholds)."
    )


def result_summary(p, n, run, source_run=None):
    extensions = p["extensions"]
    text = (
        "A per-vOTU table joined the outputs of the annotation, host-prediction, quality, contamination-flag, "
        "clustering and abundance sources of the run without voting; a source that did not run was recorded as "
        "not run. One taxonomy per vOTU was chosen in a fixed order: the best IMG/VR BLASTn target (the subject "
        "of the highest-scoring HSP among HSPs of at least 70% identity) when, over all its HSPs with the vOTU, "
        f"it had at least {extensions['imgvr_identity_percent']:g}% identity over at least "
        f"{extensions['imgvr_query_coverage_percent']:g}% of the vOTU length and a lineage in the IMG/VR "
        "metadata, otherwise geNomad when it assigned a class, otherwise PhaBOX2 when it assigned a family, "
        "otherwise unclassified. When geNomad was chosen without a family and PhaBOX2 assigned one, PhaBOX2's "
        "family was taken if PhaBOX2's lineage named the same class as geNomad (and, where both named an "
        "order, the same order); the other ranks stayed geNomad's and the source of the family was reported. "
        "Identity over several HSPs was computed from their alignment columns (BLAST btop): HSPs were taken "
        "by bitscore, then length, query start and subject start, and a column counted only when neither its "
        "query nor its subject base had been counted, gap columns included as non-identical; for a stored "
        "IMG/VR search without btop, each HSP was weighted by the query bases it added instead, and the "
        "annotation table names the rule used."
    )
    text += imgvr_coverage_description(source_run)
    text += " Whether any other IMG/VR target met both thresholds was reported separately."
    if extensions["taxonomy_composition"]:
        text += " TPM was summed per sample for each taxon of this taxonomy at every rank."
    if extensions["imgvr_comparison"]:
        text += (
            " Each vOTU was labelled by its best IMG/VR hit as matching at "
            f"{extensions['imgvr_identity_percent']:g}% identity and {extensions['imgvr_query_coverage_percent']:g}% "
            "query coverage, related below these thresholds, or without a hit; a missing hit was not taken as "
            "evidence of novelty."
        )
    if extensions["lifestyle_evidence"]:
        text += (
            " Lifestyle was taken from PhaBOX2 as a single source (temperate or lysogenic as temperate, virulent "
            "or lytic as lytic, otherwise insufficient evidence)."
        )
    if extensions["host_evidence"]:
        text += (
            " Host candidates of iPHoP, PhaBOX2 and IMG/VR were listed per source; a consensus host was reported "
            "only when all sources that named a host genus gave the same genus, compared after GTDB subdivision "
            "suffixes and the Candidatus prefix were dropped, otherwise the vOTU was conflicting. The number of "
            "tools, the number of candidate records and the genus names as each tool wrote them were reported "
            "with each consensus. CrisprOpenDB predictions were listed alongside and not counted."
        )
    if extensions["amg_context"]:
        text += (
            f" AMG genes were listed with the DRAM-v genes within {extensions['amg_neighbor_window']} positions "
            "and with the abundance of their carrier vOTUs."
        )
    if extensions["amg_summary"]:
        text += (
            " Carrier-vOTU abundance was summarised per AMG evidence tier and KEGG ortholog, each ortholog of "
            "a gene with several counted on its own and the carriers, positive samples and highest TPM of an "
            "ortholog taken from the genes of one tier; AMG genes were counted only with the metabolic flag M "
            "and none of A, V, P or T, and only these genes gave an ortholog its carriers, positive samples "
            "and highest TPM in either tier, while every candidate gene with the ortholog was counted beside "
            "them."
        )
    if extensions["amg_host"]:
        text += (
            " The consensus host candidate of each vOTU carrying at least one AMG gene was listed with the "
            "vOTU's best evidence tier."
        )
    if any(extensions[key] for key in ("amg_context", "amg_summary", "amg_host")):
        text += (
            " The AMG tables took detection, positive samples and highest TPM from the TPM matrix the AMG "
            "evidence read."
        )
    return text


def mag_binning(p, n, run):
    if p["method"] == "samplewise":
        reference = (
            f"Contigs of at least {p['min_contig_bp']} bp from the assembly of sample {p['focus_sample']} formed "
            f"the binning reference, with coverage from samples {listing(p['coverage_samples'])}"
        )
    else:
        reference = (
            f"Contigs of at least {p['min_contig_bp']} bp from all assemblies were pooled into one binning "
            "reference, keeping one copy of identical sequences (an exact-sequence union, not a co-assembly)"
        )
    # Unset CONCOCT values keep CONCOCT's own defaults.
    concoct = [f"{value} {name}" for name, value in p["concoct"].items() if value is not None]
    text = (
        f"{reference}. {run.reads().capitalize()} were mapped to it with {n('bwa')} and sorted with "
        f"{n('samtools')}; contig depths from jgi_summarize_bam_contig_depths were used for binning with "
        f"{n('metabat2')} (minimum contig {p['min_contig_bp']} bp), {n('concoct')} (contigs cut into 10 kb "
        "pieces" + (f"; {', '.join(concoct)}" if concoct else "") + f") and {n('maxbin2')} (minimum contig "
        f"{p['min_contig_bp']} bp). The three bin sets were combined with {n('dastool')} (DIAMOND search "
        "engine)."
    )
    if p["refinem_audit"]:
        text += f" {n('refinem')} scaffold statistics and outliers were recorded for audit; no contig was removed."
    return text


def mag_quality(p, n, run):
    return (
        f"Candidate genomes were assessed with {n('checkm2')} (predict) and {n('gunc')} (maxCSS level). "
        f"Genomes with completeness at least {p['completeness']}% and contamination below {p['contamination']}% "
        "that passed GUNC were selected; those with completeness at least "
        f"{p['hq_completeness']}% and contamination below {p['hq_contamination']}% that passed GUNC were labelled "
        "high quality by marker genes (rRNA and tRNA genes were not assessed, so this is not MIMAG high quality)."
    )


def mag_catalog(p, n, run):
    # dRep's -comp/-con: mag_catalog.dereplication when set, otherwise mag_quality's thresholds.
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


# What CoverM genome reports per MAG and sample, with its unit (audit V12).
COVERM_GENOME_UNITS = {
    "relative_abundance": "relative abundance in percent (defined below)",
    "mean": "mean coverage as the average number of aligned reads over each position of the genome",
    "covered_fraction": "covered fraction as the fraction of the genome covered by at least one read (0 to 1)",
}


def mag_abundance(p, n, run):
    # CoverM genome runs on CTX.mags(): mag_catalog's representatives, or inputs.mags without it. No
    # CoverM threshold is set, so the locked version's defaults apply (operations.py `abundance`).
    reference = (
        "the representative MAGs of mag_catalog (one genome per dRep secondary cluster)"
        if run.enabled("mag_catalog")
        else "the MAGs supplied as inputs.mags"
    )
    text = (
        f"Per sample, {run.reads()} were mapped as pairs to a reference set of {reference} with {n('coverm')} "
        f"genome, reporting {listing([method.replace('_', ' ') for method in p['methods']])}. CoverM's default "
        "thresholds were kept: no minimum read identity or aligned fraction, and a MAG with less than 10% of its "
        "length covered by reads was given zero coverage. Units: "
        + "; ".join(COVERM_GENOME_UNITS[method] for method in p["methods"])
        + "."
    )
    if "relative_abundance" in p["methods"]:
        text += (
            " CoverM's relative abundance of a MAG is its mean coverage divided by the sum of the mean coverages "
            "of all MAGs in the reference set, multiplied by the percentage of the sample's reads that CoverM "
            "counted as mapped to that set (Aroney et al. 2025, CoverM; citation key coverm). CoverM's own "
            "`unmapped` row is the remaining percentage of reads, so the MAG values and `unmapped` sum to 100% "
            "per sample. The value is a coverage share scaled by the fraction of reads the reference set "
            "recruited, not a read proportion; it assumes that genomes outside the set are of similar size and "
            "that the MAGs are complete and uncontaminated."
        )
    return text + " MAG abundance is not a cell count."


def mag_annotation(p, n, run):
    tools = []
    if p["tools"]["eggnog"]:
        tools.append(n("eggnog"))
    if p["tools"]["kofam"]:
        tools.append(f"{n('kofamscan')} (exec_annotation with KOfam profiles, {n('hmmer')})")
    if p["databases"]:
        tools.append(
            f"{n('diamond')} blastp against {listing(list(p['databases']))} (best hit, identity at least 60%, query "
            "and subject coverage at least 70%, E-value at most 1e-5)"
        )
    if p.get("annotated_set") == "all_representatives":
        genomes, others = "every representative genome", ""
    else:
        genomes = "the representative genomes labelled high quality by marker genes"
        others = " Other representatives were not annotated."
    return (
        f"Genes of {genomes} were predicted with "
        f"{n('prodigal')} (single-genome mode)"
        + (f" and annotated with {listing(tools)}" if tools else "")
        + f".{others} Annotations describe genes carried, not their expression."
    )


def microbial_profiles(p, n, run):
    tools = [name for name, on in p["tools"].items() if on]
    parts = []
    if "kraken2" in tools:
        parts.append(
            f"{n('kraken2')} (paired reads, confidence {p['kraken_confidence']}), with clade counts of read pairs at "
            f"rank {p['kraken_taxonomy_rank']} combined across samples and each sample's total of read pairs as "
            "the denominator"
        )
    if "metaphlan" in tools:
        # The rules refuse MetaPhlAn or HUMAnN without metaphlan_index, so a finished run names one.
        index = f", database index {p['metaphlan_index']}" if p["metaphlan_index"] else ""
        parts.append(f"{n('metaphlan')} (both mates as input{index})")
    if "humann" in tools:
        parts.append(
            f"{n('humann')} (mates concatenated into one input, with MetaPhlAn on the same index), giving gene "
            "families (RPK), pathway abundance and pathway coverage with their per-taxon strata"
        )
    return f"Microbial community profiles were computed from {run.reads()} with " + "; ".join(parts) + "."


def functional_annotation(p, n, run):
    parts = []
    if p["diamond_databases"]:
        parts.append(
            f"{n('diamond')} blastp (--sensitive, best hit per protein, E-value at most {p['evalue']:g}, identity "
            f"at least {p['min_identity']:g}%, query coverage at least {p['query_coverage']:g}% and subject "
            f"coverage at least {p['subject_coverage']:g}%) against {listing(list(p['diamond_databases']))}; "
            "hits with at least 60% identity and 70% query and subject coverage were also counted as strict"
        )
    if p["hmm_profiles"] and p["hmm_gathering_cutoff"]:
        parts.append(
            f"{n('hmmer')} hmmsearch with each profile's own gathering cutoff (--cut_ga) against "
            f"{listing(list(p['hmm_profiles']))}; a reported hit is a similarity hit that meets the profile "
            "database's family threshold"
        )
    elif p["hmm_profiles"]:
        parts.append(
            f"{n('hmmer')} hmmsearch with its default reporting thresholds (E-value at most 10 per sequence "
            f"and domain) against {listing(list(p['hmm_profiles']))}; no gathering or trusted cut-off was applied, "
            "so a reported hit is a similarity hit, not a family assignment"
        )
    if p["amrfinder"]:
        parts.append(f"{n('amrfinderplus')} (--plus)")
    texts = []
    if parts:
        texts.append(f"The {proteins_of_catalog(n, run)} were searched with " + "; ".join(parts) + ".")
    if p["resfinder"]:
        texts.append(
            f"The vOTU representative sequences were searched against ResFinder with {n('blast')} blastn "
            "(E-value at most 1e-5); every hit was kept, without ResFinder's own identity and coverage "
            "thresholds, so these are similarity hits, not ResFinder gene calls."
        )
    if not texts:
        return NOTHING_SELECTED
    return " ".join(texts) + " Hits are sequence similarity to reference genes, not evidence of expression."


def functional_summary(p, n, run):
    texts = []
    if p["mge"]["enabled"]:
        texts.append(
            "Genes associated with mobile genetic elements were flagged in the flag-corrected DRAM-v annotations "
            "(DRAM-v transposon flag, KEGG orthologs K07483 to K07498 and K14059, or KEGG, Pfam or CAZy text "
            "containing 'transpos', 'integrase', 'recombinase' or 'insertion sequence') and summarised per vOTU with the "
            f"abundance of the carrying vOTUs ({tpm_source(p['mge']['abundance'], run)})."
        )
    if p["kegg"]["enabled"]:
        texts.append(
            "KEGG orthologs assigned to each vOTU by DRAM-v and eggNOG-mapper were mapped to KEGG pathways, "
            "modules and BRITE categories; per sample, each vOTU contributed its TPM and mapped reads once per "
            "category however many orthologs it carried. Categories overlap, so a vOTU in several categories "
            "was counted once in each; per-sample totals over all categories of a layer counted it once. "
            "Categories do not measure module completeness or activity."
            + (
                " vOTUs flagged as likely bacterial contributed no orthologs."
                if p["kegg"]["likely_bacterial_carriers"] == "exclude"
                else ""
            )
            + (
                f" TPM and mapped reads came from {tpm_source(p['kegg']['tpm'], run)} and its read-count matrix."
                if p["kegg"].get("tpm")
                else ""
            )
        )
    return " ".join(texts) or NOTHING_SELECTED


def crispr_host_prediction(p, n, run):
    return (
        f"Hosts of the vOTU representatives were also predicted with {n('crispropendb')} from matches to its "
        f"public CRISPR spacer database ({n('blast')} alignment mode, at most {p['mismatches']} spacer "
        "mismatches); native levels 1 to 3 assign a genus, level 4 a family or order. These are computational "
        "host associations from public spacers, not evidence of infection, and are not linked to this study's "
        "MAGs."
    )


def mag_collection(p, n, run):
    if p["mode"] == "selected":
        return (
            "Selected MAGs and their quality tables from earlier focus-sample runs, listed in a manifest, were "
            "pooled unchanged; each genome's SHA-256 checksum was compared with the one its quality table recorded."
        )
    return (
        "Candidate bins and their contig maps from earlier focus-sample runs, listed in a manifest, were pooled "
        "unchanged for quality assessment; where an assembly was supplied, bin contigs were checked to occur in "
        "it."
    )


def mag_virus_integration(p, n, run):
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


def crispr(p, n, run):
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


def defense(p, n, run):
    target = (
        f"the {proteins_of_catalog(n, run)}"
        if p["target"] == "viruses"
        else "the MAG protein files listed in the manifest"
    )
    anti = " and anti-defense" if p["antidefense"] else ""
    return (
        f"Defense{anti} systems were predicted with {n('defensefinder')} in {target}. These are predicted "
        "systems, not measured activity."
    )


def microdiversity(p, n, run):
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


def reference_annotation(p, n, run):
    texts = []
    if p["phrog_metadata"]["enabled"]:
        texts.append("A supplied PHROG annotation table was normalised; no similarity search was run.")
    if p["envhogdb_mmseqs"]["enabled"]:
        texts.append(
            f"The {proteins_of_catalog(n, run)} were searched against EnVhogDB with {n('mmseqs2')} easy-search, "
            "keeping the highest-scoring hit per protein."
        )
    if p["refseq_viral"]["enabled"]:
        refseq = p["refseq_viral"]
        proteins = "same proteins" if p["envhogdb_mmseqs"]["enabled"] else proteins_of_catalog(n, run)
        texts.append(
            f"The {proteins} were searched against RefSeq viral proteins with {n('diamond')} blastp (--sensitive, "
            f"best hit, E-value at most {refseq['evalue']:g}, identity at least {refseq['min_identity']}%, query "
            f"coverage at least {refseq['query_coverage']}% and subject coverage at least "
            f"{refseq['subject_coverage']}%)."
        )
    if p["ictv_join"]["enabled"]:
        texts.append(
            "A supplied ICTV taxonomy table was joined by an explicit key: rows with the identical key, else, "
            "for an accession, rows of the same accession without a version on one side or with another "
            "version; an ICTV cell listing several accessions (segments, separated by semicolons or commas, "
            "each with an optional segment label) was matched by each of them; every matching row was listed "
            "with the kind of match and the accession that matched."
        )
    if p["faprotax"]["enabled"]:
        source = (
            "the Kraken 2 taxonomy table"
            if p["faprotax"]["taxonomy_source"] == "kraken2"
            else "a supplied taxonomy table"
        )
        texts.append(
            f"Taxa of {source} were mapped to FAPROTAX functional groups with its collapse_table script."
        )
    return " ".join(texts) or NOTHING_SELECTED


def reference_comparison(p, n, run):
    catalogs = [f"{entry['id']} ({entry['version']})" for entry in p["catalogs"]]
    against = listing(catalogs) if catalogs else "the configured reference catalogs"
    return (
        f"The vOTU representatives were compared with {against} by {n('blast')} blastn using all HSPs "
        f"(E-value at most {p['evalue']:g}): pair identity was weighted by alignment length and coverage was the "
        "union of aligned coordinates. A pair without overlapping HSPs, with at least "
        f"{p['identity_percent']:g}% identity over at least {p['shorter_coverage_percent']:g}% of the shorter "
        "sequence, marked the vOTU as matching a known species-like sequence; a vOTU without such a pair was not "
        "called new."
    )


def marker_tree(p, n, run):
    families = (
        listing([entry["family"] for entry in p["families"]]) if p["families"] else "each configured family"
    )
    proteins = "the supplied proteins" if p["proteins"] else proteins_of_catalog(n, run)
    return (
        f"For {families}, curated homologs among {proteins} from CheckV Complete or High-quality vOTUs, of at "
        f"least 30 amino acids, were aligned with their references with {n('mafft')} (--auto); columns with more "
        f"than 50% gaps were removed and, with at least 30 sites left, a tree was inferred with {n('iqtree')} "
        "(model selected by ModelFinder, 1000 ultrafast bootstrap replicates, seed 20260909)."
    )


def euk_rrna(p, n, run):
    text = (
        f"Eukaryotic rRNA genes were predicted in each sample's contigs with {n('barrnap')} (--kingdom fun)."
    )
    if p["classify"]:
        text += (
            f" The 18S rRNA sequences were extracted with {n('seqkit')} and searched against SILVA SSU with "
            f"{n('blast')} megablast (E-value at most 1e-20, at most 10 targets). Per sequence, hits whose query "
            f"coordinates covered at least {percent(p['lca_min_query_coverage'])} of the query and with a bit score "
            f"of at least {percent(p['lca_bitscore_fraction'])} of the best such hit were kept, and their lowest "
            "common SILVA lineage was reported; a sequence with 10 targets whose weakest target still reached "
            "the bit-score cut-off was flagged, because targets beyond the cap could have changed its lineage."
        )
    return text


WRITERS = {
    "viral_annotation": viral_annotation,
    "host_prediction": host_prediction,
    "gene_sharing": gene_sharing,
    "amg_evidence": amg_evidence,
    "contamination_flags": contamination_flags,
    "catalog_quality": catalog_quality,
    "viral_diversity": viral_diversity,
    "sample_summary": sample_summary,
    "result_summary": result_summary,
    "mag_binning": mag_binning,
    "mag_quality": mag_quality,
    "mag_catalog": mag_catalog,
    "mag_abundance": mag_abundance,
    "mag_annotation": mag_annotation,
    "microbial_profiles": microbial_profiles,
    "functional_annotation": functional_annotation,
    "functional_summary": functional_summary,
    "crispr_host_prediction": crispr_host_prediction,
    "mag_collection": mag_collection,
    "mag_virus_integration": mag_virus_integration,
    "crispr": crispr,
    "defense": defense,
    "microdiversity": microdiversity,
    "reference_annotation": reference_annotation,
    "reference_comparison": reference_comparison,
    "marker_tree": marker_tree,
    "euk_rrna": euk_rrna,
}
# The offline HTML preview renders products that exist; it computes nothing, so it has no methods paragraph.
NO_PARAGRAPH = {"report"}


def region_rerun_recorded(run: Path | None) -> bool | None:
    """Whether the run's viral_quality decisions come from the second CheckV pass for every region.

    Releases with decision B4-D2 write the column ``proviral_in_rerun`` into every
    ``results/viral_quality/SAMPLE/decisions.tsv``; earlier releases did not. None when the run has no
    such table yet (the draft then describes the configured method)."""
    if run is None:
        return None
    tables = sorted((run / "results/viral_quality").glob("*/decisions.tsv"))
    if not tables:
        return None
    for table in tables:
        with table.open() as handle:
            if "proviral_in_rerun" not in handle.readline().rstrip("\n").split("\t"):
                return False
    return True


def paragraph(
    module: str, p: dict, v: dict[str, set[str]], config: dict | None = None, run: Path | None = None
) -> str | None:
    """One methods paragraph stating behaviour and settings; None for a module with no scientific step.

    ``config`` is the attempt's effective configuration, for what other modules supplied (read source,
    gene prediction, thresholds a module takes from another one). ``run`` is the run directory, for
    what the run's own records say it did (the abundance record set); without it a paragraph describes
    this release.
    """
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
        detection = "Viral contigs were predicted with " + "; ".join(parts) + ". " if parts else ""
        if p.get("genomad_candidate_import"):
            detection += "Previously selected geNomad calls were imported and verified against the same sample assemblies. "
        return (
            detection
            + "Candidates of all selected tools were combined (union by sequence) and tool support was "
            "counted per identical sequence; tools whose calls overlapped on the same contig were recorded "
            "separately."
        )
    if module == "viral_quality":
        imported_support = p.get("use_imported_candidate_support", False)
        native_support = config is None or config.get("modules", {}).get("viral_detection", {}).get("enabled")
        caller_minimum = p.get("community_min_exact_callers", 2)
        caller_text = ""
        if (native_support or imported_support) and caller_minimum:
            caller_text = (
                ", distinct support from more than one caller"
                if caller_minimum == 2
                else f", identical-sequence evidence from at least {caller_minimum} distinct callers"
            )
        evidence = (
            f", supported by at least {p['min_viral_genes']} viral genes{caller_text}, "
            "or CheckV medium quality or better"
            if p["min_viral_genes"]
            else ""
        )
        return (
            f"Candidates were assessed with {n('checkv')}. Community candidates were at least "
            f"{p['community_min_length']} bp long with contamination at most {p['community_max_contamination']}%{evidence}; "
            f"genome-quality candidates were at least {p['genome_min_length']} bp"
            + (" (or complete)" if p["allow_complete_below_length"] else "")
            + f", with contamination at most {p['genome_max_contamination']}% and CheckV quality {p['genome_min_quality']} or better. "
            + (
                "Proviruses were represented by their CheckV viral regions, and every region, also the only one "
                "of its sequence, was assessed again with CheckV and selected on its own estimates; a region that "
                "this second assessment still called a provirus was kept as first cut and flagged, not cut again. "
                if region_rerun_recorded(run) is not False
                else "Proviruses were represented by their CheckV viral regions. This run was made by a release "
                "before every region got its own second CheckV assessment (decision B4-D2): a sequence with a "
                "single viral region kept the CheckV estimates of the whole sequence; check that release's "
                "documentation for sequences with several regions. "
            )
            + (
                "Imported caller support was matched per sample and candidate and checked against sequence SHA-256. "
                if imported_support
                else ""
            )
            + "A candidate for which CheckV gave no contamination estimate was treated as having none."
        )
    if module == "viral_catalog":
        clustered = (
            f"Sequences were clustered into vOTUs at {p['ani_percent']}% average nucleotide identity over at least "
            f"{p['shorter_sequence_coverage_percent']}% of the shorter sequence"
        )
        if p["ani_method"] == "checkv_anicalc":
            return (
                f"{clustered}, from an all-versus-all {n('blast')} megablast search and the anicalc and aniclust "
                "scripts of CheckV: per sequence pair, identity was the mean percent identity of the HSPs with an "
                "E-value of at most 1e-3, weighted by HSP length, and coverage the union of their intervals; the "
                "aniclust centroid represents each vOTU."
            )
        return (
            f"{clustered}. Identity and coverage came from an all-versus-all {n('blast')} megablast search: per "
            "sequence pair, the HSPs with an E-value of at most 1e-3 were taken by bitscore (then alignment length "
            "and start coordinates) and expanded into alignment columns from their BLAST btop strings, and a column "
            "was counted only if neither its query nor its target base had been counted before, so every base "
            "counted at most once. A gap column, which holds a base of one sequence only, was judged by that "
            "base alone, also inside an HSP whose other columns had been counted before. Identity was the share "
            "of identical columns among the counted columns, gap columns included (BLAST's percent identity "
            "convention), and coverage the share of each sequence's bases in them (ViroStack pair_ani). Sequences "
            "were then clustered from the longest with the aniclust script of CheckV; the cluster centroid "
            "represents each vOTU. As in aniclust, a sequence joined a centroid only through the search with the "
            "centroid as query; pairs that met the thresholds only with the shorter sequence as query are flagged "
            "in pair_ani_audit.tsv (passes_only_in_reverse) and were not used for clustering. A pair was order-sensitive when another valid order of its HSPs (every order "
            "of up to five overlapping HSPs, three fixed orders beyond that) would move it across a clustering "
            "threshold; such pairs are listed in pair_ani_audit.tsv, and aniclust was run a second time with the "
            "outcome of every order-sensitive pair reversed to test whether they change the vOTUs."
        )
    if module == "viral_abundance":
        return abundance_paragraph(p, n, breadth_record_set(run))
    if module == "result_summary":
        return result_summary(p, n, RunContext(config), run)
    if module in NO_PARAGRAPH:
        return None
    if module in WRITERS:
        return WRITERS[module](p, n, RunContext(config))
    from control.config import DISCOVERED

    for discovered in DISCOVERED:
        if discovered["name"] == module:
            return str(discovered["methods"]).strip()
    tools = module_tools(module, p)
    if not tools:
        return f"The {module} module summarised results of other modules (ViroStack scripts)."
    return f"The {module} module used " + ", ".join(n(tool) for tool in tools) + "."


def catalog_order_sensitivity(run: Path) -> str:
    """This run's order-sensitive pairs and whether they change the vOTUs, from the catalog's status.json
    (decision B4-D3); empty when the catalog has not been built or used checkv_anicalc."""
    path = run / "results/viral_catalog/status.json"
    pair = json.loads(path.read_text()).get("pair_ani") if path.is_file() else None
    if not pair:
        return ""

    def counted(number, noun):
        return f"{number} {noun}" + ("" if number == 1 else "s")

    count, partial = pair["order_sensitive_pairs"], pair["order_search"].get("fixed_alternatives", 0)
    limited = (
        f" ({counted(partial, 'pair')} with more than five overlapping HSPs checked with three orders only)"
        if partial
        else ""
    )
    return order_sentence(pair, count, limited, counted) + reverse_only_sentence(pair, counted)


def order_sentence(pair: dict, count: int, limited: str, counted) -> str:
    if not count:
        return f" In this run, no order-sensitive pair was found among {counted(pair['pairs'], 'sequence pair')}{limited}."
    text = (
        f" In this run, {count} of {counted(pair['pairs'], 'sequence pair')} "
        f"{'was' if count == 1 else 'were'} order-sensitive{limited}"
    )
    check = pair.get("order_sensitive_clustering")
    if check is None:
        return text + "; whether they change the vOTUs was not tested for this catalog."
    if not check["changes_clustering"]:
        return text + "; reversing their outcomes left every vOTU unchanged."
    return text + (
        f"; reversing their outcomes changed {check['clusters_differing']} of {counted(check['votus'], 'vOTU')} "
        f"({counted(check['sequences_moved'], 'sequence')} assigned to another representative)."
    )


def reverse_only_sentence(pair: dict, counted) -> str:
    """Pairs that met the thresholds only with the shorter sequence as query (audit V33, decision B5-D3:
    not used for clustering); empty for a catalog built before the audit column existed."""
    reverse = pair.get("pairs_passing_only_in_reverse")
    if reverse is None:
        return ""
    if not reverse:
        return " No sequence pair met the thresholds only with the shorter sequence as query."
    return (
        f" {counted(reverse, 'sequence pair')} met the thresholds only with the shorter sequence as query "
        "and did not join a vOTU through that search."
    )


# Sentences a paragraph takes from the run's own results, appended by write_methods.
RESULT_SENTENCES = {"viral_catalog": catalog_order_sensitivity}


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


def abundance_reuse(effective: dict, run: Path) -> dict | None:
    """What a run made by ``extend --from-run`` records of the viral_abundance it reused; None otherwise.

    ``name``, ``identity`` and ``attempt`` of the source run come from the reuse record (the directory
    name, not the path: the draft goes into submission packages). ``parameters``, ``effective``,
    ``versions`` and ``run`` come from the source run's own records; ``error`` says why they could not be
    read (the paragraph then says so instead of describing a method)."""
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


def reused_abundance_paragraph(reuse: dict) -> str:
    """The viral_abundance paragraph of a run that reused the module's matrices from another run."""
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


def flatten(value, prefix=""):
    if isinstance(value, dict):
        for key, inner in value.items():
            yield from flatten(inner, f"{prefix}{key}.")
    else:
        yield prefix.rstrip("."), value


def bibliography(bib: Path) -> dict[str, str]:
    text = bib.read_text()
    entries = re.split(r"\n(?=@)", text)
    return {
        match.group(1): entry.strip()
        for entry in entries
        if (match := re.match(r"@\w+\{([^,]+),", entry.strip()))
    }


def bib_entries(keys: set[str], bib: Path) -> str:
    return "\n\n".join(entry for key, entry in bibliography(bib).items() if key in keys) + "\n"


def contributed_methods(data, enabled):
    if not enabled:
        return {}, {}
    from control.modules import discover
    from control.release import verify_release
    from control.status import code_digest

    recorded = data["attempt_record"].get("release")
    if not recorded or not Path(recorded).is_absolute():
        raise ConfigError(
            "Contributed module methods require the run's recorded frozen release", code="RUN003"
        )
    release = Path(recorded)
    manifest = verify_release(release)
    code = (data["record"].get("scientific_identity") or {}).get("code")
    if code and code_digest(manifest["files"]) != code:
        raise ConfigError(
            "Contributed module methods source differs from the run's recorded code", code="RUN003"
        )
    declarations = {item["name"]: item for item in discover(release, BUILTIN_MODULES)}
    statements, references = {}, {}
    shared = bibliography(release / "docs/references/references.bib")
    for name in enabled:
        declaration = declarations.get(name, {})
        method = declaration.get("methods")
        if not isinstance(method, str) or not method.strip():
            raise ConfigError(f"{name} has no methods in the recorded frozen release", code="RUN003")
        statements[name] = method.strip()
        keys = declaration.get("citations", [])
        if not isinstance(keys, list) or any(not isinstance(key, str) or not key.strip() for key in keys):
            raise ConfigError(f"{name} module.yaml citations must list bibliography keys", code="RUN003")
        own_file = declaration["dir"] / "references.bib"
        own = bibliography(own_file) if own_file.is_file() else {}
        for key in keys:
            entry = own.get(key) or shared.get(key)
            if entry is None or any(
                key in source and source[key] != entry for source in (references, shared)
            ):
                raise ConfigError(f"{name} cites missing or conflicting reference {key!r}", code="RUN003")
            references[key] = entry
    return statements, references


def write_methods(run: Path, out: Path, repo: Path) -> list[Path]:
    data = load_run(run)
    identity = data["record"].get("scientific_identity", {})
    environments = identity.get("environments", {})
    versions = installed_versions(environments)
    if data["snakemake"]:
        versions["snakemake"] = {data["snakemake"]}
    modules = data["effective"]["modules"]
    contributed = sorted(
        name for name, entry in modules.items() if name not in BUILTIN_MODULES and entry.get("enabled")
    )
    statements, references = contributed_methods(data, contributed)
    reuse = abundance_reuse(data["effective"], run)
    enabled = [
        name
        for name in BUILTIN_MODULES
        if modules.get(name, {}).get("enabled") or (name == "viral_abundance" and reuse)
    ] + contributed
    used = ["snakemake"] + [
        tool
        for name in enabled
        if not (name == "viral_abundance" and reuse)
        for tool in module_tools(name, modules[name]["parameters"], data["effective"])
    ]
    if reuse and reuse["error"] is None:
        # The source run's tools, with the versions it recorded (also when this run used another one).
        reused_tools = module_tools("viral_abundance", reuse["parameters"], reuse["effective"])
        used += reused_tools
        for tool in reused_tools:
            for package in TOOLS[tool][1]:
                found = reuse["versions"].get(package.lower())
                if found:
                    versions.setdefault(package.lower(), set()).update(found)
    used = list(dict.fromkeys(used))
    resources = identity.get("databases", {})
    lines = [
        "# Methods draft",
        "",
        # The run's directory name, not its absolute path: the draft goes into submission packages.
        f"Generated by `pipeline.py methods` from run `{Path(run).resolve().name}` (run identity `{data['record'].get('identity', '?')[:12]}`, "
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
        if name == "viral_abundance" and reuse:
            text = reused_abundance_paragraph(reuse)
        else:
            text = (
                statements.get(name)
                if name in statements
                else paragraph(
                    name,
                    modules[name]["parameters"],
                    module_versions(name, environments, versions, repo),
                    data["effective"],
                    run,
                )
            )
        if text is not None:
            if name in RESULT_SENTENCES:
                text += RESULT_SENTENCES[name](run)
            lines += [f"**{name}.** " + text, ""]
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
        settings = modules[name]["parameters"]
        heading = f"### {name}"
        if name == "viral_abundance" and reuse:
            if reuse["error"] is not None:
                continue
            settings = reuse["parameters"]
            heading += f" (recorded by run `{reuse['name']}`, reused)"
        lines += [heading, "", "| Setting | Value |", "|---|---|"]
        lines += [f"| `{key}` | `{json.dumps(value)}` |" for key, value in flatten(settings) if key]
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
    if modules.get("viral_detection", {}).get("enabled") and modules["viral_detection"]["parameters"].get(
        "genomad_candidate_import"
    ):
        keys.add("genomad")
    shared = bibliography(repo / "docs/references/references.bib")
    selected = {key: entry for key, entry in shared.items() if key in keys}
    selected.update(references)
    bib.write_text("\n\n".join(selected.values()) + "\n")
    return [methods, software, bib]
