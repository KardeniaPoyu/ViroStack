"""Helpers shared by the rule files; rules stay in their own files.

Snakemake includes every rule file into one namespace, so a helper defined here can be
called from any rule file. Helpers read settings and resolve paths only; they never run tools.
"""

# shared


def selected_outputs(selection):
    """Outputs of the rules whose condition is true, to append to CTX.targets after the blocks.

    A selected rule that is not defined is an error, so a misspelt name cannot drop a target.
    Registering targets after an `if` block (not inside it, below the rule) also keeps the
    files formattable: snakefmt 2.1 cannot parse a rule followed by a statement inside a
    nested block when a sibling block also holds a rule.
    """
    return [path for name, selected in selection.items() if selected for path in getattr(rules, name).output]


# viral_detection


def caller_merge_args(sample, tools, receipt=None, imports=None):
    """Named caller inputs and any declared whole-contig import receipt."""
    args = []
    for tool in tools:
        path = CTX.work("viral_detection", sample, tool, "candidates.tsv")
        args.extend(("--caller", f"{tool}={path}"))
    if receipt:
        args.extend(
            ("--caller", f"genomad={imports[sample]}", "--genomad-receipt", receipt, "--sample", sample)
        )
    return shlex.join(args)


# mag_quality and mag_catalog


def mag_external_genomes(module):
    """Genome directory given to a MAG stage that has no enabled upstream module."""
    configured = CTX.module(module).get("genomes") or CTX.config.get("inputs", {}).get("mags")
    if not configured:
        raise ValueError(f"modules.{module}: provide genomes or enable the required upstream module")
    return CTX.data_path(configured)


# mag_virus_integration


def mvi_input(settings, key, fallback=None):
    """Explicit input first, then the enabled upstream product; otherwise a configuration error."""
    value = settings.get(key)
    if value:
        return CTX.data_path(value)
    if fallback:
        return fallback
    raise ValueError(f"mag_virus_integration requires {key}")


# euk_rrna


def euk_chunk_ids(count):
    """Fixed chunk identifiers of the SILVA search; the number comes from the module settings."""
    if type(count) is not int or count < 1:
        raise ValueError("euk_rrna.silva_chunks must be a positive integer")
    return [f"{index:04d}" for index in range(count)]


def euk_lca_settings(settings):
    """Validated LCA thresholds."""
    fraction = settings["lca_bitscore_fraction"]
    coverage = settings["lca_min_query_coverage"]
    if type(fraction) not in (int, float) or not 0 < fraction <= 1:
        raise ValueError("euk_rrna.lca_bitscore_fraction must be a number in (0, 1]")
    if type(coverage) not in (int, float) or not 0 <= coverage <= 1:
        raise ValueError("euk_rrna.lca_min_query_coverage must be a number in [0, 1]")
    return fraction, coverage


# contamination_flags


def contamination_genomad(settings):
    """Explicit classification first, else viral_annotation's geNomAD output, else None."""
    if settings["genomad_classification"]:
        return CTX.data_path(settings["genomad_classification"])
    if CTX.enabled("viral_annotation") and CTX.module("viral_annotation")["tools"]["genomad"]:
        return CTX.result("viral_annotation", "genomad", "classification.tsv")
    return None


def contamination_settings(settings):
    """Validated thresholds; explicit values only, no defaults here."""
    minimum = settings["min_ribosomal_protein_genes"]
    columns = settings["ribosomal_protein_columns"]
    pattern = settings["ribosomal_protein_pattern"]
    if type(minimum) is not int or minimum < 1:
        raise ValueError("contamination_flags.min_ribosomal_protein_genes must be a positive integer")
    if not isinstance(columns, list) or not columns or not all(isinstance(c, str) and c for c in columns):
        raise ValueError("contamination_flags.ribosomal_protein_columns must list DRAM-v column names")
    if not isinstance(pattern, str) or not pattern:
        raise ValueError("contamination_flags.ribosomal_protein_pattern must be a nonempty expression")
    return minimum, columns, pattern


# amg_evidence and functional_summary


def evidence_annotations(settings):
    """Flag-corrected DRAM-v annotations; explicit imports are corrected the same way."""
    return CTX.dramv_annotations()


def evidence_abundance(settings):
    if settings.get("abundance"):
        return CTX.data_path(settings["abundance"])
    if CTX.enabled("viral_abundance"):
        return CTX.viral_abundance("tpm")
    raise ValueError("Select viral abundance or provide abundance explicitly")


def kegg_abundance_matrices(settings):
    """(TPM, counts) matrices the KEGG abundance adapter converts: one abundance set, never a mix.

    ``kegg.tpm`` and ``kegg.counts`` together (extend binds the reused viral_abundance set there), else
    the enabled viral_abundance default policy. Named matrices must be of one policy, and when
    result_summary reads an abundance set they must be its TPM and counts (one abundance set per run)."""
    tpm, counts = settings["tpm"], settings["counts"]
    if bool(tpm) != bool(counts):
        raise ValueError(
            "functional_summary.kegg.tpm and kegg.counts must be supplied together (one abundance set)"
        )
    if not tpm:
        if CTX.enabled("viral_abundance"):
            return CTX.viral_abundance("tpm"), CTX.viral_abundance("counts")
        raise ValueError(
            "KEGG summary requires viral abundance, kegg.tpm and kegg.counts, or explicit abundance "
            "and metadata"
        )
    from lib.abundance_bundle import check_external_policies

    paths = {"tpm": CTX.data_path(tpm), "counts": CTX.data_path(counts)}
    check_external_policies(paths)
    if CTX.enabled("result_summary"):
        summary = CTX.summary_abundance(CTX.module("result_summary")["imports"])
        if summary and any(
            Path(summary[metric]).resolve() != Path(paths[metric]).resolve() for metric in paths
        ):
            raise ValueError(
                f"functional_summary.kegg.tpm and kegg.counts ({paths['tpm']}, {paths['counts']}) are "
                f"not the TPM and counts result_summary reads ({summary['tpm']}, {summary['counts']}): "
                "one run reads one abundance set"
            )
    return paths["tpm"], paths["counts"]


def amg_context_settings(settings):
    """Catalog for contig lengths (None when no catalog is configured), flags table, context windows
    and the two likely-bacterial choices (demote, keep or exclude carriers)."""
    try:
        catalog = CTX.catalog()
    except ConfigError:
        catalog = None
    if settings["contamination_flags"]:
        flags = CTX.data_path(settings["contamination_flags"])
    elif CTX.enabled("contamination_flags"):
        flags = CTX.result("contamination_flags", "votu_flags.tsv")
    else:
        flags = None
    end_window, mobile_window = settings["contig_end_window_bp"], settings["mobile_gene_window"]
    pattern, demote = settings["mobile_gene_pattern"], settings["demote_likely_bacterial"]
    carriers = settings["likely_bacterial_carriers"]
    if type(demote) is not bool:
        raise ValueError("amg_evidence.demote_likely_bacterial must be true or false")
    if carriers not in ("keep", "exclude"):
        raise ValueError("amg_evidence.likely_bacterial_carriers must be keep or exclude")
    if carriers == "exclude" and flags is None:
        raise ValueError(
            "amg_evidence.likely_bacterial_carriers: exclude needs contamination flags: enable "
            "contamination_flags or set amg_evidence.contamination_flags"
        )
    if demote and flags is None:
        raise ValueError(
            "amg_evidence.demote_likely_bacterial needs contamination flags: enable contamination_flags "
            "or set amg_evidence.contamination_flags"
        )
    if type(end_window) is not int or end_window < 0:
        raise ValueError("amg_evidence.contig_end_window_bp must be a non-negative integer")
    if type(mobile_window) is not int or mobile_window < 1:
        raise ValueError("amg_evidence.mobile_gene_window must be a positive integer")
    if not isinstance(pattern, str) or not pattern:
        raise ValueError("amg_evidence.mobile_gene_pattern must be a nonempty expression")
    return catalog, flags, (end_window, mobile_window, pattern, str(demote).lower(), carriers)


# viral_diversity


def diversity_settings(settings):
    """Validated copy of the module settings; explicit values only, no defaults here."""
    policy = settings["policy"]
    axes = settings["pcoa_axes"]
    permutations = settings["accumulation_permutations"]
    seed = settings["accumulation_seed"]
    thresholds = settings["core_prevalence_thresholds"]
    if policy not in ("default", "breadth_filtered", "primary", "strict"):
        raise ValueError("viral_diversity.policy must be default, breadth_filtered, primary or strict")
    if type(axes) is not int or axes < 1:
        raise ValueError("viral_diversity.pcoa_axes must be a positive integer")
    if type(permutations) is not int or permutations < 1:
        raise ValueError("viral_diversity.accumulation_permutations must be a positive integer")
    if type(seed) is not int or seed < 0:
        raise ValueError("viral_diversity.accumulation_seed must be a non-negative integer")
    valid = isinstance(thresholds, list) and thresholds and len(set(thresholds)) == len(thresholds)
    if not valid or any(type(t) not in (int, float) or not 0 < t <= 1 for t in thresholds):
        raise ValueError("viral_diversity.core_prevalence_thresholds must be distinct numbers in (0, 1]")
    return policy, axes, permutations, seed, ",".join(str(t) for t in thresholds)


def diversity_abundance(settings, policy):
    """(matrix, recorded policy): an explicit matrix first ("explicit"), otherwise the enabled
    viral_abundance TPM matrix of the chosen policy; "default" is viral_abundance.default_policy."""
    if settings["abundance"]:
        return CTX.data_path(settings["abundance"]), "explicit"
    if CTX.enabled("viral_abundance"):
        chosen = CTX.viral_abundance_default() if policy == "default" else policy
        return CTX.viral_abundance("tpm", chosen), chosen
    raise ValueError("viral_diversity requires viral_abundance or an explicit abundance matrix")
