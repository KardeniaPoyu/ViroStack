"""Methods text for the recorded summary configuration."""

from pathlib import Path
import csv


def taxonomy_thresholds(run):
    """The IMG/VR thresholds of the run's taxonomy_consensus settings, else that module's template."""
    settings = run.parameters("taxonomy_consensus") if run is not None else None
    if not settings:
        import yaml

        settings = yaml.safe_load(
            (Path(__file__).resolve().parents[1] / "taxonomy_consensus/config.yaml").read_text()
        )
    return settings["imgvr_identity_percent"], settings["imgvr_query_coverage_percent"]


def paragraph(p, n, run, source_run=None):
    extensions = p["extensions"]
    identity, coverage = taxonomy_thresholds(run)
    text = (
        "A per-vOTU table joined the outputs of the annotation, host-prediction, quality, contamination-flag, "
        "clustering and abundance sources of the run without voting; a source that did not run was recorded as "
        "not run. One taxonomy per vOTU was chosen in a fixed order: the best IMG/VR BLASTn target (the subject "
        "of the highest-scoring HSP among HSPs of at least 70% identity) when, over all its HSPs with the vOTU, "
        f"it had at least {identity:g}% identity over at least "
        f"{coverage:g}% of the vOTU length and a lineage in the IMG/VR "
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
            f"{identity:g}% identity and {coverage:g}% "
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
