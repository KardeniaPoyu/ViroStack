"""Methods text for the recorded summary configuration."""

from control.methods import imgvr_coverage_description


def paragraph(p, n, run, source_run=None):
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
