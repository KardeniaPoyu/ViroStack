"""Module detail figures for the README: viral discovery, annotation and host, MAG track.

Values shown here are the module defaults in config/modules/*.yaml; change both together.
"""

from __future__ import annotations

from pathlib import Path

from figlib import ACCENTS, HEADER, INK
from figlib import Box, Figure, Node, column_boxes, out, panel_height, rows_y, tool

WIDTH = 1640
LEFT = 20
GAP = 28
COL = (WIDTH - 2 * LEFT - 2 * GAP) / 3
LANE = 44


def param(key: str, label: str) -> Node:
    return Node(key, label, "param")


def seq(key: str, label: str, optional: bool = False) -> Node:
    return Node(key, label, "virus", optional)


def given(key: str, label: str, optional: bool = False) -> Node:
    return Node(key, label, "input", optional)


def header_arrow(fig: Figure, a: Box, b: Box) -> None:
    y = a.y + HEADER / 2 + 1
    fig.arrow([(a.right, y), (b.x, y)], colour=INK, width=3)


def under(fig: Figure, key: str, node: Node, y: float) -> Box:
    """Place a node centred under an already placed box."""
    above = fig.boxes[key]
    width = Figure.item_width(node)
    return fig.node(node, above.cx - width / 2, y)


def two_rows(top_rows: int, bottom_rows: int, top_caption: bool, bottom_caption: bool):
    top_h = panel_height(top_rows, top_caption)
    bottom_h = panel_height(bottom_rows, bottom_caption)
    bottom_y = 18 + top_h + LANE
    legend_y = bottom_y + bottom_h + 34
    return top_h, bottom_h, bottom_y, legend_y


# Viral discovery ---------------------------------------------------------------------------------


def viral_discovery() -> Path:
    top_h, bottom_h, bottom_y, legend_y = two_rows(5, 3, True, True)
    fig = Figure(WIDTH, round(legend_y + 34), "ViroStack viral discovery, quality, catalog and abundance")
    top = column_boxes(LEFT, 18, [COL] * 3, GAP, top_h)
    wide = Box(LEFT, bottom_y, 2 * COL + GAP, bottom_h)
    side = Box(LEFT + 2 * (COL + GAP), bottom_y, COL, bottom_h)
    detection(fig, fig.panel(top[0], "1", "Detection  ·  viral_detection", ACCENTS["discovery"]))
    quality(fig, fig.panel(top[1], "2", "Quality tiers  ·  viral_quality", ACCENTS["catalog"]))
    clustering(fig, fig.panel(top[2], "3", "vOTU catalog  ·  viral_catalog", ACCENTS["catalog"]))
    abundance(fig, fig.panel(wide, "4", "Abundance  ·  viral_abundance", ACCENTS["abundance"]))
    diversity(fig, fig.panel(side, "5", "Diversity  ·  viral_diversity", ACCENTS["abundance"]))
    header_arrow(fig, top[0], top[1])
    header_arrow(fig, top[1], top[2])
    header_arrow(fig, wide, side)
    lane = top[2].bottom + LANE / 2
    start = top[2].cx
    end = wide.right - 260
    fig.arrow([(start, top[2].bottom), (start, lane), (end, lane), (end, wide.y)], colour=INK, width=3)
    fig.label((start + end) / 2, lane, "mapping reference")
    fig.legend(LEFT, legend_y, WIDTH - 2 * LEFT)
    return fig.save("viral-discovery")


def detection(fig: Figure, area: Box) -> None:
    ys = rows_y(area, 5)
    fig.row(
        [given("contigs", "Contigs ≥ 1 kb"), "or", given("asm", "Assemblies", True)], area.x, ys[0], area.w
    )
    fig.row(
        [tool("vibrant", "VIBRANT"), tool("vs2", "VirSorter2"), tool("dvf", "DeepVirFinder")],
        area.x,
        ys[1],
        area.w,
    )
    under(fig, "vibrant", param("p_vibrant", "≥ 1 kb"), ys[2])
    under(fig, "vs2", param("p_vs2", "≥ 1.5 kb"), ys[2])
    under(fig, "dvf", param("p_dvf", "≥ 2 kb"), ys[2])
    fig.row([seq("candidates", "candidates.fna  (union)")], area.x, ys[3], area.w)
    fig.row([out("sources", "sources.tsv: tool per sequence")], area.x, ys[4], area.w)
    fig.split("contigs", ["vibrant", "vs2", "dvf"])
    for key in ("vibrant", "vs2", "dvf"):
        fig.down(key, f"p_{key}")
    fig.merge(["p_vibrant", "p_vs2", "p_dvf"], "candidates")
    fig.down("candidates", "sources")
    fig.caption(area, "DeepVirFinder: score ≥ 0.7, p ≤ 0.05")


def quality(fig: Figure, area: Box) -> None:
    ys = rows_y(area, 5)
    fig.row([seq("cand2", "candidates.fna"), "->", tool("checkv", "CheckV")], area.x, ys[0], area.w)
    fig.row([out("qsum", "quality_summary.tsv")], area.x, ys[1], area.w)
    fig.row(
        [seq("community", "Community"), seq("genome", "Genome"), seq("uncertain", "Uncertain")],
        area.x,
        ys[2],
        area.w,
    )
    under(fig, "community", param("p_comm", "≥ 1 kb"), ys[3])
    under(fig, "genome", param("p_genome", "≥ 5 kb"), ys[3])
    fig.row([out("decisions", "decisions.tsv: reason per sequence")], area.x, ys[4], area.w)
    fig.down("checkv", "qsum")
    fig.split("qsum", ["community", "genome", "uncertain"])
    fig.down("community", "p_comm")
    fig.down("genome", "p_genome")
    fig.caption(area, "genome tier: ≥ medium, contamination ≤ 10 %")


def clustering(fig: Figure, area: Box) -> None:
    ys = rows_y(area, 5)
    fig.row([seq("comm2", "Community tier"), given("vfasta", "Viral FASTA", True)], area.x, ys[0], area.w)
    fig.row([tool("blast", "BLAST all-vs-all")], area.x, ys[1], area.w)
    fig.row(
        [tool("pair_ani", "unique-column ANI"), "->", tool("aniclust", "aniclust")], area.x, ys[2], area.w
    )
    fig.row([param("p_ani", "ANI ≥ 95 %, AF ≥ 85 %")], area.x, ys[3], area.w)
    fig.row([seq("reps", "representatives.fna"), out("members", "membership.tsv")], area.x, ys[4], area.w)
    fig.merge(["comm2", "vfasta"], "blast")
    fig.down("blast", "pair_ani")
    fig.down("aniclust", "p_ani")
    fig.split("p_ani", ["reps", "members"])
    fig.caption(area, "optional: CheckV of representatives")


def abundance(fig: Figure, area: Box) -> None:
    ys = rows_y(area, 3)
    fig.row(
        [
            given("reads", "Clean paired reads"),
            "->",
            tool("bwa", "BWA-MEM"),
            "<-",
            seq("ref", "vOTU representatives"),
        ],
        area.x,
        ys[0],
        area.w,
    )
    # Default policy CoverM primary (viral_abundance.default_policy), copied to the unprefixed names;
    # breadth_filtered is always computed, strict only when listed in coverm_policies.
    fig.row(
        [
            tool("coverm", "CoverM primary"),
            "->",
            param("breadth", "identity ≥ 90 % · breadth ≥ 75 %"),
            "->",
            out("matrices", "Counts · TPM · RPKM · depth"),
        ],
        area.x,
        ys[1],
        area.w,
    )
    fig.row(
        [
            tool("samtools", "samtools idxstats · coverage"),
            "->",
            param("floor", "breadth ≥ 90 %"),
            "->",
            out("bf", "breadth_filtered"),
            tool("strict", "CoverM strict", True),
        ],
        area.x,
        ys[2],
        area.w,
    )
    fig.down("bwa", "coverm")
    fig.caption(area, "default: CoverM primary, also at the unprefixed names; each policy in its own folder")


def diversity(fig: Figure, area: Box) -> None:
    ys = rows_y(area, 3)
    fig.row([out("tpm", "TPM matrix"), "->", out("rel", "Relative abundance")], area.x, ys[0], area.w)
    fig.row([out("alpha", "Observed · Shannon · Gini-Simpson")], area.x, ys[1], area.w)
    fig.row([out("bray", "Bray-Curtis"), "->", out("pcoa", "PCoA")], area.x, ys[2], area.w)
    fig.down("rel", "alpha")
    fig.caption(area, "descriptive only: no grouping or tests")


# Annotation and host ---------------------------------------------------------------------------


def annotation_host() -> Path:
    top_h, bottom_h, bottom_y, legend_y = two_rows(5, 5, True, False)
    fig = Figure(
        WIDTH, round(legend_y + 34), "ViroStack viral annotation, AMG evidence, host and gene sharing"
    )
    top = column_boxes(LEFT, 18, [COL] * 3, GAP, top_h)
    host = Box(LEFT, bottom_y, WIDTH - 2 * LEFT, bottom_h)
    annotation(fig, fig.panel(top[0], "1", "Annotation  ·  viral_annotation", ACCENTS["annotation"]))
    amg(fig, fig.panel(top[1], "2", "AMG evidence  ·  amg_evidence", ACCENTS["annotation"]))
    sharing(fig, fig.panel(top[2], "3", "Gene sharing  ·  gene_sharing", ACCENTS["host"]))
    host_lanes(fig, fig.panel(host, "4", "Host prediction: every source kept side by side", ACCENTS["host"]))
    header_arrow(fig, top[0], top[1])
    fig.legend(LEFT, legend_y, WIDTH - 2 * LEFT)
    return fig.save("annotation-host")


def annotation(fig: Figure, area: Box) -> None:
    ys = rows_y(area, 5)
    pairs = [
        (tool("genomad", "geNomad"), out("o_genomad", "taxonomy")),
        (tool("phabox", "PhaBOX"), out("o_phabox", "lifestyle · taxonomy · host")),
        (tool("imgvr", "IMG/VR"), out("o_imgvr", "BLAST hits + host metadata")),
        (tool("eggnog", "eggNOG"), out("o_eggnog", "orthologs · gene function")),
        (tool("dramv", "DRAM-v"), out("o_dramv", "AMG flags (native)")),
    ]
    left_w = max(Figure.item_width(a) for a, _ in pairs)
    right_w = area.w - left_w - 30
    for (left, right), y in zip(pairs, ys):
        fig.node(Node(left.key, left.label, left.kind, width=left_w), area.x, y)
        fig.node(Node(right.key, right.label, right.kind, width=right_w), area.right - right_w, y)
        fig.link(left.key, right.key)
    fig.caption(area, "a tool that did not run is not a negative")


def amg(fig: Figure, area: Box) -> None:
    ys = rows_y(area, 5)
    fig.row([out("native", "DRAM-v table"), "->", tool("fix", "A/T flag correction")], area.x, ys[0], area.w)
    fig.row(
        [out("corrected", "annotations.tsv"), out("native_kept", "native.tsv kept")], area.x, ys[1], area.w
    )
    fig.row([out("q", "CheckV quality"), out("ab", "vOTU abundance")], area.x, ys[2], area.w)
    fig.row([param("cont", "contamination ≤ 5 %")], area.x, ys[3], area.w)
    fig.row([out("evidence", "AMG evidence")], area.x, ys[4], area.w)
    fig.split("fix", ["corrected", "native_kept"])
    fig.merge(["q", "ab"], "cont")
    fig.down("cont", "evidence")
    fig.caption(area, "A and T flags only added; M/K/E as DRAM")


def sharing(fig: Figure, area: Box) -> None:
    ys = rows_y(area, 5)
    fig.row([seq("reps", "vOTU representatives")], area.x, ys[0], area.w)
    fig.row([tool("vcontact", "vConTACT3 3.2.4"), "<-", given("refseq", "RefSeq 232")], area.x, ys[1], area.w)
    fig.row([out("network", "Gene-sharing network")], area.x, ys[2], area.w)
    fig.row([out("clusters", "Viral clusters"), out("derived", "Derived summaries")], area.x, ys[3], area.w)
    fig.down("reps", "vcontact")
    fig.down("vcontact", "network")
    fig.split("network", ["clusters", "derived"])
    fig.caption(area, "clusters are not taxonomy or host evidence")


def host_lanes(fig: Figure, area: Box) -> None:
    ys = rows_y(area, 5)
    columns = [(area.x, 330), (area.x + 360, 290), (area.x + 680, 320)]
    lanes = [
        [
            given("db", "iPHoP DB: default or MAGs"),
            tool("iphop", "iPHoP"),
            out("h_iphop", "host + confidence"),
        ],
        [None, tool("cherry", "PhaBOX (CHERRY)"), out("h_cherry", "host + CHERRY score")],
        [
            given("imgvr_meta", "IMG/VR metadata"),
            tool("imgvr2", "BLAST to IMG/VR"),
            out("h_imgvr", "host taxonomy"),
        ],
        [
            given("spacers_db", "public spacer DB"),
            tool("copendb", "CrisprOpenDB"),
            out("h_cdb", "host, ≤ 2 mismatches"),
        ],
        [
            given("asm2", "assembly contigs"),
            tool("minced", "MinCED → BLAST"),
            out("h_spacer", "spacer–vOTU matches"),
        ],
    ]
    for lane, y in zip(lanes, ys):
        placed = []
        for node, (x, width) in zip(lane, columns):
            if node is not None:
                placed.append(
                    fig.node(Node(node.key, node.label, node.kind, node.optional, width=width), x, y)
                )
        for a, b in zip(placed, placed[1:]):
            fig.arrow([(a.right, a.cy), (b.x, a.cy)])
    bar = area.x + 1030
    tables_x = bar + 30
    width = area.right - tables_x
    sources = [fig.boxes[key] for key in ("h_iphop", "h_cherry", "h_imgvr", "h_cdb")]
    for box in sources:
        fig.arrow([(box.right, box.cy), (bar, box.cy)], head=False)
    fig.arrow([(bar, sources[0].cy), (bar, sources[-1].cy)], head=False)
    evidence = Node(
        "evidence", "host_evidence.tsv: every source\nwith its native score", "output", width=width, rows=2
    )
    evidence_box = fig.node(evidence, tables_x, ys[0])
    fig.arrow([(bar, evidence_box.cy), (tables_x, evidence_box.cy)])
    consensus = Node(
        "consensus",
        "host_consensus.tsv: supported only\nwhen iPHoP, PhaBOX, IMG/VR agree",
        "output",
        width=width,
        rows=2,
    )
    fig.node(consensus, tables_x, ys[2])
    fig.down("evidence", "consensus")
    spacer = fig.boxes["h_spacer"]
    note = "CrisprOpenDB listed, never counted; spacers separate"
    fig.text(spacer.right + 20, spacer.cy + 8, note, fill="#4f6670", italic=True)


# MAG track -------------------------------------------------------------------------------------


def mag_track() -> Path:
    top_h, bottom_h, bottom_y, legend_y = two_rows(5, 3, True, True)
    fig = Figure(WIDTH, round(legend_y + 34), "ViroStack MAG track")
    top = column_boxes(LEFT, 18, [COL] * 3, GAP, top_h)
    bottom = column_boxes(LEFT, bottom_y, [COL] * 3, GAP, bottom_h)
    binning(fig, fig.panel(top[0], "1", "Binning  ·  mag_binning", ACCENTS["mag"]))
    mag_quality(fig, fig.panel(top[1], "2", "Quality  ·  mag_quality", ACCENTS["mag"]))
    mag_catalog(fig, fig.panel(top[2], "3", "Catalog  ·  mag_catalog", ACCENTS["mag"]))
    mag_abundance(fig, fig.panel(bottom[0], "4", "Abundance  ·  mag_abundance", ACCENTS["mag"]))
    mag_annotation(fig, fig.panel(bottom[1], "5", "Function  ·  mag_annotation", ACCENTS["mag"]))
    integration(fig, fig.panel(bottom[2], "6", "Virus–MAG integration", ACCENTS["host"]))
    header_arrow(fig, top[0], top[1])
    header_arrow(fig, top[1], top[2])
    header_arrow(fig, bottom[0], bottom[1])
    header_arrow(fig, bottom[1], bottom[2])
    lane = top[2].bottom + LANE / 2
    start = top[2].x + 60
    fig.arrow(
        [(start, top[2].bottom), (start, lane), (bottom[0].cx, lane), (bottom[0].cx, bottom[0].y)],
        colour=INK,
        width=3,
    )
    fig.label((bottom[0].cx + start) / 2, lane, "dereplicated MAG representatives")
    fig.legend(LEFT, legend_y, WIDTH - 2 * LEFT)
    return fig.save("mag-track")


def binning(fig: Figure, area: Box) -> None:
    ys = rows_y(area, 5)
    fig.row([given("asms", "Selected assemblies"), given("reads", "Reads")], area.x, ys[0], area.w)
    fig.row([out("union", "exact-sequence union"), "->", param("min", "≥ 2.5 kb")], area.x, ys[1], area.w)
    fig.row(
        [tool("metabat", "MetaBAT2"), tool("concoct", "CONCOCT"), tool("maxbin", "MaxBin2")],
        area.x,
        ys[2],
        area.w,
    )
    fig.row([tool("dastool", "DAS Tool"), tool("refinem", "RefineM audit", True)], area.x, ys[3], area.w)
    fig.row([out("bins", "Candidate bins")], area.x, ys[4], area.w)
    fig.down("asms", "union")
    fig.split("min", ["metabat", "concoct", "maxbin"])
    fig.merge(["metabat", "concoct", "maxbin"], "dastool")
    fig.down("dastool", "bins")
    fig.caption(area, "not a co-assembly; samplewise mode optional")


def mag_quality(fig: Figure, area: Box) -> None:
    ys = rows_y(area, 5)
    fig.row([out("bins2", "Candidate bins"), given("ext", "Existing MAGs", True)], area.x, ys[0], area.w)
    fig.row([tool("checkm2", "CheckM2"), tool("gunc", "GUNC")], area.x, ys[1], area.w)
    fig.row([param("pass", "completeness ≥ 50 %, contamination ≤ 10 %")], area.x, ys[2], area.w)
    fig.row([param("hq", "high quality: ≥ 90 %, ≤ 5 %")], area.x, ys[3], area.w)
    fig.row(
        [tool("collection", "mag_collection", True), "->", out("multi", "multi-run set", True)],
        area.x,
        ys[4],
        area.w,
    )
    fig.merge(["bins2", "ext"], "checkm2")
    fig.merge(["checkm2", "gunc"], "pass")
    fig.down("pass", "hq")
    fig.caption(area, "collection gathers MAGs of several runs")


def mag_catalog(fig: Figure, area: Box) -> None:
    ys = rows_y(area, 5)
    fig.row([out("passed", "Quality-passed MAGs")], area.x, ys[0], area.w)
    fig.row([tool("drep", "dRep")], area.x, ys[1], area.w)
    fig.row([param("ani", "ANI 0.90, then 0.95; AF 0.30")], area.x, ys[2], area.w)
    fig.row([out("reps", "MAG representatives"), "->", tool("gtdbtk", "GTDB-Tk")], area.x, ys[3], area.w)
    fig.row([out("tax", "GTDB r232 taxonomy")], area.x, ys[4], area.w)
    fig.down("passed", "drep")
    fig.down("drep", "ani")
    fig.down("ani", "reps")
    fig.down("gtdbtk", "tax")
    fig.caption(area, "taxonomy step can be switched off")


def mag_abundance(fig: Figure, area: Box) -> None:
    ys = rows_y(area, 3)
    fig.row(
        [given("r", "Reads"), "->", tool("coverm", "CoverM"), "<-", out("m", "MAGs")], area.x, ys[0], area.w
    )
    fig.row([out("relab", "relative abundance")], area.x, ys[1], area.w)
    fig.row([out("mean", "mean depth"), out("covered", "covered fraction")], area.x, ys[2], area.w)
    fig.down("coverm", "relab")
    fig.caption(area, "methods set in mag_abundance.yaml")


def mag_annotation(fig: Figure, area: Box) -> None:
    ys = rows_y(area, 3)
    fig.row([out("m2", "MAGs"), "->", tool("prodigal", "Prodigal")], area.x, ys[0], area.w)
    fig.row([tool("eggnog", "eggNOG-mapper"), tool("kofam", "KOfam", True)], area.x, ys[1], area.w)
    fig.row([out("function", "gene function tables")], area.x, ys[2], area.w)
    fig.split("prodigal", ["eggnog", "kofam"])
    fig.merge(["eggnog", "kofam"], "function")
    fig.caption(area, "imported MAGs keep their genome IDs")


def integration(fig: Figure, area: Box) -> None:
    ys = rows_y(area, 3)
    fig.row([out("vab", "virus abundance"), out("hostev", "host evidence")], area.x, ys[0], area.w)
    fig.row([out("mab", "MAG abundance"), out("mfun", "MAG function")], area.x, ys[1], area.w)
    fig.row([out("joined", "virus–MAG tables")], area.x, ys[2], area.w)
    fig.caption(area, "MAGs can also seed a custom iPHoP DB")


FIGURES = {
    "viral-discovery": viral_discovery,
    "annotation-host": annotation_host,
    "mag-track": mag_track,
}
