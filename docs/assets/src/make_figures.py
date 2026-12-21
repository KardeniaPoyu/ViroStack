#!/usr/bin/env python3
"""Generate the ViroStack README figures as SVG (pure standard library).

Usage, from the repository root:

    python docs/assets/src/make_figures.py
    for name in overview lifecycle viral-discovery annotation-host mag-track; do
        rsvg-convert -z 2 docs/assets/$name.svg -o docs/assets/$name.png
    done

The overview and the run lifecycle are drawn here; the three module detail figures are in
detail_figures.py; the grid, node and connector primitives are in figlib.py.
"""

from __future__ import annotations

from pathlib import Path

from figlib import ACCENTS, HEADER, INK, MUTED, NODE_H, ROW_GAP, SIZE, TITLE_SIZE
from detail_figures import FIGURES as DETAIL_FIGURES
from figlib import (
    Box,
    Figure,
    Node,
    column_boxes,
    node_width,
    out,
    panel_height,
    rows_y,
    text_width,
    tool,
)


def overview() -> Path:
    width = 1640
    left = 38
    gap = 28
    col = (width - left - 16 - 2 * gap) / 3
    top = 18
    first_h = panel_height(2, True)
    tall_h = panel_height(5, False)
    bus = 50
    row2 = top + first_h + bus
    row3 = row2 + tall_h + bus
    strip_y = row3 + tall_h + 20
    legend_y = strip_y + 64 + 34
    fig = Figure(width, round(legend_y + 34), "ViroStack workflow overview")
    one = column_boxes(left, top, [col] * 3, gap, first_h)
    two = column_boxes(left, row2, [col] * 3, gap, tall_h)
    three = column_boxes(left, row3, [col] * 3, gap, tall_h)
    reads_panel(fig, fig.panel(one[0], "1", "Reads & assembly", ACCENTS["reads"]))
    discovery_panel(fig, fig.panel(one[1], "2", "Viral discovery", ACCENTS["discovery"]))
    catalog_panel(fig, fig.panel(one[2], "3", "Quality & vOTU catalog", ACCENTS["catalog"]))
    abundance_panel(fig, fig.panel(two[0], "4", "Abundance & diversity", ACCENTS["abundance"]))
    annotation_panel(fig, fig.panel(two[1], "5", "Annotation & AMG", ACCENTS["annotation"]))
    host_panel(fig, fig.panel(two[2], "6", "Host & gene sharing", ACCENTS["host"]))
    mag_panel(fig, fig.panel(three[0], "7", "MAG track", ACCENTS["mag"]))
    extension_panel(fig, fig.panel(three[1], "8", "Extensions", ACCENTS["extensions"]))
    summary_panel(fig, fig.panel(three[2], "9", "Summaries & report", ACCENTS["summary"]))
    overview_links(fig, one, two, three)
    control_strip(fig, Box(left, strip_y, width - left - 16, 64))
    fig.legend(left, legend_y, width - left - 16)
    return fig.save("overview")


def reads_panel(fig: Figure, area: Box) -> None:
    ys = rows_y(area, 2)
    fig.row(
        [
            Node("reads", "Paired reads", "input"),
            "->",
            tool("fastp", "fastp"),
            "->",
            tool("host", "bwa · samtools", optional=True),
        ],
        area.x,
        ys[0],
        area.w,
    )
    fig.row(
        [
            Node("asm_in", "Assemblies", "input", True),
            "->",
            out("contigs", "Contigs"),
            "<-",
            tool("megahit", "MEGAHIT"),
        ],
        area.x,
        ys[1],
        area.w,
    )
    fig.down("host", "megahit")
    fig.caption(area, "per sample · host removal optional")


def discovery_panel(fig: Figure, area: Box) -> None:
    ys = rows_y(area, 2)
    fig.row(
        [tool("vibrant", "VIBRANT"), tool("vs2", "VirSorter2"), tool("dvf", "DeepVirFinder")],
        area.x,
        ys[0],
        area.w,
    )
    fig.row([Node("candidates", "Viral candidates", "virus")], area.x, ys[1], area.w)
    fig.merge(["vibrant", "vs2", "dvf"], "candidates")
    fig.caption(area, "union of callers · per-tool evidence")


def catalog_panel(fig: Figure, area: Box) -> None:
    ys = rows_y(area, 2)
    fig.row(
        [
            tool("checkv", "CheckV"),
            "->",
            out("tiers", "Quality tiers"),
            Node("vfasta", "Viral FASTA", "input", True),
        ],
        area.x,
        ys[0],
        area.w,
    )
    fig.row(
        [
            tool("blast", "BLAST"),
            "->",
            tool("ani", "pair ANI · aniclust"),
            "->",
            Node("votus", "vOTUs", "virus"),
        ],
        area.x,
        ys[1],
        area.w,
    )
    fig.merge(["tiers", "vfasta"], "blast")
    fig.caption(area, "clusters at ANI ≥ 95 %, AF ≥ 85 %", align="start")


def abundance_panel(fig: Figure, area: Box) -> None:
    # Default policy CoverM primary (viral_abundance.default_policy); breadth_filtered (samtools, breadth
    # >= 90 %) is always computed beside it (detail in the viral-discovery figure).
    ys = rows_y(area, 4)
    fig.row([tool("bwa", "BWA-MEM"), "->", tool("coverm", "CoverM primary")], area.x, ys[0], area.w)
    fig.row([Node("breadth", "identity ≥ 90 % · breadth ≥ 75 %", "param")], area.x, ys[1], area.w)
    fig.row(
        [out("matrix", "Counts · TPM · RPKM · depth"), tool("samtools", "samtools")],
        area.x,
        ys[2],
        area.w,
    )
    fig.row(
        [out("alpha", "Alpha diversity"), out("bray", "Bray-Curtis"), "->", out("pcoa", "PCoA")],
        area.x,
        ys[3],
        area.w,
    )
    fig.down("coverm", "breadth")
    fig.down("breadth", "matrix")
    fig.split("matrix", ["alpha", "bray"])
    fig.caption(area, "observed · Shannon · Gini-Simpson", row=4)


def annotation_panel(fig: Figure, area: Box) -> None:
    ys = rows_y(area, 5)
    pairs = [
        (tool("genomad", "geNomad"), out("tax", "Taxonomy")),
        (tool("phabox", "PhaBOX"), out("life", "Lifestyle")),
        (tool("imgvr", "IMG/VR"), out("refs_hits", "Nearest references")),
        (tool("eggnog", "eggNOG-mapper"), out("func", "Gene function")),
    ]
    left_w = max(node_width(item) for item, _ in pairs)
    right_w = max(node_width(result) for _, result in pairs)
    for (item, result), y in zip(pairs, ys):
        fig.row(
            [Node(**{**item.__dict__, "width": left_w}), "->", Node(**{**result.__dict__, "width": right_w})],
            area.x,
            y,
            area.w,
        )
    fig.row(
        [tool("dramv", "DRAM-v"), "->", tool("flags", "A/T flags"), "->", out("amg", "AMG evidence")],
        area.x,
        ys[4],
        area.w,
    )


def host_panel(fig: Figure, area: Box) -> None:
    ys = rows_y(area, 5)
    fig.row(
        [tool("iphop", "iPHoP"), tool("cherry", "CHERRY"), tool("copendb", "CrisprOpenDB")],
        area.x,
        ys[0],
        area.w,
    )
    fig.row([out("hostev", "Host evidence, per method")], area.x, ys[1], area.w)
    fig.merge(["iphop", "cherry", "copendb"], "hostev")
    fig.row(
        [tool("minced", "MinCED"), "->", tool("spblast", "BLAST"), "->", out("spacers", "Spacer matches")],
        area.x,
        ys[2],
        area.w,
    )
    fig.row(
        [tool("vcontact", "vConTACT3"), "->", out("network", "Gene-sharing network")], area.x, ys[3], area.w
    )
    fig.caption(area, "methods are reported side by side, not voted")


def mag_panel(fig: Figure, area: Box) -> None:
    ys = rows_y(area, 5)
    fig.row(
        [tool("metabat", "MetaBAT2"), tool("concoct", "CONCOCT"), tool("maxbin", "MaxBin2")],
        area.x,
        ys[0],
        area.w,
    )
    fig.row([tool("dastool", "DAS Tool"), "->", tool("checkm", "CheckM2 · GUNC")], area.x, ys[1], area.w)
    fig.row(
        [tool("drep", "dRep"), "->", tool("gtdbtk", "GTDB-Tk"), "->", out("magcat", "MAG catalog")],
        area.x,
        ys[2],
        area.w,
    )
    fig.row([tool("magcov", "CoverM"), tool("magfun", "eggNOG · KOfam")], area.x, ys[3], area.w)
    fig.row([out("links", "Virus–MAG links", optional=True)], area.x, ys[4], area.w)
    fig.merge(["metabat", "concoct", "maxbin"], "dastool")
    fig.down("checkm", "drep")
    fig.split("magcat", ["magcov", "magfun"])
    fig.merge(["magcov", "magfun"], "links")


def extension_panel(fig: Figure, area: Box) -> None:
    """Rows group profiles, functional panels, ecology, phylogeny and reference tables."""
    ys = rows_y(area, 5)
    rows = [
        [
            tool("kraken", "Kraken2", True),
            tool("metaphlan", "MetaPhlAn", True),
            tool("humann", "HUMAnN", True),
        ],
        [tool("diamond", "DIAMOND", True), tool("hmmer", "HMMER", True), tool("amr", "AMRFinderPlus", True)],
        [tool("defense", "DefenseFinder", True), tool("instrain", "inStrain", True)],
        [tool("rrna", "barrnap", True), tool("mafft", "MAFFT", True), tool("iqtree", "IQ-TREE", True)],
        [out("phrogs", "PHROGs", True), out("envhog", "envHOGDB", True), out("faprotax", "FAPROTAX", True)],
    ]
    for items, y in zip(rows, ys):
        fig.row(items, area.x, y, area.w)


def summary_panel(fig: Figure, area: Box) -> None:
    ys = rows_y(area, 5)
    fig.row([out("sample", "Sample summary"), out("result", "Result summary")], area.x, ys[0], area.w)
    fig.row(
        [out("functional", "Functional summary", True), "->", out("report", "HTML report")],
        area.x,
        ys[1] + ROW_GAP,
        area.w,
    )
    fig.merge(["sample", "result"], "report")
    fig.row([out("prov", "provenance/"), out("status", "status.json")], area.x, ys[3], area.w)
    fig.caption(area, "reads every enabled module")


def overview_links(fig: Figure, one: list[Box], two: list[Box], three: list[Box]) -> None:
    for a, b in ((one[0], one[1]), (one[1], one[2]), (three[1], three[2])):
        y = a.y + HEADER / 2 + 1
        fig.arrow([(a.right, y), (b.x, y)], colour=INK, width=3)
    bus = one[0].bottom + (two[0].y - one[0].bottom) / 2
    votus = fig.boxes["votus"]
    fig.arrow([(votus.cx, votus.bottom), (votus.cx, bus)], colour=INK, width=3, head=False)
    drops = [two[0].cx + 60, two[1].cx, two[2].cx]
    fig.arrow([(drops[0], bus), (max(drops[-1], votus.cx), bus)], colour=INK, width=3, head=False)
    for x in drops:
        fig.arrow([(x, bus), (x, two[0].y)], colour=INK, width=3)
    fig.label((drops[0] + drops[1]) / 2, bus, "vOTU representatives")
    reads_x = one[0].x + 70
    fig.arrow([(reads_x, one[0].bottom), (reads_x, two[0].y)], colour=INK, width=3)
    fig.label(reads_x + 90, bus, "clean reads")
    gutter = one[0].x / 2
    contigs_y = one[0].y + HEADER + NODE_H + ROW_GAP + NODE_H / 2
    target_y = three[0].y + HEADER / 2 + 1
    fig.arrow(
        [(one[0].x, contigs_y), (gutter, contigs_y), (gutter, target_y), (three[0].x, target_y)],
        colour=INK,
        width=3,
    )
    lane = two[0].bottom + (three[0].y - two[0].bottom) / 2
    start = three[0].right - 70
    end = two[2].x + 70
    fig.arrow(
        [(start, three[0].y), (start, lane), (end, lane), (end, two[2].bottom)],
        colour=INK,
        width=3,
        dash=True,
    )
    fig.label((start + end) / 2, lane, "MAGs as custom iPHoP database")
    fig.arrow([(two[2].right - 70, two[2].bottom), (two[2].right - 70, three[2].y)], colour=INK, width=3)


def control_strip(fig: Figure, box: Box) -> None:
    fig.rect(box, "#f1f4f5", "#c5d0d5", radius=14)
    fig.text(box.x + 18, box.cy + SIZE * 0.35, "Run control", size=TITLE_SIZE, weight="bold")
    commands = ["init --recipe", "check", "plan", "prepare", "run", "status", "resume"]
    items: list = []
    for index, command in enumerate(commands):
        if index:
            items.append("->")
        items.append(Node(f"cmd{index}", command, "command"))
    items += ["or", Node("extend", "extend --from-run", "command")]
    note = "frozen release + provenance"
    note_w = text_width(note, SIZE)
    x = box.x + 170
    fig.row(items, x, box.cy - NODE_H / 2, box.right - x - note_w - 30, align="left")
    fig.text(box.right - 16, box.cy + SIZE * 0.35, note, fill=MUTED, anchor="end", italic=True)


STAGE_LEGEND = [
    ("command", False, "Command"),
    ("output", False, "Written for you"),
    ("guard", False, "Safety check"),
]


def lifecycle() -> Path:
    width = 1640
    left = 20
    gap = 34
    col = (width - 2 * left - 4 * gap) / 5
    height = panel_height(4, False)
    fig = Figure(width, round(18 + height + 18 + 56 + 18), "ViroStack run lifecycle")
    cards = column_boxes(left, 18, [col] * 5, gap, height)
    stages = [
        (
            "Create project",
            ["init --recipe"],
            [("output", "samples + config"), ("output", "databases.yaml"), ("output", "NEXT-STEPS.md")],
        ),
        (
            "Validate",
            ["check", "plan"],
            [("guard", "read intake"), ("guard", "inputs + databases"), ("output", "DAG dry-run")],
        ),
        (
            "Prepare & run",
            ["prepare", "run"],
            [("guard", "env smoke test"), ("guard", "disk preflight"), ("guard", "frozen release")],
        ),
        (
            "Inspect",
            ["status"],
            [
                ("output", "attempts, failed rules"),
                ("output", "log tails"),
                ("output", "NEXT: suggested step"),
            ],
        ),
        (
            "Continue",
            ["resume", "extend --from-run"],
            [("guard", "writer guard"), ("guard", "hash-verified reuse")],
        ),
    ]
    for index, (card, (title, commands, chips)) in enumerate(zip(cards, stages)):
        area = fig.panel(card, str(index + 1), title, ACCENTS["summary"])
        stage_card(fig, area, index, commands, chips)
    for a, b in zip(cards, cards[1:]):
        y = a.y + HEADER / 2 + 1
        fig.arrow([(a.right + 4, y), (b.x - 4, y)], colour=INK, width=3)
    strip = Box(left, cards[0].bottom + 18, width - 2 * left, 56)
    fig.rect(strip, "#f1f4f5", "#c5d0d5", radius=14)
    message = "Controller errors include a code and a suggested next step"
    message_w = text_width(message, SIZE)
    fig.text(strip.x + 20, strip.cy + SIZE * 0.35, message, fill=INK)
    legend_x = strip.x + 20 + message_w + 20
    fig.legend(legend_x, strip.cy, strip.right - legend_x, STAGE_LEGEND)
    return fig.save("lifecycle")


def stage_card(fig: Figure, area: Box, index: int, commands: list[str], chips: list) -> None:
    """Command pills on the first row (stacked when they are alternatives), then one chip per row."""
    ys = rows_y(area, 4)
    alternatives = index == 4
    if alternatives:
        for number, command in enumerate(commands):
            fig.row([Node(f"s{index}c{number}", command, "command")], area.x, ys[number], area.w)
    else:
        pills: list = []
        for number, command in enumerate(commands):
            pills += ["->"] if number else []
            pills.append(Node(f"s{index}c{number}", command, "command"))
        fig.row(pills, area.x, ys[0], area.w)
    first = len(commands) if alternatives else 1
    for number, (kind, label) in enumerate(chips):
        fig.node(Node(f"s{index}k{number}", label, kind, width=area.w), area.x, ys[first + number])


FIGURES = {"overview": overview, "lifecycle": lifecycle, **DETAIL_FIGURES}


def main() -> None:
    for build in FIGURES.values():
        print(build())


if __name__ == "__main__":
    main()
