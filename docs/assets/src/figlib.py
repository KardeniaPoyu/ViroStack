"""Drawing primitives for the ViroStack figures: an explicit grid of panels, rows and typed nodes.

Node widths come from Helvetica character widths, so a label that does not fit its row or its
fixed node stops the build instead of overflowing. Node colours encode the node type (see
LEGEND); a dashed outline marks an optional module or an explicit external input.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from xml.sax.saxutils import escape

OUT = Path(__file__).resolve().parents[1]
FONT = "Helvetica Neue, Helvetica, Arial, sans-serif"

SIZE = 22
TITLE_SIZE = 25
NODE_H = 38
ROW_GAP = 22
HEADER = 50
PAD = 14
NODE_PAD = 11
GAP = 10
ARROW = 30
SLACK = 1.04

INK = "#0f2a33"
MUTED = "#4f6670"
LINE = "#5d6f78"
PLATE = "#ffffff"

KINDS = {
    "input": {"fill": "#fff1cc", "stroke": "#c48a00", "text": "#3d2c00"},
    "tool": {"fill": "#e4effb", "stroke": "#2f6db0", "text": "#103a66"},
    "output": {"fill": "#ddf4ec", "stroke": "#25977c", "text": "#0f2a33"},
    "virus": {"fill": "#ece6fd", "stroke": "#7047d6", "text": "#2f1a6b"},
    "param": {"fill": "#ffffff", "stroke": "#8a9aa3", "text": "#33434c"},
    "command": {"fill": "#ffffff", "stroke": "#0f2a33", "text": "#0f2a33"},
    "guard": {"fill": "#fde9e2", "stroke": "#c2502a", "text": "#5a1d08"},
}
OPTIONAL_TOOL = {"fill": "#ffffff", "stroke": "#2f6db0", "text": "#103a66"}
# Software nodes are hexagons: the pointed ends mark "a program runs here".
TIP = 10
LEGEND = [
    ("input", False, "Input"),
    ("tool", False, "Software"),
    ("output", False, "Output / table"),
    ("virus", False, "Viral sequences"),
    ("param", False, "Threshold"),
    ("tool", True, "Optional or external (dashed)"),
]

# Helvetica advance widths in 1/1000 em; anything missing counts as a wide glyph.
NARROW = {"i": 222, "j": 222, "l": 222, "f": 278, "t": 278, "r": 333, "I": 278, " ": 278}
NARROW.update({".": 278, ",": 278, ":": 278, "/": 278, "·": 278, "-": 333, "(": 333, ")": 333})
NARROW.update({"'": 191, "|": 260, "!": 278})
MEDIUM = set("abcdeghnopqsuvxyz0123456789_$#?J")
WIDE = {"m": 833, "w": 722, "M": 833, "W": 944, "%": 889, "→": 1000, "≥": 600, "≤": 600, "–": 556}
WIDE.update({"+": 584, "=": 584, "&": 667, "@": 1015})


def char_width(char: str) -> int:
    if char in NARROW:
        return NARROW[char]
    if char in WIDE:
        return WIDE[char]
    if char in MEDIUM:
        return 556 if char not in "csvxyz" else 500
    if char.isupper():
        return 722 if char in "CDGHNOQRUw" else 667
    return 600


def text_width(text: str, size: float, bold: bool = False) -> float:
    factor = 1.07 if bold else 1.0
    return sum(char_width(char) for char in text) * size / 1000 * factor * SLACK


@dataclass(frozen=True)
class Box:
    x: float
    y: float
    w: float
    h: float

    @property
    def cx(self) -> float:
        return self.x + self.w / 2

    @property
    def cy(self) -> float:
        return self.y + self.h / 2

    @property
    def right(self) -> float:
        return self.x + self.w

    @property
    def bottom(self) -> float:
        return self.y + self.h


@dataclass(frozen=True)
class Node:
    """A node to place: `label` may hold `\\n`; `role` is a muted prefix in the same box."""

    key: str
    label: str
    kind: str = "tool"
    optional: bool = False
    role: str = ""
    width: float = 0.0
    rows: int = 1


def node_width(node: Node) -> float:
    lines = node.label.split("\n")
    main = max(text_width(line, SIZE, bold=node.kind in ("tool", "command")) for line in lines)
    role = text_width(node.role + "  ", SIZE) if node.role else 0.0
    # A hexagon's pointed ends already give the label room, so its side padding is smaller.
    padding = 2 * (NODE_PAD - 3) + TIP if node.kind == "tool" else 2 * NODE_PAD
    natural = round(main + role + padding)
    if node.width and node.width < natural:
        raise ValueError(f"label wider than its fixed node ({natural} > {node.width}): {node.label}")
    return node.width or natural


class Figure:
    def __init__(self, width: int, height: int, title: str):
        self.width = width
        self.height = height
        self.title = title
        self.parts: list[str] = []
        self.boxes: dict[str, Box] = {}

    def add(self, markup: str) -> None:
        self.parts.append(markup)

    def text(self, x, y, value, size=SIZE, weight="normal", fill=INK, anchor="start", italic=False):
        style = ' font-style="italic"' if italic else ""
        self.add(
            f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" font-weight="{weight}" fill="{fill}"'
            f' text-anchor="{anchor}"{style}>{escape(value)}</text>'
        )

    def rect(self, box: Box, fill, stroke, radius=8, dash=False, stroke_width=1.6, opacity=1.0):
        pattern = ' stroke-dasharray="7 4"' if dash else ""
        self.add(
            f'<rect x="{box.x:.1f}" y="{box.y:.1f}" width="{box.w:.1f}" height="{box.h:.1f}"'
            f' rx="{radius}" fill="{fill}" fill-opacity="{opacity}" stroke="{stroke}"'
            f' stroke-width="{stroke_width}"{pattern}/>'
        )

    def hexagon(self, box: Box, fill: str, stroke: str, dash: bool = False) -> None:
        tip = min(TIP, box.h / 2)
        points = [
            (box.x + tip, box.y),
            (box.right - tip, box.y),
            (box.right, box.cy),
            (box.right - tip, box.bottom),
            (box.x + tip, box.bottom),
            (box.x, box.cy),
        ]
        path = " ".join(f"{x:.1f},{y:.1f}" for x, y in points)
        pattern = ' stroke-dasharray="7 4"' if dash else ""
        self.add(
            f'<polygon points="{path}" fill="{fill}" stroke="{stroke}" stroke-width="1.6"'
            f' stroke-linejoin="round"{pattern}/>'
        )

    def node(self, node: Node, x: float, y: float) -> Box:
        height = NODE_H * node.rows + ROW_GAP * (node.rows - 1)
        box = Box(x, y, node_width(node), height)
        colours = KINDS[node.kind]
        if node.kind == "tool" and node.optional:
            colours = OPTIONAL_TOOL
        radius = NODE_H / 2 if node.kind in ("param", "command") else 8
        if node.kind == "tool":
            self.hexagon(box, colours["fill"], colours["stroke"], dash=node.optional)
        else:
            self.rect(box, colours["fill"], colours["stroke"], radius=radius, dash=node.optional)
        lines = node.label.split("\n")
        weight = "bold" if node.kind in ("tool", "command") else "normal"
        first = box.cy - (len(lines) - 1) * SIZE * 0.6 + SIZE * 0.35
        for index, line in enumerate(lines):
            baseline = first + index * SIZE * 1.2
            if node.role:
                self.role_text(box, baseline, node.role, line, weight, colours["text"])
            else:
                self.text(box.cx, baseline, line, weight=weight, fill=colours["text"], anchor="middle")
        self.boxes[node.key] = box
        return box

    def role_text(self, box: Box, baseline: float, role: str, line: str, weight: str, colour: str):
        self.add(
            f'<text x="{box.cx:.1f}" y="{baseline:.1f}" font-size="{SIZE}" text-anchor="middle"'
            f' fill="{colour}"><tspan fill="{MUTED}">{escape(role)}</tspan>'
            f'<tspan dx="{SIZE * 0.5:.1f}" font-weight="{weight}">{escape(line)}</tspan></text>'
        )

    def row(self, items: list, x: float, y: float, width: float, align: str = "center") -> list[Box]:
        """Place nodes left to right; '->' or '<-' draws an arrow, any other string is a muted word."""
        widths = [self.item_width(item) for item in items]
        nodes = sum(1 for item in items if isinstance(item, Node))
        total = sum(widths) + GAP * (2 * nodes - len(items) - 1)
        if total > width + 0.5:
            labels = ", ".join(item.label for item in items if isinstance(item, Node))
            raise ValueError(f"{self.title}: row too wide ({total:.0f} > {width:.0f}): {labels}")
        cursor = x + (width - total) / 2 if align == "center" else x
        cursor = x + width - total if align == "right" else cursor
        placed = []
        pending_arrow = ""
        for item, item_w in zip(items, widths):
            if item in ("->", "<-"):
                pending_arrow = item
                cursor += item_w - GAP
                continue
            if isinstance(item, str):
                self.text(
                    cursor - GAP + item_w / 2,
                    y + NODE_H / 2 + SIZE * 0.35,
                    item,
                    fill=MUTED,
                    anchor="middle",
                    italic=True,
                )
                cursor += item_w - GAP
                continue
            box = self.node(item, cursor, y)
            if pending_arrow == "->":
                self.arrow([(placed[-1].right, box.cy), (box.x, box.cy)])
            if pending_arrow == "<-":
                self.arrow([(box.x, box.cy), (placed[-1].right, box.cy)])
            pending_arrow = ""
            placed.append(box)
            cursor = box.right + GAP
        return placed

    @staticmethod
    def item_width(item) -> float:
        """Width of a node, or the full gap an arrow or a muted word takes between two nodes."""
        if isinstance(item, Node):
            return node_width(item)
        if item in ("->", "<-"):
            return ARROW
        return text_width(item, SIZE) + 2 * GAP

    def arrow(self, points, colour=LINE, width=2.0, head=True, dash=False):
        path = " ".join(f"{'M' if index == 0 else 'L'}{x:.1f},{y:.1f}" for index, (x, y) in enumerate(points))
        marker = f' marker-end="url(#{"head-dark" if colour == INK else "head"})"' if head else ""
        pattern = ' stroke-dasharray="7 5"' if dash else ""
        self.add(
            f'<path d="{path}" fill="none" stroke="{colour}" stroke-width="{width}"'
            f' stroke-linejoin="round"{pattern}{marker}/>'
        )

    def link(self, source: str, target: str, **style) -> None:
        """Horizontal arrow from the right side of one box to the left side of a box in the same row."""
        a = self.boxes[source]
        b = self.boxes[target]
        self.arrow([(a.right, a.cy), (b.x, a.cy)], **style)

    def down(self, source: str, target: str, **style) -> None:
        """Vertical arrow when the boxes overlap horizontally, otherwise one elbow at mid-gap."""
        a = self.boxes[source]
        b = self.boxes[target]
        left = max(a.x, b.x)
        right = min(a.right, b.right)
        if right - left > 20:
            x = (left + right) / 2
            self.arrow([(x, a.bottom), (x, b.y)], **style)
            return
        middle = (a.bottom + b.y) / 2
        self.arrow([(a.cx, a.bottom), (a.cx, middle), (b.cx, middle), (b.cx, b.y)], **style)

    def merge(self, sources: list[str], target: str) -> None:
        """Lines from each source bottom join a bar, one arrow continues into the target."""
        boxes = [self.boxes[key] for key in sources]
        goal = self.boxes[target]
        bar = goal.y - ROW_GAP / 2 - 1
        xs = [box.cx for box in boxes] + [goal.cx]
        for box in boxes:
            self.arrow([(box.cx, box.bottom), (box.cx, bar)], head=False)
        self.arrow([(min(xs), bar), (max(xs), bar)], head=False)
        self.arrow([(goal.cx, bar), (goal.cx, goal.y)])

    def split(self, source: str, targets: list[str]) -> None:
        start = self.boxes[source]
        boxes = [self.boxes[key] for key in targets]
        bar = start.bottom + ROW_GAP / 2 - 1
        xs = [box.cx for box in boxes] + [start.cx]
        self.arrow([(start.cx, start.bottom), (start.cx, bar)], head=False)
        self.arrow([(min(xs), bar), (max(xs), bar)], head=False)
        for box in boxes:
            self.arrow([(box.cx, bar), (box.cx, box.y)])

    def fan_right(self, sources: list[str], target: str) -> None:
        """Horizontal arrows from stacked sources into one tall target."""
        goal = self.boxes[target]
        for key in sources:
            box = self.boxes[key]
            self.arrow([(box.right, box.cy), (goal.x, box.cy)])

    def panel(self, box: Box, number: str, title: str, accent: str) -> Box:
        """Draw a numbered panel; return the content area below its header."""
        self.rect(box, accent, accent, radius=14, stroke_width=1.4, opacity=0.06)
        self.rect(box, "none", accent, radius=14, stroke_width=1.6)
        badge_x = box.x + PAD + 15
        badge_y = box.y + HEADER / 2 + 1
        self.add(f'<circle cx="{badge_x:.1f}" cy="{badge_y:.1f}" r="15" fill="{accent}"/>')
        self.text(
            badge_x, badge_y + 8, number, size=TITLE_SIZE - 3, weight="bold", fill="#ffffff", anchor="middle"
        )
        self.text(badge_x + 26, badge_y + 9, title, size=TITLE_SIZE, weight="bold", fill=INK)
        return Box(box.x + PAD, box.y + HEADER, box.w - 2 * PAD, box.h - HEADER - PAD)

    def caption(self, area: Box, value: str, row: int = -1, align: str = "middle") -> None:
        """Muted note on the last line of a panel, or centred in content row `row`."""
        if text_width(value, SIZE) > area.w:
            raise ValueError(f"{self.title}: caption too wide: {value}")
        y = area.bottom - 6 if row < 0 else rows_y(area, row + 1)[row] + NODE_H / 2 + SIZE * 0.35
        self.text(area.cx if align == "middle" else area.x, y, value, fill=MUTED, anchor=align, italic=True)

    def label(self, x: float, y: float, value: str, anchor: str = "middle", fill: str = MUTED) -> None:
        """A label on a connector, on a white backing so it never collides with a line."""
        width = text_width(value, SIZE)
        left = x - width / 2 if anchor == "middle" else x
        self.rect(Box(left - 6, y - SIZE / 2 - 4, width + 12, SIZE + 8), PLATE, PLATE, radius=4)
        self.text(left + width / 2, y + SIZE * 0.35, value, fill=fill, anchor="middle", italic=True)

    def legend(self, x: float, y: float, width: float, entries=LEGEND) -> None:
        swatch_w = 40
        items = [(kind, optional, name, text_width(name, SIZE)) for kind, optional, name in entries]
        total = sum(swatch_w + 10 + size for *_, size in items) + 34 * (len(items) - 1)
        cursor = x + (width - total) / 2
        for kind, optional, name, size in items:
            colours = OPTIONAL_TOOL if optional else KINDS[kind]
            radius = 12 if kind in ("param", "command") else 6
            swatch = Box(cursor, y - 13, swatch_w, 26)
            if kind == "tool" and not optional:
                self.hexagon(swatch, colours["fill"], colours["stroke"])
            else:
                self.rect(swatch, colours["fill"], colours["stroke"], radius=radius, dash=optional)
            self.text(cursor + swatch_w + 10, y + SIZE * 0.35, name, fill=INK)
            cursor += swatch_w + 10 + size + 34

    def save(self, name: str) -> Path:
        defs = (
            "<defs>"
            f'<marker id="head" viewBox="0 0 12 12" refX="11" refY="6" markerWidth="11" markerHeight="11"'
            f' markerUnits="userSpaceOnUse" orient="auto"><path d="M0,0 L12,6 L0,12 z" fill="{LINE}"/>'
            "</marker>"
            f'<marker id="head-dark" viewBox="0 0 12 12" refX="11" refY="6" markerWidth="15"'
            f' markerHeight="15" markerUnits="userSpaceOnUse" orient="auto">'
            f'<path d="M0,0 L12,6 L0,12 z" fill="{INK}"/></marker>'
            "</defs>"
        )
        plate = Box(0, 0, self.width, self.height)
        header = (
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{self.width}" height="{self.height}"'
            f' viewBox="0 0 {self.width} {self.height}" role="img" aria-label="{escape(self.title)}">'
            f"<title>{escape(self.title)}</title>{defs}"
            f'<g font-family="{FONT}">'
        )
        self.parts.insert(
            0,
            f'<rect x="{plate.x}" y="{plate.y}" width="{plate.w}" height="{plate.h}" rx="22"'
            f' fill="{PLATE}"/>',
        )
        path = OUT / f"{name}.svg"
        path.write_text(header + "\n".join(self.parts) + "</g></svg>\n")
        return path


def rows_y(area: Box, count: int) -> list[float]:
    return [area.y + index * (NODE_H + ROW_GAP) for index in range(count)]


ACCENTS = {
    "reads": "#2f6f8f",
    "discovery": "#7047d6",
    "catalog": "#1f8f74",
    "abundance": "#c27a00",
    "annotation": "#b83a6e",
    "host": "#a2522c",
    "mag": "#4d7c0f",
    "extensions": "#5b6b78",
    "summary": "#0f2a33",
}


def tool(key: str, label: str, optional: bool = False, **extra) -> Node:
    return Node(key, label, "tool", optional, **extra)


def out(key: str, label: str, optional: bool = False, **extra) -> Node:
    return Node(key, label, "output", optional, **extra)


def stacked(fig: Figure, area: Box, left: list[Node], right: Node, first_row: int = 0) -> None:
    """Equal-width nodes stacked on the left, one tall node on the right, arrows between them."""
    ys = rows_y(area, first_row + len(left))[first_row:]
    width = max(node_width(node) for node in left)
    for node, y in zip(left, ys):
        fig.node(Node(node.key, node.label, node.kind, node.optional, node.role, width), area.x, y)
    tall = Node(
        right.key, right.label, right.kind, right.optional, width=area.w - width - ARROW, rows=len(left)
    )
    fig.node(tall, area.x + width + ARROW, ys[0])
    fig.fan_right([node.key for node in left], right.key)


def column_boxes(left: float, top: float, widths: list[float], gap: float, height: float) -> list[Box]:
    boxes = []
    cursor = left
    for width in widths:
        boxes.append(Box(cursor, top, width, height))
        cursor += width + gap
    return boxes


def panel_height(rows: int, caption: bool) -> float:
    return HEADER + rows * NODE_H + (rows - 1) * ROW_GAP + (34 if caption else 0) + PAD
