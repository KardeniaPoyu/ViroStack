"""Draw the ViroStack logo: wide logo, square mark and GitHub social preview.

Run from the repository root, then export the PNGs (see docs/assets/README.md):

    python docs/assets/src/make_logo.py

Seven gradient layers (one per module) are shifted left and right like a glitch; a tailed phage is cut
through them and slips a little with each layer; an icosahedral capsid wireframe behind tears along the same
rows. The word ViroStack is never glitched. Standard library only.
"""

import itertools
import math
from pathlib import Path

ASSETS = Path(__file__).resolve().parents[1]
OUTPUTS = {"wide": "logo.svg", "mark": "logo-mark.svg", "social": "social-preview.svg"}


def build(MODE):
    W, H, RX = {"wide": (600, 190, 28), "mark": (512, 512, 112), "social": (1280, 640, 0)}[MODE]
    MARK_T = {"wide": "", "mark": "translate(14.5 44) scale(2.3)", "social": "translate(56 99) scale(2.4)"}[
        MODE
    ]
    FONT = "'SF Pro Display', Inter, 'Segoe UI', 'Helvetica Neue', Arial, sans-serif"
    MONO = "'JetBrains Mono', 'SF Mono', Menlo, Consolas, monospace"
    X0, BW, Y0, BH, GAP = 34, 128, 26, 16, 4
    # Seven layers, one per module, running teal -> sky -> indigo -> violet.
    BARS = [
        ("#6ff2d8", "#3fd6c0"),
        ("#4fe0d0", "#2cc2c8"),
        ("#3ccbe0", "#29a8dc"),
        ("#38b4f2", "#3b8ef0"),
        ("#4a9af5", "#5b78f2"),
        ("#6c82f6", "#7d64ee"),
        ("#8b74f4", "#a35ae8"),
    ]
    DX = [0, -10, 3, 0, 14, -5, 2]
    HX = [0, -3, 1, 0, 4, -2, 0]  # the phage slips a little with each layer
    VX = [0, -6, 2, 0, 9, -3, 1]  # the capsid wireframe tears along the same rows
    CX = X0 + BW / 2
    PINK, ICE = "#ff4f9a", "#3fe6ff"

    def hexpts(r, cx, cy):
        return " ".join(
            f"{cx+r*math.cos(math.radians(a)):.1f},{cy+r*math.sin(math.radians(a)):.1f}"
            for a in range(-90, 270, 60)
        )

    # The phage is cut through the stack; its hole slips a little (HX) as the layers slide (DX).
    HY, HR = 63, 31
    phage = (
        f'<polygon points="{hexpts(HR, CX, HY)}" fill="#000" stroke="#000" stroke-width="2" stroke-linejoin="round"/>'
        f'<rect x="{CX-10}" y="{HY+HR-2}" width="20" height="9" rx="2" fill="#000"/>'
        f'<rect x="{CX-7}" y="{HY+HR+6}" width="14" height="36" fill="#000"/>'
        f'<rect x="{CX-22}" y="{HY+HR+40}" width="44" height="7" rx="3" fill="#000"/>'
        + "".join(
            f'<path d="M{CX+s*18},{HY+HR+46} l{s*16},13 l{-s*6},17" fill="none" stroke="#000" stroke-width="4" stroke-linecap="round" stroke-linejoin="round"/>'
            for s in (-1, 1)
        )
    )

    def icosahedron(cx, cy, r, rot, colour="url(#ico)", scale=1.0):
        """Wireframe of a real icosahedron (the capsid symmetry), edges fading with depth."""
        p = (1 + 5**0.5) / 2
        v = [(0, s1, s2 * p) for s1 in (-1, 1) for s2 in (-1, 1)]
        v += [(s1, s2 * p, 0) for s1 in (-1, 1) for s2 in (-1, 1)]
        v += [(s2 * p, 0, s1) for s1 in (-1, 1) for s2 in (-1, 1)]
        ax, ay = rot

        def turn(x, y, z):
            y, z = y * math.cos(ax) - z * math.sin(ax), y * math.sin(ax) + z * math.cos(ax)
            x, z = x * math.cos(ay) + z * math.sin(ay), -x * math.sin(ay) + z * math.cos(ay)
            return x, y, z

        v = [turn(*q) for q in v]
        k = r / math.hypot(1, p)
        edges = [
            (a, b) for a, b in itertools.combinations(range(12), 2) if abs(math.dist(v[a], v[b]) - 2) < 1e-6
        ]
        s = []
        for a, b in sorted(edges, key=lambda e: v[e[0]][2] + v[e[1]][2]):
            depth = (v[a][2] + v[b][2]) / (2 * math.hypot(1, p))  # -1 back .. 1 front
            op = (0.10 + 0.32 * (depth + 1) / 2) * scale
            s.append(
                f'<line x1="{cx+k*v[a][0]:.1f}" y1="{cy+k*v[a][1]:.1f}" x2="{cx+k*v[b][0]:.1f}" y2="{cy+k*v[b][1]:.1f}" stroke-opacity="{op:.2f}"/>'
            )
        for q in v:
            if q[2] > 0:
                s.append(
                    f'<circle cx="{cx+k*q[0]:.1f}" cy="{cy+k*q[1]:.1f}" r="2" fill="{colour}" fill-opacity="{(0.25+0.4*q[2]/math.hypot(1,p))*scale:.2f}"/>'
                )
        return f'<g stroke="{colour}" stroke-width="1.3" stroke-linecap="round">' + "".join(s) + "</g>"

    ICOARGS = (CX + 40, 76, 66, (0.0, 0.5536))

    def band(i):
        top = 0 if i == 0 else Y0 + i * (BH + GAP) - GAP / 2
        bottom = H if i == len(DX) - 1 else Y0 + (i + 1) * (BH + GAP) - GAP / 2
        return top, bottom - top

    ICO = ""
    for i, vx in enumerate(VX):
        ICO += f'<g clip-path="url(#band{i})"><g transform="translate({vx} 0)">'
        if abs(vx) >= 8:
            k = 2 if vx > 0 else -2
            ICO += f'<g transform="translate({-k} 0)">{icosahedron(*ICOARGS, colour=PINK, scale=1.0)}</g><g transform="translate({k} 0)">{icosahedron(*ICOARGS, colour=ICE, scale=1.0)}</g>'
        ICO += icosahedron(*ICOARGS) + "</g></g>"
    o = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" role="img" aria-labelledby="title desc">',
        '<title id="title">ViroStack</title>',
        '<desc id="desc">ViroStack logo: seven coloured layers, one per module, shifted left and right like a glitch, with a tailed phage cut through them that slips a little with each layer, and an icosahedral capsid wireframe behind, torn along the same rows. The word ViroStack is set clean, Stack in the colours of the layers.</desc>',
        "<defs>",
        '<linearGradient id="plate" x1="0" y1="0" x2="1" y2="1"><stop offset="0" stop-color="#0d1424"/><stop offset="1" stop-color="#070a12"/></linearGradient>',
        '<radialGradient id="aurora1" cx="0.5" cy="0.5" r="0.5"><stop offset="0" stop-color="#2dd4bf" stop-opacity="0.30"/><stop offset="1" stop-color="#2dd4bf" stop-opacity="0"/></radialGradient>',
        '<radialGradient id="aurora2" cx="0.5" cy="0.5" r="0.5"><stop offset="0" stop-color="#8b5cf6" stop-opacity="0.28"/><stop offset="1" stop-color="#8b5cf6" stop-opacity="0"/></radialGradient>',
        '<linearGradient id="ico" x1="0" y1="0" x2="1" y2="1"><stop offset="0" stop-color="#5eead4"/><stop offset="1" stop-color="#a78bfa"/></linearGradient>',
        '<linearGradient id="word" x1="0" y1="0" x2="1" y2="0"><stop offset="0" stop-color="#5eead4"/><stop offset="0.5" stop-color="#60a5fa"/><stop offset="1" stop-color="#a78bfa"/></linearGradient>',
        '<linearGradient id="rule" x1="0" y1="0" x2="1" y2="0"><stop offset="0" stop-color="#5eead4" stop-opacity="0.7"/><stop offset="1" stop-color="#a78bfa" stop-opacity="0"/></linearGradient>',
        '<linearGradient id="edge" x1="0" y1="0" x2="0" y2="1"><stop offset="0" stop-color="#ffffff" stop-opacity="0.16"/><stop offset="1" stop-color="#ffffff" stop-opacity="0.02"/></linearGradient>',
    ]
    for i, (a, b) in enumerate(BARS):
        o.append(
            f'<linearGradient id="g{i}" x1="0" y1="0" x2="1" y2="0"><stop offset="0" stop-color="{a}"/><stop offset="1" stop-color="{b}"/></linearGradient>'
        )
    o += [
        f'<clipPath id="band{i}"><rect x="-20" y="{band(i)[0]}" width="{W+40}" height="{band(i)[1]}"/></clipPath>'
        for i in range(len(DX))
    ]
    o += [
        f'<clipPath id="plateclip"><rect width="{W}" height="{H}" rx="{RX}"/></clipPath>',
        f'<mask id="cut" maskUnits="userSpaceOnUse" x="0" y="0" width="{W}" height="{H}"><rect width="{W}" height="{H}" fill="#fff"/>{phage}</mask>',
        "</defs>",
        '<g clip-path="url(#plateclip)">',
        f'<rect width="{W}" height="{H}" fill="url(#plate)"/>',
        f'<g transform="{MARK_T}">',
        f'<ellipse cx="{CX-20}" cy="{190*0.35}" rx="150" ry="120" fill="url(#aurora1)"/>',
        f'<ellipse cx="{CX+70}" cy="{190*0.85}" rx="170" ry="110" fill="url(#aurora2)"/>',
        ICO,
    ]
    for i, dx in enumerate(DX):
        y = Y0 + i * (BH + GAP)

        def bar(fill, op=1, y=y):
            return f'<rect x="{X0}" y="{y}" width="{BW}" height="{BH}" rx="5" fill="{fill}" fill-opacity="{op}"/>'

        hx = HX[i]
        g = f'<g transform="translate({hx} 0)" mask="url(#cut)"><g transform="translate({dx-hx} 0)">'
        if abs(dx) >= 8:
            k = 3 if dx > 0 else -3
            g += f'<g transform="translate({-k} 0)">{bar(PINK, .9)}</g><g transform="translate({k} 0)">{bar(ICE, .9)}</g>'
            sx = X0 + BW + 8 if dx > 0 else X0 - 8 - 18
            g += f'<rect x="{sx}" y="{y+BH/2-1}" width="18" height="2" rx="1" fill="{ICE if dx > 0 else PINK}" fill-opacity="0.8"/>'
        g += (
            bar(f"url(#g{i})")
            + f'<rect x="{X0+3}" y="{y+1}" width="{BW-6}" height="1.2" rx=".6" fill="#fff" fill-opacity="0.35"/>'
        )
        o.append(g + "</g></g>")
    o.append(f'<rect x="{CX-12+HX[1]}" y="{HY-3}" width="24" height="6" rx="3" fill="#ffc14d"/>')
    o.append("</g>")
    TX = 222
    if MODE == "social":
        TX = 610
        o.append(
            f'<text x="{TX}" y="318" font-family="{FONT}" font-size="124" font-weight="700" letter-spacing="-3.4"><tspan fill="#f8fafc">Viro</tspan><tspan fill="url(#word)">Stack</tspan></text>'
        )
        o.append(f'<rect x="{TX+4}" y="362" width="540" height="2.4" fill="url(#rule)"/>')
        o.append(
            f'<text x="{TX+4}" y="414" fill="#cbd5e1" fill-opacity="0.85" font-family="{MONO}" font-size="24" font-weight="500" letter-spacing="5.4">VIRAL &amp; MICROBIAL METAGENOMICS</text>'
        )
        o.append(
            f'<text x="{TX+4}" y="456" fill="#94a3b8" fill-opacity="0.7" font-family="{MONO}" font-size="22" letter-spacing="2.4">reads → modules → report</text>'
        )
    if MODE == "wide":
        o.append(
            f'<text x="{TX}" y="104" font-family="{FONT}" font-size="58" font-weight="700" letter-spacing="-1.6"><tspan fill="#f8fafc">Viro</tspan><tspan fill="url(#word)">Stack</tspan></text>'
        )
        o.append(f'<rect x="{TX+2}" y="122" width="250" height="1.2" fill="url(#rule)"/>')
        o.append(
            f'<text x="{TX+2}" y="145" fill="#cbd5e1" fill-opacity="0.85" font-family="{MONO}" font-size="11.5" font-weight="500" letter-spacing="2.6">VIRAL &amp; MICROBIAL METAGENOMICS</text>'
        )
        o.append(
            f'<text x="{TX+2}" y="164" fill="#94a3b8" fill-opacity="0.7" font-family="{MONO}" font-size="11" letter-spacing="1.2">reads → modules → report</text>'
        )
    if RX:
        o.append(
            f'<rect x="0.5" y="0.5" width="{W-1}" height="{H-1}" rx="{RX-0.5}" fill="none" stroke="url(#edge)"/>'
        )
    o.append("</g></svg>")
    return "\n".join(o) + "\n"


def main():
    for mode, name in OUTPUTS.items():
        (ASSETS / name).write_text(build(mode))
        print(f"wrote {ASSETS / name}")


if __name__ == "__main__":
    main()
