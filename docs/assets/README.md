# Figure and branding assets

The project name is ViroStack. Deliver each figure as SVG (vector, text kept as text or outlined consistently) plus a PNG export at 2x for slides and the paper. Every figure must read on both GitHub light and dark themes: either give it its own background plate or provide `*-light.svg` / `*-dark.svg` variants and switch with `<picture>` in the README.

| Slot | File | Status | Used in | Intended size |
|---|---|---|---|---|
| Logo (wordmark + mark) | [`logo.svg`](logo.svg) + `logo.png` | Done (generated): seven gradient layers (modules) shifted left and right like a glitch, a tailed phage cut through them that slips a little with each layer, an icosahedral capsid wireframe behind torn along the same rows; "Stack" takes the layer gradient, the wordmark is never glitched. The old placeholder is `logo-placeholder.svg` | README hero | 600 x 190 viewBox, shown at 460 px wide |
| Logo mark only (square) | [`logo-mark.svg`](logo-mark.svg) + `logo-mark.png`, `favicon-64.png` | Done (generated) | Docs site header and favicon, slides | 512 x 512; favicon 64 x 64 |
| Social preview | `social-preview.png` (from `social-preview.svg`) | Done (generated); upload it in the GitHub repository settings by hand | GitHub repository settings | 1280 x 640 PNG |
| Study overview | [`study.svg`](study.svg) + [`study.png`](study.png) | Hand-authored SVG | README and documentation home | 1080 × 456 |
| Workflow overview | [`overview.svg`](overview.svg) + `overview.png` | Done (generated) | README detailed diagrams | 1640 x 1150 viewBox, shown at 900 px wide |
| Module detail figures | [`viral-discovery.svg`](viral-discovery.svg), [`annotation-host.svg`](annotation-host.svg), [`mag-track.svg`](mag-track.svg) (+ `.png`) | Done (generated) | README "Modules" (collapsible) | 1640 x 762, 1640 x 848, 1640 x 762 viewBox, shown at 900 px wide |
| Run lifecycle | [`lifecycle.svg`](lifecycle.svg) + `lifecycle.png` | Done (generated) | README "Continue a study": `init --recipe` -> `check`/`plan` -> `prepare`/`run` -> `status` -> `resume` or `extend --from-run`, with the safety checks of each stage | 1640 x 392 viewBox, shown at 900 px wide |
| Lab logo | `lab-logo.svg` | Optional | README "Developed by" | Height 64 px |

Brand palette (from the logo): night plate `#0d1424` to `#070a12`; layer gradient teal `#5eead4`, sky `#60a5fa`, violet `#a78bfa`; amber `#ffc14d` for the one highlight; glitch split pink `#ff4f9a` and ice `#3fe6ff`. The workflow figures keep their own white plates and node colours.

## Logo

`src/make_logo.py` draws `logo.svg`, `logo-mark.svg` and `social-preview.svg` (standard library only); do not edit those SVGs by hand. Text is kept as text in a system font stack (SF Pro Display, Inter, Segoe UI, Helvetica Neue, Arial), so glyph shapes vary slightly between machines. Regenerate and export from the repository root:

```bash
python docs/assets/src/make_logo.py
rsvg-convert -z 2 docs/assets/logo.svg -o docs/assets/logo.png
rsvg-convert docs/assets/logo-mark.svg -o docs/assets/logo-mark.png
rsvg-convert -w 64 -h 64 docs/assets/logo-mark.svg -o docs/assets/favicon-64.png
rsvg-convert docs/assets/social-preview.svg -o docs/assets/social-preview.png
```

## Study overview

Edit `study.svg` directly. Keep study entry points, optional analyses and the distinction between
`add` and `extend` in sync with the README. Export with
`rsvg-convert -z 2 docs/assets/study.svg -o docs/assets/study.png`.

## Generated workflow figures

The five workflow figures are drawn by a standard-library Python generator; do not edit the SVGs by hand. Regenerate from the repository root, then export the 2x PNGs with `rsvg-convert` (librsvg):

```bash
python docs/assets/src/make_figures.py
for name in overview lifecycle viral-discovery annotation-host mag-track; do
    rsvg-convert -z 2 docs/assets/$name.svg -o docs/assets/$name.png
done
```

- `src/figlib.py`: grid, typed nodes, connectors, legend. Node widths come from Helvetica glyph widths; a label that does not fit its row or fixed node stops the build instead of overflowing.
- `src/make_figures.py`: entry point, overview and run lifecycle.
- `src/detail_figures.py`: viral discovery, annotation and host, MAG track.

Conventions: one white rounded plate per figure (readable on GitHub dark theme), text at 22 px in a 1640 px wide viewBox (12 px at the README width of 900 px), node colour = node type (input, software, output, viral sequences, threshold, and command/safety check in the lifecycle), dashed outline = optional module or explicit external input. Tool names and thresholds are the defaults in `modules/*/config.yaml`; when a default changes, change the figure source in the same commit.
