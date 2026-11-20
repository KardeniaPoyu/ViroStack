# Figure and branding assets

Slots for the designed figures. The project name is ViroStack. Deliver each figure as SVG (vector, text kept as text or outlined consistently) plus a PNG export at 2x for slides and the paper. Every figure must read on both GitHub light and dark themes: either give it its own background plate or provide `*-light.svg` / `*-dark.svg` variants and switch with `<picture>` in the README.

| Slot | File | Status | Used in | Intended size |
|---|---|---|---|---|
| Logo (wordmark + mark) | `logo.svg` | Placeholder: [logo-placeholder.svg](logo-placeholder.svg) | README hero, docs site header | 480 x 128 viewBox, shown at 440 px wide |
| Logo mark only (square) | `logo-mark.svg` | To design | Favicon, social preview, slides | 512 x 512; favicon export 64 x 64 |
| Social preview | `social-preview.png` | To design | GitHub repository settings | 1280 x 640 PNG |
| Workflow overview | [`overview.svg`](overview.svg) + `overview.png` | Done (generated) | README "Overview", paper Figure 1 | 1640 x 1150 viewBox, shown at 900 px wide |
| Module detail figures | [`viral-discovery.svg`](viral-discovery.svg), [`annotation-host.svg`](annotation-host.svg), [`mag-track.svg`](mag-track.svg) (+ `.png`) | Done (generated) | README "Modules" (collapsible) | 1640 x 762, 1640 x 848, 1640 x 762 viewBox, shown at 900 px wide |
| Run lifecycle | [`lifecycle.svg`](lifecycle.svg) + `lifecycle.png` | Done (generated) | README "Highlights": `init --recipe` -> `check`/`plan` -> `prepare`/`run` -> `status` -> `resume` or `extend --from-run`, with the safety checks of each stage | 1640 x 392 viewBox, shown at 900 px wide |
| Lab logo | `lab-logo.svg` | Optional | README "Developed by" | Height 64 px |

Keep the palette of the placeholder (deep teal `#0f2a33`, mint `#3fd0b0`, amber `#f4b740` for inputs or highlights) unless the final branding replaces it.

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
