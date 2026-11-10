# Figure and branding assets

Slots for the designed figures. `PIPELINE_NAME` is the placeholder project-name token; replace it everywhere once the name is chosen. Deliver each figure as SVG (vector, text kept as text or outlined consistently) plus a PNG export at 2x for slides and the paper. Every figure must read on both GitHub light and dark themes: either give it its own background plate or provide `*-light.svg` / `*-dark.svg` variants and switch with `<picture>` in the README.

| Slot | File | Status | Used in | Intended size |
|---|---|---|---|---|
| Logo (wordmark + mark) | `logo.svg` | Placeholder: [logo-placeholder.svg](logo-placeholder.svg) | README hero, docs site header | 480 x 128 viewBox, shown at 440 px wide |
| Logo mark only (square) | `logo-mark.svg` | To design | Favicon, social preview, slides | 512 x 512; favicon export 64 x 64 |
| Social preview | `social-preview.png` | To design | GitHub repository settings | 1280 x 640 PNG |
| Workflow overview | `overview.svg` | To design (README currently shows a Mermaid flowchart) | README "Overview", paper Figure 1 | 1800 x 900 viewBox, shown at 900 px wide |
| Module detail figures | `modules/<family>.svg` (reads, viral discovery and catalog, abundance and diversity, annotation, host prediction, MAGs, functional panels, CRISPR/defense/microdiversity) | To design | Module guide sections | 1200 x 600 viewBox each |
| Recipe flow | `recipe-flow.svg` | To design | Quick start: `init` -> fill samples and databases -> `check` -> `plan` -> `prepare` -> `run` -> `status` | 1600 x 400 viewBox |
| Run lifecycle | `run-lifecycle.svg` | Optional | Recovery and reproducibility docs: release, run, status, resume, `extend --from-run` | 1600 x 500 viewBox |
| Lab logo | `lab-logo.svg` | Optional | README "Developed by" | Height 64 px |

Keep the palette of the placeholder (deep teal `#0f2a33`, mint `#3fd0b0`, amber `#f4b740` for inputs or highlights) unless the final branding replaces it; the README Mermaid flowchart uses the same colours.
