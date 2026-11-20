# Saved AMG evidence summary

Enable `amg_summary` to display saved gene evidence. Select `tiers`, `context`, or `hosts` and give the `amg` table of recorded gene evidence. Context also needs the saved DRAM-v annotation table. Its recorded ordinal and detail fields are richer than the general gene annotation contract. Hosts also needs the saved `host_consensus` table.

The module takes TPM from the selected `abundance_set@1` manifest and checks that the gene evidence describes the same abundance. To use the legacy view, set `annotation`, `abundance`, `summary_status`, and `sources` to the saved compatibility files. Reports are written under `results/amg_summary/`.
