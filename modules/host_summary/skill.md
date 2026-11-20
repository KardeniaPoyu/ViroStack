# Saved host evidence summary

Enable `host_summary` to write `host_coupling.tsv` and `host_coupling_aggregates.tsv` in `results/host_summary/`. It uses declared `host_links@1` products and the selected `abundance_set@1`. Each source label stays separate. Counts and maximum TPM are descriptions of already reported evidence.

To reproduce the legacy view, set both `annotation` and `abundance` to the saved annotation table and long abundance table. This mode uses the selected report columns as stored in that annotation. It preserves the rows and formatting of the earlier compatibility tables.
