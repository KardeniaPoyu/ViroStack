# Taxonomy consensus

Enable this module to reconcile saved classification features for a representative catalog. Input
products declare their legacy-compatible rank columns. An explicit import takes precedence over the
run's corresponding producer, and the module verifies the catalog and table digests before reading
the fields.

Choose `legacy` or `phabox_without_genomad_class` through `policy`. Set the identity and coverage
parameters to the values used by the existing run. Supply `imgvr_metadata` when the run used a separate
metadata table for reference lineages. The module writes `taxonomy.tsv` and its status record.
