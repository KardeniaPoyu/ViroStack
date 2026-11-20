# Catalog base composition

Select `catalog_stats` in a release containing this module. Provide `inputs.viral_catalog` or select a catalog producer. The output is `results/catalog_stats/composition.tsv` and a matching `status.json`.

Select `catalog_stats.composition` in `result_summary.parameters.feature_products` to join its features by representative ID. Ambiguous bases do not enter the GC fraction denominator. The table records sequence composition.
