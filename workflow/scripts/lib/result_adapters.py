"""Names and minimum columns of result tables with native file adapters."""

NATIVE_TABLE_COLUMNS = {"genomad": ("seq_name", "lineage"), "phabox": ("Accession", "Lineage")}
LEGACY_TAXONOMY = "legacy"
PHABOX_WITHOUT_GENOMAD_CLASS = "phabox_without_genomad_class"
TAXONOMY_POLICIES = (LEGACY_TAXONOMY, PHABOX_WITHOUT_GENOMAD_CLASS)
