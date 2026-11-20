"""Static contracts for routing native result tables and their companions."""

NATIVE_TABLE_COLUMNS = {"genomad": ("seq_name", "lineage"), "phabox": ("Accession", "Lineage")}
LEGACY_TAXONOMY = "legacy"
PHABOX_WITHOUT_GENOMAD_CLASS = "phabox_without_genomad_class"
TAXONOMY_POLICIES = (LEGACY_TAXONOMY, PHABOX_WITHOUT_GENOMAD_CLASS)


ABUNDANCE_METRICS = ("counts", "tpm", "rpkm", "mean_depth")
BUNDLE_SOURCES = {
    "iphop": ("iphop", "iphop_record", "iphop_native"),
    "imgvr": ("imgvr", "imgvr_metadata"),
    "dramv": ("dramv",),
    "abundance": ABUNDANCE_METRICS,
}
RESULT_ADAPTERS = (*NATIVE_TABLE_COLUMNS, *BUNDLE_SOURCES)


def bound_adapters(names, sources):
    """Activate configured adapters with inputs and reject partial or ambiguous bundles."""
    active = []
    for name in names:
        if name in NATIVE_TABLE_COLUMNS:
            if name in sources:
                active.append(name)
            continue
        inputs = BUNDLE_SOURCES[name]
        present = [key for key in inputs if key in sources]
        if not present:
            continue
        if name == "iphop":
            if len(set(present) & {"iphop", "iphop_record"}) != 1:
                raise ValueError("iPHoP adapter requires one genus TSV or one prediction record")
            if "iphop_native" in present and "iphop_record" not in present:
                raise ValueError("iPHoP native directory requires its prediction record")
        else:
            missing = [key for key in inputs if key not in sources]
            if missing:
                raise ValueError(f"{name} adapter is missing its companion inputs: {', '.join(missing)}")
        active.append(name)
    return active
