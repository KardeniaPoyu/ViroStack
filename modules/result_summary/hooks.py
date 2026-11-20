"""Configuration hooks owned by the result_summary module."""

from control.config import SUMMARY_MATRICES, ConfigError
from lib.abundance_bundle import check_external_policies
from lib.result_adapters import RESULT_ADAPTERS, TAXONOMY_POLICIES, bound_adapters


def summary_adapters(self, sources):
    """Validate the opt-in readers and taxonomy policy before a result-summary job is planned."""
    settings = self.module("result_summary")
    names = settings["table_adapters"]
    if any(not isinstance(name, str) or name not in RESULT_ADAPTERS for name in names) or len(names) != len(
        set(names)
    ):
        raise ConfigError(
            f"result_summary.table_adapters requires distinct names from {', '.join(RESULT_ADAPTERS)}",
            code="CFG006",
        )
    if settings["taxonomy_policy"] not in TAXONOMY_POLICIES:
        raise ConfigError(
            f"result_summary.taxonomy_policy must be one of {', '.join(TAXONOMY_POLICIES)}", code="CFG006"
        )
    try:
        return bound_adapters(names, sources)
    except ValueError as exc:
        raise ConfigError(str(exc), code="CFG006") from exc


def summary_abundance_markers(self, inputs, imported):
    """Choose and declare provenance files the named abundance adapter will read."""
    if not imported:
        return self.viral_abundance("status"), {}
    from lib.abundance_bundle import check_external_abundance_origins, external_abundance_markers

    matrices = {metric: inputs[metric] for metric in SUMMARY_MATRICES}
    try:
        check_external_abundance_origins(matrices)
        markers = external_abundance_markers(matrices)
    except ValueError as exc:
        raise ConfigError(str(exc), code="CFG022") from exc
    return None, {folder: self.data_path(path) for folder, path in markers.items()}


def summary_abundance(self, imports):
    """The matrices of result_summary's long abundance table: one set, never a mix (audit V48).

    All four of ``imports`` (counts, tpm, rpkm, mean_depth) when the configuration imports them; with
    none imported, all four of viral_abundance's default policy when it is enabled; otherwise none.
    Importing some of the four would put one set's values beside another's in each abundance.tsv row
    (the imported TPM next to the run's own counts, RPKM and depth): CFG022.
    """
    named = [name for name in SUMMARY_MATRICES if imports.get(name)]
    if named and len(named) < len(SUMMARY_MATRICES):
        missing = [name for name in SUMMARY_MATRICES if name not in named]
        rest = (
            f"viral_abundance's {self.viral_abundance_default()} matrices"
            if self.enabled("viral_abundance")
            else "nothing"
        )
        raise ConfigError(
            f"result_summary.imports sets {', '.join(named)} but not {', '.join(missing)}: one "
            f"abundance.tsv row would join the imported {named[0]} with {rest} for the rest. Import all "
            "four of one abundance set, or none",
            code="CFG022",
        )
    if named:
        paths = {name: self.data_path(imports[name]) for name in SUMMARY_MATRICES}
        try:
            check_external_policies(paths)
        except ValueError as exc:
            raise ConfigError(str(exc), code="CFG022") from exc
        return paths
    if self.enabled("viral_abundance"):
        return {name: self.viral_abundance(name) for name in SUMMARY_MATRICES}
    return {}
