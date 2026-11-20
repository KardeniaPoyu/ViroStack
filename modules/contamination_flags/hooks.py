"""Context hooks for the module’s rule inputs."""


def contamination_genomad(self, settings):
    """Explicit classification first, else viral_annotation's geNomAD output, else None."""
    if settings["genomad_classification"]:
        return self.data_path(settings["genomad_classification"])
    if self.enabled("viral_annotation") and self.module("viral_annotation")["tools"]["genomad"]:
        return self.result("viral_annotation", "genomad", "classification.tsv")
    return None


def contamination_settings(self, settings):
    """Validated thresholds; explicit values only, no defaults here."""
    minimum = settings["min_ribosomal_protein_genes"]
    columns = settings["ribosomal_protein_columns"]
    pattern = settings["ribosomal_protein_pattern"]
    if type(minimum) is not int or minimum < 1:
        raise ValueError("contamination_flags.min_ribosomal_protein_genes must be a positive integer")
    if not isinstance(columns, list) or not columns or not all(isinstance(c, str) and c for c in columns):
        raise ValueError("contamination_flags.ribosomal_protein_columns must list DRAM-v column names")
    if not isinstance(pattern, str) or not pattern:
        raise ValueError("contamination_flags.ribosomal_protein_pattern must be a nonempty expression")
    return minimum, columns, pattern
