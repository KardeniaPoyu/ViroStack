"""Configuration routing owned by viral_quality."""

from control.config import ConfigError


def candidate_provenance(self, sample):
    """Selected caller support for viral_quality. Only the imported opt-in reads external evidence."""
    imported = self.module("viral_quality")["use_imported_candidate_support"]
    if self.enabled("viral_detection"):
        if imported:
            raise ConfigError(
                "Imported candidate support requires viral_detection to be disabled", code="CFG015"
            )
        return self.result("viral_detection", sample, "sources.tsv")
    if not imported:
        return None
    path = self.sample_rows[sample].get("viral_candidates_provenance")
    if not path:
        raise ConfigError(
            f"sample {sample}: imported candidate support requires viral_candidates_provenance",
            code="CFG015",
        )
    return self.data_path(path)
