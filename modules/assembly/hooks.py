"""Configuration routing owned by assembly."""

from control.config import ConfigError


def contigs(self, sample):
    if self.enabled("assembly"):
        return self.result("assembly", sample, "contigs.fna")
    path = self.sample_rows[sample].get("contigs")
    if not path:
        raise ConfigError(f"sample {sample}: provide contigs or enable assembly", code="CFG015")
    return self.data_path(path)
