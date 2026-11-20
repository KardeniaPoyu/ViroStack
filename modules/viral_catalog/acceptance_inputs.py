"""Read the catalog identity already recorded for an acceptance run."""

from pathlib import Path


def fasta_ids(path):
    with Path(path).open(encoding="utf-8") as handle:
        return [line[1:].split()[0] for line in handle if line.startswith(">") and line[1:].strip()]


def catalog_path(self):
    if self.enabled("viral_catalog"):
        return self.results / "viral_catalog/representatives.fna"
    value = (self.effective.get("inputs") or {}).get("viral_catalog")
    return Path(value) if value else None


def catalog(self):
    """(vOTU ids, None) or (None, why they cannot be read)."""
    path = self.catalog_path()
    if path is None:
        return None, "no catalog: viral_catalog is not enabled and inputs.viral_catalog is not set"
    if not path.is_file():
        return None, f"catalog not found: {path}"
    return fasta_ids(path), None
