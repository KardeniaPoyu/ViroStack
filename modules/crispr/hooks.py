"""Configuration hooks owned by the crispr module."""

from pathlib import Path

from control.config import ConfigError


def crispr_array_imports(self):
    """Declare a receipt and all archived MinCED files for the selected samples."""
    from lib.crispr_arrays import array_paths, read_array_manifest

    settings = self.module("crispr")
    if not settings["import_arrays"]:
        return None, {}
    manifest = self.data_path(settings["import_arrays"])
    if not Path(manifest).is_file():
        raise ConfigError(f"Missing CRISPR array manifest: {manifest}", code="CFG015")
    try:
        records = read_array_manifest(manifest)
    except (OSError, ValueError) as exc:
        raise ConfigError(str(exc), code="CFG006") from exc
    missing = sorted(set(self.samples) - records.keys())
    if missing:
        raise ConfigError(f"CRISPR array manifest lacks samples: {', '.join(missing)}", code="CFG015")
    inputs = {}
    for sample in self.samples:
        if records[sample]["min_repeats"] != settings["min_repeats"]:
            raise ConfigError(f"CRISPR archive min_repeats differs for {sample}", code="CFG006")
        inputs[sample] = {
            role: self.data_path(str(path)) for role, path in array_paths(manifest, records[sample]).items()
        }
    return manifest, inputs
