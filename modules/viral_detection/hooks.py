"""Configuration hooks owned by the viral_detection module."""

from control.config import ConfigError


def genomad_candidate_imports(self):
    """Resolve receipt and FASTA paths for explicitly imported whole-contig calls."""
    from lib.candidate_import import candidate_path, read_candidate_import

    setting = self.module("viral_detection")["genomad_candidate_import"]
    if not setting:
        return None, {}
    manifest = self.data_path(setting)
    try:
        entries = read_candidate_import(manifest)["samples"]
    except (OSError, ValueError) as exc:
        raise ConfigError(str(exc), code="CFG006") from exc
    missing = sorted(set(self.samples) - entries.keys())
    if missing:
        raise ConfigError(f"geNomad candidate import lacks samples: {', '.join(missing)}", code="CFG015")
    return manifest, {
        sample: self.data_path(str(candidate_path(manifest, entries[sample]))) for sample in self.samples
    }
