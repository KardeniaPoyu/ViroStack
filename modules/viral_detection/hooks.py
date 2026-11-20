"""Configuration hooks owned by the viral_detection module."""

import shlex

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


def caller_merge_args(self, sample, tools, receipt=None, imports=None):
    """Named caller inputs and any declared whole-contig import receipt."""
    args = []
    for tool in tools:
        path = self.work("viral_detection", sample, tool, "candidates.tsv")
        args.extend(("--caller", f"{tool}={path}"))
    if receipt:
        args.extend(
            ("--caller", f"genomad={imports[sample]}", "--genomad-receipt", receipt, "--sample", sample)
        )
    return shlex.join(args)


def candidates(self, sample):
    if self.enabled("viral_detection"):
        return self.result("viral_detection", sample, "candidates.fna")
    path = self.sample_rows[sample].get("viral_candidates") or self._inputs.get("viral_candidates")
    if not path:
        raise ConfigError(
            f"sample {sample}: provide viral_candidates or enable viral_detection", code="CFG015"
        )
    return self.data_path(path)


def candidate_fallback_samples(self):
    """Samples whose ``candidates`` is inputs.viral_candidates, in sample order (audit V50).

    That file names no sample, so it is not any one sample's candidates: viral_catalog collects it once,
    without a sample, and viral_quality refuses it (``per_sample_candidates``).
    """
    if self.enabled("viral_detection") or not self._inputs.get("viral_candidates"):
        return []
    return [s for s in self.samples if not self.sample_rows[s].get("viral_candidates")]


def per_sample_candidates(self, module):
    """CFG015 when a sample would judge inputs.viral_candidates as its own candidates (audit V50)."""
    fallback = self.candidate_fallback_samples()
    if fallback:
        raise ConfigError(
            f"samples {', '.join(fallback)}: {module} judges each sample's own candidates, but "
            "inputs.viral_candidates names no sample, so it cannot stand for theirs. Fill their "
            "viral_candidates column in the samples table (a merged FASTA of unknown samples gets a "
            "samples-table row of its own) and leave inputs.viral_candidates empty, enable viral_detection, "
            f"or disable {module} so that viral_catalog collects inputs.viral_candidates once, without a sample",
            code="CFG015",
        )
