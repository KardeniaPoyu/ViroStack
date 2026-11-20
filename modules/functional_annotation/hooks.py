"""Configuration hooks owned by the functional_annotation module."""

import importlib.util
from pathlib import Path

from control.config import ConfigError


def hmm_gathering_cutoff(self, profiles):
    """functional_annotation.hmm_gathering_cutoff: whether hmmsearch gets --cut_ga.

    When on, every profile of every selected HMM database that is already a file here must carry a GA
    (gathering cutoff) line, because hmmsearch refuses --cut_ga otherwise: CFG019. A database that is
    not yet readable is checked again by the search itself (workflow/scripts/extensions/run_hmm_profile.py).
    """
    value = self.module("functional_annotation")["hmm_gathering_cutoff"]
    if not isinstance(value, bool):
        raise ConfigError(
            f"modules.functional_annotation.hmm_gathering_cutoff must be true or false (got {value!r})",
            code="CFG006",
        )
    if value:
        script = Path(self.script("extensions/run_hmm_profile.py"))
        spec = importlib.util.spec_from_file_location("run_hmm_profile", script)
        helper = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(helper)
        for profile in profiles:
            if Path(profile).is_file():
                try:
                    helper.require_gathering_cutoffs(profile)
                except ValueError as exc:
                    raise ConfigError(str(exc).removeprefix("[CFG019] "), code="CFG019") from exc
    return value
