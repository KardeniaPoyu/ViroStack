"""Configuration hooks owned by the mag_catalog module."""

from control.config import ConfigError


def mags(self):
    if self.enabled("mag_catalog"):
        return self.result("mag_catalog", "genomes")
    path = self._inputs.get("mags")
    if not path:
        raise ConfigError("Provide inputs.mags or enable mag_catalog", code="CFG015")
    return self.data_path(path)


def drep_quality_filters(self):
    """The mag_catalog.dereplication values set explicitly; null keeps mag_quality's threshold.

    They become dRep's -comp/-con (workflow/rules/mag.smk). dRep 3.7.1 skips a filter of 0
    (``if min_comp != False``), so 0 would mean no filter at all, not 0% contamination: CFG018.
    """
    explicit = {}
    for name, value in (self.module("mag_catalog").get("dereplication") or {}).items():
        if value is None:
            continue
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not 0 <= value <= 100:
            raise ConfigError(
                f"modules.mag_catalog.dereplication.{name} must be a percentage above 0 and at most 100, "
                f"or null to use mag_quality's threshold (got {value!r})",
                code="CFG006",
            )
        if value == 0:
            flag = "-comp" if name == "min_completeness" else "-con"
            raise ConfigError(
                f"modules.mag_catalog.dereplication.{name} is 0: dRep skips a {flag} of 0 and keeps every "
                "genome, so 0 is refused",
                code="CFG018",
            )
        explicit[name] = value
    return explicit


def mag_external_genomes(self, module):
    """Genome directory given to a MAG stage that has no enabled upstream module."""
    configured = self.module(module).get("genomes") or self.config.get("inputs", {}).get("mags")
    if not configured:
        raise ValueError(f"modules.{module}: provide genomes or enable the required upstream module")
    return self.data_path(configured)
