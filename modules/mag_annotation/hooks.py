"""Configuration hooks owned by mag_annotation."""

from control.config import ConfigError


ANNOTATED_SETS = ("hq_marker_candidate", "all_representatives")


def _config_validate(self):
    annotated = self._modules["mag_annotation"]["parameters"].get("annotated_set")
    if annotated not in ANNOTATED_SETS:
        raise ConfigError(
            f"modules.mag_annotation.annotated_set must be one of {', '.join(ANNOTATED_SETS)} "
            f"(got {annotated!r})",
            code="CFG006",
        )
