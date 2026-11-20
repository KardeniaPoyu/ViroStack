"""Keep the PhaBOX selector and its registered resource names together."""

from pathlib import Path

from control.config import ConfigError
from control.modules import describe


def _check_selection(context):
    if (
        context.enabled("phabox")
        and "viral_annotation" in context.config["modules"]
        and context.enabled("viral_annotation")
        and context.module("viral_annotation")["tools"]["phabox"]
    ):
        raise ConfigError(
            "Select one PhaBOX source: modules.phabox.enabled or "
            "modules.viral_annotation.parameters.tools.phabox",
            code="CFG006",
        )


def phabox_saved_settings(self):
    """Read the saved-table settings after checking the historical selector."""
    _check_selection(self)
    return self.module("phabox")


def phabox_legacy_bindings(self):
    """Provide the existing environment and database names to the shared job."""
    _check_selection(self)
    mapping = describe(Path(__file__).resolve().parent)["rule_mappings"]["viral_annotation"]
    return {
        "environment": mapping["_annotation_envs"]["phabox"],
        "database": mapping["_annotation_database_names"]["phabox"],
    }
