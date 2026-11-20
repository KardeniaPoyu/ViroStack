"""Configuration hooks owned by viral_catalog."""

from pathlib import Path
from control.config import ConfigError, imported_membership_error


def _config_notice(self):
    catalog = self._modules["viral_catalog"]
    if (
        catalog["enabled"]
        and catalog["parameters"].get("anicalc_script")
        and catalog["parameters"].get("ani_method") == "unique_columns"
    ):
        # Owner decision B4-D16 (10): a warning, not an error; the rule neither reads nor snapshots it.
        self.notices.append(
            "WARNING: modules.viral_catalog.parameters.anicalc_script is set, but ani_method is "
            "unique_columns: the script is ignored (it runs only with ani_method: checkv_anicalc)."
        )


def imported_membership(self, members, clusters):
    """CFG021 when imported clusters and members break the vOTU membership rules (audit V54).

    Checked once both files exist; the summary applies the same rules when it reads them. The summary
    reads a member by `joint_id` and its sample from `sample_id` (or `sample`): a manifest with other
    column names (an import layout may name its own) is refused here too, not left to fail in the
    summary job or to count no source sample.
    """
    if not (Path(members).is_file() and Path(clusters).is_file()):
        return
    message = imported_membership_error(members, clusters)
    if message:
        raise ConfigError(message, code="CFG021")


def catalog(self):
    if self.enabled("viral_catalog"):
        return self.result("viral_catalog", "representatives.fna")
    path = self._inputs.get("viral_catalog")
    if not path:
        raise ConfigError("Provide inputs.viral_catalog or enable viral_catalog", code="CFG015")
    return self.data_path(path)
