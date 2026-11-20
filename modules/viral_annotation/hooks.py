"""Configuration hooks owned by the viral_annotation module."""

import shlex

from control.config import ConfigError


def dramv_native(self):
    """DRAM-v table before flag correction: one explicit import, else the enabled producer, else None.

    An import counts only where something reads it: its module is enabled and, for a key that belongs
    to one feature of the module, that feature is on (functional_summary.mge.enabled,
    result_summary.extensions.amg_context). A path left under a disabled feature takes no part in
    the choice; otherwise it would replace the run's own DRAM-v for every consumer (audit V49).
    """
    keys = (
        ("amg_evidence", None, ("annotations",)),
        ("result_summary", None, ("imports", "dramv")),
        ("result_summary", ("extensions", "amg_context"), ("extensions", "dramv_annotations")),
        ("functional_summary", ("mge", "enabled"), ("mge", "annotations")),
        ("contamination_flags", None, ("dramv_annotations",)),
    )
    imported = set()
    for module, feature, path in keys:
        if not self.enabled(module):
            continue
        if feature and not self.module(module)[feature[0]][feature[1]]:
            continue
        value = self.module(module)
        for key in path:
            value = value.get(key) if isinstance(value, dict) else None
        if value:
            imported.add(self.data_path(value))
    if len(imported) > 1:
        raise ConfigError("DRAM-v annotation imports name different files; supply one table", code="CFG016")
    if imported:
        return imported.pop()
    if self.enabled("viral_annotation") and self.module("viral_annotation")["tools"]["dramv"]:
        return self.result("viral_annotation", "dramv", "native.tsv")
    return None


def dramv_annotations(self):
    """Flag-corrected DRAM-v annotations: the only DRAM-v table downstream rules may read."""
    native = self.dramv_native()
    if native is None:
        raise ConfigError(
            "Select DRAM-v in viral_annotation or import one DRAM-v annotation table", code="CFG016"
        )
    if native == self.result("viral_annotation", "dramv", "native.tsv"):
        return self.result("viral_annotation", "dramv", "annotations.tsv")
    return self.work("dramv_import", "annotations.tsv")


def annotation_projection_input(self, tool):
    """Select the same table an existing summary would read from this producer."""
    if tool == "dramv":
        return self.dramv_annotations()
    filename = "taxonomy.tsv" if tool == "genomad" else "native.tsv"
    return self.result("viral_annotation", tool, filename)


def annotation_projection_status(self, tool):
    """Bind the producer's status only when its own evidence was selected."""
    if tool == "dramv" and self.dramv_native() != self.result("viral_annotation", "dramv", "native.tsv"):
        return []
    return [self.result("viral_annotation", tool, "status.json")]


def annotation_projection_options(self, tool):
    """Carry the original source status and current comparison settings into the projection."""
    args = []
    if producer := annotation_projection_status(self, tool):
        args.extend(("--source-status", producer[0]))
    if tool == "imgvr":
        settings = self.module("result_summary")["extensions"]
        args.extend(
            (
                "--identity",
                str(settings["imgvr_identity_percent"]),
                "--coverage",
                str(settings["imgvr_query_coverage_percent"]),
            )
        )
    return shlex.join(args)


def _has_dramv(record: dict) -> bool:
    return any(
        item["module"] == "viral_annotation" and item["product"] == "dramv" for item in record["entries"]
    )


has_dramv = _has_dramv


def _validate_reuse(self):
    if _has_dramv(self.reuse):
        self.dramv_native()
