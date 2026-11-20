"""Describe the selected PhaBOX source."""


def paragraph(settings, names, run, source_run=None):
    if settings.get("source") == "native":
        return "Native PhaBOX columns were projected onto the selected catalog in its existing order."
    return "Saved PhaBOX columns were projected onto the selected catalog in its existing order."
