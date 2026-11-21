"""Helpers shared by the rule files; rules stay in their own files.

Snakemake includes every rule file into one namespace, so a helper defined here can be
called from any rule file. Helpers read settings and resolve paths only; they never run tools.
"""

# shared


def abundance_projection_inputs(wildcards):
    catalog, binding, metadata = _abundance_projections[wildcards.projection]
    return [
        *([catalog.manifest] if catalog.manifest else []),
        *binding["files"].values(),
        *([binding["status"]] if binding.get("status") else []),
        *binding.get("markers", {}).values(),
        *([metadata] if metadata else []),
    ]


def abundance_projection_arguments(wildcards):
    catalog, _, metadata = _abundance_projections[wildcards.projection]
    fields = {"--catalog-manifest": catalog.manifest, "--metadata": metadata}
    return shlex.join([item for flag, value in fields.items() if value for item in (flag, value)])


def selected_outputs(selection):
    """Outputs of the rules whose condition is true, to append to CTX.targets after the blocks.

    A selected rule that is not defined is an error, so a misspelt name cannot drop a target.
    Registering targets after an `if` block (not inside it, below the rule) also keeps the
    files formattable: snakefmt 2.1 cannot parse a rule followed by a statement inside a
    nested block when a sibling block also holds a rule.
    """
    return [path for name, selected in selection.items() if selected for path in getattr(rules, name).output]


_abundance_projections = {}
_default_abundance_projection = None
_default_annotation_projection = None


def register_abundance_projection(path, catalog, binding, metadata):
    """Register a typed long table and keep its actual output path."""
    relative = str(Path(path).relative_to(CTX.run))
    spec = (catalog, binding, metadata)
    if _abundance_projections.setdefault(relative, spec) != spec:
        raise ValueError(f"Conflicting abundance projections for {path}")
    return path
