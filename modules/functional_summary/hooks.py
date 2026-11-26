"""Bind saved typed products for the functional summary."""

from control.config import ConfigError
from control.module_hooks import load_hooks
from control.product_bindings import retained_bundle_member, select_bundle_for_member
from control.retained_feature_inputs import bind_retained_product

GENES = "gene_annotations@1"
ABUNDANCE = "abundance_set@1"


def functional_gene_inputs(self, role):
    """Select a saved product explicitly binding this unchanged legacy input."""
    candidates = [item for item in self.products(GENES) if item.origin == "imported"]
    adapter = load_hooks(self.repo / "modules/functional_summary/scripts/input_checks.py")
    matches = []
    try:
        for product in candidates:
            if set(product.files) != {"table", "status"}:
                raise ValueError(f"{product.name}: expected gene table and status roles")
            artifact = adapter.retained_reference(product.files["status"], role)
            if artifact is not None:
                matches.append((product.name, artifact))
        if len(matches) > 1:
            names = ", ".join(name for name, _ in matches)
            raise ValueError(f"More than one gene annotation product supplies {role}: {names}")
        if matches:
            name, (path, digest) = matches[0]
            product = self.product(GENES, name=name)
            return {
                "files": dict(product.files),
                "role": role,
                "artifact": self.data_path(str(path)),
                "sha256": digest,
            }
    except (OSError, ValueError) as exc:
        raise ConfigError(str(exc), code="CFG006") from exc
    binding = bind_retained_product(self, GENES, role, (role,), optional=True)
    if binding is None:
        return None
    artifact = binding.files[role]
    if role == "mge_annotations":
        historical = getattr(self, "dramv_native", lambda: None)()
        if historical is not None and self.dramv_annotations() != artifact:
            # The configured historical input keeps precedence over a native declaration.
            return None
    return {
        "files": {"table": binding.table, "status": binding.status},
        "role": role,
        "artifact": artifact,
        "origin": "this_run",
    }


def annotation_projection_requested(self):
    """Request the compatibility annotation only when a consumer needs its default view."""
    if not self.enabled("functional_summary"):
        return False
    settings = self.module("functional_summary")["kegg"]
    return (
        settings["enabled"] and not settings["master"] and self.functional_gene_inputs("kegg_master") is None
    )


def functional_abundance_inputs(self):
    """Bind one coherent set of the run's one source (CTX.abundance_source), retaining the existing
    default member selection of viral_abundance."""
    providers = self.products(ABUNDANCE)
    if not providers:
        return None
    try:
        previous = retained_bundle_member(self, ABUNDANCE, "tpm", providers)
        _, files = select_bundle_for_member(self, ABUNDANCE, "tpm", previous)
    except ConfigError:
        raise
    except (KeyError, OSError, TypeError, ValueError) as exc:
        raise ConfigError(str(exc), code="CFG022") from exc
    return files


def kegg_abundance_matrices(self, settings):
    """(TPM, counts) named by ``kegg.tpm`` and ``kegg.counts``, else None: the run's abundance set.

    ``extend`` binds the reused viral_abundance set there. Both or neither; the two must be of one
    policy, and when result_summary reads an abundance set they must be its TPM and counts (one
    abundance set per run)."""
    from pathlib import Path

    from lib.abundance_bundle import check_external_policies

    tpm, counts = settings.get("tpm"), settings.get("counts")
    if bool(tpm) != bool(counts):
        raise ValueError(
            "functional_summary.kegg.tpm and kegg.counts must be supplied together (one abundance set)"
        )
    if not tpm:
        return None
    paths = {"tpm": self.data_path(tpm), "counts": self.data_path(counts)}
    check_external_policies(paths)
    if self.enabled("result_summary"):
        summary = self.summary_abundance(self.module("result_summary")["imports"])
        if summary and any(
            Path(summary[metric]).resolve() != Path(paths[metric]).resolve() for metric in paths
        ):
            raise ValueError(
                f"functional_summary.kegg.tpm and kegg.counts ({paths['tpm']}, {paths['counts']}) are "
                f"not the TPM and counts result_summary reads ({summary['tpm']}, {summary['counts']}): "
                "one run reads one abundance set"
            )
    return paths["tpm"], paths["counts"]


def functional_validation_files(self, bindings, branch):
    binding = bindings[branch]
    gene, abundance = binding["gene"], binding["abundance"]
    paths = [*gene["files"].values(), gene["artifact"]] if gene else []
    return list(dict.fromkeys([*paths, *(abundance or {}).values()]))
