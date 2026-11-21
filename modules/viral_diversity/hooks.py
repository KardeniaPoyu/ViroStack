"""Resolve diversity settings and bind one typed abundance source."""

from control.config import ConfigError
from control.product_bindings import select_bundle_for_member
from lib.feature_products import name_ok

ABUNDANCE_KIND = "abundance_set@1"
NATIVE_POLICIES = ("breadth_filtered", "primary", "strict")
NATIVE_SOURCE = "viral_abundance"


def _qualified_product(value):
    if not isinstance(value, str):
        return False
    parts = value.split(".")
    return len(parts) == 2 and all(name_ok(part) for part in parts)


def diversity_settings(self, settings):
    """Validated copy of the module settings; explicit values only, no defaults here."""
    policy = settings["policy"]
    axes = settings["pcoa_axes"]
    permutations = settings["accumulation_permutations"]
    seed = settings["accumulation_seed"]
    thresholds = settings["core_prevalence_thresholds"]
    if policy not in ("default", *NATIVE_POLICIES) and not _qualified_product(policy):
        raise ValueError(
            "viral_diversity.policy must be default, breadth_filtered, primary or strict, "
            "or a qualified abundance product name"
        )
    if type(axes) is not int or axes < 1:
        raise ValueError("viral_diversity.pcoa_axes must be a positive integer")
    if type(permutations) is not int or permutations < 1:
        raise ValueError("viral_diversity.accumulation_permutations must be a positive integer")
    if type(seed) is not int or seed < 0:
        raise ValueError("viral_diversity.accumulation_seed must be a non-negative integer")
    valid = isinstance(thresholds, list) and thresholds and len(set(thresholds)) == len(thresholds)
    if not valid or any(type(t) not in (int, float) or not 0 < t <= 1 for t in thresholds):
        raise ValueError("viral_diversity.core_prevalence_thresholds must be distinct numbers in (0, 1]")
    return policy, axes, permutations, seed, ",".join(str(t) for t in thresholds)


def diversity_abundance(self, settings, policy):
    """Select one whole abundance set and retain the path and label of existing native runs."""
    name = policy if _qualified_product(policy) else None
    if settings["abundance"]:
        if name:
            raise ConfigError(
                "viral_diversity: select a qualified product or set the legacy abundance matrix, one at a time",
                code="CFG006",
            )
        return self.data_path(settings["abundance"]), "explicit", {}
    # The run's one abundance source (CTX.abundance_source); the policy chooses within it.
    source, providers = self.abundance_source()
    if not providers:
        raise ConfigError(
            "viral_diversity requires viral_abundance or an explicit abundance source "
            "(abundance_set@1 or an archival matrix)",
            code="CFG015",
        )

    previous = None
    if policy in NATIVE_POLICIES and source != NATIVE_SOURCE:
        raise ConfigError(
            f"viral_diversity.policy {policy} selects a viral_abundance policy, but this run reads the "
            f"abundance set {source}; one run reads one abundance set",
            code="CFG023",
        )
    if not name and source == NATIVE_SOURCE:
        chosen = self.viral_abundance_default() if policy == "default" else policy
        previous = self.viral_abundance("tpm", chosen)
    try:
        product, files = select_bundle_for_member(self, ABUNDANCE_KIND, "tpm", previous, name=name)
    except ConfigError:
        raise
    except (KeyError, OSError, TypeError, ValueError) as exc:
        raise ConfigError(str(exc), code="CFG022") from exc

    owner, _, key = product.name.partition(".")
    recorded = "explicit"
    if product.origin == "this_run" and owner == NATIVE_SOURCE:
        if key == "default":
            recorded = self.viral_abundance_default()
        elif key in NATIVE_POLICIES:
            recorded = key
    return files["tpm"], recorded, files
