"""Configuration hooks owned by the viral_abundance module."""

from control.config import (
    ABUNDANCE_FILES,
    DEFAULT_ABUNDANCE_COPIES,
    ConfigError,
    abundance_default,
    abundance_file,
    abundance_policies,
    default_abundance_file,
)


def viral_abundance_policies(self):
    """Policies the enabled viral_abundance module computes; breadth_filtered is always one."""
    return abundance_policies(self.module("viral_abundance"))


def viral_abundance_default(self):
    """The policy consumers read when they name none; it must be one the module computes."""
    return abundance_default(self.module("viral_abundance"))


def viral_abundance(self, metric, policy=None):
    """The only way a consumer finds an abundance matrix; policy None means default_policy."""
    if not self.enabled("viral_abundance"):
        raise ConfigError("viral_abundance is not enabled; provide the matrix explicitly", code="CFG015")
    return self.result(
        "viral_abundance", *abundance_file(self.module("viral_abundance"), metric, policy).split("/")
    )


def viral_abundance_copies(self):
    """Products of the default policy copied to the unprefixed names (B4-D5)."""
    return DEFAULT_ABUNDANCE_COPIES


def viral_abundance_copy(self, metric):
    """The unprefixed copy of a default-policy product (B4-D5); consumers read viral_abundance()."""
    if not self.enabled("viral_abundance"):
        raise ConfigError("viral_abundance is not enabled", code="CFG015")
    return self.result("viral_abundance", default_abundance_file(self.module("viral_abundance"), metric))


def viral_coverm_pattern(self, metric):
    """Rule-output pattern with a {policy} wildcard for the optional CoverM policies."""
    return self.result("viral_abundance", "coverm_{policy}", ABUNDANCE_FILES["primary"][metric])
