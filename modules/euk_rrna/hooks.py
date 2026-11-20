"""Context hooks for the module’s rule inputs."""


def euk_chunk_ids(self, count):
    """Fixed chunk identifiers of the SILVA search; the number comes from the module settings."""
    if type(count) is not int or count < 1:
        raise ValueError("euk_rrna.silva_chunks must be a positive integer")
    return [f"{index:04d}" for index in range(count)]


def euk_lca_settings(self, settings):
    """Validated LCA thresholds."""
    fraction = settings["lca_bitscore_fraction"]
    coverage = settings["lca_min_query_coverage"]
    if type(fraction) not in (int, float) or not 0 < fraction <= 1:
        raise ValueError("euk_rrna.lca_bitscore_fraction must be a number in (0, 1]")
    if type(coverage) not in (int, float) or not 0 <= coverage <= 1:
        raise ValueError("euk_rrna.lca_min_query_coverage must be a number in [0, 1]")
    return fraction, coverage
