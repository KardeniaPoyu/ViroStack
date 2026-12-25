"""Names of features for sentences and figures, and counts summed by taxon."""

from __future__ import annotations

import pandas as pd

import community as c

LONG = 16  # an id of more letters (a hash, a sequence) is cut
# Words that databases write where there is no name; every family would have an "uncultured" of its own
NAMELESS = r"(?i)^(?:uncultured|unclassified|unidentified|unassigned|unknown|incertae|ambiguous)|metagenome"


def called(feature: str, taxonomy: pd.DataFrame | None = None) -> str:
    """``Bacillus (OTU012)``: the most precise name the taxonomy table has, and the id."""
    short = feature if len(feature) <= LONG else f"{feature[: LONG - 4]}…"
    if taxonomy is not None and feature in taxonomy.index:
        known = [name for name in taxonomy.loc[feature] if name not in c.MISSING]
        if known and known[-1] != feature:
            return f"{known[-1]} ({short})"
    return short


def at_rank(counts: pd.DataFrame, taxonomy: pd.DataFrame, rank: str) -> pd.DataFrame:
    """``counts`` summed by the taxa of one rank; the taxonomy's columns go from the highest rank down.

    What has no name at this rank stays with its lowest known taxon, as ``unclassified Acidobacteriaceae``.
    Taxa of one name in two lineages stay two, and carry the name of the taxon above them.
    """
    if rank not in taxonomy.columns:
        raise c.TableError(f"taxonomy table has no rank {rank!r}; it has: {', '.join(taxonomy.columns)}")
    absent = counts.index.difference(taxonomy.index)
    if len(absent):
        raise c.TableError(f"taxonomy table has no row for {len(absent)} features, first {absent[0]!r}")
    known = taxonomy.loc[counts.index, :rank]
    known = known.where(~known.isin(c.MISSING) & ~known.apply(lambda column: column.str.contains(NAMELESS)))
    lineages = pd.Series(list(known.fillna("").itertuples(index=False, name=None)), index=counts.index)
    names, above = {}, {}
    for lineage in dict.fromkeys(lineages):
        parts = [name for name in lineage if name]
        named = bool(lineage[-1])
        names[lineage] = parts[-1] if named else f"unclassified {parts[-1]}" if parts else "Unclassified"
        above[lineage] = parts[-2] if len(parts) > 1 else "no lineage"
    shown = pd.Series(names)
    twice = set(shown[shown.duplicated(keep=False)])
    taxa = [f"{names[x]} ({above[x]})" if names[x] in twice else names[x] for x in lineages]
    return counts.groupby(pd.Index(taxa, name=counts.index.name), sort=False).sum()
