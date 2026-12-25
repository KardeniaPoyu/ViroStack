"""Names of features for sentences and figures, and counts summed by taxon."""

from __future__ import annotations

import pandas as pd

import community as c

LONG = 24  # an id of more letters (a hash, a sequence) is cut; the longest names of taxa have a space or are shorter
# Words that databases write where there is no name; every family would have an "uncultured" of its own
NAMELESS = r"(?i)^(?:uncultured|unclassified|unidentified|unassigned|unknown|incertae|ambiguous)|metagenome"
RANKS_ZH = {
    "domain": "域",
    "kingdom": "界",
    "phylum": "门",
    "class": "纲",
    "order": "目",
    "family": "科",
    "genus": "属",
}


def short(feature: str) -> str:
    whole = len(feature) <= LONG or any(letter.isspace() for letter in feature)
    return feature if whole else f"{feature[: LONG // 2]}…"


def _known(feature: str, taxonomy: pd.DataFrame | None) -> list[tuple[str, str]]:
    """[(rank, name)] from the highest rank down, as far as there are names. Databases write only the second
    word of a species, which says nothing without the genus."""
    if taxonomy is None or feature not in taxonomy.index:
        return []
    known = [(str(rank), name) for rank, name in taxonomy.loc[feature].items() if name not in c.MISSING]
    by_rank = {rank.lower(): name for rank, name in known}
    rank, name = known[-1] if known else ("", "")
    genus = by_rank.get("genus")
    if rank.lower() == "species" and genus and not name.lower().startswith(genus.lower()):
        known[-1] = rank, f"{genus} {name}"
    return known


def called(feature: str, taxonomy: pd.DataFrame | None = None) -> str:
    """``Bacillus (OTU012)`` for a figure: the most precise name the taxonomy table has, and the id."""
    known = _known(feature, taxonomy)
    if known and known[-1][1] != feature:
        return f"{known[-1][1]} ({short(feature)})"
    return short(feature)


def described(feature: str, taxonomy: pd.DataFrame | None = None) -> tuple[str, str]:
    """For a sentence, in Chinese and English: ``OTU012（Firmicutes 门 Bacillus 属）``.

    The id comes first, because this is one feature of the genus and not the genus, and the phylum tells
    where a name like iii1-15 belongs.
    """
    known = _known(feature, taxonomy)
    if not known or known[-1][1] == feature:
        return short(feature), short(feature)
    named = [pair for pair in known[:-1] if pair[0].lower() == "phylum"] + known[-1:]
    zh = " ".join(f"{name} {RANKS_ZH.get(rank.lower(), '')}".strip() for rank, name in named)
    en = ", ".join(name if rank.lower() == "species" else f"{rank} {name}" for rank, name in named)
    return f"{short(feature)}（{zh}）", f"{short(feature)} ({en})"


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
