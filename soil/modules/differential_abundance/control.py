"""A positive control in the user's own table: differences of known size are made, and it is counted how many
come back out.

"Nothing found" can mean that the groups are alike or that these data could not have shown a difference. The
counts of some features without a sign of one are thinned at random in one group (Gerard 2020, BMC
Bioinformatics 21:206); depth, zeros, blocks and the variation between samples stay as they are.
benchmark.py compares the share that comes back with the share of true differences that is found.
"""

import numpy as np
import pandas as pd

FOLDS = (4, 8)
SHARE = 0.05  # of the tested features are changed at a time; more would make the others easier to find
TRIES = 100  # wanted for every fold; a share of 50% is then known to about 5 points
TRIES_EACH = 40  # and for every fold in every comparison
INSTANCES = 32  # draws of ALDEx2, as in benchmark.py


def tables_needed(features, groups):
    """How many changed tables that takes: a change in one group shows in the comparisons with that group."""
    each = max(2, round(SHARE * features)) / len(FOLDS)
    return int(np.clip(np.ceil(max(TRIES / each, TRIES_EACH * groups / 2 / each)), 2, 60))


def plant(counts, labels, quiet, rng, first=0):
    """(changed table, what was changed): FEATURE has FOLD times more (sign 1) or less (-1) in GROUP.

    Thinning makes a feature rarer, and rarer features are harder to test. So the feature to thin is one that
    is more abundant to begin with: afterwards it is as abundant, on average, as a tested feature drawn at
    random.
    """
    number = min(len(quiet), max(2, round(SHARE * len(counts))))
    names, labels = list(dict.fromkeys(labels)), np.asarray(labels)
    mean, free = counts.mean(axis=1), counts.loc[list(quiet)].mean(axis=1)
    table, rows = counts.copy(), []
    for i, model in enumerate(rng.choice(len(counts), number, replace=False)):
        fold = FOLDS[(first + i) % len(FOLDS)]  # tables that start with different folds even them out
        group, sign = names[rng.integers(len(names))], int(rng.choice([-1, 1]))
        fewer = labels == group if sign < 0 else labels != group
        left = np.where(fewer, 1 / fold, 1.0).mean()
        feature = (np.log(free) - np.log(mean.iloc[model] / left)).abs().idxmin()
        free = free.drop(feature)
        values = table.loc[feature].to_numpy().copy()
        values[fewer] = rng.binomial(values[fewer].astype(int), 1 / fold)
        if values.any():  # a feature without a single read left cannot be fitted; as it is, it is not found
            table.loc[feature] = values
        rows.append((feature, fold, group, sign))
    empty = table.sum() == 0
    table.loc[:, empty] = counts.loc[:, empty]
    return table, pd.DataFrame(rows, columns=["feature", "fold", "group", "sign"])


def score(results, planted, pairs, both, alpha):
    """Per comparison and fold: differences made, and how many both methods, LinDA and ALDEx2 found."""
    rows = []
    for result, made in zip(results, planted):
        for a, b in pairs:
            part = result[(result["numerator"] == a) & (result["denominator"] == b)].set_index("feature")
            mine = made[made["group"].isin([a, b])]
            found = part.loc[mine["feature"]]
            wanted = np.where(mine["group"] == a, mine["sign"], -mine["sign"])
            linda = (np.sign(found["linda_log2fc"]) == wanted) & (found["linda_q"] <= alpha)
            aldex = (np.sign(found["aldex2_log2fc"]) == wanted) & (found["aldex2_q"] <= alpha)
            rows.append(
                pd.DataFrame(
                    {
                        "numerator": a,
                        "denominator": b,
                        "fold": mine["fold"].to_numpy(),
                        "made": 1,
                        "found_both": (linda & (found["support"] == both)).to_numpy(),
                        "found_linda": linda.to_numpy(),
                        "found_aldex2": aldex.to_numpy(),
                    }
                )
            )
    return pd.concat(rows).groupby(["numerator", "denominator", "fold"], sort=False).sum().reset_index()
