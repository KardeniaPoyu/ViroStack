"""Selection, dispersal or chance: beta-NTI with RCbray, a stochasticity ratio and the neutral model."""

import sys
from itertools import combinations
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]), str(HERE)]
import assembly_words as words  # noqa: E402
import community as c  # noqa: E402
import nulls as n  # noqa: E402
import phylo  # noqa: E402
from community import design  # noqa: E402
from community.level import level  # noqa: E402
from community.text import both as text  # noqa: E402

QUESTION = {
    "zh": "样品之间的差异主要来自环境选择、扩散，还是随机漂变？",
    "en": "Do differences between samples come from selection, dispersal or chance?",
}
PROCESSES = words.PROCESSES
UNKNOWN = "undetermined"
ALL = words.ALL
SIGNAL_FEATURES = 1000
TREE_SHARE = 0.8
FEW_PAIRS, AT_LIMIT, percent = words.FEW_PAIRS, words.AT_LIMIT, words.percent
NULLS = words.NULLS


def merge_repeats(counts, labels, blocks):
    """Samples of one group in one block are repeats: add their counts to one unit."""
    keys = [f"{g}|{b}" for g, b in zip(labels, blocks)]
    order = list(dict.fromkeys(keys))
    if len(order) == len(keys):
        return counts
    return counts.T.groupby(np.array(keys)).sum().T[order]


def classify(nti, rc):
    """The five processes of Stegen et al. 2013; selection is judged first."""
    return np.select(
        [~np.isfinite(nti), nti > 2, nti < -2, rc > 0.95, rc < -0.95],
        [UNKNOWN, *list(PROCESSES)[:4]],
        "undominated",
    )


def square(values, size):
    """Values in pair order as a symmetric matrix with an empty diagonal."""
    result = np.full((size, size), np.nan, dtype=object if values.dtype.kind in "UO" else float)
    result[np.triu_indices(size, 1)] = values
    result.T[np.triu_indices(size, 1)] = values
    return result


def pairs_of(matrix, members):
    block = matrix[np.ix_(members, members)]
    return block[np.triu_indices(len(members), 1)]


def abundance_classes(table, classes=5):
    """Features cut into equal classes by mean abundance."""
    order = np.argsort(np.argsort(-table.sum(axis=1), kind="stable"), kind="stable")
    return order * classes // len(table)


def null_model(table, tree, tips, settings, kind, stream):
    """Per pair of columns: turnover, NTI, RC, process and the three parts of the stochasticity ratio."""
    times = settings["randomizations"]
    rng = np.random.default_rng([settings["seed"], stream])
    depth, size = int(table[:, 0].sum()), table.shape[1]
    observed = n.shared(table)
    null = n.null_shared(table, times, rng, swap=kind == "stricter")
    value, low, high = n.stochasticity(observed, null, depth)
    result = {
        "bray": 1 - observed / depth,
        "rc_bray": n.raup_crick(observed, null),
        "ratio": value,
        "ratio_if_determined": low,
        "ratio_of_null": high,
        "expected": (null / (2 * depth - null)).mean(axis=0),
    }
    if tree is not None:
        part = table[tips] / table[tips].sum(axis=0)
        inside = part.sum(axis=1) > 0
        strata = np.where(inside, 0, -1)  # features this pool does not hold only trade among themselves
        if kind == "stricter":
            strata[inside] = abundance_classes(part[inside])
        turnover, nti = phylo.nti(tree, part, times, rng, strata)
        pick = np.triu_indices(size, 1)
        result["beta_mntd"], result["beta_nti"] = turnover[pick], nti[pick]
        result["process"] = classify(result["beta_nti"], result["rc_bray"])
    return result


def unlike_and_alike(parts, members):
    """Shares of a group's pairs that are clearly less, and clearly more, alike than the null communities."""
    own = pairs_of(square(parts["rc_bray"], parts["size"]), members)
    return np.array([(own > 0.95).mean(), (own < -0.95).mean()])


def by_chance(table, groups, settings, tables=5):
    """``unlike_and_alike`` of every group when the samples are null communities themselves, mean of ``tables``.

    It is not the 2.5% on each side that one may expect. A pool known from a few shallow samples holds many
    features seen once, which the next null spreads over the samples: 10 of 88 published soils give 36% less
    alike. Where most samples hold the common features the next null loses some of them: up to 77% more alike.
    The numbers are low rather than high: communities drawn at random hold one to two times as many such pairs.
    """
    rng = np.random.default_rng([settings["seed"], 98])
    few = {**settings, "randomizations": min(settings["randomizations"], 199)}
    found = []
    for k in range(tables):
        fake = null_model(n.null_table(table, rng), None, None, few, "main", 100 + k)
        found.append([unlike_and_alike({**fake, "size": table.shape[1]}, m) for m in groups])
    return np.mean(found, axis=0)


def ratio_with_range(parts, members):
    matrices = [square(parts[k], parts["size"]) for k in ("ratio", "ratio_if_determined", "ratio_of_null")]

    def index(chosen):
        return n.normalised(*[pairs_of(m, members[chosen]) for m in matrices])

    value, low, high = n.jackknife(index, len(members))
    return value, max(low, 0.0) if np.isfinite(low) else low, min(high, 1.0) if np.isfinite(high) else high


def process_shares(parts, members, others=None):
    """Share of every process among the pairs of one group, or between two groups, with its range."""
    matrix = square(parts["process"], parts["size"])
    rows = []
    for process in PROCESSES:

        def share(chosen, process=process):
            if others is None:
                own = pairs_of(matrix, members[chosen])
            else:
                both = np.concatenate([members, others])[chosen]
                own = matrix[np.ix_(both[np.isin(both, members)], both[np.isin(both, others)])].ravel()
            known = own[own != UNKNOWN]
            return float((known == process).mean()) if len(known) else np.nan

        value, low, high = n.jackknife(share, len(members) + (0 if others is None else len(others)))
        rows.append(
            {"process": process, "share": value, "low": np.maximum(low, 0), "high": np.minimum(high, 1)}
        )
    return rows


def mixed(labels, blocks):
    """Does any block hold several groups, so that labels can be reshuffled inside it?"""
    labels, blocks = np.asarray(labels), np.asarray(blocks)
    return any(len(set(labels[blocks == b])) > 1 for b in set(blocks))


def permutations(labels, blocks, times, rng):
    """Labels reshuffled within blocks; without usable blocks, among all samples."""
    labels = np.asarray(labels)
    where = blocks if mixed(labels, blocks) else np.zeros(len(labels), int)
    places = [np.flatnonzero(where == b) for b in dict.fromkeys(where)]
    result = np.empty((times, len(labels)), dtype=labels.dtype)
    for t in range(times):
        for rows in places:
            result[t, rows] = labels[rng.permutation(rows)]
    return result


def measures_of(parts):
    """The numbers of a set of samples that groups are compared by."""
    size = parts["size"]
    ratio = [square(parts[k], size) for k in ("ratio", "ratio_if_determined", "ratio_of_null")]
    measures = {"stochasticity ratio": lambda m: n.normalised(*[pairs_of(x, m) for x in ratio])}
    if "beta_nti" in parts:
        nti = square(parts["beta_nti"], size)

        def mean_nti(members):
            own = pairs_of(nti, members)
            return np.nanmean(own) if np.isfinite(own).any() else np.nan

        measures["mean beta-NTI"] = mean_nti
    return measures


def holds_alone(one, two, sign):
    """Is there the same difference when each group is its own pool? (value of one, of two, p, yes or no)

    With all samples as the pool, two groups of different dominant features differ in these numbers although
    their samples vary in just the same way. ``one`` and ``two`` are (measure, samples) of the groups' own pools.
    """
    (value_1, error_1), (value_2, error_2) = (n.jackknife_error(*x) for x in (one, two))
    p = n.welch(value_1, error_1, one[1], value_2, error_2, two[1])
    return value_1, value_2, p, bool(p <= 0.05 and np.sign(value_1 - value_2) == sign)


TOO_FEW_WAYS, NO_VALUE = "too few ways to reshuffle", "no value for a group"


def compare(parts, labels, blocks, names, settings, pools=None):
    """Are two groups' within-group values further apart than after reshuffling the samples?

    ``pools`` holds the same parts for every group with only its own samples as the pool.
    """
    rng = np.random.default_rng([settings["seed"], 99])
    measures = measures_of(parts)
    alone = {g: (measures_of(pools[g]), pools[g]["size"]) if pools else ({}, 0) for g in names}
    rows = []
    labels = np.asarray(labels)
    for a, b in combinations(names, 2):
        both = np.flatnonzero((labels == a) | (labels == b))
        draws = permutations(labels[both], blocks[both], settings["randomizations"], rng)
        distinct = len({tuple(d) for d in draws})
        for measure, function in measures.items():
            # Samples that share almost nothing leave the ratio no room between chance and full determinism.
            # Such a group cannot be told from chance, which is 1; one among the reshuffled must not stop the test.
            empty = 1.0 if measure == "stochasticity ratio" else np.nan
            one, two = function(np.flatnonzero(labels == a)), function(np.flatnonzero(labels == b))
            null = np.array([[function(both[d == g]) for g in (a, b)] for d in draws])
            null = np.subtract(*np.where(np.isnan(null), empty, null).T)
            why = "" if np.isfinite(null).all() and np.isfinite(one - two) else NO_VALUE
            why = why if distinct >= 20 else TOO_FEW_WAYS
            p = np.nan if why else (1 + (abs(null) >= abs(one - two) - 1e-12).sum()) / (len(null) + 1)
            row = {"measure": measure, "group_1": a, "group_2": b, "value_1": one, "value_2": two, "p": p}
            row["not_tested"] = why
            own = [
                (found[measure], size) if measure in found else None for found, size in (alone[a], alone[b])
            ]
            missing = (np.nan, np.nan, np.nan, False)
            result = missing if None in own else holds_alone(*own, np.sign(one - two))
            rows.append(
                {**row, **dict(zip(("own_pool_1", "own_pool_2", "own_pool_p", "own_pool_agrees"), result))}
            )
    for row, q in zip(rows, c.adjust_pvalues([r["p"] for r in rows])):
        row["q"] = q
    return rows


def niche(table, environment):
    """Traits for the phylogenetic signal: abundance-weighted mean conditions, or the profile over samples."""
    share = table / np.maximum(table.sum(axis=1, keepdims=True), 1)
    if environment is None:
        return np.sqrt(share)
    known = environment.dropna()
    z = ((known - known.mean()) / known.std(ddof=0)).to_numpy()
    use = environment.notna().all(axis=1).to_numpy()
    weight = table[:, use]
    return weight @ z / np.maximum(weight.sum(axis=1, keepdims=True), 1)


def test_signal(table, tree, tips, environment, settings):
    """The correlogram on the most abundant features seen in at least two samples; None if not testable."""
    part = table[tips]
    if environment is not None:
        usable = environment.notna().all(axis=1).to_numpy()
        seen = (part[:, usable] > 0).sum(axis=1) >= 2
    else:
        seen = (part > 0).sum(axis=1) >= 2
    rank = np.argsort(-part.sum(axis=1), kind="stable")
    chosen = np.sort(rank[seen[rank]][:SIGNAL_FEATURES])
    if len(chosen) < 20:
        return None, len(chosen)
    rng = np.random.default_rng([settings["seed"], 50])
    traits = niche(part[chosen], environment)
    return phylo.signal(tree, chosen, traits, settings["randomizations"], rng), len(chosen)


def fit_groups(table, sets):
    """Neutral model of every set of samples: parameters with a leave-one-out range, and every feature."""
    fits, rows, features = {}, [], []
    for name, members in sets.items():
        fit = n.fit_neutral(table[:, members])
        if fit is None:
            continue

        def log_m(chosen, members=members):
            part = n.fit_neutral(table[:, members[chosen]])
            return np.nan if part is None else np.log(part["m"])

        _, low, high = n.jackknife(log_m, len(members))
        lower, upper = n.wilson(fit["predicted"], len(members))
        slack = 1e-9
        fit["class"] = np.select(
            [fit["occupancy"] > upper + slack, fit["occupancy"] < lower - slack],
            ["more widespread", "less widespread"],
            "as predicted",
        )
        fits[name] = fit
        weight = fit["share"] / fit["share"].sum()
        rows.append(
            {
                "group": name,
                "samples": len(members),
                "features": len(fit["share"]),
                "migration_rate": fit["m"],
                "low": np.exp(low),
                "high": min(np.exp(high), 1.0) if np.isfinite(high) else np.nan,
                "r2": fit["r2"],
                "r2_random_sampling": fit["r2_random"],
                "features_as_predicted": (fit["class"] == "as predicted").mean(),
                "reads_as_predicted": weight[fit["class"] == "as predicted"].sum(),
            }
        )
        features.append(
            pd.DataFrame(
                {
                    "group": name,
                    "feature": np.flatnonzero(fit["seen"]),
                    "mean_share": fit["share"],
                    "occupancy": fit["occupancy"],
                    "predicted": fit["predicted"],
                    "low": lower,
                    "high": upper,
                    "class": fit["class"],
                }
            )
        )
    return fits, pd.DataFrame(rows), pd.concat(features) if features else None


def draw_processes(shares, stem):
    sets = list(dict.fromkeys(shares["set"]))
    figure, axis = plt.subplots(figsize=(6.8, 1.6 + 0.5 * len(sets)))
    left = np.zeros(len(sets))
    colours = ("#D55E00", "#E69F00", "#0072B2", "#56B4E9", "#BBBBBB")
    for process, colour in zip(PROCESSES, colours):
        width = 100 * shares[shares["process"] == process]["share"].to_numpy()
        axis.barh(sets, width, left=left, color=colour, edgecolor="white", label=process.capitalize())
        for y, (start, size) in enumerate(zip(left, width)):
            if size >= 8:
                axis.text(
                    start + size / 2,
                    y,
                    f"{size:.0f}",
                    ha="center",
                    va="center",
                    fontsize=8,
                    color="white" if colour in ("#D55E00", "#0072B2") else "black",
                )
        left += width
    axis.set(xlim=(0, 100), xlabel="Sample pairs (%)")
    axis.invert_yaxis()
    axis.spines[["top", "right"]].set_visible(False)
    axis.legend(loc="lower center", bbox_to_anchor=(0.45, 1.0), ncol=3, frameon=False, fontsize=8)
    names = c.save_figure(figure, stem)
    plt.close(figure)
    return names[1]


def draw_pairs(names, members, seen, chance, stem):
    """For every group the pairs less alike, as alike and more alike than chance; below it random samples."""
    figure, axis = plt.subplots(figsize=(7, 1.4 + 0.62 * len(names)))
    places, ticks = [], []
    for k, name in enumerate(names):
        for row, (less, more) in enumerate((seen[k], chance[k])):
            y, left = 2.4 * k + 0.85 * row, 0
            widths = 100 * less, 100 * (1 - less - more), 100 * more
            for width, colour, label in zip(
                widths, ("#D55E00", "#D9D9D9", "#0072B2"), ("Less alike", "Within chance", "More alike")
            ):
                axis.barh(
                    y,
                    width,
                    left=left,
                    height=0.75,
                    color=colour,
                    label=label if k + row == 0 else None,
                    alpha=1 if row == 0 else 0.55,
                )
                left += width
            places.append(y)
            ticks.append(f"{name} (n = {len(members[name])})" if row == 0 else "random samples")
    axis.set_yticks(places, ticks)
    for label in axis.get_yticklabels()[1::2]:
        label.set(fontsize=8, color="0.4")
    axis.set(xlim=(0, 100), xlabel="Sample pairs (%)")
    axis.invert_yaxis()
    axis.spines[["top", "right"]].set_visible(False)
    axis.legend(loc="lower center", bbox_to_anchor=(0.45, 1.0), ncol=3, frameon=False, fontsize=8)
    saved = c.save_figure(figure, stem)
    plt.close(figure)
    return saved[1]


def draw_ratios(rows, stem):
    kinds = [k for k in NULLS if k in set(rows["null_model"])]
    groups = list(dict.fromkeys(rows["group"]))
    figure, axis = plt.subplots(figsize=(1.8 + 1.3 * len(groups), 3.4))
    names = {
        "main": "Whole pool",
        "group pool": "Pool of the group",
        "stricter": "Occupancy fixed",
    }
    for k, kind in enumerate(kinds):
        part = rows[rows["null_model"] == kind].set_index("group").loc[groups]
        x = np.arange(len(groups)) + (k - (len(kinds) - 1) / 2) * 0.2
        y = 100 * part["ratio"].to_numpy(float)
        low, high = (100 * part[side].to_numpy(float) for side in ("low", "high"))
        axis.errorbar(
            x,
            y,
            yerr=[np.nan_to_num(y - low), np.nan_to_num(high - y)],
            fmt="osD"[k],
            color=c.COLOURS[k],
            capsize=3,
            label=names[kind],
        )
    axis.axhline(50, color="0.5", lw=0.8, ls="--")
    axis.set(xticks=range(len(groups)), ylim=(-3, 103), ylabel="Stochasticity ratio (%)")
    axis.set_xticklabels(
        groups, rotation=0 if len(groups) < 5 else 40, ha="center" if len(groups) < 5 else "right"
    )
    axis.set_xlim(-0.5, len(groups) - 0.5)
    axis.spines[["top", "right"]].set_visible(False)
    axis.legend(loc="center left", bbox_to_anchor=(1, 0.5), frameon=False, fontsize=8, title="Null model")
    saved = c.save_figure(figure, stem)
    plt.close(figure)
    return saved[1]


def draw_neutral(fits, sets, table, stem):
    columns = min(3, len(fits))
    lines = -(-len(fits) // columns)
    figure, axes = plt.subplots(
        lines, columns, figsize=(3.2 * columns + 0.4, 3.0 * lines + 0.3), squeeze=False, sharey=True
    )
    colours = {"more widespread": "#009E73", "as predicted": "0.6", "less widespread": "#D55E00"}
    for axis, (name, fit) in zip(axes.flat, fits.items()):
        depth, size = int(table[:, 0].sum()), len(sets[name])
        x = np.geomspace(fit["share"].min(), fit["share"].max(), 200)
        curve = n.expected_occupancy(x, depth, fit["m"])
        low, high = n.wilson(curve, size)
        axis.fill_between(x, 100 * low, 100 * high, color="0.88", lw=0)
        axis.plot(x, 100 * curve, color="black", lw=1)
        for kind, colour in colours.items():
            rows = fit["class"] == kind
            axis.plot(
                fit["share"][rows],
                100 * fit["occupancy"][rows],
                "o",
                ms=3,
                color=colour,
                label=kind.capitalize(),
            )
        axis.set_xscale("log")
        rate = "m at its upper limit" if fit["m"] > AT_LIMIT else f"m = {fit['m']:.2g}"
        if fit["r2"] < words.GOOD_FIT:
            rate = "poor fit"
        axis.set_title(f"{name} ({rate}, R² = {fit['r2']:.2f})", fontsize=9)
        axis.set_xlabel("Mean relative abundance")
        axis.spines[["top", "right"]].set_visible(False)
    for axis in axes[:, 0]:
        axis.set_ylabel("Samples occupied (%)")
    for axis in list(axes.flat)[len(fits) :]:
        axis.set_visible(False)
    handles, names = axes[0, 0].get_legend_handles_labels()
    figure.tight_layout()
    figure.legend(
        handles, names, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=False, fontsize=8
    )
    saved = c.save_figure(figure, stem)
    plt.close(figure)
    return saved[1]


def verdict(rows):
    """What a reader would take away from the process shares: the leading one, and whether selection leads."""
    share = {r["process"]: r["share"] for r in rows}
    selection = share["heterogeneous selection"] + share["homogeneous selection"]
    return max(share, key=lambda p: share[p]), selection > 0.5


def main():
    inputs, settings, out = c.start(__file__)
    counts = c.read_abundance(inputs["abundance"], counts=True)
    groups = c.read_groups(inputs["groups"], counts.columns)
    for name, least in (("min_samples", 4), ("randomizations", 99), ("depth", 0)):
        if not isinstance(settings[name], int) or settings[name] < least:
            raise c.TableError(f"{name} must be a whole number of at least {least}")
    column, limits = settings["group"], []
    for name in (column, settings["block"]):
        if name:
            c.group_labels(groups, name)
    counts, groups = design.without_copies(
        counts, groups, [name for name in (column, settings["block"]) if name], limits
    )
    labels = c.group_labels(groups, column) if column else pd.Series(ALL, index=counts.columns)
    blocks = (
        c.group_labels(groups, settings["block"])
        if settings["block"]
        else pd.Series(counts.columns, counts.columns)
    )
    wanted = settings["variables"] or []
    wanted = [wanted] if isinstance(wanted, str) else list(wanted)
    environment = c.numeric_variables(groups, wanted) if wanted else None
    if settings["block"]:
        cells = pd.Series([f"{g}|{b}" for g, b in zip(labels, blocks)], counts.columns)
        plot = design.in_one_block(settings["block"])
        kept = design.equally_many(counts, cells, labels, limits, plot)
        counts, labels, blocks = counts[kept], labels[kept], blocks[kept]
        environment = None if environment is None else environment.loc[kept]
    before, counts = counts.shape[1], merge_repeats(counts, labels, blocks)
    if counts.shape[1] < before:
        design.say_merged(limits, plot, before, counts.shape[1], True)
        keys = np.array([f"{g}|{b}" for g, b in zip(labels, blocks)])
        first = [int(np.flatnonzero(keys == k)[0]) for k in counts.columns]
        if environment is not None:
            environment = environment.groupby(keys).mean().loc[counts.columns]
        labels, blocks = (pd.Series(x.to_numpy()[first], index=counts.columns) for x in (labels, blocks))
    # Failed libraries go first: rarefying to the reads of one of them would throw away nearly all data of the rest.
    wanted_depth = settings["depth"] or None
    usable = level(counts, labels if column else None, wanted_depth, True)
    limits += usable.notes[:1] if usable.shallow else []
    counts = usable.abundance
    labels, blocks = labels[counts.columns], blocks[counts.columns]
    environment = None if environment is None else environment.loc[counts.columns]
    small = c.groups_below(labels, settings["min_samples"])
    names = [g for g in dict.fromkeys(labels) if g not in small]

    def give_up(zh, en):
        c.write_summary(
            out / "summary.json",
            module="assembly_process",
            question=QUESTION,
            method=words.method_text(settings, None, False, len(names) > 1),
            findings=[],
            limits=[text(zh, en), *limits],
            settings=settings,
            state=c.NOT_APPLICABLE,
        )

    sizes = labels.value_counts()
    if not names:
        listed = "、".join(f"{g} {sizes[g]} 个" for g in small)
        return give_up(
            f"每组独立样品都不到 {settings['min_samples']} 个（{listed}），过程的比例会随便一个样品就大变，没有计算。"
            "需要每组更多独立样地的样品；同一样地多次取样不算。",
            f"No group has {settings['min_samples']} independent samples; more independent plots are needed.",
        )
    if small:
        listed = "、".join(f"{words.called(g)}（{sizes[g]} 个）" for g in small)
        limits.append(
            text(
                f"样品太少没有算的组：{listed}。它们也没有进入物种库。",
                f"Groups with too few samples, left out: {', '.join(small)}.",
            )
        )
        kept = labels.isin(names)
        counts, labels, blocks = counts.loc[:, kept], labels[kept], blocks[kept]
        environment = environment[kept] if environment is not None else None
    levelled = level(counts, labels if column else None, wanted_depth, True)
    counts, depth, smallest = levelled.abundance, levelled.reads, int(counts.sum().min())
    labels, blocks = labels[counts.columns], blocks[counts.columns]
    environment = None if environment is None else environment.loc[counts.columns]
    limits += levelled.notes
    if depth < 100:
        return give_up(
            f"样品 {counts.sum().idxmin()} 只有 {smallest} 条序列，抽平到这么少看不出群落差异。请去掉测序失败的样品后重做。",
            f"Sample {counts.sum().idxmin()} has only {smallest} reads; remove failed samples.",
        )
    table = n.rarefy(counts.to_numpy().astype(np.int64), depth, np.random.default_rng([settings["seed"], 0]))
    present = table.sum(axis=1) > 0
    table, features = table[present], list(counts.index[present])
    if len(features) < 20:
        return give_up(
            f"只有 {len(features)} 个类群，太少，零模型没有打乱的余地。请用更细的分类水平（如 ASV、OTU 或属）。",
            f"Only {len(features)} features; use a finer taxonomic level.",
        )
    if depth < 1000:
        limits.append(
            text(
                f"最浅的样品只有 {depth} 条序列，所有样品都抽平到这个数，稀有类群大多看不到了。",
                f"All samples were rarefied to {depth} reads.",
            )
        )
    members = {g: np.flatnonzero((labels == g).to_numpy()) for g in names}
    size = table.shape[1]

    # Is there a usable tree, and do relatives live alike?
    tree, tips, signal, why = None, None, None, None
    if inputs["tree"] is None:
        why = text(
            "没有系统发育树，所以分不清环境选择和扩散。要给样品对归类，请提供带枝长的树（Newick 格式，叶子名和丰度表的特征编号一致）。",
            "No tree, so selection and dispersal cannot be told apart.",
        )
    else:
        tree, lacking, negative = phylo.load_tree(inputs["tree"], features)
        if negative:
            limits.append(
                text(
                    f"树里有 {negative} 条枝长是负数（FastTree、RAxML 常这样写），已当作 0。"
                    "经过这些枝的系统发育距离会偏小，βNTI 跟着偏，最好用把负枝长处理过的树重跑。",
                    f"{negative} branch lengths of the tree are negative (FastTree and RAxML write them so) "
                    "and were read as zero; distances through them come out shorter and beta-NTI with them.",
                )
            )
        place = {f: i for i, f in enumerate(features)}
        tips = np.array([place[t] for t in tree.tips])
        share = (table[tips].sum(axis=0) / depth).min()
        if share < TREE_SHARE:
            why = text(
                f"树里缺 {len(lacking)} 个类群，有的样品只有 {percent(share)} 的序列在树上（要求至少 {percent(TREE_SHARE)}），没有用树做分析。",
                f"{len(lacking)} features are not in the tree, which covers only {percent(share)} of a sample.",
            )
        else:
            if lacking:
                limits.append(
                    text(
                        f"有 {len(lacking)} 个类群不在树上，算 βNTI 时没有用到；树最少覆盖每个样品 {percent(share)} 的序列。",
                        f"{len(lacking)} features are not in the tree.",
                    )
                )
            if environment is not None and (
                environment.notna().all(axis=1).sum() < 5 or (environment.std() == 0).any()
            ):
                limits.append(
                    text(
                        "环境因子缺得太多或没有变化，系统发育信号改用各类群在样品间的分布来检验。",
                        "Environmental variables could not be used for the phylogenetic signal.",
                    )
                )
                environment = None
            signal, used = test_signal(table, tree, tips, environment, settings)
            if signal is None:
                why = text(
                    "没法检验近缘类群的习性是否相近，所以没有用树下结论："
                    "要么至少在两个样品里出现、又在树上的类群太少，要么树里的枝长分不出远近（例如全是 0）。",
                    "The phylogenetic signal could not be tested: too few features, or a tree whose branch "
                    "lengths tell no distance apart.",
                )
            elif not (signal[0]["correlation"] > 0 and signal[0]["p"] <= 0.05):
                why = text(
                    f"近缘的类群习性并不更相近（最近一档的相关 r = {signal[0]['correlation']:.3f}，p = {signal[0]['p']:.3f}），"
                    "βNTI 的前提不成立，所以没有给出五种过程的比例。这不等于没有环境选择。",
                    f"No phylogenetic signal (r = {signal[0]['correlation']:.3f}, p = {signal[0]['p']:.3f}); beta-NTI would not be valid.",
                )
    if why is not None:
        tree = None
        limits.insert(0, why)

    findings, tables, figures = [], [], []
    main_null = {**null_model(table, tree, tips, settings, "main", 1), "size": size}
    if tree is not None:
        inside = np.concatenate([pairs_of(square(main_null["beta_nti"], size), m) for m in members.values()])
        if np.isfinite(inside).mean() < 0.5:
            tree = None
            for key in ("beta_mntd", "beta_nti", "process"):
                del main_null[key]
            limits.insert(
                0,
                text(
                    "大多数样品的类群几乎完全一样（只有多少不同），βNTI 只看各自独有的类群，所以算不出来。",
                    "Most samples hold the same features, which leaves beta-NTI undefined.",
                ),
            )
    pick = np.triu_indices(size, 1)
    pairs = pd.DataFrame({"sample_1": counts.columns[pick[0]], "sample_2": counts.columns[pick[1]]})
    pairs["group_1"], pairs["group_2"] = labels.to_numpy()[pick[0]], labels.to_numpy()[pick[1]]
    for key in ("bray", "beta_mntd", "beta_nti", "rc_bray", "process", "ratio"):
        if key in main_null:
            pairs[key] = main_null[key]
    c.write_table(out / "pairs.tsv", pairs.round(9))
    tables.append(
        (
            "pairs.tsv",
            "每一对样品的数值；成对的数值互不独立，不要拿去做 t 检验",
            "Every pair of samples; pairs are not independent",
        )
    )

    if tree is not None:
        rows = []
        for g, m in members.items():
            own = pairs_of(square(main_null["process"], size), m)
            for r in process_shares(main_null, m):
                rows.append(
                    {
                        "set": g,
                        "samples": len(m),
                        "pairs": len(own),
                        "undetermined_pairs": int((own == UNKNOWN).sum()),
                        **r,
                    }
                )
        for a, b in combinations(names, 2):
            own = square(main_null["process"], size)[np.ix_(members[a], members[b])].ravel()
            for r in process_shares(main_null, members[a], members[b]):
                rows.append(
                    {
                        "set": f"{a} vs {b}",
                        "samples": len(members[a]) + len(members[b]),
                        "pairs": len(own),
                        "undetermined_pairs": int((own == UNKNOWN).sum()),
                        **r,
                    }
                )
        shares = pd.DataFrame(rows)
        c.write_table(out / "processes.tsv", shares.round(9))
        tables.append(
            (
                "processes.tsv",
                "五种过程各占多少对样品，带 95% 范围",
                "Share of the five processes, with 95% ranges",
            )
        )
        findings.append(words.about_processes(shares, names))
        if 1 < len(names) <= 3:
            findings.append(words.about_between(shares, list(combinations(names, 2))))
        figures.append(
            (
                draw_processes(shares, out / "processes"),
                "五种过程各占多少对样品（%）",
                "Share of assembly processes",
            )
        )
    if signal is not None:
        c.write_table(out / "signal.tsv", pd.DataFrame(signal).round(9))
        tables.append(
            (
                "signal.tsv",
                "系统发育信号：不同亲缘距离上，类群的习性是否相近；第一行用来下判断",
                "Phylogenetic signal by distance class; the first row decides",
            )
        )
        if tree is not None:
            basis = "对环境因子的偏好" if environment is not None else "在样品间的分布"
            findings.append(
                {
                    "text": text(
                        f"可以这样归类的前提成立：近缘的类群{basis}更相近（最近一档的相关 r = {signal[0]['correlation']:.3f}，"
                        f"p = {signal[0]['p']:.3f}，用了 {used} 个类群）。",
                        f"Close relatives are alike (r = {signal[0]['correlation']:.3f}, p = {signal[0]['p']:.3f}, {used} features).",
                    ),
                    "values": {
                        "correlation": signal[0]["correlation"],
                        "p": signal[0]["p"],
                        "features": used,
                    },
                }
            )

    # The same under other reasonable null models
    ratio_rows, process_rows, pools = [], [], {}
    kinds = ["main", "group pool", "stricter"] if len(names) > 1 else ["main", "stricter"]
    strict = {**null_model(table, tree, tips, settings, "stricter", 2), "size": size}
    for index, g in enumerate(names):
        m = members[g]
        for kind in kinds:
            if kind == "group pool":
                parts = {**null_model(table[:, m], tree, tips, settings, kind, 10 + index), "size": len(m)}
                pools[g] = parts
                own = np.arange(len(m))
            else:
                parts, own = (main_null if kind == "main" else strict), m
            value, low, high = ratio_with_range(parts, own)
            ratio_rows.append(
                {"group": g, "null_model": kind, "samples": len(m), "ratio": value, "low": low, "high": high}
            )
            if tree is not None:
                shares_now = process_shares(parts, own)
                leading, mostly = verdict(shares_now)
                process_rows.append(
                    {
                        "group": g,
                        "null_model": kind,
                        **{r["process"]: r["share"] for r in shares_now},
                        "leading": leading,
                        "selection_over_half": mostly,
                    }
                )
    ratios = pd.DataFrame(ratio_rows)
    c.write_table(out / "stochasticity.tsv", ratios.round(9))
    tables.append(
        ("stochasticity.tsv", "随机性比例，三种零模型各算一遍", "Stochasticity ratio under each null model")
    )
    # Pair by pair, next to what the same count gives when the samples are drawn at random
    seen = np.array([unlike_and_alike(main_null, members[g]) for g in names])
    chance = by_chance(table, [members[g] for g in names], settings)
    expected = [pairs_of(square(main_null["expected"], size), members[g]).mean() for g in names]
    against = pd.DataFrame(
        {"group": names, "pairs": [len(members[g]) * (len(members[g]) - 1) // 2 for g in names]}
    )
    against[["less_alike", "more_alike"]], against[["less_alike_by_chance", "more_alike_by_chance"]] = (
        seen,
        chance,
    )
    c.write_table(out / "pairs_against_chance.tsv", against.assign(expected_similarity=expected).round(9))
    tables.append(
        (
            "pairs_against_chance.tsv",
            "各组有多少样品对明显比随机抽样更不像或更像，和随机造的群落的对照",
            "Pairs clearly less or more alike than chance, next to random communities",
        )
    )
    figures.append(
        (
            draw_pairs(names, members, seen, chance, out / "pairs_against_chance"),
            "两两比较：橙色是明显比随机抽样更不像的样品对，蓝色是明显更像的，灰色是看不出偏离随机的。每组两条，上面是这份数据，下面是随机造出来的"
            "样品；两条差得越多，越不是碰巧",
            "Pairs less and more alike than chance, in these samples and in random ones",
        )
    )
    findings.append(words.about_pairs(names, seen, chance, tree is not None, inputs["tree"] is None))
    findings.append(words.about_direction(names, seen, tree is not None))
    moved = [
        g
        for g in names
        if (ratios[(ratios["group"] == g) & ratios["ratio"].notna()]["ratio"] > 0.5).nunique() > 1
    ]
    findings.append(words.about_ratio(names, ratios, seen, chance, expected, kinds[1:], moved))
    if tree is not None and chance.max() > FEW_PAIRS:
        listed = "；".join(
            f"{'全部样品' if g == ALL else g} {percent(less_0)} 和 {percent(more_0)}"
            for g, (less_0, more_0) in zip(names, chance)
            if max(less_0, more_0) > FEW_PAIRS
        )
        limits.append(
            text(
                "样品就算真是随机抽出来的，也会有不少样品对被判成“比随机更不像”（算进扩散受限）或“更像”（算进扩散强），"
                f"这里是：{listed}。样品少、测得浅，或者优势类群处处都有时会这样。这两种过程只有超出的部分才算数。",
                "Even samples drawn at random would give many pairs called less alike (counted as dispersal limitation) "
                f"or more alike (homogenizing dispersal) than chance, here up to {percent(chance.max())}: only what "
                "exceeds that counts.",
            )
        )
    figures.append(
        (
            draw_ratios(ratios, out / "stochasticity"),
            "随机性比例和 95% 范围，三种颜色是三种零模型。它高不等于随机过程占这么多，要和上面的样品对一起看；虚线是 50%"
            if len(kinds) > 2
            else "随机性比例和 95% 范围，两种颜色是两种零模型。它高不等于随机过程占这么多，要和上面的样品对一起看；虚线是 50%",
            "Stochasticity ratio with 95% ranges",
        )
    )
    if process_rows:
        frame = pd.DataFrame(process_rows)
        c.write_table(out / "null_models.tsv", frame.round(9))
        tables.append(
            ("null_models.tsv", "换一种零模型后五种过程的比例", "Process shares under each null model")
        )
        changed = [
            g
            for g in names
            if len(frame[frame["group"] == g][["leading", "selection_over_half"]].drop_duplicates()) > 1
        ]
        tried = "、".join(f"“{NULLS[k]}”" for k in kinds[1:])
        zh = f"换别的零模型（{tried}；其中最后一种在树上也只和丰度相近的类群互换），"
        if changed:
            zh += f"{words.listed(changed)} 的主要过程，或者环境选择过不过半，会变，不要写成确定的结论。"
            en = f"The leading process depends on the null model in {words.listed(changed, False)}."
        else:
            zh += "各组的主要过程、环境选择过不过半都没有变。"
            en = "The leading processes are the same under every null model tried."
        findings.insert(1, {"text": text(zh, en), "values": {"null_models": kinds, "changed": changed}})
    if len(names) > 1:
        rows = compare(main_null, labels, blocks.to_numpy(), names, settings, pools)
        c.write_table(out / "group_comparison.tsv", pd.DataFrame(rows).round(9))
        tables.append(
            (
                "group_comparison.tsv",
                "组间比较，打乱样品的分组标签得到 p 值",
                "Groups compared by permuting samples",
            )
        )
        said, more = words.about_groups(rows, tree is not None)
        limits += more
        if said:
            findings.append(said)
        elif any(r["not_tested"] == TOO_FEW_WAYS for r in rows):
            few = "可用的区组" if settings["block"] else "样品"
            limits.append(
                text(
                    f"{few}太少，打乱标签的方式不到 20 种，没有检验组间差别。",
                    f"Too few {'blocks' if settings['block'] else 'samples'} to test differences between groups.",
                )
            )
        else:
            limits.append(
                text(
                    "有的组随机性比例算不出来（样品共有的类群太少），没有检验组间差别。",
                    "Groups were not compared: one of them has no stochasticity ratio.",
                )
            )

    fits, parameters, by_feature = fit_groups(table, members)
    if fits:
        by_feature["feature"] = [features[i] for i in by_feature["feature"]]
        c.write_table(out / "neutral_model.tsv", parameters.round(9))
        c.write_table(out / "neutral_features.tsv", by_feature.round(9))
        tables += [
            ("neutral_model.tsv", "中性模型：迁移率 m、拟合度 R²", "Neutral model: migration rate and fit"),
            (
                "neutral_features.tsv",
                "每个类群的出现频率和中性模型的预测",
                "Every feature against the neutral prediction",
            ),
        ]
        findings.append(words.about_neutral(parameters))
        figures.append(
            (
                draw_neutral(fits, members, table, out / "neutral_model"),
                "中性模型：每个点是一个类群，横轴是平均丰度，纵轴是它在多少样品里出现；黑线和灰带是中性模型的预测和 95% 范围，"
                "绿色的比预测更常见，橙色的更少见",
                "Neutral model with its 95% band",
            )
        )
    if tree is not None:
        limits.append(
            text(
                "“同质选择”很容易漏掉：在模拟里，所有样品都受同一种环境筛选时，只有约两成样品对被认出来，其余归到了“没有主导”或“同质扩散”。"
                "所以同质选择比例低，不能说环境没有起筛选作用。",
                "Homogeneous selection is easily missed: simulations recognised it in about a fifth of the pairs where it acted.",
            )
        )
    if column and not settings["block"]:
        limits += design.undeclared_repeats(groups, column, "block")
    limits.append(
        text(
            "随机性比例衡量的是离随机抽样有多远，不是“随机过程占百分之几”：在模拟里，只有扩散限制和漂变时它可以低于 50%，"
            "有环境选择时它也可以高于 80%。",
            "The stochasticity ratio is a distance from random sampling, not the share of random processes.",
        )
    )
    if tree is not None:
        limits.append(
            text(
                "这些过程是从分布格局倒推的，不是直接观察到的。“没有哪个过程占主导”只表示没有超出随机，不等于证明了漂变。",
                "Processes are inferred from patterns; 'undominated' does not prove drift.",
            )
        )
    if fits and (parameters["r2"] >= words.GOOD_FIT).any():
        limits.append(
            text(
                "中性模型拟合得好不代表没有选择：有选择的群落也常常拟合得不错。R² 高只能说“不矛盾”。",
                "A good neutral fit does not rule out selection.",
            )
        )
    limits.append(
        text(
            "结论取决于取样范围：所有样品合在一起当物种库，换一批样品或加一组，比例会变，不要和别的论文直接比数字。",
            "Shares depend on the pool of samples and are not comparable between studies.",
        )
    )
    c.write_summary(
        out / "summary.json",
        module="assembly_process",
        question=QUESTION,
        method=words.method_text(settings, depth, tree is not None, len(names) > 1, mixed(labels, blocks)),
        findings=findings,
        limits=limits,
        tables=[{"file": f, "title": text(zh, en)} for f, zh, en in tables],
        figures=[{"file": f, "title": text(zh, en)} for f, zh, en in figures],
        settings=settings,
    )


if __name__ == "__main__":
    try:
        main()
    except c.TableError as error:
        raise SystemExit(f"assembly_process: {error}") from None
