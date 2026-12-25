"""Groups compared feature by feature, for abundances that are already normalised (genes, families, classes)."""

from __future__ import annotations

from itertools import combinations
from typing import Sequence

import numpy as np
import pandas as pd
from scipy import stats

import community as c
from community.text import p as p_text

UNEVEN = 1.5  # fold difference between the detection floors of two groups that matters
ABOVE = 5  # how far above the higher floor a feature then has to be, in at least one of the groups
TOO_RARE = "close to the detection floor, which differs between the groups"
FAILED = 10  # a sample whose floor is more than this many times that of its group was read far too little


def merge_repeats(values: pd.DataFrame, labels: pd.Series, blocks: pd.Series):
    """Samples of one group in one block are repeats: their mean is one unit. (values, labels, blocks, merged).

    All of them count, even if there are more in some plots than in others: that raises the number of kinds
    found, but hardly a mean. With one core per plot in one group and three in the other, 17 of 180 simulated
    tables of genes had a false difference; with equal numbers 20 of 360.
    """
    keys = np.array([f"{g}\t{b}" for g, b in zip(labels, blocks)])
    order = list(dict.fromkeys(keys))
    if len(order) == len(keys):
        return values, labels.to_numpy(), blocks.to_numpy(), 0
    first = [int(np.flatnonzero(keys == k)[0]) for k in order]
    merged = values.T.groupby(keys).mean().T[order]
    merged.columns = [values.columns[i] for i in first]
    repeats = sum(int((keys == k).sum() > 1) for k in order)
    return merged, labels.to_numpy()[first], blocks.to_numpy()[first], repeats


def difference(values: Sequence[float], first: Sequence[bool], blocks: Sequence, log: bool = True) -> tuple:
    """The second group less the first: (estimate, low, high, p); of log2 values, so a ratio, unless ``log`` is off.

    On log2 values, so that a step twice as abundant counts the same at any level; zeros are raised by half of
    the smallest value seen. When blocks hold both groups the block means are removed (a paired t test when
    every block is complete), otherwise Welch's test allows the groups to vary differently.
    """
    values, first = np.asarray(values, float), np.asarray(first)
    if log:
        offset = values[values > 0].min() / 2 if (values == 0).any() else 0.0
        y = np.log2(values + offset)
    else:
        y = np.asarray(values, float)
    blocks = pd.factorize(np.asarray(blocks))[0]
    mixed = np.array([len(set(first[blocks == b])) > 1 for b in blocks])
    if mixed.any():
        # A block with one group says nothing about the difference once its own mean is removed
        y, x, blocks = y[mixed], (~first[mixed]).astype(float), pd.factorize(blocks[mixed])[0]

        def within(v):
            return v - (np.bincount(blocks, v) / np.bincount(blocks))[blocks]

        x, y = within(x), within(y)
        estimate = (x @ y) / (x @ x)
        freedom = len(y) - blocks.max() - 2
        error = np.sqrt(((y - estimate * x) ** 2).sum() / freedom / (x @ x)) if freedom > 0 else np.nan
    else:
        a, b = y[first], y[~first]
        estimate = b.mean() - a.mean()
        parts = np.array([a.var(ddof=1) / len(a), b.var(ddof=1) / len(b)])
        error = np.sqrt(parts.sum())
        with np.errstate(invalid="ignore", divide="ignore"):
            freedom = parts.sum() ** 2 / (parts[0] ** 2 / (len(a) - 1) + parts[1] ** 2 / (len(b) - 1))
    if not np.isfinite(error) or error < 1e-12:
        return estimate, np.nan, np.nan, np.nan
    reach = stats.t.ppf(0.975, freedom) * error
    return estimate, estimate - reach, estimate + reach, 2 * stats.t.sf(abs(estimate) / error, freedom)


def floor_of_units(floor: pd.Series, labels: pd.Series, blocks: pd.Series) -> np.ndarray:
    """``floor`` for the units of ``merge_repeats``: in a mean of repeats, one read is worth less."""
    keys = np.array([f"{g}\t{b}" for g, b in zip(labels, blocks)])
    return (1 / (1 / floor).groupby(keys).sum(min_count=1))[list(dict.fromkeys(keys))].to_numpy()


def floor_of_groups(floor: np.ndarray, labels: np.ndarray, a: str, b: str) -> tuple[str, str, float, float]:
    """(group with the lower floor, with the higher one, that floor, how many times higher it is)."""
    middle = {name: float(pd.Series(np.asarray(floor)[labels == name]).median()) for name in (a, b)}
    low, high = sorted(middle, key=middle.get)
    return low, high, middle[high], middle[high] / middle[low]


def needed(floor: np.ndarray | None, labels: np.ndarray, a: str, b: str) -> float:
    """The mean abundance a feature needs in at least one of two groups to be compared; none at equal depth."""
    if floor is None:
        return -np.inf  # not 0: what is compared may be below zero, such as the logarithm of a growth rate
    _, _, highest, fold = floor_of_groups(floor, labels, a, b)
    return ABOVE * highest if fold > UNEVEN else -np.inf


def compare(
    values: pd.DataFrame,
    labels: np.ndarray,
    blocks: np.ndarray,
    names: Sequence[str],
    log: bool = True,
    floor: np.ndarray | None = None,
) -> pd.DataFrame:
    """Every feature between every two groups, adjusted together.

    A feature seen in fewer than half of the samples of a pair of groups, or in fewer than three, is listed with
    the reason in ``not_tested``; not tested is not the same as not different. ``floor`` is about the smallest
    abundance that shows in every sample (``genes.detection_floor``). Where it differs between two groups, one of
    them was sequenced deeper, and a feature of a few reads is missed more often in the other and looks rarer
    there: with a tenfold difference in depth, a third to three quarters of tables without any real difference
    had one. Features close to the higher floor are then not tested either.
    """
    rows = []
    for a, b in combinations(names, 2):
        both = (labels == a) | (labels == b)
        part, first = values.loc[:, both], labels[both] == a
        enough = needed(floor, labels, a, b)
        for name, row in part.iterrows():
            seen = int((row > 0).sum() if log else row.notna().sum())
            reason = "seen in fewer than half of the samples" if seen < max(3, len(row) / 2) else ""
            if not reason and max(row[first].mean(), row[~first].mean()) < enough:
                reason = TOO_RARE
            ratio, low, high, p = difference(row, first, blocks[both], log) if not reason else [np.nan] * 4
            if not reason and not np.isfinite(p):
                # Without variation there is nothing to test, and that is not the same as too few samples
                steady = row[first].nunique() == 1 and row[~first].nunique() == 1
                reason = (
                    "the same value in every sample of a group" if steady else "too few samples or blocks"
                )
            rows.append(
                {
                    "feature": name,
                    "group_1": a,
                    "group_2": b,
                    "mean_1": row[first].mean(),
                    "mean_2": row[~first].mean(),
                    "log2_ratio" if log else "difference": ratio,
                    "low": low,
                    "high": high,
                    "samples_detected": seen,
                    "p": p,
                    "not_tested": reason,
                }
            )
    frame = pd.DataFrame(rows)
    frame.insert(len(frame.columns) - 1, "q", c.adjust_pvalues(frame["p"]))
    return frame


def sentences(
    comparison: pd.DataFrame, names: dict[str, str], what: str, what_en: str, most: int = 6
) -> list[dict]:
    """One finding per pair of groups. ``names`` turns a feature into Chinese; ``what`` says what was compared."""
    findings = []
    for (a, b), part in comparison.groupby(["group_1", "group_2"], sort=False):
        tested = part[part["q"].notna()]
        if tested.empty:
            findings.append(
                {
                    "text": {
                        "zh": f"{a} 和 {b} 没有检验{what}的差别：测到的太少，或独立样品太少。",
                        "en": f"Differences in {what_en} between {a} and {b} could not be tested.",
                    },
                    "values": {"group_1": a, "group_2": b, "tested": 0},
                }
            )
            continue
        clear = tested[tested["q"] <= 0.05].sort_values("q", kind="stable")

        def listed(rows):
            items = [
                f"{names.get(r['feature'], r['feature'])}（{2 ** abs(r['log2_ratio']):.1f} 倍）"
                for _, r in rows.iterrows()
            ]
            return "、".join(items[:most]) + (f" 等 {len(items)} 个" if len(items) > most else "")

        up, down = clear[clear["log2_ratio"] > 0], clear[clear["log2_ratio"] < 0]
        if len(clear):
            zh = f"检验了 {len(tested)} 个{what}，{a} 和 {b} 有 {len(clear)} 个差别显著。"
            zh += f"{b} 更多的：{listed(up)}。" if len(up) else ""
            zh += f"{a} 更多的：{listed(down)}。" if len(down) else ""
            en = f"{len(clear)} of {len(tested)} {what_en} differ: {len(up)} higher in {b}, {len(down)} higher in {a}."
        else:
            zh = f"检验了 {len(tested)} 个{what}，{a} 和 {b} 之间没有检出显著差别；样品少时，这不能证明两组一样。"
            en = f"No significant difference in {len(tested)} {what_en} between {a} and {b}."
        columns = ["feature", "mean_1", "mean_2", "log2_ratio", "low", "high", "q"]
        findings.append(
            {
                "text": {"zh": zh, "en": en},
                "values": {
                    "group_1": a,
                    "group_2": b,
                    "tested": len(tested),
                    "significant": len(clear),
                    "features": clear[columns].to_dict("records"),
                },
            }
        )
    return findings


def failed_samples(floor: pd.Series, labels: pd.Series) -> list[dict]:
    """A limit that names samples sequenced far less deeply than their group: they hide differences."""
    middle = floor.groupby(labels.to_numpy()).transform("median")
    poor = floor.index[middle.notna() & ~(floor <= FAILED * middle)]
    if poor.empty:
        return []
    return [
        {
            "zh": f"测得特别浅的样品：{'、'.join(poor)}。它们的检出下限比同组一般的样品高 {FAILED} 倍以上，可能是建库失败。"
            "这样的样品一般不会造出假差别，但会盖住真差别；建议重测，或者去掉以后重跑。",
            "en": f"Samples sequenced far less deeply than their group: {', '.join(poor)}. Their detection floor is more "
            f"than {FAILED} times higher, perhaps after a failed library. They hide true differences: sequence them "
            "again, or run again without them.",
        }
    ]


def left_out_near_the_floor(
    comparison: pd.DataFrame,
    floor: np.ndarray,
    labels: np.ndarray,
    names: dict[str, str],
    what: str,
    what_en: str,
) -> list[dict]:
    """A limit for every pair of groups with features left out as ``TOO_RARE``."""
    limits = []
    for (a, b), part in comparison.groupby(["group_1", "group_2"], sort=False):
        left = part.loc[part["not_tested"] == TOO_RARE, "feature"]
        if left.empty:
            continue
        low, high, _, fold = floor_of_groups(floor, labels, a, b)
        shown = "、".join(str(names.get(k, k)) for k in left[:10])
        shown_en = ", ".join(map(str, left[:10]))
        limits.append(
            {
                "zh": f"{high} 的检出下限比 {low} 高（约 {fold:.1f} 倍），多半是测得浅。丰度接近下限的{what}在 {high} 容易漏掉，"
                f"看起来就像少了，所以两组平均都不到这个下限 {ABOVE} 倍的 {len(left)} 个没有检验：{shown}"
                f"{' 等' if len(left) > 10 else ''}。没有检验不等于没有差别。",
                "en": f"The detection floor is about {fold:.1f} times higher in {high} than in {low}, most likely because "
                f"it was sequenced less deeply. What is close to it is missed more easily there and looks rarer, so "
                f"{len(left)} {what_en} below {ABOVE} times that floor in both groups were not tested: {shown_en}"
                f"{' and others' if len(left) > 10 else ''}. Not tested is not the same as equal.",
            }
        )
    return limits


def run(
    values: pd.DataFrame,
    groups: pd.DataFrame,
    settings: dict,
    names: dict[str, str],
    what: str,
    what_en: str,
    floor: pd.Series | None = None,
):
    """The whole comparison by the settings ``group``, ``block`` and ``min_samples``.

    ``floor`` is ``genes.detection_floor`` of the complete table, if known (see ``compare``).
    Returns (comparison or None, labels per sample, findings, limits). Repeats are merged, small groups left out
    and named, and what was not tested is said.
    """
    if not isinstance(settings["min_samples"], int) or settings["min_samples"] < 3:
        raise c.TableError("min_samples must be a whole number of at least 3")
    column, limits = settings["group"], []
    if not column:
        return None, pd.Series("all samples", index=values.columns), [], []
    labels = c.group_labels(groups, column)
    samples = pd.Series(values.columns, index=values.columns)
    blocks = c.group_labels(groups, settings["block"]) if settings["block"] else samples
    units, of_unit, in_block, repeats = merge_repeats(values, labels, blocks)
    if repeats:
        limits.append(
            {
                "zh": f"有 {repeats} 组重复样品（同一区组同一组）先取了平均，按 {units.shape[1]} 个独立样品比较。",
                "en": f"Repeats were averaged; {units.shape[1]} independent samples were compared.",
            }
        )
    sizes = pd.Series(of_unit).value_counts()
    small = [g for g in dict.fromkeys(of_unit) if sizes[g] < settings["min_samples"]]
    large = [g for g in dict.fromkeys(of_unit) if g not in small]
    if small:
        limits.append(
            {
                "zh": f"独立样品不到 {settings['min_samples']} 个、没有参加比较的组：{'、'.join(f'{g}（{sizes[g]} 个）' for g in small)}。",
                "en": f"Groups with too few samples to compare: {', '.join(small)}.",
            }
        )
    if len(large) < 2:
        return None, labels, [], limits
    of_floor = None if floor is None else floor_of_units(floor[values.columns], labels, blocks)
    comparison = compare(units, of_unit, in_block, large, floor=of_floor)
    if of_floor is not None:
        limits += failed_samples(floor[values.columns], labels)
        limits += left_out_near_the_floor(comparison, of_floor, of_unit, names, what, what_en)
    rare = comparison["not_tested"].str.startswith("seen")
    if rare.any():
        shown = list(dict.fromkeys(names.get(k, k) for k in comparison.loc[rare, "feature"]))
        extra = f" 等 {len(shown)} 个" if len(shown) > 10 else ""
        limits.append(
            {
                "zh": f"出现的样品太少、没有检验的{what}：{'、'.join(shown[:10])}{extra}。没有检验不等于没有差别。",
                "en": f"{len(shown)} {what_en} were seen in too few samples to test; not tested is not the same as equal.",
            }
        )
    return comparison, labels, sentences(comparison, names, what, what_en), limits


def draw_heatmap(values: pd.DataFrame, labels: Sequence[str], rows: Sequence[str], stem, of: str) -> str:
    """Every feature relative to its mean, sample by sample; returns the PNG's name."""
    import matplotlib.pyplot as plt

    ratio = values.div(values.mean(axis=1), axis=0)
    names = list(dict.fromkeys(labels))
    order = np.argsort([names.index(g) for g in labels], kind="stable")
    data = np.log2(ratio.where(ratio > 0)).iloc[:, order]
    figure, axis = plt.subplots(figsize=(3 + 0.24 * data.shape[1], 1.2 + 0.2 * len(data)))
    colours = plt.get_cmap("PuOr_r").copy()
    colours.set_bad("0.85")
    image = axis.imshow(np.ma.masked_invalid(data.to_numpy()), cmap=colours, vmin=-2, vmax=2, aspect="auto")
    axis.set_yticks(range(len(data)), rows, fontsize=7)
    axis.set_xticks(range(data.shape[1]), data.columns, rotation=90, fontsize=7)
    arranged = np.asarray(labels)[order]
    for name in names:
        place = np.flatnonzero(arranged == name)
        if place[0]:
            axis.axvline(place[0] - 0.5, color="black", lw=1)
        axis.text(place.mean(), -0.8, name, ha="center", va="bottom", fontsize=8)
    bar = figure.colorbar(image, ax=axis, shrink=min(1, 0.4 + 2 / len(data)), pad=0.02, extend="both")
    bar.set_label(f"log2 (sample / mean of {of})\ngrey: not detected", fontsize=7)
    bar.ax.tick_params(labelsize=7)
    saved = c.save_figure(figure, stem)
    plt.close(figure)
    return saved[1]


def tested(comparison: pd.DataFrame | None, feature: str) -> str:
    """The adjusted p of ``feature`` for the title of its panel; nothing where several pairs were compared."""
    if comparison is None or len(comparison[["group_1", "group_2"]].drop_duplicates()) != 1:
        return ""
    q = comparison.loc[comparison["feature"] == feature, "q"]
    if q.empty:
        return ""
    return f"\nadjusted {p_text(q.iloc[0])}" if np.isfinite(q.iloc[0]) else "\nnot tested"


def draw_groups(
    values: pd.DataFrame,
    labels: pd.Series,
    titles: Sequence[str],
    unit: str,
    stem,
    columns: int = 4,
    comparison: pd.DataFrame | None = None,
):
    """One small panel per feature: every sample as a point, the mean of each group as a line.

    With the ``comparison`` of two groups the title has its adjusted p.
    """
    import matplotlib.pyplot as plt

    if len(titles) != len(values):
        raise ValueError(f"{len(titles)} titles for {len(values)} features")
    titles = [title + tested(comparison, key) for title, key in zip(titles, values.index)]
    names = list(dict.fromkeys(labels))
    colours = c.group_colours(labels)
    columns = min(columns, len(values))
    lines = -(-len(values) // columns)
    figure, axes = plt.subplots(lines, columns, figsize=(1.9 * columns, 2.2 * lines), squeeze=False)
    for axis in axes.flat[len(values) :]:
        axis.set_visible(False)
    for axis, (key, row), title in zip(axes.flat, values.iterrows(), titles):
        for i, name in enumerate(names):
            points = row[labels.to_numpy() == name].to_numpy()
            place = i + np.linspace(-0.18, 0.18, len(points)) if len(points) > 1 else [i]
            axis.scatter(place, points, s=14, color=colours[name], alpha=0.8, lw=0, clip_on=False, zorder=3)
            axis.plot([i - 0.28, i + 0.28], [points.mean()] * 2, color="black", lw=1.2)
        axis.set_title(title, fontsize=8)
        axis.set_xticks(range(len(names)), names, fontsize=7, rotation=30 if len(names) > 2 else 0)
        axis.set_xlim(-0.5, len(names) - 0.5)
        low, high = min(0.0, row.min()), max(0.0, row.max())
        axis.set_ylim(low - 0.08 * (high - low), high + 0.08 * (high - low) + (1e-12 if high == low else 0))
        axis.tick_params(axis="y", labelsize=7)
        axis.spines[["top", "right"]].set_visible(False)
    figure.supylabel(unit, fontsize=8)
    figure.tight_layout()
    saved = c.save_figure(figure, stem)
    plt.close(figure)
    return saved[1]
