"""Diversity of the samples along soil properties: does it rise, fall, or is it highest in between?"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.interpolate import PchipInterpolator  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]), str(HERE)]
import community as c  # noqa: E402
import shape  # noqa: E402
from community import depth, figures, options  # noqa: E402
from community import redundancy as o  # noqa: E402
from community.factors import (  # noqa: E402
    LEAST_UNITS,
    Notes,
    about_repeats,
    coordinates,
    independent_units,
    strongest_first,
    tick_names,
)
from community.level import level  # noqa: E402
from community.text import both, quoted  # noqa: E402
from community.text import p as p_text  # noqa: E402

figures.style()

QUESTION = both(
    "样品内的多样性和哪些土壤性质有关：越高越多、越高越少，还是在中间最高？",
    "Which soil properties does the diversity of a sample go with, and does it rise, fall or peak in between?",
)
# Name in Chinese and English, label of an axis, digits
INDICES = {
    "richness": ("丰富度", "richness", "Richness (features)", 0),
    "shannon": ("Shannon 指数", "the Shannon index", "Shannon index (ln)", 2),
}
LEAST_FOR_SHAPE = 10
# Of the limit: an adjusted p beyond this part of it moves across with another draw of reads (measured in README.md)
NEAR = 0.6
SHOWN = 4  # factors with a sentence and a panel of their own
PEAK, VALLEY, RISES, FALLS, UNCLEAR = "peak", "valley", "rises", "falls", "unclear"


def diversity(table, counts):
    share = table / table.sum()
    logs = np.log(share.where(share > 0, 1.0))
    result = pd.DataFrame({"richness": (table > 0).sum(), "shannon": -(share * logs).sum()})
    return result if counts else result[["shannon"]]


def curve(values):
    """A factor as ranks and their squares, so that a relation may rise, fall or turn once."""
    x = shape.places(values)
    return np.column_stack([x, (x - 0.5) ** 2])


def dummies(labels):
    return o.basis(pd.get_dummies(labels).to_numpy(float))


class Survey:
    """Who may change places with whom in a test, and where the samples lie."""

    def __init__(self, labels, blocks, place, times, seed):
        self.labels, self.blocks, self.place = labels, blocks, place
        self.times, self.seed = times, seed

    def orders(self, rows, within=None):
        inner = None if within is None else within[rows]
        return o.shuffle_rows(int(rows.sum()), inner, self.times, np.random.default_rng(self.seed))

    def patterns_of(self, y, alpha):
        """The spatial patterns that this index follows; may have no column."""
        terms, _ = o.spatial_terms(*self.place.to_numpy().T)
        everyone = np.ones(len(y), dtype=bool)
        keep, most = min(terms.shape[1], len(y) // 2), max(1, len(y) // 5)
        chosen, _, _ = o.forward(terms[:, :keep], square(y), self.orders(everyone), alpha, None, most)
        return terms[:, chosen]

    def space(self, rows, terms):
        patterns = o.spatial_patterns(*self.place[rows].to_numpy().T)
        size = (self.times, patterns.shape[1])
        return o.Space(patterns, np.random.default_rng(self.seed).choice([-1.0, 1.0], size), terms[rows])


def square(y):
    y = y - y.mean()
    return np.outer(y, y)


def relation(y, values, survey):
    """One index with one factor, on the samples where the factor was measured."""
    rows = values.notna().to_numpy()
    row = {"samples": int(rows.sum()), "status": "tested"}
    if rows.sum() < LEAST_UNITS:
        return {**row, "status": "too_few_samples"}
    y, values = y[rows], values[rows].to_numpy(float)
    x, g = curve(values), square(y)
    given = None if survey.blocks is None else dummies(survey.blocks[rows])
    if o.basis(x, given).shape[1] == 0:
        return {**row, "status": "constant" if given is None else "constant_within_blocks"}
    if np.trace(g) <= 1e-12:
        return {**row, "status": "same_diversity_everywhere"}
    orders = survey.orders(rows, survey.blocks)
    found = o.fit(x, g, orders, given)
    rho, p = o.rank_correlations(
        y[:, None], values[:, None], orders, None if given is None else survey.blocks[rows]
    )
    row |= {"adjusted_r2": found.adjusted, "p": found.p, "spearman": rho[0, 0], "spearman_p": p[0, 0]}
    row["p_within_groups"] = within_groups(x, g, rows, survey)
    return row


def within_groups(x, g, rows, survey):
    """Is there still a relation when samples are only compared with others of their group?"""
    if survey.labels is None or survey.blocks is not None:
        return np.nan
    groups = pd.Series(survey.labels[rows])
    several = (groups.groupby(groups).transform("size") > 1).to_numpy()
    if groups[several].nunique() < 2 or several.sum() - groups[several].nunique() < LEAST_UNITS:
        return np.nan
    return o.fit(x, g, survey.orders(rows, survey.labels), dummies(groups)).p


def all_relations(indices, table, survey, terms, alpha):
    """``holds``: found, and also when nearness is allowed for where the places of the samples are known."""
    rows = [
        {"index": index, "factor": name, **relation(indices[index].to_numpy(float), table[name], survey)}
        for index in indices
        for name in table
    ]
    columns = (
        "index factor samples status adjusted_r2 p q p_beyond_space q_beyond_space holds p_within_groups"
    )
    result = pd.DataFrame(rows).reindex(columns=[*columns.split(), "spearman", "spearman_p"])
    result["q"] = c.adjust_pvalues(result["p"])
    result["holds"] = found = result["q"] <= alpha
    if survey.place is not None and found.any():
        for k, row in result[found].iterrows():
            known = table[row["factor"]].notna().to_numpy()
            x = curve(table.loc[known, row["factor"]])
            g = square(indices.loc[known, row["index"]].to_numpy(float))
            result.at[k, "p_beyond_space"] = o.spatial_p(x, g, survey.space(known, terms[row["index"]]))
        # Those not found are not tested again, but count among the tests: to leave them out would favour the others
        every = result["p_beyond_space"].where(found | result["p"].isna(), 1.0)
        result["q_beyond_space"] = np.where(found, c.adjust_pvalues(every), np.nan)
        result["holds"] = result["q_beyond_space"] <= alpha
    return result


def shapes(relations, indices, table, survey, terms, alpha):
    """For every relation that holds: does it turn, and where; else which way does it go on the whole?"""
    result = relations.copy()
    numbers = ["at_lowest", "at_highest", "at_turn", "turn_from", "turn_to", "before_p", "after_p"]
    numbers += ["turn_p", "turn_q"]
    result[["shape", "curve"]], result[numbers] = "", np.nan
    for k in result.index[result["holds"]]:
        rows = table[result.at[k, "factor"]].notna().to_numpy()
        values = table.loc[rows, result.at[k, "factor"]].to_numpy(float)
        y, x = (indices.loc[rows, result.at[k, "index"]].to_numpy(float), shape.places(values))
        smooth = shape.Smooth(x)
        fitted, _ = smooth(y)
        result.loc[k, ["at_lowest", "at_highest"]] = fitted[values.argmin()], fitted[values.argmax()]
        if survey.blocks is not None or len(y) < LEAST_FOR_SHAPE or len(np.unique(values)) < 3:
            continue
        held = terms.get(result.at[k, "index"])
        found = shape.turns(x, y, smooth, None if held is None else held[rows])
        if found:
            kind = min(found, key=lambda kind: found[kind].p)
            turn = found[kind]
            part = values[(x >= turn.start) & (x <= turn.end)]
            columns = ["at_turn", "turn_from", "turn_to", "before_p", "after_p", "turn_p"]
            result.loc[k, columns] = turn.level, part.min(), part.max(), turn.before, turn.after, turn.p
            result.at[k, "curve"] = kind
    result["turn_q"] = c.adjust_pvalues(result["turn_p"])
    for k, row in result[result["holds"]].iterrows():
        way = RISES if row["spearman"] > 0 else FALLS
        sure = row["spearman_p"] <= alpha and (row["at_highest"] > row["at_lowest"]) == (way == RISES)
        result.at[k, "shape"] = row["curve"] if row["turn_q"] <= alpha else way if sure else UNCLEAR
    return result


def beyond_strongest(relations, indices, table, survey, terms, alpha):
    """The other factors again, each allowing for the one that goes with this index best."""
    result = relations.assign(strongest="", p_beyond_strongest=np.nan)
    for index, part in relations[relations["holds"]].groupby("index", sort=False):
        best = strongest_first(part, len(table)).iloc[0]["factor"]
        result.loc[part.index, "strongest"] = best
        for k in part.index[part["factor"] != best]:
            name = part.at[k, "factor"]
            rows = table[[name, best]].notna().all(axis=1).to_numpy()
            if rows.sum() < LEAST_UNITS + 2:
                continue
            blocks = None if survey.blocks is None else dummies(survey.blocks[rows])
            given = o.basis(curve(table.loc[rows, best]), blocks)
            given = given if blocks is None else np.hstack([blocks, given])
            g = square(indices.loc[rows, index].to_numpy(float))
            space = None if index not in terms else survey.space(rows, terms[index])
            fit = o.fit(curve(table.loc[rows, name]), g, survey.orders(rows, survey.blocks), given, space)
            result.at[k, "p_beyond_strongest"] = fit.p
    result["q_beyond_strongest"] = c.adjust_pvalues(result["p_beyond_strongest"])
    return result


# --- figures -----------------------------------------------------------------------------------------------


def finish(figure, stem):
    files = c.save_figure(figure, stem)
    plt.close(figure)
    return files[1]


def spans_magnitudes(values):
    return values.min() > 0 and values.max() / np.median(values) > 8


def line(values, y, log):
    """The smooth curve, which is one of ranks, drawn through ten places with equal numbers of samples between."""
    x = shape.places(values)
    fitted, _ = shape.Smooth(x)(y)
    known, first = np.unique(x, return_index=True)
    at = known if len(known) < 10 else np.linspace(known[0], known[-1], 10)
    across = np.interp(at, known, np.log(values[first]) if log else values[first])
    along = np.linspace(across[0], across[-1], 200)
    return np.exp(along) if log else along, PchipInterpolator(across, np.interp(at, known, fitted[first]))(
        along
    )


def draw_relations(relations, indices, table, labels, names, alpha, stem):
    """Samples and the smooth curve, a column per factor; the curve only where a relation was found."""
    rows = list(indices.columns)
    figure, axes = plt.subplots(
        len(rows),
        len(names),
        figsize=(2.9 * len(names) + 1.2, 2.6 * len(rows) + 0.3),
        squeeze=False,
        sharey="row",
    )
    colours = c.group_colours(labels) if labels is not None else {None: "#0072B2"}
    for (i, index), (j, name) in ((a, b) for a in enumerate(rows) for b in enumerate(names)):
        axis = axes[i][j]
        row = relations[(relations["index"] == index) & (relations["factor"] == name)].iloc[0]
        known = table[name].notna()
        values, y = table.loc[known, name], indices.loc[known, index]
        log = spans_magnitudes(values)
        for group, colour in colours.items():
            mine = slice(None) if group is None else (labels[known.to_numpy()] == group).to_numpy()
            axis.scatter(
                values[mine],
                y[mine],
                s=16,
                color=colour,
                edgecolor=figures.EDGE,
                linewidth=0.3,
                label=group,
                zorder=2,
            )
        if row["shape"] in (PEAK, VALLEY):
            axis.axvspan(row["turn_from"], row["turn_to"], color="#BBBBBB", alpha=0.35, linewidth=0, zorder=0)
        if row["q"] <= alpha:
            look = {"color": "black"} if row["holds"] else {"color": "#888888", "linestyle": "--"}
            axis.plot(*line(values.to_numpy(float), y.to_numpy(float), log), linewidth=1.4, zorder=3, **look)
        if log:
            axis.set_xscale("log")
        title = f"adj. R² {100 * row['adjusted_r2']:.0f}%, adj. {p_text(row['q'])}"
        if row["status"] != "tested":
            title = "not tested"
        elif not row["q"] <= alpha:
            title = f"no relation found (adj. {p_text(row['q'])})"
        elif not row["holds"]:
            title = f"adj. R² {100 * row['adjusted_r2']:.0f}%, not beyond space"
        axis.set_title(title, loc="left", fontsize=8)
        if j == 0:
            axis.set_ylabel(INDICES[index][2])
        if i == len(rows) - 1:
            axis.set_xlabel(name)
    if labels is not None:
        axes[0][-1].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
    figure.tight_layout()
    return finish(figure, stem)


def by_strength(tested, total):
    """One row a factor, that of the index it goes with best."""
    best = tested.sort_values("adjusted_r2", ascending=False, kind="stable").drop_duplicates("factor")
    return strongest_first(best, total)


def draw_strength(relations, total, alpha, stem):
    tested = relations[relations["status"] == "tested"]
    ranked = by_strength(tested, total)[::-1]
    order = list(ranked["factor"])
    present = [index for index in INDICES if (tested["index"] == index).any()]
    figure, axis = plt.subplots(figsize=(5.6, 0.45 * len(order) + 1.3))
    height = 0.8 / len(present)
    for k, (index, colour) in enumerate(zip(present, ("#0072B2", "#E69F00"))):
        own = tested[tested["index"] == index].set_index("factor").reindex(order)
        y = np.arange(len(order)) + (0.5 * (len(present) - 1) - k) * height
        length = figures.bar_lengths(own["adjusted_r2"])
        axis.barh(y, length, height, color=colour, label=INDICES[index][2].split(" (")[0])
        for at, end, q, holds in zip(y, length, own["q"], own["holds"]):
            if q <= alpha:
                axis.text(end, at, " *" if holds else " (*)", va="center", ha="left")
    axis.axvline(0, color="black", linewidth=0.8)
    axis.set_yticks(range(len(order)), tick_names(ranked, total))
    axis.margins(x=0.08)
    lost = "   (*) but not beyond space" if ((tested["q"] <= alpha) & ~tested["holds"]).any() else ""
    axis.set_xlabel(f"Adjusted R² (%)   * adjusted p ≤ {alpha:g}{lost}")
    axis.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
    return finish(figure, stem)


# --- words -------------------------------------------------------------------------------------------------


def short(value):
    """Three significant digits without an exponent."""
    return f"{float(f'{value:.3g}'):,.10g}"


def about_all(relations, total, alpha, space):
    """Which factors go with diversity at all; with a map, first those that nearness does not explain away."""
    tested = relations[relations["status"] == "tested"]
    names = {index: INDICES[index][:2] for index in dict.fromkeys(tested["index"])}
    order = list(by_strength(tested, total)["factor"])
    values = {index: {} for index in names}
    for r in tested.itertuples():
        values[r.index_name][r.factor] = r.adjusted_r2
    found = tested[tested["q"] <= alpha]
    if found.empty:
        near = tested.loc[tested["q"].idxmin()]
        both_zh = "和".join(zh for zh, _ in names.values())
        return {
            "text": both(
                f"{len(order)} 个因子和{both_zh}都没有检出关系（最接近的是 {near['factor']} 和{names[near['index']][0]}，校正后 "
                f"{p_text(near['q'])}）。没有检出，不等于没有关系。",
                f"No factor of {len(order)} was found to go with {' or '.join(en for _, en in names.values())} "
                f"(closest: {near['factor']}, adjusted {p_text(near['q'])}); this does not show that there is no "
                "relation.",
            ),
            "values": values,
        }

    bent = []

    def told(rows, chosen, way):
        """``ph（丰富度 47%，Shannon 指数 38%，正相关）`` for every factor of ``chosen``."""
        zh, en = [], []
        for name in chosen:
            own = rows[rows["factor"] == name]
            shares = [(r.index_name, f"{100 * r.adjusted_r2:.0f}%") for r in own.itertuples()]
            parts = [f"{names[index][0]} {share}" for index, share in shares]
            parts_en = [f"{names[index][1].removeprefix('the ')} {share}" for index, share in shares]
            if way:
                signs = {np.sign(r.spearman) for r in own.itertuples() if r.spearman_p <= alpha}
                if len(signs) == 1:
                    up = signs.pop() > 0
                    parts.append("正相关" if up else "负相关")
                    parts_en.append("positive" if up else "negative")
                else:
                    bent.append(name)
            if (number := int(own["samples"].iloc[0])) < total:
                parts.append(f"只测了 {number} 个样品")
                parts_en.append(f"{number} samples only")
            zh.append(f"{name}（{'，'.join(parts)}）")
            en.append(f"{name} ({', '.join(parts_en)})")
        return "、".join(zh), ", ".join(en)

    holds = found[found["holds"]]
    least = holds.groupby("factor")["q_beyond_space" if space else "q"].min()
    stay = [name for name in order if name in least.index]
    clear = [name for name in stay if least[name] <= NEAR * alpha]
    edge = [name for name in stay if name not in clear]
    lost = [name for name in order if name in set(found["factor"]) and name not in stay]
    absent = [name for name in order if name not in stay and name not in lost]
    listed, listed_en = told(holds, clear, False)
    meant = "百分数是它一个能解释的变化（校正 R²）。"
    told_of = strongest_first(found.drop_duplicates("factor"), total)
    if told_of["few"].nunique() == 2:
        some_few = "、".join(told_of.loc[told_of["few"], "factor"])
        meant = f"百分数是它一个能解释的变化（校正 R²）；{some_few} 只在一部分样品里测了，不能和别的比大小。"
    if clear and not space:
        text = f"{len(order)} 个因子里有 {len(clear)} 个和多样性有关：{listed}。{meant}"
        text_en = f"{len(clear)} of {len(order)} factors go with diversity (adjusted R2): {listed_en}."
    elif clear:
        text = f"和多样性关系最明确的因子有 {len(clear)} 个，扣除地理位置的影响后仍然显著：{listed}。{meant}"
        text_en = f"Factors that go with diversity also beyond space (adjusted R2): {listed_en}."
    elif edge:
        text, text_en = "没有一个因子和多样性的关系称得上明确。", "No factor clearly goes with diversity."
    else:
        text = "扣除地理位置的影响后，没有一个因子和多样性的关系仍然显著。"
        text_en = "Beyond space, no factor goes with diversity."
    if edge:
        listed, listed_en = told(holds, edge, False)
        ps = "、".join(dict.fromkeys(p_text(least[name]) for name in edge))
        text += (
            f"{'另有' if clear else '有'} {len(edge)} 个{'扣除后也还显著，但只是' if space else ''}刚过界限：{listed}，校正后 {ps}。换一次"
            f"随机抽取就可能不显著，不要当成定论。{'' if clear else meant}"
        )
        text_en += (
            f" Barely significant, and with another draw of reads perhaps not: {listed_en}; adjusted {ps}."
        )
    if lost:
        listed, listed_en = told(found, lost, True)
        text += f"单独看显著、扣除后不显著的{'还' if stay else ''}有 {len(lost)} 个：{listed}。"
        if bent:
            text += f"{'、'.join(bent)} 不是一直升或一直降，形状见图。"
        text += "这些关系可能只是因为离得近的地方多样性和土壤都相似，也可能是样品太少，分不开。"
        text_en += f" Only without allowing for space: {listed_en}."
    if absent:
        text += f"没有检出关系的：{'、'.join(absent)}。"
    return {"text": both(text, text_en), "values": values}


def about_strongest(relations, total, alpha):
    """What the other factors add to the one that goes best with an index; None if there is no other."""
    told, told_en = [], []
    for index, own in relations[relations["holds"]].groupby("index", sort=False):
        others = own[own["p_beyond_strongest"].notna()]
        if others.empty:
            continue
        zh, en, _, _ = INDICES[index]
        best = strongest_first(own, total).iloc[0]["factor"]
        more = others.loc[others["q_beyond_strongest"] <= alpha, "factor"]
        rest = others.loc[~others["factor"].isin(more), "factor"]
        parts = [f"{'、'.join(more)} 还能再解释一部分"] if len(more) else []
        parts += [f"{'、'.join(rest)} 没有再检出关系，可能只是跟着 {best} 一起变"] if len(rest) else []
        told.append(f"{zh}，扣除解释最多的 {best} 以后，{'；'.join(parts)}")
        told_en.append(f"{en} beyond {best}, the strongest: {', '.join(more) or 'none'}")
    if not told:
        return None
    return {
        "text": both(
            f"几个因子会一起变，所以又扣除最强的一个再看。{'。'.join(told)}。",
            f"Relations that remain once the strongest factor is allowed for: {'; '.join(told_en)}.",
        ),
        "values": {},
    }


def one_shape(row, alpha):
    """What one index does along one factor."""
    zh, en, _, digits = INDICES[row["index"]]
    if not row["q"] <= alpha:
        return f"{zh}没有检出关系", f"no relation of {en} was found"
    if not row["holds"]:
        return (f"{zh}的关系扣除地理位置后不显著", f"the relation of {en} does not hold beyond space")
    low, middle, high = (f"{row[k]:,.{digits}f}" for k in ("at_lowest", "at_turn", "at_highest"))
    peak = row["curve"] == PEAK
    most, most_en, away = ("高", "highest", "降") if peak else ("低", "lowest", "升")
    a, b = short(row["turn_from"]), short(row["turn_to"])
    where, where_en = (f"{a} 到 {b}", f"{a} to {b}") if a != b else (a, a)
    if row["shape"] in (PEAK, VALLEY):
        return (
            f"{zh}在中间最{most}：{where} 一带约 {middle}，往最小值那头{away}到约 {low}，往最大值那头{away}到约 {high}",
            f"{en} is {most_en} in between, about {middle} around {where_en}, against {low} at the low and {high} "
            "at the high end",
        )
    if row["shape"] == UNCLEAR:
        text, text_en = f"{zh}和它有关，但看不清是升还是降", f"{en} goes with it in no clear direction"
    else:
        way, way_en = ("升高", "rises") if row["shape"] == RISES else ("降低", "falls")
        text = f"{zh}总体上随它{way}，从约 {low} 到约 {high}"
        text_en = f"{en} {way_en} on the whole, from {low} to {high}"
    if row["curve"]:
        # Which of the two sides is in doubt decides what else the curve may be
        first, second = ("之前的上升", "再往上的下降") if peak else ("之前的下降", "再往上的回升")
        doubt = [k for k in ("before", "after") if not row[f"{k}_p"] <= alpha]
        why = f"两边单独看都显著，和其他检验一起校正后不显著（{p_text(row['turn_q'])}）"
        if doubt:
            sides = {"before": first, "after": second}
            why = "，".join(
                f"{sides[k]}不显著" + (f"（{p_text(row[f'{k}_p'])}）" if row[f"{k}_p"] < 1 else "")
                for k in doubt
            )
        other = {
            ("after",): f"，还是{'升' if peak else '降'}到头以后持平",
            ("before",): f"，还是先持平、后{'降低' if peak else '升高'}",
        }.get(tuple(doubt), "")
        text += f"；曲线在 {where} 一带最{most}（约 {middle}），{why}，所以"
        text += f"分不清是在中间最{most}{other}" if other else f"不能肯定是在中间最{most}"
        text_en += f" (the curve is {most_en} around {where_en}, about {middle}, but not significantly so on both sides)"
    return text, text_en


def about_factor(name, relations, values, group, alpha):
    own = relations[(relations["factor"] == name) & (relations["status"] == "tested")]
    parts = [one_shape(row, alpha) for _, row in own.iterrows()]
    low, high, known = short(values.min()), short(values.max()), int(values.notna().sum())
    seen, seen_en = (
        (f"，只有 {known} 个样品测了", f", {known} samples only") if known < len(values) else ("", "")
    )
    text = f"{name}（{low} 到 {high}{seen}）：{'。'.join(zh for zh, _ in parts)}。"
    text_en = f"{name} ({low} to {high}{seen_en}): {'; '.join(en for _, en in parts)}."
    holds = own[own["holds"]]
    inside = holds.loc[holds["adjusted_r2"].idxmax(), "p_within_groups"]
    if np.isfinite(inside):
        if inside <= alpha:
            text += f"只在同一组（{group}）的样品之间比，关系也在（{p_text(inside)}）。"
            text_en += f" It also holds among samples of one {group} ({p_text(inside)})."
        else:
            text += (
                f"但只在同一组（{group}）的样品之间比，就看不出来了（{p_text(inside)}）：可能只是各组的 {name} "
                "和多样性都不同，也可能是组内差别太小、样品太少。"
            )
            text_en += (
                f" Among samples of one {group} it is not seen ({p_text(inside)}): the groups may simply differ in "
                "both, or vary too little inside."
            )
    shown = {r["index"]: r["shape"] for _, r in own.iterrows() if r["shape"]}
    return {"text": both(text, text_en), "values": {"factor": name, **shown, "p_within_groups": inside}}


def caption(drawn, some_left_out, alpha):
    """Only what can be seen in this figure is explained."""
    found = drawn["q"] <= alpha
    parts = ["多样性沿土壤性质怎么变，每个点是一个样品"]
    if (found & drawn["holds"]).any():
        parts.append("黑线是平滑曲线")
    if (found & ~drawn["holds"]).any():
        parts.append("灰虚线是扣除地理位置的影响后不显著的关系")
    if (~found).any():
        parts.append("没有线的没检出关系")
    if drawn["shape"].isin([PEAK, VALLEY]).any():
        parts.append("灰带是最高（或最低）的一段")
    if some_left_out:
        parts.append("只画了关系最强的几个因子")
    return "；".join(parts)


def about_untested(relations, notes):
    reasons = {
        "too_few_samples": (f"有数据的样品不到 {LEAST_UNITS} 个", "measured in too few samples"),
        "constant": ("在所有样品里都一样", "the same in all samples"),
        "constant_within_blocks": ("在每个区组内都一样，区组内没法检验", "constant within every block"),
    }
    for status, (zh, en) in reasons.items():
        names = list(dict.fromkeys(relations.loc[relations["status"] == status, "factor"]))
        if names:
            notes.say(f"{'、'.join(names)} 没有检验：{zh}。", f"Not tested, {en}: {', '.join(names)}.")
    for index in dict.fromkeys(relations.loc[relations["status"] == "same_diversity_everywhere", "index"]):
        zh, en, _, _ = INDICES[index]
        notes.say(f"{zh}在所有样品里都一样，没有检验。", f"Not tested, the same in all samples: {en}.")


def refuse(out, settings, notes):
    c.write_summary(
        out / "summary.json",
        module="diversity_environment",
        question=QUESTION,
        method=both("没有进行检验。", "No test was made."),
        findings=[],
        limits=notes,
        settings=settings,
        state=c.NOT_APPLICABLE,
    )


def main(argv=None):
    inputs, settings, out = c.start(__file__, argv)
    abundance = c.read_abundance(inputs["abundance"])
    groups = c.read_groups(inputs["groups"], abundance.columns)
    notes, alpha = Notes(), options.number(settings, "alpha", 0, 1)
    places = [settings["latitude"], settings["longitude"]]
    wanted = [name for name in dict.fromkeys(settings["variables"]) if name not in places]
    if not wanted:
        notes.say(
            "分组表里没有环境因子（数字列）。请补上 pH、有机碳、含水量等列，每个样品一个数。",
            "No soil property was given; add numeric columns to the groups table.",
        )
        return refuse(out, settings, notes)
    c.numeric_variables(groups, wanted)  # a cell that is no number is named here, before samples are merged
    block, unit, group = (options.column(settings, key) for key in ("block", "unit", "group"))
    for column in filter(None, (block, unit, group)):
        c.group_labels(groups, column)
    reads = None if settings["depth"] is None else options.whole(settings, "depth")
    times, seed = (options.whole(settings, "permutations", 99), options.whole(settings, "seed", 0))

    counts = depth.is_counts(abundance)
    abundance, groups, block, group = independent_units(
        abundance, groups, wanted, block, group, counts, notes, unit
    )
    levelled = level(abundance, None if group is None else groups[group], reads, counts)
    notes += levelled.notes
    groups = groups.loc[levelled.abundance.columns]
    table, place = (c.numeric_variables(groups, wanted), coordinates(groups, settings, notes))
    if block is None and unit is None:
        about_repeats(groups, table, {*wanted, *places, group}, notes)
    if len(table) < LEAST_UNITS:
        notes.say(
            f"只有 {len(table)} 个独立样品，少于 {LEAST_UNITS} 个，没法可靠检验。请增加独立的采样点。",
            f"Only {len(table)} independent samples; at least {LEAST_UNITS} are needed.",
            first=True,
        )
        return refuse(out, settings, notes)
    if place is not None and block is not None:
        notes.say(
            f"有 {quoted(block)} 时只在 {quoted(block)} 内比较，没有另外扣除地理位置的影响。",
            "With blocks, samples are compared within blocks; space was not allowed for separately.",
        )
        place = None

    # One draw at one depth: only then may samples of different depth change places in a permutation
    indices = diversity(levelled.drawn(seed), counts)
    survey = Survey(
        None if group is None else groups[group].to_numpy(),
        None if block is None else groups[block].to_numpy(),
        place,
        times,
        seed,
    )
    terms = {}
    if place is not None:
        terms = {k: survey.patterns_of(y.to_numpy(float), alpha) for k, y in indices.items() if np.ptp(y) > 0}
    relations = all_relations(indices, table, survey, terms, alpha)
    relations = shapes(relations, indices, table, survey, terms, alpha)
    relations = beyond_strongest(relations, indices, table, survey, terms, alpha)
    about_untested(relations, notes)
    whole = indices.join(table).reset_index(names="sample")
    if group is not None:
        whole.insert(1, group, survey.labels)
    c.write_table(out / "diversity.tsv", whole.round({"shannon": 6}))
    c.write_table(out / "relations.tsv", relations)
    tested = relations[relations["status"] == "tested"]
    if tested.empty:
        return refuse(out, settings, notes)

    strength = list(by_strength(tested, len(table))["factor"])
    clear = [n for n in strength if tested.loc[tested["factor"] == n, "holds"].any()]
    found = [n for n in strength if (tested.loc[tested["factor"] == n, "q"] <= alpha).any()]
    shown = list(dict.fromkeys([*clear, *found]))[:SHOWN] or strength[: SHOWN - 1]
    findings = [
        about_all(relations.assign(index_name=relations["index"]), len(table), alpha, place is not None)
    ]
    findings += [about_factor(name, relations, table[name], group, alpha) for name in clear[:SHOWN]]
    if told := about_strongest(relations, len(table), alpha):
        findings.append(told)
    labels = None if group is None else groups[group]
    none, none_en = figures.without_bar(tested["adjusted_r2"])
    drawings = [
        (
            draw_relations(relations, indices, table, labels, shown, alpha, out / "relations"),
            caption(relations[relations["factor"].isin(shown)], len(shown) < len(strength), alpha),
            "Diversity along soil properties: smooth curves, and in grey where it is highest or lowest",
        ),
        (
            draw_strength(relations, len(table), alpha, out / "strength"),
            "每个因子单独能解释多少多样性的变化（校正 R²），* 是校正后显著"
            + ("；(*) 是扣除地理位置的影响后不显著" if place is not None else "")
            + none,
            f"Variation in diversity that goes with each factor{none_en}",
        ),
    ]
    about_meaning(notes, relations, table, levelled, counts, place, block, len(clear) > SHOWN)
    c.write_summary(
        out / "summary.json",
        module="diversity_environment",
        question=QUESTION,
        method=method(levelled, counts, times, block, place is not None),
        findings=findings,
        limits=notes,
        tables=[
            {
                "file": "relations.tsv",
                "title": both("每个因子和每个指数的关系", "Every factor with every index"),
            },
            {
                "file": "diversity.tsv",
                "title": both("每个样品的多样性和土壤性质", "Diversity and factors by sample"),
            },
        ],
        figures=[{"file": file, "title": both(zh, en)} for file, zh, en in drawings],
        settings=settings,
    )


def method(levelled, counts, times, block, space):
    first = "由相对丰度计算 Shannon 指数（自然对数）"
    first_en = "The Shannon index (natural logarithm) was calculated from relative abundance"
    if counts:
        first = (
            f"每个样品随机抽 {levelled.reads:,} 条 reads，数出类群数（丰富度），计算 Shannon 指数（自然对数）"
        )
        first_en = (
            f"Richness and the Shannon index (natural logarithm) were taken from {levelled.reads:,} reads drawn "
            "from every sample"
        )
    how = f"只在 {quoted(block)} 内置换；" if block else ""
    how_en = f" within {quoted(block, zh=False)}" if block else ""
    turned = (
        ""
        if block
        else (
            "对找到的关系，再在平滑曲线的最高（最低）处分成两段，两段的斜率方向相反而且都显著，才说“在中间最高（最低）”"
            "（Simonsohn 2018 的两条线检验，误差用 HC3）。"
        )
    )
    turned_en = (
        ""
        if block
        else (
            " A peak or valley was only claimed where two lines, before and after the extreme of a smooth curve, had "
            "significant slopes of opposite sign (two-lines test of Simonsohn 2018, HC3 errors)."
        )
    )
    beyond = "“扣除地理位置”用保持空间自相关的随机替代数据检验（Moran 谱随机化）。" if space else ""
    beyond_en = " Space was allowed for by Moran spectral randomisation." if space else ""
    return both(
        f"{first}。每个因子换成秩，用秩和秩的平方去解释多样性，{times} 次置换检验，{how}R² 为校正值，全部 p 值一起用 "
        f"Benjamini-Hochberg 法校正。{turned}{beyond}",
        f"{first_en}. Each factor was entered as its rank and the square of it and tested with {times} "
        f"permutations{how_en}; R2 is adjusted, p values by Benjamini-Hochberg over all tests.{turned_en}{beyond_en}",
    )


def about_meaning(notes, relations, table, levelled, counts, place, block, more):
    notes.say(
        "这些都是相关，说明不了谁引起谁；而且只在采到的范围内成立，范围以外怎么变不知道。",
        "These are associations, not causes, and hold only within the range that was sampled.",
        first=True,
    )
    if counts:
        notes.say(
            f"丰富度是 {levelled.reads:,} 条 reads 里测到的类群数，不是土壤里真实的物种数。这里只看一次随机抽取，所以和"
            "“样品内多样性”那项分析的数差一点；校正后 p 接近 0.05 的，换一次抽取可能就不一样，不要当成定论。",
            f"Richness counts the features among {levelled.reads:,} reads, not the species in the soil. It comes from one "
            "random draw and so differs slightly from the table of alpha_diversity; relations close to the limit may "
            "change in another draw.",
        )
    if place is None and block is None:
        notes.say(
            "没有用上经纬度，不能排除“离得近所以又像、土壤又一样”造成的假关系。",
            "Without coordinates, relations caused by nearness alone cannot be excluded.",
        )
    straight = relations["shape"].isin([RISES, FALLS, UNCLEAR]).any()
    if straight and block is not None:
        notes.say(
            "有区组时只看总体是升是降，没有检验中间是不是最高。",
            "With blocks only the overall direction was judged, not whether there is a peak.",
        )
    elif straight and len(table) < 40:
        notes.say(
            "没有说“在中间最高”，不等于没有：样品少的时候常常查不出来（在模拟里，20 个样品大约只查出三分之一，40 个查出"
            "八成）。请看图里的点和曲线。",
            "That no peak is claimed does not show there is none: in simulations about a third were found with 20 "
            "samples and four fifths with 40. Look at the points and curves.",
        )
    if more:
        notes.say(
            f"有关系的因子不止 {SHOWN} 个，这里只写了解释最多的 {SHOWN} 个，其余见 relations.tsv。",
            f"Only the {SHOWN} strongest factors are described; see relations.tsv for the others.",
        )


if __name__ == "__main__":
    try:
        main()
    except c.TableError as error:
        raise SystemExit(f"diversity_environment: {error}") from None
