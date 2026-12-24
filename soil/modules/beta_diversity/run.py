"""Differences in composition between samples, and whether the groups explain them."""

import itertools
import math
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist, squareform

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import community as c  # noqa: E402
from community import depth, design, figures, ordination, permanova  # noqa: E402
from community.text import both, p, some  # noqa: E402

figures.style()

BRAY, JACCARD, AITCHISON = "bray_curtis", "jaccard", "aitchison"
# Name, what it looks at (zh, en).
MEASURES = {
    BRAY: ("Bray-Curtis", "主要看丰度高的类群", "mostly the abundant taxa"),
    JACCARD: ("Jaccard", "只看有没有，不看多少", "presence only, not amounts"),
    AITCHISON: ("Aitchison", "看类群之间的比例", "ratios between taxa"),
}
ALL = "all groups"
MARKERS = "osD^vPX*"


def between(table, measure, zero=1.0):
    """Condensed distances between the columns of ``table``; ``zero`` is added to every cell before logs."""
    rows = table.T
    if measure == BRAY:
        return pdist(rows / rows.sum(axis=1, keepdims=True), "braycurtis")
    if measure == JACCARD:
        seen = (rows > 0).astype(float)
        shared = seen @ seen.T
        size = np.diag(shared)
        return squareform(1 - shared / (size[:, None] + size[None, :] - shared), checks=False)
    logs = np.log(rows + zero)
    return pdist(logs - logs.mean(axis=1, keepdims=True), "euclidean")


def distances(counts, reads, draws, seed):
    """Mean distance over ``draws`` random subsamples of ``reads`` reads per sample (as vegan's avgdist)."""
    counts = counts[counts.sum(axis=1) > 0]
    if (counts.sum(axis=0) == reads).all():
        draws = 1
    total = dict.fromkeys(MEASURES, 0.0)
    for draw in range(draws):
        rng = np.random.default_rng([seed, draw])
        table = np.column_stack([depth.subsample(column, reads, rng) for column in counts.T]).astype(float)
        table = table[table.sum(axis=1) > 0]
        for measure in MEASURES:
            total[measure] = total[measure] + between(table, measure)
    return {measure: squareform(value / draws) for measure, value in total.items()}


def of_shares(abundance):
    """Without counts depth cannot be levelled: presence means nothing then, so no Jaccard. Zeros take half of
    the smallest share in the table before logs."""
    share = (abundance / abundance.sum()).to_numpy()
    share = share[share.sum(axis=1) > 0]
    filled = np.where(share > 0, share, share[share > 0].min() / 2)
    return {
        BRAY: squareform(between(share, BRAY)),
        AITCHISON: squareform(between(filled, AITCHISON, 0.0)),
    }


def analyse(distance, labels, block, settings):
    options = {"permutations": int(settings["permutations"]), "seed": int(settings["seed"])}
    square = distance
    tested = labels.isin([g for g, n in labels.value_counts().items() if n >= permanova.MINIMUM]).to_numpy()
    kept, inside = labels[tested], None if block is None else block[tested]
    part = square[np.ix_(tested, tested)]
    names = list(dict.fromkeys(kept))
    result = {"overall": permanova.permanova(part, kept, inside, **options), "pairs": {}}
    spread = permanova.scatter(square, labels)
    result["scatter"] = spread
    result["dispersion"] = permanova.dispersion(part, kept, inside, **options)[1]
    if len(names) > 2:
        for a, b in itertools.combinations(names, 2):
            two = kept.isin([a, b]).to_numpy()
            result["pairs"][a, b] = permanova.permanova(
                part[np.ix_(two, two)], kept[two], None if inside is None else inside[two], **options
            )
        for test, value in zip(
            result["pairs"].values(), design.holm([test.p for test in result["pairs"].values()])
        ):
            test.adjusted = float(value)
    points, share = ordination.pcoa(square)
    result["pcoa"] = np.pad(points[:, :2], ((0, 0), (0, max(0, 2 - points.shape[1]))))
    result["share"] = np.pad(share[:2], (0, max(0, 2 - len(share))))
    if len(labels) >= 4:
        result["nmds"], result["stress"] = ordination.nmds(square, seed=options["seed"])
    return result


def draw(results, labels, block, stem):
    colours = c.group_colours(labels)
    kinds = [] if block is None else list(dict.fromkeys(block))
    if len(kinds) > len(MARKERS):
        kinds = []
    shown = [method for method in ("pcoa", "nmds") if all(method in result for result in results.values())]
    figure, axes = plt.subplots(
        len(shown), len(results), figsize=(3.1 * len(results) + 1.5, 3.0 * len(shown)), squeeze=False
    )
    for column, (measure, result) in enumerate(results.items()):
        for row, method in enumerate(shown):
            axis, points = axes[row, column], result[method]
            for name, colour in colours.items():
                rows = np.flatnonzero((labels == name).to_numpy())
                middle = points[rows].mean(axis=0)
                if len(rows) > 2:
                    for i in rows:
                        axis.plot(*zip(middle, points[i]), color=colour, linewidth=0.6, alpha=0.5, zorder=1)
                for i in rows:
                    marker = MARKERS[kinds.index(block.iloc[i])] if kinds else "o"
                    axis.scatter(
                        *points[i],
                        s=30,
                        color=colour,
                        marker=marker,
                        edgecolor="white",
                        linewidth=0.5,
                        zorder=2,
                    )
            axis.margins(0.1)
            axis.set_aspect("equal", adjustable="datalim")  # distances in the picture are distances
            axis.locator_params(nbins=5)
            if method == "pcoa":
                axis.set_title(MEASURES[measure][0])
                axis.set_xlabel(f"PCoA 1 ({100 * result['share'][0]:.1f}%)")
                axis.set_ylabel(f"PCoA 2 ({100 * result['share'][1]:.1f}%)")
                axis.axhline(0, color="#DDDDDD", linewidth=0.7, zorder=0)
                axis.axvline(0, color="#DDDDDD", linewidth=0.7, zorder=0)
            else:
                axis.set(xlabel="NMDS 1", ylabel="NMDS 2")
                axis.set_title(f"stress = {result['stress']:.3f}", fontsize=8.5, loc="right")
    figure.tight_layout()
    handles = [plt.Line2D([], [], color=v, marker="o", ls="", label=k) for k, v in colours.items()]
    legends = [("Group", handles)]
    if kinds:
        shapes = [
            plt.Line2D([], [], color="#777777", marker=MARKERS[i], ls="", label=str(name))
            for i, name in enumerate(kinds)
        ]
        legends.append(("Block", shapes))
    top = 0.97
    for title, handles in legends:
        figure.legend(
            handles=handles,
            title=title,
            bbox_to_anchor=(1.0, top),
            loc="upper left",
            borderaxespad=0,
            alignment="left",
        )
        top -= (0.21 * (len(handles) + 1) + 0.15) / figure.get_figheight()
    files = c.save_figure(figure, stem)
    plt.close(figure)
    return files


def finding(measure, result, labels):
    name, zh, en = MEASURES[measure]
    test, spread = result["overall"], result["dispersion"]
    sizes = labels.value_counts()
    values = {
        "measure": measure,
        "r2": test.r2,
        "p_adjusted": test.adjusted,
        "smallest_possible_p": test.smallest_p,
    }
    head_zh, head_en = f"{name} 距离（{zh}）：", f"{name} distances ({en}): "
    if test.state == permanova.UNREACHABLE:
        return {
            "text": both(
                f"{head_zh}分组占全部差异的 {100 * test.r2:.0f}%，但样品太少，置换检验最小只能得到 "
                f"{p(test.smallest_p)}，差别再大也不可能显著，所以下不了结论。",
                f"{head_en}the groups account for {100 * test.r2:.0f}% of all variation, but with so few samples the "
                f"permutation test cannot go below {p(test.smallest_p)}; no difference, however large, could be "
                "significant, so this stays open.",
            ),
            "values": values,
        }
    if test.adjusted >= 0.05:
        return {
            "text": both(
                f"{head_zh}没有检出组间差异（PERMANOVA，校正后 {p(test.adjusted)}，R² = {test.r2:.2f}）。"
                "没有检出不等于各组相同。",
                f"{head_en}no difference between groups was detected (PERMANOVA, adjusted {p(test.adjusted)}, "
                f"R2 = {test.r2:.2f}). That does not show that the groups are equal.",
            ),
            "values": values,
        }
    text_zh = f"{head_zh}各组的群落不同（PERMANOVA，校正后 {p(test.adjusted)}），分组占全部差异的 {100 * test.r2:.0f}%。"
    text_en = (
        f"{head_en}the groups differ (PERMANOVA, adjusted {p(test.adjusted)}) and account for "
        f"{100 * test.r2:.0f}% of all variation."
    )
    values["dispersion_p"] = spread.p
    if spread.state == permanova.TESTED and spread.p < 0.05:
        means = pd.Series(result["scatter"]).groupby(labels.to_numpy(), sort=False).mean()
        wide, tight = means.idxmax(), means.idxmin()
        values["scatter"] = means.to_dict()
        equal = sizes.nunique() == 1
        text_zh += (
            f"但各组内部的离散程度也不同（PERMDISP {p(spread.p)}，{wide} 最散，{tight} 最集中），所以这个显著可能"
            "来自离散度，不一定是组成变了。"
        )
        text_en += (
            f" But the groups also scatter unequally (PERMDISP {p(spread.p)}; {wide} most, {tight} least), so the "
            "result may come from the spread and not from a shift of composition."
        )
        if equal:
            text_zh += "各组样品数相同时这种影响较小，请看排序图里各组的中心是不是分开。"
            text_en += " With equal group sizes that effect is small; look whether the centres are apart in the plots."
        elif sizes[wide] <= sizes[tight]:
            text_zh += "而且最散的组样品数不多于最集中的组，这种情况 p 值会偏小，不能直接引用。"
            text_en += " The group that scatters most has no more samples than the tightest one, which makes p too small."
    elif spread.state == permanova.TESTED:
        text_zh += f"没有检出组内离散度的差别（PERMDISP {p(spread.p)}；样品少时这个检验不灵敏），差异更可能来自组成本身。"
        text_en += (
            f" No difference in spread was detected (PERMDISP {p(spread.p)}; not a sensitive test with few samples), "
            "which points to a shift of composition."
        )
    else:
        text_zh += "样品太少，查不了组内离散度是否相同，差异也可能来自离散度。"
        text_en += " Too few samples to check the spread within groups, which may be behind the difference."
    if result["pairs"]:
        apart = [pair for pair, pair_test in result["pairs"].items() if pair_test.adjusted < 0.05]
        count = len(result["pairs"])
        lowest = min(pair_test.smallest_p for pair_test in result["pairs"].values()) * count
        if apart:
            text_zh += f"两两比较（Holm 校正）不同的有：{some([f'{a} 与 {b}' for a, b in apart], 12)}。"
            text_en += f" Pairs that differ (Holm): {some([f'{a} and {b}' for a, b in apart], 12, zh=False)}."
            values["pairs"] = [list(pair) for pair in apart]
        elif lowest >= 0.05:
            text_zh += (
                f"两两比较做不出结论：每对的样品太少，校正后的 p 最小也有 {min(lowest, 1):.2f}，不可能显著。"
            )
            text_en += f" Pairs stay open: with so few samples each the adjusted p cannot go below {min(lowest, 1):.2f}."
            values["smallest_possible_pair_p"] = min(lowest, 1)
        else:
            text_zh += "两两比较没有哪一对单独达到显著。"
            text_en += " No single pair reaches significance."
    return {"text": both(text_zh, text_en), "values": values}


def main(argv=None):
    inputs, settings, out = c.start(__file__, argv)
    abundance = c.read_abundance(inputs["abundance"])
    groups = c.read_groups(inputs["groups"], abundance.columns)
    columns = {
        key: None if settings[key] is None else str(settings[key]) for key in ("group", "block", "unit")
    }
    if abundance.to_numpy().max() <= 1 and set(np.unique(abundance.to_numpy())) <= {0.0, 1.0}:
        raise c.TableError(f"{inputs['abundance']}: only 0 and 1; this needs abundances, not presence")
    counts = depth.is_counts(abundance)
    data = design.independent_samples(abundance, groups, **columns, counts=counts)
    totals = data.abundance.sum()
    if counts:
        reads, shallow = depth.common_depth(totals, settings["depth"])
        kept = data.abundance.drop(columns=shallow)
    else:
        if settings["depth"] is not None:
            raise c.TableError("depth needs read counts, and this table holds fractions or normalised values")
        reads, shallow, kept = None, [], data.abundance
    labels = data.labels[kept.columns]
    block = None if data.block is None else data.block[kept.columns]
    if kept.shape[1] < 3:
        raise c.TableError(f"only {kept.shape[1]} samples are left to compare; distances need at least 3")
    if counts:
        matrices = distances(
            kept.to_numpy().astype(np.int64), reads, int(settings["draws"]), int(settings["seed"])
        )
    else:
        matrices = of_shares(kept)

    results = {measure: analyse(matrix, labels, block, settings) for measure, matrix in matrices.items()}
    adjusted = c.adjust_pvalues([result["overall"].p for result in results.values()])
    for result, value in zip(results.values(), adjusted):
        result["overall"].adjusted = float(value)
    write_tables(out, results, matrices, labels, block)
    picture = draw(results, labels, block, out / "ordination")

    possible = [result["overall"].state != permanova.TOO_FEW for result in results.values()]
    findings = (
        [finding(measure, result, labels) for measure, result in results.items()] if all(possible) else []
    )
    tables = [
        ("permanova.tsv", "组间差异的检验（PERMANOVA）", "Tests between groups (PERMANOVA)"),
        ("dispersion.tsv", "组内离散度（PERMDISP）", "Spread within groups (PERMDISP)"),
        ("coordinates.tsv", "排序图坐标", "Coordinates of the ordinations"),
        *(
            (f"distance_{m}.tsv", f"{MEASURES[m][0]} 距离矩阵", f"{MEASURES[m][0]} distances")
            for m in matrices
        ),
    ]
    c.write_summary(
        out / "summary.json",
        module="beta_diversity",
        state=c.COMPLETED if findings else c.NOT_APPLICABLE,
        question=both(
            "各组的群落组成是不是不同？差别来自组成本身，还是有的组内部更杂？",
            "Do the groups differ in community composition, and is that a shift of composition or a difference in "
            "spread?",
        ),
        method=method(counts, reads, block, settings),
        findings=findings,
        limits=[
            *data.notes,
            *explain(settings, counts, reads, shallow, totals, data, labels, results, findings),
        ],
        tables=[{"file": name, "title": both(zh, en)} for name, zh, en in tables],
        figures=[{"file": picture[1], "title": both("PCoA 和 NMDS 排序图", "PCoA and NMDS ordinations")}],
        settings=settings,
    )


def write_tables(out, results, matrices, labels, block):
    tests, spreads, places = [], [], []
    for measure, result in results.items():
        named = {ALL: result["overall"], **{f"{a} vs {b}": t for (a, b), t in result["pairs"].items()}}
        for name, test in named.items():
            tests.append(
                {
                    "distance": measure,
                    "comparison": name,
                    "state": test.state,
                    "samples": test.n,
                    "F": test.f,
                    "df1": test.df1,
                    "df2": test.df2,
                    "R2": test.r2,
                    "omega2": test.omega2,
                    "block_R2": test.block_r2,
                    "p": test.p,
                    "p_adjusted": test.adjusted,
                    "permutations": test.permutations,
                    "all_permutations": test.exact,
                    "smallest_possible_p": test.smallest_p,
                }
            )
        spread = result["dispersion"]
        scatter = pd.Series(result["scatter"], index=labels.index)
        for name in dict.fromkeys(labels):
            spreads.append(
                {
                    "distance": measure,
                    "group": name,
                    "samples": int((labels == name).sum()),
                    "mean_distance_to_median": scatter[labels == name].mean(),
                    "state": spread.state,
                    "F": spread.f,
                    "df1": spread.df1,
                    "df2": spread.df2,
                    "p": spread.p,
                    "smallest_possible_p": spread.smallest_p,
                }
            )
        for method in ("pcoa", "nmds"):
            if method not in result:
                continue
            part = pd.DataFrame(
                {"distance": measure, "method": method.upper().replace("PCOA", "PCoA")}, labels.index
            )
            part.insert(2, "sample", labels.index)
            part.insert(3, "group", labels.to_numpy())
            if block is not None:
                part.insert(4, "block", block.to_numpy())
            part["axis1"], part["axis2"] = result[method].T.round(9)
            part["axis1_percent"], part["axis2_percent"] = (
                100 * result["share"] if method == "pcoa" else (math.nan, math.nan)
            )
            part["stress"] = round(result["stress"], 9) if method == "nmds" else math.nan
            places.append(part)
        matrix = pd.DataFrame(matrices[measure], index=labels.index, columns=labels.index)
        matrix.index.name = "sample"
        c.write_table(out / f"distance_{measure}.tsv", matrix, index=True)
    c.write_table(out / "permanova.tsv", pd.DataFrame(tests))
    c.write_table(out / "dispersion.tsv", pd.DataFrame(spreads))
    c.write_table(out / "coordinates.tsv", pd.concat(places, ignore_index=True))


def method(counts, reads, block, settings):
    if counts:
        zh = (
            f"每个样品随机抽 {reads:,} 条 reads，算 Bray-Curtis、Jaccard（有无）和 Aitchison 距离（加 1 后取中心"
            f"对数比），重复 {settings['draws']} 次取平均；"
        )
        en = (
            f"{reads:,} reads were drawn at random from each sample and Bray-Curtis, Jaccard (presence) and Aitchison "
            f"distances (centred log-ratio after adding 1) computed; distances are means over {settings['draws']} "
            "draws. "
        )
    else:
        zh = "用相对丰度算 Bray-Curtis 和 Aitchison 距离（0 用表中最小非零值的一半代替）；"
        en = (
            "Bray-Curtis and Aitchison distances come from the relative abundances (zeros replaced by half of the "
            "smallest share). "
        )
    inside = "，区组先进入模型，置换只在区组内进行" if block is not None else ""
    inside_en = ", with blocks fitted first and permutations inside blocks" if block is not None else ""
    zh += (
        f"PERMANOVA 检验组间差异（最多 {settings['permutations']} 次置换{inside}），三种距离的 p 值用 "
        "Benjamini-Hochberg 校正，两两比较用 Holm 校正；PERMDISP 用到空间中位数的距离检验组内离散度，"
        "它只用来提醒，不做校正。"
    )
    en += (
        f"Groups were compared by PERMANOVA (up to {settings['permutations']} permutations{inside_en}); p values were "
        "adjusted over the distances (Benjamini-Hochberg) and over the pairs (Holm). PERMDISP compares distances to "
        "the spatial median; it serves as a warning and is not adjusted."
    )
    return both(zh, en)


def explain(settings, counts, reads, shallow, totals, data, labels, results, findings):
    limits = []
    if not counts:
        limits.append(
            both(
                "输入不是 reads 数，没法把测序深度拉平：Jaccard 不适用，另外两种距离里也可能混有测序深度的影响。"
                "要排除的话请提供原始计数表。",
                "The input is not read counts, so sequencing depth cannot be levelled: Jaccard does not apply, and the "
                "other two distances may carry an effect of depth. Provide raw counts to rule that out.",
            )
        )
    if shallow:
        reason = "你设定的深度" if settings["depth"] is not None else "中位数的十分之一"
        reason_en = "the depth you set" if settings["depth"] is not None else "a tenth of the median"
        listed = [f"{name}（{int(totals[name]):,}）" for name in shallow]
        listed_en = [f"{name} ({int(totals[name]):,})" for name in shallow]
        limits.append(
            both(
                f"{len(shallow)} 个样品的 reads 太少，不到{reason}，没有参加比较：{some(listed)}。",
                f"{len(shallow)} samples have fewer reads than {reason_en} and were left out: "
                f"{some(listed_en, zh=False)}.",
            )
        )
    sizes = labels.value_counts()
    small = c.groups_below(labels, permanova.MINIMUM)
    if small:
        listed = "、".join(f"{name}（{sizes[name]} 个）" for name in small)
        listed_en = ", ".join(f"{name} ({sizes[name]})" for name in small)
        limits.append(
            both(
                f"独立样品少于 {permanova.MINIMUM} 个的组只画在图上，不做检验：{listed}。",
                f"Groups with fewer than {permanova.MINIMUM} independent samples are drawn but not tested: {listed_en}.",
            )
        )
    if not findings:
        limits.append(
            both(
                f"没有可以做的组间检验：至少要有两个组，每组 {permanova.MINIMUM} 个以上的独立样品"
                "（有区组时，区组里要有不同组的样品）。",
                f"No test between groups was possible: it takes two groups with at least {permanova.MINIMUM} "
                "independent samples each (and blocks, if any, that hold samples of different groups).",
            )
        )
    high = {m: r["stress"] for m, r in results.items() if r.get("stress", 0) > 0.2}
    if high:
        listed = "、".join(f"{MEASURES[m][0]} {value:.2f}" for m, value in high.items())
        limits.append(
            both(
                f"NMDS 的 stress 超过 0.2（{listed}），二维图不能如实反映样品间的距离，请看 PCoA 和检验结果。",
                f"NMDS stress is above 0.2 ({listed.replace('、', ', ')}): two dimensions do not show the distances "
                "faithfully; rely on the PCoA and the tests.",
            )
        )
    if any(r.get("stress", 1) < 0.01 for r in results.values()) and len(labels) < 10:
        limits.append(
            both(
                "样品太少时 NMDS 的 stress 会接近 0，这不说明图画得好，图里点的位置也不稳定。",
                "With so few samples NMDS stress falls to about 0; that is no sign of a good picture, and the places of "
                "the points are not stable.",
            )
        )
    limits.append(
        both(
            "排序图只显示了一部分差异，两组在图上分开或重叠都不能代替检验。",
            "An ordination shows part of the variation; groups lying apart or together there is no test.",
        )
    )
    limits.append(
        both(
            "群落不同不等于由分组因素造成，除非处理是随机分配的；是哪些类群不同要看差异分析。",
            "Communities that differ were not necessarily changed by what defines the groups, unless treatments were "
            "assigned at random; which taxa differ is the question of the differential analysis.",
        )
    )
    hidden = figures.missing_letters(
        [*labels.unique(), *(data.block.unique() if data.block is not None else [])]
    )
    if hidden:
        limits.append(
            both(
                f"这台电脑没有能显示这些名字的字体，图里会是方框：{some(hidden)}。装一个中文字体（如思源黑体）再跑。",
                f"No installed font can draw these names, the figure shows boxes: {some(hidden, zh=False)}.",
            )
        )
    return limits


if __name__ == "__main__":
    try:
        main()
    except c.TableError as error:
        raise SystemExit(f"beta_diversity: {error}") from None
