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

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]), str(HERE)]
import beta_words as words  # noqa: E402
import community as c  # noqa: E402
from beta_words import AITCHISON, BRAY, JACCARD, MEASURES  # noqa: E402
from community import compare, depth, design, figures, options, ordination, permanova  # noqa: E402
from community.text import both, names, p, quoted, some  # noqa: E402

figures.style()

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


def analyse(distance, labels, block, permutations, seed):
    options_ = {"permutations": permutations, "seed": seed}
    sizes = labels.value_counts()
    tested = (labels.map(sizes) >= permanova.MINIMUM).to_numpy()
    kept, inside = labels[tested], None if block is None else block[tested]
    part = distance[np.ix_(tested, tested)]
    groups = list(dict.fromkeys(kept))
    spread = permanova.scatter(distance, labels)
    overall, scattered = (permanova.Test(permanova.TOO_FEW, len(kept)) for _ in range(2))
    if len(groups) > 1:
        overall = permanova.permanova(part, kept, inside, **options_)
        scattered = permanova.dispersion(part, kept, inside, **options_)[1]
    result = {
        "overall": overall,
        "scatter": spread,
        "dispersion": scattered,
        "outliers": compare.outliers(pd.Series(spread, labels.index), labels),
        "pairs": {},
    }
    if len(groups) > 2:
        for a, b in itertools.combinations(groups, 2):
            two = kept.isin([a, b]).to_numpy()
            result["pairs"][a, b] = permanova.permanova(
                part[np.ix_(two, two)], kept[two], None if inside is None else inside[two], **options_
            )
        for test, value in zip(
            result["pairs"].values(), design.holm([test.p for test in result["pairs"].values()])
        ):
            test.adjusted = float(value)
    points, share = ordination.pcoa(distance)
    result["pcoa"] = np.pad(points[:, :2], ((0, 0), (0, max(0, 2 - points.shape[1]))))
    result["share"] = np.pad(share[:2], (0, max(0, 2 - len(share))))
    if len(labels) >= 4 and distance.max() > 0:
        result["nmds"], result["stress"] = ordination.nmds(distance, seed=seed)
    return result


def draw(results, labels, block, stem):
    colours = c.group_colours(labels)
    kinds = [] if block is None else list(dict.fromkeys(block))
    if len(kinds) > len(MARKERS):
        kinds = []
    shown = [method for method in ("pcoa", "nmds") if any(method in result for result in results.values())]
    figure, axes = plt.subplots(
        len(shown), len(results), figsize=(3.1 * len(results) + 1.5, 3.0 * len(shown)), squeeze=False
    )
    for column, (measure, result) in enumerate(results.items()):
        for row, method in enumerate(shown):
            axis, test = axes[row, column], result["overall"]
            if method == "pcoa":
                axis.set_title(MEASURES[measure][0], loc="left")
                if test.state == permanova.TESTED:
                    axis.set_title(f"R² = {test.r2:.2f}, adj. {p(test.adjusted)}", fontsize=8, loc="right")
                axis.set_xlabel(f"PCoA 1 ({100 * result['share'][0]:.1f}%)")
                axis.set_ylabel(f"PCoA 2 ({100 * result['share'][1]:.1f}%)")
                axis.axhline(0, color="#DDDDDD", linewidth=0.7, zorder=0)
                axis.axvline(0, color="#DDDDDD", linewidth=0.7, zorder=0)
            else:
                axis.set(xlabel="NMDS 1", ylabel="NMDS 2")
            if method not in result:
                axis.text(0.5, 0.5, "all distances are 0", ha="center", transform=axis.transAxes)
                continue
            if method == "nmds":
                axis.set_title(f"stress = {result['stress']:.3f}", fontsize=8, loc="right")
            points = result[method]
            for name, colour in colours.items():
                rows = np.flatnonzero((labels == name).to_numpy())
                middle = points[rows].mean(axis=0)
                for i in rows:
                    if len(rows) > 2:
                        axis.plot(*zip(middle, points[i]), color=colour, linewidth=0.6, alpha=0.5, zorder=1)
                    marker = MARKERS[kinds.index(block.iloc[i])] if kinds else "o"
                    axis.scatter(
                        *points[i],
                        s=28,
                        color=colour,
                        marker=marker,
                        edgecolor=figures.EDGE,
                        linewidth=0.4,
                        zorder=2,
                    )
            axis.margins(0.1)
            axis.set_aspect("equal", adjustable="datalim")  # distances in the picture are distances
            axis.locator_params(nbins=5)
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


def main(argv=None):
    inputs, settings, out = c.start(__file__, argv)
    abundance = c.read_abundance(inputs["abundance"])
    groups = c.read_groups(inputs["groups"], abundance.columns)
    columns = {key: options.column(settings, key) for key in ("group", "block", "unit")}
    draws, seed = options.whole(settings, "draws"), options.whole(settings, "seed", 0)
    permutations = options.whole(settings, "permutations", 99)
    wanted = None if settings["depth"] is None else options.whole(settings, "depth")
    if abundance.to_numpy().max() <= 1 and set(np.unique(abundance.to_numpy())) <= {0.0, 1.0}:
        raise c.TableError(f"{inputs['abundance']}: only 0 and 1; this needs abundances, not presence")
    counts = depth.is_counts(abundance)
    data = design.independent_samples(abundance, groups, **columns, counts=counts, strict=True)
    totals = data.abundance.sum()
    if counts:
        reads, shallow = depth.common_depth(totals, wanted, data.labels)
        kept = data.abundance.drop(columns=shallow)
    else:
        if wanted is not None:
            raise c.TableError("depth needs read counts, and this table holds fractions or normalised values")
        reads, shallow, kept = None, [], data.abundance
    labels = data.labels[kept.columns]
    block = None if data.block is None else data.block[kept.columns]
    if counts:
        matrices = distances(kept.to_numpy().astype(np.int64), reads, draws, seed)
    else:
        matrices = of_shares(kept)

    results = {
        measure: analyse(matrix, labels, block, permutations, seed) for measure, matrix in matrices.items()
    }
    for test in ("overall", "dispersion"):
        adjusted = c.adjust_pvalues([result[test].p for result in results.values()])
        for result, value in zip(results.values(), adjusted):
            result[test].adjusted = float(value)
    write_tables(out, results, matrices, labels, block)
    picture = draw(results, labels, block, out / "ordination")

    possible = {result["overall"].state for result in results.values()} & {
        permanova.TESTED,
        permanova.UNREACHABLE,
    }
    findings = []
    if possible:
        findings = [
            words.about_all(results, labels, block is not None),
            words.about_spread(results, labels),
            words.about_pairs(results),
        ]
    findings = [item for item in findings if item]
    differ = [m for m, result in results.items() if result["overall"].adjusted < 0.05]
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
        method=method(counts, reads, block, draws, permutations),
        findings=findings,
        limits=[
            *about_hidden_blocks(results, data.block),
            *data.notes,
            *about_input(counts, wanted, reads, shallow, totals, labels),
            *about_tests(columns["group"], labels, results, findings),
            *about_meaning(differ),
            *about_pictures(results, labels, data.block),
        ],
        tables=[{"file": name, "title": both(zh, en)} for name, zh, en in tables],
        figures=[{"file": picture[1], "title": caption(results, block)}],
        settings=settings,
    )


def caption(results, block):
    drawn = any("nmds" in result for result in results.values())
    zh = "排序图：每个点是一个独立样品，离得越近群落越像，细线连到本组的中心"
    en = "Ordinations: one point per independent sample, the closer the more alike, with lines to the centre of the group"
    if block is not None and block.nunique() <= len(MARKERS):
        zh, en = f"{zh}，形状是区组", f"{en}; shapes are blocks"
    zh += (
        "。上排 PCoA，括号里是这一轴显示了全部差异的多少" if drawn else "。括号里是这一轴显示了全部差异的多少"
    )
    en += ". PCoA with the share of all variation that each axis shows"
    if drawn:
        zh += "；下排 NMDS，stress 越小图越准"
        en += "; below NMDS, the more faithful the lower its stress"
    zh += "。图只显示一部分差异，两组在图上分开或重叠都不能代替检验"
    en += ". Pictures show part of the variation: groups apart or together there are no test"
    return both(zh, en)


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
                    "p_adjusted": spread.adjusted,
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


def method(counts, reads, block, draws, permutations):
    if counts:
        zh = (
            f"每个样品随机抽 {reads:,} 条 reads，算 Bray-Curtis、Jaccard（有无）和 Aitchison 距离（加 1 后取中心"
            f"对数比），重复 {draws} 次取平均；"
        )
        en = (
            f"{reads:,} reads were drawn at random from each sample and Bray-Curtis, Jaccard (presence) and Aitchison "
            f"distances (centred log-ratio after adding 1) computed; distances are means over {draws} "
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
        f"PERMANOVA 检验组间差异（最多 {permutations} 次置换{inside}），三种距离的 p 值用 "
        "Benjamini-Hochberg 校正，两两比较用 Holm 校正；PERMDISP 用到空间中位数的距离检验组内离散度，"
        "它只用来提醒，不做校正。"
    )
    en += (
        f"Groups were compared by PERMANOVA (up to {permutations} permutations{inside_en}); p values were "
        "adjusted over the distances (Benjamini-Hochberg) and over the pairs (Holm). PERMDISP compares distances to "
        "the spatial median; it serves as a warning and is not adjusted."
    )
    return both(zh, en)


def about_input(counts, wanted, reads, shallow, totals, labels):
    """What was wrong with the table, and what was done about it."""
    if not counts:
        return [
            both(
                "输入不是 reads 数，没法把测序深度拉平：Jaccard 不适用，另外两种距离里也可能混有测序深度的影响。"
                "要排除的话请提供原始计数表。",
                "The input is not read counts, so sequencing depth cannot be levelled: Jaccard does not apply, and the "
                "other two distances may carry an effect of depth. Provide raw counts to rule that out.",
            )
        ]
    limits = []
    if shallow:
        reason = "你设定的深度" if wanted else "同组中位数的十分之一"
        reason_en = "the depth you set" if wanted else "a tenth of the median of their group"
        listed = [f"{quoted(name)}（{int(totals[name]):,}）" for name in shallow]
        listed_en = [f"{quoted(name, zh=False)} ({int(totals[name]):,})" for name in shallow]
        limits.append(
            both(
                f"{len(shallow)} 个样品的 reads 太少，不到{reason}，没有参加比较：{some(listed)}。",
                f"{len(shallow)} samples have fewer reads than {reason_en} and were left out: "
                f"{some(listed_en, zh=False)}.",
            )
        )
    usual = float(totals[labels.index].median())
    if reads < depth.LOW_SHARE * usual:
        limits.append(
            both(
                f"样品的测序深度差得很大：为了公平，都按 {reads:,} 条 reads 比较，而中位数是 {usual:,.0f} 条，"
                "多数 reads 没有用上，少见的类群看不到。如果只有几个样品特别浅，可以用 --set depth=N 提高深度、"
                "舍去它们，再看结论变不变。",
                f"Depth differs widely between samples: all were compared at {reads:,} reads for fairness, while the "
                f"median is {usual:,.0f}, so most reads were not used and rare taxa stay unseen. If only a few "
                "samples are that shallow, raise the depth with --set depth=N, which leaves them out, and see "
                "whether the conclusions hold.",
            )
        )
    return limits


def about_tests(group, labels, results, findings):
    limits, sizes = [], labels.value_counts()
    small = c.groups_below(labels, permanova.MINIMUM)
    if len(sizes) == 1:
        limits.append(
            both(
                f"{group} 列里只有 {quoted(sizes.index[0])} 一个组，没有可以比较的对象。",
                f"Column {group} holds one group only, {quoted(sizes.index[0], zh=False)}: nothing to compare with.",
            )
        )
    elif small:
        listed = [f"{quoted(name)}（{sizes[name]} 个）" for name in small]
        listed_en = [f"{quoted(name, zh=False)} ({sizes[name]})" for name in small]
        limits.append(
            both(
                f"独立样品少于 {permanova.MINIMUM} 个的组只画在图上，不做检验：{some(listed)}。至少要补到 "
                f"{permanova.MINIMUM} 个，最好 5 个以上。",
                f"Groups with fewer than {permanova.MINIMUM} independent samples are drawn but not tested: "
                f"{some(listed_en, zh=False)}. They need at least {permanova.MINIMUM}, better 5 or more.",
            )
        )
    if not findings and len(sizes) - len(small) >= 2:
        if all(result["overall"].state == permanova.CONSTANT for result in results.values()):
            limits.append(
                both(
                    "所有样品的组成完全一样，没有差别可比。",
                    "All samples have the same composition; nothing to compare.",
                )
            )
        else:
            limits.append(
                both(
                    "扣除区组的影响后，剩下的样品不够估计误差，没有做检验。需要更多区组，或每个区组里有更多组的样品。",
                    "Once blocks are accounted for, too few samples are left to estimate the error; nothing was tested. "
                    "It takes more blocks, or blocks that hold samples of more groups.",
                )
            )
    return limits


def about_hidden_blocks(results, block):
    """Groups less unlike than chance makes them: something else holds the samples together, and nobody said so.
    A larger group that is more scattered does the same, and the test of spread shows that."""
    tests = [(r["overall"], r["dispersion"]) for r in results.values()]
    tests = [(test, spread) for test, spread in tests if test.state == permanova.TESTED]
    if block is not None or any(s.state == permanova.TESTED and s.adjusted <= 0.05 for _, s in tests):
        return []
    rare = [test.p for test, _ in tests if 1 - test.p + test.smallest_p <= 0.025]
    if 2 * len(rare) <= len(tests):  # one distance of three may be so by chance
        return []
    least = math.floor(1000 * min(rare)) / 1000
    return [
        both(
            f"同一组的样品，比随便凑成一组的还不像（{len(tests)} 种距离里有 {len(rare)} 种的 p 不小于 {least:.3f}）。这不是“各组相同”，"
            "多半是样品还按别的东西成团：区组、成对的样地、地点或批次。它的影响比分组大，可能盖住了组间的差别。"
            "请在分组表里加一列，写明每个样品属于哪个区组，加 --set block=列名 重跑。",
            f"Samples of one group are less alike than samples put together at random (p is {least:.3f} or more for "
            f"{len(rare)} of {len(tests)} distances). That does not mean that the groups are the same: the samples probably cluster by "
            "something else, such as blocks, paired plots, sites or batches, which outweighs the groups and may hide them. "
            "Name the block of every sample in a column and run again with --set block=COLUMN.",
        )
    ]


def about_pictures(results, labels, block):
    limits = []
    far = {}
    for measure, result in results.items():
        for name in result["outliers"]:
            far.setdefault(name, []).append(MEASURES[measure][0])
    if far:
        listed = [f"{quoted(name)}（{some(measures)}）" for name, measures in far.items()]
        listed_en = [
            f"{quoted(name, zh=False)} ({some(measures, zh=False)})" for name, measures in far.items()
        ]
        limits.append(
            both(
                f"{some(listed)}离同组其他样品特别远，会把排序图拉开，也会左右检验。请先查取样、建库和标签有没有出错；"
                "没有正当理由不要删。",
                f"Far from the rest of their group: {some(listed_en, zh=False)}. Such samples stretch the ordination and "
                "sway the tests. Check sampling, library and labels first; do not remove a sample without a reason.",
            )
        )
    stress = {MEASURES[m][0]: result["stress"] for m, result in results.items() if "stress" in result}
    high = {name: value for name, value in stress.items() if value > 0.2}
    if high:
        limits.append(
            both(
                f"NMDS 的 stress 超过 0.2（{some([f'{name} {value:.2f}' for name, value in high.items()])}），二维图"
                "不能如实反映样品间的距离，请看 PCoA 和检验结果。",
                f"NMDS stress is above 0.2 ({some([f'{name} {value:.2f}' for name, value in high.items()], zh=False)}): "
                "two dimensions do not show the distances faithfully; rely on the PCoA and the tests.",
            )
        )
    flat = [name for name, value in stress.items() if value < 0.01]
    if flat:
        limits.append(
            both(
                f"{some(flat)} 的 NMDS stress 接近 0，这不说明图画得好：样品太少，或者有的样品、有的组离得太远，其余的就会挤成"
                "一团，点的位置不可靠，请看 PCoA。",
                f"NMDS stress is about 0 for {some(flat, zh=False)}. That is no sign of a good picture: it happens with "
                "few samples, or when some samples or groups lie so far off that the others collapse. Look at the PCoA instead.",
            )
        )
    hidden = figures.missing_letters([*labels.unique(), *(block.unique() if block is not None else [])])
    if hidden:
        limits.append(
            both(
                f"没有能显示这些名字的字体，图里会是方框：{names(hidden)}。重跑一次 bash setup.sh 会装上中文字体。",
                f"No installed font can draw these names, the figure shows boxes: {names(hidden, zh=False)}. Running "
                "bash setup.sh again installs one for Chinese.",
            )
        )
    return limits


def about_meaning(differ):
    if not differ:
        return []
    return [
        both(
            "群落不同不等于由分组因素造成，除非处理是随机分配的：各组在 pH、地点等方面也可能不同。是哪些类群不同，这里看不出来，"
            "请看“群落组成”和“组间差异类群”。",
            "Communities that differ were not necessarily changed by what defines the groups, unless treatments were "
            "assigned at random: groups may differ in pH, site and more. Which taxa differ is not told here; see "
            "composition and differential_abundance.",
        )
    ]


if __name__ == "__main__":
    try:
        main()
    except c.TableError as error:
        raise SystemExit(f"beta_diversity: {error}") from None
