"""Alpha diversity at one sequencing depth, compared between groups."""

import math
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import community as c  # noqa: E402
from community import compare, depth, design, figures  # noqa: E402
from community.text import both, p, some  # noqa: E402

figures.style()

RICHNESS, CHAO1, SHANNON, SIMPSON = "richness", "chao1", "shannon", "simpson"
COVERAGE, SAME_COVERAGE = "coverage", "richness_same_coverage"
NAMES = {
    RICHNESS: ("丰富度", "Richness", "Richness (features)"),
    CHAO1: ("Chao1", "Chao1", "Chao1 (features)"),
    SHANNON: ("Shannon 指数", "Shannon", "Shannon index (ln)"),
    SIMPSON: ("Simpson 指数", "Simpson", "Simpson index (1 - D)"),
    COVERAGE: ("覆盖度", "Coverage", "Coverage"),
    SAME_COVERAGE: ("等覆盖度下的丰富度", "Richness at equal coverage", "Features"),
}
DIGITS = {RICHNESS: 1, CHAO1: 1, SHANNON: 3, SIMPSON: 4, COVERAGE: 4, SAME_COVERAGE: 1}
# Why an index has no test, for the table and for the report.
NO_COUNTS = "needs read counts"
NO_SINGLETONS = "features seen once were removed from the table"


def reads_for_coverage(counts, wanted):
    """The smallest number of reads at which a sample reaches this coverage."""
    low, high = 1, int(counts.sum())
    while low < high:
        middle = (low + high) // 2
        if depth.coverage(counts, middle)[0] >= wanted:
            high = middle
        else:
            low = middle + 1
    return low


def of_counts(abundance, reads, draws, seed, rare):
    """Indices of every sample at ``reads`` reads. ``rare``: features seen once are in the table."""
    columns = {name: abundance[name].to_numpy().astype(np.int64) for name in abundance.columns}
    lowest = min(depth.coverage(x)[0] for x in columns.values()) if rare else math.nan
    rows = {}
    for i, (name, x) in enumerate(columns.items()):
        row = {
            RICHNESS: depth.richness(x, reads)[0],
            SHANNON: depth.shannon(x, reads),
            SIMPSON: depth.simpson(x, reads),
        }
        if rare:
            rng = np.random.default_rng([seed, i])
            whole = x.sum() == reads
            row[CHAO1] = (
                depth.chao1(x)
                if whole
                else np.mean([depth.chao1(depth.subsample(x, reads, rng)) for _ in range(draws)])
            )
            row[COVERAGE] = depth.coverage(x, reads)[0]
            row[SAME_COVERAGE] = depth.richness(x, reads_for_coverage(x, lowest))[0]
        rows[name] = row
    return pd.DataFrame.from_dict(rows, orient="index").reindex(columns=list(NAMES)), lowest


def of_shares(abundance):
    """What does not need counts. How many features a sample shows depends on its reads, so not richness."""
    share = abundance / abundance.sum()
    logs = np.log(share.where(share > 0, 1.0))
    table = pd.DataFrame({SHANNON: -(share * logs).sum(), SIMPSON: 1 - (share**2).sum()})
    return table.reindex(columns=list(NAMES))


def curves(abundance, reads):
    rows = []
    for name in abundance.columns:
        x = abundance[name].to_numpy().astype(np.int64)
        total = int(x.sum())
        points = np.r_[np.geomspace(1, total, 40), np.linspace(1, total, 30), min(reads, total)]
        points = np.unique(points.round().astype(np.int64))
        rows.append(
            pd.DataFrame(
                {
                    "sample": name,
                    "reads": points,
                    "expected_features": depth.richness(x, points),
                    "coverage": depth.coverage(x, points),
                }
            )
        )
    return pd.concat(rows, ignore_index=True)


def draw_curves(table, labels, reads, stem):
    colours = c.group_colours(labels)
    figure, axis = plt.subplots(figsize=(5.6, 3.8))
    for name, part in table.groupby("sample", sort=False):
        axis.plot(part["reads"], part["expected_features"], color=colours[labels[name]], linewidth=1.1)
        last = part.iloc[-1]
        axis.plot(last["reads"], last["expected_features"], "o", ms=3, color=colours[labels[name]])
    axis.axvline(reads, color="#555555", linestyle="--", linewidth=0.9)
    axis.annotate(
        f"compared at {reads:,} reads",
        (reads, 0.02),
        xycoords=("data", "axes fraction"),
        xytext=(4, 0),
        textcoords="offset points",
        fontsize=8,
        color="#555555",
    )
    axis.set(xlabel="Reads", ylabel="Expected number of features", xlim=(0, None), ylim=(0, None))
    axis.xaxis.set_major_formatter(lambda value, _: f"{value:,.0f}")
    axis.locator_params(axis="x", nbins=6)
    handles = [plt.Line2D([], [], color=colour, label=name) for name, colour in colours.items()]
    axis.legend(handles=handles, bbox_to_anchor=(1.01, 1), loc="upper left")
    files = c.save_figure(figure, stem)
    plt.close(figure)
    return files


def draw_indices(table, labels, results, shown, stem):
    colours = c.group_colours(labels)
    columns = min(len(shown), 4)
    width = max(2.3, 0.62 * len(colours) + 0.9)
    figure, axes = plt.subplots(1, columns, figsize=(width * columns, 3.3), squeeze=False)
    for axis, index in zip(axes[0], shown):
        result = results[index]
        different = result.state == compare.TESTED and result.adjusted < 0.05
        letters = result.letters if different and len(result.letters) > 2 else None
        figures.by_group(axis, table[index], labels, colours, letters)
        axis.set_ylabel(NAMES[index][2])
        note = f"adjusted {p(result.adjusted)}" if result.state == compare.TESTED else "not tested"
        axis.set_title(note, fontsize=8.5, loc="left")
    figure.tight_layout()
    files = c.save_figure(figure, stem)
    plt.close(figure)
    return files


def number(index, value):
    return f"{100 * value:.1f}%" if index == COVERAGE else f"{value:.{DIGITS[index]}f}"


def finding(index, result):
    """One sentence per index; every number in it comes from the tables."""
    zh, en, _ = NAMES[index]
    table = result.groups[result.groups["tested"]].sort_values("mean", ascending=False, kind="stable")
    means = [(row.group, number(index, row.mean)) for row in table.itertuples()]
    means_zh = "、".join(f"{name} {value}" for name, value in means)
    means_en = ", ".join(f"{name} {value}" for name, value in means)
    values = {"index": index, "p_adjusted": result.adjusted, **dict(zip(table["group"], table["mean"]))}
    if result.adjusted >= 0.05:
        fewest = int(table["n"].min())
        values["smallest_group"] = fewest
        return {
            "text": both(
                f"{zh}没有检出组间差异（校正后 {p(result.adjusted)}）；各组平均：{means_zh}。最少的一组只有 "
                f"{fewest} 个样品，小的差别查不出来，不能说各组相同。",
                f"{en}: no difference between groups was detected (adjusted {p(result.adjusted)}); means: "
                f"{means_en}. With as few as {fewest} samples in a group small differences stay hidden; this does "
                "not show that the groups are equal.",
            ),
            "values": values,
        }
    share = max(result.omega2, 0.0)
    values["omega2"] = share
    text_zh = (
        f"{zh}在各组之间有差异（校正后 {p(result.adjusted)}，分组约解释 {100 * share:.0f}% 的变化）；"
        f"各组平均：{means_zh}。"
    )
    text_en = (
        f"{en} differs between groups (adjusted {p(result.adjusted)}; the groups explain about "
        f"{100 * share:.0f}% of the variation); means: {means_en}."
    )
    apart = result.pairs[result.pairs["p_adjusted"] < 0.05]
    if len(table) > 2:
        if len(apart):
            parts_zh, parts_en = [], []
            for i, row in enumerate(apart.itertuples()):
                high, low = (row.group_a, row.group_b) if row.difference > 0 else (row.group_b, row.group_a)
                gap = number(index, abs(row.difference))
                parts_zh.append(f"{high} 比 {low} 高 {gap}")
                parts_en.append(f"{high} is {gap} above {low}")
                values[f"pair_{i + 1}"] = [high, low, abs(row.difference), row.p_adjusted]
            text_zh += f"两两比较：{'，'.join(parts_zh)}（校正后都 < 0.05）；其余的对没有检出差异。"
            text_en += (
                f" Pairs: {', '.join(parts_en)} (all adjusted p < 0.05); no other pair differs detectably."
            )
            if len(apart) == len(result.pairs):
                text_zh = text_zh.replace("；其余的对没有检出差异。", "。")
                text_en = text_en.replace("; no other pair differs detectably.", ".")
        else:
            text_zh += "但两两比较时没有哪一对单独达到显著，只能说各组不全相同，说不出是哪几组。"
            text_en += " No single pair reaches significance: the groups are not all equal, but which differ stays open."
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
    limits, state = list(data.notes), {}
    totals = data.abundance.sum()

    if counts:
        rare = not depth.singletons_removed(data.abundance.to_numpy())
        reads, shallow = depth.common_depth(totals, settings["depth"])
        kept = data.abundance.drop(columns=shallow)
        table, lowest = of_counts(kept, reads, int(settings["draws"]), int(settings["seed"]), rare)
        if not rare:
            state = dict.fromkeys((CHAO1, COVERAGE, SAME_COVERAGE), NO_SINGLETONS)
        curve = curves(data.abundance, reads)
        if not rare:
            curve["coverage"] = math.nan
    else:
        if settings["depth"] is not None:
            raise c.TableError("depth needs read counts, and this table holds fractions or normalised values")
        shallow, reads, kept, curve = [], None, data.abundance, None
        table = of_shares(kept)
        state = dict.fromkeys((RICHNESS, CHAO1, COVERAGE, SAME_COVERAGE), NO_COUNTS)

    labels = data.labels[kept.columns]
    block = None if data.block is None else data.block[kept.columns]
    results = {}
    for index in NAMES:
        if index in state:
            continue
        results[index] = compare.compare(
            table[index],
            labels,
            block,
            permutations=int(settings["permutations"]),
            seed=int(settings["seed"]),
        )
    adjusted = c.adjust_pvalues([result.p for result in results.values()])
    for result, value in zip(results.values(), adjusted):
        result.adjusted = float(value)

    write_tables(out, data, table, labels, block, results, state, totals, reads, shallow)
    shown = [index for index in (RICHNESS, CHAO1, SHANNON, SIMPSON) if index not in state]
    pictures = draw_indices(table, labels, results, shown, out / "diversity")
    figure_list = [{"file": pictures[1], "title": both("各组的多样性指数", "Diversity indices by group")}]
    table_list = [
        ("diversity.tsv", "每个样品的多样性指数", "Indices of every sample"),
        ("tests.tsv", "各指数的组间检验", "Tests between groups"),
        ("group_means.tsv", "各组的均值和标准差", "Mean and standard deviation per group"),
        ("pairs.tsv", "两两比较", "Pairs of groups"),
    ]
    if counts:
        c.write_table(out / "rarefaction.tsv", curve)
        lines = draw_curves(curve, data.labels, reads, out / "rarefaction")
        figure_list.append({"file": lines[1], "title": both("稀释曲线", "Rarefaction curves")})
        table_list.append(("rarefaction.tsv", "稀释曲线的数值", "Points of the rarefaction curves"))

    tested = [index for index in results if results[index].state == compare.TESTED]
    findings = [finding(index, results[index]) for index in shown if index in tested]
    if counts and tested:
        findings.append(sequencing(table, reads, rare, curve))
    limits += explain(data, settings, counts, reads, shallow, state, results, labels, totals, table)
    c.write_summary(
        out / "summary.json",
        module="alpha_diversity",
        state=c.COMPLETED if tested else c.NOT_APPLICABLE,
        question=both(
            "每个样品里有多少种微生物、分布是否均匀，各组之间有没有差别？测序测够了吗？",
            "How many taxa does a sample hold and how evenly, do the groups differ, and was sequencing deep "
            "enough?",
        ),
        method=method(counts, reads, results, settings),
        findings=findings if tested else [],
        limits=limits,
        tables=[{"file": name, "title": both(zh, en)} for name, zh, en in table_list],
        figures=figure_list,
        settings=settings,
    )


def write_tables(out, data, table, labels, block, results, state, totals, reads, shallow):
    x = data.abundance.to_numpy()
    counts = reads is not None
    whole = pd.DataFrame({"sample": data.abundance.columns, "group": data.labels.to_numpy()})
    if data.block is not None:
        whole["block"] = data.block.to_numpy()
    if counts:
        whole["reads"] = totals.to_numpy().astype(np.int64)
        whole["features_in_all_reads"] = (x > 0).sum(axis=0)
        whole["compared"] = ["too few reads" if name in shallow else "yes" for name in whole["sample"]]
    whole = whole.merge(table, how="left", left_on="sample", right_index=True)
    c.write_table(out / "diversity.tsv", whole.drop(columns=list(state)))

    rows, means, pairs = [], [], []
    for index, (_, name, _) in NAMES.items():
        if index in state:
            rows.append({"index": index, "state": c.NOT_APPLICABLE, "reason": state[index]})
            continue
        result = results[index]
        rows.append(
            {
                "index": index,
                "state": result.state,
                "reason": "",
                "test": result.test,
                "F": result.f,
                "df1": result.df1,
                "df2": result.df2,
                "p": result.p,
                "p_adjusted": result.adjusted,
                "omega2": result.omega2,
                "permutation_p": result.permutation_p,
                "smallest_possible_permutation_p": result.smallest_permutation_p,
            }
        )
        means.append(result.groups.assign(letters=result.groups["group"].map(result.letters)))
        means[-1].insert(0, "index", index)
        pairs.append(result.pairs.copy())
        pairs[-1].insert(0, "index", index)
    c.write_table(out / "tests.tsv", pd.DataFrame(rows))
    c.write_table(out / "group_means.tsv", pd.concat(means, ignore_index=True))
    filled = [part for part in pairs if len(part)] or pairs[:1]
    c.write_table(out / "pairs.tsv", pd.concat(filled, ignore_index=True))


def sequencing(table, reads, rare, curve):
    """Was it deep enough? Coverage answers that; the end of a curve only suggests it."""
    ends = curve.groupby("sample", sort=False).last()
    if not rare:
        return {
            "text": both(
                f"所有样品统一到 {reads:,} 条 reads 再比较。表里只出现一次的特征已被去掉，所以判断不了测序够不够。",
                f"All samples were compared at {reads:,} reads. Features seen once were removed from the table, so "
                "it cannot tell whether sequencing was deep enough.",
            ),
            "values": {"reads": reads},
        }
    worst = table[COVERAGE].idxmin()
    at, full = table[COVERAGE].min(), ends["coverage"].min()
    verdict = (
        ("测得比较够", "sequencing was deep enough for the main taxa")
        if at >= 0.95
        else ("还有一部分没测到", "part of the community was missed")
        if at >= 0.8
        else ("测得太浅，丰富度被明显低估", "sequencing was shallow and richness is clearly underestimated")
    )
    return {
        "text": both(
            f"所有样品统一到 {reads:,} 条 reads 再比较。这个深度下覆盖度最低的是 {worst}，{100 * at:.1f}%"
            f"（按全部 reads 算，最低 {100 * full:.1f}%）：{verdict[0]}。",
            f"All samples were compared at {reads:,} reads. Coverage there is lowest in {worst}, {100 * at:.1f}% "
            f"(lowest with all reads: {100 * full:.1f}%): {verdict[1]}.",
        ),
        "values": {"reads": reads, "sample": worst, "coverage": at, "coverage_all_reads": full},
    }


def method(counts, reads, results, settings):
    tests = sorted({result.test for result in results.values() if result.test})
    if counts:
        zh = (
            f"丰富度、Shannon（自然对数）和 Simpson（1−D）取每个样品随机抽 {reads:,} 条 reads 时的期望值"
            f"（精确公式），Chao1 取 {settings['draws']} 次随机抽样的平均；覆盖度按 Chao & Jost (2012)。"
        )
        en = (
            f"Richness, Shannon (natural logarithm) and Simpson (1 - D) are the expected values among {reads:,} "
            f"reads drawn from each sample (exact formulas); Chao1 is the mean of {settings['draws']} random draws; "
            "coverage follows Chao & Jost (2012). "
        )
    else:
        zh = "Shannon（自然对数）和 Simpson（1−D）直接由各样品的相对丰度计算。"
        en = "Shannon (natural logarithm) and Simpson (1 - D) come from the relative abundances as given. "
    if tests:
        zh += f"组间检验：{'、'.join(compare.TESTS_ZH[test] for test in tests)}；"
        zh += "各指数的 p 值用 Benjamini-Hochberg 校正，两两比较用 Holm 校正。"
        en += f"Groups were compared with {' and '.join(tests)}; p values were adjusted over the indices "
        en += "(Benjamini-Hochberg) and over the pairs of groups (Holm)."
    return both(zh, en.strip())


def explain(data, settings, counts, reads, shallow, state, results, labels, totals, table):
    """What the numbers cannot show, and what to do about it."""
    limits = []
    if not counts:
        limits.append(
            both(
                "输入不是 reads 数，丰富度、Chao1 和覆盖度不适用：测得越深看到的种类越多，没有 reads 数就没法"
                "扣除这个影响。Shannon 和 Simpson 也可能受测序深度影响，这里检查不了。要做的话请提供原始计数表。",
                "The input is not read counts, so richness, Chao1 and coverage do not apply: deeper sequencing "
                "shows more taxa, and without counts that cannot be taken out. Shannon and Simpson may depend on "
                "depth too, which cannot be checked here. Provide the table of raw counts.",
            )
        )
    elif CHAO1 in state:
        limits.append(
            both(
                "表里几乎没有只出现一次的特征（DADA2 等流程会去掉它们）。Chao1 和覆盖度靠这些特征估计，所以"
                "不适用；稀释曲线也会显得比实际更平，不能用来证明测够了。",
                "The table has hardly any feature seen once (DADA2 and other pipelines remove them). Chao1 and "
                "coverage rest on those, so they do not apply; the rarefaction curves look flatter than they are "
                "and cannot show that sequencing was deep enough.",
            )
        )
    if counts and shallow:
        reason = "你设定的深度" if settings["depth"] is not None else "中位数的十分之一"
        reason_en = "the depth you set" if settings["depth"] is not None else "a tenth of the median"
        listed = [f"{name}（{int(totals[name]):,}）" for name in shallow]
        limits.append(
            both(
                f"{len(shallow)} 个样品的 reads 太少，不到{reason}，没有参加比较：{some(listed)}。"
                "它们可能是建库失败，建议重测。",
                f"{len(shallow)} samples have fewer reads than {reason_en} and were not compared: "
                f"{some([f'{name} ({int(totals[name]):,})' for name in shallow], zh=False)}. "
                "Their libraries may have failed; consider sequencing them again.",
            )
        )
        gone = [name for name in dict.fromkeys(data.labels) if name not in set(labels)]
        if gone:
            limits.append(
                both(
                    f"去掉这些样品以后，{some(gone)} 组一个样品都不剩，没有参加比较。",
                    f"Without them no sample of {some(gone, zh=False)} is left; it was not compared.",
                )
            )
    if counts and totals.nunique() == 1 and len(totals) > 2:
        limits.append(
            both(
                "每个样品的总数都一样，这张表像是已经稀释或标准化过。如果是标准化后取整的，这里的结果不可信，"
                "请换成原始计数表。",
                "Every sample has the same total: the table looks rarefied or normalised already. If it was "
                "normalised and rounded, these results are not reliable; use the raw counts.",
            )
        )
    sizes = labels.value_counts()
    small = c.groups_below(labels, compare.MINIMUM)
    any_tested = any(result.state == compare.TESTED for result in results.values())
    if small:
        listed = "、".join(f"{name}（{sizes[name]} 个）" for name in small)
        listed_en = ", ".join(f"{name} ({sizes[name]})" for name in small)
        limits.append(
            both(
                f"独立样品少于 {compare.MINIMUM} 个的组不能做检验，只列出数值：{listed}。至少要补到 "
                f"{compare.MINIMUM} 个，最好 5 个以上。",
                f"Groups with fewer than {compare.MINIMUM} independent samples are listed but not tested: "
                f"{listed_en}. They need at least {compare.MINIMUM}, better 5 or more.",
            )
        )
    if not any_tested and not (small and len(sizes) - len(small) < 2):
        limits.append(
            both(
                "没有可以做的组间检验：要么只有一个组，要么区组里能比较的样品太少，要么组内样品的数值完全一样。",
                "No comparison between groups was possible: there is one group only, too few samples share a "
                "block, or the samples of a group do not differ at all.",
            )
        )
    constant = [index for index, result in results.items() if result.state == compare.CONSTANT]
    if constant and any_tested:
        limits.append(
            both(
                f"{some([NAMES[i][0] for i in constant])}在组内完全没有变化，没法做检验。",
                f"{some([NAMES[i][1] for i in constant], zh=False)}: no variation within groups, not tested.",
            )
        )
    for index, result in results.items():
        zh, en, _ = NAMES[index]
        if result.state != compare.TESTED:
            continue
        reachable = result.smallest_permutation_p < 0.05
        if result.adjusted < 0.05 <= result.permutation_p and reachable:
            limits.append(
                both(
                    f"{zh}的差异没有得到置换检验的支持（{p(result.permutation_p)}）：它可能靠个别样品撑着，要小心。",
                    f"The permutation test does not support the difference in {en} ({p(result.permutation_p)}); "
                    "it may rest on single samples.",
                )
            )
        if index in (RICHNESS, SHANNON) and result.spread_ratio > 4:
            limits.append(
                both(
                    f"{zh}在各组里的波动相差很大（标准差相差 {result.spread_ratio:.0f} 倍），均值的比较只能参考。",
                    f"{en} varies very unequally within the groups (standard deviations differ {result.spread_ratio:.0f}"
                    "-fold); take the comparison of means as indicative.",
                )
            )
    if RICHNESS in results and SAME_COVERAGE in results:
        one, other = results[RICHNESS], results[SAME_COVERAGE]
        if one.state == other.state == compare.TESTED and (one.adjusted < 0.05) != (other.adjusted < 0.05):
            limits.append(
                both(
                    f"丰富度的结论和标准化的办法有关：统一 reads 数时校正后 {p(one.adjusted)}，统一覆盖度时校正后 "
                    f"{p(other.adjusted)}。写论文时两个都要报。",
                    f"The verdict on richness depends on the standardisation: adjusted {p(one.adjusted)} at equal "
                    f"reads, {p(other.adjusted)} at equal coverage. Report both.",
                )
            )
    if counts:
        limits.append(
            both(
                "丰富度只数得到测到的特征，Chao1 也只是总数的下限，都不是土壤里真实的物种数。",
                "Richness counts only what was seen and Chao1 is a lower bound; neither is the true number of "
                "species in the soil.",
            )
        )
    limits.append(
        both(
            "组间有差异不等于差异是分组因素造成的，除非处理是随机分配的。",
            "A difference between groups is not necessarily caused by what defines them, unless treatments were "
            "assigned at random.",
        )
    )
    hidden = figures.missing_letters([*labels.unique()])
    if hidden:
        limits.append(
            both(
                f"这台电脑没有能显示这些组名的字体，图里会是方框：{some(hidden)}。装一个中文字体（如思源黑体）再跑。",
                f"No installed font can draw these group names, the figures show boxes: {some(hidden, zh=False)}.",
            )
        )
    return limits


if __name__ == "__main__":
    try:
        main()
    except c.TableError as error:
        raise SystemExit(f"alpha_diversity: {error}") from None
