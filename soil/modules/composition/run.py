"""Relative abundance of the main taxa per sample and per group, and whose share differs between the groups."""

import itertools
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import community as c  # noqa: E402
from community import depth, design, figures, options  # noqa: E402
from community.compare import MINIMUM  # noqa: E402
from community.level import Level, level  # noqa: E402
from community.taxa import RANKS_ZH  # noqa: E402
from community.text import both, p, quoted, some  # noqa: E402

figures.style()

UNCLASSIFIED, OTHER = "Unclassified", "Other"
SPREAD = 30.0  # percentage points between the lowest and the highest sample of a group: worth saying
NAMED = 40  # more samples than this are drawn without their names
COLOURS = """#0072B2 #E69F00 #009E73 #CC79A7 #56B4E9 #D55E00 #F0E442 #332288 #882255 #44AA99 #999933 #AA4499
    #6699CC #661100 #888888 #117733""".split()


def compose(abundance, taxonomy, rank, top=10, keep=None):
    """Taxa x samples in percent of ALL reads: unclassified and minor taxa stay in, so columns sum to 100.

    Shown by name are the ``top`` taxa with the highest mean share, or those of ``keep``.
    """
    if rank not in taxonomy.columns:
        raise c.TableError(f"taxonomy table has no rank {rank!r}; it has: {', '.join(taxonomy.columns)}")
    absent = abundance.index.difference(taxonomy.index)
    if len(absent):
        raise c.TableError(f"taxonomy table has no row for {len(absent)} features, first {absent[0]!r}")
    taxa = taxonomy.loc[abundance.index, rank]
    taxa = taxa.where(~taxa.isin(c.MISSING), UNCLASSIFIED)
    share = abundance.div(abundance.sum()) * 100
    share = share.groupby(taxa.to_numpy()).sum()
    named = share.drop(index=UNCLASSIFIED, errors="ignore")
    if keep is None:
        # Ties are settled by name, so that the same table always gives the same figure.
        order = named.assign(mean=named.mean(axis=1), taxon=named.index).sort_values(
            ["mean", "taxon"], ascending=[False, True]
        )
        keep = list(order.index[:top])
    result = share.reindex(keep).fillna(0.0)
    rest = [name for name in named.index if name not in keep]
    if rest:
        result.loc[OTHER] = share.loc[rest].sum()
    if UNCLASSIFIED in share.index:
        result.loc[UNCLASSIFIED] = share.loc[UNCLASSIFIED]
    result.index.name = rank
    return result


def p_of(shares, relabelings):
    """How often labels dealt out anew, inside blocks if there are any, set the group means as far apart."""
    y = shares - shares.mean()
    return relabelings.p_value(design.group_sums(np.outer(y, y), relabelings)[0])


def compare(table, labels, block, permutations, seed):
    """Every taxon of ``table`` between the groups: (one row per taxon, one per taxon and pair, why not).

    The samples of ``table`` have to be at one depth. In shares of all reads a deep sample is smooth and a
    shallow one is coarse, and the two cannot change places in a permutation test.
    """
    sizes = labels.value_counts(sort=False)
    names = [g for g in dict.fromkeys(labels) if sizes[g] >= MINIMUM]
    tests = pd.DataFrame({"taxon": table.index, "p": np.nan, "p_adjusted": np.nan})
    pairs = pd.DataFrame(columns=["taxon", "group_a", "group_b", "difference", "p", "p_adjusted"])
    if len(names) < 2:
        return tests, pairs, f"有 {MINIMUM} 个以上独立样品的组不到两个"

    def allocations(chosen):
        inside = labels.isin(chosen).to_numpy()
        own = None if block is None else block[inside]
        return inside, design.Relabelings(labels[inside], own, permutations, seed)

    inside, every = allocations(names)
    if every.smallest_p >= 0.05:
        return tests, pairs, f"样品太少，打乱分组的方式不够多，最强的差别也只能得到 {p(every.smallest_p)}"
    shares = table.to_numpy(float)
    tests["p"] = [p_of(row[inside], every) for row in shares]
    tests["p_adjusted"] = c.adjust_pvalues(tests["p"])
    rows = []
    for a, b in itertools.combinations(names, 2):
        inside, two = allocations([a, b])
        for taxon, row in zip(table.index, shares):
            gap = row[(labels == a).to_numpy()].mean() - row[(labels == b).to_numpy()].mean()
            rows.append((taxon, a, b, gap, p_of(row[inside], two)))
    pairs = pd.DataFrame(rows, columns=pairs.columns[:-1])
    pairs["p_adjusted"] = pairs.groupby("taxon", sort=False)["p"].transform(design.holm)
    order = {taxon: i for i, taxon in enumerate(table.index)}
    return tests, pairs.sort_values("taxon", key=lambda x: x.map(order), kind="stable"), None


def draw(table, labels, stem):
    """A bar per sample. Many samples go without their names and in the order of the first taxon."""
    names, many = list(dict.fromkeys(labels)), table.shape[1] > NAMED
    samples = []
    for name in names:
        own = table.loc[:, (labels == name).to_numpy()]
        samples += list(
            own.iloc[0].sort_values(ascending=False, kind="stable").index if many else own.columns
        )
    width = 12.0 if many else max(5.0, 0.32 * len(samples) + 3)
    figure, axis = plt.subplots(figsize=(width, 4.2))
    base = 0
    for i, taxon in enumerate(table.index):
        colour = {OTHER: "#BDBDBD", UNCLASSIFIED: "#E6E6E6"}.get(taxon, COLOURS[i % len(COLOURS)])
        height = table.loc[taxon, samples].to_numpy()
        axis.bar(range(len(samples)), height, bottom=base, width=0.92, color=colour, label=taxon)
        base = base + height
    start = 0
    for name in names:
        size = int((labels == name).sum())
        axis.text(start + size / 2 - 0.5, 102, name, ha="center", va="bottom")
        if start:
            axis.axvline(start - 0.5, color="white", linewidth=3)
        start += size
    axis.set(ylim=(0, 100), xlim=(-0.6, len(samples) - 0.4), ylabel="Relative abundance (%)")
    if many:
        axis.set_xticks([])
        axis.set_xlabel(f"Samples, by {table.index[0]}")
    else:
        axis.set_xticks(range(len(samples)), samples, rotation=90, fontsize=8)
    handles, taxa = axis.get_legend_handles_labels()
    axis.legend(handles[::-1], taxa[::-1], bbox_to_anchor=(1.01, 1), loc="upper left")
    files = c.save_figure(figure, stem)
    plt.close(figure)
    return files[1]


def draw_groups(table, labels, tests, pairs, stem):
    """The share of every tested taxon in the independent samples, with letters where groups differ."""
    colours, taxa = c.group_colours(labels), list(tests["taxon"])
    columns = min(len(taxa), 5)
    rows = -(-len(taxa) // columns)
    width = min(max(1.7, 0.42 * len(colours) + 0.6), 3.2)
    figure, axes = plt.subplots(rows, columns, figsize=(width * columns, 2.4 * rows + 0.6), squeeze=False)
    for i, (axis, row) in enumerate(zip(axes.flat, tests.itertuples())):
        letters = None
        if row.p_adjusted < 0.05 and len(colours) > 2:
            own = pairs[(pairs["taxon"] == row.taxon)]
            apart = own[own["p_adjusted"] < 0.05]
            tested = list(dict.fromkeys([*own["group_a"], *own["group_b"]]))
            means = table.loc[row.taxon].groupby(labels.to_numpy()).mean()
            order = sorted(tested, key=lambda name: -means[name])
            letters = design.letters(order, list(zip(apart["group_a"], apart["group_b"])))
        figures.by_group(axis, table.loc[row.taxon], labels, colours, letters)
        if i + columns < len(taxa):
            axis.set_xticklabels([])
        axis.set_title(f"{row.taxon}\nadjusted {p(row.p_adjusted)}", fontsize=8.5, loc="left")
    for axis in axes[:, 0]:
        axis.set_ylabel("Relative abundance (%)")
    for axis in list(axes.flat)[len(taxa) :]:
        axis.set_visible(False)
    figure.tight_layout()
    files = c.save_figure(figure, stem)
    plt.close(figure)
    return files[1]


def about_differences(tests, means, sizes, rank):
    """One sentence on all tested taxa: whose share differs, between which groups most, and whose does not."""
    level_zh = RANKS_ZH.get(rank.lower(), "类群")
    means = means[[g for g in means.columns if sizes[g] >= MINIMUM]]
    clear = tests[tests["p_adjusted"] < 0.05]
    clear = clear.assign(gap=[np.ptp(means.loc[t].to_numpy()) for t in clear["taxon"]])
    clear = clear.sort_values("gap", ascending=False, kind="stable")
    values = {"tested": len(tests), "different": list(clear["taxon"])}
    if clear.empty:
        best = tests.loc[tests["p_adjusted"].idxmin()]
        return {
            "text": both(
                f"{len(tests)} 个主要的{level_zh}，没有一个的占比在各组之间有显著差别（校正后 p 最小的是 {best['taxon']}，"
                f"{p(best['p_adjusted'])}）。独立样品最少的一组只有 {min(sizes[g] for g in means.columns)} 个，小的差别查不出来，"
                "不能说各组相同。",
                f"None of the {len(tests)} main taxa differs in its share between groups (smallest adjusted p: "
                f"{best['taxon']}, {p(best['p_adjusted'])}), which does not show that the groups are the same.",
            ),
            "values": values,
        }
    parts, parts_en = [], []
    for row in clear.itertuples():
        own = means.loc[row.taxon].sort_values(ascending=False, kind="stable")
        high, low = own.index[0], own.index[-1]
        most, least = ("最高的是 ", "最低的是 ") if len(own) > 2 else ("", "")
        parts.append(
            f"{row.taxon}（{most}{quoted(high)}，平均 {own.iloc[0]:.1f}%；{least}{quoted(low)}，{own.iloc[-1]:.1f}%；"
            f"校正后 {p(row.p_adjusted)}）"
        )
        parts_en.append(
            f"{row.taxon} ({quoted(high, zh=False)} {own.iloc[0]:.1f}%, {quoted(low, zh=False)} {own.iloc[-1]:.1f}%, "
            f"adjusted {p(row.p_adjusted)})"
        )
        values[row.taxon] = {"highest": high, "lowest": low, "p_adjusted": row.p_adjusted}
    same = [t for t in tests["taxon"] if t not in set(clear["taxon"])]
    rest = f"没有检出差别的：{some(same)}。" if same else ""
    return {
        "text": both(
            f"{len(tests)} 个主要的{level_zh}里，{len(clear)} 个的占比在各组之间不同：{some(parts)}。{rest}",
            f"{len(clear)} of the {len(tests)} main taxa differ in their share between groups: "
            f"{some(parts_en, zh=False)}.",
        ),
        "values": values,
    }


def in_order(apart, zh):
    """``(low, high)`` pairs of groups as "a 低于 b、c；b 低于 c", or from the high side if that is shorter."""
    told = []
    for side, word in ((0, "低于" if zh else "below"), (1, "高于" if zh else "above")):
        others = {}
        for pair in apart:
            others.setdefault(pair[side], []).append(quoted(pair[1 - side], zh))
        told.append([f"{quoted(name, zh)} {word} {some(rest, zh=zh)}" for name, rest in others.items()])
    return ("，" if zh else ", ").join(min(told, key=len))


def about_pairs(tests, pairs):
    """Which groups differ, for the taxa of which the groups are not all alike; None if there is nothing to say."""
    parts, parts_en, values = [], [], {}
    for taxon in tests["taxon"][tests["p_adjusted"] < 0.05]:
        own = pairs[(pairs["taxon"] == taxon) & (pairs["p_adjusted"] < 0.05)]
        apart = [
            (r.group_a, r.group_b) if r.difference < 0 else (r.group_b, r.group_a) for r in own.itertuples()
        ]
        values[taxon] = apart
        parts.append(f"{taxon}：{in_order(apart, True) or '没有哪一对单独达到显著，说不出是哪几组'}")
        parts_en.append(f"{taxon}: {in_order(apart, False) or 'no single pair'}")
    if not parts:
        return None
    return {
        "text": both(
            f"两两比较，占比差别显著的：{'；'.join(parts)}。其余各对没有检出差别，见 pairs.tsv。",
            f"Pairs of groups with a significant difference: {'; '.join(parts_en)}.",
        ),
        "values": values,
    }


def about_group(name, here, mean):
    """The three taxa with the highest mean share of a group, with the range over its samples."""
    first = mean.drop([OTHER, UNCLASSIFIED], errors="ignore").sort_values(ascending=False).head(3)
    spans = {taxon: (here.loc[taxon].min(), here.loc[taxon].max()) for taxon in first.index}
    zh = "、".join(
        f"{taxon}（平均 {value:.1f}%，各样品 {spans[taxon][0]:.1f}–{spans[taxon][1]:.1f}%）"
        for taxon, value in first.items()
    )
    en = ", ".join(
        f"{taxon} ({value:.1f}% on average, {spans[taxon][0]:.1f}-{spans[taxon][1]:.1f}% across samples)"
        for taxon, value in first.items()
    )
    values = {
        "group": name,
        **first.to_dict(),
        "lowest": {t: v[0] for t, v in spans.items()},
        "highest": {t: v[1] for t, v in spans.items()},
    }
    text = both(
        f"{quoted(name)} 组平均占比最高的是 {zh}。", f"Highest mean share in {quoted(name, zh=False)}: {en}."
    )
    wide = [
        (high - low, f"{quoted(name)} 组的 {taxon}（{low:.1f}–{high:.1f}%）")
        for taxon, (low, high) in spans.items()
        if high - low >= SPREAD and here.shape[1] > 1
    ]
    return {"text": text, "values": values}, wide


def main(argv=None):
    inputs, settings, out = c.start(__file__, argv)
    abundance = c.read_abundance(inputs["abundance"])
    groups = c.read_groups(inputs["groups"], abundance.columns)
    columns = {key: options.column(settings, key) for key in ("group", "block", "unit")}
    top, seed = options.whole(settings, "top"), options.whole(settings, "seed", 0)
    permutations = options.whole(settings, "permutations", 99)
    wanted = None if settings["depth"] is None else options.whole(settings, "depth")
    taxonomy, rank = c.read_labels(inputs["taxonomy"]), settings["rank"]

    every = compose(abundance, taxonomy, rank, top)
    c.write_table(out / "composition.tsv", every, index=True)
    counts = depth.is_counts(abundance)
    data = design.independent_samples(abundance, groups, **columns, counts=counts, strict=True)
    # Shares are right on average at any depth, so a table without counts needs no warning
    one = level(data.abundance, data.labels, wanted, counts) if counts else Level(data.abundance, None)
    labels = data.labels[one.abundance.columns]
    block = None if data.block is None else data.block[one.abundance.columns]
    sizes = labels.value_counts(sort=False)
    taxa = [taxon for taxon in every.index if taxon not in (OTHER, UNCLASSIFIED)]
    shares = compose(one.abundance, taxonomy, rank, keep=taxa)
    means = shares.T.groupby(labels, sort=False).mean().T
    c.write_table(out / "group_means.tsv", means, index=True)
    drawn = compose(one.drawn(seed), taxonomy, rank, keep=taxa).loc[taxa]
    tests, pairs, why_not = compare(drawn, labels, block, permutations, seed)
    c.write_table(out / "tests.tsv", tests)
    c.write_table(out / "pairs.tsv", pairs)

    labels_of_all = c.group_labels(groups, columns["group"])
    files = [
        (
            draw(every, labels_of_all, out / "composition"),
            "每根柱子是一个样品，全部样品都画了"
            + (
                f"；样品多，没有写名字，每组里按 {taxa[0]} 的占比从高到低排" if every.shape[1] > NAMED else ""
            ),
            "Community composition, one bar per sample",
        )
    ]
    findings, limits, wide = [], [], []
    if why_not is None:
        findings.append(about_differences(tests, means, sizes, rank))
        if (sizes >= MINIMUM).sum() > 2 and (told := about_pairs(tests, pairs)):
            findings.append(told)
        shown = labels[labels.isin([g for g in sizes.index if sizes[g] >= MINIMUM])]
        files.insert(
            0,
            (
                draw_groups(shares[shown.index], shown, tests, pairs, out / "taxa_by_group"),
                f"主要类群在各组的占比：{figures.drawn_as(shown)[0]}"
                + ("；没有相同字母的两组差别显著" if shown.nunique() > 2 else ""),
                f"Share of the main taxa by group: {figures.drawn_as(shown)[1]}",
            ),
        )
        limits.append(
            both(
                "占比此消彼长：一个类群多了，别的类群的占比就会降。所以占比下降不等于数量减少，要说数量得有绝对定量。",
                "Shares depend on each other: where one taxon grows, the shares of the others fall. A lower share is "
                "not a lower number of cells.",
            )
        )
    else:
        limits.append(
            both(
                f"各组的占比没有做检验：{why_not}。下面的高低只是描述，不能说组间有差别。",
                "The groups were not tested, because there are too few samples; the shares only describe them.",
            )
        )
    for name in means.columns:
        told, spans = about_group(name, shares.loc[:, (labels == name).to_numpy()], means[name])
        findings.append(told)
        wide += spans
    if wide:
        wide = [text for _, text in sorted(wide, key=lambda x: -x[0])]
        limits.append(
            both(
                f"组内样品之间差得很大，最大的几处：{some(wide, 4)}。平均值代表不了每个样品，也容易被一两个样品带偏，"
                "要和图上的每根柱子一起看。",
                "Samples within a group differ widely, so the mean does not stand for every sample.",
            )
        )
    if UNCLASSIFIED in every.index and every.loc[UNCLASSIFIED].mean() > 30:
        share = every.loc[UNCLASSIFIED].mean()
        limits.append(
            both(
                f"平均有 {share:.1f}% 的丰度在这个等级没有分类结果，占比只能说明已分类的部分。",
                f"On average {share:.1f}% of abundance has no name at this rank.",
            )
        )
    limits += [*data.notes, *(note for note in one.notes if note is not one.uneven)]
    levelled = (
        f"检验时每个样品随机抽 {one.reads:,} 条 reads，免得测得深浅不同造成假差别；" if one.reads else ""
    )
    inside = "在区组内" if block is not None else ""
    tested = (
        f"{levelled}{inside}随机打乱样品的分组最多 {permutations:,} 次，看各组平均占比碰巧会差多少；几个类群的 p 值用 "
        "Benjamini-Hochberg 校正，两两比较在每个类群里用 Holm 校正。"
    )
    c.write_summary(
        out / "summary.json",
        module="composition",
        question=both(
            "每个样品里主要是哪些类群，各组之间有什么不同？",
            "Which taxa make up each sample, and how do the groups differ?",
        ),
        method=both(
            f"每个样品的丰度除以该样品总丰度，按 {rank} 汇总；未分类的和不在前 {top} 名的都留在分母里。组平均只用独立样品。"
            + (tested if why_not is None else ""),
            f"Abundance as a share of each sample's total, summed by {rank}; unclassified and minor taxa stay in "
            "the denominator. Group means are over independent samples."
            + (
                f" Differences were tested by up to {permutations:,} permutations of the samples"
                f"{' within blocks' if block is not None else ''}"
                f"{f', each cut to {one.reads:,} reads at random' if one.reads else ''}; p values are adjusted after "
                "Benjamini-Hochberg over taxa and after Holm over the pairs of one taxon."
                if why_not is None
                else ""
            ),
        ),
        findings=findings,
        limits=limits,
        tables=[
            {"file": name, "title": both(zh, en)}
            for name, zh, en in (
                ("composition.tsv", "各样品的类群占比（%）", "Share per sample (%)"),
                ("group_means.tsv", "各组平均占比（%），每块地只算一次", "Mean share per group (%)"),
                ("tests.tsv", "各类群的占比在组间有没有差别", "Differences in share between groups"),
                ("pairs.tsv", "两两比较，差值是百分点", "Pairs of groups, difference in percentage points"),
            )
        ],
        figures=[{"file": name, "title": both(zh, en)} for name, zh, en in files],
        settings=settings,
    )


if __name__ == "__main__":
    try:
        main()
    except c.TableError as error:
        raise SystemExit(f"composition: {error}") from None
