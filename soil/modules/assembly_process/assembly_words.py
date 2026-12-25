"""What the numbers of assembly_process say, one sentence for all groups at a time."""

import numpy as np
from community.text import both, quoted, some

ALL = "all samples"
FEW_PAIRS = 0.1  # share of pairs beyond chance that still counts as close to random sampling
AT_LIMIT = 0.99  # a migration rate above this ran into its upper limit of 1
GOOD_FIT = 0.5  # R² of the neutral model below which its migration rate says nothing
PROCESSES = {
    "heterogeneous selection": ("异质选择", "环境不同，选出不同的类群"),
    "homogeneous selection": ("同质选择", "环境相似，选出相近的类群"),
    "dispersal limitation": ("扩散限制", "微生物不容易从一处传到另一处，各处各变各的"),
    "homogenizing dispersal": ("同质扩散", "传播频繁，各处趋于一样"),
    "undominated": ("没有哪个过程占主导", "不超出随机，包括漂变"),
}
NULLS = {
    "main": "所有样品做物种库，按出现频率抽类群",
    "group pool": "只用本组样品做物种库",
    "stricter": "保持每个类群的出现频率不变",
}


def percent(value):
    return f"{100 * value:.0f}%"


def span(low, high, of="95% 范围 "):
    return f"（{of}{percent(low)}–{percent(high)}）" if np.isfinite(low) else ""


def called(group, zh=True):
    return ("全部样品" if zh else ALL) if group == ALL else quoted(group, zh)


def listed(groups, zh=True):
    return some([called(g, zh) for g in groups], zh=zh)


def beyond_chance(seen, chance):
    """Are there far more such pairs than random communities have? ``by_chance`` may be half of the truth."""
    return seen > 3 * chance + FEW_PAIRS


def about_processes(shares, names):
    """The leading process within every group, and what selection adds up to."""
    parts, parts_en, selection, values, met = [], [], [], {}, []
    for g in names:
        own = shares[shares["set"] == g]
        best, chosen = own.loc[own["share"].idxmax()], own["share"].iloc[:2].sum()
        zh = PROCESSES[best["process"]][0]
        met += [best["process"]] if best["process"] not in met else []
        unit = "" if parts else " 的样品对"
        parts.append(
            f"{called(g)} 是{zh}，占 {percent(best['share'])}{unit}{span(best['low'], best['high'])}"
        )
        parts_en.append(f"{called(g, False)}: {best['process']}, {percent(best['share'])} of pairs")
        selection.append(f"{called(g)} {percent(chosen)}")
        values[g] = {k: best[k] for k in ("process", "share", "low", "high")} | {"selection": chosen}
    meant = "；".join(f"{PROCESSES[p][0]}：{PROCESSES[p][1]}" for p in met)
    return {
        "text": both(
            f"样品两两比较，组内最常见的过程：{some(parts)}。环境选择（异质和同质加在一起）占：{some(selection)}。{meant}。",
            f"The most common process within groups: {some(parts_en, zh=False)}.",
        ),
        "values": {"processes": values},
    }


def about_between(shares, pairs):
    """The same between two groups."""
    parts, parts_en, values = [], [], {}
    for a, b in pairs:
        own = shares[shares["set"] == f"{a} vs {b}"]
        best, chosen = own.loc[own["share"].idxmax()], own["share"].iloc[:2].sum()
        parts.append(
            f"{called(a)} 和 {called(b)} 之间是{PROCESSES[best['process']][0]}（占 {percent(best['share'])}，"
            f"环境选择合计 {percent(chosen)}）"
        )
        parts_en.append(f"{a} and {b}: {best['process']} ({percent(best['share'])})")
        values[f"{a} vs {b}"] = {"process": best["process"], "share": best["share"], "selection": chosen}
    return {
        "text": both(
            f"不同组的样品相比，最常见的过程：{some(parts)}。", f"Between groups: {some(parts_en, zh=False)}."
        ),
        "values": {"processes": values},
    }


def about_pairs(names, seen, chance, tree, lacking):
    """Is there more between the samples than chance? Without a tree this is the first thing to know.

    ``seen`` and ``chance``: per group the shares of pairs clearly less and clearly more alike than random
    draws, in these samples and in random ones. ``lacking``: no tree was given at all.
    """
    total, expected = seen.sum(axis=1), chance.sum(axis=1)
    kinds = [
        "beyond" if beyond_chance(s, x).any() else "unclear" if x.max() > FEW_PAIRS else "close"
        for s, x in zip(seen, chance)
    ]
    groups = {k: [i for i, kind in enumerate(kinds) if kind == k] for k in ("beyond", "close", "unclear")}
    chosen = {k: ([], []) for k in groups}
    for kind, where in groups.items():
        for i in where:
            first = " 有" if kind == "beyond" and i == where[0] else ""
            only = "只" if kind == "beyond" else "也"
            chosen[kind][0].append(
                f"{called(names[i])}{first} {percent(total[i])}（碰巧{only}会有 {percent(expected[i])}）"
            )
            chosen[kind][1].append(
                f"{called(names[i], False)} {percent(total[i])} ({percent(expected[i])} by chance)"
            )
    zh, en = [], []
    if groups["beyond"]:
        zh.append(
            f"样品之间的差异不只是碰巧：明显偏离随机抽样的样品对，{some(chosen['beyond'][0])}，所以不要写成“以随机过程为主”。"
        )
        en.append(f"Pairs clearly beyond random sampling: {some(chosen['beyond'][1], zh=False)}.")
    if groups["close"]:
        zh.append(f"看不出偏离随机抽样的：偏离的样品对，{some(chosen['close'][0])}。")
        en.append(f"Not told from random sampling: {some(chosen['close'][1], zh=False)}.")
    if groups["unclear"]:
        zh.append(
            f"分不清是不是随机的：偏离的样品对，{some(chosen['unclear'][0])}；样品少、测得浅，或者优势类群处处都有时，随机抽出来的"
            "样品也会有不少偏离。"
        )
        en.append(f"Undecided, as random samples depart as well: {some(chosen['unclear'][1], zh=False)}.")
    zh, en = "".join(zh), " ".join(en)
    if not tree:
        why = "没有系统发育树" if lacking else "系统发育树这次用不上"
        zh = f"{why}，回答不了“是环境选择还是扩散”。能说的是：{zh}"
        en = f"Without a usable tree selection and dispersal cannot be told apart. {en}"
    values = {
        g: dict(zip(("less_alike", "more_alike", "less_by_chance", "more_by_chance"), map(float, (*s, *x))))
        for g, s, x in zip(names, seen, chance)
    }
    return {"text": both(zh, en), "values": {"pairs": values, "beyond_chance": kinds}}


def about_direction(names, seen, tree):
    """Less alike or more alike: what either may mean."""
    parts = [f"{called(g)} {percent(s[0])} 和 {percent(s[1])}" for g, s in zip(names, seen)]
    parts_en = [f"{called(g, False)} {percent(s[0])} and {percent(s[1])}" for g, s in zip(names, seen)]
    rest = "" if tree else "没有树，这两种原因分不开。"
    return {
        "text": both(
            f"和随机抽样比，明显更不像的和明显更像的样品对各占：{some(parts)}。更不像，可能是环境不同，也可能是微生物传不过去；更像，"
            f"可能是环境相近，也可能是传播频繁。{rest}",
            f"Pairs clearly less and clearly more alike than random draws: {some(parts_en, zh=False)}.",
        ),
        "values": {},
    }


def about_ratio(names, ratios, seen, chance, expected, others, moved):
    """The stochasticity ratio of all groups, and that a high one is no evidence of chance.

    ``expected``: mean similarity of random draws; ``others``: the other null models that were tried; ``moved``:
    groups whose ratio is on the other side of 50% under one of them.
    """
    main = ratios[ratios["null_model"] == "main"].set_index("group").loc[names]
    parts, parts_en, misleading = [], [], []
    for k, g in enumerate(names):
        row = main.loc[g]
        if not np.isfinite(row["ratio"]):
            parts.append(f"{called(g)} 算不出来（样品共有的类群太少）")
            parts_en.append(f"{called(g, False)} none")
            continue
        parts.append(f"{called(g)} {percent(row['ratio'])}{span(row['low'], row['high'])}")
        parts_en.append(f"{called(g, False)} {percent(row['ratio'])}")
        if row["ratio"] > 0.5 and beyond_chance(seen[k], chance[k])[0]:
            misleading.append(k)
    zh = f"随机性比例（越接近 100% 越像随机抽样）：{some(parts)}。"
    en = f"Stochasticity ratio: {some(parts_en, zh=False)}."
    if misleading:
        which = (
            "这些数" if len(misleading) == len(names) else f"{listed([names[k] for k in misleading])} 的数"
        )
        zh += (
            f"{which}高，不等于随机过程占这么多：样品共有的类群少（随机抽样时的相似度平均只有 "
            f"{percent(np.mean([expected[k] for k in misleading]))}），“更不像”在这个比例里几乎显不出来，要以上面的样品对为准。"
        )
        en += " A high value does not mean that chance prevails where samples share little."
    if main["ratio"].notna().any():
        tried = "、".join(f"“{NULLS[k]}”" for k in others)
        if moved:
            zh += f"换别的零模型（{tried}），{listed(moved)} 会换到 50% 的另一边，不要写成确定的结论。"
            en += f" Under another null model it crosses 50% in {listed(moved, False)}."
        else:
            zh += f"换别的零模型（{tried}），没有一组换到 50% 的另一边。"
            en += " No group crosses 50% under the other null models."
    values = {g: {k: main.loc[g, k] for k in ("ratio", "low", "high")} for g in names}
    return {"text": both(zh, en), "values": {"ratios": values, "null_models": list(others)}}


def about_groups(rows, tree):
    """Do groups differ? (finding or None, limits)."""
    label = {"stochasticity ratio": "随机性比例", "mean beta-NTI": "平均 βNTI"}
    clear = [r for r in rows if r["q"] <= 0.05]
    tested = [r for r in rows if np.isfinite(r["q"])]
    if not tested:
        return None, []
    limits, zh, en = [], "", ""

    def told(chosen):
        return some(
            [
                f"{label[r['measure']]}，{called(r['group_1'])} 是 {r['value_1']:.2f}，{called(r['group_2'])} 是 "
                f"{r['value_2']:.2f}（校正后 p = {r['q']:.3f}）"
                for r in chosen
            ]
        ), some(
            [
                f"{r['measure']} {r['value_1']:.2f} in {r['group_1']}, {r['value_2']:.2f} in {r['group_2']} "
                f"(adjusted p {r['q']:.3f})"
                for r in chosen
            ],
            zh=False,
        )

    firm, loose = ([r for r in clear if r["own_pool_agrees"] is wanted] for wanted in (True, False))
    if firm:
        part = told(firm)
        zh += f"组间有差别，只用本组样品做物种库时也是这样：{part[0]}。"
        en += f"Groups differ, also with each group as its own pool: {part[1]}. "
    if loose:
        part = told(loose)
        zh += f"只在把所有样品合成一个物种库时才有的差别：{part[0]}。这多半只说明两组的优势类群不同，不要写成构建过程不同。"
        en += (
            f"Differences seen only with all samples as one pool: {part[1]}. "
            "They most likely show other dominant features, not other processes. "
        )
    if clear and len(clear) < len(tested):
        zh += "其余没有显著差别。"
    if not clear:
        zh = f"各组的随机性比例{'和平均 βNTI ' if tree else ''}没有检出显著差别；样品少时，这不能证明各组一样。"
        en = "No significant difference between groups, which does not show that they are the same."
    if any(r["measure"] == "stochasticity ratio" for r in firm):
        limits.append(
            both(
                "随机性比例有差别，不等于构建过程不同：这个数也受优势类群影响。模拟里两组组内的变化方式完全一样、"
                "只是类群组成很不一样时，它仍常常相差 0.2 左右。要说过程不同，还需要环境数据或实验。",
                "A difference in the stochasticity ratio does not show different processes: the ratio also follows "
                "the dominant features. In simulated groups that varied in just the same way but held other "
                "features it often differed by about 0.2.",
            )
        )
    values = {"tested": len(tested), "significant": len(clear), "comparisons": rows}
    return {"text": both(zh, en.strip()), "values": values}, limits


def about_neutral(parameters):
    """The neutral model of all groups; a rate is quoted only where the model fits and found one."""
    good, limit, poor = [], [], []
    for _, r in parameters.iterrows():
        (poor if r["r2"] < GOOD_FIT else limit if r["migration_rate"] > AT_LIMIT else good).append(r)
    parts, parts_en = [], []
    if good:
        told = [
            f"{called(r['group'])} 迁移率 m = {r['migration_rate']:.2g}"
            + (f"（95% 范围 {r['low']:.2g}–{r['high']:.2g}）" if np.isfinite(r["low"]) else "")
            + f"，R² = {r['r2']:.2f}"
            for r in good
        ]
        parts.append(f"各类群的出现频率大体符合它的：{some(told)}")
        parts_en.append(
            "roughly fits "
            + some(
                [f"{r['group']} (m = {r['migration_rate']:.2g}, R² = {r['r2']:.2f})" for r in good], zh=False
            )
        )
    if limit:
        parts.append(
            f"{listed([r['group'] for r in limit])} 的迁移率顶到了上限 1：各样品就像从同一个物种库里随机抽的，看不出扩散受限；"
            "1 只是上限，不要当成“迁移率 100%”引用"
        )
        parts_en.append(f"m ran into its upper limit of 1 in {listed([r['group'] for r in limit], False)}")
    if poor:
        told = some([f"{called(r['group'])} R² = {r['r2']:.2f}" for r in poor])
        parts.append(
            f"拟合差、迁移率不要引用的：{told}" if good + limit else f"拟合得差，迁移率不要引用：{told}"
        )
        parts_en.append(f"fits poorly in {listed([r['group'] for r in poor], False)}")
    values = {
        r["group"]: {k: r[k] for k in ("r2", "migration_rate", "low", "high")}
        for _, r in parameters.iterrows()
    }
    return {
        "text": both(
            f"中性模型（只有随机的出生、死亡和迁移）：{'。'.join(parts)}。",
            f"The neutral model {'; '.join(parts_en)}.",
        ),
        "values": {"neutral": values},
    }


def method_text(settings, reads, tree, groups, within=False):
    """What was done in this run, and nothing else. ``within``: labels were permuted inside blocks."""
    times = settings["randomizations"]
    level = f"每个样品抽平到 {reads:,} 条 reads。" if reads else ""
    level_en = f"Samples were rarefied to {reads:,} reads. " if reads else ""
    if tree:
        zh = (
            "先检验近缘的类群习性是否更相近（系统发育信号），再给每对样品归类：βNTI 大于 2 是异质选择，小于 −2 是同质选择；其余的看 "
            "RCbray，大于 0.95 是扩散限制，小于 −0.95 是同质扩散，剩下的没有哪个过程占主导（Stegen 等 2013）。"
        )
        en = (
            "Phylogenetic signal was tested first; pairs of samples were then assigned to processes by beta-NTI (2) and "
            "RCbray (0.95) after Stegen et al. 2013. "
        )
    else:
        zh = "每对样品和随机抽样比：RCbray 大于 0.95 算明显更不像，小于 −0.95 算明显更像；同样的数在随机造出来的样品里也算一遍，作为对照。"
        en = "Pairs of samples were called less or more alike than random draws at an RCbray of 0.95. "
    zh = (
        f"{level}随机抽样是零模型：各样品的类群数和 reads 数不变，类群按出现频率抽，随机 {times} 次。{zh}随机性比例是按 Ning 等 2019 "
        "的思路自己定义的，不能和 NST 软件的数值比；中性模型按 Sloan 等 2006 拟合。95% 范围是每次去掉一个样品算出来的（刀切法）"
        + (f"；组间比较{'在区组内' if within else ''}随机打乱样品的分组。" if groups else "。")
    )
    en = (
        f"{level_en}Null communities ({times}) kept the richness and reads of every sample and drew features by their "
        f"occupancy. {en}The stochasticity ratio follows the idea of Ning et al. 2019 but is not their NST; the neutral "
        "model is that of Sloan et al. 2006. Ranges leave out one sample at a time"
        + (
            f"; groups were compared by permuting samples{' within blocks' if within else ''}."
            if groups
            else "."
        )
    )
    return both(zh, en)
