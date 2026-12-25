"""Indicator taxa (group-equalised IndVal with a restricted permutation test) and core taxa."""

import math
import sys
from itertools import combinations
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import community as c  # noqa: E402
from community import depth, design, options  # noqa: E402
from community.level import level  # noqa: E402
from community.taxa import called, described  # noqa: E402
from community.text import both, quoted, some  # noqa: E402

QUESTION = both(
    "看到哪些特征（丰度表里的一行）就能猜出样品来自哪一组？哪些特征几乎每个样品都有？",
    "Which taxa tell which group a sample comes from, and which are present almost everywhere?",
)
CORE_PREVALENCE = (0.5, 0.6, 0.7, 0.8, 0.9, 1.0)
CORE_ABUNDANCE = (0.0, 0.01, 0.1, 1.0)
JOIN = " + "
LEAST = 3  # independent samples in a group: from fewer, chance and pattern look the same
MOST_SETS = 200
DRAWN = 30  # indicators in the figure


def group_sets(count, combine):
    """Membership vectors of the single groups and, if asked, of combinations short of all groups.

    Sizes are added while there are at most MOST_SETS: ten groups have 1022 combinations, which would take
    hours, and "any seven of the ten groups" indicates little.
    """
    sets = [(i,) for i in range(count)]
    for size in range(2, count if combine else 2):
        if len(sets) + math.comb(count, size) > MOST_SETS:
            break
        sets += combinations(range(count), size)
    return sets, np.array([[i in s for i in range(count)] for s in sets], dtype=float)


def indval(means, found, sizes, member):
    """Specificity A, fidelity B and sqrt(A B) of every group set (Caceres & Legendre 2009, IndVal.g).

    ``means``: mean share in each group, ``found``: in how many of its samples a feature was seen, both with
    the groups last. A: of the summed group means, the part that lies inside the set; B: how often the feature
    is seen there.
    """
    total = means.sum(axis=-1, keepdims=True)
    inside = means @ member.T
    inside = np.divide(inside, total, out=np.zeros_like(inside), where=total > 0)
    faithful = found @ member.T / (member @ sizes)
    return inside, faithful, np.sqrt(inside * faithful)


def indicators(share, seen, every, combine, standardise=True):
    """One row per feature: the set of groups it indicates best, and its p value over all sets.

    By chance alone a feature found everywhere reaches 0.87 for three of four groups, and any feature may do so
    for a group of three samples. The largest IndVal is therefore mostly theirs, and what one group has more of
    than the others drowns. So each IndVal is first counted in standard deviations above its mean over the
    allocations, as TITAN does (Baker & King 2010 Methods Ecol. Evol. 1:25). tests/benchmark.py compares the two;
    without ``standardise`` this is multipatt of indicspecies.

    Sets of equally large groups share one mean and deviation: the random allocations give them slightly
    different ones, and what is a tie between two groups would be decided, and its p value halved, by luck.
    """
    sets, member = group_sets(len(every.names), combine)
    codes, count, rows = every.codes, len(every.names), []
    sizes = np.bincount(codes[0], minlength=count)
    x, y = share.to_numpy(), seen.to_numpy(float)
    kinds = [sorted(map(tuple, every.table.T[list(s)])) for s in sets]  # samples of its groups in each block
    alike = np.array([[one == other for other in kinds] for one in kinds], dtype=float)
    alike /= alike.sum(axis=0)
    step = max(1, int(1e7 // (len(codes) * len(sets))))  # features at a time, to stay below 1 GB
    for first in range(0, len(x), step):
        part = slice(first, first + step)
        inside_group = [(codes == g).T.astype(float) for g in range(count)]
        means = np.stack([x[part] @ g / n for g, n in zip(inside_group, sizes)], axis=-1)
        found = np.stack([y[part] @ g for g in inside_group], axis=-1)
        a, b, value = indval(means, found, sizes, member)  # features x allocations x sets
        middle = value.mean(axis=1) @ alike
        spread = np.sqrt(np.maximum((value**2).mean(axis=1) @ alike - middle**2, 0))
        middle, spread = middle[:, None], spread[:, None]
        score = np.divide(value - middle, spread, out=np.zeros_like(value), where=spread > 1e-6)
        order = score if standardise else value
        # Ties go to the smaller set, which comes first; rounding keeps noise in the last digit from deciding.
        best = np.round(order[:, 0], 9).argmax(axis=1)  # allocation 0 is the groups as they are
        at = np.arange(len(best)), 0, best
        reached = order.max(axis=2) >= order[at][:, None] - 1e-9
        rows.append(
            pd.DataFrame(
                {
                    "feature": share.index[part],
                    "indicates": [JOIN.join(every.names[i] for i in sets[k]) for k in best],
                    "indval": value[at],
                    "specificity": a[at],
                    "fidelity": b[at],
                    "above_chance_sd": score[at],
                    "p": reached.mean(axis=1),
                }
            )
        )
    result = pd.concat(rows, ignore_index=True)
    result["q"] = c.adjust_pvalues(result["p"])
    return result


def core_counts(share, seen, labels):
    """Number of core taxa and their share of abundance, for a grid of thresholds, overall and per group."""
    rows = []
    for name in [None, *dict.fromkeys(labels)]:
        units = labels.index if name is None else labels.index[labels == name]
        prevalence, mean = seen[units].mean(axis=1), share[units].mean(axis=1)
        for least in CORE_PREVALENCE:
            for amount in CORE_ABUNDANCE:
                core = is_core(prevalence, mean, least, amount)
                rows.append(
                    {
                        "group": "all samples" if name is None else name,
                        "min_prevalence": least,
                        "min_mean_percent": amount,
                        "core_taxa": int(core.sum()),
                        "share_of_abundance_percent": mean[core].sum(),
                    }
                )
    return pd.DataFrame(rows)


def is_core(prevalence, mean, least, amount):
    """Prevalence to the nearest percent: an expected 99.9% is 'in every sample'."""
    return (prevalence.round(2) >= least - 1e-9) & (mean >= amount) & (mean > 0)


def strongest(found, groups, most=DRAWN):
    """The indicators to draw: of every group in turn the one that is furthest above chance, until there are ``most``.

    By their IndVal alone the first thirty would mostly be those of the group with the fewest samples, and one
    group's only indicator would not be seen.
    """
    order = [*groups, *(n for n in dict.fromkeys(found["indicates"]) if n not in groups)]
    ranked = found.sort_values(["above_chance_sd", "feature"], ascending=[False, True])
    turn = ranked.groupby("indicates").cumcount()
    ranked = ranked.assign(turn=turn, place=ranked["indicates"].map({n: i for i, n in enumerate(order)}))
    chosen = ranked.sort_values(["turn", "place"], kind="stable").head(most)
    return chosen.sort_values(["place", "turn"], kind="stable").drop(columns=["turn", "place"])


def draw_indicators(result, share, labels, names, stem, alpha):
    """Mean share per group of the strongest indicators, scaled per feature, with their IndVal."""
    groups, sizes = list(dict.fromkeys(labels)), labels.value_counts()
    top = strongest(result[result["q"] <= alpha], groups) if len(result) else result
    if top.empty:
        figure, axis = plt.subplots(figsize=(6, 2))
        axis.text(0.5, 0.5, "No indicator taxon after correction", ha="center", va="center")
        axis.set_axis_off()
    else:
        means = share.loc[top["feature"]].T.groupby(labels.to_numpy(), sort=False).mean().T[groups]
        scaled = means.div(means.sum(axis=1), axis=0) * 100
        height = max(3.6, 0.24 * len(top) + 1.6)
        figure, (axis, bars) = plt.subplots(
            1, 2, figsize=(4.8 + 0.7 * len(groups), height), width_ratios=[len(groups) * 0.7, 2], sharey=True
        )
        image = axis.imshow(scaled, aspect="auto", cmap="Greys", vmin=0, vmax=100)  # the darker the more
        ticks = [f"{g} (n = {sizes[g]})" for g in groups]
        axis.set_xticks(range(len(groups)), ticks, rotation=45, ha="right", rotation_mode="anchor")
        axis.set_yticks(range(len(top)), [names[f] for f in top["feature"]], fontsize=8)
        colours = c.group_colours(labels)
        bars.barh(
            range(len(top)),
            top["indval"],
            color=[colours.get(n, "#7F7F7F") for n in top["indicates"]],
            height=0.7,
        )
        bars.set(xlim=(0, 1), xlabel="IndVal (0 to 1)")
        bars.tick_params(axis="y", left=False, labelleft=False)
        bars.spines[["top", "right"]].set_visible(False)
        used = list(dict.fromkeys(top["indicates"]))
        single = [n for n in groups if n in used]
        handles = [plt.Rectangle((0, 0), 1, 1, color=colours[n]) for n in single]
        if len(single) < len(used):
            handles.append(plt.Rectangle((0, 0), 1, 1, color="#7F7F7F"))
            single.append("several groups")
        bars.legend(
            handles, single, title="Indicates", frameon=False, bbox_to_anchor=(1.02, 1), loc="upper left"
        )
        scale = bars.inset_axes([1.1, 0, 0.07, min(0.5, 1.6 / height)])
        figure.colorbar(image, cax=scale, label="Share of the\ngroup means (%)")
    files = c.save_figure(figure, stem)
    plt.close(figure)
    return files


def draw_core(table, labels, stem, settings):
    names = ["all samples", *dict.fromkeys(labels)]
    colours = {"all samples": "#000000", **{k: v for k, v in c.group_colours(labels).items()}}
    figure, axes = plt.subplots(
        1, len(CORE_ABUNDANCE), figsize=(2.6 * len(CORE_ABUNDANCE) + 1.5, 3.2), sharey=True
    )
    marks = "osD^vP*X"
    for axis, amount in zip(axes, CORE_ABUNDANCE):
        part = table[table["min_mean_percent"] == amount]
        for i, name in enumerate(names):
            line = part[part["group"] == name]
            axis.plot(
                line["min_prevalence"] * 100,
                line["core_taxa"],
                marker=marks[i % len(marks)],
                markersize=4,
                color=colours[name],
                label=name,
            )
        axis.set_title("Any mean share" if amount == 0 else f"Mean share $\\geq$ {amount:g}%", fontsize=10)
        axis.axvline(settings["core_prevalence"] * 100, color="#9E9E9E", linewidth=0.8, linestyle="--")
        axis.set_xlabel("Prevalence at least (%)")
        axis.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("Number of core taxa")
    axes[0].set_ylim(bottom=0)
    axes[-1].legend(frameon=False, bbox_to_anchor=(1.02, 1), loc="upper left")
    figure.tight_layout()
    files = c.save_figure(figure, stem)
    plt.close(figure)
    return files


def core_taxa(share, seen, labels, names, settings):
    limits = settings["core_prevalence"], settings["core_abundance"]
    prevalence, mean = seen.mean(axis=1), share.mean(axis=1)
    table = pd.DataFrame(
        {
            "feature": share.index,
            "name": [names[f] for f in share.index],
            "prevalence": prevalence,
            "mean_percent": mean,
            "core": is_core(prevalence, mean, *limits),
        }
    )
    for name in dict.fromkeys(labels):
        own = labels.index[labels == name]
        table[f"prevalence_{name}"] = seen[own].mean(axis=1)
        table[f"core_{name}"] = is_core(seen[own].mean(axis=1), share[own].mean(axis=1), *limits)
    return table


def unsuited(labels, small, sizes, every, block, alpha):
    """Why the indicator test cannot be done, or None. ``small``: the groups left out, ``sizes``: of all."""
    if len(sizes) < 2:
        return both(
            "只有一个组，指示类群要有两个以上的组才能比。", "there is only one group; indicators need two."
        )
    if labels.nunique() < 2:
        listed = "、".join(f"{quoted(g)}（{sizes[g]} 个）" for g in small)
        listed_en = ", ".join(f"{quoted(g, zh=False)} ({sizes[g]})" for g in small)
        return both(
            f"至少有 {LEAST} 个独立样品的组不到两个，分不清偶然和规律。样品不够的有：{listed}；"
            f"每组至少准备 {LEAST} 个，最好 5 个以上。",
            f"fewer than two groups have {LEAST} independent samples. Too small: {listed_en}; five or more in "
            "every group are better.",
        )
    if every.smallest_p > alpha:
        lacking = every.missing(alpha)
        more = f"再加 {lacking} 个区组" if block is not None else f"每组再加 {lacking} 个独立样品"
        more_en = f"{lacking} more blocks" if block is not None else f"{lacking} more samples in every group"
        return both(
            f"样品太少，总共只有 {every.total} 种分组方法，p 值最小也有 {every.smallest_p:.2f}，"
            f"不可能达到 {alpha:g}。{more}才够。",
            f"these samples can be put into groups in only {every.total} ways, so p is at least "
            f"{every.smallest_p:.2f}. It takes {more_en}.",
        )
    return None


def main(argv=None):
    inputs, settings, out = c.start(__file__, argv)
    abundance = c.read_abundance(inputs["abundance"])
    groups = c.read_groups(inputs["groups"], abundance.columns)
    taxonomy = c.read_labels(inputs["taxonomy"]) if inputs["taxonomy"] else None
    columns = {key: options.column(settings, key) for key in ("group", "block", "unit")}
    permutations, seed = options.whole(settings, "permutations", 99), options.whole(settings, "seed", 0)
    alpha = options.number(settings, "alpha", 0, 1)
    wanted = None if settings["depth"] is None else options.whole(settings, "depth")
    counts = depth.is_counts(abundance)
    data = design.independent_samples(abundance, groups, **columns, counts=counts, strict=True)
    levelled = level(data.abundance, data.labels, wanted, counts)
    units, reads = levelled.abundance, levelled.reads
    labels = data.labels[units.columns]
    names = {feature: called(feature, taxonomy) for feature in units.index}
    limits = [*data.notes, *levelled.notes]

    # Core taxa are described, not tested: here the exact chance of being seen at the common depth is best.
    share = units / units.sum() * 100
    seen = pd.DataFrame(1 - depth.missing_chance(units, reads), units.index, units.columns)
    core = core_taxa(share, seen, labels, names, settings)
    grid = core_counts(share, seen, labels)
    c.write_table(out / "core_taxa.tsv", core)
    c.write_table(out / "core_thresholds.tsv", grid)
    core_files = draw_core(grid, labels, out / "core_thresholds", settings)

    # Indicators are tested, and only samples of the same depth may change places.
    sizes = labels.value_counts()
    even = sizes.max() < 1.5 * sizes.min()
    small = c.groups_below(labels, LEAST)
    labels = labels[~labels.isin(small)]
    block = None if data.block is None else data.block[labels.index]
    every = design.Relabelings(labels, block, permutations, seed) if labels.nunique() > 1 else None
    drawn = levelled.drawn(seed)[labels.index]
    share, seen = drawn / drawn.sum() * 100, drawn > 0
    needed = max(LEAST, math.ceil(settings["min_prevalence"] * len(labels) - 1e-9))
    kept = seen.sum(axis=1) >= needed  # must not look at the groups
    reason = unsuited(labels, small, sizes, every, block, alpha)
    if reason is None and not kept.any():
        reason = both(
            f"没有类群在 {needed} 个以上独立样品里测到。", f"no taxon was seen in {needed} samples or more."
        )
    table = pd.DataFrame({"feature": share.index, "name": [names[f] for f in share.index]})
    findings = []
    if reason is not None:
        table["status"] = "not_tested"
        nothing = pd.DataFrame(columns=["feature", "indicates", "indval", "q"])
        files = draw_indicators(nothing, share, labels, names, out / "indicators", alpha)
        limits.insert(0, both(f"没有做指示类群：{reason['zh']}", f"No indicator test: {reason['en']}"))
    else:
        result = indicators(
            share[kept], seen[kept], every, settings["combine_groups"], settings["standardise"]
        )
        table = table.merge(result, on="feature", how="left")
        table["status"] = np.where(table["q"] <= alpha, "indicator", "not_significant")
        table.loc[table["q"].isna(), "status"] = "not_tested"
        files = draw_indicators(result, share, labels, names, out / "indicators", alpha)
        sets = group_sets(len(every.names), settings["combine_groups"])[0]
        members = {JOIN.join(every.names[i] for i in s): [every.names[i] for i in s] for s in sets}
        findings.append(about_indicators(table[table["status"] != "not_tested"], members, sizes, taxonomy))
        limits[:0] = about_few(table, members, sizes)
        limits += about_test(levelled, small, sizes, every, result["q"], alpha, settings["combine_groups"])
        if (~kept).any():
            limits.append(
                both(
                    f"{int((~kept).sum())} 个特征在不到 {needed} 个独立样品里测到，没有检验，表里标为 not_tested。",
                    f"{int((~kept).sum())} features seen in fewer than {needed} samples were not tested.",
                )
            )
    c.write_table(out / "indicators.tsv", table)
    findings.append(about_core(core, grid, settings, reads))
    limits += [
        both(
            "指示类群和“组间差异类群”问的不是同一个问题，名单不同是正常的。指示类群看是不是“集中在这一组，而且这一组的样品大多都有”，"
            "靠有没有测到就能看出来。差异类群比的是多少倍，还要两种方法都支持，测得浅、很多样品里一条 reads 也没有时很难做到，"
            "所以可以这边有几十个、那边一个也没有。反过来，丰度差几倍但两组都常见的，是差异类群，不是指示类群。",
            "Indicators and differentially abundant taxa answer different questions, and the lists may differ. An indicator "
            "is concentrated in a group and present in most of its samples, which presence alone can show. A difference in "
            "abundance has to be found by two methods, which is hard where many samples have no read of a taxon: one list may "
            "be long and the other empty. A taxon common in both groups that differs a few times is no indicator.",
        ),
        both(
            "核心类群的多少取决于门槛和测序深度，没有公认的标准；核心也不等于功能上重要。"
            + (
                ""
                if even
                else "各组的样品数不一样，样品少的组更容易“几乎每个样品都有”，所以图里各组的核心类群个数不能直接比。"
            ),
            "The number of core taxa depends on the thresholds and depth; core does not mean functionally important."
            + ("" if even else " Groups with fewer samples have more core taxa for that reason alone."),
        ),
    ]
    c.write_summary(
        out / "summary.json",
        module="indicator_taxa",
        question=QUESTION,
        method=method(reads, None if reason else every, block, columns["block"], settings["standardise"]),
        findings=findings,
        limits=limits,
        tables=[
            {"file": name, "title": both(zh, en)}
            for name, zh, en in (
                ("indicators.tsv", "每个类群最能指示哪一组", "Best group of every taxon"),
                ("core_taxa.tsv", "出现率、平均丰度和是否核心", "Prevalence, mean share, core"),
                ("core_thresholds.tsv", "换门槛时核心类群的个数", "Core size by threshold"),
            )
        ],
        figures=[
            {
                "file": files[1],
                "title": both(
                    "指示类群：左边颜色越深，这个特征的丰度越集中在那一组；右边横条是指示值（0 到 1，越长指示得越好）。"
                    f"名称后面的括号里是特征编号。{drawn_part(table)}",
                    "Indicator taxa: share of the group means and IndVal",
                ),
            },
            {
                "file": core_files[1],
                "title": both(
                    "核心类群个数随门槛的变化，虚线是所用的门槛", "Number of core taxa by threshold"
                ),
            },
        ],
        settings=settings,
    )


# --- sentences ----------------------------------------------------------------------------------------------


def drawn_part(table):
    count = int((table["status"] == "indicator").sum())
    return f"一共 {count} 个，图里轮流从各组取最突出的，画 {DRAWN} 个。" if count > DRAWN else ""


def about_indicators(tested, members, sizes, taxonomy):
    """How many of each group, and the one furthest above chance, of a group with samples enough if there is one.

    ``members``: the groups in every set that could be indicated, ``sizes``: independent samples of the groups.
    """
    found = tested[tested["status"] == "indicator"].sort_values(
        ["above_chance_sd", "feature"], ascending=[False, True]
    )
    values = {"tested": len(tested), "indicators": len(found)}
    if found.empty:
        text = both(
            f"检验了 {len(tested)} 个特征，校正后没有找到指示类群。没有找到不等于各组没有特点，样品少时本来就难找到。",
            f"None of {len(tested)} features is an indicator after correction.",
        )
        return {"text": text, "values": values}
    per = found["indicates"].value_counts()
    alone = [n for n, inside in members.items() if len(inside) == 1 and n in per]
    joint = [n for n in per.index if len(members[n]) > 1]
    values |= {f"n_{name}": int(per[name]) for name in (*alone, *joint)}
    named = [*alone, *(joint if len(joint) <= 3 else [])]
    each = [f"{quoted(n)} {per[n]} 个" for n in named]
    each_en = [f"{quoted(n, zh=False)}: {per[n]}" for n in named]
    if len(joint) > 3:
        each.append(f"几个组共同的 {per[joint].sum()} 个")
        each_en.append(f"shared by several groups: {per[joint].sum()}")
    enough = found[[min(sizes[g] for g in members[n]) >= design.FEW for n in found["indicates"]]]
    best = (enough if len(enough) else found).iloc[0]
    values |= {k: best[k] for k in ("feature", "indicates", "indval", "specificity", "fidelity", "q")}
    total = int(sum(sizes[g] for g in members[best["indicates"]]))
    having = round(best["fidelity"] * total)
    zh, en = described(best["feature"], taxonomy)
    text = both(
        f"检验了 {len(tested)} 个特征，找到 {len(found)} 个指示类群（{some(each)}）。最突出的是 {zh}，指示 "
        f"{quoted(best['indicates'])}：它的丰度有 {best['specificity'] * 100:.0f}% 在这里，这里 {total} 个样品里有 "
        f"{having} 个测到了它（指示值 {best['indval']:.2f}，最高是 1）。",
        f"{len(found)} of {len(tested)} features are indicators ({some(each_en, zh=False)}). The clearest is {en} for "
        f"{quoted(best['indicates'], zh=False)} (IndVal {best['indval']:.2f}, specificity "
        f"{best['specificity']:.2f}, seen in {having} of {total} samples).",
    )
    return {"text": text, "values": values}


def about_few(table, members, sizes):
    """A group of three samples has indicators that are in "100% of its samples": the reader is told of how many."""
    found = table[table["status"] == "indicator"]["indicates"].value_counts()
    few = [g for g, *more in members.values() if not more and sizes[g] < design.FEW]
    few = [g for g in few if any(g in members[name] for name in found.index)]
    if not few:
        return []
    zh = "、".join(f"{quoted(g)} 只有 {sizes[g]} 个独立样品" for g in few)
    en = ", ".join(f"{quoted(g, zh=False)} has {sizes[g]} independent samples only" for g in few)
    return [
        both(
            f"{zh}，它的指示类群只能当线索：“每个样品都有”也只是这几个样品都有。多采几块地再看，不要先写进结论。",
            f"{en}: its indicators are hints. Present in every sample means in these few.",
        )
    ]


def about_test(levelled, small, sizes, every, q, alpha, combine):
    """What the reader of the test has to know; ``q`` holds the adjusted p of every tested taxon."""
    limits = []
    if small:
        listed = "、".join(f"{quoted(g)}（{sizes[g]} 个）" for g in small)
        listed_en = ", ".join(f"{quoted(g, zh=False)} ({sizes[g]})" for g in small)
        limits.append(
            both(
                f"独立样品不到 {LEAST} 个的组没有参加指示类群的检验：{listed}。",
                f"Groups with fewer than {LEAST} independent samples took no part in the test: {listed_en}.",
            )
        )
    if levelled.reads is not None and levelled.abundance.sum().nunique() > 1:
        limits.append(
            both(
                f"检验指示类群时，每个样品随机抽出 {levelled.reads:,} 条 reads，只抽一次，这样测得深的样品不占便宜。"
                f"换一次抽取，刚过界限和差一点过界限的会有出入，所以校正后 p 值接近 {alpha:g} 的那几个不要太当真（indicators.tsv 的 q 列）。",
                f"For the indicator test {levelled.reads:,} reads were drawn from every sample, once, so that deeper "
                f"samples have no advantage. Another draw would change those whose q is close to {alpha:g}.",
            )
        )
    largest = max(map(len, group_sets(len(every.names), combine)[0]))
    if combine and largest < len(every.names) - 1:
        limits.append(
            both(
                f"有 {len(every.names)} 个组，组合太多，只考虑了最多 {largest} 个组共同的指示类群。",
                f"With {len(every.names)} groups, combinations of at most {largest} were considered.",
            )
        )
    together = math.ceil(every.smallest_p * len(q) / alpha - 1e-9)
    if together > 1 and not (q <= alpha).any():
        cause, so, so_en = "独立样品少", "很可能是样品不够", ""
        if every.more_orders_help:
            more = math.ceil(len(q) / alpha / 1000) * 1000
            cause = f"只随机打乱了 {len(every.codes) - 1:,} 次"
            so = f"可能只是因为这个，请加 --set permutations={more} 重跑"
            so_en = f" Run again with --set permutations={more}."
        limits.append(
            both(
                f"{cause}，单个类群的 p 值最小只能到 {every.smallest_p:.2g}；同时检验 {len(q)} 个，至少要有 {together} "
                f"个类群都达到这个最小值，校正后才会有显著的。所以没找到时，{so}。",
                f"P cannot fall below {every.smallest_p:.2g} here, so {together} of {len(q)} taxa would have to reach it "
                f"before any is significant after correction.{so_en}",
            )
        )
    return limits


def about_core(core, grid, settings, reads):
    least, amount = settings["core_prevalence"], settings["core_abundance"]
    count, part = int(core["core"].sum()), core.loc[core["core"], "mean_percent"].sum()
    rule = f"至少在 {least * 100:g}% 的样品里出现，平均相对丰度至少 {amount:g}%"
    rule_en = f"prevalence at least {least * 100:g}%, mean share at least {amount:g}%"
    if count:
        zh = f"核心类群（{rule}）有 {count} 个，占总丰度的 {part:.1f}%。"
        en = f"{count} core taxa ({rule_en}) hold {part:.1f}% of abundance."
    else:
        zh = f"没有一个特征够得上核心类群的门槛（{rule}）。"
        en = f"No feature reaches the limits for a core taxon ({rule_en})."
    values = {"core": count, "share_percent": part}
    if amount in CORE_ABUNDANCE:
        line = grid[(grid["group"] == "all samples") & (grid["min_mean_percent"] == amount)]["core_taxa"]
        low, high = int(line.min()), int(line.max())
        zh += f"出现率的门槛从 50% 换到 100%，个数从 {high} 变到 {low}。"
        en += f" Moving the prevalence limit from 50% to 100% changes the number from {high} to {low}."
        values |= {"core_at_50": high, "core_at_100": low}
    if reads is not None:
        zh += f"这是按每个样品 {reads:,} 条 reads 算的：测得越深，核心类群越多，个数少不等于各样品没有共同的微生物。"
        en += f" This is for {reads:,} reads per sample; deeper sequencing finds more."
    return {"text": both(zh, en), "values": values}


def method(reads, every, block, column, standardise):
    """``every`` is None when no indicator was tested."""
    even = "" if reads is None else f"每个样品先随机抽到 {reads:,} 条 reads，再"
    even_en = "" if reads is None else f" after drawing {reads:,} reads from every sample"
    zh = "没有检验指示类群。"
    en = "No indicator was tested. "
    if every is not None:
        way = f"全部 {len(every.codes)} 种分组方法" if every.exact else f" {len(every.codes) - 1} 次随机置换"
        way_en = (
            f"all {len(every.codes)} ways" if every.exact else f"{len(every.codes) - 1} random permutations"
        )
        within = "" if block is None else f"（只在 {column} 内）"
        within_en = "" if block is None else f" within {column}"
        scaled = (
            "先把 IndVal 换算成比随机分组的平均高出几个标准差（Baker & King 2010），再" if standardise else ""
        )
        scaled_en = (
            "in standard deviations above its mean over these assignments (Baker & King 2010), "
            if standardise
            else ""
        )
        zh = (
            f"指示类群：{even}用相对丰度计算各组等权的 IndVal（专一性和出现率乘积的平方根），以{way}{within}检验，"
            f"{scaled}挑最好的组，每次都重新挑，p 值用 Benjamini-Hochberg 法校正。"
        )
        en = (
            f"Indicators: group-equalised IndVal on relative abundance{even_en}, tested over {way_en} of assigning "
            f"the groups{within_en}, {scaled_en}choosing the best group each time, with Benjamini-Hochberg "
            "adjustment. "
        )
    level_zh = "" if reads is None else f"（抽到 {reads:,} 条 reads 时出现的概率）"
    level_en = "" if reads is None else f" (chance of being seen among {reads:,} reads)"
    return both(
        f"{zh}核心类群：按出现率{level_zh}和平均相对丰度确定，并比较了不同门槛。",
        f"{en}Core taxa: by prevalence{level_en} and mean relative abundance, over a grid of thresholds.",
    )


if __name__ == "__main__":
    try:
        main()
    except c.TableError as error:
        raise SystemExit(f"indicator_taxa: {error}") from None
