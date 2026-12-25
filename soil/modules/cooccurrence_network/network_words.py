"""What the report says of the networks: first how the groups compare, then each network."""

import numpy as np
from community.text import both, p, quoted, some

ALL, WHOLE = "all samples", "全部样品"
# Name in Chinese and English, and how its values are written
MEASURES = {
    "edges": ("边数", "edges", "{:.0f}"),
    "positive_share": ("正相关的比例", "positive share", "{:.0%}"),
    "clustering": ("聚类系数", "clustering", "{:.2f}"),
    "modularity": ("模块性", "modularity", "{:.2f}"),
}
# What a larger value means, told where the groups differ in it
LARGER = {
    "clustering": "（越大，和同一个类群相连的类群之间也越常相连）",
    "modularity": "（越大，网络越分成界限清楚的几群）",
}
# Name, name in English, what it is
HUBS = {
    "network hub": ("网络枢纽", "network hubs", "在自己模块里连线特别多，和别的模块也连着"),
    "module hub": ("模块枢纽", "module hubs", "在自己模块里连线特别多"),
    "connector": ("连接者", "connectors", "连线分散在几个模块"),
}
SMALL = 20  # nodes; in a smaller network a place says nothing of a role
EMPTY = 5  # edges; with fewer in every group there is nothing to compare
LISTED = 4  # differences told in the sentence, clearest first


def shown(name, zh=True):
    """The name a reader sees: the one network of an ungrouped run is not called "all samples" in Chinese."""
    if name == ALL:
        return WHOLE if zh else ALL
    return quoted(name, zh)


def by_group(rows, measure, zh=True):
    """``边数 林地 12、农田 9``; of many groups the range."""
    seen = {}
    for row in rows:
        if row["measure"] == measure:
            seen |= {row["group_1"]: row["median_1"], row["group_2"]: row["median_2"]}
    seen = {group: value for group, value in seen.items() if np.isfinite(value)}
    if not seen:
        return ""
    title, title_en, form = MEASURES[measure]
    if len(seen) > 5:
        low, high = form.format(min(seen.values())), form.format(max(seen.values()))
        return f"{title} {low} 到 {high}" if zh else f"{title_en} {low} to {high}"
    listed = [f"{shown(group, zh)} {form.format(value)}" for group, value in seen.items()]
    return f"{title} {'、'.join(listed)}" if zh else f"{title_en} {', '.join(listed)}"


def about_groups(rows, features, size, reads):
    """The networks of the groups, made again at equal conditions."""
    clear = sorted((row for row in rows if row["q"] <= 0.05), key=lambda row: row["q"])
    least = min((row["q"] for row in rows if np.isfinite(row["q"])), default=np.nan)
    edges = [row[f"median_{side}"] for row in rows if row["measure"] == "edges" for side in (1, 2)]
    fair = f"为了公平，用各组都常见的 {features} 个类群、每组同样 {size} 个样品、每个样品同样 {reads:,} 条 reads 重新建网来比"
    fair_en = f"at {features} shared features, {size} samples per group and {reads:,} reads per sample"
    drawn = "下图里各组的边数不能直接比：样品多、测得深的组边自然多。"
    drawn_en = (
        "The numbers of edges in the figure cannot be compared: more samples and more reads give more edges."
    )
    values = {
        "features": features,
        "samples": size,
        "reads": reads,
        "significant": len(clear),
        "comparisons": [
            {k: row[k] for k in ("measure", "group_1", "group_2", "median_1", "median_2", "q")}
            for row in rows
        ],
    }
    if clear:
        parts, parts_en = [], []
        for row in clear[:LISTED]:
            title, title_en, form = MEASURES[row["measure"]]
            one, other = form.format(row["median_1"]), form.format(row["median_2"])
            parts.append(
                f"{title}{LARGER.get(row['measure'], '')}，{shown(row['group_1'])} 是 {one}，{shown(row['group_2'])} 是 {other}（校正后 {p(row['q'])}）"
            )
            parts_en.append(
                f"{title_en} {one} in {shown(row['group_1'], False)}, {other} in {shown(row['group_2'], False)} "
                f"(adjusted {p(row['q'])})"
            )
        told, told_en = "；".join(parts), "; ".join(parts_en)
        if len(clear) > LISTED:
            told += f"；这样的差别一共 {len(clear)} 项，都在 group_comparison.tsv 里"
            told_en += f"; {len(clear)} such differences in all, see group_comparison.tsv"
        rest = "。其余的比较没有检出差别" if len(clear) < len(rows) else ""
        rest_en = ". The other comparisons found none" if len(clear) < len(rows) else ""
        text = f"各组的网络有差别。{fair}：{told}{rest}。{drawn}"
        text_en = f"The networks differ {fair_en}: {told_en}{rest_en}. {drawn_en}"
    elif max(edges) < EMPTY or np.isnan(least):
        few = f"每组都几乎没有超出偶然的边（{by_group(rows, 'edges')}）：样品太少，或者各组都常见的类群太少"
        few_en = f"hardly any edge is beyond chance ({by_group(rows, 'edges', False)})"
        if max(edges) >= EMPTY:
            few, few_en = "置换次数太少，求不出 p 值", "there are too few permutations for a p value"
        text = f"各组的网络一样不一样，这份数据比不出来。{fair}，{few}。{drawn}"
        text_en = f"Whether the networks differ cannot be told: {fair_en} {few_en}. {drawn_en}"
    else:
        told = "；".join(filter(None, (by_group(rows, measure) for measure in MEASURES)))
        told_en = "; ".join(filter(None, (by_group(rows, measure, False) for measure in MEASURES)))
        text = f"没有检出各组的网络有差别。{fair}：{told}；校正后最小的 {p(least)}。没有检出不等于一样，样品少时尤其如此。{drawn}"
        text_en = (
            f"No difference between the networks was detected {fair_en}: {told_en}; smallest adjusted {p(least)}. That "
            f"does not show that they are the same. {drawn_en}"
        )
    return {"text": both(text, text_en), "values": values}


def not_compared(features):
    """The groups have too few common features for a network of the same features in each."""
    return {
        "text": both(
            f"各组的网络没法比较：只用各组都常见的类群重新建网才公平，而这样的类群只有 {features} 个，至少要 10 个。下图里各组的边"
            "数不能直接比：样品多、测得深的组边自然多。",
            f"The networks of the groups cannot be compared: only {features} features are prevalent in all of them, and 10 "
            "are needed. The numbers of edges in the figure cannot be compared either.",
        ),
        "values": {"features": features},
    }


def about_network(name, net, values, called):
    """One network: how many features are linked, how, and whether some hold a special place."""
    where, where_en = shown(name), shown(name, False)
    numbers = {"network": name, "samples": net["samples"], "features": net["features"]}
    count = len(net["graph"])
    if not count:
        return {
            "text": both(
                f"{where}（{net['samples']} 个样品、{net['features']} 个够常见的类群）：没有找到超出偶然的共现关系。样品少时这很"
                "常见，不说明类群之间没有关系。",
                f"{where_en}: no co-occurrence beyond chance among {net['features']} features. With few samples that is "
                "common and does not show that there is none.",
            ),
            "values": {**numbers, "edges": 0},
        }
    edges, positive = net["graph"].number_of_edges(), 100 * values["positive_share"]
    text = (
        f"{where}：{net['samples']} 个样品，{net['features']} 个够常见的类群里有 {count} 个找到了共现关系，一共 {edges} 条"
        f"（相关系数绝对值至少 {net['limit']:.2f}），{positive:.0f}% 是正相关（一起变多变少），分成 {values['modules']} 个模块。"
    )
    text_en = (
        f"{where_en}: {edges} edges between {count} of {net['features']} features in {net['samples']} samples (|r| at least "
        f"{net['limit']:.2f}), {positive:.0f}% positive, in {values['modules']} modules."
    )
    nodes = net["nodes"].sort_values("degree", ascending=False, kind="stable")
    special = {role: [called[n] for n in nodes.index[nodes["role"] == role]] for role in HUBS}
    told, told_en = [], []
    for role, listed in special.items():
        if listed:
            title, title_en, what = HUBS[role]
            most = "，连线最多的是 " if len(listed) > 5 else "："
            most_en = ", the best connected being " if len(listed) > 5 else ": "
            told.append(f"{len(listed)} 个{title}（{what}）{most}{'、'.join(listed[:5])}")
            told_en.append(f"{len(listed)} {title_en}{most_en}{', '.join(listed[:5])}")
    if told:
        text += f"按位置看，有 {'；'.join(told)}。其余是外围节点。"
        text_en += f" By their place there are {'; '.join(told_en)}; the others are peripheral."
    elif count >= SMALL:
        text += f"按位置看，这 {count} 个类群都是外围节点，没有枢纽。"
        text_en += f" By their place all {count} are peripheral; there is no hub."
    hubs = sum(map(len, special.values()))
    return {"text": both(text, text_en), "values": {**numbers, **values, "hubs": hubs}}


def about_meaning(networks, settings):
    """What a network cannot show; the remark on hubs only where there are some."""
    limits = [
        both(
            "共现不等于相互作用：两个类群一起变多，更常见的原因是喜欢同样的土壤条件，不是互相帮助；负相关也不等于竞争。",
            "Co-occurrence is not interaction; shared habitat preference is the more common reason.",
        )
    ]
    roles = [set(net["nodes"]["role"]) for net in networks.values() if len(net["nodes"])]
    if any(found & set(HUBS) for found in roles):
        limits.append(
            both(
                "枢纽和连接者只是图上连线多或位置居中，不等于关键物种；要证明关键作用需要培养或去除实验。",
                "Hubs are not keystone taxa; that needs experiments.",
            )
        )
    smallest = min(net["samples"] for net in networks.values())
    if smallest < 25:
        few = [shown(name) for name, net in networks.items() if net["samples"] == smallest]
        limits.append(
            both(
                f"样品最少的网络（{some(few)}）只有 {smallest} 个样品；按模拟，不到 25 个时大约一半以上的强相关也会"
                "漏掉。所以图上没有连线，不等于没有关系。",
                f"The smallest network has {smallest} samples; below 25, about half or more of even strong correlations "
                "are missed, so that a missing edge does not mean that there is no relation.",
            )
        )
    limits.append(
        both(
            f"允许约 {settings['false_edges'] * 100:g}% 的边是偶然造成的，单独一条边不要当作证据。",
            f"About {settings['false_edges'] * 100:g}% of edges are expected by chance; do not rely on a single edge.",
        )
    )
    return limits


def about_seed(settings):
    """How far the numbers move when the draws are made again (README.md has the measurements)."""
    draws, times = settings["draws"], settings["permutations"]
    low = draws < 30 or times < 300
    zh = (
        "边数、聚类系数、模块个数来自随机抽样，换一个随机种子就会变一点（一份模拟数据算四次，边数在 94 到 97 之间，模块 3 或 4 "
        "个），只当作大致的量级。"
    )
    en = (
        "The edge count, clustering and modules come from random draws and move with the seed (on simulated data four "
        "seeds gave 94 to 97 edges and three or four modules); read them as orders of magnitude."
    )
    if low:
        zh += f"这次的 {draws} 次抽样、{times} 次置换还低于默认值（30 和 300），变动会更大。"
        en += f" This run used {draws} draws and {times} permutations, below the defaults of 30 and 300."
    return both(zh, en)
