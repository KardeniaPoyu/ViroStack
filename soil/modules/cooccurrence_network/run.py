"""Co-occurrence networks from compositional counts, with a permutation threshold and fair comparisons."""

import sys
import warnings
from itertools import combinations
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import networkx as nx  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]), str(HERE)]
import community as c  # noqa: E402
import network_words as words  # noqa: E402
import sparcc as s  # noqa: E402
from community import design, figures, taxa  # noqa: E402
from community.level import level  # noqa: E402
from louvain import louvain  # noqa: E402
from network_words import ALL, SMALL, shown  # noqa: E402

figures.style()

QUESTION = {
    "zh": "哪些类群总是一起变多变少，这张关系网长什么样，各组一样吗？",
    "en": "Which taxa rise and fall together, and what does the network look like in each group?",
}
MEASURES = tuple(words.MEASURES)
NAMED = 12  # nodes with a name in the picture of a network


def merge_repeats(counts, labels, blocks):
    """Samples of one group in one block are repeats: add their counts to one unit."""
    keys = [f"{g}|{b}" for g, b in zip(labels, blocks)]
    order = list(dict.fromkeys(keys))
    if len(order) == len(keys):
        return counts, labels
    merged = counts.T.groupby(np.array(keys)).sum().T[order]
    first = [keys.index(k) for k in order]
    return merged, pd.Series(labels.to_numpy()[first], index=order)


def choose_features(counts, min_prevalence, most):
    """Seen in enough samples, then the most abundant; ties by name."""
    seen = (counts > 0).mean(axis=1) >= min_prevalence - 1e-9
    share = (counts / counts.sum()).mean(axis=1)[seen]
    order = sorted(share.index, key=lambda f: (-share[f], str(f)))
    chosen = set(order[:most])
    return [f for f in counts.index if f in chosen], int(seen.sum())


def build(counts, settings, labels=None):
    """(pairs table, limit, expected false share) of one network; with labels, group means are removed."""
    rng = np.random.default_rng(settings["seed"])
    draws, lost = s.log_draws(counts.to_numpy(), settings["draws"], rng), 0
    if labels is not None:
        draws, lost = s.centre(draws, labels), len(set(labels)) - 1
    i, j = np.triu_indices(len(counts), 1)
    r = s.estimate(draws, lost)[i, j]
    null = s.null_sizes(draws, settings["permutations"], rng, labels, lost)
    limit, share, q = s.threshold(r, null, settings["false_edges"])
    names = counts.index
    table = pd.DataFrame({"feature_1": names[i], "feature_2": names[j], "correlation": r, "q": q})
    return table, limit, share


def modules_of(graph, seed, tries=10):
    """Louvain communities, largest first: the best of ``tries`` starts, since one start is a coin toss."""
    best, found = None, []
    for i in range(tries):
        parts = louvain(graph, seed + i)
        score = nx.community.modularity(graph, parts, weight=None)
        found.append(len(parts))
        if best is None or score > best[0]:
            best = (score, parts)
    parts = sorted((sorted(p, key=str) for p in best[1]), key=lambda p: (-len(p), str(p[0])))
    return parts, sorted(found)


def roles(graph, parts):
    """Within-module degree z and participation coefficient (Guimera & Amaral 2005 Nature 433:895)."""
    module = {n: k for k, part in enumerate(parts) for n in part}
    inside = {n: sum(module[m] == module[n] for m in graph[n]) for n in graph}
    rows = {}
    for n in graph:
        own = [inside[m] for m in parts[module[n]]]
        spread = np.std(own)
        z = (inside[n] - np.mean(own)) / spread if spread > 0 else 0.0
        degree = graph.degree(n)
        links = np.bincount([module[m] for m in graph[n]])
        p = 1 - ((links / degree) ** 2).sum()
        if len(graph) < SMALL:
            role = "network too small"  # among a handful of nodes every position is extreme
        elif z > 2.5:
            role = "network hub" if p > 0.62 else "module hub"
        else:
            role = "connector" if p > 0.62 else "peripheral"
        rows[n] = {"module": module[n] + 1, "zi": z, "pi": p, "role": role}
    return pd.DataFrame.from_dict(rows, orient="index")


def shape(graph, seed):
    """Topological measures; path length is that of the largest connected part."""
    n, m = graph.number_of_nodes(), graph.number_of_edges()
    if m == 0:
        return {"nodes": n, "edges": 0}
    largest = graph.subgraph(max(nx.connected_components(graph), key=len))
    parts, _ = modules_of(graph, seed)
    return {
        "nodes": n,
        "edges": m,
        "mean_degree": 2 * m / n,
        "density": nx.density(graph),
        "clustering": nx.average_clustering(graph),
        "path_length": nx.average_shortest_path_length(largest),
        "largest_part": len(largest),
        "modules": len(parts),
        "modularity": nx.community.modularity(graph, parts, weight=None),
    }


def against_random(graph, seed, times=100):
    """Every measure next to its mean and spread in random networks of as many nodes and edges."""
    own = shape(graph, seed)
    many = pd.DataFrame(
        [shape(nx.gnm_random_graph(own["nodes"], own["edges"], seed=seed + i), seed) for i in range(times)]
    )
    rows = [
        {"measure": k, "value": v, "random_mean": many[k].mean(), "random_sd": many[k].std()}
        for k, v in own.items()
    ]
    for row in rows:
        if row["measure"] in ("nodes", "edges", "mean_degree", "density"):
            row["random_mean"] = row["random_sd"] = np.nan  # equal by construction
    return rows


def graph_of(edges):
    graph = nx.Graph()
    for row in edges.itertuples():
        graph.add_edge(
            row.feature_1,
            row.feature_2,
            correlation=row.correlation,
            sign="positive" if row.correlation > 0 else "negative",
        )
    return graph


def quick(draws, limit, seed):
    """The compared measures of one subsample, with the shared limit."""
    r = s.estimate(draws)
    i, j = np.triu_indices(len(r), 1)
    good = np.abs(r[i, j]) >= limit
    graph = nx.Graph(list(zip(i[good].tolist(), j[good].tolist())))
    if not good.any():
        return [0.0, np.nan, np.nan, np.nan]
    parts = louvain(graph, seed)
    return [
        float(good.sum()),
        float((r[i, j][good] > 0).mean()),
        nx.average_clustering(graph),
        nx.community.modularity(graph, parts, weight=None),
    ]


def compare(levelled, labels, names, settings, repeats=5):
    """Networks of the same features, the same number of samples and one limit; p from exchanged labels.

    Every sample is cut to the depth of ``levelled``: counts are noisier in a shallow sample, so it cannot change
    places with a deep one, and a group sequenced less deeply would pass for one with another network. The
    measures are means over ``repeats`` cuts, so that the result does not hang on one; each of them comes from
    samples of equal depth, and exchanged labels go through exactly the same steps as the real ones.
    Returns rows of the table, the features and the samples used.
    """
    used = labels.isin(names).to_numpy()
    who, seed = labels[used].to_numpy(), settings["seed"]
    first = levelled.drawn((seed, 0)).loc[:, used]
    own = [set(choose_features(first.loc[:, who == n], settings["min_prevalence"], 10**9)[0]) for n in names]
    shared = [f for f in first.index if all(f in o for o in own)]
    picked, _ = choose_features(first.loc[shared], 0, 100)
    size = min(int((who == n).sum()) for n in names)
    if len(picked) < 10:
        return [], picked, size
    rng = np.random.default_rng(seed)
    cuts = []
    for k in range(repeats):
        # The centre of the log-ratios of a sample should not depend on which features are compared.
        table = levelled.drawn((seed, k)).loc[picked, used].to_numpy()
        cuts.append(s.centre(s.log_draws(table, 1, rng), who))

    def take(cut, rows):
        return cut[:, rng.choice(rows, size, replace=False)]

    chance = [s.estimate(s.shuffled(take(cuts[k % repeats], np.arange(len(who))), rng)) for k in range(50)]
    pairs = np.triu_indices(len(picked), 1)
    limit = float(np.nanquantile([np.abs(r[pairs]) for r in chance], 0.999))

    def measured(rows):
        """repeats x measures; no value where no network has edges."""
        return np.array([quick(take(cut, rows), limit, seed) for cut in cuts])

    def gap(one, other):
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", "Mean of empty slice")
            return np.nanmean(one, axis=0) - np.nanmean(other, axis=0)

    rows_of = {n: np.flatnonzero(who == n) for n in names}
    seen = {n: measured(rows_of[n]) for n in names}
    result = []
    for a, b in combinations(names, 2):
        both, first_group = np.concatenate([rows_of[a], rows_of[b]]), len(rows_of[a])
        found, null = gap(seen[a], seen[b]), []
        for _ in range(settings["permutations"]):
            mixed = rng.permutation(both)
            null.append(gap(measured(mixed[:first_group]), measured(mixed[first_group:])))
        null = np.array(null)
        for k, measure in enumerate(MEASURES):
            row = {"measure": measure, "group_1": a, "group_2": b}
            for side, n in ((1, a), (2, b)):
                v = seen[n][:, k][np.isfinite(seen[n][:, k])]
                low, middle, high = (min(v), np.median(v), max(v)) if len(v) else [np.nan] * 3
                row |= {f"median_{side}": middle, f"low_{side}": low, f"high_{side}": high}
            known = null[:, k][np.isfinite(null[:, k])]
            row["p"] = np.nan
            if np.isfinite(found[k]) and len(known) >= 20:
                row["p"] = (1 + (np.abs(known) >= abs(found[k]) - 1e-12).sum()) / (len(known) + 1)
            result.append(row)
    for row, q in zip(result, c.adjust_pvalues([r["p"] for r in result])):
        row["q"] = q
    return result, picked, size


# --- figures -----------------------------------------------------------------------------------------------


def circles(graph, room):
    """Area of every circle in square points: larger with more links, together a fifth of the picture at most."""
    size = {n: 60.0 + 20 * graph.degree(n) for n in graph}
    shrink = min(1.0, 0.2 * room[0] * room[1] / sum(size.values()))
    return {n: value * shrink for n, value in size.items()}


def layout(graph, size, room, seed):
    """Places in points inside ``room`` (width, height): every connected part by itself, the largest on top and
    the others in rows below it, then moved until no circle covers another."""
    parts = []
    for part in sorted(nx.connected_components(graph), key=lambda p: (-len(p), str(min(p, key=str)))):
        part = sorted(part, key=str)
        inner = nx.Graph()
        inner.add_nodes_from(part)
        inner.add_edges_from((a, b) for a, b in graph.edges(part))
        if len(part) == 2:  # a pair needs no room: side by side
            xy = np.array([[0.0, 0.0], [1.4, 0.0]])
        else:
            own = nx.spring_layout(inner, k=2 / np.sqrt(len(part)), iterations=300, seed=seed, scale=1)
            xy = np.array([own[n] for n in part]) * np.sqrt(len(part))
        parts.append((part, xy - xy.min(axis=0), np.ptp(xy, axis=0)))
    between = 1.2
    width = max(
        max(own[0] for _, _, own in parts), np.sqrt(sum((own + between).prod() for _, _, own in parts))
    )
    names, places, x, y, tall = [], [], 0.0, 0.0, 0.0
    for part, xy, own in parts:
        if x > 0 and x + own[0] > width:
            x, y, tall = 0.0, y - tall - between, 0.0
        names += part
        places.append(np.array([x, y - own[1]]) + xy)
        x, tall = x + own[0] + between, max(tall, own[1])
    radius = np.sqrt(np.array([size[n] for n in names]) / np.pi) + 1
    at, inside = np.concatenate(places), np.array(room) - 2 * radius.max()
    at = (at - at.min(axis=0)) * np.minimum(inside / np.maximum(np.ptp(at, axis=0), 1e-9), 50)
    at += np.array(room) / 2 - np.ptp(at, axis=0) / 2
    need = radius[:, None] + radius[None, :]
    np.fill_diagonal(need, 0)
    for _ in range(1000):
        way = at[:, None] - at[None, :]
        apart = np.hypot(way[..., 0], way[..., 1])
        short = np.clip(need - apart, 0, None)
        if short.max() < 0.5:
            break
        same = apart < 1e-9  # two circles on one spot: in a fixed direction, not a random one
        way[same] = np.sign(np.subtract.outer(np.arange(len(at)), np.arange(len(at))))[same][:, None]
        apart[same] = np.sqrt(2)
        at += 0.5 * (way / apart[..., None] * short[..., None]).sum(axis=1)
        at = np.clip(at, radius[:, None], np.array(room) - radius[:, None])
    return dict(zip(names, at))


def ink(colour):
    """Black or white, whichever can be read on this colour."""
    red, green, blue = matplotlib.colors.to_rgb(colour)
    return "black" if 0.3 * red + 0.6 * green + 0.1 * blue > 0.5 else "white"


def draw_networks(networks, names, stem, seed):
    columns = min(2, len(networks))
    lines = -(-len(networks) // columns)
    figure, axes = plt.subplots(
        lines, columns, figsize=(6 * columns, 6.4 * lines), squeeze=False, gridspec_kw={"hspace": 0.55}
    )
    room = axes[0, 0].get_window_extent().size * 72 / figure.dpi
    for axis in axes.flat:
        axis.set_axis_off()
    for axis, (name, net) in zip(axes.flat, networks.items()):
        graph, nodes = net["graph"], net["nodes"]
        counted = graph.number_of_edges()
        axis.set_title(
            f"{name} ({net['samples']} samples, {len(graph)} nodes, {counted} edge{'s' * (counted != 1)})",
            fontsize=10,
        )
        if not counted:
            axis.text(0.5, 0.5, "No edge beyond chance", ha="center", va="center", transform=axis.transAxes)
            continue
        size = circles(graph, room)
        place, fill = layout(graph, size, room, seed), {}
        for sign, colour, style in (("positive", "#8A8A8A", "-"), ("negative", "#D55E00", "--")):
            some = [(a, b) for a, b, kind in graph.edges(data="sign") if kind == sign]
            if some:
                nx.draw_networkx_edges(
                    graph, place, some, ax=axis, edge_color=colour, style=style, width=0.8, alpha=0.6
                )
        palette = [colour for colour in c.COLOURS if colour not in ("#D55E00", "#000000")]
        big = [k for k, many in nodes["module"].value_counts().sort_index().items() if many >= 3]
        big = big[: len(palette)]
        for k in [*big, None]:
            part = [
                n for n in graph if (nodes.loc[n, "module"] == k if k else nodes.loc[n, "module"] not in big)
            ]
            if part:
                colour = palette[big.index(k)] if k else "#D9D9D9"
                fill |= dict.fromkeys(part, colour)
                axis.scatter(
                    *np.array([place[n] for n in part]).T,
                    s=[size[n] for n in part],
                    color=colour,
                    edgecolors="white",
                    linewidths=0.6,
                    zorder=2,
                    label=f"Module {k}" if k else "Small modules",
                )
        axis.plot([], [], color="#8A8A8A", label="Positive")
        axis.plot([], [], color="#D55E00", linestyle="--", label="Negative")
        axis.set(xlim=(0, room[0]), ylim=(0, room[1]))
        # A number in the circle and the names below: written next to the circles, names hide other circles
        lead = sorted(graph, key=lambda n: (-graph.degree(n), str(n)))[:NAMED]
        rows = -(-len(lead) // 2)
        for i, n in enumerate(lead):
            axis.text(*place[n], i + 1, ha="center", va="center", fontsize=6.5, color=ink(fill[n]), zorder=3)
            axis.text(
                0.02 + 0.52 * (i // rows),
                -0.03 - 0.038 * (i % rows),
                f"{i + 1}  {names[n]}",
                transform=axis.transAxes,
                va="top",
                fontsize=7.5,
            )
        legend = axis.legend(
            fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.03 - 0.038 * rows), ncols=4
        )
        for handle in legend.legend_handles:
            if hasattr(handle, "set_sizes"):
                handle.set_sizes([40])
    files = c.save_figure(figure, stem)
    plt.close(figure)
    return files[1]


def draw_roles(networks, stem):
    filled = {k: v for k, v in networks.items() if len(v["graph"]) >= SMALL}
    figure, axes = plt.subplots(
        1, len(filled), figsize=(4.3 * len(filled), 3.9), squeeze=False, sharex=True, sharey=True
    )
    for axis, (name, net) in zip(axes[0], filled.items()):
        nodes = net["nodes"]
        for role, colour, mark in (
            ("peripheral", "#9E9E9E", "o"),
            ("connector", "#0072B2", "s"),
            ("module hub", "#E69F00", "^"),
            ("network hub", "#D55E00", "D"),
        ):
            part = nodes[nodes["role"] == role]
            axis.scatter(
                part["pi"],
                part["zi"],
                s=20,
                color=colour,
                marker=mark,
                alpha=0.8,
                linewidths=0,
                label=f"{role.capitalize()} ({len(part)})",
            )
        axis.axhline(2.5, color="black", linewidth=0.7, linestyle="--")
        axis.axvline(0.62, color="black", linewidth=0.7, linestyle="--")
        axis.set(title=name, xlabel="Among-module connectivity Pi")
        axis.legend(frameon=False, fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncols=2)
        axis.spines[["top", "right"]].set_visible(False)
    top = max(3.0, max(v["nodes"]["zi"].max() for v in filled.values()) + 0.3)
    axes[0][0].set(ylabel="Within-module connectivity Zi", xlim=(-0.03, 0.9), ylim=(None, top))
    figure.tight_layout()
    files = c.save_figure(figure, stem)
    plt.close(figure)
    return files[1]


# --- the analysis ------------------------------------------------------------------------------------------


def text(zh, en):
    return {"zh": zh, "en": en}


def same_numbers(counts):
    """Groups of samples whose numbers are the same throughout, in the order of the table."""
    seen = {}
    for name in counts.columns:
        seen.setdefault(tuple(counts[name].to_numpy()), []).append(name)
    return [group for group in seen.values() if len(group) > 1]


def main(argv=None):
    inputs, settings, out = c.start(__file__, argv)
    counts = c.read_abundance(inputs["abundance"])
    groups = c.read_groups(inputs["groups"], counts.columns)
    taxonomy = c.read_labels(inputs["taxonomy"]) if inputs["taxonomy"] else None
    called = {feature: taxa.called(feature, taxonomy) for feature in counts.index}
    labels = (
        c.group_labels(groups, settings["group"]) if settings["group"] else pd.Series(ALL, index=groups.index)
    )
    limits, findings, least = [], [], settings["min_samples"]
    method = text(
        f"由原始计数经 Dirichlet 抽样（{settings['draws']} 次）估计各类群比例，用 SparCC 算法计算适合成分数据的相关，取中位数；"
        f"把每个类群在样品间各自打乱 {settings['permutations']} 次得到偶然相关的大小，阈值取使偶然边不超过 {settings['false_edges'] * 100:g}% 的最小相关系数。"
        "模块用 Louvain 算法划分，节点角色按 Zi = 2.5、Pi = 0.62 划分，拓扑参数和 100 个同样节点数、边数的随机网络比较。",
        f"Correlations suited to compositional data were estimated with the SparCC algorithm from {settings['draws']} Dirichlet draws of the "
        f"counts; the limit is the smallest correlation at which edges expected by chance ({settings['permutations']} permutations) are at "
        f"most {settings['false_edges'] * 100:g}% of edges. Modules were found with the Louvain algorithm, node roles use Zi = 2.5 and "
        "Pi = 0.62, and topology was compared with 100 random networks of equal size.",
    )

    def refuse(zh, en):
        c.write_summary(
            out / "summary.json",
            module="cooccurrence_network",
            question=QUESTION,
            method=method,
            findings=[],
            limits=[text(zh, en), *limits],
            settings=settings,
            state=c.NOT_APPLICABLE,
        )

    if (counts.to_numpy() != np.floor(counts.to_numpy())).any():
        return refuse(
            "丰度表里有小数，不是原始计数；这个方法要用 reads 条数估计误差，请换成没有标准化过的计数表。",
            "The table is not read counts, which this method needs.",
        )
    doubled = same_numbers(counts)
    if doubled:
        # The same sample entered twice is not a second sample: it invents an agreement in every pair
        keep = [name for group in doubled for name in group[1:]]
        counts, labels = counts.drop(columns=keep), labels.drop(index=keep)
        said = "；".join("、".join(group) + f"（留下 {group[0]}）" for group in doubled)
        said_en = "; ".join(", ".join(group) + f" (kept {group[0]})" for group in doubled)
        limits.append(
            text(
                f"这些样品的数字一模一样，是同一份数据重复录入，每组只算一个样品：{said}。"
                "重复的样品会在每一对类群上造出一致的变化，让网络看起来更密。",
                f"These samples hold the same numbers throughout and were counted once: {said_en}. A sample "
                "entered twice invents agreement in every pair of taxa.",
            )
        )
    if settings["block"]:
        blocks = c.group_labels(groups, settings["block"])[counts.columns]
        cells = pd.Series([f"{g}|{b}" for g, b in zip(labels, blocks)], counts.columns)
        plot = design.in_one_block(settings["block"])
        kept = design.equally_many(counts, cells, labels, limits, plot)
        counts, labels = merge_repeats(counts[kept], labels[kept], blocks[kept])
        design.say_merged(limits, plot, len(kept), len(labels), True)
    elif settings["group"]:
        harm = ("网络里会多出很多假的边", "fill the network with false edges")
        limits += design.undeclared_repeats(groups, settings["group"], "block", harm, paired=False)
    levelled = level(counts, labels if settings["group"] else None, settings["depth"], True)
    counts, labels = levelled.abundance, labels[levelled.abundance.columns]
    # The networks use all reads; only their comparison is made at one depth, and only there this has a meaning.
    limits += [note for note in levelled.notes if note is not levelled.uneven]
    sizes = {n: int((labels == n).sum()) for n in dict.fromkeys(labels)}
    enough = [n for n in sizes if sizes[n] >= least]
    small = [n for n in sizes if sizes[n] < least]
    listed = "、".join(f"{shown(n)}（{sizes[n]} 个）" for n in small)
    listed_en = ", ".join(f"{shown(n, False)} ({sizes[n]})" for n in small)
    centred, left_out = None, []
    if enough:
        jobs = {n: counts.loc[:, (labels == n).to_numpy()] for n in enough}
        if small:
            left_out.append(
                text(
                    f"没有建网络的组：{listed}，不到 {least} 个独立样品。",
                    f"No network, fewer than {least} samples: {listed_en}.",
                )
            )
    elif len(labels) - len(sizes) + 1 >= least:
        jobs, centred = {ALL: counts}, labels.to_numpy()
        limits.append(
            text(
                f"每组都不到 {least} 个独立样品（{listed}），没法分组建网络；改用全部 {len(labels)} 个样品建一张，并先扣除各组平均值的差别。不能用它说各组的网络有什么不同。",
                f"Every group has fewer than {least} samples, so one network was built from all, after removing group means.",
            )
        )
    else:
        return refuse(
            f"独立样品太少（{listed}），一张网至少要 {least} 个。样品少时，两个毫无关系的类群也常常看起来高度相关；真有的关系也几乎找不到。",
            f"Too few independent samples ({listed_en}); a network needs at least {least}.",
        )

    networks, edges, nodes, topology = {}, [], [], []
    for name, part in jobs.items():
        chosen, seen = choose_features(part, settings["min_prevalence"], settings["max_features"])
        if len(chosen) < 10:
            left_out.append(
                text(
                    f"没有建网络的组：{shown(name)}，只有 {len(chosen)} 个类群出现得够多，少于 10 个。",
                    f"{name}: only {len(chosen)} features are prevalent enough; 10 are needed.",
                )
            )
            continue
        table, limit, share = build(part.loc[chosen], settings, centred)
        unsure = table[table["correlation"].isna()]
        if len(unsure):
            counted = pd.concat([unsure["feature_1"], unsure["feature_2"]]).value_counts()
            some = "、".join(str(f) for f in counted.index[:5]) + ("…" if len(counted) > 5 else "")
            limits.append(
                text(
                    f"{shown(name)}：{len(unsure)} 对类群的相关系数解不出来（算出来超过 ±1，"
                    f"多半是其中一个在样品之间几乎不变），没有当作边；牵涉最多的是 {some}。",
                    f"{name}: {len(unsure)} pairs had no estimate (beyond +-1) and are not edges; {some}.",
                )
            )
        kept = table[table["q"] <= settings["false_edges"]]
        graph = graph_of(kept)
        net = {
            "graph": graph,
            "samples": part.shape[1],
            "features": len(chosen),
            "seen": seen,
            "limit": limit,
            "nodes": pd.DataFrame(),
        }
        if len(graph):
            info = roles(graph, modules_of(graph, settings["seed"])[0])
            info["degree"] = [graph.degree(n) for n in info.index]
            info["positive_links"] = [
                sum(d["sign"] == "positive" for d in graph[n].values()) for n in info.index
            ]
            info["betweenness"] = pd.Series(nx.betweenness_centrality(graph))
            info["mean_percent"] = (part / part.sum()).mean(axis=1)[info.index] * 100
            net["nodes"] = info
            nodes.append(info.rename_axis("feature").reset_index().assign(network=name))
            topology += [{"network": name, **row} for row in against_random(graph, settings["seed"])]
            topology.append(
                {"network": name, "measure": "positive_share", "value": (kept["correlation"] > 0).mean()}
            )
        topology.append(
            {
                "network": name,
                "measure": "correlation_limit",
                "value": limit if np.isfinite(limit) else np.nan,
            }
        )
        edges.append(kept.assign(network=name))
        networks[name] = net
    if not networks:
        limits[:0] = left_out
        return refuse("没有一组有足够多常见的类群可以建网络。", "No group has enough prevalent features.")

    first = ["network", "feature"]
    order = ["name", "module", "role", "degree", "positive_links", "betweenness", "zi", "pi", "mean_percent"]
    node_table = pd.concat(nodes, ignore_index=True) if nodes else pd.DataFrame(columns=[*first, *order[1:]])
    node_table["name"] = node_table["feature"].map(called)
    c.write_table(out / "nodes.tsv", node_table[[*first, *order]])
    edge_table = pd.concat(edges, ignore_index=True)
    edge_table = edge_table[["network", "feature_1", "feature_2", "correlation", "q"]]
    edge_table["sign"] = np.where(edge_table["correlation"] > 0, "positive", "negative")
    c.write_table(out / "edges.tsv", edge_table)
    c.write_table(
        out / "topology.tsv",
        pd.DataFrame(topology).reindex(columns=["network", "measure", "value", "random_mean", "random_sd"]),
    )
    export = nx.Graph()
    for name, net in networks.items():
        for n, row in net["nodes"].iterrows():
            export.add_node(
                f"{name}|{n}",
                label=called[n],
                network=str(name),
                module=int(row["module"]),
                role=row["role"],
                degree=int(row["degree"]),
            )
        for a, b, d in net["graph"].edges(data=True):
            export.add_edge(
                f"{name}|{a}",
                f"{name}|{b}",
                correlation=float(d["correlation"]),
                weight=abs(float(d["correlation"])),
                sign=d["sign"],
            )
    nx.write_graphml(export, out / "network.graphml")

    for name, net in networks.items():
        values = {r["measure"]: r["value"] for r in topology if r["network"] == name}
        findings.append(words.about_network(name, net, values, called))
        if not len(net["graph"]):
            continue
        # Louvain starts at random: a module count that moves with the start is not a result
        _, counted = modules_of(net["graph"], settings["seed"])
        if counted[0] != counted[-1]:
            limits.append(
                text(
                    f"{shown(name)} 的模块个数不稳：换算法的随机起点会得到 {counted[0]} 到 {counted[-1]} 个"
                    f"（这里写的 {values['modules']} 个是模块性最高的那次）。模块的划分只能当作粗略的分组。",
                    f"{name}: the number of modules moves between {counted[0]} and {counted[-1]} with the "
                    f"starting point of the algorithm ({values['modules']} is the best of them); treat the "
                    "division into modules as rough.",
                )
            )
    tables = [
        ("edges.tsv", "每条边：两端的类群、相关系数", "Edges"),
        ("nodes.tsv", "每个节点：模块、角色、度、介数", "Nodes"),
        ("topology.tsv", "拓扑参数，和同样大小的随机网络比较", "Topology against random networks"),
    ]
    if len(networks) > 1:
        rows, shared, size = compare(levelled, labels, list(networks), settings)
        if rows:
            c.write_table(out / "group_comparison.tsv", pd.DataFrame(rows))
            tables.append(
                (
                    "group_comparison.tsv",
                    "同样样品数、同样 reads 数、同样类群下各组网络的比较",
                    "Groups compared at equal size and depth",
                )
            )
            findings.insert(0, words.about_groups(rows, len(shared), size, levelled.reads))
            if levelled.uneven:
                limits.append(levelled.uneven)
            tests, times = sum(np.isfinite(r["p"]) for r in rows), settings["permutations"]
            if tests / (times + 1) > 0.05:
                more = int(np.ceil(tests / 0.05 / 100)) * 100
                limits.append(
                    text(
                        f"置换只有 {times} 次，而各组的网络一共比较了 {tests} 项：单独一项差别再大，校正后也到不了 0.05。"
                        f"“没有显著差别”可能只是因为这个，请加 --set permutations={more} 重跑。",
                        f"With {times} permutations and {tests} comparisons of networks, no single one can reach 0.05 "
                        f"after adjustment, however large the difference. Run again with --set permutations={more}.",
                    )
                )
        else:
            findings.insert(0, words.not_compared(len(shared)))
    meaning = words.about_meaning(networks, settings)
    limits[:0] = [meaning[0], *left_out, *meaning[1:]]
    limits.append(words.about_seed(settings))
    for name, net in networks.items():
        if net["seen"] > net["features"]:
            limits.append(
                text(
                    f"{shown(name)}：够常见的类群有 {net['seen']} 个，只用了丰度最高的 {net['features']} 个。",
                    f"{name}: the {net['features']} most abundant of {net['seen']} prevalent features were used.",
                )
            )
    drawings = [
        (
            draw_networks(networks, called, out / "network", settings["seed"]),
            "共现网络：每个圆是一个类群，越大连线越多，颜色是模块（总在一起变的一群）；灰线是正相关（一起变多变少），橙色虚线是负"
            f"相关（此消彼长）；编了号的是连线最多的 {NAMED} 个，名字在图的下面",
            f"Networks: circles are features, larger with more links, coloured by module; grey lines are positive and "
            f"dashed orange lines negative correlations; the {NAMED} best connected are numbered, with names below",
        )
    ]
    if any(len(n["graph"]) >= SMALL for n in networks.values()):
        drawings.append(
            (
                draw_roles(networks, out / "roles"),
                "每个类群在网络里的位置：越靠上，在自己模块里的连线越多（Zi）；越靠右，连到别的模块的线越多（Pi）；虚线（2.5 和 "
                "0.62）左下方的都是外围节点，过了虚线才算枢纽或连接者",
                "Place of every feature: links inside its module (Zi) against links to other modules (Pi); hubs and "
                "connectors lie beyond the dashed lines",
            )
        )
    c.write_summary(
        out / "summary.json",
        module="cooccurrence_network",
        question=QUESTION,
        method=method,
        findings=findings,
        limits=limits,
        tables=[{"file": f, "title": text(zh, en)} for f, zh, en in tables],
        figures=[{"file": f, "title": text(zh, en)} for f, zh, en in drawings],
        settings=settings,
    )


if __name__ == "__main__":
    try:
        main()
    except c.TableError as error:
        raise SystemExit(f"cooccurrence_network: {error}") from None
