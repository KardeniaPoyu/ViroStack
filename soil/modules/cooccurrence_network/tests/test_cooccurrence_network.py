"""Correlations against FastSpar; no edges from nothing, planted ones found, groups compared fairly."""

import json
import signal
import sys
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd
import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import run  # noqa: E402
import sparcc as s  # noqa: E402

SETTINGS = {"seed": 1, "draws": 3, "permutations": 20, "false_edges": 0.05, "min_prevalence": 0.5}


def community(rng, samples, features=60, load=None, depth=0.3):
    """Counts of independent features, or with the shared factors of ``load`` (features x factors)."""
    level = rng.normal(0, 1.5, features) + rng.normal(0, 1, (samples, features))
    if load is not None:
        level = level * 0.6 + rng.normal(size=(samples, load.shape[1])) @ load.T
    share = np.exp(level)
    reads = 10000 * np.exp(rng.normal(0, depth, samples))
    counts = rng.poisson(share / share.sum(axis=1, keepdims=True) * reads[:, None]).T
    names = [f"f{i}" for i in range(features)]
    return pd.DataFrame(counts, index=names, columns=[f"s{i}" for i in range(samples)], dtype=float)


def test_correlations_like_fastspar():
    counts = pd.read_csv(HERE.parent / "example/abundance.tsv", sep="\t", index_col=0).iloc[:, :26]
    theirs = pd.read_csv(HERE / "fastspar_forest.tsv", sep="\t", index_col=0).loc[counts.index, counts.index]
    ours = s.estimate(s.log_draws(counts.to_numpy(), 60, np.random.default_rng(1)))
    pairs = np.triu_indices(len(counts), 1)
    gap = np.abs(ours - theirs.to_numpy())[pairs]
    assert np.median(gap) < 0.01 and np.quantile(gap, 0.99) < 0.05  # both draw at random


def test_the_variance_equations_by_hand():
    # Four independent features with log variances 1, 1, 4, 4 and exactly zero covariances.
    base = np.array([[1, 1, 1, 1], [1, -1, 1, -1], [1, 1, -1, -1], [1, -1, -1, 1]] * 2, dtype=float)
    base = np.vstack([base, -base])
    logs = base * np.sqrt([1, 1, 4, 4]) * np.sqrt(15 / 16)
    assert np.allclose(s.sparcc(logs), np.eye(4), atol=1e-9)
    # Adding any total to a sample (depth, closure) must change nothing.
    moved = logs + np.random.default_rng(1).normal(0, 3, (16, 1))
    assert np.allclose(s.sparcc(moved), np.eye(4), atol=1e-9)


def test_the_threshold_by_hand():
    # Two shuffled tables of four pairs; one of eight null values reaches 0.8, none 0.9.
    null = np.array([[0.1, 0.2, 0.3, 0.8], [0.1, 0.1, 0.2, 0.3]])
    limit, share, q = s.threshold(np.array([0.95, -0.9, 0.5, 0.1]), null, 0.2)
    # At 0.9: (0 + 1) / 3 pairs by chance among 2 found = 1/6; at 0.5: (1 + 1) / 3 among 3 = 2/9; at 0.1: (8 + 1) / 3 among 4.
    assert limit == 0.9 and share == pytest.approx(1 / 6)
    assert q == pytest.approx([1 / 6, 1 / 6, 2 / 9, 3 / 4])


@pytest.mark.parametrize("depth", [0.3, 1.0])
def test_unrelated_features_give_almost_no_edges(depth):
    edges = []
    for seed in range(20):
        counts = community(np.random.default_rng(seed), 20, depth=depth)
        counts = counts.loc[run.choose_features(counts, 0.5, 200)[0]]
        table, _, _ = run.build(counts, SETTINGS)
        edges.append(int((table["q"] <= 0.05).sum()))
    # About one table in twenty may have an edge; pairs tested: about 1700 per table.
    assert np.mean(np.array(edges) > 0) <= 0.2 and np.mean(edges) < 1


def test_differences_between_groups_make_no_edges_once_removed():
    rng = np.random.default_rng(3)
    a, b = community(rng, 10), community(rng, 10)
    b.iloc[:20] *= 20
    both = pd.concat([a, b.add_prefix("b")], axis=1)
    labels = np.array(["a"] * 10 + ["b"] * 10)
    assert (run.build(both, SETTINGS)[0]["q"] <= 0.05).sum() > 20  # habitat alone fills the network
    assert (run.build(both, SETTINGS, labels)[0]["q"] <= 0.05).sum() <= 1


def test_a_planted_module_is_found():
    load = np.zeros((60, 1))
    load[:8] = 1.3
    counts = community(np.random.default_rng(5), 40, load=load)
    table, _, _ = run.build(counts, SETTINGS)
    kept = table[table["q"] <= 0.05]
    inside = kept["feature_1"].isin([f"f{i}" for i in range(8)]) & kept["feature_2"].isin(
        [f"f{i}" for i in range(8)]
    )
    assert inside.sum() >= 20 and (~inside).sum() <= 4 and (kept["correlation"][inside] > 0).all()


def test_modules_by_hand_and_as_good_as_those_of_networkx():
    graph = nx.Graph([(0, 1), (1, 2), (0, 2), (3, 4), (4, 5), (3, 5), (0, 3)])
    assert sorted(map(sorted, run.louvain(graph, 1))) == [[0, 1, 2], [3, 4, 5]]
    ours, theirs = [], []
    for seed in range(30):
        graph = nx.random_partition_graph([15, 15, 15, 15], 0.4, 0.04, seed=seed)
        parts = run.louvain(graph, seed)
        assert nx.community.is_partition(graph, parts)
        ours.append(nx.community.modularity(graph, parts))
        theirs.append(nx.community.modularity(graph, nx.community.louvain_communities(graph, seed=seed)))
    assert abs(np.mean(ours) - np.mean(theirs)) < 0.01


def test_a_tie_does_not_keep_the_search_for_modules_going_for_ever():
    """networkx 3.5 never ends on this graph: moves that change nothing come out as a gain of 1e-17."""
    graph = nx.Graph()
    graph.add_nodes_from([7, 9, 11, 12, 13, 8, 10])
    graph.add_edges_from([(7, 9), (7, 11), (7, 12), (7, 13), (9, 11)])
    graph.add_edges_from([(11, 10), (11, 12), (11, 13), (13, 8), (13, 10)])

    def stop(*_):
        raise TimeoutError("still looking for modules")

    before = signal.signal(signal.SIGALRM, stop)
    signal.alarm(20)
    try:
        parts, _ = run.modules_of(graph, 1)
    finally:
        signal.alarm(0)
        signal.signal(signal.SIGALRM, before)
    assert [set(part) for part in parts] == [{7, 9, 11, 12}, {8, 10, 13}]


def test_roles_by_hand():
    # Two triangles joined by 0-3: node 0 has two links inside and one outside, Pi = 1 - (4 + 1) / 9.
    graph = nx.Graph([(0, 1), (1, 2), (0, 2), (3, 4), (4, 5), (3, 5), (0, 3)])
    table = run.roles(graph, [[0, 1, 2], [3, 4, 5]])
    assert table.loc[0, "pi"] == pytest.approx(4 / 9) and table.loc[1, "pi"] == 0 and table.loc[0, "zi"] == 0
    assert set(table["role"]) == {"network too small"}
    assert run.shape(graph, 1)["modules"] == 2


def test_groups_with_the_same_structure_do_not_differ():
    """More samples in one group must not pass for a different network."""
    load = np.zeros((40, 2))
    load[:7, 0], load[7:14, 1] = 1.3, 1.3
    ps = []
    for seed in range(12):
        rng = np.random.default_rng(seed)
        counts = community(rng, 45, 40, load)
        labels = pd.Series(["a"] * 30 + ["b"] * 15, index=counts.columns)
        levelled = run.level(counts, labels, None, True)
        rows, _, size = run.compare(levelled, labels, ["a", "b"], SETTINGS | {"permutations": 39})
        assert size == 15
        ps += [r["p"] for r in rows if np.isfinite(r["p"])]
    assert np.mean(np.array(ps) <= 0.05) <= 0.15


def launch(folder, counts, groups, *settings):
    counts.to_csv(folder / "a.tsv", sep="\t", index_label="feature")
    groups.to_csv(folder / "g.tsv", sep="\t", index_label="sample")
    arguments = ["--input", f"abundance={folder / 'a.tsv'}", "--input", f"groups={folder / 'g.tsv'}"]
    for item in ("permutations=20", "draws=3", *settings):
        arguments += ["--set", item]
    run.main([*arguments, "--out", str(folder / "o")])
    return json.loads((folder / "o/summary.json").read_text())


def at_two_depths(seed, shallow=1500, deep=30000, each=15, features=300):
    """Unrelated features in one kind of community; group b was sequenced deeper than group a."""
    rng = np.random.default_rng((11, seed))
    share = np.exp(rng.normal(0, 2.2, features) + rng.normal(0, 0.8, (2 * each, features)))
    share /= share.sum(axis=1, keepdims=True)
    reads = np.repeat([shallow, deep], each)
    names = [f"s{i}" for i in range(2 * each)]
    counts = np.array([rng.multinomial(n, p) for n, p in zip(reads, share)]).T
    groups = pd.DataFrame({"g": np.repeat(["a", "b"], each)}, index=names)
    return pd.DataFrame(counts, index=[f"f{i}" for i in range(features)], columns=names), groups


def test_a_group_sequenced_deeper_does_not_pass_for_one_with_another_network(tmp_path):
    """With all reads the deeper group had four times the edges by chance, "significantly" more in two of three."""
    edges, ps = np.zeros(2), []
    for seed in range(6):
        launch(tmp_path, *at_two_depths(seed), "group=g", "permutations=39", "max_features=20")
        table = pd.read_csv(tmp_path / "o/group_comparison.tsv", sep="\t", index_col="measure")
        edges += table.loc["edges", ["median_1", "median_2"]].to_numpy(float)
        ps.append(table.loc["edges", "p"])
    assert edges.max() < 2 * edges.min(), edges
    assert sum(p <= 0.05 for p in ps) <= 1, ps


def test_too_few_permutations_to_find_anything_are_not_called_no_difference(tmp_path):
    counts, groups = at_two_depths(2, 5000, 5000)
    for times, warned in ((39, True), (99, False)):
        record = launch(tmp_path, counts, groups, "group=g", "max_features=12", f"permutations={times}")
        told = " ".join(v["zh"] for v in record["limits"])
        assert ("--set permutations=100 重跑" in told) is warned


def test_the_depth_of_the_comparison_is_told_only_where_groups_are_compared(tmp_path):
    counts, groups = at_two_depths(1)
    counts["s3"] = np.minimum(counts["s3"], 1).where(np.arange(len(counts)) < 60, 0)  # a failed library
    settings = ("max_features=20", "min_samples=14", "permutations=20")
    record = launch(tmp_path, counts, groups, "group=g", *settings)
    told = " ".join(v["zh"] for v in record["limits"])
    assert "每组同样 14 个样品、每个样品同样 1,500 条 reads" in record["findings"][0]["text"]["zh"]
    assert "测序深度差得很大" in told and "1 个样品的 reads 太少" in told and "s3（" in told
    record = launch(
        tmp_path, counts, groups, *settings, "depth=1500"
    )  # one network of all: made from all reads
    told = " ".join(v["zh"] for v in record["limits"])
    assert record["findings"][0]["values"]["samples"] == 29 and "s3（" in told
    assert "测序深度差得很大" not in told
    with pytest.raises(run.c.TableError, match="more than any sample has"):
        launch(tmp_path, counts, groups, "group=g", *settings, "depth=100000")


def test_too_few_samples_and_too_few_per_group(tmp_path):
    counts = community(np.random.default_rng(1), 20)
    groups = pd.DataFrame({"组 别": ["林 地"] * 10 + ["农田"] * 10, "plot": range(20)}, index=counts.columns)
    record = launch(tmp_path, counts, groups, "group=组 别")
    assert record["state"] == "completed" and "改用全部 20 个样品" in " ".join(
        v["zh"] for v in record["limits"]
    )
    record = launch(tmp_path, counts.iloc[:, :12], groups, "group=组 别")
    assert record["state"] == "not_applicable" and "“林 地”（10 个）" in record["limits"][0]["zh"]
    # without a network there is nothing that could move with the seed
    assert "换一个随机种子" not in " ".join(v["zh"] for v in record["limits"])
    groups["plot"] = [i // 2 for i in range(20)]
    record = launch(tmp_path, counts, groups, "group=组 别", "block=plot")
    assert record["state"] == "not_applicable"  # 20 samples, 10 independent ones


def test_cores_of_one_plot_that_nobody_declared_are_pointed_out(tmp_path):
    """Eight plots of three cores each gave 172 edges between unrelated taxa, and not a word about the plots."""
    rng = np.random.default_rng(2)
    share = np.exp(rng.normal(0, 1.5, 60) + rng.normal(0, 1, (8, 60)))[np.arange(24) // 3]
    share = share * np.exp(rng.normal(0, 0.2, share.shape))
    counts = rng.poisson(10000 * share / share.sum(axis=1, keepdims=True)).T
    counts = pd.DataFrame(counts, [f"f{i}" for i in range(60)], [f"s{i}" for i in range(24)])
    groups = pd.DataFrame(
        {"g": ["a"] * 12 + ["b"] * 12, "plot": [f"p{i // 3}" for i in range(24)]}, counts.columns
    )
    record = launch(tmp_path, counts, groups, "group=g")
    assert record["findings"][0]["values"]["edges"] > 20
    assert "请加 --set block=plot 重跑" in " ".join(v["zh"] for v in record["limits"])
    record = launch(tmp_path, counts, groups, "group=g", "block=plot")
    said = " ".join(v["zh"] for v in record["limits"])
    assert record["state"] == "not_applicable" and "24 个样品合并成 8 个" in said and "不一样" not in said
    # Several cores put together hold more kinds than one: as many are taken from every plot
    record = launch(tmp_path, counts.iloc[:, 1:], groups.iloc[1:], "group=g", "block=plot")
    said = " ".join(v["zh"] for v in record["limits"])
    assert "只用 reads 最多的 2 个：23 个样品用了 16 个" in said and "16 个样品合并成 8 个" in said


def test_shares_are_refused(tmp_path):
    counts = community(np.random.default_rng(1), 20) / 3
    groups = pd.DataFrame({"g": ["a"] * 20}, index=counts.columns)
    assert launch(tmp_path, counts, groups)["state"] == "not_applicable"


def test_the_whole_set_is_named_in_chinese_when_there_is_no_group(tmp_path):
    """With no group column the one network is "all samples" inside the code, never in the text."""
    counts = community(np.random.default_rng(1), 12)
    groups = pd.DataFrame({"组 别": ["林 地"] * 12}, index=counts.columns)
    for settings in ([], ["group=组 别"]):
        record = launch(tmp_path, counts, groups, *settings)
        said = " ".join(v["zh"] for v in record["limits"]) + " ".join(
            v["text"]["zh"] for v in record["findings"]
        )
        assert record["state"] == "not_applicable" and "all samples" not in said
        assert ("“林 地”（12 个）" if settings else "全部样品（12 个）") in record["limits"][0]["zh"]


def test_a_correlation_beyond_one_is_no_estimate_and_sets_no_threshold():
    """An impossible value means the assumptions failed for that pair; passed off as 1 it hides every edge."""
    # Nine features whose amounts are unrelated, and a tenth that never moves: its variance solves to zero.
    rng = np.random.default_rng(3)
    logs = np.log(np.exp(rng.normal(0, 1, (30, 10))) / 10)
    logs[:, 9] = -2.3
    r = s.sparcc(logs)
    assert np.isnan(r[9]).sum() and np.nanmax(np.abs(r[np.triu_indices(10, 1)])) <= 1
    # Such a pair is not an edge, and must not count as a chance correlation of 1 either
    null = np.array([[0.1, 0.2, np.nan, 0.8], [0.1, 0.1, np.nan, 0.3]])
    limit, share, q = s.threshold(np.array([0.95, -0.9, np.nan, 0.1]), null, 0.2)
    assert limit == 0.9 and share == pytest.approx(1 / 6) and np.isnan(q[2])


def test_one_feature_that_never_moves_does_not_cost_the_network_every_edge(tmp_path):
    """A spike-in, or a count that is always the same, used to empty the whole network without a word.

    Its own variance comes out at nothing, so pairs with it break the assumption and come out beyond 1.
    Taken for a correlation of 1, those pairs put the chance threshold above every real edge.
    """
    load = np.zeros((60, 1))
    load[:8] = 1.3
    counts = community(np.random.default_rng(5), 40, load=load, depth=0.05)
    counts.loc["f7"] = 500.0  # the same count in every sample, with little else to vary the depth
    table, limit, _ = run.build(counts, SETTINGS)
    kept = table[table["q"] <= 0.05]
    planted = [f"f{i}" for i in range(8)]
    inside = kept["feature_1"].isin(planted) & kept["feature_2"].isin(planted)
    assert np.isfinite(limit) and inside.sum() >= 15
    groups = pd.DataFrame({"g": ["a"] * 20 + ["b"] * 20}, index=counts.columns)
    record = launch(tmp_path, counts, groups, "group=g")
    assert record["state"] == "completed"


def test_a_sample_entered_twice_is_counted_once(tmp_path):
    """A copied column is not a second sample: it agrees with itself in every pair of taxa."""
    counts = community(np.random.default_rng(4), 20)
    counts["s19"] = counts["s3"]
    groups = pd.DataFrame({"g": ["a"] * 20}, index=counts.columns)
    record = launch(tmp_path, counts, groups, "group=g", "min_samples=15")
    said = " ".join(v["zh"] for v in record["limits"])
    assert "s3、s19（留下 s3）" in said and "每组只算一个样品" in said
    counted = [f["values"]["samples"] for f in record["findings"] if "samples" in f.get("values", {})]
    assert counted and all(n == 19 for n in counted)


def test_the_modules_are_the_best_of_several_starts_and_the_noise_is_named(tmp_path):
    """One Louvain start is a coin toss, and the topology numbers move with the seed either way."""
    graph = nx.Graph()
    for part in range(3):  # three cliques joined in a line: the division is clear
        nodes = [f"{part}-{i}" for i in range(6)]
        graph.add_edges_from((a, b) for i, a in enumerate(nodes) for b in nodes[i + 1 :])
        if part:
            graph.add_edge(f"{part - 1}-0", f"{part}-0")
    parts, counted = run.modules_of(graph, 1)
    assert len(parts) == 3 and counted[0] == counted[-1] == 3
    best = nx.community.modularity(graph, parts, weight=None)
    for seed in range(1, 6):
        one = run.louvain(graph, seed)
        assert nx.community.modularity(graph, one, weight=None) <= best + 1e-12
    counts = community(np.random.default_rng(5), 20)
    groups = pd.DataFrame({"g": ["a"] * 20}, index=counts.columns)
    record = launch(tmp_path, counts, groups, "group=g", "min_samples=15")
    said = " ".join(v["zh"] for v in record["limits"])
    assert "换一个随机种子就会变" in said and "低于默认值" in said


def rows_of(q, edges=(12, 9), clustering=(0.31, 0.42)):
    """The table of a comparison of two groups, with these medians and adjusted p values."""
    given = {"edges": edges, "positive_share": (0.8, 0.7), "clustering": clustering, "modularity": (0.5, 0.4)}
    names = {"group_1": "林 地", "group_2": "农田"}
    return [
        {"measure": k, **names, "median_1": one, "median_2": other, "q": q[k] if isinstance(q, dict) else q}
        for k, (one, other) in given.items()
    ]


def test_the_comparison_of_the_groups_says_what_was_found_and_what_was_not():
    """The first sentence of the module: a reader took "no difference" for "the same network"."""

    def told(rows):
        return run.words.about_groups(rows, 30, 16, 1500)["text"]["zh"]

    text = told(rows_of(0.4))
    assert text.startswith("没有检出各组的网络有差别") and "没有检出不等于一样" in text
    assert "边数 “林 地” 12、农田 9" in text and "校正后最小的 p = 0.40" in text
    text = told(rows_of({"edges": 0.6, "positive_share": np.nan, "clustering": 0.01, "modularity": 0.03}))
    assert text.startswith("各组的网络有差别") and "其余的比较没有检出差别" in text and "正相关" not in text
    assert text.index("，“林 地” 是 0.31，农田 是 0.42（校正后 p = 0.010）") < text.index("模块性（越大")
    # Hardly an edge in any group, or no p value at all: nothing was compared, and the sentence must not say so
    for rows, why in (
        (rows_of(1.0, edges=(0, 1)), "几乎没有超出偶然的边"),
        (rows_of(np.nan), "置换次数太少"),
    ):
        text = told(rows)
        assert text.startswith("各组的网络一样不一样，这份数据比不出来") and why in text, text
        assert "没有检出" not in text
    many = [{**row, "group_2": f"g{i}"} for i in range(3) for row in rows_of(0.001)]
    assert "这样的差别一共 12 项" in told(many) and told(many).count("校正后") == run.words.LISTED


def test_hubs_are_spoken_of_only_where_there_are_some():
    star = nx.star_graph(24)  # one feature linked to all others
    ring = nx.cycle_graph(25)  # every feature alike
    for graph, hub in ((star, True), (ring, False)):
        nx.set_edge_attributes(graph, "positive", "sign")
        nodes = run.roles(graph, [sorted(graph)])
        nodes["degree"] = [graph.degree(n) for n in nodes.index]
        net = {"graph": graph, "samples": 30, "features": 40, "limit": 0.5, "nodes": nodes}
        called = {n: f"f{n}" for n in graph}
        text = run.words.about_network("g", net, {"positive_share": 1.0, "modules": 1}, called)["text"]["zh"]
        limits = " ".join(v["zh"] for v in run.words.about_meaning({"g": net}, {"false_edges": 0.05}))
        assert ("有 1 个模块枢纽（在自己模块里连线特别多）：f0。其余是外围节点" in text) is hub and (
            "都是外围节点，没有枢纽" in text
        ) is not hub, text
        assert ("不等于关键物种" in limits) is hub


def test_no_circle_of_a_network_covers_another():
    """A pair of linked features was drawn far away; in a dense network the largest circles hid each other."""
    room = np.array([330.0, 260.0])
    parts = nx.disjoint_union_all([nx.path_graph(12), *[nx.path_graph(2)] * 5, nx.path_graph(4)])
    dense = nx.gnm_random_graph(60, 300, seed=3)
    for graph in (parts, dense, nx.path_graph(2), nx.gnm_random_graph(200, 1500, seed=1)):
        graph = graph.subgraph([n for n in graph if graph.degree(n)])
        size = run.circles(graph, room)
        place = run.layout(graph, size, room, 1)
        assert place.keys() == set(graph)
        at = np.array([place[n] for n in graph])
        radius = np.sqrt(np.array([size[n] for n in graph]) / np.pi)
        apart = np.hypot(*(at[:, None] - at[None, :]).T) - radius[:, None] - radius[None, :]
        assert apart[np.triu_indices(len(at), 1)].min() > 0
        assert (at >= radius[:, None]).all() and (at <= room - radius[:, None]).all()
    place = run.layout(parts, run.circles(parts, room), room, 1)
    for n in range(12, 22, 2):  # the two of a pair stay neighbours
        assert np.hypot(*(place[n] - place[n + 1])) < 80


def test_a_name_never_hides_a_circle(tmp_path):
    """Names next to the circles covered other circles; now numbers stand in them and the names below the axes."""
    graph = nx.cycle_graph(14)
    nx.set_edge_attributes(graph, "negative", "sign")
    nodes = run.roles(graph, run.modules_of(graph, 1)[0])
    names = {n: f"Koribacteraceae ({n + 1000})" for n in graph}
    kept = []
    run.c.save_figure, original = (
        (lambda figure, stem: kept.append(figure) or [stem, stem]),
        run.c.save_figure,
    )
    try:
        run.draw_networks({"g": {"graph": graph, "samples": 20, "nodes": nodes}}, names, tmp_path / "n", 1)
    finally:
        run.c.save_figure = original
    axis = kept[0].axes[0]
    written = {t.get_text(): t for t in axis.texts}
    assert set(written) == {str(i + 1) for i in range(run.NAMED)} | {
        f"{i + 1}  {names[n]}" for i, n in enumerate(sorted(graph, key=str)[: run.NAMED])
    }
    for said, drawn in written.items():
        below = drawn.get_transform() == axis.transAxes and drawn.get_position()[1] < 0
        assert below is not said.isdigit()


def test_ink_can_be_read_on_every_colour():
    assert {run.ink(colour) for colour in ("#0072B2", "#000000")} == {"white"}
    assert {run.ink(colour) for colour in ("#F0E442", "#D9D9D9", "#56B4E9")} == {"black"}


def test_groups_that_share_too_few_features_are_not_compared_and_the_first_sentence_says_so(tmp_path):
    """The reason stood last among the limits, below two networks whose edges a reader then compared."""
    rng = np.random.default_rng(6)
    counts = community(rng, 40)
    counts.iloc[:30, :20] = 0
    counts.iloc[34:, 20:] = 0  # four features left that both groups have
    groups = pd.DataFrame({"g": ["a"] * 20 + ["b"] * 20}, index=counts.columns)
    record = launch(tmp_path, counts, groups, "group=g")
    text = record["findings"][0]["text"]["zh"]
    assert text.startswith("各组的网络没法比较") and "只有 4 个，至少要 10 个" in text
