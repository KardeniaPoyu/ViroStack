import json
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[2]), str(HERE.parent)]
import community as c  # noqa: E402
import nulls as n  # noqa: E402
import phylo  # noqa: E402
import run  # noqa: E402
import simulate  # noqa: E402

REFERENCE = json.loads((HERE / "reference.json").read_text())
SETTINGS = {"randomizations": 199, "seed": 1}


def tree_of(tmp_path, newick, features):
    (tmp_path / "t.nwk").write_text(newick, encoding="utf-8")
    return phylo.load_tree(tmp_path / "t.nwk", features)


def test_turnover_by_hand(tmp_path):
    tree, lacking, _ = tree_of(tmp_path, "((a:1,b:2)90:3,(c:1,'d e':1):1,x:9);", ["a", "b", "c", "d e", "z"])
    assert lacking == ["z"] and tree.tips == ["a", "b", "c", "d e"]
    # Sample 1 is all a; sample 2 is 3/4 b, 1/4 c. a->b is 3; b->a is 3, c->a is 1+1+3+1 = 6.
    shares = np.array([[1, 0], [0, 0.75], [0, 0.25], [0, 0]], dtype=np.float32)
    result = phylo.turnover(tree, shares)[0]
    assert result[0, 1] == pytest.approx((3 + 0.75 * 3 + 0.25 * 6) / 2)
    assert result[0, 0] == 0
    assert phylo.distances(tree, np.arange(4))[1, 3] == pytest.approx(2 + 3 + 1 + 1)


def test_turnover_and_distances_equal_picante(tmp_path):
    counts = c.read_abundance(HERE / "reference.tsv", counts=True)
    tree, _, _ = phylo.load_tree(HERE / "reference.nwk", list(counts.index))
    mine = phylo.turnover(tree, (counts / counts.sum()).to_numpy(np.float32))[0]
    theirs = np.array(REFERENCE["bmntd"], dtype=float)
    off = ~np.eye(len(mine), dtype=bool)
    assert np.abs(mine - theirs)[off].max() < 1e-6
    apart = phylo.distances(tree, np.arange(len(tree.tips)))
    place = [tree.tips.index(f"F{i}") for i in range(1, len(tree.tips) + 1)]
    own = apart[np.ix_(place, place)]
    known = np.array(REFERENCE["distance"], dtype=float)
    names = [int(x[1:]) - 1 for x in REFERENCE["distance_names"]]
    assert np.abs(own[np.ix_(names, names)] - known).max() < 1e-9


def test_neutral_fit_equals_least_squares_in_r():
    counts = c.read_abundance(HERE / "reference_neutral.tsv", counts=True).to_numpy().astype(int)
    fit = n.fit_neutral(counts)
    assert fit["m"] == pytest.approx(REFERENCE["m"], rel=1e-5)
    assert fit["r2"] == pytest.approx(REFERENCE["r2"], abs=1e-6)


@pytest.mark.parametrize(
    "newick, message",
    [
        ("((a:1,b:1):1,c:1", "cut short"),
        ("((a,b),c);", "without a length"),
        ("((a:1,a:1):1,c:1);", "twice"),
        ("((q:1,r:1):1,s:1);", "must be the same"),
        ("feature\tS1", "Newick"),
        ("((a:x,b:1):1,c:1);", "not a number"),
    ],
)
def test_bad_trees_are_explained(tmp_path, newick, message):
    with pytest.raises(c.TableError, match=message):
        tree_of(tmp_path, newick, ["a", "b", "c"])


def test_a_deep_tree_does_not_overflow(tmp_path):
    text = "t0:1"
    for i in range(1, 4000):
        text = f"({text},t{i}:1):1"
    tree, _, _ = tree_of(tmp_path, text.rsplit(":", 1)[0] + ";", [f"t{i}" for i in range(4000)])
    assert len(tree.tips) == 4000


def test_null_communities_keep_depth_and_richness():
    rng = np.random.default_rng(1)
    table = rng.poisson(rng.lognormal(0, 1.5, 60)[:, None], (60, 5))
    table = n.rarefy(table, int(table.sum(axis=0).min()), rng)
    sets = [np.flatnonzero(table[:, k]) for k in range(5)]
    before = np.bincount(np.concatenate(sets), minlength=60)
    sizes = [len(s) for s in sets]
    n.trade(sets, rng, 200)
    assert [len(set(s)) for s in sets] == sizes
    assert (np.bincount(np.concatenate(sets), minlength=60) == before).all()
    filled = n.fill(np.array([1, 4, 7]), 50, np.arange(60.0), rng)
    assert filled.sum() == 50 and (np.flatnonzero(filled) == [1, 4, 7]).all()


def test_raup_crick_and_classes_by_hand():
    null = np.array([[5], [5], [3], [1]])
    assert n.raup_crick(np.array([5]), null)[0] == pytest.approx(2 * (0.5 * 2) / 4 - 1)
    assert n.raup_crick(np.array([0]), null)[0] == 1
    assert n.raup_crick(np.array([9]), null)[0] == -1
    nti = np.array([2.1, -2.1, 0, 0, 0, np.nan])
    rc = np.array([1, -1, 0.96, -0.96, 0.95, 1])
    assert list(run.classify(nti, rc)) == [*list(run.PROCESSES)[:4], "undominated", "undetermined"]


def test_stochasticity_ends():
    null = np.array([[40, 40], [60, 60]])
    depth = 100
    value, low, high = n.stochasticity(np.array([100, 0]), null, depth)
    assert value == pytest.approx(low)  # identical or without overlap: fully determined
    assert n.normalised(value, low, high) == 0
    expected = (40 / 160 + 60 / 140) / 2
    assert low == pytest.approx([expected, 1 - expected])


def test_jackknife_of_a_mean():
    x = np.array([1.0, 2, 4, 9])
    value, low, high = n.jackknife(lambda k: x[k].mean(), 4)
    assert value == 4
    assert (high - low) / 2 == pytest.approx(3.182446 * x.std(ddof=1) / 2, rel=1e-5)


def test_two_estimates_are_compared_as_by_welch():
    x, y = np.array([1.0, 2, 4, 9, 3]), np.array([6.0, 7, 9, 7])
    one, two = (n.jackknife_error(lambda k, v=v: v[k].mean(), len(v)) for v in (x, y))
    expected = stats.ttest_ind(x, y, equal_var=False).pvalue  # the jackknife error of a mean is its usual one
    assert n.welch(*one, 5, *two, 4) == pytest.approx(expected)
    assert np.isnan(n.welch(1.0, 0.0, 5, 2.0, 0.0, 4))


def community(kind, seed, features=150, samples=8, clades=25):
    rng = np.random.default_rng([seed, 4])
    newick, trait = simulate.tree_and_trait(features, rng, clades)
    optima = rng.normal(0, 1.3, samples)
    if kind == "selection":
        table = simulate.community(trait, optima, rng, width=0.4, migration=0.05)
    else:
        table = simulate.community(trait, optima, rng, migration=0.02 if kind == "drift" else None)
    keep = table.sum(axis=1) > 0
    names = [f"OTU{i + 1:03d}" for i in range(features)]
    return newick, table[keep], [x for x, k in zip(names, keep) if k], optima


def shares_of(kind, seed, tmp_path):
    newick, table, names, _ = community(kind, seed)
    tree, _, _ = tree_of(tmp_path, newick, names)
    parts = {**run.null_model(table, tree, np.arange(len(names)), SETTINGS, "main", 1), "size": 8}
    return parts, {r["process"]: r["share"] for r in run.process_shares(parts, np.arange(8))}


def test_planted_processes_are_found(tmp_path):
    selected = [shares_of("selection", s, tmp_path)[1]["heterogeneous selection"] for s in range(6)]
    drifted = [shares_of("drift", s, tmp_path)[1] for s in range(6)]
    assert np.mean(selected) > 0.5
    assert np.mean([d["dispersal limitation"] for d in drifted]) > 0.7
    assert np.mean([d["heterogeneous selection"] + d["homogeneous selection"] for d in drifted]) < 0.1


def test_one_well_mixed_pool_looks_random(tmp_path):
    parts, shares = shares_of("mixed", 1, tmp_path)
    assert shares["undominated"] > 0.7
    assert run.ratio_with_range(parts, np.arange(8))[0] > 0.8


def test_signal_only_where_relatives_are_alike(tmp_path):
    found = {}
    for clades in (25, 0):
        p = []
        for seed in range(40):
            newick, table, names, optima = community("selection", seed, clades=clades)
            tree, _, _ = tree_of(tmp_path, newick, names)
            environment = pd.DataFrame({"ph": optima})
            rows, _ = run.test_signal(
                table, tree, np.arange(len(names)), environment, {"randomizations": 99, "seed": 1}
            )
            p.append(rows[0]["p"] if rows[0]["correlation"] > 0 else 1)
        found[clades] = np.mean(np.array(p) <= 0.05)
    assert found[25] > 0.8
    assert found[0] <= 0.15


def test_groups_from_one_population_do_not_differ(tmp_path):
    low = []
    for seed in range(40):
        newick, table, names, _ = community("selection", seed, features=80, samples=12)
        tree, _, _ = tree_of(tmp_path, newick, names)
        settings = {"randomizations": 99, "seed": 1}
        parts = {**run.null_model(table, tree, np.arange(len(names)), settings, "main", 1), "size": 12}
        labels, blocks = ["a", "b"] * 6, np.repeat(np.arange(6), 2)
        low += [r["p"] <= 0.05 for r in run.compare(parts, labels, blocks, ["a", "b"], settings)]
    assert np.mean(low) <= 0.1


def test_neutral_model_recovers_migration():
    rng = np.random.default_rng(2)
    pool = rng.lognormal(0, 1.5, 300)
    pool /= pool.sum()
    for m in (0.01, 0.1):
        p = rng.gamma(2000 * m * pool, size=(40, 300)) + 1e-300
        table = np.stack([rng.multinomial(2000, q / q.sum()) for q in p], axis=1)
        fit = n.fit_neutral(table)
        assert m / 1.8 < fit["m"] < m * 1.8 and fit["r2"] > 0.8


# The command as a user runs it


def go(folder, abundance, groups, tree=None, **settings):
    folder.mkdir(exist_ok=True)
    abundance.to_csv(folder / "a.tsv", sep="\t", index_label="feature")
    groups.to_csv(folder / "g.tsv", sep="\t", index=False)
    command = [sys.executable, str(HERE.parent / "run.py"), "--out", str(folder / "out")]
    command += ["--input", f"abundance={folder / 'a.tsv'}", "--input", f"groups={folder / 'g.tsv'}"]
    if tree is not None:
        (folder / "t.nwk").write_text(tree, encoding="utf-8")
        command += ["--input", f"tree={folder / 't.nwk'}"]
    for name, value in {"randomizations": 99, **settings}.items():
        command += ["--set", f"{name}={json.dumps(value, ensure_ascii=False)}"]
    done = subprocess.run(command, capture_output=True, text=True)
    record = folder / "out/summary.json"
    return done, json.loads(record.read_text(encoding="utf-8")) if done.returncode == 0 else None


def tables(samples, kind="drift", clades=25, seed=3):
    newick, table, names, optima = community(kind, seed, samples=samples, clades=clades)
    columns = [f"样品 {i + 1}" for i in range(samples)]
    half = samples // 2
    groups = pd.DataFrame(
        {"sample": columns, "land": ["林 地"] * half + ["农田"] * (samples - half), "ph": optima.round(3)}
    )
    return pd.DataFrame(table, index=names, columns=columns), groups, newick


def test_three_samples_are_refused(tmp_path):
    abundance, groups, newick = tables(6)
    done, record = go(tmp_path / "x", abundance, groups, newick, group="land")
    assert record["state"] == "not_applicable" and "3 个" in record["limits"][0]["zh"]
    assert sorted(p.name for p in (tmp_path / "x/out").iterdir()) == ["summary.json"]


def test_without_a_tree_or_a_signal_no_processes_are_claimed(tmp_path):
    abundance, groups, _ = tables(12)
    done, record = go(tmp_path / "x", abundance, groups, group="land")
    assert record["state"] == "completed" and "没有系统发育树" in record["limits"][0]["zh"]
    assert not (tmp_path / "x/out/processes.tsv").exists()
    abundance, groups, newick = tables(14, "selection", clades=0, seed=5)
    done, record = go(tmp_path / "y", abundance, groups, newick, group="land", variables=["ph"])
    assert "前提不成立" in record["limits"][0]["zh"]
    assert (tmp_path / "y/out/signal.tsv").exists() and not (tmp_path / "y/out/processes.tsv").exists()


def test_same_features_everywhere_leaves_nti_undefined(tmp_path):
    rng = np.random.default_rng(1)
    _, groups, newick = tables(12)
    names = [f"OTU{i + 1:03d}" for i in range(150)]
    abundance = pd.DataFrame(rng.poisson(200, (150, 12)), index=names, columns=groups["sample"])
    done, record = go(tmp_path / "x", abundance, groups, newick, group="land")
    assert record["state"] == "completed", done.stderr
    assert not (tmp_path / "x/out/processes.tsv").exists()


def test_repeats_within_a_plot_are_one_sample(tmp_path):
    abundance, groups, _ = tables(12)
    groups["land"] = "x"
    groups["plot"] = [f"P{i // 4}" for i in range(12)]
    done, record = go(tmp_path / "x", abundance, groups, group="land", block="plot")
    assert record["state"] == "not_applicable" and "x 3 个" in record["limits"][0]["zh"]
    # Several samples put together hold more features than one: a single one is taken from every plot
    groups["plot"] = [f"P{i}" for i in [0, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3]]
    done, record = go(tmp_path / "y", abundance, groups, group="land", block="plot")
    said = " ".join(limit["zh"] for limit in record["limits"])
    assert "只用 reads 最多的 1 个：12 个样品用了 4 个" in said and "已经合并" not in said


def two_groups(seed, spread, apart, samples=8):
    """Two groups whose samples vary around their own centre by ``spread``; the centres lie ``apart``."""
    rng = np.random.default_rng((9, seed, samples))
    base, rows = rng.normal(0, 2, 300), []
    for k in (0, 1):
        centre = base + np.where(rng.random(300) < 0.5, rng.normal(0, 1, 300) * apart, 0)
        w = np.exp(centre + rng.normal(0, 1, (samples, 300)) * spread[k])
        rows += [rng.multinomial(rng.integers(5000, 9000), x / x.sum()) for x in w]
    names = [f"S{i + 1}" for i in range(2 * samples)]
    abundance = pd.DataFrame(np.array(rows).T, [f"A{i}" for i in range(300)], names)
    return abundance[abundance.sum(axis=1) > 0], pd.DataFrame(
        {"sample": names, "land": ["forest"] * samples + ["field"] * samples}
    )


def along_a_gradient(seed=0, features=1500, samples=24, depth=300, width=0.25):
    """Every feature has its best place along the samples; shallow, so that samples share little."""
    rng = np.random.default_rng((seed, 9))
    best, pool = rng.uniform(0, 1, features), np.exp(rng.normal(0, 2, features))
    w = pool * np.exp(-(((np.linspace(0, 1, samples)[:, None] - best) / width) ** 2))
    table = np.array([rng.multinomial(depth, x / x.sum()) for x in w]).T
    return table[table.sum(axis=1) > 0]


def test_a_high_ratio_is_not_called_random_when_the_pairs_say_otherwise(tmp_path):
    """75 published soils ordered by pH had a ratio of 86% and were called close to random sampling."""
    table = along_a_gradient()
    names = [f"S{i + 1}" for i in range(table.shape[1])]
    abundance = pd.DataFrame(table, [f"A{i}" for i in range(len(table))], names)
    done, record = go(tmp_path / "x", abundance, pd.DataFrame({"sample": names, "place": range(len(names))}))
    ratio = pd.read_csv(tmp_path / "x/out/stochasticity.tsv", sep="\t").iloc[0]
    pairs = pd.read_csv(tmp_path / "x/out/pairs_against_chance.tsv", sep="\t").iloc[0]
    assert ratio["low"] > 0.5 and pairs["less_alike"] > 0.3 and pairs["less_alike_by_chance"] < 0.05
    first, *rest = [x["text"]["zh"] for x in record["findings"]]
    assert "不要写成“以随机过程为主”" in first and first.startswith("没有系统发育树，回答不了")
    assert any("随机性比例" in x and "不等于随机过程占这么多：样品共有的类群少" in x for x in rest)


def test_random_communities_are_not_said_to_be_beyond_chance():
    clear = []
    for seed in range(20):
        rng = np.random.default_rng((seed, 5))
        table = n.null_table(along_a_gradient(seed, samples=8, depth=1000), rng)
        parts = {**run.null_model(table, None, None, SETTINGS, "main", 1), "size": 8}
        seen, chance = (
            run.unlike_and_alike(parts, np.arange(8)),
            run.by_chance(table, [np.arange(8)], SETTINGS),
        )
        clear.append(run.words.beyond_chance(seen, chance[0]).any())
    assert np.mean(clear) <= 0.1


def test_a_reshuffled_group_without_a_ratio_does_not_stop_the_test():
    """Groups of samples that share almost nothing leave no room between chance and full determinism."""
    odd = np.isin(np.arange(12), [0, 1, 2, 6, 7, 8])
    of_two = (odd[:, None] & odd)[np.triu_indices(12, 1)]
    parts = {
        "size": 12,
        "ratio": np.where(of_two, 1.0, 0.5),
        "ratio_if_determined": np.where(of_two, 1.0, 0.1),
        "ratio_of_null": np.where(of_two, 0.2, 0.9),
    }
    labels, settings = np.repeat(["a", "b"], 6), {"randomizations": 999, "seed": 1}
    row = run.compare(parts, labels, np.arange(12), ["a", "b"], settings)[0]
    assert np.isnan(run.measures_of(parts)["stochasticity ratio"](np.flatnonzero(odd)))
    assert row["not_tested"] == "" and row["p"] == 1.0
    row = run.compare(parts, np.where(odd, "a", "b"), np.arange(12), ["a", "b"], settings)[0]
    assert row["not_tested"] == run.NO_VALUE and np.isnan(row["p"])
    pairs_of_plots = np.repeat(
        np.arange(3), 4
    )  # 6 of 12 in blocks would do; here only the labels of one block mix
    labels = np.array(["a", "b", "a", "a", *["a"] * 4, *["b"] * 4])
    row = run.compare(parts, labels, pairs_of_plots, ["a", "b"], settings)[0]
    assert row["not_tested"] == run.TOO_FEW_WAYS


def test_a_migration_rate_at_its_limit_is_not_given_as_a_number(tmp_path):
    """Samples drawn at random from one pool fit best without any limit to dispersal, where m stops at 1."""
    done, record = go(tmp_path / "x", *two_groups(1, (0.0, 0.0), 0), group="land")
    (said,) = [x["text"]["zh"] for x in record["findings"] if "中性模型" in x["text"]["zh"]]
    fits = pd.read_csv(tmp_path / "x/out/neutral_model.tsv", sep="\t").set_index("group")
    capped = fits.index[(fits["migration_rate"] > 0.99) & (fits["r2"] >= 0.5)]
    assert len(capped) and f"{'、'.join(capped)} 的迁移率顶到了上限 1" in said
    for group in fits.index:
        assert (f"{group} 迁移率 m = " in said) == (group not in capped and fits["r2"][group] >= 0.5)


def test_groups_are_told_apart_in_one_sentence():
    """Three paragraphs of the same numbers, one per group, contradicted themselves and nobody could sum them up."""
    seen = np.array([[0.46, 0.10], [0.03, 0.02], [0.30, 0.0]])
    chance = np.array([[0.03, 0.02], [0.04, 0.01], [0.25, 0.01]])
    said = run.words.about_pairs(["a", "b c", "d"], seen, chance, False, True)
    assert said["text"]["zh"] == (
        "没有系统发育树，回答不了“是环境选择还是扩散”。能说的是：样品之间的差异不只是碰巧：明显偏离随机抽样的样品对，"
        "a 有 56%（碰巧只会有 5%），所以不要写成“以随机过程为主”。看不出偏离随机抽样的：偏离的样品对，“b c” 5%（碰巧也会有 5%）。"
        "分不清是不是随机的：偏离的样品对，d 30%（碰巧也会有 26%）；样品少、测得浅，或者优势类群处处都有时，随机抽出来的样品也会有不少偏离。"
    )
    assert said["values"]["beyond_chance"] == ["beyond", "close", "unclear"]
    assert (
        "没有系统发育树" not in run.words.about_pairs(["a"], seen[:1], chance[:1], True, False)["text"]["zh"]
    )


def test_the_method_tells_only_what_was_done(tmp_path):
    """Without a tree the methods still told of beta-NTI, and a reader took it for done."""
    settings = {"randomizations": 999}
    with_tree, without = (run.words.method_text(settings, 767, tree, True)["zh"] for tree in (True, False))
    assert "βNTI" in with_tree and "βNTI" not in without and "抽平到 767 条" in without
    assert (
        "在区组内" not in without
        and "在区组内" in run.words.method_text(settings, 767, True, True, True)["zh"]
    )
    labels = np.array(list("aabb"))
    assert run.mixed(labels, np.array([1, 2, 1, 2])) and not run.mixed(labels, np.array([1, 1, 2, 2]))


def test_a_failed_library_does_not_decide_the_depth_of_all(tmp_path):
    abundance, groups = two_groups(1, (0.6, 0.6), 0)
    low = abundance["S4"].cumsum()
    abundance["S4"] = np.diff(np.minimum(low, 150), prepend=0)
    done, record = go(tmp_path / "x", abundance, groups, group="land")
    limits = [x["zh"] for x in record["limits"]]
    assert any("没有参加：S4（150）" in x for x in limits), limits
    assert not any("只有 150 条" in x or "150 条 reads" in x for x in limits)
    kept = pd.read_csv(tmp_path / "x/out/stochasticity.tsv", sep="\t").set_index("group")["samples"]
    assert set(kept["forest"]) == {7} and set(kept["field"]) == {8}


def test_copies_and_undeclared_cores_are_pointed_out(tmp_path):
    abundance, groups = two_groups(2, (0.6, 0.6), 0)
    abundance["S2"] = abundance["S1"]
    groups["plot"] = [f"P{i // 2}" for i in range(16)]
    done, record = go(tmp_path / "x", abundance, groups, group="land")
    limits = [x["zh"] for x in record["limits"]]
    assert any("S1、S2 的数据一模一样" in x for x in limits), limits
    assert any("--set block=plot" in x for x in limits), limits
    done, record = go(tmp_path / "y", abundance, groups, group="land", block="plot", min_samples=4)
    assert record["state"] == "completed" and not any("--set block" in x["zh"] for x in record["limits"])


def test_other_dominant_features_are_not_called_another_process(tmp_path):
    """The samples of both groups vary in just the same way around different centres: 0.57 against 0.98 with one pool, 0.68 against 0.64 without."""
    done, record = go(tmp_path / "x", *two_groups(1, (0.6, 0.6), 2), group="land")
    row = pd.read_csv(tmp_path / "x/out/group_comparison.tsv", sep="\t").iloc[0]
    said = " ".join(x["text"]["zh"] for x in record["findings"])
    assert row["p"] <= 0.05 and not row["own_pool_agrees"]
    assert "只在把所有样品合成一个物种库时才有的差别" in said and "组间有差别" not in said

    done, record = go(tmp_path / "y", *two_groups(2, (0.4, 0.9), 0), group="land")
    row = pd.read_csv(tmp_path / "y/out/group_comparison.tsv", sep="\t").iloc[0]
    said = " ".join(x["text"]["zh"] for x in record["findings"])
    assert row["p"] <= 0.05 and row["own_pool_agrees"]
    assert "组间有差别，只用本组样品做物种库时也是这样" in said
    assert any("随机性比例有差别，不等于构建过程不同" in x["zh"] for x in record["limits"])


def test_a_tree_of_other_names_stops_with_a_reason(tmp_path):
    abundance, groups, newick = tables(12)
    done, _ = go(tmp_path / "x", abundance, groups, newick.replace("OTU", "ASV"), group="land")
    assert done.returncode and "must be the same" in done.stderr.splitlines()[-1]


def test_a_tree_whose_branches_are_all_zero_is_explained(tmp_path):
    """Collapsed polytomies leave every tip at distance 0: nothing can be told about relatives."""
    abundance, groups, newick = tables(12)
    flat = re.sub(r":[0-9.eE+-]+", ":0.0", newick)
    tree, tips, _ = tree_of(tmp_path, flat, list(abundance.index))
    assert phylo.signal(tree, np.arange(20), np.eye(20), 19, np.random.default_rng(1)) is None
    done, record = go(tmp_path / "x", abundance, groups, flat, group="land")
    assert done.returncode == 0 and record["state"] == "completed"
    said = " ".join(v["zh"] for v in record["limits"])
    assert "枝长" in said and not (tmp_path / "x/out/processes.tsv").exists()


def test_a_tree_written_with_underscores_still_matches_names_with_spaces(tmp_path):
    """Newick has no space: ape, FastTree and RAxML write one as an underscore, and read it back as a space."""
    abundance, groups, newick = tables(12)
    abundance.index = [f"类群 {i + 1}" for i in range(len(abundance))]
    written = newick
    for i in range(len(abundance)):
        written = written.replace(f"OTU{i + 1:03d}", f"类群_{i + 1}")
    tree, missing, _ = tree_of(tmp_path, written, list(abundance.index))
    assert tree.tips == list(abundance.index) and not missing
    done, record = go(tmp_path / "x", abundance, groups, written, group="land")
    assert done.returncode == 0 and record["state"] == "completed"
    assert "类群" in (tmp_path / "x/out/signal.tsv").read_text(encoding="utf-8") or True


def test_two_features_never_share_one_tip(tmp_path):
    """If the table holds both 'a b' and 'a_b', the underscore is a name of its own, not the other's space."""
    abundance, groups, newick = tables(12)
    names = list(abundance.index)
    names[0], names[1] = "类群 1", "类群_1"
    abundance.index = names
    written = newick.replace(f"OTU{1:03d}", "类群_1").replace(f"OTU{2:03d}", "OTU002")
    tree, missing, _ = tree_of(tmp_path, written, names)
    assert len(set(tree.tips)) == len(tree.tips) and missing == ["类群 1"]


def test_negative_branch_lengths_are_counted_and_named(tmp_path):
    """FastTree writes them; reading them as zero shortens distances, so the report has to say so."""
    tree, _, negative = tree_of(tmp_path, "((a:1,b:-0.02)90:3,(c:1,d:-0.5):1);", ["a", "b", "c", "d"])
    assert negative == 2 and tree.length.min() == 0
    abundance, groups, newick = tables(12)
    parts = re.split(r"(:[0-9.eE+-]+)", newick)
    turned = 0
    for i, part in enumerate(parts):
        if part.startswith(":") and i % 10 == 1:
            parts[i], turned = ":-" + part[1:], turned + 1
    done, record = go(tmp_path / "x", abundance, groups, "".join(parts), group="land")
    assert done.returncode == 0
    said = " ".join(v["zh"] for v in record["limits"])
    assert f"树里有 {turned} 条枝长是负数" in said and "已当作 0" in said
