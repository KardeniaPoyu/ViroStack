"""IndVal by hand and against indicspecies; planted indicators are found, random ones are not."""

import importlib.util
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from community import design

HERE = Path(__file__).parent


def load(path):
    spec = importlib.util.spec_from_file_location(f"indicator_{path.stem}", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


run, benchmark = load(HERE.parent / "run.py"), load(HERE / "benchmark.py")


def zh(record, part="limits"):
    return " ".join((item["text"] if part == "findings" else item)["zh"] for item in record[part])


def test_indval_by_hand():
    # Group a: 4 and 8, mean 6; group b: 0, 2, 4, mean 2. A = 6/8, B = 2/2 for a; A = 2/8, B = 2/3 for b.
    a, b, value = run.indval(np.array([[6.0, 2]]), np.array([[2.0, 2]]), np.array([2, 3]), np.eye(2))
    assert np.allclose(a, [[0.75, 0.25]]) and np.allclose(b, [[1, 2 / 3]])
    assert np.allclose(value, [[np.sqrt(0.75), np.sqrt(1 / 6)]])
    share = pd.DataFrame([[4.0, 8, 0, 2, 4]], columns=list("vwxyz"))
    every = design.Relabelings(pd.Series(list("aabbb"), share.columns))
    for standardise in (True, False):
        row = run.indicators(share, share > 0, every, True, standardise).iloc[0]
        assert row["indicates"] == "a" and np.allclose(row["indval"], np.sqrt(0.75))
    # All ten ways to choose the two samples of a, by hand: IndVal of a, then of b
    first, second = [], []
    for k in itertools.combinations(range(5), 2):
        x, inside = share.to_numpy()[0], np.isin(range(5), k)
        a, b = x[inside].mean(), x[~inside].mean()
        first.append(np.sqrt(a / (a + b) * (x[inside] > 0).mean()))
        second.append(np.sqrt(b / (a + b) * (x[~inside] > 0).mean()))
    z = np.array([(v - np.mean(v)) / np.std(v) for v in (first, second)])
    row = run.indicators(share, share > 0, every, True).iloc[0]
    assert row["above_chance_sd"] == pytest.approx(z[0][0])
    assert row["p"] == np.mean(z.max(axis=0) >= z[0][0] - 1e-9)


def test_same_numbers_as_indicspecies():
    table = pd.read_csv(HERE / "reference_table.tsv", sep="\t", index_col=0).astype(float)
    expected = pd.read_csv(HERE / "reference.tsv", sep="\t", index_col=0)
    labels = pd.Series(["a"] * 5 + ["b"] * 6 + ["c"] * 7, table.columns)
    result = run.indicators(table, table > 0, design.Relabelings(labels), True, standardise=False)
    result = result.set_index("feature").loc[expected.index]
    assert list(result["indicates"]) == list(expected["indicates"])
    assert np.allclose(result["indval"], expected["indval"], atol=1e-6)
    assert np.allclose(result["p"], expected["p"], atol=0.02)  # both are drawn from 9999 permutations


def test_indicators_of_one_group_are_not_drowned_by_the_others():
    """Taking the largest IndVal as it is, four groups of eight samples showed none of the taxa that one group has
    six times as much of, and a fourth group of three samples hid 66 indicators in 88 published soils."""
    for sizes in ((8, 8, 8, 8), (14, 16, 18, 3)):
        counts, labels, truth = benchmark.simulated(sizes, "six times as much", 1)
        kept = counts[(counts > 0).sum(axis=1) >= 5]
        found = {}
        for standardise in (True, False):
            every = design.Relabelings(labels, limit=1999)
            result = run.indicators(kept / 15, kept > 0, every, True, standardise)
            found[standardise] = result.loc[result["q"] <= 0.05, "feature"]
        assert sum(bool(truth[f]) for f in found[True]) >= 15 > 2 * len(found[False])
        assert sum(not truth[f] for f in found[True]) <= 4


def test_ties_between_equal_groups_are_not_decided_by_luck():
    """12870 ways to form two groups of eight, 1999 drawn: with a mean and deviation of its own for each group,
    half of the taxa seen in one group only got half the p value, and 9 instead of 4 passed as indicators."""
    counts, labels, _ = benchmark.simulated((8, 8), "only in one group", 1)
    kept = counts[(counts > 0).sum(axis=1) >= 3]
    every = design.Relabelings(labels, limit=1999)
    ways = [run.indicators(kept / 15, kept > 0, every, True, standardise) for standardise in (True, False)]
    assert ways[0]["p"].equals(ways[1]["p"]) and ways[0]["indicates"].equals(ways[1]["indicates"])


def test_combinations_stop_before_there_are_too_many():
    for count, combine, number, largest in (
        (4, True, 14, 3),
        (4, False, 4, 1),
        (10, True, 175, 3),
        (2, True, 2, 1),
    ):
        sets, member = run.group_sets(count, combine)
        assert len(sets) == len(member) == number <= run.MOST_SETS and max(map(len, sets)) == largest
        assert (member.sum(axis=1) == [len(s) for s in sets]).all()


def go(folder, counts, groups, taxonomy=None, **settings):
    """The record, the indicators and the core taxa of a run from files."""
    counts.to_csv(folder / "a.tsv", sep="\t", index_label="feature")
    groups.to_csv(folder / "g.tsv", sep="\t", index_label="sample")
    argv = ["--input", f"abundance={folder / 'a.tsv'}", "--input", f"groups={folder / 'g.tsv'}"]
    if taxonomy is not None:
        taxonomy.to_csv(folder / "t.tsv", sep="\t", index_label="feature")
        argv += ["--input", f"taxonomy={folder / 't.tsv'}"]
    for name, value in ({"permutations": 999} | settings).items():
        argv += ["--set", f"{name}={value}"]
    run.main([*argv, "--out", str(folder / "o")])
    tables = [
        pd.read_csv(folder / f"o/{t}.tsv", sep="\t").set_index("feature") for t in ("indicators", "core_taxa")
    ]
    return json.loads((folder / "o/summary.json").read_text()), *tables


def alike(rng, depths, taxa=1000):
    """Samples of one kind of community, most of its taxa rare."""
    weight = np.exp(rng.normal(0, 2.2, taxa) + rng.normal(0, 0.8, (len(depths), taxa)))
    weight /= weight.sum(axis=1, keepdims=True)
    reads = np.array([rng.multinomial(d, w) for d, w in zip(depths, weight)]).T
    return pd.DataFrame(reads, [f"f{i}" for i in range(taxa)], [f"s{i}" for i in range(len(depths))])


def planted(units, seed=1):
    rng = np.random.default_rng(seed)
    names = [f"样 {i}" for i in range(2 * units)]
    counts = pd.DataFrame(rng.poisson(20, (30, 2 * units)), columns=names, index=[f"f{i}" for i in range(30)])
    counts.iloc[0, units:] = 0
    counts.iloc[1, :units] = 0
    counts.iloc[2, units:] = 60  # three times as much, but everywhere: different, hardly an indicator
    return counts, pd.DataFrame({"group": ["林 地"] * units + ["农田"] * units}, index=names)


def test_planted_indicators_are_found_from_files(tmp_path):
    _, table, core = go(tmp_path, *planted(8))
    assert table.loc["f0", "indicates"] == "林 地" and table.loc["f1", "indicates"] == "农田"
    assert (table.loc[["f0", "f1"], "status"] == "indicator").all()
    assert table.loc["f2", "indval"] < 0.9 < table.loc["f0", "indval"]
    assert not core.loc["f0", "core"] and core.loc["f0", "core_林 地"] and core.loc["f5", "core"]


def test_a_group_sequenced_deeper_does_not_get_indicators_for_that(tmp_path):
    """Expected detection, shares of all reads and a filter on the raw table each let depth in: with them the
    twentyfold difference gave false indicators in most tables, on average more than five."""
    false = []
    for i in range(6):
        counts = alike(np.random.default_rng((1, i)), [1500] * 8 + [30000] * 8)
        groups = pd.DataFrame({"group": ["a"] * 8 + ["b"] * 8}, index=counts.columns)
        record, table, _ = go(tmp_path, counts, groups)
        false.append((table["status"] == "indicator").sum())
    assert sum(n > 0 for n in false) <= 1 and "随机抽出 1,500 条 reads" in zh(record)


def test_p_values_are_even_without_a_difference():
    p = []
    for i in range(40):
        counts = alike(np.random.default_rng((2, i)), [2000] * 12, 60)
        counts = counts[(counts > 0).sum(axis=1) >= 3]
        labels = pd.Series(["a"] * 6 + ["b"] * 6, counts.columns)
        p += list(run.indicators(counts, counts > 0, design.Relabelings(labels, limit=199), True)["p"])
    # Taxa of one table are not independent; some 2000 of them over 40 tables give about 1.5 points of noise.
    assert 0.02 < np.mean(np.array(p) <= 0.05) < 0.075


@pytest.mark.parametrize(
    ("units", "why"), [(2, "3 个独立样品的组不到两个"), (3, "每组再加 1 个独立样品才够")]
)
def test_too_few_samples_give_no_indicators_but_say_why(tmp_path, units, why):
    record, table, core = go(tmp_path, *planted(units))
    assert record["limits"][0]["zh"].startswith("没有做指示类群") and why in record["limits"][0]["zh"]
    assert set(table["status"]) == {"not_tested"} and core["core"].any()


def test_the_smallest_p_value_is_only_told_when_nothing_was_found(tmp_path):
    """Next to 41 indicators a real data set was told 'p 值最小只能到 0.000 ... 所以没找到时，很可能是样品不够'."""
    record, table, _ = go(tmp_path, *planted(8), permutations=999)
    assert (table["status"] == "indicator").any() and "最小只能到" not in zh(record)
    counts = alike(np.random.default_rng(7), [2000] * 16, 300)
    groups = pd.DataFrame({"group": ["a"] * 8 + ["b"] * 8}, index=counts.columns)
    record, table, _ = go(tmp_path, counts, groups, permutations=999)
    assert not (table["status"] == "indicator").any()
    assert "只随机打乱了 999 次" in zh(record) and "--set permutations=" in zh(record)
    record, _, _ = go(tmp_path, counts.iloc[:, 4:12], groups.iloc[4:12], permutations=999)
    assert "独立样品少，单个类群的 p 值最小只能到 0.029" in zh(record) and "样品不够" in zh(record)


def test_a_small_group_does_not_keep_the_others_from_being_tested(tmp_path):
    counts, groups = planted(8)
    groups.iloc[:6, 0] = "草地"
    record, table, _ = go(tmp_path, counts, groups)
    assert "没有参加指示类群的检验：“林 地”（2 个）" in zh(record)
    assert table.loc["f1", "indicates"] == "农田" and table.loc["f1", "status"] == "indicator"


def test_repeats_in_a_plot_are_one_unit(tmp_path):
    counts, groups = planted(6)
    groups["plot"] = [f"p{i // 3}" for i in range(12)]  # three cores in each of four plots, two per group
    for name in ("block", "unit"):
        record, table, _ = go(tmp_path, counts, groups, **{name: "plot"})
        assert "12 个样品合并成 4 个" in zh(record) and "不到两个" in record["limits"][0]["zh"]
    # Three cores of every group in every plot: one unit each, and labels move within the plot only.
    counts, groups = planted(18)
    groups["plot"] = [f"p{i // 3 % 6}" for i in range(36)]
    record, table, _ = go(tmp_path, counts, groups, block="plot")
    assert (
        "36 个样品合并成 12 个" in zh(record)
        and "全部 64 种分组方法（只在 plot 内）" in record["method"]["zh"]
    )
    assert table["p"].min() == pytest.approx(2 / 64)


def test_one_sample_entered_twice_counts_once(tmp_path):
    counts, groups = planted(8)
    twice = pd.concat([counts, counts.add_suffix(" 副本")], axis=1)
    record, table, _ = go(tmp_path, twice, pd.concat([groups, groups.set_axis(twice.columns[16:])]))
    _, once, _ = go(tmp_path, counts, groups)
    assert "同一份数据重复录入" in zh(record)
    assert table["p"].equals(once["p"])


def test_a_failed_library_does_not_set_the_depth(tmp_path):
    counts, groups = planted(8)
    counts.iloc[:, 0] = [1] * 20 + [0] * 10
    record, _, core = go(tmp_path, counts, groups)
    assert "“样 0”（20）" in zh(record) and "建库失败" in zh(record)
    assert core["core"].sum() > 20  # cut to 20 reads, no taxon would be left in most samples


def test_the_figure_shows_every_group_and_not_mostly_the_smallest():
    """By IndVal alone a group of three samples took the figure, and another group's only indicator was not drawn."""
    rows = [("three", 0.95 - i / 1000, 3 - i / 100) for i in range(40)]
    rows += [("many", 0.7 - i / 1000, 9 - i / 100) for i in range(40)] + [("one", 0.6, 4.0)]
    rows += [("three + one", 0.7, 2.0)] * 3
    found = pd.DataFrame(rows, columns=["indicates", "indval", "above_chance_sd"])
    found["feature"] = [f"f{i:03}" for i in range(len(found))]
    drawn = run.strongest(found, ["one", "many", "three"], 30)
    counts = drawn["indicates"].value_counts().to_dict()
    assert counts == {"one": 1, "many": 13, "three": 13, "three + one": 3}
    assert list(dict.fromkeys(drawn["indicates"])) == ["one", "many", "three", "three + one"]
    assert list(drawn["feature"][:3]) == ["f080", "f040", "f041"]  # within a group the furthest above chance


def test_what_three_samples_indicate_is_called_a_hint(tmp_path):
    """ "Present in 100% of the samples" was three of three, and named first as the strongest of all."""
    counts = alike(np.random.default_rng(4), [4000] * 23, 120)
    where = {"few": range(3), "a": range(3, 13), "b": range(13, 23)}
    for k, name in enumerate(where):
        for i in range(4):  # taxa of one group only
            counts.iloc[4 * k + i] = 0
            counts.iloc[4 * k + i, list(where[name])] = 60 if name == "few" else 40
    groups = pd.DataFrame({"group": ["few"] * 3 + ["a"] * 10 + ["b"] * 10}, index=counts.columns)
    ranks = pd.DataFrame({"phylum": "Acidobacteria", "genus": "Gp1", "species": "x"}, index=counts.index)
    record, table, _ = go(tmp_path, counts, groups, taxonomy=ranks)
    best = record["findings"][0]
    assert set(table["indicates"][:4]) == {"few"} and best["values"]["indicates"] in ("a", "b")
    named = f"{best['values']['feature']}（Acidobacteria 门 Gp1 x）"
    assert named in best["text"]["zh"] and "这里 10 个样品里有 10 个测到了它" in best["text"]["zh"]
    assert record["limits"][0]["zh"].startswith("few 只有 3 个独立样品，它的指示类群只能当线索")
    # Groups of unequal size are not to be compared by the number of core taxa
    assert "各组的核心类群个数不能直接比" in zh(record)


def test_a_column_that_looks_like_repeated_sampling_is_named(tmp_path):
    """Nobody wrote block=plot: the plot column is still in the table, and the samples are not independent."""
    counts, groups = planted(6)
    groups["plot"] = [f"p{i // 3}" for i in range(12)]
    groups["depth_cm"] = [f"d{i}" for i in range(12)]  # a column without repeats says nothing
    told = zh(go(tmp_path, counts, groups)[0])
    assert "plot 列里" in told and "--set unit=plot" in told and "depth_cm" not in told
    assert "plot 列里" not in zh(go(tmp_path, counts, groups, unit="plot")[0])


def test_ten_groups_finish_and_can_be_read(tmp_path):
    counts = alike(np.random.default_rng(3), [3000] * 30, 200)
    for i in range(12):  # each of these is found in three groups only
        away = [k for k in range(30) if k // 3 not in (i % 10, (i + 3) % 10, (i + 5) % 10)]
        counts.iloc[i] = 200
        counts.iloc[i, away] = 0
    groups = pd.DataFrame({"group": [f"g{i // 3}" for i in range(30)]}, index=counts.columns)
    record, table, _ = go(tmp_path, counts, groups)
    assert "只考虑了最多 3 个组共同的指示类群" in zh(record)
    assert (table["status"][:12] == "indicator").all() and table["indicates"].iloc[0] == "g0 + g3 + g5"
    assert "几个组共同的" in zh(record, "findings") and len(record["findings"][0]["text"]["zh"]) < 200
