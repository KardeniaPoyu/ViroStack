"""Which samples are independent, and what a design can and cannot show."""

import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import community as c  # noqa: E402
from community import design  # noqa: E402


def series(text):
    return pd.Series(list(text), index=[f"S{i}" for i in range(len(text))])


def table(**columns):
    size = len(next(iter(columns.values())))
    return pd.DataFrame(
        {k: list(v) for k, v in columns.items()}, index=[f"S{i}" for i in range(size)], dtype=str
    )


def test_samples_of_one_plot_are_added_up():
    abundance = pd.DataFrame(
        [[1.0, 2, 3, 4], [0, 5, 0, 1]], index=["f1", "f2"], columns=["S0", "S1", "S2", "S3"]
    )
    groups = table(use=["a", "a", "b", "b"], plot=["x", "x", "y", "z"], ph=["5", "7", "6", "NA"])
    merged, rows = design.merge_replicates(abundance, groups, "plot", ["use"])
    assert list(merged.columns) == ["x", "y", "z"] and merged.loc["f1"].tolist() == [3, 3, 4]
    assert rows.loc["x", "use"] == "a" and float(rows.loc["x", "ph"]) == 6 and rows.loc["z", "ph"] == "NA"
    shares, _ = design.merge_replicates(abundance, groups, "plot", ["use"], counts=False)
    assert shares.loc["f2", "x"] == 2.5


def test_a_plot_name_used_in_two_groups_is_refused_not_merged():
    groups = table(use="aabb", plot="xyxy")
    with pytest.raises(c.TableError, match="'x' has samples of more than one use"):
        design.merge_replicates(pd.DataFrame(np.ones((1, 4)), columns=groups.index), groups, "plot", ["use"])


@pytest.mark.parametrize(
    "block, kind", [("xyxy", "crossed"), ("xxyy", "nested"), ("wxyz", "none"), ("xyzx", "crossed")]
)
def test_kind_of_block(block, kind):
    assert design.block_kind(series("aabb"), series(block)) == kind


def test_a_block_that_names_plots_becomes_the_statistical_unit():
    groups = table(use="aaaabbbb", plot="wwxxyyzz")
    abundance = pd.DataFrame(np.arange(16.0).reshape(2, 8) + 1, columns=groups.index)
    data = design.independent_samples(abundance, groups, "use", block="plot")
    assert data.block is None and list(data.labels) == ["a", "a", "b", "b"]
    assert "合并成 4 个" in data.notes[1]["zh"] and {n["about"] for n in data.notes} == {"samples"}
    # Without being told, the module at least says that the samples may be repeats.
    data = design.independent_samples(abundance, groups, "use")
    assert data.abundance.shape[1] == 8 and "--set unit=plot" in data.notes[0]["en"]


def test_samples_of_one_group_in_one_block_can_be_made_one():
    groups = table(use="aabbab", site="xxxyyy")
    abundance = pd.DataFrame([[1, 2, 3, 4, 5, 6]] * 2, columns=groups.index)
    data = design.independent_samples(abundance, groups, "use", block="site")
    assert data.abundance.shape[1] == 6 and data.block is not None
    data = design.one_per_block(data, "use", "site")
    # x: a a, b; y: b b, a: a single one of each, that with the most reads
    assert list(data.abundance.iloc[0]) == [2, 3, 5, 6]
    assert list(data.labels) == list("abab") and list(data.block) == list("xxyy")
    assert "6 个样品用了 4 个" in data.notes[-2]["zh"] and "合并" not in data.notes[-1]["zh"]
    assert design.one_per_block(data, "use", "site") is data  # nothing left to merge
    groups = table(use="aabbbbaa", site="xxxxyyyy")
    data = design.independent_samples(
        numbers := pd.DataFrame([range(8)], columns=groups.index), groups, "use", "site"
    )
    data = design.one_per_block(data, "use", "site")
    assert list(data.abundance.iloc[0]) == [1, 5, 9, 13] and numbers.shape[1] == 8
    assert "8 个样品合并成 4 个（reads 相加）" in data.notes[-1]["zh"] and len(data.notes) == 1


def test_as_many_samples_are_taken_from_every_plot():
    """Three cores put together hold more kinds than one, at any number of reads."""
    plots = pd.Series(list("ppqqqrrr"), [f"S{i}" for i in range(8)])
    reads = pd.DataFrame([[5, 9, 1, 7, 7, 3, 2, 8]], columns=plots.index)
    said = []
    kept = design.equally_many(reads, plots, None, said, ("同一块地。", "One plot."))
    assert list(kept) == ["S0", "S1", "S3", "S4", "S5", "S7"]  # the most reads, in the order of the table
    assert "（2 到 3 个）" in said[0]["zh"] and "只用 reads 最多的 2 个：8 个样品用了 6 个" in said[0]["zh"]
    # Shares have no reads to choose by; with equal numbers there is nothing to do or say
    kept = design.equally_many(reads, plots, None, said, ("", ""), counts=False)
    assert list(kept) == ["S0", "S1", "S2", "S3", "S5", "S6"] and "reads" not in said[1]["zh"]
    assert list(design.equally_many(reads.iloc[:, 2:], plots[2:], None, [], ("", ""))) == list(
        plots.index[2:]
    )


def test_one_poor_plot_does_not_cost_the_others_their_samples():
    """Nine plots in ten of every group have the number that is taken; the tenth is named."""
    plots = pd.Series(np.repeat(np.arange(20), 3), [f"S{i}" for i in range(60)])[2:]
    labels = pd.Series(np.where(plots < 10, "a", "b"), plots.index)
    reads = pd.DataFrame(np.ones((1, 58)), columns=plots.index)
    said = []
    assert len(design.equally_many(reads, plots, labels, said, ("", ""))) == 58
    assert "有 1 块地不到 3 个" in said[0]["zh"] and "用了" not in said[0]["zh"]
    # Two of ten in one group are too many, although they are only two of twenty
    plots, labels = plots.drop(["S3", "S4"]), labels.drop(["S3", "S4"])
    assert len(design.equally_many(reads, plots, labels, said, ("", ""))) == 20
    assert "只用 reads 最多的 1 个：56 个样品用了 20 个" in said[1]["zh"] and "不到" not in said[1]["zh"]


def test_cores_of_the_one_plot_a_treatment_has_in_a_block_are_one_sample():
    groups = table(use="aabb" * 4, field="xxxxyyyyzzzzwwww", core="1212" * 4)
    groups["plot"] = groups["field"] + groups["use"]
    abundance = pd.DataFrame(np.arange(32).reshape(2, 16), columns=groups.index)
    data = design.independent_samples(abundance, groups, "use", block="field", strict=True)
    said = " ".join(note["zh"] for note in data.notes)
    assert data.abundance.shape[1] == 8 and list(data.block) == list("xxyyzzww")
    # The way to keep them apart is told, and nobody is warned of repeats that were just merged
    assert "--set unit=列名" in said and "p 值会偏小" not in said
    apart = design.independent_samples(abundance, groups, "use", block="field")
    assert apart.abundance.shape[1] == 16 and "--set unit=plot" in apart.notes[0]["zh"]
    groups["own"] = [f"n{i}" for i in range(16)]  # plots of their own: two of each treatment in each field
    data = design.independent_samples(abundance, groups, "use", block="field", unit="own", strict=True)
    assert data.abundance.shape[1] == 16 and data.block is not None and not data.notes


@pytest.mark.parametrize("groups, each, least", [(2, 6, 4), (4, 4, 3), (4, 3, 3)])
def test_features_chosen_by_group_are_noticed(groups, each, least):
    """Kept if most replicates of some treatment have them: a choice that makes differences between treatments."""
    rng = np.random.default_rng((groups, each))
    use = np.repeat(np.arange(groups), each)
    names = [f"S{i}" for i in range(len(use))]
    sheet = pd.DataFrame({"use": [f"u{k}" for k in use]}, names)
    for shift in (0, 2):  # communities alike, or very different
        weight = np.exp(rng.normal(0, 2.2, (1500, 1)) + rng.normal(0, 0.8, (1500, len(use))))
        weight *= np.exp(rng.normal(0, shift, (1500, groups)))[:, use]
        reads = np.array([rng.multinomial(8000, w) for w in (weight / weight.sum(axis=0)).T]).T
        table = pd.DataFrame(reads, columns=names)
        found = np.array([(reads[:, use == k] > 0).sum(axis=1) for k in range(groups)])
        fair = [table, table[found.sum(axis=0) >= least], table[found.sum(axis=0) >= len(use) // 2]]
        fair += [table[table.sum(axis=1) >= 10], table.loc[table.sum(axis=1).nlargest(300).index]]
        assert [design.chosen_by_group(one, sheet["use"]) for one in fair] == [None] * 5
        chosen = table[found.max(axis=0) >= least]
        emptied = table.where(found[use].T >= least, 0)  # rare in a group: set to 0 there
        assert [design.chosen_by_group(one, sheet["use"]) for one in (chosen, emptied)] == [least] * 2
    notes = design.independent_samples(chosen, sheet, "use").notes
    assert f"某一组的 {least} 个样品里出现" in notes[0]["zh"] and "请换成没有筛过的表" in notes[0]["zh"]
    assert not design.independent_samples(fair[1], sheet, "use").notes
    assert not design.independent_samples(chosen / chosen.sum(), sheet, "use", counts=False).notes


def test_a_batch_that_equals_the_groups_is_named():
    groups = table(use="aabb", run="1122", ph=["5.1", "5.2", "6.3", "6.4"])
    data = design.independent_samples(pd.DataFrame(np.ones((1, 4)), columns=groups.index), groups, "use")
    assert len(data.notes) == 1 and data.notes[0]["zh"].startswith("run 列和分组完全重合")


@pytest.mark.parametrize(
    "labels, block, total, smallest",
    [
        ("aaabbb", None, 20, 2 / 20),  # either way round gives the same statistic
        ("aaabbbb", None, 35, 1 / 35),
        ("abababab", "wwxxyyzz", 16, 2 / 16),
        ("abcabcabcabc", "wwwxxxyyyzzz", 1296, 6 / 1296),
        ("aabaab", "xxxyyy", 9, 1 / 9),
    ],
)
def test_all_allocations_of_a_small_design(labels, block, total, smallest):
    block = None if block is None else series(block)
    every = design.Relabelings(series(labels), block)
    assert every.exact and every.total == total == len(np.unique(every.codes, axis=0)) == len(every.codes)
    assert every.smallest_p == pytest.approx(smallest)
    assert [every.names[i] for i in every.codes[0]] == list(labels)
    if block is not None:
        for name in set(block):
            inside = np.sort(every.codes[:, (block == name).to_numpy()], axis=1)
            assert (inside == inside[0]).all()


def test_random_allocations_of_a_large_design_stay_in_their_block():
    labels, block = series("abc" * 10), series("".join(ch * 3 for ch in "0123456789"))
    some = design.Relabelings(labels, block, limit=500, seed=3)
    assert not some.exact and some.codes.shape == (501, 30)
    assert (np.sort(some.codes.reshape(501, 10, 3), axis=2) == [0, 1, 2]).all()
    assert some.smallest_p == pytest.approx(1 / 501)


def test_exact_p_value_by_hand():
    y = np.array([1.0, 2, 3, 7, 8, 9])
    every = design.Relabelings(series("aaabbb"))
    sums, *_ = design.group_sums(np.outer(y - y.mean(), y - y.mean()), every)
    assert every.p_value(sums) == pytest.approx(0.1)  # only itself and its mirror image are as extreme


def test_group_sums_equal_least_squares_in_an_unbalanced_block_design():
    rng = np.random.default_rng(1)
    labels, block = series("aabcabccabbc"), series("xxxxyyyyzzzz")
    y = rng.normal(size=12)
    every = design.Relabelings(labels, block, limit=200)
    sums, total, df_group, df_left = design.group_sums(np.outer(y, y), every)
    assert (df_group, df_left) == (2, 7)
    blocks = pd.get_dummies(block).to_numpy(float)

    def left(x):
        return ((y - x @ np.linalg.lstsq(x, y, rcond=None)[0]) ** 2).sum()

    assert total == pytest.approx(left(blocks))
    for codes, value in itertools.islice(zip(every.codes, sums), 20):
        full = np.hstack([blocks, (codes[:, None] == np.arange(3)).astype(float)])
        assert value == pytest.approx(left(blocks) - left(full))


def test_holm_by_hand():
    result = design.holm([0.01, np.nan, 0.04, 0.03])
    assert np.allclose(result[[0, 2, 3]], [0.03, 0.06, 0.06]) and np.isnan(result[1])


def test_letters_say_exactly_which_pairs_differ():
    assert design.letters(["x", "y", "z"], [("x", "z")]) == {"x": "a", "y": "ab", "z": "b"}
    assert design.letters(["x", "y"], []) == {"x": "a", "y": "a"}
    rng = np.random.default_rng(5)
    for _ in range(200):
        names = list("uvwxyz")
        apart = [pair for pair in itertools.combinations(names, 2) if rng.random() < 0.4]
        given = design.letters(names, apart)
        for a, b in itertools.combinations(names, 2):
            assert ((a, b) in apart) == (not set(given[a]) & set(given[b]))


def test_one_sample_entered_twice_is_kept_once_or_refused():
    column = np.arange(12.0)
    abundance = pd.DataFrame({"S0": column, "S1": column, "S2": column[::-1], "S3": column * 2})
    groups = table(use="aabb")
    data = design.independent_samples(abundance, groups, "use")
    assert list(data.abundance.columns) == ["S0", "S2", "S3"] == list(data.labels.index)
    assert data.notes[0]["zh"].startswith("S0、S1 的数据一模一样")
    with pytest.raises(c.TableError, match="S0, S1 have exactly the same numbers but differ in 'use'"):
        design.independent_samples(abundance, table(use="abab"), "use")
    # Few features may agree by chance.
    assert design.copies(pd.DataFrame({"S0": [0, 1, 2], "S1": [0, 1, 2]})) == []


def test_plots_merged_from_unequal_numbers_are_pointed_out():
    groups = table(use="aaabbb", plot="wwwxyz")
    rng = np.random.default_rng(1)
    abundance = pd.DataFrame(rng.integers(0, 9, (20, 6)).astype(float), columns=groups.index)
    notes = design.independent_samples(abundance, groups, "use", unit="plot").notes
    assert any("1 到 3 个" in note["zh"] for note in notes)


def survey():
    """Forty soils in the manner of a published sheet: sites, and columns that only describe the soils."""
    rng = np.random.default_rng(3)
    site = np.repeat(np.arange(20), 2)
    land = np.where(site < 10, "forest", "field")
    return pd.DataFrame(
        {
            "land": land,
            "specific_location": [f"valley {i}" for i in site],
            "texture": rng.choice(["loam", "sandy loam", "clay", "silt"], 40, p=[0.5, 0.3, 0.1, 0.1]),
            "rain_mm": rng.choice([400, 500, 750, 1100], 40).astype(str),
            "silt_clay": rng.integers(8, 88, 40).astype(str),
            "ph": np.round(rng.uniform(4, 8, 40), 1).astype(str),
            "country": [f"C{i}" for i in site],
        },
        index=[f"S{i}" for i in range(40)],
    )


def test_only_what_may_name_a_place_is_taken_for_repeated_sampling():
    """To merge all sandy loams into one sample, as a real sheet once made the program suggest, is ruin."""
    sheet = survey()
    assert design.possible_repeats(sheet, "land") == ["specific_location"]  # country divides alike: once
    assert list(c.repeated_samples(sheet, sheet["land"], ["land"])) == ["specific_location"]
    # one site of twenty with both kinds of land changes nothing; where both meet in every site it is a block
    sheet.loc["S0", "land"] = "field"
    assert design.possible_repeats(sheet, "land") == ["specific_location"]
    notes = design.undeclared_repeats(sheet, "land", "unit")
    assert len(notes) == 1 and "--set unit=specific_location 重跑。" in notes[0]["zh"]
    assert "只在一个组里出现" not in notes[0]["zh"]
    # A module that has a block only compares inside it: without a column of their own 19 sites would not count
    by_hand = "--set block=specific_location 重跑（单独运行这个模块的话，先加一列把 specific_location 和分组写在一起"
    assert by_hand in design.undeclared_repeats(sheet, "land", "block")[0]["zh"]
    assert "单独运行" not in design.undeclared_repeats(sheet, "land", "block", paired=False)[0]["zh"]
    sheet = sheet.drop(columns="country").assign(specific_location=[f"valley {i // 4}" for i in range(40)])
    sheet["land"] = ["forest", "forest", "field", "field"] * 10
    assert design.possible_repeats(sheet, "land") == []
    notes = design.undeclared_repeats(sheet, "land", "unit")
    assert len(notes) == 1 and "--set block=specific_location 重跑。" in notes[0]["zh"]
    # plots numbered like plots, and not years or a second treatment
    numbers = pd.DataFrame({"use": ["a"] * 8 + ["b"] * 8, "nr": [str(i // 2 + 1) for i in range(16)]})
    numbers["rain"] = [str(400 + 50 * (i // 2)) for i in range(16)]
    numbers["crop"] = ["maize", "wheat"] * 8
    assert design.possible_repeats(numbers, "use", crossed=True) == ["nr"]
    assert design.possible_repeats(numbers.drop(columns="nr"), "use", crossed=True) == []
    # three cores of every treatment in each of six fields, whatever the column is called
    split = pd.DataFrame({"use": list("ab") * 18, "id": [f"f{i // 6}" for i in range(36)]})
    assert design.possible_repeats(split, "use", crossed=True) == ["id"]


def test_places_that_seldom_hold_two_kinds_of_soil_are_repeats():
    """In a published survey 12 of 38 places had two kinds of soil. As blocks, the other 26 would not count."""
    sheet = survey()
    sheet.loc[["S0", "S2"], "land"] = "field"
    abundance = pd.DataFrame(np.random.default_rng(2).integers(1, 90, (20, 40)), columns=sheet.index)
    data = design.independent_samples(abundance, sheet, "land", unit="specific_location")
    assert data.abundance.shape[1] == 22 and data.block is None  # 18 valleys, and two that count twice
    said = data.notes[0]["zh"]
    assert said.startswith(
        "specific_location 列相同、land 也相同的样品取自同一块地，彼此相似，不是几个独立的重复"
    )
    assert "40 个样品用了 22 个" in said and data.notes[0]["about"] == "samples"
    # One sample of every place is left: it keeps the name under which its tube can be found
    assert list(data.groups.columns) == list(sheet.columns) and set(data.groups.index) < set(sheet.index)
    # A number that comes back in every group names no plot
    sheet["specific_location"] = [f"plot {i % 20}" for i in range(40)]
    with pytest.raises(c.TableError, match="is a block, not a repeated sample"):
        design.independent_samples(abundance, sheet, "land", unit="specific_location")


def test_a_factor_of_the_treatment_is_not_taken_for_a_block():
    """Warming crossed with clipping in six pairs of plots: only the pair is a block of the four treatments."""
    rows = [(w + c, w, c, f"pair{p}") for p in range(6) for w in "WU" for c in "CU"]
    sheet = pd.DataFrame(rows, columns=["treatment", "warmed", "clipped", "pair"], index=map(str, range(24)))
    assert design.possible_blocks(sheet, "treatment") == ["pair"]
    assert design.possible_blocks(sheet, "warmed") == ["clipped", "pair"]
    # Nor its combinations for plots, although each lies in one group and has six samples
    assert design.possible_repeats(sheet, "warmed", crossed=True) == ["pair"]
    assert design.possible_repeats(sheet.rename(columns={"treatment": "处理组合"}), "warmed") == []
    assert c.repeats_limit(sheet, sheet["warmed"], ["warmed", "pair"], "差异", "pair") == []


def test_a_block_with_one_group_only_is_pointed_out():
    groups = table(use="ababa", site="xxyyz")
    rng = np.random.default_rng(1)
    abundance = pd.DataFrame(rng.integers(0, 9, (20, 5)).astype(float), columns=groups.index)
    data = design.independent_samples(abundance, groups, "use", block="site")
    assert data.block is not None and any("区组 z 里只有一个组" in note["zh"] for note in data.notes)


@pytest.mark.parametrize(
    "labels, block, missing",
    [("aaabbb", None, 1), ("aaaabbbb", None, 0), ("ab" * 5, "vvwwxxyyzz", 1), ("ab" * 3, "xxyyzz", 3)],
)
def test_what_a_design_lacks_to_reach_significance(labels, block, missing):
    assert design.Relabelings(series(labels), None if block is None else series(block)).missing() == missing
