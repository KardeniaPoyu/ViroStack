import numpy as np
import pandas as pd
import pytest
from scipy import stats

import community as c
from community import contrast, genes


def test_difference_equals_textbook_tests():
    x = np.random.default_rng(1).lognormal(0, 1, 12)
    first = np.array([True] * 6 + [False] * 6)
    ratio, low, high, p = contrast.difference(x, first, np.tile(np.arange(6), 2))
    paired = stats.ttest_rel(np.log2(x[6:]), np.log2(x[:6]))
    assert (ratio, p) == pytest.approx((np.log2(x[6:] / x[:6]).mean(), paired.pvalue))
    assert (low, high) == pytest.approx(tuple(paired.confidence_interval()))
    ratio, low, high, p = contrast.difference(x, first, np.arange(12))
    welch = stats.ttest_ind(np.log2(x[6:]), np.log2(x[:6]), equal_var=False)
    assert p == pytest.approx(welch.pvalue)
    assert (low, high) == pytest.approx(tuple(welch.confidence_interval()))


def test_incomplete_blocks_equal_a_linear_model():
    rng = np.random.default_rng(2)
    x, blocks = rng.lognormal(0, 1, 9), np.array(list("aabbccdde"))
    first = np.array([True, False] * 4 + [True])
    ratio, _, _, p = contrast.difference(x, first, blocks)
    design = np.column_stack([~first, *(blocks == b for b in "abcde")]).astype(float)
    beta, rss, *_ = np.linalg.lstsq(design, np.log2(x), rcond=None)
    error = np.sqrt(rss[0] / (9 - 6) * np.linalg.inv(design.T @ design)[0, 0])
    assert (ratio, p) == pytest.approx((beta[0], 2 * stats.t.sf(abs(beta[0]) / error, 3)))


@pytest.mark.parametrize("sizes, blocked", [((3, 3), False), ((6, 6), True), ((4, 12), False)])
def test_no_difference_is_rarely_reported(sizes, blocked):
    rng = np.random.default_rng(3)
    first = np.repeat([True, False], sizes)
    blocks = np.tile(np.arange(sizes[0]), 2) if blocked else np.arange(sum(sizes))
    p = []
    for _ in range(1500):
        shift = rng.normal(0, 0.5, blocks.max() + 1)[blocks] if blocked else 0
        counts = rng.poisson(10 * np.exp(rng.normal(0, 0.4, len(first)) + shift))
        p.append(contrast.difference(counts, first, blocks)[3])
    assert np.nanmean(np.array(p) <= 0.05) <= 0.07


def test_compare_lists_what_it_does_not_test():
    rng = np.random.default_rng(4)
    values = pd.DataFrame(rng.lognormal(0, 0.1, (4, 8)), index=["same", "more", "rare", "flat"])
    values.loc["more", 4:] *= 4
    values.loc["rare", 3:] = 0
    values.loc["flat"] = 1.0
    labels, blocks = np.array(["a"] * 4 + ["b"] * 4), np.arange(8)
    result = contrast.compare(values, labels, blocks, ["a", "b"]).set_index("feature")
    assert result.loc["more", "q"] < 0.01 and result.loc["more", "log2_ratio"] == pytest.approx(2, abs=0.3)
    assert result.loc["rare", "not_tested"].startswith("seen") and np.isnan(result.loc["rare", "q"])
    assert np.isnan(result.loc["flat", "q"])
    found = contrast.sentences(result.reset_index(), {"more": "多的"}, "家族", "families")
    assert "多的（" in found[0]["text"]["zh"] and found[0]["values"]["significant"] == 1


def test_repeats_are_merged():
    values = pd.DataFrame([[1.0, 3, 5, 7]], columns=list("wxyz"))
    labels, blocks = pd.Series(list("aabb")), pd.Series(list("1112"))
    merged, labels, blocks, repeats = contrast.merge_repeats(values, labels, blocks)
    assert merged.iloc[0].tolist() == [2, 5, 7] and list(labels) == ["a", "b", "b"] and repeats == 1


def test_copies_per_genome(tmp_path):
    names = [f"g{i}" for i in range(31)]
    table = pd.DataFrame({"s": [10.0] * 30 + [5], "t": [40.0] * 30 + [5]}, index=names)
    lines = [f"{g}\tx\tko:{k}" for g, k in zip(names, genes.SINGLE_COPY)]
    (tmp_path / "ko.tsv").write_text("gene\tKO\n" + "\n".join(lines) + "\n*\tg30\tK00001\ng5\t-\n")
    ko = genes.read_ko(tmp_path / "ko.tsv")
    assert ko["g30"] == ["K00001"]
    values, unit, why = genes.per_genome(table, ko)
    assert unit == genes.COPIES and not why and values.loc["g30"].tolist() == [0.5, 0.125]
    values, unit, why = genes.per_genome(table.iloc[20:], ko)
    assert unit == genes.AS_GIVEN and "too few" in why
    (tmp_path / "no.tsv").write_text("gene\tKO\ng1\t-\n")
    with pytest.raises(c.TableError):
        genes.read_ko(tmp_path / "no.tsv")


def catalogue(seed, samples, fold, tpm=True, failed=()):
    """(gene table, normalised, 150 families added up, labels): two groups alike, the second read ``fold`` times deeper."""
    rng = np.random.default_rng((4, seed))
    length = np.clip(rng.lognormal(np.log(700), 0.7, 8000), 100, 8000)
    family = np.where(rng.random(8000) < 0.1, rng.integers(0, 150, 8000), -1)
    level = rng.lognormal(0, 1.8, 8000) * np.append(rng.lognormal(0, 1.5, 150), 1)[family]
    amount = (level * length)[:, None] * rng.lognormal(0, 0.4, (8000, 2 * samples))
    depth = np.repeat([40000, 40000 * fold], samples)
    depth[list(failed)] //= 50
    reads = rng.poisson(amount / amount.sum(axis=0) * depth)
    genes_table = pd.DataFrame(reads / length[:, None] if tpm else reads)
    values = genes_table / genes_table.sum() * 1e6
    families = values.groupby(family).sum().drop(index=-1).rename("GH{}".format)
    return genes_table, values, families[families.max(axis=1) > 0], np.repeat(["a", "b"], samples)


def test_unequal_depth_is_not_a_difference_in_genes():
    false = []
    for seed in range(12):
        table, values, families, labels = catalogue(seed, 20, 10)
        floor = genes.detection_floor(values, table).to_numpy()
        result = contrast.compare(families, labels, np.arange(40), ["a", "b"], floor=floor)
        false.append(int((result["q"] <= 0.05).sum()))
        left = result["not_tested"] == contrast.TOO_RARE
        assert left.sum() < 60 and result["q"].notna().sum() > 80
        assert result.loc[left, ["mean_1", "mean_2"]].max(axis=None) < result["mean_1"].median()
    assert sum(n > 0 for n in false) <= 2, (
        false
    )  # without the floor eleven of these twelve, up to 11 families each


def test_at_equal_depth_nothing_more_is_left_out():
    table, values, families, labels = catalogue(1, 8, 1)
    floor = genes.detection_floor(values, table).to_numpy()
    with_floor, without = (
        contrast.compare(families, labels, np.arange(16), ["a", "b"], floor=x) for x in (floor, None)
    )
    pd.testing.assert_frame_equal(with_floor, without)


def test_values_below_zero_are_compared_as_well():
    values = pd.DataFrame(np.random.default_rng(7).normal(-5, 0.1, (1, 12)), index=["log of a rate"])
    values.iloc[0, 6:] += 1
    labels = np.repeat(["a", "b"], 6)
    result = contrast.compare(values, labels, np.arange(12), ["a", "b"], log=False).iloc[0]
    assert result["not_tested"] == "" and result["q"] < 0.01


def test_the_detection_floor_is_the_worth_of_one_read():
    table, values, _, _ = catalogue(2, 6, 5, tpm=False)
    one_read = 1e6 / table.sum()
    assert genes.detection_floor(values, table).to_numpy() == pytest.approx(one_read.to_numpy())
    excerpt = table.iloc[:60]
    floor = genes.detection_floor(excerpt / excerpt.sum() * 1e6, excerpt)
    assert floor.to_numpy() == pytest.approx((1e6 / excerpt.sum()).to_numpy())
    assert genes.detection_floor(excerpt * 1.7, excerpt * 1.7) is None  # not counts, and too short to tell

    # Reads shared out among similar genes leave tiny fractions; they must not look like greater depth
    table, _, _, _ = catalogue(3, 6, 1, tpm=False)
    part = np.random.default_rng(1).beta(0.3, 0.3, (1000, 12))
    both = table.iloc[:1000].to_numpy() + table.iloc[1000:2000].to_numpy()
    shared = table.astype(float)
    shared.iloc[:1000], shared.iloc[1000:2000] = both * part, both * (1 - part)
    smallest, floor = shared.where(shared > 0).min(), genes.detection_floor(shared, shared)
    assert smallest.max() > 100 * smallest.min() and floor.max() < 1.2 * floor.min()


def test_what_was_left_out_near_the_floor_is_named():
    values = pd.DataFrame(np.random.default_rng(5).lognormal(3, 0.1, (3, 12)), index=["x", "y", "z"])
    values.loc["z"] = [0.0, 1, 0, 1, 0, 1] + [0.4, 0.6] * 3
    values.columns = [f"S{i}" for i in range(12)]
    groups = pd.DataFrame({"g": ["shallow"] * 6 + ["deep"] * 6}, index=values.columns)
    floor = pd.Series([1.0] * 6 + [0.1] * 6, index=values.columns)
    settings = {"group": "g", "block": "", "min_samples": 3}
    result, _, _, limits = contrast.run(values, groups, settings, {"z": "丙"}, "家族", "families", floor)
    assert result.set_index("feature")["not_tested"].tolist() == ["", "", contrast.TOO_RARE]
    said = [x["zh"] for x in limits if "检出下限" in x["zh"]]
    assert len(said) == 1 and "shallow 的检出下限比 deep 高（约 10.0 倍）" in said[0] and "丙" in said[0]
    assert not contrast.run(values, groups, settings, {}, "家族", "families")[3]

    # Two repeats of one plot: a read in either of them shows, and is worth half in their mean
    labels, blocks = pd.Series(list("aab")), pd.Series(list("112"))
    assert contrast.floor_of_units(pd.Series([1.0, 1.0, 3.0]), labels, blocks).tolist() == [0.5, 3.0]


def test_a_metagenome_that_failed_is_named():
    labels = pd.Series(list("aaaabbbb"), index=[f"S{i}" for i in range(8)])
    floor = pd.Series([1.0, 1.1, 30, 0.9, 5, 6, 5, np.nan], index=labels.index)
    said = contrast.failed_samples(floor, labels)
    assert len(said) == 1 and "测得特别浅的样品：S2、S7。" in said[0]["zh"]
    assert not contrast.failed_samples(floor.where(labels == "a", np.nan).drop("S2"), labels.drop("S2"))

    table, values, families, names = catalogue(6, 5, 1, failed=[3])
    values.columns = families.columns = [f"S{i}" for i in range(10)]
    groups = pd.DataFrame({"g": names}, index=values.columns)
    settings = {"group": "g", "block": "", "min_samples": 3}
    floor = genes.detection_floor(values, table).set_axis(values.columns)
    limits = contrast.run(families, groups, settings, {}, "家族", "families", floor)[3]
    assert any("测得特别浅的样品：S3。" in x["zh"] for x in limits)


def test_a_feature_that_never_moves_says_so_instead_of_blaming_the_sample_size():
    """Eight samples are enough; what is missing is any variation, and the reason has to say which."""
    values = pd.DataFrame([[1.0] * 4 + [2.0] * 4, [1.0, 1.1, 0.9, 1.0] * 2], index=["steady", "moving"])
    labels, blocks = np.array(["a"] * 4 + ["b"] * 4), np.arange(8)
    result = contrast.compare(values, labels, blocks, ["a", "b"]).set_index("feature")
    assert result.loc["steady", "not_tested"] == "the same value in every sample of a group"
    assert result.loc["moving", "not_tested"] == ""


def test_every_panel_has_its_own_title(tmp_path, monkeypatch):
    """Six rows and four titles gave a figure with two empty frames, and nobody was told."""
    values = pd.DataFrame(
        {f"S{i}": [1 + i % 3 + 5 * (i > 3), 2 + i % 2, 0.0] for i in range(8)}, ["a", "b", "c"]
    )
    labels = pd.Series(["x"] * 4 + ["y"] * 4, values.columns)
    with pytest.raises(ValueError, match="2 titles for 3 features"):
        contrast.draw_groups(values, labels, ["A", "B"], "unit", tmp_path / "f")
    kept = []
    monkeypatch.setattr(c, "save_figure", lambda figure, stem: kept.append(figure) or ["f.pdf", "f.png"])
    comparison = contrast.compare(values, labels.to_numpy(), values.columns.to_numpy(), ["x", "y"])
    contrast.draw_groups(values, labels, ["A", "B", "C"], "unit", tmp_path / "f", comparison=comparison)
    shown = [axis.get_title() for axis in kept[0].axes if axis.get_visible()]
    q = comparison.set_index("feature")["q"]
    assert shown == [f"A\nadjusted p = {q['a']:.3f}", f"B\nadjusted p = {q['b']:.2f}", "C\nnot tested"]
    # Several pairs have several p values: none of them is that of the panel
    more = pd.concat([comparison, comparison.assign(group_2="z")])
    assert contrast.tested(more, "a") == contrast.tested(None, "a") == ""
