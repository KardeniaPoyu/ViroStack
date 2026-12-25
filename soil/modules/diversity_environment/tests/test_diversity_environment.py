"""Numbers against R; a planted peak is found; depth, nearness and a relation that levels off do not pass for one."""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[2]), str(HERE.parent)]
import benchmark  # noqa: E402
import run  # noqa: E402
import shape  # noqa: E402
from community import redundancy as o  # noqa: E402

EXAMPLE = HERE.parent / "example"
R = json.loads((HERE / "reference.json").read_text())


def soils(richness, seed=1):
    """Counts of samples that all have 4000 reads, and as many taxa as asked for."""
    rng = np.random.default_rng(seed)
    table = np.zeros((300, len(richness)), int)
    for k, taxa in enumerate(np.round(richness).astype(int)):
        table[rng.choice(300, taxa, replace=False), k] = 1 + rng.multinomial(
            4000 - taxa, np.ones(taxa) / taxa
        )
    return pd.DataFrame(table, columns=[f"样 {k}" for k in range(len(richness))])


def launch(folder, counts, table, *settings):
    counts.to_csv(folder / "a.tsv", sep="\t", index_label="feature")
    table.set_axis(counts.columns).to_csv(folder / "g.tsv", sep="\t", index_label="sample", na_rep="NA")
    arguments = ["--input", f"abundance={folder / 'a.tsv'}", "--input", f"groups={folder / 'g.tsv'}"]
    arguments += ["--set", "permutations=999", "--out", str(folder / "o")]
    for item in settings:
        arguments += ["--set", item]
    run.main(arguments)
    record = json.loads((folder / "o/summary.json").read_text())
    if record["state"] != "completed":
        return record, None
    relations = pd.read_csv(folder / "o/relations.tsv", sep="\t", keep_default_na=False, na_values=["NA"])
    return record, relations.set_index(["index", "factor"])


def found(record):
    return " ".join(v["text"]["zh"] for v in record["findings"])


def limits(record):
    return " ".join(v["zh"] for v in record["limits"])


def test_diversity_by_hand():
    table = pd.DataFrame({"a": [5, 5, 0], "b": [10, 0, 0]})
    assert list(run.diversity(table, True)["richness"]) == [2, 1]
    assert list(run.diversity(table, True)["shannon"]) == pytest.approx([np.log(2), 0])
    assert list(run.diversity(table / table.sum(), False)) == ["shannon"]


def test_numbers_like_r():
    counts = pd.read_csv(EXAMPLE / "abundance.tsv", sep="\t", index_col=0)
    e = pd.read_csv(EXAMPLE / "groups.tsv", sep="\t", index_col=0).loc[counts.columns]
    x, y = shape.places(e["ph"]), (counts > 0).sum().to_numpy(float)
    fit = o.fit(run.curve(e["ph"]), run.square(y), o.shuffle_rows(36, None, 99, np.random.default_rng(1)))
    assert [fit.adjusted, fit.f] == pytest.approx(R["curve"])
    middle, none = np.sort(x)[18], np.zeros((36, 0))
    assert shape.slopes(x, y, middle, none) == pytest.approx(R["slopes"])
    place = e[["lat", "lon"]].to_numpy()
    assert shape.slopes(x, y, middle, place) == pytest.approx(R["slopes_beyond_place"])
    at, before, after, low, high = R["peak"]
    first, second, left = shape.slopes(x, y, x[np.argmin(abs(x - at))], none)
    assert 2 * stats.t.sf([first, -second], left) == pytest.approx([before, after])
    # mgcv draws a freer curve, so that its break lies some samples away
    peak = shape.turns(x, y, shape.Smooth(x))["peak"]
    top = e["ph"][(x >= peak.start) & (x <= peak.end)]
    assert peak.p <= 0.05 and top.min() <= high and top.max() >= low


def test_the_planted_peak_is_found_and_the_other_factors_are_not(tmp_path):
    """The example was made with most taxa at pH 6.4, and without any part for carbon and clay."""
    counts = pd.read_csv(EXAMPLE / "abundance.tsv", sep="\t", index_col=0)
    e = pd.read_csv(EXAMPLE / "groups.tsv", sep="\t", index_col=0)
    record, relations = launch(
        tmp_path, counts, e, "variables=[ph, soc, clay]", "group=land_use", "latitude=lat", "longitude=lon"
    )
    row = relations.loc[("richness", "ph")]
    assert row["shape"] == "peak" and row["turn_from"] - 0.3 < 6.4 < row["turn_to"] + 0.3
    assert row["at_turn"] > 1.5 * max(row["at_lowest"], row["at_highest"])
    assert (relations.xs("soc", level="factor")["q"] > 0.05).all()
    assert (relations.xs("clay", level="factor")["q"] > 0.05).all()
    assert "丰富度在中间最高" in found(record) and "只在同一组（land_use）的样品之间比，关系也在" in found(
        record
    )


def test_a_relation_that_levels_off_is_no_peak():
    """A parabola has its top inside the range here too: the usual test calls most of these sets a peak."""
    usual, here = np.sum([benchmark.turning((i, 40, "levels off", 0.8)) for i in range(30)], axis=0)
    assert usual > 15 and here <= 4
    assert sum(benchmark.turning((i, 40, "peak at half", 0.8))[1] for i in range(10)) >= 9


def test_depth_that_follows_the_factor_is_no_relation():
    """Twenty times more reads show more taxa, whatever the soil: counted over all reads, pH 'explains' that."""
    sets = [benchmark.depth_follows((i, 20, "at one end", 0.8)) for i in range(30)]
    all_reads, _, here = np.sum(sets, axis=0)
    assert all_reads > 27 and here <= 4


def test_sites_that_differ_by_chance_are_no_relation():
    """Eight sites with six plots each are not 48 independent samples."""
    alone, beyond, peak = np.sum([benchmark.sites((i, 8, 6, "nothing")) for i in range(30)], axis=0)
    assert alone > 8 and beyond <= 4 and peak <= 2


def test_the_scale_of_a_factor_does_not_matter(tmp_path):
    rng = np.random.default_rng(4)
    t = rng.uniform(0, 1, 30)
    table = pd.DataFrame({"x": t, "log": np.exp(9 * t)})
    record, relations = launch(
        tmp_path, soils(100 + 80 * t + rng.normal(0, 8, 30)), table, "variables=[x, log]"
    )
    one, other = (relations.xs(name, level="factor") for name in table)
    same = ["adjusted_r2", "p", "q", "spearman", "shape"]
    pd.testing.assert_frame_equal(one[same], other[same])
    assert one.loc["richness", "shape"] == "rises" and "丰富度总体上随它升高" in found(record)
    assert "没有用上经纬度" in limits(record)


def test_a_top_near_the_end_is_not_called_a_peak(tmp_path):
    """Too few samples lie after the highest point to know that it falls; the reader is told so."""
    t = np.linspace(0, 1, 20)
    rng = np.random.default_rng(2)
    richness = 100 + 120 * np.minimum(t, 0.8) - 220 * np.maximum(t - 0.8, 0) + rng.normal(0, 12, 20)
    record, relations = launch(tmp_path, soils(richness), pd.DataFrame({"ph": 4 + 4 * t}), "variables=[ph]")
    row = relations.loc[("richness", "ph")]
    assert (row["shape"], row["curve"]) == ("rises", "peak") and row["turn_q"] > 0.05
    told = found(record)
    assert row["before_p"] <= 0.05 < row["after_p"] and row["after_p"] == row["turn_p"]
    assert "再往上的下降不显著" in told and "分不清是在中间最高，还是升到头以后持平" in told
    assert "之前的上升" not in told and "没有说“在中间最高”，不等于没有" in limits(record)


def test_the_caption_explains_only_what_was_drawn():
    """A grey band was explained under a figure that had none, and the dashed lines it had were not."""
    drawn = pd.DataFrame({"q": [0.01, 0.01], "holds": [True, False], "shape": ["rises", ""]})
    told = run.caption(drawn, False, 0.05)
    assert "灰带" not in told and "灰虚线是扣除地理位置的影响后不显著" in told and "没有线" not in told
    told = run.caption(
        pd.DataFrame({"q": [0.01, 0.9], "holds": [True, False], "shape": ["peak", ""]}), True, 0.05
    )
    assert "灰带是最高" in told and "灰虚线" not in told and "没有线的没检出关系" in told and "只画了" in told


def test_blocks_are_compared_within(tmp_path):
    """Inside every site diversity rises with carbon, but the sites richer in carbon are poorer in taxa."""
    rng = np.random.default_rng(3)
    site = np.repeat(np.arange(6), 6)
    soc = 10 * site + np.tile(np.arange(6), 6) + rng.normal(0, 0.2, 36)
    richness = 220 - 25 * site + 6 * (soc - 10 * site) + rng.normal(0, 4, 36)
    table = pd.DataFrame({"soc": soc, "site": [f"p{k}" for k in site]})
    _, alone = launch(tmp_path, soils(richness), table, "variables=[soc]")
    assert alone.loc[("richness", "soc"), "shape"] == "falls"
    record, within = launch(tmp_path, soils(richness), table, "variables=[soc]", "block=site")
    assert within.loc[("richness", "soc"), "spearman"] > 0.8 and within.loc[("richness", "soc"), "holds"]
    assert "只看总体是升是降" in limits(record)


def test_a_block_with_one_value_of_every_factor_is_one_sample(tmp_path):
    rng = np.random.default_rng(5)
    t = np.repeat(rng.uniform(0, 1, 12), 3)
    table = pd.DataFrame({"ph": t, "plot": [f"p{k // 3}" for k in range(36)]})
    record, relations = launch(tmp_path, soils(100 + 90 * t), table, "variables=[ph]", "block=plot")
    assert relations["samples"].eq(12).all() and "独立样品是 12 个" in limits(record)


def test_cores_of_a_plot_inside_a_block_are_one_sample(tmp_path):
    """Three cores of each of eighteen plots in three blocks: 18 samples, compared within their block."""
    rng = np.random.default_rng(6)
    plot = np.repeat(np.arange(18), 3)
    ph = rng.uniform(4, 8, 18)[plot]
    table = pd.DataFrame({"ph": ph, "plot": [f"p{k}" for k in plot], "field": [f"b{k // 6}" for k in plot]})
    counts = soils(60 + 20 * ph)
    for more in (["block=field"], ["block=field", "unit=plot"], ["block=plot"], ["unit=plot"]):
        record, relations = launch(tmp_path, counts, table, "variables=[ph]", *more)
        assert relations["samples"].eq(18).all() and "样品数不一样" not in limits(record)
        assert "54 个样品" in limits(record) and relations.loc[("richness", "ph"), "holds"]
        # Cores put together hold more species than one: as many are taken from every plot
        some = [k for k in range(54) if k not in (0, 3)]
        record, _ = launch(tmp_path, counts.iloc[:, some], table.iloc[some], "variables=[ph]", *more)
        assert "只用 reads 最多的 2 个：52 个样品用了 36 个" in limits(record)


def test_a_relation_between_groups_only_is_named(tmp_path):
    """Forests are acid and poor in taxa; inside a land use pH does nothing."""
    rng = np.random.default_rng(6)
    side = np.repeat([0, 1], 15)
    table = pd.DataFrame({"ph": 5 + 2 * side + rng.uniform(0, 0.8, 30), "use": np.array(["林", "田"])[side]})
    richness = 120 + 60 * side + rng.normal(0, 6, 30)
    record, relations = launch(tmp_path, soils(richness), table, "variables=[ph]", "group=use")
    row = relations.loc[("richness", "ph")]
    assert row["holds"] and row["p_within_groups"] > 0.05 and "就看不出来了" in found(record)


def test_a_factor_that_only_follows_another_is_named(tmp_path):
    rng = np.random.default_rng(7)
    ph = rng.uniform(4, 8, 40)
    table = pd.DataFrame({"ph": ph, "ca": ph + rng.normal(0, 0.8, 40), "k": rng.uniform(0, 1, 40)})
    richness = 40 + 18 * ph + 55 * table["k"] + rng.normal(0, 4, 40)
    record, relations = launch(tmp_path, soils(richness), table, "variables=[ph, ca, k]")
    rows = relations.loc["richness"]
    assert (rows["strongest"][["ph", "ca", "k"]] == "ph").all() and rows.loc[
        "ca", "p_beyond_strongest"
    ] > 0.05
    assert rows.loc["k", "q_beyond_strongest"] <= 0.05
    assert (
        "丰富度，扣除解释最多的 ph 以后，k 还能再解释一部分；ca 没有再检出关系，可能只是跟着 ph 一起变"
        in found(record)
    )


def test_a_factor_measured_in_few_samples_is_not_the_strongest(tmp_path):
    rng = np.random.default_rng(9)
    ph = np.sort(rng.uniform(4, 8, 40))
    table = pd.DataFrame({"ph": ph, "tn": np.where(np.arange(40) % 4 == 0, ph, np.nan)})
    richness = 20 + 25 * ph + np.where(np.arange(40) % 4 == 0, 0, rng.normal(0, 25, 40))
    record, relations = launch(tmp_path, soils(richness), table, "variables=[tn, ph]")
    rows = relations.loc["richness"]
    assert rows["holds"].all() and rows.loc["tn", "samples"] == 10
    assert rows.loc["tn", "adjusted_r2"] > rows.loc["ph", "adjusted_r2"]
    assert (rows["strongest"] == "ph").all()
    share = rows["adjusted_r2"].map("{:.0%}".format)
    told = record["findings"][0]["text"]["zh"]
    assert told.index(f"ph（丰富度 {share['ph']}") < told.index(f"tn（丰富度 {share['tn']}")
    assert "只测了 10 个样品）" in told and "tn 只在一部分样品里测了，不能和别的比大小" in told
    assert "，只有 10 个样品测了）：丰富度" in found(record)


def test_what_cannot_be_tested_is_said(tmp_path):
    rng = np.random.default_rng(8)
    table = pd.DataFrame({"ph": rng.uniform(4, 8, 14), "same": 1.0, "few": [1.0, 2, 3, 4] + [np.nan] * 10})
    table.loc[2, "ph"] = np.nan
    counts = soils(rng.uniform(80, 200, 14))
    record, relations = launch(tmp_path, counts, table, "variables=[ph, same, few]")
    assert list(relations.loc["richness", "status"]) == ["tested", "constant", "too_few_samples"]
    assert relations.loc[("richness", "ph"), "samples"] == 13
    assert "same 没有检验：在所有样品里都一样" in limits(record) and "few 没有检验" in limits(record)
    # Shares hold no number of taxa at an equal depth
    record, relations = launch(tmp_path, counts / counts.sum(), table, "variables=[ph]")
    assert list(relations.index.get_level_values("index")) == ["shannon"]
    record, _ = launch(tmp_path, counts.iloc[:, :6], table[:6], "variables=[ph]")
    assert record["state"] == "not_applicable" and "只有 6 个独立样品" in record["limits"][0]["zh"]
    assert launch(tmp_path, counts, table)[0]["state"] == "not_applicable"
    assert launch(tmp_path, counts, table, "variables=[same]")[0]["state"] == "not_applicable"


def test_a_relation_that_is_barely_significant_is_not_called_clear():
    """In published soils the share of elevation was "among the clearest" with one draw of reads in eight."""
    rows = [("pH", 0.45, 0.001, 0.002), ("elevation", 0.13, 0.04, 0.0499), ("carbon", 0.2, 0.01, 0.3)]
    columns = ["factor", "adjusted_r2", "q", "q_beyond_space"]
    table = pd.DataFrame(rows, columns=columns).assign(
        index="shannon", samples=50, status="tested", holds=[True, True, False], spearman=0.5, spearman_p=0.01
    )
    table["index_name"] = table["index"]
    text = run.about_all(table, 50, 0.05, True)["text"]["zh"]
    assert "关系最明确的因子有 1 个，扣除地理位置的影响后仍然显著：pH（" in text
    assert "另有 1 个扣除后也还显著，但只是刚过界限：elevation（" in text and "校正后 p = 0.050" in text
    assert "扣除后不显著的还有 1 个：carbon" in text
    text = run.about_all(table[1:], 50, 0.05, True)["text"]["zh"]
    assert text.startswith(
        "没有一个因子和多样性的关系称得上明确。有 1 个扣除后也还显著，但只是刚过界限：elevation"
    )
    # Without coordinates the p value of the plain test decides
    table["holds"] = table["q"] <= 0.05
    text = run.about_all(table, 50, 0.05, False)["text"]["zh"]
    assert "3 个因子里有 2 个和多样性有关：pH（" in text and "另有 1 个刚过界限：elevation" in text
