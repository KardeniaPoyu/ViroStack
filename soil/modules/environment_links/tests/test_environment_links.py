"""Numbers against vegan; a planted factor is found; nearness alone does not pass for a soil effect."""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[2]), str(HERE.parent)]
import run  # noqa: E402
from community import redundancy as o  # noqa: E402

EXAMPLE = HERE.parent / "example"
VEGAN = json.loads((HERE / "reference.json").read_text())


@pytest.fixture(scope="module")
def example():
    counts = pd.read_csv(EXAMPLE / "abundance.tsv", sep="\t", index_col=0)
    e = pd.read_csv(EXAMPLE / "groups.tsv", sep="\t", index_col=0).loc[counts.columns]
    distance = o.bray_curtis(counts / counts.sum())
    return distance, o.gower(distance), e


def orders(n, times=999, blocks=None, seed=1):
    return o.shuffle_rows(n, blocks, times, np.random.default_rng(seed))


def test_bray_curtis_and_r2_by_hand():
    # Shares (0.5, 0.5), (1, 0), (0, 1): distances 0.5, 0.5 and 1. d2 sums to 1.5, so the total SS is 0.5.
    d = o.bray_curtis(np.array([[0.5, 1, 0], [0.5, 0, 1]]))
    assert np.allclose(d, [[0, 0.5, 0.5], [0.5, 0, 1], [0.5, 1, 0]])
    g = o.gower(d)
    assert np.trace(g) == pytest.approx(0.5)
    # A factor 0, 1, -1 separates samples 2 and 3 by 1: SS = 1^2 / 2 = 0.5, all of it.
    assert o.fit(np.array([[0.0], [1], [-1]]), g, orders(3, 1)).r2 == pytest.approx(1)


@pytest.mark.parametrize(
    "name, factors, held, blocks",
    [
        ("ph", ["ph"], None, None),
        ("mat_beyond", ["mat"], ["lat", "lon"], None),
        ("ph_within", ["ph"], "block", True),
    ],
)
def test_dbrda_like_vegan(example, name, factors, held, blocks):
    _, g, e = example
    part = e["land_use"].to_numpy() if blocks else None
    given = None if held is None else pd.get_dummies(part) if blocks else e[held]
    given = None if given is None else o.basis(given.to_numpy(float))
    fit = o.fit(e[factors].to_numpy(), g, orders(len(e), 9999, part), given)
    assert [fit.r2, fit.adjusted, fit.f] == pytest.approx(VEGAN[name][:3], abs=1e-9)
    assert fit.p == pytest.approx(VEGAN[name][3], abs=0.02)


def test_partition_vif_mantel_and_selection_like_vegan(example):
    distance, g, e = example
    parts = {"a": e[["ph", "soc"]].to_numpy(), "b": e[["mat"]].to_numpy(), "c": e[["lat", "lon"]].to_numpy()}
    mine = o.partition(parts, g)
    order = ["a", "b", "c", "ab", "bc", "ac", "abc"]  # vegan's fractions a to g
    assert [mine[frozenset(k)] for k in order] == pytest.approx(VEGAN["varpart"][:7], abs=1e-9)
    vif = o.variance_inflation(e[["ph", "soc", "tn", "mat"]])
    assert vif == pytest.approx(VEGAN["vif"], rel=1e-6)
    plane = np.hypot(
        np.subtract.outer(*[e["lat"].to_numpy()] * 2), np.subtract.outer(*[e["lon"].to_numpy()] * 2)
    )
    r, p = o.mantel(distance, plane, orders(len(e)))
    assert r == pytest.approx(VEGAN["mantel"][0], abs=1e-9) and p <= 0.005
    x = e[["ph", "soc", "mat"]].to_numpy()
    chosen, why, _ = o.forward(x, g, orders(len(e)), 0.05)
    assert " ".join(["ph", "soc", "mat"][i] for i in chosen) == VEGAN["selected"]
    q = o.basis(x)
    values = np.sort(np.linalg.eigvalsh(q.T @ g @ q))[::-1] / np.trace(g)
    assert values == pytest.approx(VEGAN["eigenvalues"], abs=1e-9)


def test_distances_on_the_globe():
    d = o.kilometres(np.array([0.0, 0, 90]), np.array([0.0, 90, 0]))
    assert np.allclose(d[0], [0, 10007.56, 10007.56], atol=0.1)
    assert o.longest_link(np.array([[0, 1, 5.0], [1, 0, 3], [5, 3, 0]])) == 3


def patchy(rng, near, count):
    """Columns that are alike at nearby places."""
    return np.linalg.cholesky(np.exp(-near / 0.4) + 1e-6 * np.eye(len(near))) @ rng.normal(
        size=(len(near), count)
    )


def test_two_unrelated_patchy_patterns_do_not_pass_as_a_soil_effect():
    """Alone, a patchy factor 'explains' a patchy community too often; allowing for space it rarely does."""
    rng, alone, beyond = np.random.default_rng(11), 0, 0
    runs = 100
    for i in range(runs):
        lat, lon = rng.uniform(0, 1, (2, 30))
        near = np.hypot(lat[:, None] - lat, lon[:, None] - lon)
        level = np.exp(patchy(rng, near, 40) + rng.normal(0, 1, 40)).T
        g = o.gower(o.bray_curtis(level / level.sum(axis=0)))
        factor, order = patchy(rng, near, 1), orders(30, 199, seed=i)
        terms, _ = o.spatial_terms(lat, lon)
        chosen, _, _ = o.forward(terms[:, :15], g, order, 0.05, None, 6)
        patterns = o.spatial_patterns(lat, lon)
        space = o.Space(patterns, rng.choice([-1.0, 1.0], (199, patterns.shape[1])), terms[:, chosen])
        alone += o.fit(factor, g, order).p <= 0.05
        beyond += o.spatial_p(factor, g, space) <= 0.05
    assert alone / runs > 0.25  # the trap is real
    assert beyond / runs <= 0.11  # 5% expected; 100 runs give more than 11 by chance once in 200


def test_surrogates_keep_the_spatial_correlation():
    rng = np.random.default_rng(4)
    lat, lon = rng.uniform(0, 1, (2, 20))
    lat[1], lon[1] = lat[0], lon[0]  # two samples of one place
    patterns = o.spatial_patterns(lat, lon)
    assert patterns.shape == (20, 19) and np.allclose(patterns.T @ patterns, np.eye(19), atol=1e-8)
    space = o.Space(patterns, rng.choice([-1.0, 1.0], (5, 19)), np.zeros((20, 0)))
    x = rng.normal(size=(20, 1))
    distance = o.kilometres(lat, lon)
    reach = o.longest_link(distance)
    cut = np.where(distance > reach, 4 * reach, distance)
    np.fill_diagonal(cut, 4 * reach)
    weights = o.gower(cut)  # Moran's numerator for these weights
    for copy in space.surrogates(x):
        assert copy.var() == pytest.approx(x.var())
        centred = x - x.mean()
        assert (copy.T @ weights @ copy).item() == pytest.approx((centred.T @ weights @ centred).item())


def test_factors_without_effect_are_significant_at_the_nominal_rate():
    rng, hits = np.random.default_rng(2), []
    for i in range(300):
        share = rng.dirichlet(np.ones(20), 15).T
        hits.append(
            o.fit(rng.normal(size=(15, 1)), o.gower(o.bray_curtis(share)), orders(15, 99, seed=i)).p <= 0.05
        )
    assert 0.02 < np.mean(hits) < 0.09


def test_the_second_of_two_equal_factors_is_dropped():
    rng = np.random.default_rng(1)
    a = rng.normal(size=20)
    table = pd.DataFrame({"soc": a, "ph": rng.normal(size=20), "tn": 2 * a})
    kept, _, dropped = run.drop_collinear(table, 5)
    assert kept == ["soc", "ph"] and dropped[0]["factor"] == "tn" and dropped[0]["partner"] == "soc"


def community(n, seed=1):
    """Shares follow 'p H' only; 'noise' does nothing."""
    rng = np.random.default_rng(seed)
    names = [f"样 {i}" for i in range(n)]
    table = pd.DataFrame({"p H": rng.uniform(4, 8, n), "noise": rng.normal(size=n)}, index=names)
    level = np.exp(rng.normal(0, 1, (30, 1)) + np.outer(rng.normal(0, 1, 30), table["p H"] - 6))
    level = level * np.exp(rng.normal(0, 0.4, (30, n)))
    counts = pd.DataFrame(rng.poisson(level / level.sum(axis=0) * 5000), columns=names)
    return counts, table


def launch(folder, counts, table, *settings):
    counts.to_csv(folder / "a.tsv", sep="\t", index_label="feature")
    table.to_csv(folder / "g.tsv", sep="\t", index_label="sample", na_rep="NA")
    arguments = ["--input", f"abundance={folder / 'a.tsv'}", "--input", f"groups={folder / 'g.tsv'}"]
    arguments += ["--set", "permutations=199", "--out", str(folder / "o")]
    for item in settings:
        arguments += ["--set", item]
    run.main(arguments)
    return json.loads((folder / "o/summary.json").read_text())


def said(record):
    return " ".join(v["zh"] for v in record["limits"])


def test_the_planted_factor_is_found_and_missing_values_are_named(tmp_path):
    counts, table = community(24)
    table.loc["样 3", "noise"] = np.nan
    table["same"] = 1.0
    record = launch(tmp_path, counts, table, "variables=['p H', noise, same]")
    tests = pd.read_csv(tmp_path / "o/factor_tests.tsv", sep="\t").set_index("factor")
    assert tests.loc["p H", "q"] <= 0.05 < tests.loc["noise", "q"] and tests.loc["noise", "samples"] == 23
    assert tests.loc["same", "status"] == "constant" and np.isnan(tests.loc["same", "p"])
    assert "样 3" in said(record) and "same 没有检验" in said(record)
    model = pd.read_csv(tmp_path / "o/model_factors.tsv", sep="\t").set_index("factor")
    assert model.loc["p H", "status"] == "selected" and model.loc["noise", "status"] == "not_selected"


def test_a_factor_measured_in_few_samples_is_not_ranked_with_the_others(tmp_path):
    """Nitrogen known for 9 of 51 published soils came first, with 14.7%, before pH in all of them with 11.3%."""
    counts, table = community(40)
    table["tn"] = table["p H"].where(np.arange(40) < 9)
    table["other"] = table["p H"] + np.random.default_rng(3).normal(0, 1.5, 40)
    record = launch(tmp_path, counts, table, "variables=[tn, other, 'p H']")
    tests = pd.read_csv(tmp_path / "o/factor_tests.tsv", sep="\t").set_index("factor")
    assert list(tests.index) == ["tn", "other", "p H"] and (tests["q"] <= 0.05).all()
    share = tests["adjusted_r2"].map("{:.1%}".format)
    assert tests.loc["tn", "adjusted_r2"] > tests.loc["p H", "adjusted_r2"]  # so tn would come first
    assert record["findings"][0]["text"]["zh"].endswith(
        f"：p H（{share['p H']}）、other（{share['other']}）；tn（{share['tn']}，9 个样品）只在一部分样品里测了，"
        "百分数不能和前面的比大小。"
    )
    assert "tn 缺失太多" in said(record)
    # alone, there is nothing before it to compare with
    record = launch(tmp_path, counts, table, "variables=[tn]")
    assert record["findings"][0]["text"]["zh"].endswith("，9 个样品）只在一部分样品里测了。")


def test_too_few_samples(tmp_path):
    record = launch(tmp_path, *community(6), "variables=['p H']")
    assert record["state"] == "not_applicable" and "只有 6 个独立样品" in record["limits"][0]["zh"]


def test_more_factors_than_the_samples_carry(tmp_path):
    counts, table = community(12)
    for i in range(3):
        table[f"x{i}"] = np.random.default_rng(i).normal(size=12)
    record = launch(tmp_path, counts, table, "variables=['p H', noise, x0, x1, x2]")
    assert "5 个因子需要至少 25 个独立样品，现在只有 12 个" in said(record)
    model = pd.read_csv(tmp_path / "o/model_factors.tsv", sep="\t")
    assert set(model["status"]) == {"not_modelled"} and record["state"] == "completed"
    # Told that 7 of its 12 samples can be used, a reader looks for five bad ones
    table["field"] = [f"b{i // 2}" for i in range(12)]
    record = launch(tmp_path, counts, table, "variables=['p H', noise, x0, x1, x2]", "block=field")
    assert "现在有 12 个，但区组之间的差别要先扣掉，只抵得上 7 个" in said(record)


def test_cores_of_one_plot_with_one_soil_value_are_one_sample(tmp_path):
    counts, table = community(30)
    table["plot"] = [f"p{i // 3}" for i in range(30)]
    table["p H"] = table.groupby("plot")["p H"].transform("first")
    record = launch(tmp_path, counts, table, "variables=['p H']", "block=plot")
    assert "独立样品是 10 个" in said(record)
    assert pd.read_csv(tmp_path / "o/factor_tests.tsv", sep="\t")["samples"][0] == 10


def test_depth_that_follows_a_factor_does_not_pass_for_its_effect(tmp_path):
    """Shares of all reads, and zeros filled in by half of the sample's own smallest share, bring depth in: pH then
    'explained' unrelated communities in half of such data sets and went with 14 of 20 taxa in all of them."""
    explained, related = 0, 0
    for i in range(6):
        rng = np.random.default_rng((1, i))
        ph = np.sort(rng.uniform(4, 9, 24))
        weight = np.exp(rng.normal(0, 2.4, 3000) + rng.normal(0, 0.8, (24, 3000)))
        weight /= weight.sum(axis=1, keepdims=True)
        depths = np.exp(np.interp(ph, [4, 9], np.log([1500, 30000]))).astype(int)
        names = [f"s{k}" for k in range(24)]
        counts = pd.DataFrame(
            np.array([rng.multinomial(d, w) for d, w in zip(depths, weight)]).T, columns=names
        )
        record = launch(tmp_path, counts, pd.DataFrame({"ph": ph}, index=names), "variables=[ph]")
        explained += pd.read_csv(tmp_path / "o/factor_tests.tsv", sep="\t")["p"][0] <= 0.05
        related += (pd.read_csv(tmp_path / "o/taxa_correlations.tsv", sep="\t")["q"] <= 0.05).any()
    assert explained <= 1 and related <= 1
    assert f"只用 {depths.min():,} 条 reads" in said(record)


def test_copies_and_failed_libraries_are_no_samples(tmp_path):
    counts, table = community(14)
    counts["副本"], table.loc["副本"] = counts["样 0"], table.loc["样 0"]
    counts["样 1"] = [1] * 12 + [0] * 18
    record = launch(tmp_path, counts, table, "variables=['p H']")
    assert "同一份数据重复录入" in said(record) and "“样 1”（12）" in said(record)
    assert pd.read_csv(tmp_path / "o/factor_tests.tsv", sep="\t")["samples"][0] == 13


def test_a_block_with_several_groups_and_one_soil_value_leaves_the_colours_out(tmp_path):
    counts, table = community(20)
    table["site"], table["use"] = [f"p{i // 2}" for i in range(20)], ["a", "b"] * 10
    for name in ("p H", "noise"):
        table[name] = table.groupby("site")[name].transform("first")
    record = launch(tmp_path, counts, table, "variables=['p H', noise]", "block=site", "group=use")
    assert "独立样品是 10 个" in said(record) and record["state"] == "completed"


def test_cores_that_share_their_soil_values_are_pointed_out(tmp_path):
    """Three cores of a plot with one pH among them are not three samples, whatever nobody wrote about block."""
    counts, table = community(24)
    assert "环境因子完全一样" not in said(launch(tmp_path, counts, table, "variables=['p H', noise]"))
    table["quadrat"], table["core"] = [f"q{i // 3}" for i in range(24)], list("abc") * 8
    for name in ("p H", "noise"):
        table[name] = table.groupby("quadrat")[name].transform("first")
    told = said(launch(tmp_path, counts, table, "variables=['p H', noise]"))
    assert (
        "有 8 组样品的环境因子完全一样，例如 “样 0”、“样 1”、“样 2”" in told and "--set unit=quadrat" in told
    )
    told = said(launch(tmp_path, counts, table.drop(columns="quadrat"), "variables=['p H', noise]"))
    assert "请在分组表里加一列写明每个样品来自哪块地" in told and "施肥量" in told
    told = said(launch(tmp_path, counts, table, "variables=['p H', noise]", "block=quadrat"))
    assert "环境因子完全一样" not in told and "独立样品是 8 个" in told
    # In blocks the three cores count as one, whether or not a column names their plot
    table["half"] = ["left"] * 12 + ["right"] * 12
    for more, words in ((["unit=quadrat"], "已把 24 个样品合并成 8 个"), ([], "24 个样品合并成 8 个")):
        told = said(launch(tmp_path, counts, table, "variables=['p H', noise]", "block=half", *more))
        assert words in told and ("--set unit=列名" in told) == (not more)
        assert (pd.read_csv(tmp_path / "o/factor_tests.tsv", sep="\t")["samples"] == 8).all()
    # and plots of their own that got one dose are kept apart when a column says so
    table["own"] = [f"n{i}" for i in range(24)]
    launch(tmp_path, counts, table, "variables=['p H', noise]", "block=half", "unit=own")
    assert (pd.read_csv(tmp_path / "o/factor_tests.tsv", sep="\t")["samples"] == 24).all()


def test_one_clear_correlation_is_not_lost_for_want_of_surrogates(tmp_path):
    """With 999 surrogates p is at least 0.001, 0.06 after adjusting 60 tests: a relation that has nothing to do
    with the map was then said to come from nearness."""
    rng = np.random.default_rng(8)
    names = [f"s{i}" for i in range(24)]
    table = pd.DataFrame(rng.uniform(0, 1, (24, 5)), names, ["ph", "soc", "clay", "lat", "lon"])
    level = np.exp(rng.normal(0, 0.5, (24, 20)) + 3)
    level[:, 4] = np.exp(3 + 3 * table["ph"] + rng.normal(0, 0.1, 24))
    counts = pd.DataFrame(rng.poisson(level * 10).T, [f"f{i}" for i in range(20)], names)
    where = ["latitude=lat", "longitude=lon", "permutations=1999"]
    record = launch(tmp_path, counts, table, "variables=[ph, soc, clay]", *where)
    text = record["findings"][-2]["text"]["zh"]
    assert "校正后有 1 个显著，扣除地理位置的影响后还剩 1 个（Spearman ρ）：f4 和 ph" in text
    assert "没有看出群落有空间格局" in said(record)


def test_what_nearness_may_explain_is_not_told_as_the_main_result():
    """Of 88 published soils the report named Actinobacteria with pH as the strongest relation and did not say that
    it is one of the 28 of 31 that do not hold once nearness is allowed for; which 3 do, it kept to itself."""
    tested = pd.DataFrame(
        {
            "factor": ["ph", "rain", "clay"],
            "samples": [51, 51, 51],
            "adjusted_r2": [0.11, 0.05, 0.01],
            "q": [0.001, 0.001, 0.2],
            "adjusted_r2_beyond_space": [0.06, 0.02, 0.0],
            "q_beyond_space": [0.01, 0.11, 0.9],
            "few": False,
        }
    )
    zh, _, _ = run.words.about_factors(tested, True, 0.05)
    assert "关系最明确的因子有 1 个，扣除地理位置的影响后仍然显著：ph（11.0%，扣除后 6.0%）" in zh
    assert "扣除后不显著的还有 1 个：rain（5.0%）" in zh and "没有检出关系的：clay" in zh
    # Chosen in the model and yet not significant alone: the reader is told how that goes together
    fit = run.o.fit(np.arange(12.0)[:, None], np.outer(np.arange(12.0), np.arange(12.0)), orders(12))
    zh, _, _ = run.words.about_joint(["ph", "rain", "clay"], ["ph", "rain"], tested, fit, fit, True, 0.05)
    assert "其中 rain 单独看、扣除地理位置后并不显著" in zh and "没有选进来的（clay）不等于没有关系" in zh
    taxa = pd.DataFrame(
        {
            "taxon": ["Actino", "Cyano", "Acido"],
            "factor": "ph",
            "samples": [51, 51, 40],
            "spearman": [0.78, 0.67, -0.7],
            "p": 0.001,
            "q": 0.002,
            "q_beyond_space": [0.1, 0.01, 0.1],
        }
    )
    zh, _, _ = run.words.about_taxa(taxa, 51, 0.05)
    assert "3 个显著，扣除地理位置的影响后还剩 1 个（Spearman ρ）：Cyano 和 ph（ρ = 0.67）" in zh
    assert "不扣除时最强的 Actino 和 ph（ρ = 0.78）不在其中（扣除后校正 p = 0.100）" in zh


def test_no_factor_given(tmp_path):
    counts, table = community(12)
    assert launch(tmp_path, counts, table)["state"] == "not_applicable"


def test_a_value_far_from_the_others_is_named(tmp_path):
    """A mistyped soil value hides the real effect from the distance tests but not from rank correlations."""
    counts, table = community(20)
    table.loc["样 0", "p H"] = 1e6  # a decimal point in the wrong place
    record = launch(tmp_path, counts, table, "variables=['p H', noise]")
    assert "样 0" in said(record) and "1000000" in said(record).replace(",", "")
    tests = pd.read_csv(tmp_path / "o/factor_tests.tsv", sep="\t").set_index("factor")
    assert tests.loc["p H", "q"] > 0.05  # the outlier costs the test its power, so the warning is the result
    # Ordinary data says nothing of the sort
    counts, table = community(20)
    folder = tmp_path / "b"
    folder.mkdir()
    assert "和其他样品差得很远" not in said(launch(folder, counts, table, "variables=['p H', noise]"))
    # Two such samples are one warning, not the same paragraph twice
    table.loc[["样 0", "样 5"], "p H"] = 1e6, 2e6
    told = said(launch(folder, counts, table, "variables=['p H', noise]"))
    assert told.count("差得很远") == 1 and "样 0（1,000,000）、样 5（2,000,000）" in told


def test_the_mantel_p_is_two_sided_and_says_so(example, tmp_path):
    """vegan's mantel p is one-sided; ours is not, so the sentence a reader gets has to name it."""
    distance, g, e = example
    opposite = distance.max() - distance
    np.fill_diagonal(opposite, 0.0)
    r, p = o.mantel(distance, opposite, orders(len(e)))
    assert r < -0.2 and p <= 0.01, "a one-sided test would leave a strong negative relation unnoticed"
    counts, table = community(24)
    rng = np.random.default_rng(3)
    table["latitude"] = 30 + rng.uniform(0, 2, len(table))
    table["longitude"] = 110 + rng.uniform(0, 2, len(table))
    record = launch(tmp_path, counts, table, "variables=['p H']", "latitude=latitude", "longitude=longitude")
    assert "双侧" in record["method"]["zh"] and "two-sided" in record["method"]["en"]


def test_taxa_correlations_get_the_space_treatment_too(tmp_path):
    """A factor that only follows the map must not leave a page of significant taxa behind."""
    rng = np.random.default_rng(99)
    n, features = 24, 60
    names = [f"s{i + 1:02d}" for i in range(n)]
    lat = np.sort(30 + rng.uniform(0, 4, n))
    table = pd.DataFrame(
        {
            "ph": 4.5 + 0.4 * (lat - 30) + rng.normal(0, 0.15, n),
            "latitude": lat,
            "longitude": 110 + rng.uniform(0, 0.5, n),
        },
        index=names,
    )
    # the community follows the place, not the factor: every taxon changes along the transect
    gradient = np.outer(np.linspace(-1, 1, features), lat - lat.mean())
    level = np.exp(rng.normal(0, 1.5, (features, 1)) + 0.8 * gradient + rng.normal(0, 0.25, (features, n)))
    counts = pd.DataFrame(rng.multinomial(5000, (level / level.sum(axis=0)).T).T, columns=names)
    record = launch(tmp_path, counts, table, "variables=['ph']", "latitude=latitude", "longitude=longitude")
    taxa = pd.read_csv(tmp_path / "o/taxa_correlations.tsv", sep="\t")
    assert "q_beyond_space" in taxa.columns
    assert (taxa["q"] <= 0.05).sum() >= 5, "the simulated data no longer has correlations to explain away"
    assert (taxa["q_beyond_space"] <= 0.05).sum() == 0
    text = " ".join(f["text"]["zh"] for f in record["findings"])
    assert "扣除地理位置的影响后一个都不剩" in text
