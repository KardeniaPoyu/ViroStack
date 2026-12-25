"""Shares are of the whole sample: nothing unclassified or minor may vanish from the denominator."""

import importlib.util
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

SPEC = importlib.util.spec_from_file_location("composition_run", Path(__file__).parents[1] / "run.py")
composition = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(composition)

ABUNDANCE = pd.DataFrame({"S1": [50.0, 30, 10, 10], "S2": [0.0, 5, 5, 10]}, index=["a", "b", "c", "d"])
TAXONOMY = pd.DataFrame({"phylum": ["P1", "P2", "P3", "NA"]}, index=["d_", "b", "c", "d"])


def test_shares_by_hand():
    taxonomy = TAXONOMY.rename(index={"d_": "a"})
    table = composition.compose(ABUNDANCE, taxonomy, "phylum", top=1)
    # S1: P1 50, P2 30, P3 10, none 10 of 100. S2: 0, 25, 25, 50. Means: P1 25, P2 27.5, so P2 is first.
    assert list(table.index) == ["P2", "Other", "Unclassified"]
    assert list(table["S1"]) == [30, 60, 10] and list(table["S2"]) == [25, 25, 50]


def test_a_feature_without_a_taxonomy_row_is_an_error():
    with pytest.raises(composition.c.TableError, match="1 features, first 'a'"):
        composition.compose(ABUNDANCE, TAXONOMY, "phylum", top=2)


def run(folder, abundance, groups, taxonomy, **settings):
    """The record of a run with these tables, and the folder it wrote."""
    folder.mkdir(exist_ok=True)
    abundance.rename_axis("taxon").to_csv(folder / "abundance.tsv", sep="\t")
    groups.to_csv(folder / "groups.tsv", sep="\t", index=False)
    taxonomy.rename_axis("taxon").to_csv(folder / "taxonomy.tsv", sep="\t")
    command = ["--out", str(folder / "out")]
    for name in ("abundance", "groups", "taxonomy"):
        command += ["--input", f"{name}={folder / name}.tsv"]
    for name, value in {"group": "g", **settings}.items():
        command += ["--set", f"{name}={value}"]
    composition.main(command)
    return json.loads((folder / "out/summary.json").read_text(encoding="utf-8")), folder / "out"


def test_a_mean_that_one_sample_pulls_is_not_reported_bare(tmp_path):
    """A group whose samples differ widely must say so, and every sentence must carry the range."""
    abundance = pd.DataFrame(
        {"S1": [100.0, 0.0], "S2": [50.0, 50.0], "S3": [45.0, 55.0], "S4": [48.0, 52.0]},
        index=["a", "b"],
    )
    taxonomy = pd.DataFrame({"phylum": ["P1", "P2"]}, index=["a", "b"])
    groups = pd.DataFrame({"sample": ["S1", "S2", "S3", "S4"], "g": ["x", "x", "y", "y"]})
    record, _ = run(tmp_path / "in", abundance, groups, taxonomy)
    first, second = (finding["text"]["zh"] for finding in record["findings"])
    assert "平均 75.0%" in first and "50.0–100.0%" in first  # x: P1 is 100% in S1 and 50% in S2
    assert "46.5" in second
    # Two samples of a group cannot be tested, which has to come before anything else
    assert "没有做检验：有 3 个以上独立样品的组不到两个" in record["limits"][0]["zh"]
    # The even group says nothing of the sort
    wide = [x["zh"] for x in record["limits"] if "差得很大" in x["zh"]]
    assert len(wide) == 1 and "x 组的 P1（50.0–100.0%）" in wide[0] and "y 组" not in wide[0]


def tables(shares, reads=1000):
    """One feature per phylum; ``shares`` is phyla x samples, in percent."""
    shares = pd.DataFrame(shares)
    shares.loc["Rest"] = 100 - shares.sum()
    abundance = (shares * reads / 100).round()
    return abundance, pd.DataFrame({"phylum": shares.index}, index=shares.index)


def test_whose_share_differs_and_between_which_groups(tmp_path):
    """Until this was tested, the report sent its reader to an analysis of single features for the phyla."""
    rng = np.random.default_rng(3)
    names = [f"S{i}" for i in range(24)]
    labels = np.repeat(["low", "middle one", "high"], 8)
    first = np.repeat([10, 11, 30], 8) + rng.normal(0, 3, 24)
    abundance, taxonomy = tables(
        {s: {"Up": a, "Same": b} for s, a, b in zip(names, first, rng.normal(20, 3, 24))}
    )
    record, out = run(tmp_path / "in", abundance, pd.DataFrame({"sample": names, "g": labels}), taxonomy)
    told, which, *_ = (finding["text"]["zh"] for finding in record["findings"])
    assert "3 个主要的门里，2 个的占比在各组之间不同：Up（最高的是 high，平均" in told
    assert "没有检出差别的：Same。" in told
    assert "Up：high 高于 low、“middle one”；" in which or "；Up：high 高于 low、“middle one”。" in which
    # The p value is the share of all ways to deal out the labels: counted here one by one
    small = [f"S{i}" for i in (0, 1, 2, 3, 16, 17, 18, 19)]
    counts = abundance[small]
    share = 100 * counts.loc["Same"] / counts.sum()
    gaps = [
        abs(share.iloc[list(chosen)].mean() - share.drop(share.index[list(chosen)]).mean())
        for chosen in itertools.combinations(range(8), 4)
    ]
    by_hand = np.mean([gap >= gaps[0] - 1e-9 for gap in gaps])
    groups = pd.DataFrame({"sample": small, "g": list("aaaabbbb")})
    run(tmp_path / "small", counts, groups, taxonomy)
    tests = pd.read_csv(tmp_path / "small/out/tests.tsv", sep="\t", index_col="taxon")
    assert tests["p"]["Same"] == pytest.approx(by_hand)


def test_a_place_sampled_often_counts_once(tmp_path):
    """Seven cores of one place were seven votes in the mean of their group, and nobody was told."""
    names = [f"S{i}" for i in range(14)]
    places = ["A"] * 7 + [f"B{i}" for i in range(7)]
    share = [60] * 7 + [10] * 7
    abundance, taxonomy = tables({s: {"P1": x} for s, x in zip(names, share)})
    groups = pd.DataFrame({"sample": names, "g": ["x"] * 10 + ["y"] * 4, "place": places})
    record, out = run(tmp_path / "in", abundance, groups, taxonomy, unit="place")
    means = pd.read_csv(out / "group_means.tsv", sep="\t", index_col=0)
    assert means["x"]["P1"] == pytest.approx((60 + 10 + 10 + 10) / 4) and means["y"]["P1"] == pytest.approx(
        10
    )
    assert pd.read_csv(out / "composition.tsv", sep="\t", index_col=0).shape[1] == 14  # every sample is drawn
    assert any(limit.get("about") == "samples" for limit in record["limits"])


def test_few_shallow_samples_are_no_difference():
    """Four samples with 1,000 reads against sixteen with 30,000, all of one community. In shares of all reads a
    rare phylum swings in the four and not in the sixteen, and in 21 of 100 data sets that was called a difference."""
    share = np.array([30, 25, 20, 15, 5, 2, 1, 0.5, 0.2, 0.1])[:, None]
    labels = pd.Series(["a"] * 4 + ["b"] * 16, [f"S{i}" for i in range(20)])
    taxa = [f"P{i}" for i in range(10)]
    taxonomy, wrong = pd.DataFrame({"phylum": taxa}, index=taxa), 0
    for seed in range(200):
        rng = np.random.default_rng((11, seed))
        weight = share * np.exp(rng.normal(0, 0.3, (10, 20)))
        reads = rng.multinomial(np.where(labels == "a", 1000, 30000), (weight / weight.sum(axis=0)).T).T
        one = composition.level(pd.DataFrame(reads, taxa, labels.index), labels, None, True)
        table = composition.compose(one.drawn(1), taxonomy, "phylum", keep=taxa)
        tests, _, _ = composition.compare(table, labels, None, 999, 1)
        wrong += (tests["p_adjusted"] < 0.05).any()
    assert wrong <= 22  # 5 in 100 are allowed; with all reads there are 40


def test_pairs_are_told_from_the_shorter_side():
    assert composition.in_order([("a", "b"), ("a", "c"), ("b", "c")], True) == "a 低于 b、c，b 低于 c"
    assert composition.in_order([("a", "c d"), ("b", "c d")], True) == "“c d” 高于 a、b"
    assert composition.in_order([], True) == ""
