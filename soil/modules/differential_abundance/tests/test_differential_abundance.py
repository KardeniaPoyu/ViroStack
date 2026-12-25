"""Units, designs and filters by hand; planted differences are found and even communities stay quiet."""

import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import benchmark  # noqa: E402
import control  # noqa: E402
import run  # noqa: E402

SETTINGS = {"min_units": 4, "min_prevalence": 0.2, "alpha": 0.05, "covariates": [], "block": "", "rank": ""}


def frame(groups, **columns):
    index = [f"s{i}" for i in range(len(groups))]
    return pd.DataFrame({"group": list(groups), **columns}, index=index)


def table(design, features=3):
    values = np.arange(1, features * len(design) + 1, dtype=float).reshape(features, -1)
    return pd.DataFrame(values, columns=design.index, index=[f"f{i}" for i in range(features)])


def reasons(call, *arguments):
    with pytest.raises(run.Unsuited) as caught:
        call(*arguments)
    return " ".join(reason["zh"] for reason in caught.value.args[0])


def test_repeats_in_one_plot_are_added_up():
    design = frame("aab", block=["p", "p", "q"])
    design["covariate ph"] = [6.0, 7.0, 5.0]
    counts, merged = run.merge_repeats(table(design, 1), design, True)
    assert counts.loc["f0"].to_dict() == {"a|p": 3, "b|q": 3}
    assert merged["covariate ph"].to_dict() == {"a|p": 6.5, "b|q": 5}


def test_plots_inside_one_group_are_the_units():
    # 6 samples per group look like enough, but they come from 3 plots per group.
    design = frame("a" * 6 + "b" * 6, block=[f"p{i // 2}" for i in range(12)])
    text = reasons(run.prepare, table(design), design, SETTINGS)
    assert "a（3 个）、b（3 个）" in text
    _, used, _ = run.prepare(table(design), design, {**SETTINGS, "min_units": 3})
    assert len(used) == 6 and "block" not in used


def test_blocks_with_one_group_do_not_count_as_replicates():
    design = frame("aaaaabbbbb", block=list("12345") + list("12367"))
    assert "a（3 个）" in reasons(run.prepare, table(design), design, SETTINGS)


def test_a_small_group_is_left_out_and_named():
    design = frame("aaaabbbbcc")
    _, used, notes = run.prepare(table(design), design, SETTINGS)
    assert set(used["group"]) == {"a", "b"} and "c（2 个）" in notes[0]["zh"]
    assert "比较的是其余 8 个样品" in notes[0]["zh"]


def test_all_samples_of_a_plot_are_used_and_the_reader_learns_why():
    """Other analyses take as many samples from every plot and say that merging misleads; this one merged them all."""
    design = frame("aaaaaabbbbb", block=list("11234512345"))
    counts, used, notes = run.prepare(table(design), design, {**SETTINGS, "block": "plot"})
    assert len(used) == 10 and counts.loc["f0"].sum() == table(design).loc["f0"].sum()
    assert [n.get("about") for n in notes] == ["samples"]
    assert "所以一块地的几个样品全部加在一起用，和要数种类的分析不同：11 个样品合并成 10 个" in notes[0]["zh"]


def test_a_covariate_equal_to_the_groups_is_refused():
    design = frame("aaaabbbb")
    design["covariate site"] = list("xxxxyyyy")
    assert "重合" in reasons(run.prepare, table(design), design, SETTINGS)
    design["covariate site"] = [1.0, 2, 3, None, 1, 2, 3, 4]
    assert "s3 的协变量有缺失" in reasons(run.prepare, table(design), design, SETTINGS)


def test_the_filter_counts_samples_of_all_groups_together():
    counts = pd.DataFrame(np.eye(20)[:, :20] * 0, index=[f"f{i}" for i in range(20)])
    counts.iloc[0, :4], counts.iloc[1, :3] = 5, 5
    kept, needed = run.keep_features(counts, 0.2)
    assert needed == 4 and list(kept[:3]) == [True, False, False]
    assert run.keep_features(counts, 0.0)[1] == 3


def test_support_needs_both_methods_and_one_direction(tmp_path):
    rows = [
        (3, 0.001, 2, 0.001),
        (3, 0.001, -2, 0.001),
        (3, 0.001, 2, 0.9),
        (3, 0.9, 2, 0.001),
        (3, 0.9, 2, 0.9),
    ]
    result = pd.DataFrame(rows, columns=["linda_log2fc", "linda_p", "aldex2_log2fc", "aldex2_p"])
    result = result.assign(feature=[f"f{i}" for i in range(5)], numerator="g1", denominator="g0")
    result.to_csv(tmp_path / "result.tsv", sep="\t", index=False)
    done = run.read_job(tmp_path, table(frame("ab"), 5), frame("ab"), 0.05)
    assert list(done["support"]) == ["both", "neither", "linda_only", "aldex2_only", "neither"]


def test_the_regression_is_that_of_aldex2():
    command = ["Rscript", str(HERE / "compare_aldex2.R"), str(HERE.parent / "fit.R")]
    done = subprocess.run(command, capture_output=True, text=True, check=True)
    assert float(done.stdout) < 1e-12


def test_thousands_of_features_in_blocks_fit_into_memory(tmp_path):
    """linda() alone would need (2000 features x 9 coefficients)^2 x 8 bytes, three times: 7.8 GB."""
    rng = np.random.default_rng(1)
    design = frame(["a", "b", "c", "d"] * 6, block=[f"p{i // 4}" for i in range(24)])
    counts = pd.DataFrame(rng.poisson(rng.lognormal(1, 1, (2000, 1)), (2000, 24)) + 1, columns=design.index)
    pairs = [("b", "a"), ("c", "a"), ("d", "a")]
    run.write_job(tmp_path, counts, design, pairs)
    command = f"ulimit -v 4000000; Rscript {HERE.parent / 'fit.R'} 1 2 {tmp_path}"
    done = subprocess.run(["bash", "-c", command], capture_output=True, text=True)
    assert done.returncode == 0, done.stderr[-500:]
    assert len(run.read_job(tmp_path, counts, design, 0.05)) == 6000


def test_the_covariances_given_to_linda_are_those_of_r():
    command = ["Rscript", str(HERE / "compare_linda.R"), str(HERE.parent / "fit.R")]
    done = subprocess.run(command, capture_output=True, text=True, check=True)
    assert max(map(float, done.stdout.split())) < 1e-12


def test_error_rates_in_a_small_version_of_the_benchmark(tmp_path):
    plain = {"units": 6, "fold": 1, "share": 0, "sparse": False, "depth_ratio": 5, "one_way": False}
    nothing = benchmark.scenario(1, 20, plain, tmp_path)
    assert nothing["both any"] <= 0.15  # 5% expected; 20 tables give at most 3 by chance (98%)
    changed = {**plain, "units": 12, "fold": 8, "share": 0.1, "depth_ratio": 1}
    planted = benchmark.scenario(2, 5, changed, tmp_path)
    assert planted["both power"] > 0.7 and planted["both fdr"] < 0.1


def test_the_control_makes_the_differences_it_names():
    rng = np.random.default_rng(3)
    design = frame("a" * 10 + "b" * 10 + "c" * 10)
    level = np.geomspace(30, 3000, 100)[:, None]
    counts = pd.DataFrame(rng.poisson(level, (100, 30)), columns=design.index, dtype=float)
    ratios, left = {4: [], 8: []}, []
    for i in range(40):
        table, made = control.plant(counts, design["group"], counts.index[:90], rng, i)
        rest = counts.index.difference(made["feature"])
        assert len(made) == 5 and made["feature"].isin(counts.index[:90]).all()
        assert table.loc[rest].equals(counts.loc[rest]) and (table <= counts).all().all()
        for feature, fold, group, sign in made.itertuples(index=False):
            inside = table.loc[feature, design["group"] == group].mean()
            outside = table.loc[feature, design["group"] != group].mean()
            ratios[fold].append((inside / outside) ** sign)
            left.append(table.loc[feature].mean())
    assert len(ratios[4]) == len(ratios[8]) == 100
    for fold, found in ratios.items():
        assert np.median(found) == pytest.approx(fold, rel=0.05)
    # Thinning took reads away, yet the changed features are as common as a tested feature: 300 is the middle
    assert np.exp(np.log(left).mean()) == pytest.approx(300, rel=0.25)


def test_a_feature_or_sample_is_never_left_without_reads():
    design = frame("aaabbb")
    counts = pd.DataFrame(0.0, columns=design.index, index=[f"f{i}" for i in range(20)])
    counts.iloc[:, 0], counts.iloc[0] = 1.0, 1.0
    rng = np.random.default_rng(1)
    for i in range(30):
        table, _ = control.plant(counts, design["group"], counts.index, rng, i)
        assert (table.sum() > 0).all() and (table.sum(axis=1) > 0).all()


def test_the_control_counts_what_both_methods_find_in_the_right_direction():
    made = [("f0", 8, "a", 1), ("f1", 8, "a", 1), ("f2", 8, "b", 1), ("f3", 4, "a", -1), ("f4", 8, "c", 1)]
    made = pd.DataFrame(made, columns=["feature", "fold", "group", "sign"])
    # b against a: what is higher in a has a negative fold change
    rows = [("f0", -3, 0.01, -3, 0.01, "both"), ("f1", 3, 0.01, 3, 0.01, "both")]
    rows += [("f2", 3, 0.01, 3, 0.4, "linda_only"), ("f3", 2, 0.01, 2, 0.01, "both")]
    rows += [("f4", 3, 0.01, 3, 0.01, "both")]
    names = ["feature", "linda_log2fc", "linda_q", "aldex2_log2fc", "aldex2_q", "support"]
    result = pd.DataFrame(rows, columns=names).assign(numerator="b", denominator="a")
    tries = control.score([result], [made], [("b", "a")], run.BOTH, 0.05).set_index("fold")
    assert tries.loc[8, ["made", "found_both", "found_linda", "found_aldex2"]].tolist() == [3, 1, 2, 1]
    assert tries.loc[4, ["made", "found_both", "found_linda", "found_aldex2"]].tolist() == [1, 1, 1, 1]


@pytest.mark.parametrize(("made", "found", "words"), [
    ({4: 50, 8: 50}, {4: 0, 8: 0}, "连真差 8 倍的也几乎找不到"),
    ({4: 50, 8: 50}, {4: 10, 8: 40}, "真差 8 倍的能找到约 80%，真差 4 倍的约 20%"),
    ({4: 50, 8: 50}, {4: 6, 8: 4}, "真差 4 到 8 倍的能找到约 10%"),
])  # fmt: skip
def test_the_control_in_words(made, found, words):
    tries = pd.DataFrame(
        {"fold": list(made), "made": list(made.values()), "found_both": list(found.values())}
    )
    assert run.recovered(tries)[0] == words


def outcome(a, b, both=0, linda=0, aldex=0):
    return {"numerator": a, "denominator": b, run.BOTH: both, run.ONE_LINDA: linda, run.ONE_ALDEX: aldex}


def test_several_comparisons_are_summed_up_in_one_sentence():
    """Six comparisons without a result were six times the same three sentences, and the first page showed one."""
    tries = pd.DataFrame({"fold": [4, 8], "made": [50, 50], "found_both": [5, 30]})
    rows = [outcome("b", "a", linda=3), outcome("c d", "a", linda=4)]
    nothing = run.over_all(rows, 200, ("特征", "features"), tries)
    assert nothing["text"]["zh"] == (
        "b 和 a、“c d” 和 a：各检验了 200 个特征，没有一个得到两种方法共同支持。没有找到不等于没有差别：在这份数据里人为造出差别再"
        "检验一遍，真差 8 倍的能找到约 60%，真差 4 倍的约 10%。另有 7 个只得到一种方法支持（都只有 LinDA 支持，几个比较加在一起），"
        "证据不够，不作为结论。"
    )
    rows = [outcome("b", "a", both=2), outcome("c", "a", linda=1, aldex=2)]
    some = run.over_all(rows, 200, ("特征", "features"), tries)
    assert "两种方法都支持有差异的：b 和 a 2 个、c 和 a 没有。没有找到不等于没有差别" in some["text"]["zh"]
    assert "（LinDA 1 个，ALDEx2 2 个，几个比较加在一起）" in some["text"]["zh"]
    assert some["values"]["both"] == 2 and some["values"]["found_of_8_fold"] == 0.6


def files(folder, counts, groups):
    counts.to_csv(folder / "a.tsv", sep="\t", index_label="feature")
    groups.to_csv(folder / "g.tsv", sep="\t", index_label="sample")
    return ["--input", f"abundance={folder / 'a.tsv'}", "--input", f"groups={folder / 'g.tsv'}"]


def told(folder):
    """(findings, limits) of a finished run, in Chinese."""
    record = json.loads((folder / "summary.json").read_text(encoding="utf-8"))
    return [f["text"]["zh"] for f in record["findings"]], " ".join(v["zh"] for v in record["limits"])


def test_nothing_found_says_whether_these_data_could_have_shown_it(tmp_path):
    """300 OTUs with less than a read each: a difference of 8 times cannot be seen, unless genera are tested."""
    rng = np.random.default_rng(11)
    names = [f"s{i:02d}" for i in range(24)]
    groups = pd.DataFrame({"group": ["a"] * 12 + ["b"] * 12}, index=names)
    level = np.exp(rng.normal(0, 0.5, (300, 24)))
    counts = pd.DataFrame(rng.poisson(level * 0.6), columns=names, index=[f"OTU{i}" for i in range(300)])
    taxonomy = pd.DataFrame({"family": "F", "genus": [f"G{i % 15}" for i in range(300)]}, index=counts.index)
    taxonomy.to_csv(tmp_path / "t.tsv", sep="\t", index_label="feature")
    given = [*files(tmp_path, counts, groups), "--input", f"taxonomy={tmp_path / 't.tsv'}"]

    run.main([*given, "--out", str(tmp_path / "otu")])
    findings, limits = told(tmp_path / "otu")
    assert "没有一个得到两种方法共同支持" in findings[0] and "几乎找不到" in findings[0]
    assert "很难查出差别" in limits and "加 --set rank=genus 重跑" in limits
    tries = pd.read_csv(tmp_path / "otu/sensitivity.tsv", sep="\t")
    assert tries["made"].min() >= 40 and tries["found_both"].sum() <= 0.1 * tries["made"].sum()

    run.main([*given, "--set", "rank=genus", "--out", str(tmp_path / "genus")])
    findings, limits = told(tmp_path / "genus")
    assert "检验了 15 个类群（按 genus 合并）" in findings[0] and "很难查出差别" not in limits
    tries = pd.read_csv(tmp_path / "genus/sensitivity.tsv", sep="\t")
    large = tries[tries["fold"] == 8]
    assert large["found_both"].sum() > 0.8 * large["made"].sum()
    table = pd.read_csv(tmp_path / "genus/differential_abundance.tsv", sep="\t")
    assert sorted(table["feature"]) == sorted(f"G{i}" for i in range(15))


def test_a_rank_needs_the_table_of_taxa(tmp_path):
    counts = pd.DataFrame(np.ones((12, 8)), columns=[f"s{i}" for i in range(8)])
    groups = pd.DataFrame({"group": list("aaaabbbb")}, index=counts.columns)
    with pytest.raises(run.c.TableError, match="taxonomy"):
        run.main([*files(tmp_path, counts, groups), "--set", "rank=genus", "--out", str(tmp_path / "o")])


def test_three_groups_with_awkward_names_from_files(tmp_path):
    rng = np.random.default_rng(5)
    names = [f"样品 {i}" for i in range(18)]
    counts = pd.DataFrame(rng.poisson(100, (40, 18)), columns=names, index=[f"类群#{i}'" for i in range(40)])
    counts.iloc[0, 12:] *= 8
    counts.iloc[39] = [3, 1] + [0] * 16
    groups = pd.DataFrame({"处 理": ["CK"] * 6 + ["N + P"] * 6 + ["有机肥"] * 6}, index=names)
    out = tmp_path / "o"
    run.main([*files(tmp_path, counts, groups), "--set", "group=处 理", "--out", str(out)])
    result = pd.read_csv(out / "differential_abundance.tsv", sep="\t")
    assert len(result) == 3 * 40
    hits = result[result["support"] == "both"]
    assert set(hits["feature"]) == {"类群#0'"} and set(hits["numerator"]) == {"有机肥"}
    assert np.allclose(hits["log2fc"], 3, atol=0.3)
    rare = result[result["feature"] == "类群#39'"]
    assert (rare["support"] == "not_tested").all() and rare["linda_p"].isna().all()
    said = [f["text"]["zh"] for f in json.loads((out / "summary.json").read_text())["findings"]]
    assert "有机肥 和 CK 1 个、有机肥 和 “N + P” 1 个" in said[0] and "“N + P” 和 CK 没有" in said[0]
    assert len(said) == 3 and said[1].startswith(
        "有机肥 和 CK 相比，有差异的 1 个特征：类群#0'，在 有机肥 约为 CK 的 "
    )


def test_shares_are_refused_as_counts(tmp_path):
    counts = pd.DataFrame(np.full((12, 8), 0.5), columns=[f"s{i}" for i in range(8)])
    groups = pd.DataFrame({"group": list("aaaabbbb")}, index=counts.columns)
    run.main([*files(tmp_path, counts, groups), "--out", str(tmp_path / "o")])
    record = json.loads((tmp_path / "o/summary.json").read_text())
    assert record["state"] == "not_applicable" and "不是原始计数" in record["limits"][0]["zh"]


def test_a_column_that_looks_like_repeated_sampling_is_named(tmp_path):
    """Nobody wrote block=plot: the plot column is still in the table, and the samples are not independent."""
    rng = np.random.default_rng(7)
    names = [f"s{i:02d}" for i in range(12)]
    counts = pd.DataFrame(rng.poisson(100, (20, 12)), columns=names, index=[f"f{i}" for i in range(20)])
    groups = pd.DataFrame(
        {"group": ["a"] * 6 + ["b"] * 6, "plot": [f"p{i // 3}" for i in range(12)], "ph": np.arange(12.0)},
        index=names,
    )
    run.main([*files(tmp_path, counts, groups), "--out", str(tmp_path / "o")])
    limits = " ".join(v["zh"] for v in json.loads((tmp_path / "o/summary.json").read_text())["limits"])
    assert "plot 列里" in limits and "--set block=plot" in limits and "ph" not in limits
    run.main([*files(tmp_path, counts, groups), "--set", "block=plot", "--out", str(tmp_path / "p")])
    limits = " ".join(v["zh"] for v in json.loads((tmp_path / "p/summary.json").read_text())["limits"])
    assert "plot 列里" not in limits and "独立样品" in limits


@pytest.mark.parametrize(("zeros", "word"), [("imputation", "插补"), ("pseudo-count", "伪计数")])
def test_the_chinese_method_names_the_zero_handling(zeros, word):
    """It is chosen from the data and it changes the results, so the sentence a user reads must hold it."""
    settings = {**SETTINGS, "mc_samples": 128}
    text = run.method_text(settings, 4, zeros, False)
    assert word in text["zh"] and zeros in text["en"]
    other = "伪计数" if word == "插补" else "插补"
    assert other not in text["zh"]
