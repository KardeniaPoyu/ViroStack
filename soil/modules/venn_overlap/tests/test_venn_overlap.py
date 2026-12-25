import importlib.util
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from community import depth, design
from community.level import Level

FOLDER = Path(__file__).resolve().parents[1]
REFERENCE = Path(__file__).resolve().parents[3] / "tests/reference"
spec = importlib.util.spec_from_file_location("venn_overlap_run", FOLDER / "run.py")
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def run(folder, abundance, groups, name="out", **settings):
    folder.mkdir(exist_ok=True)
    abundance.to_csv(folder / "abundance.tsv", sep="\t", index_label="feature")
    groups.to_csv(folder / "groups.tsv", sep="\t", index=False)
    argv = [x for key in ("abundance", "groups") for x in ("--input", f"{key}={folder / key}.tsv")]
    settings = {"permutations": 99} | settings
    out = folder / name
    module.main([*argv, *(x for k, v in settings.items() for x in ("--set", f"{k}={v}")), "--out", str(out)])
    record = json.loads((out / "summary.json").read_text())
    return record, {file.stem: pd.read_csv(file, sep="\t") for file in out.glob("*.tsv")}


def zh(texts):
    return " ".join(t["text"]["zh"] if "text" in t else t["zh"] for t in texts)


def soils(rng, groups, taxa=300, reads=2000, missing=()):
    """Many rare taxa. ``missing``: (features, group) pairs that do not occur in a group. ``reads``: per sample."""
    weights = np.exp(rng.normal(0, 2, taxa) + rng.normal(0, 1, (len(groups), taxa)))
    for features, group in missing:
        weights[np.ix_(np.asarray(groups) == group, features)] = 0
    weights /= weights.sum(axis=1, keepdims=True)
    reads = np.broadcast_to(reads, len(groups))
    x = np.array([rng.multinomial(n, w) for n, w in zip(reads, weights)]).T
    samples = [f"s{i}" for i in range(len(groups))]
    frame = pd.DataFrame(x, [f"f{i}" for i in range(taxa)], samples)
    return frame[frame.sum(axis=1) > 0], pd.DataFrame({"sample": samples, "group": groups})


# --- the numbers ---------------------------------------------------------------------------------------------


def test_an_example_counted_by_hand(tmp_path):
    # Six samples of 10 reads: nothing to level, so the numbers are simple counts.
    rows = {
        "both": [6, 6, 6, 5, 5, 5],
        "both rare": [0, 0, 1, 0, 1, 0],
        "a only": [4, 4, 0, 0, 0, 0],
        "a once": [0, 0, 3, 0, 0, 0],
        "b only": [0, 0, 0, 5, 4, 5],
    }
    table = pd.DataFrame(rows, [f"s{i}" for i in range(6)]).T
    groups = pd.DataFrame({"sample": table.columns, "group": list("aaabbb")})
    record, tables = run(tmp_path, table, groups)
    regions = tables["regions"].set_index("region")
    assert regions["features"].to_dict() == {"a & b": 2, "a": 2, "b": 1}
    assert regions["features"].equals(regions["features_without_levelling"].astype(float))
    assert regions["percent_of_features"].to_dict() == pytest.approx({"a & b": 40, "a": 40, "b": 20})
    parts = tables["groups"].set_index("group")
    assert parts.loc["a", ["features", "unique", "some", "all"]].tolist() == [4, 2, 0, 2]
    # Of a's reads (4 + 4 + 0) / 30 and 3 / 30 are of its own features; of b's (5 + 4 + 5) / 30.
    assert parts["percent_of_reads_unique"].to_dict() == pytest.approx({"a": 1100 / 30, "b": 1400 / 30})
    assert parts["percent_of_reads_all"].to_dict() == pytest.approx({"a": 1900 / 30, "b": 1600 / 30})
    features = tables["features"].set_index("feature")
    assert features["found_in"].to_dict() == {
        "both": "a & b",
        "both rare": "a & b",
        "a only": "a",
        "a once": "a",
        "b only": "b",
    }
    assert features.index[features["stands_out"] == "yes"].tolist() == ["a only", "b only"]
    # Of the 20 ways to make two groups of three, both "a only" (samples 1 and 2 together: 8 ways) and so on.
    chance = tables["random_groups"].set_index("group")
    assert chance.loc["all groups together", "unique_in_one_draw"] == 3
    ways = [set(way) for way in itertools.combinations(range(6), 3)]
    held = [{0, 1, 2, 3, 4, 5}, {2, 4}, {0, 1}, {2}, {3, 4, 5}]
    alone = [sum(not (own & way) or own <= way for own in held) for way in ways]
    others = [n for n, way in zip(alone, ways) if way != {0, 1, 2}]
    assert chance.loc["all groups together", "random_mean"] == pytest.approx(np.mean(others))
    assert chance.loc["all groups together", "p"] == pytest.approx(np.mean(np.array(alone) >= 3))
    assert record["state"] == "completed" and "最小也有 0.10" in zh(record["limits"])
    assert zh(record["findings"]).count("样品太少，分不清") == 2 and "标志" not in zh(record["findings"])


def test_chances_by_hand():
    # Two of three samples: (0.5 x 1 + 0.5 x 0 + 1 x 0) / 3; the second group is taken whole.
    unseen = np.array([[0.5, 1, 0, 0.5, 0.4]])
    assert module.group_chance(unseen, np.array([0, 0, 0, 1, 1]), 2, 2) == pytest.approx(
        np.array([[1 / 6, 0.2]])
    )


def test_the_expected_numbers_are_the_average_of_many_draws():
    rng = np.random.default_rng(1)
    groups = np.repeat([0, 1, 2], [3, 5, 6])
    table, _ = soils(rng, groups, 80, rng.integers(200, 900, 14), [(range(10), 1), (range(5, 20), 2)])
    x, reads, take, count = table.to_numpy(), 150, 3, 1500
    absent = module.group_chance(depth.missing_chance(table, reads), groups, 3, take)
    regions = module.overlap(absent, np.full((len(x), 3), 1 / len(x)), x > 0, groups, list("abc"))
    seen = np.zeros((count, 8))
    for i in range(count):
        found = np.zeros((len(x), 3), bool)
        for g in range(3):
            for s in rng.choice(np.flatnonzero(groups == g), take, replace=False):
                found[:, g] |= rng.multivariate_hypergeometric(x[:, s], reads) > 0
        seen[i] = np.bincount(found @ [1, 2, 4], minlength=8)
    for row in regions.itertuples():
        drawn = seen[:, sum(2**g for g in row.members)]
        assert row.features == pytest.approx(drawn.mean(), abs=4 * drawn.std() / count**0.5)


def test_as_the_exact_accumulation_of_vegan():
    # R 4.4.3, vegan 2.7.5: specaccum(t(x[, group]), method = "exact")$richness, tests/reference/counts.tsv
    vegan = {
        "A": [41, 43.8333333333, 44.75, 45],
        "B": [38.6, 41.9, 43, 43.6, 44],
        "C": [35.3333333333, 39.6666666667, 41.4, 42.2, 42.6666666667, 43],
    }
    table = pd.read_csv(REFERENCE / "counts.tsv", sep="\t", index_col=0)
    groups = pd.read_csv(REFERENCE / "groups.tsv", sep="\t").set_index("sample")["group"][table.columns]
    codes, unseen = pd.factorize(groups)[0], depth.missing_chance(table, None)
    for g, (name, expected) in enumerate(vegan.items()):
        assert list(pd.unique(groups))[g] == name
        for take, richness in enumerate(expected, 1):
            chance = module.group_chance(unseen[:, codes == g], np.zeros((codes == g).sum(), int), 1, take)
            assert (1 - chance).sum() == pytest.approx(richness)


# --- what is there is found, what is not is not --------------------------------------------------------------


def test_features_of_one_group_only_are_found(tmp_path):
    rng = np.random.default_rng(2)
    groups = ["施氮 2"] * 6 + ["R & D"] * 6 + ["c"] * 6
    own = range(20)
    table, sheet = soils(rng, groups, 200, 4000, [(own, "R & D"), (own, "c")])
    record, tables = run(tmp_path, table, sheet)
    features, parts = tables["features"].set_index("feature"), tables["groups"].set_index("group")
    clear = features.index[features["stands_out"] == "yes"]
    planted = [f for f in table.index[table.gt(0).sum(axis=1) >= 4] if int(f[1:]) in own]
    assert len(planted) > 8 and set(planted) <= set(clear) and len(clear) <= len(planted) + 6
    assert (features.loc[planted, "found_in"] == "施氮 2").all()
    chance = tables["random_groups"].set_index("group")
    assert chance.loc["all groups together", "p"] == pytest.approx(0.01)
    assert chance["p_adjusted"].lt(0.05).to_dict() == {
        "施氮 2": True,
        "R & D": False,
        "c": False,
        "all groups together": True,
    }
    assert parts.loc["施氮 2", "unique"] > 2 * parts.loc["c", "unique"]
    text = zh(record["findings"])
    assert (
        "比随机多得多（p = 0.010），大多数不是碰巧" in text
        and "明确比随机多的只有 “施氮 2”（" in text
        and "值得看：“施氮 2”" in text
    )
    assert "略有出入" not in text  # all samples have 4000 reads: nothing is drawn, the numbers are the same
    # What the reader sees first says whether the unique features mean anything
    assert zh(record["findings"][:1]).startswith("只在一个组里测到的“特有”特征一共有")
    assert (tmp_path / "out/overlap.png").stat().st_size > 10_000


def test_one_draw_of_reads_does_not_decide_which_features_stand_out(tmp_path):
    """The report said that 2 features stand out and named 1; with another seed there were none."""
    rng = np.random.default_rng(6)
    groups = ["a"] * 8 + ["b"] * 8
    table, sheet = soils(rng, groups, 300, [1000] * 8 + [4000] * 8, [(range(12), "b")])
    names = [f"stray{i}" for i in range(12)]
    # In every sample of a, and in one sample of b with four reads of 4000: one draw of 1000 mostly misses them
    stray = np.zeros((12, 16), int)
    stray[:, :8], stray[np.arange(12), 8 + np.arange(12) % 8] = 5, 4
    table = pd.concat([table, pd.DataFrame(stray, names, table.columns)])
    told, chosen = [], []
    for seed in range(1, 6):
        record, tables = run(tmp_path, table, sheet, name=f"o{seed}", seed=seed)
        features = tables["features"].set_index("feature")
        chosen.append(tuple(features.index[features["stands_out"] == "yes"]))
        values = next(f["values"] for f in record["findings"] if "stand_out" in f["values"])
        told.append(values)
        assert values["stand_out"] == values["stand_out a"] + values["stand_out b"] == len(chosen[-1]) > 5
        assert (features.loc[list(chosen[-1]), "groups_in"] == 1).all()
    assert len(set(chosen)) == 1 and not any(name.startswith("stray") for name in chosen[0])
    assert max(values["in_one_draw"] for values in told) > told[0]["stand_out"]  # which was reported before
    assert f"这样数是 {told[-1]['in_one_draw']} 个）" in zh(record["findings"])


def test_more_reads_or_more_samples_do_not_make_features_unique(tmp_path):
    rng = np.random.default_rng(3)
    groups = ["few"] * 4 + ["many"] * 9
    table, sheet = soils(rng, groups, 400, [1000] * 4 + [10_000] * 9)
    record, tables = run(tmp_path, table, sheet)
    regions = tables["regions"].set_index("region")
    raw, even = regions["features_without_levelling"], regions["features"]
    assert raw["many"] > 5 * raw["few"] and even["many"] < 2 * even["few"]
    assert tables["random_groups"].set_index("group").loc["all groups together", "p"] > 0.05
    assert "因为各组的测序深度和样品数不同" in zh(record["findings"])
    assert "都按 4 个样品算" in zh(record["limits"])


def test_at_equal_effort_both_groups_have_as_many_unique_features_on_average():
    codes, unique = np.repeat([0, 1], [4, 9]), []
    for i in range(300):
        table, _ = soils(np.random.default_rng((1, i)), codes, 200, [1000] * 4 + [10_000] * 9)
        absent = module.group_chance(depth.missing_chance(table, 1000), codes, 2, 4)
        unique.append(module.only_in(absent).sum(axis=0))
    gap = np.diff(unique, axis=1)
    assert abs(gap.mean()) < 3 * gap.std() / 300**0.5 and np.mean(unique) > 15


@pytest.mark.parametrize(
    ("sizes", "reads"), [((4, 6, 5), None), ((4, 9), (1000, 10_000)), ((6, 6), (1000, 10_000))]
)
def test_random_groups_are_rarely_said_to_have_features_of_their_own(sizes, reads):
    # With the exact chances in place of one draw, depth alone gave 12% and 38% false alarms in the second case.
    runs, alarms = 200, []
    codes = np.repeat(np.arange(len(sizes)), sizes)
    labels = pd.Series([f"g{g}" for g in codes])
    for i in range(runs):
        rng = np.random.default_rng((4, i))
        deep = rng.integers(500, 3000, len(codes)) if reads is None else np.repeat(reads, sizes)
        table, _ = soils(rng, codes, 200, deep)
        found = Level(table, int(table.sum().min())).drawn(i).to_numpy() > 0
        every = design.Relabelings(labels.set_axis(table.columns), None, 39, i)
        chance, standing = module.against_random_groups(found, every, min(sizes), list(labels.unique()))
        single = chance["p_adjusted"].iloc[:-1].min()
        alarms.append([chance["p"].iloc[-1] <= 0.05, single <= 0.05, every.p_value(standing) <= 0.05])
    assert (np.mean(alarms, axis=0) < 0.05 + 2.5 * (0.05 * 0.95 / runs) ** 0.5).all()


def test_blocks_are_kept_when_groups_are_put_together_at_random(tmp_path):
    # Every site has taxa of its own and one sample of each group: sites must not pass for groups.
    rng = np.random.default_rng(5)
    sites = np.repeat(np.arange(6), 2)
    missing = [(range(20 * s, 20 * s + 20), other) for s in range(6) for other in range(6) if other != s]
    table, sheet = soils(rng, sites, 300, 3000, missing)
    sheet["site"], sheet["group"] = [f"p{s}" for s in sites], ["a", "b"] * 6
    record, tables = run(tmp_path, table, sheet, block="site")
    own = tables["random_groups"].set_index("group").loc["all groups together"]
    assert own["p"] > 0.05 and "没有可靠的差别" in zh(record["findings"])
    assert "只在区组内把样品打乱重新分组" in record["method"]["zh"]
    # Free shuffling would compare with groups that hold both samples of a site.
    free = run(tmp_path, table, sheet, "free")[1]["random_groups"].set_index("group")
    assert free.loc["all groups together", "random_mean"] > 1.2 * own["random_mean"]


# --- other tables --------------------------------------------------------------------------------------------


def test_many_groups_get_an_upset_figure(tmp_path):
    rng = np.random.default_rng(6)
    table, sheet = soils(rng, np.repeat([f"第{i}组" for i in range(6)], 3))
    record, tables = run(tmp_path, table, sheet)
    assert len(tables["regions"]) == 2**6 - 1 and "另外" in zh(record["limits"])
    found = tables["regions"]["features_without_levelling"]
    assert found.sum() == len(table)
    parts = tables["groups"]
    total = parts[["percent_of_reads_unique", "percent_of_reads_some", "percent_of_reads_all"]].sum(axis=1)
    assert total.to_numpy() == pytest.approx(100)
    assert parts[["unique", "some", "all"]].sum(axis=1).to_numpy() == pytest.approx(
        parts["features"].to_numpy()
    )
    with pytest.raises(module.c.TableError, match="has 11 groups"):
        run(tmp_path, *soils(rng, np.repeat([f"g{i}" for i in range(11)], 3)))


def test_fractions_are_used_as_they_are(tmp_path):
    table, sheet = soils(np.random.default_rng(7), ["a"] * 4 + ["b"] * 4)
    record, tables = run(tmp_path, table / table.sum(), sheet)
    regions = tables["regions"]
    assert regions["features"].to_numpy() == pytest.approx(regions["features_without_levelling"].to_numpy())
    assert "reads" not in record["method"]["zh"] and "深度" in zh(record["limits"])


@pytest.mark.parametrize(
    ("groups", "reason"),
    [
        (["a", "a", "b", "b", "b", "b"], "不到两个"),
        (["a"] * 6, "只有 a 一个组"),
        (["a", "a", "a", "b", "b", "c"], "b（2 个）、c（1 个）"),
    ],
)
def test_too_few_samples_say_what_is_missing(tmp_path, groups, reason):
    table, _ = soils(np.random.default_rng(8), [0] * 6)
    record, tables = run(tmp_path, table, pd.DataFrame({"sample": table.columns, "group": groups}))
    assert record["state"] == "not_applicable" and reason in zh(record["limits"]) and not tables


def test_a_small_group_is_left_out_and_cores_of_a_plot_are_one_sample(tmp_path):
    table, sheet = soils(np.random.default_rng(9), ["a"] * 6 + ["b"] * 6 + ["c"] * 2)
    sheet["plot"] = [f"p{i // 2}" for i in range(12)] + ["p6", "p7"]
    record, tables = run(tmp_path, table, sheet, unit="plot")
    assert set(tables["groups"]["group"]) == {"a", "b"} and "c（2 个）" in zh(record["limits"])
    assert tables["features"].filter(like="samples_with_it").to_numpy().max() == 3


def test_the_same_seed_gives_the_same_files(tmp_path):
    table, sheet = soils(np.random.default_rng(10), ["a"] * 8 + ["b"] * 8)
    for name in ("one", "two"):
        run(tmp_path, table, sheet, name)
    for file in (tmp_path / "one").iterdir():
        if file.suffix in (".tsv", ".json"):
            assert file.read_bytes() == (tmp_path / "two" / file.name).read_bytes()


def test_a_count_that_is_not_whole_says_why(tmp_path):
    """Levelling gives expected counts: a reader who sees 3.9 features must be told why."""
    rng = np.random.default_rng(73)
    groups = ["A"] * 5 + ["B"] * 5
    abundance, table = soils(rng, groups, taxa=60, reads=[2000] * 5 + [20000] * 5)
    record, tables = run(tmp_path, abundance, table, group="group")
    assert not all(float(v).is_integer() for v in tables["regions"]["features"])
    assert "个数是期望值" in zh(record["findings"])
    # Two sentences give two numbers for the same thing: one is an expected value, the other a single draw
    assert "加起来和上面的总数略有出入：为了和随机分组比，上面每个样品只抽一次 reads 来数" in zh(
        record["findings"]
    )


def test_a_small_average_of_random_groups_is_not_written_as_none(tmp_path):
    """ "0 at random, 1 here, no reliable difference" would only puzzle the reader."""
    assert [module.average(v) for v in (0, 0.03, 0.4, 2.4, 58.99)] == ["0", "0.03", "0.4", "2.4", "59"]
    rng = np.random.default_rng(3)
    groups = ["A"] * 5 + ["B"] * 5
    abundance, table = soils(rng, groups, taxa=40, reads=4000, missing=[([7], "B")])
    abundance.loc["f7", ["s0", "s1", "s2", "s3", "s4"]] = [9, 14, 11, 8, 12]
    record, tables = run(tmp_path, abundance, table, group="group")
    mean = tables["random_groups"]["random_mean"].iloc[-1]
    said = zh(record["findings"])
    assert mean > 0 and "平均有 0 个" not in said and f"平均也有 {module.average(mean)} 个" in said


def test_a_count_that_rounds_to_a_whole_number_is_left_alone(tmp_path):
    """58.99992 is written 59; a note saying it is not whole would only puzzle the reader."""
    rng = np.random.default_rng(11)
    groups = ["A"] * 6 + ["B"] * 6
    abundance, table = soils(rng, groups, taxa=60, reads=[3000] * 6 + [3300] * 6)
    record, tables = run(tmp_path, abundance, table, group="group")
    shown = tables["regions"]["features"]
    assert not all(float(v).is_integer() for v in shown) and all(abs(v - round(v)) < 0.05 for v in shown)
    assert "个数是期望值" not in zh(record["findings"])
