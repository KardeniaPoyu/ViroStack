"""The module end to end: distances by hand, depth taken out, verdicts that say what they rest on."""

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

FOLDER = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("beta_diversity", FOLDER / "run.py")
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
sys.path.insert(0, str(Path(__file__).parent))
import simulated_designs  # noqa: E402


def run(tmp_path, table, groups, **settings):
    table, groups, out = pd.DataFrame(table), pd.DataFrame(groups), tmp_path / "out"
    table.index = [f"f{i}" for i in range(len(table))]
    table.to_csv(tmp_path / "abundance.tsv", sep="\t", index_label="feature")
    groups.to_csv(tmp_path / "groups.tsv", sep="\t", index=False)
    given = [f"abundance={tmp_path / 'abundance.tsv'}", f"groups={tmp_path / 'groups.tsv'}"]
    argv = [part for text in given for part in ("--input", text)] + ["--out", str(out)]
    for name, value in settings.items():
        argv += ["--set", f"{name}={json.dumps(value)}"]
    module.main(argv)
    record = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    tables = {path.stem: pd.read_csv(path, sep="\t") for path in out.glob("*.tsv")}
    return record, tables


def zh(items):
    return " ".join((item.get("text") or item)["zh"] for item in items)


def community(rng, sizes, reads=4000, shift=0.0, spread=(0.4, 0.4, 0.4), blocks=None):
    """Samples of 120 taxa. From group to group 40 taxa trade places (``shift`` of the way)."""
    base = np.sort(rng.normal(0, 1.5, 120))
    order = rng.permutation(120)
    columns, reads = {}, np.broadcast_to(reads, sum(sizes))
    group = np.repeat(np.arange(len(sizes)), sizes)
    for i, g in enumerate(group):
        logs = base[order].copy()
        moved = logs[:40].copy()
        logs[:40] = (1 - shift * (g > 0)) * moved + shift * (g > 0) * np.roll(moved, 7 * g)
        logs += rng.normal(0, spread[g], 120) + (0 if blocks is None else blocks[:, i])
        columns[f"S{i + 1}"] = rng.multinomial(reads[i], np.exp(logs) / np.exp(logs).sum())
    return columns, {"sample": list(columns), "group": [f"g{g}" for g in group]}


def test_distances_by_hand(tmp_path):
    table = {"S1": [6, 2, 2, 0], "S2": [2, 6, 0, 2], "S3": [5, 5, 0, 0]}
    _, tables = run(tmp_path, table, {"sample": list(table), "group": ["a", "a", "b"]})
    # Equal totals, so nothing is drawn. Sum of smaller shares S1, S2: .2 + .2 = .4.
    pair = {k: tables[f"distance_{k}"].set_index("sample") for k in ("bray_curtis", "jaccard", "aitchison")}
    assert pair["bray_curtis"].loc["S1", "S2"] == pytest.approx(0.6)
    assert pair["bray_curtis"].loc["S1", "S3"] == pytest.approx(1 - (0.5 + 0.2))
    assert pair["jaccard"].loc["S1", "S2"] == pytest.approx(1 - 2 / 4)
    assert pair["jaccard"].loc["S1", "S3"] == pytest.approx(1 - 2 / 3)
    logs = np.log(np.array([[7, 3, 3, 1], [3, 7, 1, 3]]))
    centred = logs - logs.mean(axis=1, keepdims=True)
    assert pair["aitchison"].loc["S1", "S2"] == pytest.approx(np.linalg.norm(centred[0] - centred[1]))
    assert all(np.allclose(np.diag(d), 0) and np.allclose(d, d.T) for d in pair.values())


def test_averaged_distances_equal_vegans_avgdist():
    # avgdist(t(counts), sample = 414, iterations = 2000, dmethod = "bray"), rows 1-3 of tests/reference.
    folder = FOLDER.parents[1] / "tests/reference"
    counts = module.c.read_abundance(folder / "counts.tsv", counts=True)
    expected = json.loads((folder / "avgdist.json").read_text())
    found = module.distances(counts.to_numpy().astype(np.int64), 414, 300, 1)
    for measure, values in expected.items():
        off = (found[measure][np.triu_indices(15, 1)] - values) / np.mean(values)
        assert abs(off.mean()) < 0.004 and np.abs(off).max() < 0.035, measure  # both are random averages


def test_a_difference_in_depth_alone_is_not_a_difference_in_composition():
    rng = np.random.default_rng(1)
    labels, levelled, raw = pd.Series(["a"] * 6 + ["b"] * 6), np.zeros(3), 0
    for i in range(40):
        table = np.column_stack(list(community(rng, (6, 6), [1000] * 6 + [30000] * 6)[0].values()))
        found = module.distances(table, 1000, 10, i)
        levelled += [
            module.permanova.permanova(found[m], labels, permutations=199).p < 0.05 for m in module.MEASURES
        ]
        plain = module.squareform(module.between(table.astype(float), "jaccard"))
        raw += module.permanova.permanova(plain, labels, permutations=199).p < 0.05
    assert raw == 40 and levelled.max() <= 6  # 2 expected by chance


def test_a_shift_is_found_and_put_down_to_composition(tmp_path):
    rng = np.random.default_rng(2)
    record, tables = run(tmp_path, *community(rng, (6, 6, 6), shift=1.0), draws=5)
    overall = tables["permanova"].query("comparison == 'all groups'")
    assert (overall["p_adjusted"] < 0.001).all() and (overall["R2"] > 0.2).all()
    assert (tables["permanova"].query("comparison != 'all groups'")["p_adjusted"] < 0.05).all()
    text = zh(record["findings"])
    assert "三种距离都检出差别" in text and "更可能来自组成本身" in text
    assert "三种距离都一样）：每两组之间都不同" in text and len(record["findings"]) == 3
    assert tables["coordinates"].groupby(["distance", "method"]).size().eq(18).all()


def test_a_difference_in_spread_is_not_sold_as_a_shift(tmp_path):
    rng = np.random.default_rng(3)
    record, tables = run(tmp_path, *community(rng, (4, 12), spread=(1.2, 0.3)), draws=5)
    assert (tables["dispersion"]["p"] < 0.05).all()
    found = record["findings"][0]["values"]
    assert sum(found[m]["p_adjusted"] < 0.05 for m in module.MEASURES) >= 2
    told = record["findings"][1]["text"]["zh"]
    assert "上面的显著可能来自离散度" in told and "不能当证据" in told and "g0 的样品彼此差得最多" in told
    record, tables = run(tmp_path, *community(rng, (4, 12), spread=(0.3, 1.2)), draws=5)
    assert (tables["permanova"]["p"] > 0.05).all() and "可能漏掉真实的差异" in zh(record["findings"])


def test_too_few_samples_for_any_p_value_is_said(tmp_path):
    rng = np.random.default_rng(4)
    record, tables = run(tmp_path, *community(rng, (3, 3), shift=1.0), draws=2)
    row = tables["permanova"].iloc[0]
    assert row["state"] == "too_few_permutations" and row["smallest_possible_p"] == pytest.approx(0.1)
    text = zh(record["findings"])
    assert "只有 20 种排法" in text and "每组再加 1 个独立样品" in text and "不同" not in text
    assert len(record["findings"]) == 1 and "不等于由分组因素造成" not in zh(record["limits"])
    table, groups = community(rng, (5, 5), shift=1.0)
    record, tables = run(tmp_path, table, groups | {"site": list("vwxyz") * 2}, draws=2, block="site")
    assert "再加 1 个区组" in zh(record["findings"])  # five pairs: 2 of 32 ways, p >= 0.0625


@pytest.mark.parametrize("blocked", [False, True])
def test_the_share_that_chance_alone_gives(blocked):
    """12% of the variation says little until the reader knows that any four groups of 51 samples get 6%."""
    rng = np.random.default_rng(14)
    labels = pd.Series(np.repeat(["a", "b", "c"], [4, 8, 4]) if not blocked else list("abc") * 6)
    block = pd.Series(np.repeat(list("uvwxyz"), 3)) if blocked else None
    points = rng.normal(0, 1, (len(labels), 5)) + (
        rng.normal(0, 1, (6, 5))[np.repeat(range(6), 3)] if blocked else 0
    )
    distance = module.squareform(module.pdist(points))
    dealt = []
    for _ in range(400):
        order = np.concatenate([rng.permutation(np.arange(3 * k, 3 * k + 3)) for k in range(6)])
        order = order if blocked else rng.permutation(len(labels))
        shuffled = labels.iloc[order].reset_index(drop=True)
        dealt.append(module.permanova.permanova(distance, shuffled, block, 99).r2)
    test = module.permanova.permanova(distance, labels, block, 99)
    assert module.words.by_chance(test) == pytest.approx(np.mean(dealt), abs=0.01)


def verdicts(**adjusted):
    """Results as ``analyse`` gives them, with the p values chosen."""
    test = module.permanova.Test
    return {
        m: {
            "overall": test("tested", 20, df1=1, df2=18, r2=0.1, p=p[0], adjusted=p[1]),
            "dispersion": test("tested", 20, p=0.5),
            "pairs": {},
        }
        for m, p in adjusted.items()
    }


def test_distances_that_disagree_are_told_apart():
    labels = pd.Series(["a"] * 10 + ["b"] * 10)
    results = verdicts(bray_curtis=(0.01, 0.03), jaccard=(0.04, 0.06), aitchison=(0.4, 0.4))
    text = module.words.about_all(results, labels, False)["text"]["zh"]
    assert (
        "和用哪种距离有关：Bray-Curtis p = 0.030，检出差别；Jaccard p = 0.060，Aitchison p = 0.40，没有检出"
        in text
    )
    assert "Jaccard（p = 0.040）单看是显著的" in text and "占 5%" in text
    results = verdicts(bray_curtis=(0.3, 0.4), aitchison=(0.4, 0.4))
    text = module.words.about_all(results, labels, False)["text"]["zh"]
    assert "没有检出各组的群落组成有差别：两种距离都没有" in text and "不等于各组相同" in text


def test_labels_move_inside_blocks_only(tmp_path):
    rng = np.random.default_rng(5)
    sites = np.tile(rng.normal(0, 1.5, (120, 7)), 2)
    table, groups = community(rng, (7, 7), shift=0.5, blocks=sites)
    groups["site"] = [f"site {i}" for i in range(7)] * 2
    _, blocked = run(tmp_path, table, groups, block="site", draws=5)
    record, plain = run(tmp_path, table, groups, draws=5)
    assert (blocked["permanova"]["permutations"] == 2**7).all()
    assert (blocked["permanova"]["p"] < 0.05).all() and (plain["permanova"]["p"] > 0.05).all()
    assert "--set block=site" in zh(record["limits"])


@pytest.mark.parametrize("blocked", [False, True])
def test_without_a_difference_few_reports_claim_one(blocked):
    rng, runs = np.random.default_rng(6), 80
    labels = pd.Series(np.repeat(["a", "b", "c"], 5))
    block = pd.Series(list("vwxyz") * 3) if blocked else None
    single, wrong = np.zeros(3), 0
    for i in range(runs):
        sites = np.tile(rng.normal(0, 1, (120, 5)), 3) if blocked else None
        reads = rng.integers(500, 4000, 15)
        table = np.column_stack(list(community(rng, (5, 5, 5), reads, blocks=sites)[0].values()))
        found = module.distances(table, reads.min(), 5, i)
        p = np.array([module.permanova.permanova(d, labels, block, 199, i).p for d in found.values()])
        single += p < 0.05
        wrong += (module.c.adjust_pvalues(p) < 0.05).any()
    assert (single / runs).max() < 0.125 and wrong / runs < 0.125  # nominal 0.05, standard error 0.024


def test_pairs_of_plots_that_nobody_mentioned_are_suspected(tmp_path):
    """Published plots in six pairs gave p = 0.999 between four treatments, and 0.49 with the pair as a block."""
    rng = np.random.default_rng(5)
    pair, treatment = np.repeat(np.arange(6), 4), np.tile(np.arange(4), 6)
    effect = rng.normal(0, 1, (120, 6))[:, pair] + rng.normal(0, 0.2, (120, 4))[:, treatment]
    logs = np.sort(rng.normal(0, 1.5, 120))[:, None] + effect + rng.normal(0, 0.4, (120, 24))
    shares = np.exp(logs) / np.exp(logs).sum(axis=0)
    table = {f"S{i}": rng.multinomial(3000, shares[:, i]) for i in range(24)}
    groups = {"sample": list(table), "group": [f"t{k}" for k in treatment]}
    record, tables = run(tmp_path, table, groups, group="group")
    assert tables["permanova"].query("comparison == 'all groups'")["p"].median() > 0.99
    assert "比随便凑成一组的还不像" in record["limits"][0]["zh"] and "--set block=列名" in zh(
        record["limits"]
    )
    groups["pair"] = [f"p{k}" for k in pair]
    record, tables = run(tmp_path, table, groups, group="group", block="pair")
    assert tables["permanova"].query("comparison == 'all groups'")["p"].median() < 0.01
    assert "随便凑成一组" not in zh(record["limits"])


def test_even_samples_are_not_suspected_of_hidden_blocks():
    rng = np.random.default_rng(6)
    assert sum(simulated_designs.suspected(rng, 6, 4, 0, 0) for _ in range(40)) <= 3
    assert sum(simulated_designs.suspected(rng, 6, 4, 1, 0) for _ in range(10)) >= 8


def test_fractions_leave_jaccard_out(tmp_path):
    rng = np.random.default_rng(7)
    table, groups = community(rng, (4, 4))
    record, tables = run(tmp_path, {k: x / x.sum() for k, x in table.items()}, groups)
    assert set(tables["permanova"]["distance"]) == {"bray_curtis", "aitchison"}
    assert "Jaccard 不适用" in zh(record["limits"]) and not (tmp_path / "out/distance_jaccard.tsv").exists()


@pytest.mark.parametrize(
    "sizes, reason", [((5,), "只有 g0 一个组"), ((2, 1), "g0（2 个）、g1（1 个）"), ((1, 1), "g1")]
)
def test_designs_without_a_comparison(tmp_path, sizes, reason):
    record, tables = run(tmp_path, *community(np.random.default_rng(8), sizes), draws=2)
    assert record["state"] == "not_applicable" and record["findings"] == [] and reason in zh(record["limits"])
    assert (tables["permanova"]["state"] == "too_few_samples").all() and tables["permanova"]["p"].isna().all()


def test_the_same_taxa_everywhere_leave_jaccard_nothing_to_compare(tmp_path):
    table = {f"S{i}": [500 + 30 * i, 400, 300 + 7 * i * i] for i in range(8)}
    record, tables = run(tmp_path, table, {"sample": list(table), "group": list("aaaabbbb")}, draws=2)
    states = tables["permanova"].set_index("distance")["state"]
    assert states["jaccard"] == "no_variation" and states["bray_curtis"] == "tested"
    assert "所有样品之间的距离都是 0" in zh(record["findings"])
