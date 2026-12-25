"""False positives and power on made-up communities: the tables in README.md.

python benchmark.py [REPLICATES]           the two methods: what they report when nothing differs, and what they miss
python benchmark.py REPLICATES control     the share of differences the control finds, against the true share

Counts are negative binomial around log-normal abundances, with per-sample biological variation, and depth
can differ several-fold between the groups. A changed feature is multiplied in the second group.
"""

import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import control
import numpy as np
import pandas as pd
import run

FEATURES = 200


def community(rng, units, fold, share, sparse, depth_ratio, one_way, blocks=False):
    """(counts, design, truly changed features)."""
    spread = 3.0 if sparse else 1.5
    base = np.exp(rng.normal(0, spread, FEATURES))
    changed = np.zeros(FEATURES, dtype=bool)
    if fold > 1:
        # Features of all abundances but the rarest, as nothing can be said about those.
        pool = np.argsort(base)[FEATURES // 4 :]
        changed[rng.choice(pool, int(share * FEATURES), replace=False)] = True
    sign = np.ones(FEATURES) if one_way else rng.choice([-1, 1], FEATURES)
    second = np.where(changed, base * float(fold) ** sign, base)
    level = np.stack([base] * units + [second] * units, axis=1)
    names = [f"s{i}" for i in range(2 * units)]
    frame = pd.DataFrame({"group": ["a"] * units + ["b"] * units}, index=names)
    if blocks:
        level = level * np.exp(np.tile(rng.normal(0, 0.8, (FEATURES, units)), (1, 2)))
        frame["block"] = [f"p{i}" for i in range(units)] * 2
    level = level * np.exp(rng.normal(0, 0.7, level.shape))
    depth = 20000 * np.exp(rng.normal(0, 0.25, 2 * units))
    depth[units:] *= depth_ratio
    counts = rng.poisson(rng.gamma(5, level / level.sum(axis=0) * depth / 5))
    table = pd.DataFrame(counts, columns=names, index=[f"f{i}" for i in range(FEATURES)], dtype=float)
    return table, frame, pd.Series(changed, index=table.index)


def scenario(number, replicates, options, root):
    """Rates over the replicates of one scenario."""
    rng = np.random.default_rng(1000 + number)
    jobs = []
    for i in range(replicates):
        counts, frame, changed = community(rng, **options)
        counts = counts[run.keep_features(counts, 0.2)[0]]
        folder = root / f"{number}-{i}"
        folder.mkdir()
        run.write_job(folder, counts, frame, [("b", "a")])
        jobs.append((folder, counts, frame, changed))
    run.fit([j[0] for j in jobs], 1, 32)
    rows = []
    for folder, counts, frame, changed in jobs:
        result = run.read_job(folder, counts, frame, 0.05).set_index("feature")
        truth = changed[result.index]
        for method, hits in (
            ("LinDA", result["linda_q"] <= 0.05),
            ("ALDEx2", result["aldex2_q"] <= 0.05),
            ("both", result["support"] == run.BOTH),
        ):
            rows.append(
                {
                    "method": method,
                    "any": bool((hits & ~truth).any()),
                    "fdr": (hits & ~truth).sum() / max(1, hits.sum()),
                    "power": (hits & truth).sum() / truth.sum() if truth.any() else np.nan,
                }
            )
    rates = pd.DataFrame(rows).groupby("method").mean()
    flat = {f"{m} {k}": rates.loc[m, k] for k in ("any", "fdr", "power") for m in ("LinDA", "ALDEx2", "both")}
    return {**options, **flat}


def centred(rng, features, groups, units, fold, share, depth, spread, blocks):
    """Like ``community``, but any number of groups, and a change that leaves a feature's mean as it was.

    A changed feature differs FOLD times between one group and the others, upwards or downwards.
    """
    base = np.exp(rng.normal(0, spread, features))
    level = np.repeat(base[:, None], groups, axis=1)
    changed = np.full(features, -1)
    for f in rng.choice(features, int(share * features), replace=False):
        changed[f] = rng.integers(groups)
        level[f, changed[f]] *= fold if rng.random() < 0.5 else 1 / fold
        level[f] *= base[f] / level[f].mean()
    level = np.repeat(level, units, axis=1)
    names = [f"s{i}" for i in range(groups * units)]
    frame = pd.DataFrame({"group": [f"g{g}" for g in range(groups) for _ in range(units)]}, index=names)
    if blocks:
        level = level * np.exp(np.tile(rng.normal(0, 0.8, (features, units)), (1, groups)))
        frame["block"] = [f"p{i}" for i in range(units)] * groups
    level = level * np.exp(rng.normal(0, 0.7, level.shape))
    reads = depth * np.exp(rng.normal(0, 0.25, groups * units))
    counts = rng.poisson(rng.gamma(5, level / level.sum(axis=0) * reads / 5))
    table = pd.DataFrame(counts, columns=names, index=[f"f{i}" for i in range(features)], dtype=float)
    return table, frame, pd.Series(changed, index=table.index)


def compare_control(number, replicates, options, root):
    """The true share found, and what the control would tell the user, over the replicates of one scenario."""
    rng = np.random.default_rng(3000 + number)
    pairs = [(f"g{a}", f"g{b}") for b in range(options["groups"]) for a in range(b + 1, options["groups"])]
    jobs = []
    for i in range(replicates):
        counts, frame, changed = centred(rng, **options)
        counts = counts[run.keep_features(counts, 0.2)[0]]
        folder = root / f"{number}-{i}"
        folder.mkdir()
        run.write_job(folder, counts, frame, pairs)
        jobs.append((folder, counts, frame, changed))
    run.fit([j[0] for j in jobs], 1, 32)
    settings, rows = {"seed": number, "alpha": 0.05, "mc_samples": 32}, []
    for folder, counts, frame, changed in jobs:
        result = run.read_job(folder, counts, frame, 0.05)
        group = changed[result["feature"]].to_numpy()
        sides = [result[side].str[1:].astype(int).to_numpy() for side in ("numerator", "denominator")]
        differs = (group == sides[0]) | (group == sides[1])
        quiet = result.groupby("feature", sort=False)["support"].agg(lambda s: (s == run.NEITHER).all())
        tries = run.sensitivity(counts, frame, pairs, quiet.index[quiet], settings, folder)
        tries = tries[tries["fold"] == options["fold"]]
        rows.append(
            {
                "zeros": run.no_reads(counts),
                "true": (result["support"] == run.BOTH)[differs].mean(),
                "control": tries["found_both"].sum() / tries["made"].sum(),
                "LinDA true": (result["linda_q"] <= 0.05)[differs].mean(),
                "LinDA control": tries["found_linda"].sum() / tries["made"].sum(),
            }
        )
    table = pd.DataFrame(rows)
    return {**options, **table.mean(), "control sd": table["control"].std()}


def control_table(replicates):
    plain = {"features": 200, "groups": 2, "units": 12, "share": 0.1, "depth": 20000, "spread": 1.5}
    plain["blocks"] = False
    settings = [
        {},
        {"units": 6},
        {"units": 6, "blocks": True},
        {"groups": 3},
        {"share": 0.3},
        {"spread": 3.0},
        {"depth": 1000},
        {"features": 1000, "spread": 3.0},
        {"features": 1000, "depth": 1000},
        {"features": 1000, "depth": 1000, "units": 20},
    ]
    scenarios = [{**plain, **given, "fold": fold} for given in settings for fold in control.FOLDS]
    with tempfile.TemporaryDirectory() as root, ThreadPoolExecutor(4) as pool:
        rows = list(
            pool.map(lambda j: compare_control(j[0], replicates, j[1], Path(root)), enumerate(scenarios))
        )
    print(pd.DataFrame(rows).round(3).to_csv(sep="\t", index=False))


def main(replicates):
    plain = {"units": 6, "fold": 1, "share": 0, "sparse": False, "depth_ratio": 1, "one_way": False}
    scenarios = [
        {**plain, "units": n, "sparse": s, "depth_ratio": d}
        for n in (3, 4, 6, 12)
        for s in (False, True)
        for d in (1, 5)
    ]
    scenarios += [
        {**plain, "units": n, "fold": f, "share": 0.1, "sparse": s, "depth_ratio": d}
        for n in (4, 6, 12)
        for f in (4, 8)
        for s, d in ((False, 1), (True, 1), (True, 5))
    ]
    scenarios += [{**plain, "units": 12, "fold": 4, "share": q, "one_way": True} for q in (0.1, 0.3, 0.5)]
    scenarios += [{**plain, "units": 6, "fold": f, "share": 0.1, "blocks": True} for f in (1, 4)]
    with tempfile.TemporaryDirectory() as root, ThreadPoolExecutor(4) as pool:
        rows = list(
            pool.map(lambda job: scenario(job[0], replicates, job[1], Path(root)), enumerate(scenarios))
        )
    table = pd.DataFrame(rows)
    print(table.round(3).to_csv(sep="\t", index=False))


if __name__ == "__main__":
    (control_table if "control" in sys.argv else main)(int(sys.argv[1]) if len(sys.argv) > 1 else 40)
