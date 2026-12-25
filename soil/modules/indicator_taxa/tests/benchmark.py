"""How many true indicators are found, how many false ones, with IndVal standardised and as it is.

    python benchmark.py DATASETS

Every data set has 600 taxa, most of them rare, at 1500 reads per sample, and 10 true indicators per group.
They are found six times as often in their group, or only there (in 80% of its samples), or only there and in
the next group. The table lists, on average over the data sets, how many of the true ones are found, in how many
of these the right groups are named, and which part of all that is found is false. The first row has no true ones.
"""

import importlib.util
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

SOIL = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(SOIL))
from community import design  # noqa: E402

SPEC = importlib.util.spec_from_file_location("indicator_run", Path(__file__).parents[1] / "run.py")
run = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(run)

DESIGNS = ((8, 8), (5, 20), (8, 8, 8), (8, 8, 8, 8), (16, 16, 16, 16), (14, 16, 18, 3))
KINDS = ("none", "six times as much", "only in one group", "only in two groups")


def simulated(sizes, kind, seed, taxa=600, reads=1500):
    """Counts, labels, and for every taxon the groups that it truly indicates."""
    rng = np.random.default_rng((seed, len(sizes), sum(sizes), KINDS.index(kind)))
    group, truth = np.repeat(np.arange(len(sizes)), sizes), [()] * taxa
    weight = np.exp(rng.normal(0, 2, taxa) + rng.normal(0, 0.9, (len(group), taxa)))
    common = rng.permutation(np.argsort(-weight.mean(axis=0))[10:210])
    for k, taxon in enumerate(common[: 0 if kind == "none" else 10 * len(sizes)]):
        home = {k % len(sizes)} | ({(k + 1) % len(sizes)} if kind == "only in two groups" else set())
        truth[taxon], at_home = tuple(sorted(home)), np.isin(group, list(home))
        if kind == "six times as much":
            weight[at_home, taxon] *= 6
        else:
            weight[~at_home | (rng.random(len(group)) > 0.8), taxon] = 0
    weight /= weight.sum(axis=1, keepdims=True)
    counts = np.array([rng.multinomial(reads, w) for w in weight]).T
    names = [f"s{i}" for i in range(len(group))]
    return pd.DataFrame(counts, columns=names), pd.Series([f"g{g}" for g in group], names), truth


def one(job):
    sizes, kind, seed = job
    counts, labels, truth = simulated(sizes, kind, seed)
    kept = counts[(counts > 0).sum(axis=1) >= max(run.LEAST, np.ceil(0.1 * len(labels)))]
    every, rows = design.Relabelings(labels, None, 1999, seed), []
    for standardise in (True, False):
        result = run.indicators(kept / 15, kept > 0, every, True, standardise)
        hits = result[result["q"] <= 0.05]
        real = [truth[f] for f in hits["feature"]]
        named = [run.JOIN.join(every.names[g] for g in groups) for groups in real]
        rows.append(
            {
                "found": sum(map(bool, real)),
                "right groups": (hits["indicates"] == named).sum(),
                "false": sum(not r for r in real),
                "p <= 0.05": (result["p"] <= 0.05).mean(),
            }
        )
    return rows


def main(datasets):
    print(
        "samples\tindicators\tIndVal\tplanted\tfound\tright groups\tfalse, % of found\tp <= 0.05, % of taxa"
    )
    with ProcessPoolExecutor() as pool:
        for sizes in DESIGNS:
            for kind in KINDS:
                if kind == "only in two groups" and len(sizes) < 3:
                    continue
                done = list(pool.map(one, [(sizes, kind, seed) for seed in range(datasets)]))
                for way, name in enumerate(("standardised", "as it is")):
                    mean = pd.DataFrame([rows[way] for rows in done]).mean()
                    false = 100 * mean["false"] / max(mean["found"] + mean["false"], 1e-9)
                    print(
                        " ".join(map(str, sizes)), kind, name, 0 if kind == "none" else 10 * len(sizes),
                        f"{mean['found']:.1f}", f"{mean['right groups']:.1f}", f"{false:.1f}",
                        f"{100 * mean['p <= 0.05']:.1f}", sep="\t", flush=True,
                    )  # fmt: skip


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 40)
