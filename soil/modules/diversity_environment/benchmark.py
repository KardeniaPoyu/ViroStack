"""How often is a relation or a peak reported that is not there, and a real one found? python benchmark.py [RUNS]

The three tables in README.md: depth that follows the factor, relations that only level off, and sites.
"""

import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import run
from community import depth
from community.level import level
from scipy import stats

TRUTHS = {
    "straight": lambda t: t,
    "levels off": lambda t: np.minimum(t, 0.5),
    "saturates": lambda t: 1 - np.exp(-4 * t),
    "peak at half": lambda t: -((2 * t - 1) ** 2),
    "peak at 2/3": lambda t: np.where(t < 0.667, t / 0.667, 1 - 0.7 * (t - 0.667) / 0.333),
    "nothing": lambda t: 0 * t,
}


def reported(indices, factor, place, seed):
    """What the module says about one factor: (found, holds, shape) of every index."""
    table = pd.DataFrame({"factor": factor}, indices.index)
    survey = run.Survey(None, None, place, 999, seed)
    terms = {} if place is None else {k: survey.patterns_of(y.to_numpy(), 0.05) for k, y in indices.items()}
    relations = run.all_relations(indices, table, survey, terms, 0.05)
    relations = run.shapes(relations, indices, table, survey, terms, 0.05)
    return relations["q"] <= 0.05, relations["holds"], relations["shape"]


def depth_follows(job):
    """No relation at all among 1000 taxa, 1500 to 30000 reads. Is one found in the number of taxa in all reads, in
    the number expected in equally many reads (Hurlbert 1971), and in one draw of equally many?"""
    seed, n, deep, noise = job
    rng = np.random.default_rng((seed, n))
    t = rng.uniform(0, 1, n)
    reads = 1500 * 20 ** (t if deep == "at one end" else 1 - abs(2 * t - 1))
    share = np.exp(rng.normal(0, 2.2, 1000)[:, None] + rng.normal(0, noise, (1000, n)))
    counts = pd.DataFrame(rng.multinomial(reads.astype(int), (share / share.sum(axis=0)).T).T)
    drawn = level(counts, None, None, True).drawn(seed)  # may lack a sample that was read far too little
    least = int(drawn.sum().min())
    expected = pd.DataFrame({"richness": [depth.richness(counts[k], least)[0] for k in drawn]}, drawn.columns)
    tables = (run.diversity(counts, True), expected, run.diversity(drawn, True))
    return [reported(x, t[x.index], None, seed)[0].any() for x in tables]


def ends_of_a_parabola(x, y):
    """The usual test: do the slopes of y = a + bx + cx2 at both ends differ in sign, each at p <= 0.05?"""
    z = np.column_stack([np.ones(len(x)), x, x**2])
    inverse = np.linalg.inv(z.T @ z)
    beta = inverse @ z.T @ y
    left = len(x) - 3
    variance = ((y - z @ beta) ** 2).sum() / left
    t = []
    for at in (x.min(), x.max()):
        slope = np.array([0, 1, 2 * at])
        t.append(slope @ beta / np.sqrt(variance * slope @ inverse @ slope))
    return min(t[0], -t[1]) > stats.t.ppf(0.95, left)


def signal(truth, t):
    y = TRUTHS[truth](t)
    return (y - y.mean()) / (y.std() or 1)


def turning(job):
    """One index that the factor explains to the share ``strength``."""
    seed, n, truth, strength = job
    rng = np.random.default_rng((seed, n))
    t = rng.uniform(0, 1, n)
    y = np.sqrt(strength) * signal(truth, t) + rng.normal(0, np.sqrt(1 - strength), n)
    _, _, shape = reported(pd.DataFrame({"richness": y}), t, None, seed)
    return ends_of_a_parabola(t, y), shape[0] == run.PEAK


def sites(job):
    """Plots in sites that differ in the factor and, by chance, in diversity."""
    seed, places, plots, truth = job
    n, rng = places * plots, np.random.default_rng((seed, places))
    of = np.repeat(np.arange(places), plots)
    place = pd.DataFrame(rng.uniform(0, 5, (places, 2))[of] + rng.normal(0, 0.01, (n, 2)))
    t = np.clip(rng.uniform(0, 1, places)[of] + rng.normal(0, 0.06, n), 0, 1)
    y = signal(truth, t) + rng.normal(0, 1, places)[of] + rng.normal(0, 0.6, n)
    found, holds, shape = reported(pd.DataFrame({"richness": y}), t, place, seed)
    return found[0], holds[0], shape[0] == run.PEAK


def main(runs):
    def table(title, head, job, cells):
        print(f"\n{title}\n", *head, sep="\t")
        for cell in cells:
            rates = np.mean(list(pool.map(job, [(i, *cell) for i in range(runs)], chunksize=10)), axis=0)
            print(*cell, *(f"{v:.1%}" for v in rates), sep="\t", flush=True)

    with ProcessPoolExecutor(4) as pool:
        where = ("at one end", "in the middle")
        cells = [(n, deep, noise) for noise in (0, 0.8) for n in (10, 20, 60) for deep in where]
        head = ("samples", "deep", "communities differ by", "all reads", "expected", "used here")
        table("nothing related", head, depth_follows, cells)
        cells = [(n, truth, r2) for r2 in (0.4, 0.8) for truth in TRUTHS for n in (12, 20, 40, 90)]
        cells = [cell for cell in cells if cell[1] != "nothing"]
        table("peak reported", ("samples", "truth", "R2", "parabola", "used here"), turning, cells)
        cells = [
            (places, plots, truth)
            for truth in ("nothing", "levels off", "peak at half")
            for places, plots in ((8, 6), (15, 4), (40, 2))
        ]
        head = ("sites", "plots", "truth", "relation", "beyond space", "peak reported")
        table("samples in sites", head, sites, cells)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 400)
