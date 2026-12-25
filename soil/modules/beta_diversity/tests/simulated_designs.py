"""Two questions about how an experiment was laid out, answered on made-up communities.

python simulated_designs.py blocks REPLICATES   how often does the report suspect blocks that nobody declared?
python simulated_designs.py cores REPLICATES    how often do cores of one plot, taken for plots, make a difference?

Communities of 120 taxa; every block holds one plot of every group. ``between`` is the spread of the logarithms of
the taxa from block to block, ``shift`` from group to group and ``plots`` from plot to plot; 0.4 from core to core.
"""

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

spec = importlib.util.spec_from_file_location("beta_diversity", Path(__file__).parents[1] / "run.py")
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def survey(rng, blocks, groups, cores=1, between=0.0, shift=0.0, plots=0.0):
    """Table of counts and table of groups."""
    plot = np.repeat(np.arange(blocks * groups), cores)
    block, group = plot // groups, plot % groups
    logs = np.sort(rng.normal(0, 1.5, 120))[:, None] + rng.normal(0, 0.4, (120, len(plot)))
    for spread, member in ((between, block), (shift, group), (plots, plot)):
        logs += rng.normal(0, spread, (120, member.max() + 1))[:, member]
    shares = np.exp(logs) / np.exp(logs).sum(axis=0)
    names = [f"s{i}" for i in range(len(plot))]
    counts = pd.DataFrame(np.array([rng.multinomial(3000, share) for share in shares.T]).T, columns=names)
    return counts, pd.DataFrame({"group": [f"g{k}" for k in group], "block": [f"b{k}" for k in block]}, names)


def suspected(rng, blocks, groups, between, shift):
    counts, sheet = survey(rng, blocks, groups, 1, between, shift)
    matrices = module.distances(counts.to_numpy(), 3000, 3, 1)
    results = {name: module.analyse(d, sheet["group"], None, 499, 1) for name, d in matrices.items()}
    for result in results.values():
        result["dispersion"].adjusted = result["dispersion"].p
    return bool(module.about_hidden_blocks(results, None))


def differs(counts, sheet, strict):
    """Whether Bray-Curtis distances differ between the groups; ``strict`` makes the cores of a plot one sample."""
    data = module.design.independent_samples(counts, sheet, "group", "block", strict=strict)
    matrix = module.distances(data.abundance.to_numpy(), int(data.abundance.sum().min()), 3, 1)["bray_curtis"]
    return module.permanova.permanova(matrix, data.labels, data.block, 499, 1).p <= 0.05


if __name__ == "__main__":
    what, times, rng = sys.argv[1], int(sys.argv[2]), np.random.default_rng(1)
    if what == "blocks":
        print("blocks groups between shift suspected%")
        for blocks, groups in ((6, 4), (6, 2), (10, 2)):
            for between, shift in ((0, 0), (0.5, 0), (0.5, 0.1), (1, 0), (1, 0.2)):
                hints = sum(suspected(rng, blocks, groups, between, shift) for _ in range(times))
                print(blocks, groups, between, shift, 100 * hints / times, flush=True)
    else:
        print("blocks groups cores plots false%_cores_apart false%_one_per_plot")
        for design in (
            (6, 2, 3, 0),
            (6, 2, 3, 0.2),
            (6, 2, 3, 0.4),
            (5, 4, 3, 0.2),
            (6, 4, 2, 0.4),
            (4, 3, 5, 0.2),
        ):
            blocks, groups, cores, plots = design
            made = [survey(rng, blocks, groups, cores, 0.5, 0, plots) for _ in range(times)]
            false = [
                100 * sum(differs(*tables, strict) for tables in made) / times for strict in (False, True)
            ]
            print(*design, *false, flush=True)
