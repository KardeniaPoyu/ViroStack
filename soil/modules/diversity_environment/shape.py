"""Does a relation turn within the range that was sampled, or does it only level off?

A quadratic curve has its top inside the range also where the truth rises and then stays level, and calls that a
peak. Here a peak needs two lines: a significant rise before it and a significant fall after it (Simonsohn 2018,
Adv. Methods Pract. Psychol. Sci. 1:538, whose rule for the place of the break is followed). README.md has the
false positives of both.
"""

from dataclasses import dataclass

import numpy as np
from scipy import stats
from scipy.interpolate import BSpline


@dataclass
class Turn:
    """The highest part of a curve that rises and falls (or the lowest of one that falls and rises).

    From ``start`` to ``end`` the curve cannot be told from its extreme, whose value is ``level``. ``before`` and
    ``after`` are the p values of the two slopes, 1 for a slope of the wrong sign, and ``p`` is the larger one.
    """

    p: float
    start: float
    end: float
    level: float
    before: float = 1.0
    after: float = 1.0


def places(values):
    """Ranks scaled to 0..1: a factor on a log scale and the same factor as it is then give the same answer."""
    return (stats.rankdata(values) - 0.5) / len(values)


class Smooth:
    """A smooth curve through y at ``x`` within 0..1: P-spline (Eilers & Marx 1996), its penalty by GCV."""

    def __init__(self, x, size=10):
        n, levels = len(x), np.unique(x)
        if len(levels) < 5:
            of = (x[:, None] == levels).astype(float)
            self.hats = [of @ np.linalg.pinv(of)]
        else:
            size = min(size, len(levels))
            knots = np.r_[[0.0] * 3, np.linspace(0, 1, size - 2), [1.0] * 3]
            of = BSpline.design_matrix(x, knots, 3).toarray()
            bend = np.diff(np.eye(size), 2, axis=0)
            hats = [
                np.linalg.solve(of.T @ of + k * bend.T @ bend, of.T) for k in 10.0 ** np.arange(-3, 5.1, 0.5)
            ]
            hats = [of @ part for part in hats]
            # Enough to rise, level off and fall; a freer curve follows single samples
            self.hats = [hat for hat in hats if np.trace(hat) <= min(5.0, max(3.0, n / 5))] or hats[-1:]

    def __call__(self, y):
        """(values at the samples, their standard errors)."""
        n, best = len(y), None
        for hat in self.hats:
            left = n - np.trace(hat)
            squares = ((y - hat @ y) ** 2).sum()
            score = squares / left**2 if left > 0 else np.inf
            if best is None or score < best[0]:
                best = score, hat, squares / max(left, 1e-9)
        _, hat, variance = best
        return hat @ y, np.sqrt(np.maximum(np.diag(hat), 0) * variance)


def slopes(x, y, at, held):
    """(t before the break, t after it, degrees of freedom); each line in turn has the break among its samples.

    ``held`` are columns to allow for. The errors are those of HC3, so that samples may vary more in one part of
    the range than in another.
    """
    found = []
    for before in (x <= at, x < at):
        z = [np.ones(len(x)), np.where(before, x - at, 0), np.where(before, 0, x - at), ~before, held]
        z = np.column_stack(z)
        inverse = np.linalg.pinv(z.T @ z)
        beta = inverse @ z.T @ y
        reach = np.einsum("ij,jk,ik->i", z, inverse, z)
        weight = ((y - z @ beta) / np.maximum(1 - reach, 1e-6)) ** 2
        error = np.sqrt(np.maximum(np.diag(inverse @ (z.T * weight) @ z @ inverse), 0))
        found.append(np.divide(beta, error, out=np.zeros(z.shape[1]), where=error > 1e-12))
    return found[0][1], found[1][2], len(x) - z.shape[1]


def turns(x, y, smooth, held=None):
    """{"peak": Turn, "valley": Turn}: those that the smooth curve shows with enough samples on both sides.

    With spatial patterns ``held`` the slopes must stand without and with them.
    """
    enough = max(4, 0.1 * len(x))  # a line through two or three samples fits them too well to be tested
    inside = np.array([(x <= at).sum() >= enough and (x >= at).sum() >= enough for at in x])
    found, none = {}, np.zeros((len(x), 0))
    for kind, sign in (("peak", 1.0), ("valley", -1.0)):
        fitted, error = smooth(sign * y)
        top = fitted[inside].max(initial=-np.inf)
        ends = max(fitted[x.argmin()], fitted[x.argmax()])
        if top - ends <= 0.1 * np.ptp(fitted):
            continue
        flat = np.unique(x[inside & (fitted + error >= top)])
        result = found[kind] = Turn(1.0, flat[0], flat[-1], sign * top)
        first, second, left = slopes(x, sign * y, np.median(flat), none)
        if left < 1 or abs(first) + abs(second) == 0:
            continue
        # Toward the end of the stronger line, which leaves more samples to the weaker one
        share = abs(second) / (abs(first) + abs(second))
        at = np.quantile(flat, share, method="closest_observation")
        sides = []
        for columns in [none] if held is None or not held.shape[1] else [none, held]:
            first, second, left = slopes(x, sign * y, at, columns)
            sides.append([2 * stats.t.sf(t, left) if left > 0 and t > 0 else 1.0 for t in (first, -second)])
        result.before, result.after = (float(max(side)) for side in zip(*sides))
        result.p = max(result.before, result.after)
    return found
