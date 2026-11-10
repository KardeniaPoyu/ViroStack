"""Design-free incidence-based diversity: accumulation, richness estimators, beta partition, prevalence.

Everything here uses only the presence/absence (abundance > 0) of each vOTU in each valid sample
(a sample with a positive total). No sample metadata or grouping is read. With ``n`` valid samples,
``S`` observed vOTUs and ``Q_k`` the number of vOTUs detected in exactly ``k`` samples:

* Accumulation. ``permutations`` random sample orders (numpy ``default_rng(seed)``); for each order the
  cumulative number of distinct vOTUs after ``1..n`` samples. Reported are the mean and the sample
  standard deviation (ddof = 1) over permutations, as ``vegan::specaccum(method = "random")``.
* Chao2 (bias-corrected when ``Q2 = 0``), as ``vegan::specpool``::

      Chao2 = S + (n - 1)/n * Q1^2 / (2 Q2)            if Q2 > 0
      Chao2 = S + (n - 1)/n * Q1 (Q1 - 1) / 2          if Q2 = 0
* First-order Jackknife: ``Jack1 = S + Q1 (n - 1)/n``.
* Second-order Jackknife: ``Jack2 = S + Q1 (2n - 3)/n - Q2 (n - 2)^2 / (n (n - 1))`` (needs ``n >= 2``).
* Pairwise beta partition (Baselga 2010, incidence). For samples i, j with ``a`` shared vOTUs and
  ``b = S_i - a``, ``c = S_j - a`` unique to each::

      beta_sor = (b + c) / (2a + b + c)                (Sorensen dissimilarity)
      beta_sim = min(b, c) / (a + min(b, c))           (turnover, Simpson dissimilarity)
      beta_sne = beta_sor - beta_sim                   (nestedness-resultant)
* Multi-site totals (Baselga 2010, as ``betapart::beta.multi``), with ``S_T`` the pooled richness,
  sums over sample pairs ``i < j``::

      beta_SIM = sum min(b,c) / (sum min(b,c) + sum_i S_i - S_T)
      beta_SOR = sum (b + c) / (sum (b + c) + 2 (sum_i S_i - S_T))
      beta_SNE = beta_SOR - beta_SIM
* Prevalence is the fraction of valid samples with abundance > 0; mean relative abundance is the
  mean over valid samples of ``abundance / sample total``. A core vOTU at threshold ``t`` has
  prevalence >= ``t``.
"""

from __future__ import annotations

import math

import numpy as np

CORE_EPSILON = 1e-9


def incidence(values: np.ndarray) -> np.ndarray:
    """Samples-by-features boolean presence matrix (abundance > 0)."""
    return values > 0


def frequency_counts(presence: np.ndarray) -> tuple[int, int, int]:
    """Observed vOTUs ``S``, singletons ``Q1`` and doubletons ``Q2`` over the samples."""
    detections = presence.sum(axis=0)
    return int((detections > 0).sum()), int((detections == 1).sum()), int((detections == 2).sum())


def richness_estimates(presence: np.ndarray) -> dict:
    """Observed richness, Q1, Q2, Chao2, Jackknife 1 and 2 for the sample set (``None`` if undefined)."""
    samples = presence.shape[0]
    observed, q1, q2 = frequency_counts(presence)
    row: dict = {"n_samples": samples, "observed_votus": observed, "q1": q1, "q2": q2}
    if samples < 1:
        return {
            **row,
            "chao2": None,
            "jackknife1": None,
            "jackknife2": None,
            "observed_fraction_of_chao2": None,
        }
    scale = (samples - 1) / samples
    chao2 = observed + scale * (q1 * q1 / (2 * q2) if q2 > 0 else q1 * (q1 - 1) / 2)
    jack1 = observed + q1 * scale
    jack2 = None
    if samples >= 2:
        jack2 = (
            observed + q1 * (2 * samples - 3) / samples - q2 * (samples - 2) ** 2 / (samples * (samples - 1))
        )
    row.update(
        chao2=chao2,
        jackknife1=jack1,
        jackknife2=jack2,
        observed_fraction_of_chao2=observed / chao2 if chao2 > 0 else None,
    )
    return row


def accumulation(presence: np.ndarray, permutations: int, seed: int) -> tuple[np.ndarray, np.ndarray]:
    """Mean and sample SD (ddof = 1; NaN for one permutation) of the curve over random sample orders."""
    samples = presence.shape[0]
    detected = presence[:, presence.any(axis=0)]
    rng = np.random.default_rng(seed)
    curves = np.zeros((permutations, samples), dtype=float)
    for run in range(permutations):
        shuffled = detected[rng.permutation(samples)]
        first = np.argmax(shuffled, axis=0)
        curves[run] = np.cumsum(np.bincount(first, minlength=samples))
    spread = curves.std(axis=0, ddof=1) if permutations > 1 else np.full(samples, np.nan)
    return curves.mean(axis=0), spread


def beta_partition(presence: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Square Sorensen, turnover (Simpson) and nestedness matrices; exactly symmetric, zero diagonal."""
    counts = presence.astype(float)
    shared = counts @ counts.T
    richness = np.diag(shared)
    only_left = richness[:, None] - shared
    only_right = richness[None, :] - shared
    low = np.minimum(only_left, only_right)
    total = only_left + only_right
    with np.errstate(divide="ignore", invalid="ignore"):
        sorensen = np.where(total + 2 * shared > 0, total / (2 * shared + total), 0.0)
        turnover = np.where(shared + low > 0, low / (shared + low), 0.0)
    nestedness = sorensen - turnover
    for matrix in (sorensen, turnover, nestedness):
        np.fill_diagonal(matrix, 0.0)
    return sorensen, turnover, nestedness


def beta_multisite(presence: np.ndarray) -> dict | None:
    """Baselga multi-site beta_SIM, beta_SNE and beta_SOR; ``None`` with fewer than two samples."""
    samples = presence.shape[0]
    if samples < 2:
        return None
    counts = presence.astype(float)
    shared = counts @ counts.T
    richness = np.diag(shared)
    upper = np.triu_indices(samples, k=1)
    only_left = (richness[:, None] - shared)[upper]
    only_right = (richness[None, :] - shared)[upper]
    sum_low = float(np.minimum(only_left, only_right).sum())
    sum_all = float((only_left + only_right).sum())
    excess = float(richness.sum() - presence.any(axis=0).sum())
    simpson = sum_low / (sum_low + excess)
    sorensen = sum_all / (sum_all + 2 * excess)
    return {
        "n_samples": samples,
        "beta_sor": sorensen,
        "beta_sim": simpson,
        "beta_sne": sorensen - simpson,
    }


def prevalence_table(features: list[str], presence: np.ndarray, proportions: np.ndarray) -> list[dict]:
    """Per-vOTU detected samples, prevalence, mean and maximum relative abundance over valid samples."""
    samples = presence.shape[0]
    detected = presence.sum(axis=0)
    mean = proportions.mean(axis=0) if samples else np.zeros(len(features))
    top = proportions.max(axis=0) if samples else np.zeros(len(features))
    return [
        {
            "votu": name,
            "detected_samples": int(detected[index]),
            "prevalence": float(detected[index]) / samples if samples else None,
            "mean_relative_abundance": float(mean[index]) if samples else None,
            "max_relative_abundance": float(top[index]) if samples else None,
        }
        for index, name in enumerate(features)
    ]


def core_tables(rows: list[dict], thresholds: list[float], samples: int, proportions: np.ndarray):
    """Core vOTU rows (long: threshold, votu, ...) and a one-row-per-threshold summary."""
    members: list[dict] = []
    summary: list[dict] = []
    for threshold in thresholds:
        needed = math.ceil(threshold * samples - CORE_EPSILON)
        chosen = [i for i, row in enumerate(rows) if samples and row["detected_samples"] >= max(needed, 1)]
        for index in chosen:
            members.append({"threshold": threshold, **rows[index]})
        share = (
            float(proportions[:, chosen].sum(axis=1).mean())
            if samples and chosen
            else (0.0 if samples else None)
        )
        summary.append(
            {
                "threshold": threshold,
                "n_core_votus": len(chosen) if samples else None,
                "core_mean_relative_abundance": share,
            }
        )
    return members, summary
