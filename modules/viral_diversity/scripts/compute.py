"""Descriptive diversity of the viral catalog from one vOTU-by-sample abundance matrix.

Method (one choice, stated in docs/modules/README.md):

* Relative abundance ``p = abundance / sample total``; every quantity below uses ``p``.
* ``observed_votus`` is the number of ``p > 0``; ``shannon`` is ``-sum(p ln p)`` (natural log);
  ``simpson`` is the Gini-Simpson index ``1 - sum(p^2)``.
* Bray-Curtis is ``sum(|p - q|) / 2`` (equal to the abundance form only when totals are equal).
* Ordination is classical PCoA: Gower double-centring of ``-1/2 D^2`` and eigendecomposition.
  Negative eigenvalues are reported as they are; no correction is applied.
* A sample whose total is zero has no composition. Its values are ``NA`` and its state is
  ``not_applicable``; it never enters the distance or ordination of the other samples.

Incidence-based tables (accumulation curve, Chao2 and Jackknife richness, Baselga beta partition,
prevalence and core vOTUs) are defined in ``diversity/incidence.py``; they use the valid samples only
and follow the same ``not_applicable`` rule for zero-total samples.

No sample metadata, grouping or treatment information is read.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "workflow/scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import incidence  # noqa: E402
from lib.contracts import inside, read_bundle, read_json, schema_registry  # noqa: E402
from lib.states import COMPLETED, EMPTY_CANDIDATES, NOT_APPLICABLE, write_status  # noqa: E402
from lib.tables import read_tsv, write_tsv  # noqa: E402

ABUNDANCE_KIND = "abundance_set@1"
AXIS_TOLERANCE = 1e-12
POLICIES = ("breadth_filtered", "primary", "strict", "explicit")
ALPHA_FIELDS = ["sample", "observed_votus", "shannon", "simpson", "total_abundance", "state"]
EIGEN_FIELDS = ["axis", "eigenvalue", "explained_fraction"]
ACCUMULATION_FIELDS = ["n_samples", "votu_mean", "votu_sd", "permutations", "seed"]
RICHNESS_FIELDS = [
    "n_samples",
    "observed_votus",
    "q1",
    "q2",
    "chao2",
    "jackknife1",
    "jackknife2",
    "observed_fraction_of_chao2",
    "new_votu_last_sample",
    "state",
]
MULTISITE_FIELDS = ["n_samples", "beta_sor", "beta_sim", "beta_sne", "state"]
PREVALENCE_FIELDS = [
    "votu",
    "detected_samples",
    "prevalence",
    "mean_relative_abundance",
    "max_relative_abundance",
]
CORE_FIELDS = ["threshold", *PREVALENCE_FIELDS]
CORE_SUMMARY_FIELDS = ["threshold", "n_core_votus", "core_mean_relative_abundance"]


def parse_value(text: str, feature: str, sample: str) -> float:
    """One abundance: a finite number that is not negative. Blank or NA is not zero."""
    try:
        value = float(text)
    except ValueError:
        raise ValueError(f"Non-numeric abundance {text!r} for {feature} in {sample}") from None
    if not math.isfinite(value) or value < 0:
        raise ValueError(f"Abundance must be finite and not negative: {text!r} for {feature} in {sample}")
    return value


def parse_matrix(path: Path) -> tuple[list[str], list[str], np.ndarray]:
    """Return sample names, feature names and a samples-by-features array of abundances."""
    header, rows = read_tsv(path)
    if len(header) < 2:
        raise ValueError(f"{path}: expected a feature column followed by at least one sample column")
    samples = header[1:]
    if any(not name.strip() for name in samples):
        raise ValueError(f"{path}: empty sample column name")
    features: list[str] = []
    values = np.zeros((len(samples), len(rows)), dtype=float)
    for column, row in enumerate(rows):
        feature = row[header[0]]
        if not feature.strip():
            raise ValueError(f"{path}: empty feature identifier")
        features.append(feature)
        for index, sample in enumerate(samples):
            values[index, column] = parse_value(row[sample], feature, sample)
    if len(set(features)) != len(features):
        raise ValueError(f"{path}: duplicate feature identifiers")
    return samples, features, values


def relative_abundance(values: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Row-normalise; rows with a zero total stay zero and are identified through ``totals``."""
    totals = values.sum(axis=1)
    divisor = np.where(totals > 0, totals, 1.0)
    return values / divisor[:, None], totals


def alpha(proportions: np.ndarray) -> tuple[int, float, float]:
    """Observed features, Shannon (natural log) and Gini-Simpson of one composition."""
    present = proportions[proportions > 0]
    shannon = float(-(present * np.log(present)).sum()) + 0.0
    simpson = float(1.0 - (present**2).sum()) + 0.0
    return int(present.size), shannon, simpson


def bray_curtis(proportions: np.ndarray) -> np.ndarray:
    """Square Bray-Curtis matrix on relative abundance; exactly symmetric with a zero diagonal."""
    count = proportions.shape[0]
    distance = np.zeros((count, count), dtype=float)
    for index in range(count):
        distance[index] = np.abs(proportions[index] - proportions).sum(axis=1) / 2.0
    distance = np.triu(distance) + np.triu(distance, 1).T
    np.fill_diagonal(distance, 0.0)
    return distance


def axis_scores(value: float, vector: np.ndarray) -> np.ndarray:
    """Coordinates on one axis. Zero-variance axes are 0; imaginary (negative) axes are undefined."""
    if value > AXIS_TOLERANCE:
        if vector[np.argmax(np.abs(vector))] < 0:
            vector = -vector
        return vector * math.sqrt(value)
    if abs(value) <= AXIS_TOLERANCE:
        return np.zeros(vector.size)
    return np.full(vector.size, np.nan)


def pcoa(distance: np.ndarray, axes: int) -> tuple[np.ndarray, np.ndarray]:
    """Classical PCoA: all eigenvalues (descending) and scores for ``axes`` axes (NaN if absent)."""
    count = distance.shape[0]
    centre = np.eye(count) - np.ones((count, count)) / count
    gram = -0.5 * centre @ (distance**2) @ centre
    values, vectors = np.linalg.eigh((gram + gram.T) / 2.0)
    order = np.argsort(-values, kind="stable")
    values, vectors = values[order], vectors[:, order]
    scores = np.full((count, axes), np.nan)
    for axis in range(min(axes, count)):
        scores[:, axis] = axis_scores(float(values[axis]), vectors[:, axis])
    return scores, values


def finite_or_none(value: float) -> float | None:
    return float(value) if math.isfinite(value) else None


def alpha_rows(samples: list[str], proportions: np.ndarray, totals: np.ndarray) -> list[dict]:
    rows = []
    for index, sample in enumerate(samples):
        row: dict = {"sample": sample, "total_abundance": float(totals[index])}
        if totals[index] > 0:
            observed, shannon, simpson = alpha(proportions[index])
            row.update(observed_votus=observed, shannon=shannon, simpson=simpson, state=COMPLETED)
        else:
            row.update(observed_votus=None, shannon=None, simpson=None, state=NOT_APPLICABLE)
        rows.append(row)
    return rows


def distance_rows(samples: list[str], valid: np.ndarray, distance: np.ndarray) -> list[dict]:
    position = {int(index): place for place, index in enumerate(valid)}
    rows = []
    for left, name in enumerate(samples):
        row: dict = {"sample": name}
        for right, other in enumerate(samples):
            both = left in position and right in position
            row[other] = float(distance[position[left], position[right]]) if both else None
        rows.append(row)
    return rows


def score_rows(samples: list[str], valid: np.ndarray, scores: np.ndarray) -> list[dict]:
    position = {int(index): place for place, index in enumerate(valid)}
    rows = []
    for index, name in enumerate(samples):
        known = index in position
        row: dict = {"sample": name, "state": COMPLETED if known else NOT_APPLICABLE}
        for axis in range(scores.shape[1]):
            row[f"PCoA{axis + 1}"] = finite_or_none(scores[position[index], axis]) if known else None
        rows.append(row)
    return rows


def eigenvalue_rows(values: np.ndarray) -> list[dict]:
    positive_sum = float(values[values > 0].sum())
    return [
        {
            "axis": axis + 1,
            "eigenvalue": float(value),
            "explained_fraction": float(value) / positive_sum if positive_sum > 0 else None,
        }
        for axis, value in enumerate(values)
    ]


def accumulation_rows(presence: np.ndarray, permutations: int, seed: int) -> tuple[list[dict], list[float]]:
    mean, spread = incidence.accumulation(presence, permutations, seed)
    rows = [
        {
            "n_samples": index + 1,
            "votu_mean": float(mean[index]),
            "votu_sd": finite_or_none(spread[index]),
            "permutations": permutations,
            "seed": seed,
        }
        for index in range(mean.size)
    ]
    return rows, [float(value) for value in mean]


def richness_rows(presence: np.ndarray, curve: list[float]) -> list[dict]:
    row = incidence.richness_estimates(presence)
    row["new_votu_last_sample"] = curve[-1] - curve[-2] if len(curve) >= 2 else None
    row["state"] = COMPLETED if presence.shape[0] else NOT_APPLICABLE
    return [row]


def multisite_rows(presence: np.ndarray) -> list[dict]:
    total = incidence.beta_multisite(presence)
    if total is None:
        return [
            {
                "n_samples": presence.shape[0],
                "beta_sor": None,
                "beta_sim": None,
                "beta_sne": None,
                "state": NOT_APPLICABLE,
            }
        ]
    return [{**total, "state": COMPLETED}]


def write_incidence_outputs(outdir, samples, features, values, valid, proportions, settings) -> None:
    """Accumulation, richness estimates, beta partition, prevalence and core tables."""
    presence = incidence.incidence(values[valid])
    permutations, seed, thresholds = settings
    curve_rows, curve = accumulation_rows(presence, permutations, seed) if valid.size else ([], [])
    write_tsv(outdir / "accumulation.tsv", curve_rows, ACCUMULATION_FIELDS)
    write_tsv(outdir / "richness_estimates.tsv", richness_rows(presence, curve), RICHNESS_FIELDS)
    matrices = incidence.beta_partition(presence)
    names = ("beta_sorensen", "beta_turnover", "beta_nestedness")
    for name, matrix in zip(names, matrices):
        write_tsv(outdir / f"{name}.tsv", distance_rows(samples, valid, matrix), ["sample", *samples])
    write_tsv(outdir / "beta_multisite.tsv", multisite_rows(presence), MULTISITE_FIELDS)
    rows = incidence.prevalence_table(features, presence, proportions[valid])
    write_tsv(outdir / "prevalence.tsv", rows, PREVALENCE_FIELDS)
    members, summary = incidence.core_tables(rows, thresholds, int(valid.size), proportions[valid])
    write_tsv(outdir / "core_votus.tsv", members, CORE_FIELDS)
    write_tsv(outdir / "core_summary.tsv", summary, CORE_SUMMARY_FIELDS)


def run(abundance: Path, policy: str, axes: int, outdir: Path, incidence_settings: tuple) -> str:
    """Compute and write every output; return the module state."""
    samples, features, values = parse_matrix(abundance)
    proportions, totals = relative_abundance(values)
    valid = np.flatnonzero(totals > 0)
    distance = bray_curtis(proportions[valid])
    ordinate = valid.size >= 2
    scores, eigenvalues = pcoa(distance, axes) if ordinate else (np.zeros((0, axes)), np.zeros(0))
    score_fields = ["sample", *[f"PCoA{axis + 1}" for axis in range(axes)], "state"]
    write_tsv(outdir / "alpha.tsv", alpha_rows(samples, proportions, totals), ALPHA_FIELDS)
    write_tsv(outdir / "bray_curtis.tsv", distance_rows(samples, valid, distance), ["sample", *samples])
    score_table = score_rows(samples, valid, scores) if ordinate else []
    write_tsv(outdir / "pcoa_scores.tsv", score_table, score_fields)
    write_tsv(outdir / "pcoa_eigenvalues.tsv", eigenvalue_rows(eigenvalues), EIGEN_FIELDS)
    write_incidence_outputs(outdir, samples, features, values, valid, proportions, incidence_settings)
    state = COMPLETED if features else EMPTY_CANDIDATES
    write_status(
        outdir / "status.json",
        state,
        samples=len(samples),
        valid_samples=int(valid.size),
        zero_total_samples=[samples[i] for i in range(len(samples)) if totals[i] <= 0],
        votus=len(features),
        abundance=str(abundance),
        policy=policy,
        ordination=COMPLETED if ordinate else NOT_APPLICABLE,
        pcoa_axes=axes,
        accumulation_permutations=incidence_settings[0],
        accumulation_seed=incidence_settings[1],
        core_thresholds=list(incidence_settings[2]),
        negative_eigenvalues=int((eigenvalues < -AXIS_TOLERANCE).sum()),
    )
    return state


def verify_abundance_set(files, matrix: Path, policy: str) -> None:
    """Validate all bound members and keep the original TPM path for the output record."""
    schema = schema_registry(Path(__file__).resolve().parents[3] / "schemas")[ABUNDANCE_KIND]
    roles = schema["members"]
    if not isinstance(files, dict) or set(files) != {"manifest", *roles}:
        raise ValueError("Abundance set binding must include its manifest and all four members")
    manifest = Path(files["manifest"])
    document = read_json(manifest)
    read_bundle(manifest, schema)
    if document != read_json(manifest):
        raise ValueError(f"{manifest}: abundance set changed during validation")
    for role in roles:
        if Path(files[role]).resolve() != inside(manifest.parent, document["files"][role]):
            raise ValueError(f"{manifest}: bound abundance file differs for {role}")
    if matrix.resolve() != Path(files["tpm"]).resolve():
        raise ValueError("The selected abundance matrix is not the bound TPM member")
    if policy != "explicit" and document["metadata"]["policy"] != policy:
        raise ValueError(f"{manifest}: abundance set policy differs from the selected policy")


def main() -> None:
    parser = argparse.ArgumentParser(description="Descriptive viral diversity from one abundance matrix")
    parser.add_argument("--abundance", type=Path, required=True)
    parser.add_argument("--abundance-set", type=json.loads, help="Bound abundance-set file roles")
    parser.add_argument("--policy", choices=POLICIES, required=True)
    parser.add_argument("--pcoa-axes", type=int, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--accumulation-permutations", type=int, required=True)
    parser.add_argument("--accumulation-seed", type=int, required=True)
    parser.add_argument(
        "--core-thresholds", required=True, help="comma-separated prevalence thresholds in (0, 1]"
    )
    args = parser.parse_args()
    if args.pcoa_axes < 1:
        parser.error("--pcoa-axes must be a positive integer")
    if args.accumulation_permutations < 1:
        parser.error("--accumulation-permutations must be a positive integer")
    try:
        thresholds = [float(text) for text in args.core_thresholds.split(",")]
    except ValueError:
        parser.error("--core-thresholds must be comma-separated numbers")
    if (
        not thresholds
        or any(not 0 < value <= 1 for value in thresholds)
        or len(set(thresholds)) != len(thresholds)
    ):
        parser.error("--core-thresholds must be distinct numbers in (0, 1]")
    settings = (args.accumulation_permutations, args.accumulation_seed, thresholds)
    if args.abundance_set is not None:
        try:
            verify_abundance_set(args.abundance_set, args.abundance, args.policy)
        except (KeyError, OSError, TypeError, ValueError) as exc:
            parser.error(str(exc))
    run(args.abundance, args.policy, args.pcoa_axes, args.outdir, settings)


if __name__ == "__main__":
    main()
