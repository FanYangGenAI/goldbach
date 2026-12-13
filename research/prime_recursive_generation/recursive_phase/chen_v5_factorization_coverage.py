#!/usr/bin/env python3
"""QMC coverage audit for explicit Lichtman modulus factorizations.

This samples the five-factor exponent simplex and the small factor rho of the
three-factor exchange endpoint.  It tests all 3**3 assignments of the three
exposed modulus primes to the factors (a,b,c) in Lichtman's conditions (6.3).
The output is finite numerical evidence, not a distribution theorem.
"""

from __future__ import annotations

import argparse
import itertools
import math
import statistics

import numpy as np
from scipy.stats import qmc


B = 8.0 / 87.0
LEVEL = 153.0 / 256.0
SPECTRAL_THETA = 7.0 / 32.0
BIN_EDGES = np.array([B, 0.1, 0.125, 1.0 / 6.0, 0.2, 0.225,
                      0.25, 0.275, 0.3, 1.0 / 3.0])


def assignment_matrices() -> list[np.ndarray]:
    matrices: list[np.ndarray] = []
    for assignment in itertools.product(range(3), repeat=3):
        matrix = np.zeros((3, 3))
        for factor, group in enumerate(assignment):
            matrix[factor, group] = 1.0
        matrices.append(matrix)
    return matrices


ASSIGNMENTS = assignment_matrices()


def satisfies(u: np.ndarray, v: np.ndarray, w: np.ndarray,
              rho: np.ndarray, margin: float) -> np.ndarray:
    """Test the four exponent inequalities for vector inputs."""
    base = SPECTRAL_THETA + rho + u + 5.0 * v + 2.0 * w
    return (
        (u <= rho - margin)
        & (2.0 * rho + v + 2.0 * w <= 1.0 - margin)
        & (base <= 2.0 - margin)
        & (base + 2.0 * SPECTRAL_THETA * (rho + w - v)
           <= 2.0 - margin)
    )


def feasible_full(first_three: np.ndarray, rho: np.ndarray,
                  margin: float) -> np.ndarray:
    """Reference implementation: enumerate all 27 assignments."""
    covered = np.zeros(len(rho), dtype=bool)
    for matrix in ASSIGNMENTS:
        grouped = first_three @ matrix
        u, v, w = grouped[:, 0], grouped[:, 1], grouped[:, 2]
        covered |= satisfies(u, v, w, rho, margin)
    return covered


def feasible_reduced(first_three: np.ndarray, rho: np.ndarray,
                     margin: float) -> np.ndarray:
    """Test only the three undominated assignments from the reduction lemma."""
    covered = np.zeros(len(rho), dtype=bool)
    eligible = first_three <= (rho - margin)[:, None]
    for index in range(3):
        active = eligible[:, index]
        if index < 2:
            active &= ~eligible[:, index + 1:].any(axis=1)
        others = [j for j in range(3) if j != index]
        u = first_three[:, index]
        y = first_three[:, others[0]]
        z = first_three[:, others[1]]
        candidates = ((y + z, np.zeros(len(rho))), (y, z), (z, y))
        for v, w in candidates:
            covered |= active & satisfies(u, v, w, rho, margin)
    return covered


def one_run(power: int, seed: int, margin: float) -> tuple[float, float, np.ndarray]:
    sampler = qmc.Sobol(d=6, scramble=True, seed=seed)
    sample = sampler.random_base2(power)
    exponentials = -np.log(np.clip(sample[:, :5],
                                   np.finfo(float).tiny, 1.0))
    z = exponentials / exponentials.sum(axis=1, keepdims=True)
    exponents = np.sort(1.0 / 6.0 + z / 6.0, axis=1)
    rho = B + (1.0 / 3.0 - B) * sample[:, 5]

    main = exponents[:, :3].sum(axis=1) <= LEVEL
    full = feasible_full(exponents[:, :3], rho, margin)
    reduced = feasible_reduced(exponents[:, :3], rho, margin)
    if not np.array_equal(full, reduced):
        raise AssertionError("three-candidate reduction disagrees with 27 assignments")
    covered = reduced & main
    p_weight = 1.0 / np.prod(exponents, axis=1)
    q_weight = np.log(2.0 - 3.0 * rho) / (rho * (1.0 - rho))
    weight = p_weight * q_weight

    unweighted_fraction = float(covered.sum() / main.sum())
    weighted_fraction = float(weight[covered].sum() / weight[main].sum())

    bin_fractions = np.full(len(BIN_EDGES) - 1, np.nan)
    for j, (lo, hi) in enumerate(zip(BIN_EDGES[:-1], BIN_EDGES[1:])):
        in_bin = main & (rho >= lo) & (rho < hi)
        if in_bin.any():
            bin_fractions[j] = weight[covered & in_bin].sum() / weight[in_bin].sum()
    return unweighted_fraction, weighted_fraction, bin_fractions


def mean_se(values: list[float]) -> tuple[float, float]:
    mean = statistics.fmean(values)
    error = (statistics.stdev(values) / math.sqrt(len(values))
             if len(values) > 1 else float("nan"))
    return mean, error


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--power", type=int, default=20)
    parser.add_argument("--replicates", type=int, default=8)
    parser.add_argument("--seed", type=int, default=20261213)
    parser.add_argument("--margin", type=float, default=0.0,
                        help="subtract this exponent margin from every inequality")
    args = parser.parse_args()

    raw: list[float] = []
    weighted: list[float] = []
    bins: list[np.ndarray] = []
    for j in range(args.replicates):
        u, w, binned = one_run(args.power, args.seed + j, args.margin)
        raw.append(u)
        weighted.append(w)
        bins.append(binned)
        print(f"replicate={j},unweighted={u:.9f},weighted={w:.9f}")

    um, ue = mean_se(raw)
    wm, we = mean_se(weighted)
    print(f"margin={args.margin:.6g},points_per_replicate={2**args.power}")
    print(f"unweighted_mean={um:.9f},replicate_se={ue:.3g}")
    print(f"weighted_mean={wm:.9f},replicate_se={we:.3g}")
    bin_mean = np.nanmean(np.vstack(bins), axis=0)
    for lo, hi, value in zip(BIN_EDGES[:-1], BIN_EDGES[1:], bin_mean):
        print(f"rho_bin=[{lo:.9f},{hi:.9f}),weighted_coverage={value:.9f}")


if __name__ == "__main__":
    main()
