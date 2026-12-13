#!/usr/bin/env python3
"""Analytic rho-fiber reduction for the two direct V5 polytopes.

The interval formula is exact (up to floating evaluation).  Sobol integration
over the remaining exponent simplex is finite numerical evidence, not a
distribution theorem or a certified quadrature bound.
"""

from __future__ import annotations

import argparse
import math
import statistics

import numpy as np
from scipy.special import spence
from scipy.stats import qmc

import chen_v5_factorization_coverage as reference


B = 8.0 / 87.0
LEVEL = 153.0 / 256.0
THETA = 7.0 / 32.0


def li2(value: np.ndarray | float) -> np.ndarray:
    """Real dilogarithm Li_2(value) on the interval used here."""
    return spence(1.0 - np.asarray(value))


def q_antiderivative(rho: np.ndarray | float) -> np.ndarray:
    """Antiderivative of log(2-3 rho)/(rho(1-rho))."""
    rho = np.asarray(rho)
    one_minus = 1.0 - rho
    return (
        math.log(2.0) * np.log(rho)
        - li2(1.5 * rho)
        - math.log(3.0) * np.log(one_minus)
        - 0.5 * np.log(one_minus) ** 2
        - li2(1.0 / (3.0 * one_minus))
    )


def candidate_upper(h: np.ndarray, y: np.ndarray,
                    z: np.ndarray) -> np.ndarray:
    """Largest rho allowed by the union of polytopes A and B."""
    common = 1.0 + 2.0 * THETA
    upper_a2 = (1.0 - y - 2.0 * z) / 2.0
    upper_a4 = (
        2.0 - THETA - h - (5.0 - 2.0 * THETA) * y
        - (2.0 + 2.0 * THETA) * z
    ) / common
    upper_a = np.minimum(upper_a2, upper_a4)

    upper_b2 = (1.0 - z - 2.0 * y) / 2.0
    upper_b3 = 2.0 - THETA - h - 5.0 * z - 2.0 * y
    upper_b4 = (
        2.0 - THETA - h - (5.0 - 2.0 * THETA) * z
        - (2.0 + 2.0 * THETA) * y
    ) / common
    upper_b = np.minimum(np.minimum(upper_b2, upper_b3), upper_b4)
    return np.maximum(upper_a, upper_b)


def fiber_intervals(first_three: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return lower/upper endpoints of the at most three rho intervals."""
    count = len(first_three)
    lower = np.empty((count, 3))
    upper = np.empty((count, 3))
    for index in range(3):
        others = [j for j in range(3) if j != index]
        h = first_three[:, index]
        y = first_three[:, others[0]]
        z = first_three[:, others[1]]
        lower[:, index] = np.maximum(B, h)
        cell_upper = (first_three[:, index + 1]
                      if index < 2 else np.full(count, 0.25))
        upper[:, index] = np.minimum(
            cell_upper, np.minimum(0.25, candidate_upper(h, y, z))
        )
    return lower, upper


def covered_mass(first_three: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return uniform rho length and exact q-weight mass of every fiber."""
    lower, upper = fiber_intervals(first_three)
    valid = upper > lower
    lengths = np.where(valid, upper - lower, 0.0).sum(axis=1)
    masses = np.where(
        valid, q_antiderivative(upper) - q_antiderivative(lower), 0.0
    ).sum(axis=1)
    return lengths, masses


def one_run(power: int, seed: int) -> tuple[float, float]:
    sampler = qmc.Sobol(d=6, scramble=True, seed=seed)
    sample = sampler.random_base2(power)
    exponentials = -np.log(np.clip(sample[:, :5],
                                   np.finfo(float).tiny, 1.0))
    simplex = exponentials / exponentials.sum(axis=1, keepdims=True)
    exponents = np.sort(1.0 / 6.0 + simplex / 6.0, axis=1)
    main = exponents[:, :3].sum(axis=1) <= LEVEL

    lengths, masses = covered_mass(exponents[:, :3])
    p_weight = 1.0 / np.prod(exponents, axis=1)
    total_mass = float(q_antiderivative(1.0 / 3.0)
                       - q_antiderivative(B))
    unweighted = float(lengths[main].sum()
                       / ((1.0 / 3.0 - B) * main.sum()))
    weighted = float((p_weight[main] * masses[main]).sum()
                     / (p_weight[main].sum() * total_mass))

    # Independent pointwise guard against an algebra or implementation error.
    rho = B + (1.0 / 3.0 - B) * sample[:, 5]
    full = reference.feasible_full(exponents[:, :3], rho, 0.0)
    lower, upper = fiber_intervals(exponents[:, :3])
    by_fiber = ((rho[:, None] >= lower) & (rho[:, None] <= upper)).any(axis=1)
    if not np.array_equal(full, by_fiber):
        raise AssertionError("rho-fiber formula disagrees with 27 assignments")
    return unweighted, weighted


def mean_se(values: list[float]) -> tuple[float, float]:
    return (statistics.fmean(values),
            statistics.stdev(values) / math.sqrt(len(values)))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--power", type=int, default=20)
    parser.add_argument("--replicates", type=int, default=8)
    parser.add_argument("--seed", type=int, default=20261213)
    args = parser.parse_args()

    raw: list[float] = []
    weighted: list[float] = []
    for j in range(args.replicates):
        u, w = one_run(args.power, args.seed + j)
        raw.append(u)
        weighted.append(w)
        print(f"replicate={j},unweighted={u:.9f},weighted={w:.9f}")
    um, ue = mean_se(raw)
    wm, we = mean_se(weighted)
    print(f"points_per_replicate={2**args.power}")
    print(f"unweighted_mean={um:.9f},replicate_se={ue:.3g}")
    print(f"weighted_mean={wm:.9f},replicate_se={we:.3g}")


if __name__ == "__main__":
    main()
