#!/usr/bin/env python3
"""Exact-volume and QMC audit of the V5 region beyond level 153/256.

The base measure is uniform four-dimensional volume on
    a_i >= 1/6, sum_i a_i = 1.
The prime-tuple logarithmic model additionally has density
    1 / product_i a_i.

The Euclidean fraction is computed exactly.  The logarithmically weighted
fraction is a reproducible numerical audit, not a proved counting asymptotic.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import statistics

import numpy as np
from scipy.spatial import ConvexHull
from scipy.stats import qmc


def determinant(matrix: list[list[Fraction]]) -> Fraction:
    a = [row[:] for row in matrix]
    answer = Fraction(1)
    for i in range(len(a)):
        pivot = next(j for j in range(i, len(a)) if a[j][i])
        if pivot != i:
            a[i], a[pivot] = a[pivot], a[i]
            answer = -answer
        value = a[i][i]
        answer *= value
        for j in range(i + 1, len(a)):
            ratio = a[j][i] / value
            for k in range(i + 1, len(a)):
                a[j][k] -= ratio * a[i][k]
    return answer


def exact_polytope() -> tuple[Fraction, np.ndarray, np.ndarray, np.ndarray]:
    """Return exact volume fraction and a cone triangulation for sampling."""
    vertex_types = [
        (Fraction(7, 32), Fraction(25, 128)),
        (Fraction(11, 64), Fraction(53, 256)),
    ]
    vertices5: list[list[Fraction]] = []
    for exceptional, repeated in vertex_types:
        for position in range(5):
            vertex = [repeated] * 5
            vertex[position] = exceptional
            vertices5.append(vertex)

    vertices4 = [vertex[:4] for vertex in vertices5]
    vertices_float = np.array([[float(x) for x in v] for v in vertices4])
    hull = ConvexHull(vertices_float)
    center = [Fraction(1, 5)] * 4

    cone_volumes_exact: list[Fraction] = []
    for facet in hull.simplices:
        matrix = [
            [vertices4[index][j] - center[j] for j in range(4)]
            for index in facet
        ]
        cone_volumes_exact.append(abs(determinant(matrix)) / 24)

    polytope_volume = sum(cone_volumes_exact, Fraction(0))
    standard_simplex_volume = Fraction(1, 24)
    volume_fraction = polytope_volume / standard_simplex_volume
    return (volume_fraction, vertices_float, hull.simplices,
            np.array([float(v) for v in cone_volumes_exact]))


def base_weight(power: int, seed: int) -> float:
    sampler = qmc.Sobol(d=5, scramble=True, seed=seed)
    u = sampler.random_base2(power)
    e = -np.log(np.clip(u, np.finfo(float).tiny, 1.0))
    z = e / e.sum(axis=1, keepdims=True)
    a = 1.0 / 6.0 + z / 6.0
    return float(np.mean(1.0 / np.prod(a, axis=1)))


def conditional_gap_weight(points: int, seed: int, vertices: np.ndarray,
                           facets: np.ndarray, cone_volumes: np.ndarray) -> float:
    rng = np.random.default_rng(seed)
    center = np.full(4, 0.2)
    simplex_index = rng.choice(len(facets), size=points,
                               p=cone_volumes / cone_volumes.sum())
    exponentials = rng.exponential(size=(points, 5))
    barycentric = exponentials / exponentials.sum(axis=1, keepdims=True)
    z4 = np.empty((points, 4))
    for k, facet in enumerate(facets):
        mask = simplex_index == k
        simplex = np.vstack([center, vertices[facet]])
        z4[mask] = barycentric[mask] @ simplex
    z = np.column_stack([z4, 1.0 - z4.sum(axis=1)])
    a = 1.0 / 6.0 + z / 6.0
    return float(np.mean(1.0 / np.prod(a, axis=1)))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--power", type=int, default=20,
                        help="base Sobol points are 2**power per replicate")
    parser.add_argument("--conditional-points", type=int, default=1_000_000)
    parser.add_argument("--replicates", type=int, default=8)
    parser.add_argument("--seed", type=int, default=20261213)
    args = parser.parse_args()

    exact, vertices, facets, volumes = exact_polytope()
    weighted: list[float] = []
    for j in range(args.replicates):
        base = base_weight(args.power, args.seed + j)
        conditional = conditional_gap_weight(
            args.conditional_points, args.seed + 1000 + j,
            vertices, facets, volumes)
        fraction = float(exact) * conditional / base
        weighted.append(fraction)
        print(f"replicate={j},base_weight={base:.12g},"
              f"conditional_weight={conditional:.12g},"
              f"log_weight_fraction={fraction:.12g}")

    mean = statistics.fmean(weighted)
    error = (statistics.stdev(weighted) / len(weighted) ** 0.5
             if len(weighted) > 1 else float("nan"))
    print(f"exact_volume_fraction={exact}={float(exact):.12g}")
    print(f"log_weight_mean={mean:.12g},replicate_se={error:.4g}")


if __name__ == "__main__":
    main()
