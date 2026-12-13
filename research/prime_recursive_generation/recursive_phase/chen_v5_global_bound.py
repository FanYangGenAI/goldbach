#!/usr/bin/env python3
"""Directed-rounding upper bound for the total five-factor coefficient b_5(6).

All quantities are nonnegative.  Each division and addition is followed by
nextafter(+infinity), so the reported grid value is an IEEE-754 upper bound
for the right-endpoint Riemann recursion described in the companion note.
"""

from __future__ import annotations

import argparse
import math


def upper_b5(mesh: int) -> float:
    maximum = 6 * mesh
    previous = [1.0] * (maximum + 1)
    for factors in range(2, 6):
        current = [0.0] * (maximum + 1)
        accumulator = 0.0
        start = (factors - 1) * mesh
        for left_index in range(start, 5 * mesh):
            term = math.nextafter(
                previous[left_index + 1] / left_index, math.inf
            )
            accumulator = math.nextafter(accumulator + term, math.inf)
            current[left_index + 1 + mesh] = accumulator
        previous = current
    return previous[6 * mesh]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--mesh", type=int, default=200_000)
    args = parser.parse_args()
    if args.mesh < 1:
        raise ValueError("mesh must be positive")
    b5_upper = upper_b5(args.mesh)
    endpoint_upper = math.nextafter((87.0 / 4.0) * b5_upper, math.inf)
    print(f"mesh={args.mesh}")
    print(f"b5_upper={b5_upper:.15f}")
    print(f"V5_over_D_upper={endpoint_upper:.15f}")
    print(f"certifies_b5_lt_0.000874508={b5_upper < 0.000874508}")
    print(f"certifies_V5_over_D_lt_0.019021={endpoint_upper < 0.019021}")


if __name__ == "__main__":
    main()
