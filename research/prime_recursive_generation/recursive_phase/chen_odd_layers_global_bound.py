#!/usr/bin/env python3
"""Directed upper bounds for the complete V3 and V5 endpoint layers."""

from __future__ import annotations

import argparse
import math
from fractions import Fraction

from staged_sieve_bounds import P, delays


def coefficient_bounds(mesh: int) -> dict[int, float]:
    maximum = 6 * mesh
    previous = [1.0] * (maximum + 1)
    result: dict[int, float] = {}
    for factors in range(2, 6):
        current = [0.0] * (maximum + 1)
        accumulator = 0.0
        for left_index in range((factors - 1) * mesh, 5 * mesh):
            term = math.nextafter(
                previous[left_index + 1] / left_index, math.inf
            )
            accumulator = math.nextafter(accumulator + term, math.inf)
            current[left_index + 1 + mesh] = accumulator
        previous = current
        if factors in (3, 5):
            result[factors] = previous[6 * mesh]
    return result


def sieve_constant_upper(mesh: int) -> Fraction:
    if mesh % 16:
        raise ValueError("sieve mesh must be divisible by 16")
    _, _, _, normalized_F_upper = delays(mesh)
    index = 87 * mesh // 16
    # C_b = exp(-gamma) F(s)/b = 2*s*exp(-gamma)*F(s).
    return Fraction(2 * normalized_F_upper[index], P)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--coefficient-mesh", type=int, default=200_000)
    parser.add_argument("--sieve-mesh", type=int, default=240_000)
    args = parser.parse_args()
    coefficients = coefficient_bounds(args.coefficient_mesh)
    sieve_constant = sieve_constant_upper(args.sieve_mesh)
    constant_float = float(sieve_constant)
    v3 = math.nextafter(constant_float * coefficients[3], math.inf)
    v5 = math.nextafter(constant_float * coefficients[5], math.inf)
    print(f"coefficient_mesh={args.coefficient_mesh}")
    print(f"sieve_mesh={args.sieve_mesh}")
    print(f"sieve_constant_upper={constant_float:.15f}")
    print(f"b3_upper={coefficients[3]:.15f}")
    print(f"b5_upper={coefficients[5]:.15f}")
    print(f"V3_over_D_upper={v3:.15f}")
    print(f"V5_over_D_upper={v5:.15f}")
    print(f"certifies_sieve_constant_lt_6.109101={sieve_constant < Fraction('6.109101')}")
    print(f"certifies_V3_over_D_lt_4.1767={v3 < 4.1767}")
    print(f"certifies_V5_over_D_lt_0.005343={v5 < 0.005343}")


if __name__ == "__main__":
    main()
