#!/usr/bin/env python3
"""Directed beta bounds and the V-(B+odd layers) subtraction audit."""

from __future__ import annotations

from fractions import Fraction as Q

from parity_threshold_optimized import log_upper
from staged_sieve_bounds import P, ceildiv


def log_lower_scaled(p: int, q: int) -> int:
    """Floor of P*log(p/q), for 1 <= p/q <= 2, by atanh series."""
    assert q <= p <= 2 * q
    a, d = p - q, p + q
    power = P * a // d
    total = 0
    for k in range(1, 32, 2):
        total += 2 * power // k
        power = power * a * a // (d * d)
    return total


def beta_bounds(n: int = 80_000) -> tuple[Q, Q]:
    denominator = 174 * n
    left, step = 16 * n, 42
    lower = upper = 0
    for i in range(n):
        t = left + i * step
        right = t + step
        lower += (log_lower_scaled(2 * denominator - 3 * right, denominator)
                  * denominator * step // (right * (denominator - right)))
        upper += ceildiv(
            log_upper(2 * denominator - 3 * t, denominator)
            * denominator * step,
            t * (denominator - right),
        )
    return Q(lower, P), Q(upper, P)


def main() -> None:
    beta_lower, beta_upper = beta_bounds()
    x = Q(1, 3)
    log2_lower = 2 * sum(x ** (2 * k + 1) / (2 * k + 1)
                         for k in range(7))
    v_lower = 4 * log2_lower * beta_lower
    b_upper = 4 * beta_upper
    print(f"beta_lower={beta_lower} ({float(beta_lower):.15f})")
    print(f"beta_upper={beta_upper} ({float(beta_upper):.15f})")
    print(f"V_over_D_lower={v_lower} ({float(v_lower):.15f})")
    print(f"B_over_D_upper={b_upper} ({float(b_upper):.15f})")
    print(f"certifies_V_over_D_gt_1.4996={v_lower > Q('1.4996')}")
    print(f"certifies_B_upper_exceeds_V_lower={b_upper > v_lower}")


if __name__ == "__main__":
    main()
