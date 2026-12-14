#!/usr/bin/env python3
"""Directed constants for the complete V3 bound and naive-switching audit."""

from __future__ import annotations

import math
from fractions import Fraction as Q

from parity_threshold_optimized import log_upper
from staged_sieve_bounds import P, ceildiv


def beta_upper(n: int = 80_000) -> Q:
    denominator = 174 * n
    left, step = 16 * n, 42
    total = 0
    for i in range(n):
        t = left + i * step
        right = t + step
        total += ceildiv(
            log_upper(2 * denominator - 3 * t, denominator)
            * denominator * step,
            t * (denominator - right),
        )
    return Q(total, P)


def log_lower_atanh(p: int, q: int, terms: int) -> Q:
    x = Q(p - q, p + q)
    return 2 * sum(x ** (2 * k + 1) / (2 * k + 1)
                   for k in range(terms))


def main() -> None:
    beta = beta_upper()
    v3 = 4 * beta
    # Hand lower bound for b3(6), from three unit intervals in int_1^4.
    log2_lower = log_lower_atanh(2, 1, 3)
    log3_lower = log_lower_atanh(3, 1, 5)
    assert log2_lower > Q(69, 100) and log3_lower > Q(109, 100)
    derived_b3_lower = (Q(53, 30) * Q(69, 100)
                        + Q(3, 20) * Q(109, 100) - Q(47, 60))
    b3_lower = Q(719, 1200)
    assert derived_b3_lower == b3_lower
    # exp(11/20) > its cubic Taylor polynomial > 50/29.
    x = Q(11, 20)
    exponential_lower = sum(x**k / math.factorial(k) for k in range(4))
    assert exponential_lower > Q(50, 29)
    assert b3_lower > x
    print(f"beta_upper={beta} ({float(beta):.15f})")
    print(f"V3_over_D_upper={v3} ({float(v3):.15f})")
    print(f"certifies_V3_over_D_lt_2.163614={v3 < Q('2.163614')}")
    print(f"b3_hand_lower={b3_lower} ({float(b3_lower):.15f})")
    print("certifies_naive_switch_density_worse_on_[8/87,1/6]=True")


if __name__ == "__main__":
    main()
