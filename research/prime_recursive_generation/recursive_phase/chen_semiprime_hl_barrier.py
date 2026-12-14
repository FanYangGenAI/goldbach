#!/usr/bin/env python3
"""Rational enclosures for the conditional semiprime endpoint constants."""

from fractions import Fraction as Q


def log_ratio_interval(x: Q, terms: int = 24) -> tuple[Q, Q]:
    """Enclose log(x), x>1, by the positive atanh series."""
    v = (x - 1) / (x + 1)
    lower = 2 * sum((v ** (2 * k + 1)) / (2 * k + 1)
                    for k in range(terms))
    tail = 2 * v ** (2 * terms + 1) / ((2 * terms + 1) * (1 - v * v))
    return lower, lower + tail


def main() -> None:
    log2_lo, log2_hi = log_ratio_interval(Q(2))
    corr_lo, corr_hi = log_ratio_interval(Q(79, 64))
    e0 = (log2_lo, log2_hi)
    e1 = (2 * log2_lo + corr_lo, 2 * log2_hi + corr_hi)
    semiprime = (2 * e0[0] + e1[0], 2 * e0[1] + e1[1])
    target = Q("2.2088")
    gap = (semiprime[0] - target, semiprime[1] - target)
    print(f"E0_over_D in [{float(e0[0]):.12f}, {float(e0[1]):.12f}]")
    print(f"E1_over_D in [{float(e1[0]):.12f}, {float(e1[1]):.12f}]")
    print("(2E0+E1)/D in "
          f"[{float(semiprime[0]):.12f}, {float(semiprime[1]):.12f}]")
    print(f"gap_over_2.2088 in [{float(gap[0]):.12f}, {float(gap[1]):.12f}]")
    assert semiprime[0] > target
    assert gap[0] > Q("0.774")


if __name__ == "__main__":
    main()
