#!/usr/bin/env python3
"""Rational certificate for the conditional (1,t,0) weight-family barrier."""

from fractions import Fraction as Q


def log_ratio_interval(x: Q, terms: int = 24) -> tuple[Q, Q]:
    v = (x - 1) / (x + 1)
    lower = 2 * sum((v ** (2 * k + 1)) / (2 * k + 1)
                    for k in range(terms))
    tail = 2 * v ** (2 * terms + 1) / ((2 * terms + 1) * (1 - v * v))
    return lower, lower + tail


def main() -> None:
    log2_lo, log2_hi = log_ratio_interval(Q(2))
    corr_lo, corr_hi = log_ratio_interval(Q(79, 64))
    log_79_16_lo = 2 * log2_lo + corr_lo
    log_79_16_hi = 2 * log2_hi + corr_hi

    a_hi = Q("6.102643957003766")
    j_lo = Q("9.301885940740272")
    beta_lo = Q("0.540879783006101")
    v_lower = Q("1.4996")
    v5_upper = Q("0.005343")

    budget_slope = j_lo - 4 * beta_lo + v_lower - 2 * v5_upper
    gap_slope_hi = log_79_16_hi - budget_slope
    t = Q(1, 2)
    k_plus = a_hi - j_lo + t * (j_lo - 4 * beta_lo)
    budget = k_plus + t * v_lower - 2 * t * v5_upper
    semiprime_lo = log2_lo + t * log_79_16_lo
    gap_lo = semiprime_lo - budget

    print(f"gap_slope_upper={float(gap_slope_hi):.12f}")
    print(f"Kplus_at_half={float(k_plus):.12f}")
    print(f"budget_at_half={float(budget):.12f}")
    print(f"semiprime_at_half_lower={float(semiprime_lo):.12f}")
    print(f"uniform_gap_lower={float(gap_lo):.12f}")
    assert gap_slope_hi < 0       # gap decreases, so t=1/2 is best.
    assert gap_lo > Q("0.377")


if __name__ == "__main__":
    main()
