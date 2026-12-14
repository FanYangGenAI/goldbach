#!/usr/bin/env python3
"""Exact thresholds for the sub-square-root occupancy collision theorem."""

from fractions import Fraction


def conditions(n: int, theta: Fraction) -> bool:
    """Exact sufficient conditions for all collision factors to exceed N^theta."""
    assert 0 <= theta < Fraction(1, 2)
    delta = Fraction(1, 2) - theta
    prime_gap = 1 - theta
    factor_condition = n**delta.numerator > 2**delta.denominator
    prime_condition = (
        41**prime_gap.denominator * n**prime_gap.numerator
        > 100**prime_gap.denominator
    )
    return n >= 2502 and n % 2 == 0 and factor_condition and prime_condition


def first_even_threshold(theta: Fraction) -> int:
    lo, hi = 1, 2502
    while not conditions(2 * hi, theta):
        hi *= 2
    # Binary-search the first even N by searching k=N/2.
    while lo < hi:
        mid = (lo + hi) // 2
        if conditions(2 * mid, theta):
            hi = mid
        else:
            lo = mid + 1
    n = 2 * lo
    assert conditions(n, theta)
    assert n == 2 or not conditions(n - 2, theta)
    return n


def main() -> None:
    # Nagura construction constants from the previous audit.
    assert Fraction(1, 2) * Fraction(41, 50) == Fraction(41, 100) > Fraction(2, 5)
    assert Fraction(3, 5) * Fraction(123, 125) == Fraction(369, 625) < Fraction(3, 5)

    expected = {
        Fraction(29, 100): 2502,
        Fraction(2, 5): 2502,
        Fraction(9, 20): 1_048_578,
        Fraction(49, 100): 2**100 + 2,
    }
    for theta, want in expected.items():
        got = first_even_threshold(theta)
        assert got == want, (theta, got, want)
        print(f"theta={theta}: sufficient even threshold N={got}")

    # At theta=1/2 every m <= 3N/5 that is composite has a prime factor < N^theta,
    # while every central prime is itself > N^theta once N >= 8.
    assert Fraction(3, 5) < 1
    assert (Fraction(2, 5) * 8) ** 2 > 8
    print("theta=1/2: elementary square-root factorization gives pointwise separation.")


if __name__ == "__main__":
    main()
