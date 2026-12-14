#!/usr/bin/env python3
"""Exact constants and finite witnesses for the zero-occupancy collision."""

from fractions import Fraction
from math import isqrt


CENTRAL_LO = Fraction(2, 5)
CENTRAL_HI = Fraction(3, 5)
R_LO = Fraction(1, 2)
R_HI = Fraction(3, 5)  # (6/5) * R_LO
S_LO = Fraction(41, 50)
S_HI = Fraction(123, 125)  # (6/5) * S_LO
Q_LO = Fraction(41, 100)
Q_HI = Fraction(123, 250)  # (6/5) * Q_LO


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def first_prime_between_scaled_sqrt(n: int, lo: Fraction, hi: Fraction) -> int:
    # Exact tests p^2 > lo^2*N and p^2 < hi^2*N avoid rounded square roots.
    p = max(2, isqrt((lo.numerator**2 * n) // lo.denominator**2))
    while not (p * p * lo.denominator**2 > lo.numerator**2 * n):
        p += 1
    while p * p * hi.denominator**2 < hi.numerator**2 * n:
        if is_prime(p):
            return p
        p += 1
    raise AssertionError("Nagura interval unexpectedly empty")


def first_prime_between_scaled_n(n: int, lo: Fraction, hi: Fraction) -> int:
    p = lo.numerator * n // lo.denominator + 1
    while p * hi.denominator < hi.numerator * n:
        if is_prime(p):
            return p
        p += 1
    raise AssertionError("Nagura interval unexpectedly empty")


def main() -> None:
    semiprime_lo = R_LO * S_LO
    semiprime_hi = R_HI * S_HI
    assert semiprime_lo == Fraction(41, 100) > CENTRAL_LO
    assert semiprime_hi == Fraction(369, 625) < CENTRAL_HI
    assert CENTRAL_LO < Q_LO < Q_HI < CENTRAL_HI
    assert R_HI < S_LO  # the two primes are automatically distinct

    n0 = 2502
    # The following exact inequalities certify every selected factor exceeds N^(29/100)
    # for all N >= n0; the left/right ratio increases with N.
    assert n0**21 > 2**100  # (N^(1/2)/2) > N^(29/100)
    assert 41**100 * n0**71 > 100**100  # (41N/100) > N^(29/100)

    for n in (2502, 10_000, 100_000, 1_000_000):
        r = first_prime_between_scaled_sqrt(n, R_LO, R_HI)
        s = first_prime_between_scaled_sqrt(n, S_LO, S_HI)
        ell = first_prime_between_scaled_n(n, Q_LO, Q_HI)
        q = r * s
        assert r != s and is_prime(r) and is_prime(s) and is_prime(ell)
        assert CENTRAL_LO * n < q < CENTRAL_HI * n
        assert CENTRAL_LO * n < ell < CENTRAL_HI * n
        print(f"N={n}: prime={ell}; semiprime={r}*{s}={q}")

    print(f"semiprime interval: ({semiprime_lo}N, {semiprime_hi}N)")
    print(f"prime interval: ({Q_LO}N, {Q_HI}N)")
    print("Nagura inputs are >25 for every even N >= 2502.")


if __name__ == "__main__":
    main()
