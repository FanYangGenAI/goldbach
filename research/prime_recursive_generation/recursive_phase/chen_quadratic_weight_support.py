#!/usr/bin/env python3
"""Exact support check for the quadratic Chen occupation term."""

from fractions import Fraction as Q


def main() -> None:
    beta = Q(31, 200)
    d0 = Q(25, 128)
    product_exponent = 2 * d0
    gap = 1 - product_exponent
    first_integer = next(
        n for n in range(2, 100)
        if 2**64 * n**39 > 5**64
    )
    print(f"marked_band=[{beta}, {d0})")
    print(f"two_marked_product_exponent<{product_exponent}")
    print(f"central_window_exponent_gap={gap}")
    print(f"first_integer_with_N^(39/64)>5/2: {first_integer}")
    assert product_exponent == Q(25, 64) < 1
    assert gap == Q(39, 64)
    assert first_integer == 5


if __name__ == "__main__":
    main()
