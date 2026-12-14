#!/usr/bin/env python3
"""Exact rank-two audit of the Wang--Zhu--Song Chen weight."""

from fractions import Fraction
from itertools import product


TAU = Fraction(29, 100)


def choose2(n: int) -> int:
    return n * (n - 1) // 2


def chen_weight(a: int, b: int, c: int, d: int) -> int:
    r = a
    d0 = r + b
    s = d0 + c
    t = s + d
    return 6 + int(a == 0) - 2 * t - d0 - s + r * (d0 + s - r - 1) + choose2(b)


def collapsed_weight(a: int, b: int, c: int, d: int) -> int:
    return 7 - 5 * a - 4 * b - 3 * c - 2 * d


def central_contradiction_holds(n: int) -> bool:
    """Return N^(2*tau) < 2N/5 by exact integer arithmetic."""
    gap = 1 - 2 * TAU  # 21/50
    return 2**gap.denominator * n**gap.numerator > 5**gap.denominator


def main() -> None:
    feasible = []
    for a, b, c, d in product(range(3), repeat=4):
        if a + b + c + d <= 1:
            w = chen_weight(a, b, c, d)
            wc = collapsed_weight(a, b, c, d)
            assert w == wc
            feasible.append(((a, b, c, d), w))

    assert feasible == [
        ((0, 0, 0, 0), 7),
        ((0, 0, 0, 1), 5),
        ((0, 0, 1, 0), 4),
        ((0, 1, 0, 0), 3),
        ((1, 0, 0, 0), 2),
    ]
    assert min(w for _, w in feasible) == 2

    first_integer = next(n for n in range(1, 100) if central_contradiction_holds(n))
    assert first_integer == 9
    assert central_contradiction_holds(10)

    for occupancy, weight in feasible:
        print(f"occupancy={occupancy} weight={weight}")
    print(f"two-mark exponent={2 * TAU}; first integer contradiction N={first_integer}")
    print("Hence every even N >= 10 has at most one marked factor in a central P2 remainder.")


if __name__ == "__main__":
    main()
