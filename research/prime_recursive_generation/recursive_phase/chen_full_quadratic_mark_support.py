#!/usr/bin/env python3
"""Exact endpoint audit for every quadratic pair mark in MarkedCounts.lean."""

from fractions import Fraction


A_HI = Fraction(31, 200)
B_HI = Fraction(25, 128)
C_HI = Fraction(29, 125)

PAIR_EXPONENTS = {
    "s8: A^2": 2 * A_HI,
    "s9: B*A": B_HI + A_HI,
    "s10: C*A": C_HI + A_HI,
    "sBB: B^2": 2 * B_HI,
}


def central_contradiction_holds(n: int, exponent: Fraction) -> bool:
    """Return N^exponent < 2N/5 using exact integer arithmetic."""
    gap = 1 - exponent
    # N^gap > 5/2.  If gap=a/b, this is 2^b N^a > 5^b.
    return 2**gap.denominator * n**gap.numerator > 5**gap.denominator


def main() -> None:
    for name, exponent in PAIR_EXPONENTS.items():
        print(
            f"{name:10s} exponent={exponent} "
            f"decimal={float(exponent):.9f} gap={1 - exponent}"
        )

    maximum = max(PAIR_EXPONENTS.values())
    assert maximum == Fraction(25, 64)
    assert all(exponent < 1 for exponent in PAIR_EXPONENTS.values())

    first_integer = next(
        n for n in range(1, 100) if central_contradiction_holds(n, maximum)
    )
    assert first_integer == 5
    assert central_contradiction_holds(6, maximum)
    print(f"maximum={maximum}; first integer N with N^maximum < 2N/5: {first_integer}")
    print("Therefore the contradiction holds for every even N >= 6.")


if __name__ == "__main__":
    main()
