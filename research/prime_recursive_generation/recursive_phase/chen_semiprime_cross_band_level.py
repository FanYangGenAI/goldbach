#!/usr/bin/env python3
"""Exact exponent arithmetic for the semiprime cross-band barrier."""

from fractions import Fraction as Q


def main() -> None:
    beta = Q(31, 200)
    d0 = Q(25, 128)
    complement = (1 - d0, 1 - beta)
    same_band_sum = 2 * d0
    current_level = Q(3, 5)
    old_uniform_level = Q(153, 256)
    print(f"B=[{beta}, {d0})")
    print(f"B_complement=[{complement[0]}, {complement[1]}]")
    print(f"same_band_upper_sum={same_band_sum}")
    print(f"same_band_gap_to_one={1 - same_band_sum}")
    print(f"direct_cross_mark_level=1")
    print(f"gap_from_3/5={1-current_level}")
    print(f"gap_from_153/256={1-old_uniform_level}")
    assert same_band_sum == Q(25, 64)
    assert complement == (Q(103, 128), Q(169, 200))
    assert beta + complement[1] == 1
    assert d0 + complement[0] == 1
    assert 1 - current_level == Q(2, 5)
    assert 1 - old_uniform_level == Q(103, 256)


if __name__ == "__main__":
    main()
