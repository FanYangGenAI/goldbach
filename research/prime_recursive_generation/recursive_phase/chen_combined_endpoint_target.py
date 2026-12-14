#!/usr/bin/env python3
"""Exact rational budget for the consolidated endpoint target."""

from fractions import Fraction as Q


def main() -> None:
    total_lower = Q("1.4996")
    v5_upper = Q("0.005343")
    original_allowance = Q("0.72")
    combined_target = Q("2.2088")
    margin = (total_lower + original_allowance
              - combined_target - 2 * v5_upper)
    print(f"strict_margin={margin} ({float(margin):.9f})")
    print(f"separate_V3_ceiling={combined_target / 2} "
          f"({float(combined_target / 2):.7f})")
    assert margin == Q(57, 500_000)
    assert margin > 0


if __name__ == "__main__":
    main()
