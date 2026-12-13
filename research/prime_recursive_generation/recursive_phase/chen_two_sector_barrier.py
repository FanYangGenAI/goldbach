"""Exact rational certificate for the second switched-sector slope barrier."""
from fractions import Fraction as Q


def certify():
    # log(29/8) = 2(v + v^3/3 + ...), v = 21/37.
    v = Q(21, 37)
    log_lower = 2 * (v + v**3 / 3)
    assert log_lower > Q(5, 4)

    # d = c-b = 1/3-8/87 = 7/29.  Jensen gives
    # beta_2 >= L^3 / (2(L-2d)); this expression increases for L >= 5/4.
    d = Q(7, 29)
    L = Q(5, 4)
    beta2_lower = L**3 / (2 * (L - 2 * d))
    assert 8 * beta2_lower > 10

    # The previous outward calculation certified J_b < 9.3022.
    derivative_margin = 8 * beta2_lower - Q(93022, 10000)
    assert derivative_margin > 0
    print("log lower", log_lower, float(log_lower))
    print("beta2 lower", beta2_lower, float(beta2_lower))
    print("8 beta2 - 9.3022 lower", derivative_margin,
          float(derivative_margin))


if __name__ == "__main__":
    certify()
