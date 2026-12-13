"""Rigorous two-sided constants for the truncated Chen-weight family.

For 0 <= t <= 1/2 use weights 1,t,0 on a(q)=0,1,>=2.
The linear minorant is 1-(1-t)a(q).  This script encloses the
certified main-term constant K(t)=A-(1-t)J-4t*beta.
"""
from fractions import Fraction as Q

from staged_sieve_bounds import P, ceildiv, delays


def log_lower(p, q):
    """A lower bound times P for log(p/q), 1 <= p/q <= 2."""
    assert q <= p <= 2 * q
    a, d = p - q, p + q
    power = P * a // d
    total = 0
    for k in range(1, 32, 2):
        total += 2 * power // k
        power = power * a * a // (d * d)
    return total


def log_upper(p, q):
    """An upper bound times P for log(p/q), 1 <= p/q <= 2."""
    assert q <= p <= 2 * q
    a, d = p - q, p + q
    power = ceildiv(P * a, d)
    total = 0
    for k in range(1, 32, 2):
        total += ceildiv(2 * power, k)
        power = ceildiv(power * a * a, d * d)
    return total + ceildiv(9 * power, 4)


def certify(n=80_000, m=240_000):
    assert m % 16 == 0
    f_lo, f_hi, F_lo, F_hi = delays(m)
    idx_num = 87 * m
    idx_den = 16
    i_lo = idx_num // idx_den
    i_hi = ceildiv(idx_num, idx_den)
    A_lo, A_hi = Q(2 * f_lo[i_lo], P), Q(2 * f_hi[i_hi], P)

    K = 174 * n
    left, right, step = 16 * n, 58 * n, 42
    J_lo_i = J_hi_i = beta_lo_i = beta_hi_i = 0
    for i in range(n):
        t, T = left + i * step, left + (i + 1) * step
        s_lo = 87 * m * (K // 2 - T) // (8 * K)
        s_hi = ceildiv(87 * m * (K // 2 - t), 8 * K)
        J_lo_i += F_lo[s_lo] * K * step // ((K // 2 - t) * T)
        J_hi_i += ceildiv(F_hi[s_hi] * K * step,
                          (K // 2 - T) * t)
        beta_lo_i += (log_lower(2 * K - 3 * T, K)
                      * K * step // (T * (K - t)))
        beta_hi_i += ceildiv(log_upper(2 * K - 3 * t, K)
                             * K * step, t * (K - T))

    J_lo, J_hi = Q(J_lo_i, P), Q(J_hi_i, P)
    beta_lo, beta_hi = Q(beta_lo_i, P), Q(beta_hi_i, P)
    assert A_lo <= A_hi and J_lo <= J_hi and beta_lo <= beta_hi

    # K(t) is increasing on [0,1/2], since J-4 beta > 0.
    slope_lo = J_lo - 4 * beta_hi
    slope_hi = J_hi - 4 * beta_lo
    assert slope_lo > 0

    # If t <= t_impossible, even the upper enclosure of K(t) is <= 0.
    t_impossible = (J_lo - A_hi) / slope_hi
    # If t >= t_certified, the lower enclosure of K(t) is >= 0.
    t_certified = (J_hi - A_lo) / slope_lo

    for name, pair in (
        ("A", (A_lo, A_hi)),
        ("J", (J_lo, J_hi)),
        ("beta", (beta_lo, beta_hi)),
        ("zero_threshold", (t_impossible, t_certified)),
    ):
        print(name, *(str(x) for x in pair), *(str(float(x)) for x in pair))

    assert t_impossible > Q("0.4481")
    assert t_certified < Q("0.4484")
    assert t_certified < Q(9, 20)
    return (A_lo, A_hi), (J_lo, J_hi), (beta_lo, beta_hi), (
        t_impossible, t_certified)


if __name__ == "__main__":
    certify()
