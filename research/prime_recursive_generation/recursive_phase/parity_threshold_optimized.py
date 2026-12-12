"""Outward bounds for the optimized Chen-weight parity threshold.

Python 3.10+, standard library.  The parameter is b=8/87 and c=1/3.
"""
from fractions import Fraction as Q

from staged_sieve_bounds import P, ceildiv, delays


def log_upper(p, q):
    """Return an upper bound times P for log(p/q), where 1 <= p/q <= 2."""
    assert q <= p <= 2*q
    a, d = p-q, p+q
    power = ceildiv(P*a, d)
    total = 0
    for k in range(1, 32, 2):
        total += ceildiv(2*power, k)
        power = ceildiv(power*a*a, d*d)
    return total + ceildiv(9*power, 4)


def certify(n=80_000, m=240_000):
    """Enclose A, J, beta and A-J/2-2*beta by rational numbers."""
    assert m % 16 == 0
    f_lo, _, _, F_hi = delays(m)
    start = Q(2*f_lo[87*m//16], P)

    # Coordinates are in units of 1/K.  K/2, K/3 and 8K/87 are integers.
    K = 174*n
    left, right, step = 16*n, 58*n, 42
    assert left == 8*K//87 and right == K//3
    loss = beta = 0
    for i in range(n):
        t, T = left+i*step, left+(i+1)*step
        # s=(1/2-x)/b=87(K/2-t)/(8K).  The normalized upper
        # sieve function s*exp(-gamma)*F(s) is nondecreasing.
        j = ceildiv(87*m*(K//2-t), 8*K)
        loss += ceildiv(F_hi[j]*K*step, (K//2-T)*t)
        # beta=integral log(2-3x)/(x(1-x)) dx.  Both numerator
        # and reciprocal denominator are largest at the left endpoint.
        beta += ceildiv(log_upper(2*K-3*t, K)*K*step, t*(K-T))

    loss, beta = Q(loss, P), Q(beta, P)
    gap = start-loss/2-2*beta
    for name, value in (("A lower", start), ("J upper", loss),
                        ("beta upper", beta), ("gap lower", gap)):
        print(name, value, float(value))
    assert start > Q("6.1026")
    assert loss < Q("9.3022")
    assert beta < Q(".54091")
    assert gap > Q(".3697")
    return gap


if __name__ == "__main__":
    certify()
