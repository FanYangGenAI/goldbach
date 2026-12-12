"""Verify the Chen weight / Liouville threshold. Python 3.10+, standard library."""
from fractions import Fraction as Q
from staged_sieve_bounds import P, ceildiv, delays


def log_upper(p, q):
    """Upper bound * P for log(p/q) when 1 <= p/q <= 2."""
    assert q <= p <= 2*q
    # v=(p-q)/(p+q) <= 1/3, log = 2(v + v^3/3 + ...).
    # Bound the denominator of the whole tail by 1-v^2 >= 8/9.
    a, b = p-q, p+q
    g = ceildiv(P*a, b)
    total = 0
    for k in range(1, 32, 2):
        total += ceildiv(2*g, k)
        g = ceildiv(g*a*a, b*b)
    return total + ceildiv(9*g, 4)


def bounds(n=60_000, m=200_000):
    f_lo, _, _, F_hi = delays(m)
    assert m % 2 == 0
    start = Q(2*f_lo[11*m//2], P)
    # t in [1/11,1/3]. Coordinates are integers in units of 1/K.
    K = 66*n
    step = 16
    assert K//11+n*step == K//3
    loss = triples = 0
    for i in range(n):
        t = K//11+i*step
        T = t+step
        j = ceildiv(11*m*(K//2-t), K)
        # exp(-gamma) * F(s) * s is nondecreasing.
        loss += ceildiv(F_hi[j]*K*step, (K//2-T)*t)
        triples += ceildiv(log_upper(2*K-3*t, K)*K*step, t*(K-T))
    loss, triples = Q(loss, P), Q(triples, P)
    gap = start-loss/2-2*triples
    for name, value in [('start lower', start), ('loss upper', loss),
                        ('triples upper', triples), ('gap lower', gap)]:
        print(name, value, float(value))
    assert start > Q('6.17330')
    assert loss < Q('9.41712') and triples < Q('.54778')
    assert gap > Q('.3692')
    return gap


def audit(limit=5000):
    # Exhaust all q in the window, counting repeated factors. No asymptotic
    # inequality is used, only the two combinatorial inequalities in the note.
    factors = [[] for _ in range(limit+1)]
    for r in range(2, limit+1):
        if factors[r]:
            continue
        power = r
        while power <= limit:
            for v in range(power, limit+1, power):
                factors[v].append(r)
            power *= r
    assert factors[12] == [2, 2, 3] and factors[125] == [5, 5, 5]
    prime = [len(v) == 1 for v in factors]
    sign = [(-1)**len(v) for v in factors]
    hits = [0]*4
    for n in range(10, limit+1, 2):
        gold = t2 = h2 = switched = signed = bad = 0
        for q in range(2*n//5+1, 3*n//5+1):
            p = n-q
            gold += prime[p] and prime[q]
            if factors[q][0]**11 <= n:
                continue
            small = sum(r**3 <= n for r in factors[q])
            if prime[p]:
                t2 += 2-small
                h2 += (2-small)*sign[q]
                hits[0] += len(factors[q]) > len(set(factors[q]))
                hits[1] += len(factors[q]) >= 5 and sign[q] == -1
            if len(factors[q]) == 3 and small == 1:
                bad += prime[p]
                if factors[p][0]**6 > n:
                    switched += 1
                    signed += sign[p]
                    hits[2] += prime[p]
                    hits[3] += not prime[p]
        assert 4*gold >= t2-h2-2*bad
        assert 2*bad <= switched-signed
        assert 4*gold >= t2-h2-switched+signed
    print('cases: repeats, odd >=5, exceptional with prime/composite p', hits)
    assert all(hits)


if __name__ == '__main__':
    bounds()
    audit()
