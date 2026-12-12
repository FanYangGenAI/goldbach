"""Outward bounds for factor counts and the parity test. Python 3.10+."""
from array import array
from fractions import Fraction as Q

S = 10**15
US = (Q(32, 5), Q(38, 5))


def factor_bounds(m=200_000):
    """b_1 = 1 for u >= 1. For k >= 2 integrate b_{k-1}(t-1)/(t-1)."""
    assert m % 5 == 0
    end = int(max(US) * m)
    out = {u: [(Q(1), Q(1))] for u in US}
    # The j-th step reads only indices j-m, j-m+1.
    lo = hi = array('q', [S]) * (end+1)
    for k in range(2, int(max(US))+1):
        a = array('q', [0]) * (k*m+1)
        b = a[:]
        for j in range(k*m, end):
            h = j-m
            a.append(a[-1] + lo[h]//(h+1))
            b.append(b[-1] + (hi[h+1]+h-1)//h)
        lo, hi = a, b
        for u in US:
            i = int(u*m)
            out[u].append((Q(a[i], S), Q(b[i], S)))
    return out


def log_lower(x):
    # log x = 2 atanh((x-1)/(x+1)). All omitted terms are positive.
    assert x > 1
    v = (x-1)/(x+1)
    return 2*sum(v**i/i for i in range(1, 80, 2))


def certify():
    for u, bands in factor_bounds().items():
        print('u =', u)
        for k, (a, b) in enumerate(bands, 1):
            print(k, a, b)
        low, high = zip(*bands)
        core = sum(high[1:3])
        tail = sum(high[3:])
        left = 4*log_lower(u/2-1) - 4*tail
        parity_min = 2*sum(low[1::2])
        parity_max = 2*sum(high[1::2])
        print('display only: core, tail, lower, relative, parity total',
              *(float(x) for x in (core, tail, left, left/core, parity_min, parity_max)))
        assert parity_min > 4*log_lower(u/2-1)
        assert 2*low[1] > left
        if u == Q(32, 5):
            assert core < Q('2.48047') and tail < Q('.11290')
            assert left > Q('2.7022') and left > Q('1.0894')*core
        else:
            assert core < Q('3.00282') and tail < Q('.26431')
            assert left > Q('1.0194')*core
            assert Q('4.1658728')-4*tail > Q('1.035')*core
            assert Q('4.266') < parity_min <= parity_max < Q('4.268')
            assert Q('1.305')*sum(high[1:]) < parity_min
            assert Q('1.307')*sum(low[1:]) > parity_max


def finite_check(n=1_000_000):
    """Independently compare ordered-by-size factor tuples with trial division."""
    import math
    from bisect import bisect_right

    isprime = bytearray([1])*(n+1)
    isprime[0:2] = bytes(2)
    for r in range(2, math.isqrt(n)+1):
        if isprime[r]:
            isprime[r*r::r] = bytes((n-r*r)//r+1)
    primes = [r for r, flag in enumerate(isprime) if flag]
    for u in US:
        start = next(i for i, r in enumerate(primes) if r**u.numerator > n**u.denominator)
        lower, upper = 2*n//5+1, 3*n//5
        by_k = [set() for _ in range(int(u)+1)]

        def visit(i, a, k):
            if a >= lower:
                if isprime[n-a]:
                    assert a not in by_k[k]
                    by_k[k].add(a)
                return
            for h in range(i, bisect_right(primes, upper//a)):
                visit(h, a*primes[h], k+1)

        visit(start, 1, 0)
        check = [set() for _ in by_k]
        for q in range(lower, upper+1):
            if q < primes[start] or not isprime[n-q]:
                continue
            x, k = q, 0
            for r in primes:
                if r*r > x:
                    break
                while x % r == 0:
                    if r < primes[start]:
                        x = 0
                        break
                    x //= r
                    k += 1
                if not x:
                    break
            if x:
                check[k + (x > 1)].add(q)
        assert check == by_k
        print('direct count', n, u, [len(b) for b in by_k[1:]])


if __name__ == '__main__':
    certify()
    finite_check()
