"""Check constants with integers, then audit the first-deletion counts.
Run with Python 3.10+ and NumPy. No network access or writes.
"""
from fractions import Fraction
from math import log, isqrt
import numpy as np


def log_bounds(x, terms=30):
    assert x > 1
    a = (x-1)/(x+1)
    v = sum(2*a**(2*i+1)/(2*i+1) for i in range(terms))
    return v, v+2*a**(2*terms+1)/((2*terms+1)*(1-a*a))


def certify(m=100_000, scale=10**16):
    # Enclose W(t)=t*omega(t). Over [j/m,(j+1)/m], W'=W(t-1)/(t-1).
    # Each grid step integrates over an interval of length 1/m.
    assert m % 5 == 0
    lo = [scale]*(2*m+1)
    hi = lo.copy()
    for j in range(2*m, 8*m):
        k = j-m
        lo.append(lo[-1] + lo[k]//(k+1))
        hi.append(hi[-1] + (hi[k+1]+k-1)//k)
    for u in (Fraction(38,5), Fraction(8)):
        j = int(u*m)
        x = u/2 - 1
        L, U = (4*b for b in log_bounds(x))
        c = Fraction(lo[j]-scale, scale)
        d = Fraction(hi[j]-scale, scale)
        assert c > 0
        print('u',u,'Buchstab minus one',float(c),float(d),
              'sieve lower constant',float(L),float(U),
              'ratio limits',float(L/d),float(U/c))
        if u == Fraction(38,5):
            assert Fraction(32670763,10**7) < c <= d < Fraction(32671079,10**7)
            assert Fraction(41184,10000) < L <= U < Fraction(41185,10000)
            assert L > Fraction(126,100)*d + Fraction(17,10000)
            theta = Fraction(9,20)
            Lr, Ur = (2*b/theta for b in log_bounds(u*theta - 1))
            assert Lr > Fraction(1202,1000)*d
            print('residue class lower ratio',float(Lr/d))
            # Integral of log(t-2)/(t-1) on [3,3.8], via an antiderivative
            # series: set v=t-3, expand log(1+v), multiply by 1/(2+v).
            # Coefficients have alternating signs, magnitudes b_n.
            low = high = Fraction(0)
            b = Fraction(0)
            for k in range(1,101):
                b = (b + Fraction(1,k))/2
                low += (-1)**(k+1)*b*Fraction(4,5)**(k+1)/(k+1)
                if k == 99:
                    high = low
            # The terms decrease since b_2=b_1 and b_k>=1/(k+1).
            assert Fraction(44120,10000) < 4*(1+low) < 4*(1+high) < Fraction(44121,10000)
            assert Fraction(1350,1000) < 4*(1+low)/d < 4*(1+high)/c < Fraction(1351,1000)
            print('sieve upper constant range',float(4*(1+low)),float(4*(1+high)))
        if u == Fraction(8):
            assert L > Fraction(1258,1000)*d


def least_factors(n):
    spf = np.arange(n+1, dtype=np.int32)
    for j in range(isqrt(n), 1, -1):
        # Descending order leaves the least prime factor.
        spf[j*j::j] = j
    return spf


def fifth_over_38(n):
    t = 1
    while (t+1)**38 <= n**5:
        t += 1
    return t


def singular_model(n, primes, cut=100_000):
    # Finite Euler product through cut. Correct ratios for all odd p|n
    # are evaluated separately. Tail log error < 1/(cut-2).
    ps = primes[(primes > 2) & (primes <= cut)].astype(np.float64)
    c = 2*np.prod(1-1/((ps-1)**2))
    left = n
    for p in primes:
        p = int(p)
        if p*p > left:
            break
        if left % p == 0:
            if p > 2:
                c *= (p-1)/(p-2)
            while left % p == 0:
                left //= p
    if left > 2:
        c *= (left-1)/(left-2)
    return float(c)


def audit(n, spf, prime, primes):
    q = np.arange(2*n//5+1,3*n//5+1, dtype=np.int32)
    y = fifth_over_38(n)
    good = spf[q] > y
    comp = good & ~prime[q]
    P = prime[n-q]
    total = int((good & P).sum())
    c = int((comp & P).sum())
    g = int((P & prime[q]).sum())
    assert total == c+g
    # Independently remove the forbidden residues in increasing order.
    active = P.copy()
    losses = 0
    for p in primes:
        p = int(p)
        if p > isqrt(int(q[-1])):
            break
        sl = slice(-int(q[0]) % p, None, p)
        if p > y:
            losses += int(active[sl].sum())
        active[sl] = False
    assert losses == c and int(active.sum()) == g
    B = int(comp.sum())
    rho = c*log(n)/(singular_model(n,primes)*B)
    print(n,y,B,total,c,g,round(rho,6))


def bridges(n, p, hmax, spf, prime):
    q = n-p
    h = np.arange(2,hmax+1,2)
    hs = h[prime[q-h]&prime[q+h]]
    assert prime[p] and not prime[q] and spf[q] > fifth_over_38(n)
    assert all(int(k) % int(spf[q]) for k in hs)
    assert list(hs) == [6,30,36]
    assert prime[4919] and prime[5081] and 4919+5081==n
    print('shared endpoint example',n,p,q,'least factor',spf[q],'shifts',list(map(int,hs)))


def main():
    certify()
    ns = (100_000, 1_000_000, 10_000_000, 30_000_000, 30_000_002)
    size = max(ns)
    spf = least_factors(size)
    prime = spf == np.arange(size+1, dtype=np.int32)
    prime[:2] = False
    primes = np.flatnonzero(prime[:100_001])
    assert len(primes) == 9592
    print('N floor_y |B| T C G ratio_approx')
    for n in ns:
        audit(n,spf,prime,primes)
    bridges(10000, 4733, 39, spf, prime)


if __name__ == '__main__':
    main()
