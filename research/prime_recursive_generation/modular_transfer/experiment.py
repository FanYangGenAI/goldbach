"""Exhaustive modular-class, fixed-seed transfer and Fourier diagnostics.

Requires NumPy. Optional --plot requires matplotlib. All endpoints inclusive.
The prime sieve and closest-pair computation are independent of transfer.
"""
import argparse
from math import isqrt
import json
import numpy as np


def sieve(limit):
    prime = np.ones(limit + 1, dtype=bool)
    prime[:2] = False
    for r in range(2, isqrt(limit) + 1):
        if prime[r]:
            prime[r*r::r] = False
    return prime


def closest(N, prime):
    m = N // 2
    dmin = np.full(len(N), -1, dtype=np.int64)
    dmin[m == 2] = 0
    for parity in (0, 1):
        idx = np.flatnonzero((m % 2 == 1-parity) & (dmin < 0))
        d = parity
        while idx.size:
            idx = idx[m[idx]-d >= 3]
            if not idx.size:
                break
            c = m[idx]
            hit = prime[c-d] & prime[c+d]
            dmin[idx[hit]] = d
            idx = idx[~hit]
            d += 2
    assert np.all(dmin >= 0)
    p, q = m-dmin, m+dmin
    assert np.all(prime[p] & prime[q] & (p+q == N))
    return p, q


def run():
    moduli = [30, 210, 2310, 30030]
    factors = [2, 3, 5, 7, 11, 13]
    N = np.arange(1_021_020, 1_921_920, 2, dtype=np.int64)
    prime = sieve(int(N[-1]))
    p, q = closest(N, prime)
    D = q-p
    results = []
    for M in moduli:
        residues = np.arange(0, M, 2)
        A = np.ones(len(residues), dtype=np.int64)
        for r in factors:
            if M % r == 0:
                A *= np.where(residues % r == 0, r-1, r-2)
        # One canonical seed pair for every residue class.
        N0 = M + residues
        p0, q0 = closest(N0, prime)
        assert np.all(np.gcd(p0, M) == 1)
        assert np.all(np.gcd(q0, M) == 1)
        idx = (N % M) // 2
        k = (N-N0[idx]) // M
        a, b = p0[idx], q0[idx]
        assert np.all(k >= 0) and np.all(a+b+M*k == N)
        success = np.zeros(len(N), dtype=bool)
        pending = np.arange(len(N))
        for i in range(int(k.max())+1):
            pending = pending[k[pending] >= i]
            if not pending.size:
                break
            x = a[pending]+M*i
            y = b[pending]+M*(k[pending]-i)
            hit = prime[x] & prime[y]
            success[pending[hit]] = True
            pending = pending[~hit]
        bad = np.flatnonzero(~success)
        example = None
        if bad.size:
            j = bad[0]
            example = [int(v) for v in (N[j], N0[idx[j]], a[j], b[j], p[j], q[j])]
        h = len(N)//2
        mu1 = np.bincount(idx[:h], weights=D[:h], minlength=len(A))/np.bincount(idx[:h], minlength=len(A))
        mu2 = np.bincount(idx[h:], weights=D[h:], minlength=len(A))/np.bincount(idx[h:], minlength=len(A))
        row = dict(M=M, classes=len(A), admissible_min=int(A.min()),
                   admissible_max=int(A.max()), transferred=int(success.sum()),
                   failed=int(len(bad)), success_rate=float(success.mean()),
                   half_correlation=float(np.corrcoef(mu1, mu2)[0,1]),
                   first_failure=example)
        if M == 30:
            row["density_groups"] = [
                dict(admissible=int(v), classes=int((A == v).sum()),
                     mean_gap=float(D[A[idx] == v].mean())) for v in np.unique(A)]
        results.append(row)
    signal = D.astype(float)-D.mean()
    fft = np.fft.rfft(signal)
    power = np.abs(fft)**2
    power[1:-1] *= 2
    shares = {}
    for r in factors[1:]:
        assert len(N) % r == 0
        inds = np.arange(1, (r+1)//2)*(len(N)//r)
        shares[str(2*r)] = float(power[inds].sum()/power.sum())
    return dict(N_min=int(N[0]), N_max=int(N[-1]), count=len(N),
                missing=0, modular=results, pure_period_variance=shares)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--plot", action="store_true")
    args = parser.parse_args()
    result = run()
    print(json.dumps(result, indent=2))
    if args.plot:
        import matplotlib.pyplot as plt
        shares = result["pure_period_variance"]
        plt.bar(list(shares), [100*v for v in shares.values()])
        plt.xlabel("Period in N")
        plt.ylabel("Share of total gap variance (%)")
        plt.tight_layout()
        plt.show()
