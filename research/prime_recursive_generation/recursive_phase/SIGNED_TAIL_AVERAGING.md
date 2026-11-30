# R.3.4 — Signed divisor-tail cancellation on average
Date 2026-11-30. Parent R.3. Root strong Goldbach.
Decision: PROVED average signed cancellation; NO-GO as a single-target certificate without additional estimates. Return to R for independent direction review.

Let x be an integer, U=floor(sqrt(x)), T(n)=sum_{d|n,d>U} mu(d) log(n/d), as in MOBIUS_TRUNCATION_AUDIT. Define C(N)=sum_{n<N} Lambda(n) T(N-n). Unlike the absolute-tail audit, we control the signed sum, uniformly in the upper summation limit y<=x, including parity.

## Proof
The classical prime number theorem in its equivalent Möbius form M(t)=sum_{d<=t}mu(d)=o(t) implies the same for the odd-restricted sum O(t): M(t)=O(t)-O(t/2), hence O(t)=sum_{j>=0}M(t/2^j)=o(t), by splitting the geometric series into large and bounded arguments. The even-restricted sum is -O(t/2)=o(t). For either parity class let epsilon(U) be the supremum of |restricted partial sum(t)|/t for t>=U; take the maximum including unrestricted sums. Then epsilon(U)->0.

For either parity b, expand sum_{m<=y,m=b mod 2} T(m) by m=dk, d>U. For fixed k<=y/U, the parity condition either excludes all d, allows all d, or restricts d to one parity. The inner signed sum over U<d<=y/k is bounded by epsilon(U)(y/k+U)<=2 epsilon(U)y/k. Consequently the uniform bound is O(epsilon(U) x log² x). To get o(x) rather than this weaker estimate, use the classical PNT error bound M(t)=O(t exp(-c sqrt(log t))) (standard zero-free region for zeta). The geometric series argument above yields the same bound for O(t) with a possibly smaller c: split j at log_2(t)/2; the remaining terms are O(sqrt(t)). Thus epsilon(U)=O(exp(-c' sqrt(log U))) and the parity-restricted signed sums are o(x), uniformly in y<=x. This uses the quantitative PNT, not merely qualitative PNT.

Now interchange the finite sums over even N<=x:
sum C(N)=sum_{n<x} Lambda(n) sum_{m<=x-n,m=n mod 2} T(m).
By the uniform estimate and sum Lambda(n)=O(x), the signed total is o(x²), indeed O(x² log² x exp(-c'' sqrt(log x))). The same proof applies with upper limit Y<=x while retaining the cutoff U. No Goldbach hypothesis is used. This complements the previous Omega(x²) negative summand mass: there is substantial cancellation in the aggregate, but no pointwise conclusion. A signed mean is not a mean absolute bound, nor an exceptional-set estimate.

## Finite diagnostic
For x=10000,U=100, compute mu by multiplying -1 for each prime divisor and setting multiples of prime squares to zero, Lambda by assigning log p to powers of p, and L(n)=sum_{d|n,d<=U}mu(d)log(n/d). For all even N=2..10000 compute C(N) by convolution with Lambda-L. Double precision results: min C(N)/N=-0.8231871530370694 at N=9240; max=0.11971294912660788 at N=7816; sum=-3226112.8321571923. This is a finite diagnostic, not a rigorous sign certificate or asymptotic test. Reproduction in Python:
```python
import math
x=10000; U=100
mu=[1]*(x+1); lam=[0.]*(x+1); L=[0.]*(x+1)
mu[0]=0
for p in range(2,x+1):
    if any(p%d==0 for d in range(2,math.isqrt(p)+1)): continue
    for j in range(p,x+1,p): mu[j]*=-1
    for j in range(p*p,x+1,p*p): mu[j]=0
    j=p
    while j<=x:
        lam[j]=math.log(p); j*=p
for d in range(1,U+1):
    for n in range(d,x+1,d): L[n]+=mu[d]*math.log(n/d)
rows=[(sum(lam[n]*(lam[N-n]-L[N-n]) for n in range(1,N))/N,N) for N in range(2,x+1,2)]
print(min(rows),max(rows),sum(v*N for v,N in rows))
```
The equivalent JavaScript loops were executed; Python reproduction is supplied but not separately run.

## Decision
The signed estimate is genuinely independent but only averaged. The missing single-target estimate involves cancellation of mu(d) against Lambda(N-dk), not against a constant; the Mertens bound does not apply to that weighted sum. No claim that all bilinear methods fail. Park this specific route and R.3 pending an independent pointwise estimate. Return to root to assess a distinct approach, e.g. whether a prime-sensitive additive-combinatorial structural theorem can yield a uniform certificate without assuming binary prime correlations. No novelty or Goldbach proof claimed.
