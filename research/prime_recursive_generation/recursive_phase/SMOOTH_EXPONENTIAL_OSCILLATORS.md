# R.2.5.8 — 光滑指数振子与加法惩罚系统 / Smooth exponential oscillators

Date: 2026-12-02. Root R: strong Goldbach. Parent R.2.5. Parallel to R.2.5.7.
Git branch: gb/smooth-exponential-oscillators.
Base: gb/prime-recursive-generation at 4283397a2053fec77833a3596c8e2aa70456ba1a (research tree v1.24).
Status: exact construction and finite example; OPEN independent finite-window zero-existence.
This document records the user-led discussion and its illustrative calculation. No new large-scale experiment or universal proof is claimed.

## 1. Motivation and original model

Set N=2M, z=floor(sqrt(N)), L=M-z-1. Consider integer d in [0,L], so both M-d and M+d exceed z. Small endpoint exceptions require separate handling.
For each prime r<=z define D_r(n)=1 if r divides integer n, and 0 otherwise.
The original binary oscillator is

\[
G_{r,M}(d)=[1-D_r(M-d)][1-D_r(M+d)].
\]

The previous smooth model uses sin²(π(M-d)/r)sin²(π(M+d)/r). It preserves zero sets but also attenuates valid positions, and product curves are difficult to compare between successive layers. Its derivative and curvature results remain valid and are not deleted.

User's new design requirements: use base e; place a smooth nonnegative penalty in the negative exponent; retain value exactly 1 at legal integer positions, less than 1 at illegal integer positions; turn multiplication into addition without infinite logarithms. The penalty need not be trigonometric.

## 2. Exact smooth cardinal kernel (.8.1, PROVED)

Choose the normalized Fejér kernel
\[
K_r(x)=\left[\frac{\sin(\pi x)}{r\sin(\pi x/r)}\right]^2
=\left|\frac1r\sum_{j=0}^{r-1}e^{2\pi ijx/r}\right|^2
\]
for real x, with value 1 at multiples of r by continuous extension. The finite geometric sum supplies the extension and proves 0<=K_r<=1 by the triangle inequality. It is real analytic, even and r-periodic. At every integer n, K_r(n)=D_r(n) by the roots-of-unity sum. At every noninteger real x, K_r(x)>0 because the numerator is nonzero.

Define
\[
H_{r,M}(d)=K_r(M-d)+K_r(M+d),\qquad
G^{(\lambda)}_{r,M}(d)=e^{-\lambda H_{r,M}(d)},\quad\lambda>0.
\]
H is smooth, even, r-periodic and in [0,2]. G is smooth, even, r-periodic and in [exp(-2lambda),1]. Its integer values are exactly 1, exp(-lambda), exp(-2lambda) according to the number of divisible endpoints. For finite lambda, G never vanishes; do not reuse the old positivity criterion. As lambda tends to infinity the integer samples converge to the original binary oscillator.

## 3. Additive system and exact objective (.8.2, PROVED)

Let r_1<...<r_k be a prefix of the sieving primes. Define
\[
E_k(d)=\sum_{i=1}^k H_{r_i,M}(d),\quad
F_k^{(\lambda)}(d)=\prod_{i=1}^k G^{(\lambda)}_{r_i,M}(d)
=e^{-\lambda E_k(d)}.
\]
Both are smooth, even, and periodic with common period Q_k=prod r_i. E_{k+1}=E_k+H_{r_{k+1}}>=E_k and F_{k+1}<=F_k pointwise. On integer samples E_k is exactly the endpoint divisibility multiplicity, not an approximation. All survivors retain F=1 at every stage; illegal points have F<=exp(-lambda). For k>=1, E_k is strictly positive at every noninteger real point. Thus zeros of E_k (and global maxima F=1, when attained) occur only at legal integers. This reverses the roles of zeros in the earlier sine-product model.

For the full cutoff k=pi(z), equivalent objectives are
\[
\min_{d\in[0,L]\cap\mathbb Z}E_k(d)=0
\iff \max_{d\in[0,L]\cap\mathbb Z}F_k^{(\lambda)}(d)=1
\iff \exists d: M-d,\ M+d\text{ are both prime}.
\]
The last equivalence concerns only the restricted physical interval. It does not cover representations involving a small endpoint <=z. Since [0,L] is compact and noninteger points cannot be zeros, the continuous minimum on that closed interval is zero iff the integer minimum is zero. A merely small continuous minimum does not automatically certify an integer witness. Changing lambda changes the contrast, not the integer survivor set.

## 4. Example N=100 (.8.3, EXACT finite illustration)

M=50, z=10, L=39; primes 2,3,5,7. The displayed graphs in the discussion use a common vertical scale (no layer-dependent normalization), default lambda=2, adjustable including lambda=6.

| Prefix | Survivors | Newly excluded since prior layer |
|---|---|---|
| 2 | 20 odd integers 1,...,39 | 20 even integers |
| 2,3 | 3,9,15,21,27,33,39 | 13 |
| 2,3,5 | 3,9,21,27,33,39 | d=15 |
| 2,3,5,7 | 3,9,21,33,39 | d=27 |

Final pairs: (47,53), (41,59), (29,71), (17,83), (11,89). These are exact small-input modular calculations, not evidence of a universal theorem.

Reproduction and plots (Python 3 + numpy + matplotlib; code supplied for reproduction, not executed in this documentation step):
```python
import numpy as np
import matplotlib.pyplot as plt

M, L = 50, 39
primes = [2, 3, 5, 7]
lam = 2.0  # adjust to 6 to reproduce stronger contrast

def K(x, r):
    x = np.asarray(x, dtype=float)
    # finite sum avoids removable singularities
    return abs(np.mean(np.exp(2j*np.pi*x[..., None] *
                              np.arange(r)/r), axis=-1))**2

x = np.linspace(0, L, 1951)
d = np.arange(L+1)
E = np.zeros_like(x)
m = np.zeros_like(d)
for r in primes:
    old = m.copy()
    E += K(M-x,r) + K(M+x,r)
    m += ((M-d)%r==0).astype(int) + ((M+d)%r==0).astype(int)
    print(r, d[m==0].tolist(), d[(old==0)&(m>0)].tolist())
    for name, curve, samples, ymax in [
        ("additive", E, m, 8),
        ("exponential", np.exp(-lam*E), np.exp(-lam*m), 1)]:
        fig, ax = plt.subplots(figsize=(11,3))
        ax.plot(x, curve)
        ax.scatter(d, samples, c=np.where(m==0,"green",
                   np.where(old==0,"red","gray")), s=15)
        ax.set(xlim=(0,L), ylim=(0,ymax*1.02),
               xlabel="d", ylabel=name, title=f"N=100, through r={r}")
        fig.tight_layout()
        fig.savefig(f"{name}_r{r}.png",dpi=150)
        plt.close(fig)
```

## 5. Next research questions (.8.4, OPEN)

These are prospective tasks, not findings:
1. Derive and study the exact local Fourier expansion of K_r and H_r. Unlike the old product, E adds frequencies from each oscillator rather than generating mixed frequencies by multiplication. The local shift phases may still produce signed coefficients; do not presume positivity.
2. Study successive layer geometry, including integer stationary points, local extrema, derivative and curvature changes, and the first layer that could remove every survivor. Compare analytic constraints with earlier R.2.5.4 and R.2.5.7 results.
3. Seek an independent finite-window lower-than-one certificate for integer E or an exact zero-existence theorem. On integer samples E<1 iff E=0. A continuous E<1 is not sufficient without a rounding bound. Distinguish full-period CRT feasibility from the short physical interval.

Success: a rigorous noncircular estimate on the actual integer window sufficient for nonemptiness at full cutoff. Exit: if smooth addition merely reproduces divisibility counts or earlier sieve/CRT obstructions without an independent constraint, record the obstruction and return to R.2.5. Preserve the earlier local-energy branch R.2.5.7.3.4 as a parallel open option. No claim of novelty or solution of Goldbach.
