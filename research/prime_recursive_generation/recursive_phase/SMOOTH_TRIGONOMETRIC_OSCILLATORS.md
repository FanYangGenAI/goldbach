# R.2.5.7 — Smooth trigonometric oscillator redesign

Date: 2026-12-02. Parent R.2.5 (finite-interval Fourier analysis).
Status: EXACT local model and spectrum; OPEN finite-interval positivity.
Motivation: user returns to the oscillator definition and requests a continuous differentiable replacement, rather than changing only the external window.

## 1. Original model and design constraints

Let N=2M, d be the integer distance from the midpoint, and r a prime. Define D_r(x)=1 if r divides integer x, and 0 otherwise. The original pure periodic oscillator is

\[
G_{r,M}(d)=[1-D_r(M-d)][1-D_r(M+d)].
\]

The original function is discrete; discontinuity refers to an extension to the real line. Preserve the exact integer zero set, strict positivity at allowed integers, period r and even symmetry. Binary values are not necessary. Smoothness and simpler spectra are additional design goals.

The normalized discrete Fourier coefficients are

\[
c_r(j)=\frac1r\sum_{d=0}^{r-1}G_{r,M}(d)e^{-2\pi i jd/r}.
\]

Evenness cancels imaginary parts. For odd r not dividing M, the forbidden residues ±M are distinct, and c_r(j)=-(2/r)cos(2πjM/r) for nonzero j modulo r. If the forbidden residues coincide (including r=2), the nonzero coefficient is instead -1/r times the phase at the single forbidden residue.

## 2. Exact smooth replacement (.7.1)

For real d define

\[
\widetilde G_{r,M}(d)=
\sin^2\left(\frac{\pi(M-d)}r\right)
\sin^2\left(\frac{\pi(M+d)}r\right).
\]

It is real analytic, infinitely differentiable, even, r-periodic and takes values in [0,1]. On integer d it is zero exactly when r divides M-d or M+d; otherwise strictly positive. This follows from sin(πx/r)=0 iff x/r is an integer. Every integer support is unchanged, including the coincident-root cases.

For any finite set T of primes, the redesigned product and the binary product have identical integer support. This is exact, not an approximation. On a finite integer window with strictly positive weights, the redesigned weighted sum is positive iff the original window has a survivor.

The pure-mask domain caveat from MID remains: for z=floor(sqrt(N)), restrict both endpoints to >z, or separately handle exceptions where a candidate equals its sieving prime.

## 3. Five-mode expansion (.7.2)

Set a=cos(2πM/r), theta=2πd/r. Product-to-sum gives

\[
\widetilde G_{r,M}(d)=\frac14(\cos\theta-a)^2
=\frac{2a^2+1}{8}-\frac a2\cos\theta+\frac18\cos(2\theta).
\]

The continuous Fourier series on the circle of length r has only five possibly nonzero modes:

| mode j | frequency j/r | coefficient |
|---|---|---|
| 0 | 0 | (2a²+1)/8 |
| ±1 | ±1/r | -a/4 |
| ±2 | ±2/r | 1/16 |

For a>0 only the first harmonics are negative; for a<=0 all coefficients are nonnegative. If r divides M, a=1 and negative coefficients remain. For integer samples the DFT coefficients sum the continuous coefficients over modes congruent modulo r. For primes r>=5 the five modes are distinct; r=2,3 require aliasing. Hence the five-mode statement refers to the continuous series, not five independent discrete bins for small primes.

The preceding discussion also established a separate discrete redesign: for odd r not dividing M, G+2D_r(d) preserves support and has nonnegative DFT coefficients, since its nonzero modes equal 2(1-cos(2πjM/r))/r. A nonzero function with nonnegative DFT coefficients must have positive value at d=0 and attain its maximum there (Fourier inversion and triangle inequality). Thus full nonnegativity is impossible when the support excludes zero. The smooth redesign is distinct and particularly sparse.

## 4. Next research objective (.7.3, OPEN)

Analyze the product up to sqrt(N) and the nonzero-frequency contributions to a finite weighted integer sum. Compare with binary masks and triangular/power windows. The global spectrum involves sums of frequencies, collisions and signed coefficient products; five local modes do not imply five global modes or a small global error. A positive continuous integral does not imply a positive integer sum; a positive zero mode alone is insufficient.

Success: independent finite-integer positivity criterion with uniform estimates at the required cutoff. Exit: if spectral simplification only relocates the prior high-frequency error or support obstacle, record the limitation and return to R.2.5. No experiment or universal Goldbach proof is claimed.

References: MID, PAR, ORBIT, DENOM and user discussion on 2026-12-01/02. Elementary identities; no novelty claim.
