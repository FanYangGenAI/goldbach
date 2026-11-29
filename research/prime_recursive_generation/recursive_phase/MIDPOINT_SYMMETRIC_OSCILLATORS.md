# Midpoint coordinates and symmetric oscillator system

Date: 2026-11-29. Status: exact reformulation; existence theorem remains open.

## 1. Research decision

Return to the oscillator/Fourier route. Set aside the sufficient condition comparing prime–prime and semiprime–semiprime counts and its Liouville reformulation, because it directly requires parity-sensitive information.

Preserve the canonical recursive definition from the existing project. Change the coordinates used for the existence problem, not the original strict definition of p*.

## 2. Midpoint distance and the target

For every even integer \(N\ge4\), write \(M=N/2\). For integer \(d\) with \(0\le d\le M-2\), put

\[
p=M-d,\qquad q=M+d.
\]

This is a bijection between these distances and unordered integer decompositions \(N=p+q\) with \(2\le p\le q\). Define

\[
\mathcal D_M=\{d\in\mathbb Z:0\le d\le M-2,\ M-d\in\mathbb P,\ M+d\in\mathbb P\}.
\]

The target is \(\mathcal D_M\ne\varnothing\) for every integer \(M\ge2\). This is equivalent to strong Goldbach. No uniqueness of the solution set is required.

Whenever the set is nonempty define \(d^*=\min\mathcal D_M\). If \(M\) is prime, then \(d^*=0\) and the recursive system terminates under the existing convention. Otherwise \(d^*>0\), and

\[
p^*=M-d^*,\qquad q^*=M+d^*,\qquad M_{k+1}=p^*(M_k)+1
\]

where \(M_k\) in the final expression denotes the original recursive even state, not the midpoint of that state. To avoid this notational collision one may equivalently write \(N_{k+1}=p^*(N_k)+1\), starting at \(N_0=N\). The midpoint coordinates do not redefine the original strict maximum \(p^*\) for nonterminal inputs, nor do they require a strict pair at terminal inputs.

### Exact example checks

The following examples were independently checked by trial division of both candidates at each distance from zero through the first success (no claims of new exhaustive verification of the entire interval):

| N | midpoint M | d* | p | q |
|---:|---:|---:|---:|---:|
| 4 | 2 | 0 | 2 | 2 |
| 8 | 4 | 1 | 3 | 5 |
| 100 | 50 | 3 | 47 | 53 |
| 300 | 150 | 1 | 149 | 151 |
| 1000000 | 500000 | 57 | 499943 | 500057 |
| 10000000000 | 5000000000 | 63 | 4999999937 | 5000000063 |

## 3. Symmetric periodic oscillators

For a prime \(r\), define

\[
D_r(t)=\frac1r\sum_{j=0}^{r-1}\cos(2\pi jt/r)=\mathbf1_{r\mid t}
\quad(t\in\mathbb Z).
\]

In midpoint coordinates the pure periodic mask is

\[
G_{r,M}(d)=[1-D_r(M-d)][1-D_r(M+d)]
=\mathbf1_{\{d\bmod r\notin B_r(M)\}},
\qquad B_r(M)=\{M,-M\}\pmod r.
\]

The masks satisfy \(G_{r,M}(d)=G_{r,M}(-d)\). All forbidden residue pairs are determined by the same midpoint \(M\), not independently chosen. Let \(\nu_r=|B_r(M)|\); then \(\nu_r=1\) if \(r\mid 2M\), and \(2\) otherwise. In particular \(r=2\) always has one forbidden residue, even when \(M\) is odd.

For the first \(K\) prime oscillators, set \(Q_K=\prod_{i=1}^K r_i\) and \(F_{M,K}=\prod_{i=1}^K G_{r_i,M}\). The product is even and \(Q_K\)-periodic. By CRT, the number of allowed residues per complete period is \(\prod_{i=1}^K(r_i-\nu_{r_i})>0\).

### Small-prime exceptions

The pure periodic mask is not exactly primality on the whole candidate interval: a candidate equal to \(r\) must not be excluded by oscillator \(r\). For integers \(t\ge2\), use

\[
\widetilde D_r(t)=D_r(t)-\mathbf1_{t=r},\qquad
\widetilde G_{r,M}(d)=[1-\widetilde D_r(M-d)][1-\widetilde D_r(M+d)].
\]

For \(K_{\max}=\pi(\lfloor\sqrt N\rfloor)\), the product of these corrected masks equals the indicator of \(\mathcal D_M\) on \(0\le d\le M-2\): every composite candidate is strictly larger than a prime divisor no greater than \(\sqrt N\), while prime candidates survive all masks.

The pure periodic product agrees with the corrected one on the restricted distance interval \(0\le d\le M-\lfloor\sqrt N\rfloor-1\) if that interval is nonempty. Proving positivity there is sufficient, not necessary for Goldbach. Exceptional small primes must be accounted for if proving the exact equivalence on the entire interval.

## 4. Exact Fourier coefficients

With \(G_{r,M}(d)=\sum_{j=0}^{r-1}a_r(j)e^{2\pi i jd/r}\),

\[
a_r(j)=\mathbf1_{j=0}-\frac1r\sum_{b\in B_r(M)}e^{-2\pi i jb/r}.
\]

When the two forbidden residues are distinct, this becomes

\[
a_r(j)=\mathbf1_{j=0}-\frac2r\cos(2\pi jM/r).
\]

When the residues coincide, it is
\(a_r(j)=\mathbf1_{j=0}-r^{-1}\cos(2\pi jM/r)\).
In particular if \(r\mid M\) the cosine is 1, but for \(r=2\) and odd \(M\) it is \((-1)^j\). This explicitly handles the parity edge case of the earlier discussion.

All coefficients are real by even symmetry; nonzero coefficients have phase 0 or \(\pi\) in midpoint coordinates.

Because the oscillator primes are distinct, every tuple of local frequency indices corresponds bijectively to one frequency \(f=(\sum_i j_i/r_i)\bmod 1\). Its coefficient is \(\prod_i a_{r_i}(j_i)\). In particular

\[
c_0=\prod_i(1-\nu_{r_i}/r_i)>0.
\]

For a nonempty finite interval \(I\) in the pure periodic regime,

\[
\sum_{d\in I}F_{M,K}(d)=|I|c_0+
\sum_{f\ne0}c_f\sum_{d\in I}e^{2\pi i fd}.
\]

The proof target is positivity at full cutoff (or on a sufficient subinterval), not merely positive density over a full period. The nonzero terms may cancel the zero mode over a short interval. The complete period is generally far larger than the physical candidate interval.

## 5. Equivalent coverage and projection perspectives

The corrected forbidden set of each oscillator on \(0\le d\le M-2\) is \(A_r=\{d:\widetilde G_{r,M}(d)=0\}\). The exact target is that their union cannot cover the candidate interval. Equivalently, the multiplication projections by the corrected masks have a nonzero common image in the finite coordinate Hilbert space. Neither equivalence itself establishes nonemptiness.

## 6. Next research step

Study the centered, real Fourier system and its symmetric residue exclusions, looking for a nontrivial bound on the finite-interval cancellation or on the coverage by the union of the masks. Preserve the full coefficient structure; a truncated strongest-mode spectrum alone is not proof evidence. Compare any prospective inequality against exact small examples and deliberately seek counterexamples.

Established: coordinate bijection, exact mask characterization including exceptions, CRT density, real Fourier factorization, and equivalence of existence formulations.

Open: a uniform nonemptiness proof for every midpoint; a symmetry-based invariant or bound that genuinely strengthens known sieve information. No claim of bypassing the parity barrier or solving Goldbach.
