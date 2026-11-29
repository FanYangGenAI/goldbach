# Parseval energy criterion for survival under one additional oscillator

Date: 2026-11-29. Status: proved conditional lemma, not a proof of Goldbach.
Depends on MIDPOINT_SYMMETRIC_OSCILLATORS.md.

## 1. Setup and scope

Write N=2M. Use pure periodic masks G_{r,M}(d) excluding the residue set B={M,-M} mod r, of cardinality nu in {1,2}. For an exact primality implication with the pure masks, choose an integer 0<=L<=M-floor(sqrt(N))-1, when such an L exists, so both candidates exceed sqrt(N) throughout [-L,L]. Small inputs and exceptional small-prime candidates require separate treatment; see the preceding memo. Terminal prime midpoints require no strict pair.

Let F_K be the product of the first K masks. Extend the triangular weight w_L(d)=1-|d|/(L+1) on [-L,L] by zero outside. Define H(d)=w_L(d)F_K(d) and W=sum_d H(d). Assume W>0.

For the next prime r define the nonnegative residue masses

\[
X_b=\sum_{d\equiv b\pmod r}H(d),\quad b=0,\ldots,r-1,
\qquad \sum_bX_b=W.
\]

The next weight is \(W' = W-\sum_{b\in B}X_b\). Define the unnormalized DFT

\[
U_j=\sum_{b=0}^{r-1}X_b e^{2\pi i jb/r},
\quad U_0=W,\quad
\eta=\frac{\sum_{j=1}^{r-1}|U_j|^2}{W^2}.
\]

## 2. The conditional survival lemma (proved)

If W'=0, all masses outside B are zero by nonnegativity. Cauchy–Schwarz gives

\[
W^2=\left(\sum_{b\in B}X_b\right)^2
\le \nu\sum_{b\in B}X_b^2
=\nu\sum_bX_b^2.
\]

Parseval for the stated DFT normalization gives

\[
\sum_{j=0}^{r-1}|U_j|^2=r\sum_bX_b^2
\ge (r/\nu)W^2.
\]

Subtracting the zero mode and taking the contrapositive proves

\[
\boxed{\eta<r/\nu-1\ \Longrightarrow\ W'>0.}
\]

No distributional assumption, Fourier truncation, asymptotic approximation or independence assumption is used.

This proof also holds for arbitrary nonnegative finitely supported H and any forbidden set of nu residues. The strict inequality is sufficient, not necessary. The same sufficient condition remains valid with small-prime exceptions restored because a corrected mask removes no more than its pure periodic counterpart. Exact statements about the wipeout support refer to the pure mask.

## 3. Equivalent collision formulation and quantitative bound

Normalize x_b=X_b/W. Then

\[
1+\eta=r\sum_b x_b^2,\qquad
\eta=r\sum_b(x_b-1/r)^2.
\]

The survival condition is precisely \(\sum_b x_b^2<1/\nu\). This is a condition on the effective number of occupied residue classes (inverse collision probability), not on the number of distinct nonzero Fourier modes.

Writing y_b=x_b-1/r, the vector y has zero sum. The centered indicator of B has squared norm nu(r-nu)/r. Cauchy–Schwarz yields

\[
\frac{W'}W\ge 1-\frac{\nu}r-\frac{\sqrt{\nu(r-\nu)\eta}}r.
\]

Together with W'>=0 this provides a quantitative conditional lower bound. Its right-hand side is strictly positive exactly at the preceding strict energy threshold.

## 4. Symmetric case

For even H, \(X_b=X_{-b}\) and U_j is real. If nu=2 and the next pure mask annihilates H, the two forbidden residue masses must each equal W/2. For nu=1, the unique forbidden residue has mass W. Consequently annihilation forces the exact equality

\[
\eta=r/\nu-1,\qquad
U_j/W=\nu^{-1}\sum_{b\in B}e^{2\pi i jb/r}.
\]

For distinct residues this normalized Fourier fingerprint is cos(2 pi j M/r). For coincident residues it is exp(2 pi i j M/r), a real sign. Equality of eta alone does not imply annihilation; the full fingerprint does.

The earlier sufficient condition is therefore not necessary even in the symmetric setting. A spectrum strictly above the threshold also rules out complete annihilation in the symmetric case, but establishing a uniform inequality avoiding equality is still an open problem.

## 5. Relation to the Fejer approach

The triangular weight has exact transform

\[
\sum_d w_L(d)e^{2\pi i fd}=
\frac{1}{L+1}\left|\sum_{j=0}^L e^{2\pi i fj}\right|^2\ge0.
\]

It does not force the Fourier coefficients of F_K to be nonnegative or guarantee compensation. For example M=15, adding r=3 after r=2 introduces only negative nonzero new frequency coefficients (the previous two positive coefficients shrink). Thus pointwise compensation of newly introduced negative modes is not a universal invariant.

## 6. Research status

The lemma is established by elementary inequalities. It does NOT establish a uniform bound on eta for all M and all prime stages up to sqrt(N), and therefore does not prove Goldbach.

Next: test the normalized collision probability and its gap from 1/nu at every stage, explicitly distinguishing survival from the sufficient certificate. Seek bounds from the previous CRT structure and interval geometry. Report failures of the certificate, even when the mask survives. Do not use a positive full-period density as a substitute for a finite-interval bound.
