# R.3.2 — Bispectrum identifiability and stability audit
Date: 2026-11-30. Parent R.3; root R strong Goldbach.
Decision: NO-GO for reconstruction alone as a proof; exact phase recovery is possible, but no independent arithmetic bound follows.

## 1. Exact phase recovery (R.3.2.1)
Let L be an odd prime, f a nonzero nonconstant rational nonnegative function on Z/LZ. Set F(k)=sum_x f(x) exp(-2πikx/L). Define T(a,b)=sum_x f(x)f(x+a)f(x+b). Its two-dimensional Fourier transform is B(k,l)=F(k)F(l)conj(F(k+l)), by changing variables in each sum. F(0)>0. Every other F(k) is nonzero: otherwise the rational polynomial of degree <=L-1 with coefficients f(x) vanishes at a primitive Lth root and is a constant multiple of 1+z+...+z^(L-1), contrary to nonconstancy.

If another rational nonnegative function g has the same T, then G(0)=F(0) by B(0,0), and |G(k)|=|F(k)| by B(k,0). Thus H(k)=G(k)/F(k) has modulus one and H(k+l)=H(k)H(l). Consequently H(k)=exp(-2πikt/L) for an integer t, and g(x)=f(x-t). Conversely translations preserve T. This is an elementary finite-group instance of bispectral phase retrieval, not a novelty claim. An anchor (e.g. known least support point on a zero-padded interval shorter than half the period, with the support constrained to that interval and fixed endpoints) can remove translation ambiguity: the unique largest cyclic gap is the exterior gap, so its following support point fixes the translation. For prime indicator on [2,X], take L>2X and anchor at 2.

Thus exact complete triple data and anchor recover the entire prime indicator. They do not provide an independent estimate of the reflection convolution. The explicit recurrence B(k,1)=F(k)F(1)conj(F(k+1)) divides by Fourier magnitudes; nonvanishing alone gives no useful uniform stability estimate.

## 2. Quantitative obstruction to averaged triple data (R.3.2.2)
For finite nonnegative indicators f=1_P and g=1_A with A subset P in [1,X], write m=|P| and d=|P\A|. Work on a cyclic group of prime length L>2X. Then T_f>=T_g pointwise, and summing over a,b gives exactly
 sum_{a,b}(T_f-T_g)=m^3-(m-d)^3 <=3dm^2.
The same counting argument holds for all integer lags without wraparound. More generally the full order-r translation-invariant correlation has total loss m^r-(m-d)^r <=r d m^(r-1). Hence relative L1 loss <=r d/m.

Apply the sparse-deletion construction already proved in EXCEPTION_PROPAGATION_AUDIT.md: A is a subset of actual primes with infinitely many specified even holes, and d=O(X/log²X), m~X/log X. The full triple correlation of A differs from that of P by only O(1/log X) in relative L1 norm, despite missing infinitely many even sums. The same holds for any fixed order r, and even r=o(log X) with relative loss o(1). No assumption of Goldbach is needed to construct A. This does not say that P and A differ at every specified target (that would require actual representations), nor that they match pointwise triple asymptotics or all arithmetic theorems. It shows that a proof based only on asymptotically vanishing relative global correlation error plus the marginal/density-one properties in PROP cannot exclude holes in generic subsets of primes.

The normalized Fourier bispectrum difference also obeys a uniform absolute bound |B_f(k,l)-B_g(k,l)|<=3dm² by the triangle inequality applied to T. Relative to the DC scale m³ this is o(1), not a relative bound at small individual frequencies. Thus neither global L1 closeness nor uniform error measured on the DC scale suffices as a generic certificate.

## 3. Exact small countercheck (R.3.2.3)
Take P={2,3,5,7,11}, A=P\{7}, L=23. At target 14 the ordered representation counts are 3 and 2, so use target 12 instead: P has 5+7 and 7+5, A has neither (11+1 absent). Triple total loss is 125-64=61. This is an illustrative finite check, not asymptotic evidence.

## 4. Decision and next step
Park exact bispectrum reconstruction and averaged higher-order correlation as stand-alone proof routes. R.3 remains open. Next evaluate arithmetic phase information from multiplicative identities for the von Mangoldt function, specifically whether a bilinear decomposition yields a sign-sensitive single-target estimate beyond the classical parity barrier. Require a concrete new bound or a precisely stated obstruction; do not treat a Vaughan/Heath-Brown identity itself as progress toward positivity. No Goldbach proof claimed.
