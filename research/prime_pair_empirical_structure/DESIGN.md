# Prime-pair empirical structure: first-principles research design

Status: exploratory; not a proof. Parent: gb/kalman-oscillator-inverse-design. No oscillator, sieve representation, Fourier, or Kalman framework is assumed; computational prime enumeration is merely measurement.

## Questions
For every even N=2M>=4 define D_M={d integer: 0<=d<=M-2, M-d and M+d prime}. Count each unordered pair once, including d=0. Let R_M=|D_M|, minimum/maximum distances (undefined if empty), sorted gaps and normalized distances d/M. Signed support is D_M union -D_M. Study the complete support, not just nearest pair.

Q1: Which distance/count patterns survive changing N and scale? Record complete D_M, counts, extrema, gaps, distance distributions, and exceptional cases. Distinguish arithmetic identities from empirical regularities.

Q2: How does D_M change to D_(M+1)? Measure fixed-offset overlap (both endpoints shift by 1), fixed-left-prime and fixed-right-prime overlap (the other endpoint shifts by 2), births/deaths, Jaccard, counts and mod classes. Track endpoint orientation and handle d=0, d=1 and prime 2 explicitly. A fixed-offset overlap is not a fixed-prime overlap. Test exact identities and search for counterexamples to naive persistence or monotonicity.

## Initial experiment (chosen scope)
Enumerate all even N=4..20000 using exact Eratosthenes prime flags; cross-check N<=200 against independent trial division. Compute the full sets, summary distributions and adjacent transitions. This range is a pilot, not a mathematical bound. Later scale with segmented or vectorized methods and hold-out intervals; use modularly conditioned baselines before interpreting apparent correlations.

## Proof program
Observe -> formulate -> seek counterexamples -> prove -> design F_M only if a structural constraint warrants it. A symmetric function is a downstream representation, not an assumed source of nonvanishing. A proof must exclude empty D_M for arbitrary M without presupposing Goldbach; count correlations, finite checks and tautological encodings are insufficient. Compare any candidate constraints against known arithmetic identities. Record negative results and exceptions.
