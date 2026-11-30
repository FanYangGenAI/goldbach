# R.3.1 — Difference correlation versus reflection correlation
Date: 2026-11-30. Parent R.3 (two-point arithmetic correlations); root R (strong Goldbach).
Decision: NO-GO for determining pointwise sum positivity from difference correlations alone; GO for investigating arithmetic constraints on Fourier phase.

Historical audit: gb/hub docs/research/current_conclusions.md (2026-11-23) explicitly retracts the original sub-binomial rigidity claim, reports excess variance relative to a specified stratified permutation model, and warns that the linear zeta template's 0.2% explained variance is not a bound on all zeta contributions. Its moment sufficient conditions are standard and lack uniform estimates. Do not reuse these as proofs. This round addresses a different identifiability question: even exact knowledge of every difference correlation, not merely low-order spectral summaries, may fail to determine reflection correlation.

## Proposition (proved)
For any prescribed finite collection of moduli there are two finite sets of positive odd integers with identical cardinality, endpoints, residue histograms for those moduli, and exact ordered difference counts at every integer lag, but different sumset support. In particular the complete Fourier power spectrum does not determine pointwise positivity of the self-convolution. This is a countermodel for generic finite sets, not for the actual primes.

Proof: let A={0,1,4}, B={0,10,23}, U=A+B, V=A+(23-B). The sums are unique because distinct B elements differ by more than the diameter of A; likewise for 23-B. Thus U={0,1,4,10,11,14,23,24,27}, V={0,1,4,13,14,17,23,24,27}. For a set S write P_S(z)=sum_{s in S} z^s. Then P_U=P_A P_B and P_V=z^23 P_A P_B(z^-1). Consequently P_U(z)P_U(z^-1)=P_V(z)P_V(z^-1) as Laurent polynomials. Coefficients give identical ordered difference counts at every lag; evaluation on the unit circle gives identical power spectra at every frequency, not just a multiset of magnitudes. But the coefficient of z^22 in P_U^2 is 1 (11+11), and in P_V^2 is zero. For a non-diagonal example the coefficient at 10 is 2 in U and zero in V (0+10 and 10+0). Both sets have endpoints 0,27. Choose Q an even common multiple of the prescribed moduli and map s to 1+Qs. Both resulting sets have nine odd positive integers, all congruent to 1 in every prescribed modulus, and the same endpoints. Their difference counts remain identical (scaled lags), whereas at target 2+10Q the ordered sum counts are 2 and 0. This proves the proposition. No claim that these sets consist of primes, or match the prime residue histograms, is made.

## Exact check
Executed enumeration of ordered pairs for U,V over all lags -27..27 confirms equality. At sum 22 counts are (1,0); at 27 counts are (4,6). Reproduction:
```js
const U=[0,1,4,10,11,14,23,24,27],V=[0,1,4,13,14,17,23,24,27];
const c=(a,s,k)=>a.reduce((n,x)=>n+a.filter(y=>x+s*y===k).length,0);
console.log(Array.from({length:55},(_,i)=>i-27).every(k=>c(U,-1,k)===c(V,-1,k)));
console.log([10,22,27].map(k=>[k,c(U,1,k),c(V,1,k)]));
```

## Implication and boundary
For real prime weights f on a finite interval, difference correlation has transform |F|², whereas sum correlation has transform F². The latter requires phase information. Even exact all-lag difference data for a generic finite set, plus the specified endpoint and modular summaries, are insufficient. This does not rule out a prime-specific theorem using difference data plus arithmetic structure; it does not claim the prime sequence has a homometric partner. It differs from R.2.5.5, which discards frequency labels: here every labeled power value agrees. It also does not refute direct estimates of reflection correlation or higher-order phase-sensitive statistics.

Next: investigate whether a phase-sensitive identity using a third-order correlation (bispectrum) can isolate an independently estimable quantity relevant to reflection positivity, rather than merely reconstructing the original sequence. Success requires a noncircular bound at a single even target; exit if reconstruction alone is equivalent to knowing the original primes. No Goldbach proof or novelty claim.
