# R.2.5.5 — Global spectral orbit audit

Date: 2026-11-29. Parent R.2.5; root R. Initial overnight research handoff.
Decision: NO-GO for any proof using only permutation-invariant summaries of the full-period spectrum and a common window length. Frequency-location-aware analysis remains OPEN.

## Motivation and scope

The previous stagewise non-collapse routes have been parked. Test a global invariant of the whole pure periodic oscillator product without tracking stages. Let T be a finite set of primes including 2, Q=prod_{p in T}p, and F_M(d)=prod_{p in T}1_{d != ±M mod p}. The normalized DFT is c_M(k)=Q^(-1) sum_{d mod Q} F_M(d) exp(-2 pi i k d/Q). It is real since F_M is even. Windowed nonemptiness is the question; actual Goldbach uses the physical interval and a moving square-root cutoff.

## 1. Exact unit orbit (R.2.5.5.1, PROVED)

If gcd(M,Q)=gcd(M',Q), there exists a unit a modulo Q with M'=aM mod Q. At each p dividing M both M and M' are zero, so choose a=1 mod p. Otherwise choose a=M'/M mod p. CRT combines these nonzero residues.

For every integer d, F_{M'}(ad)=F_M(d): multiplication by a preserves every local equality d=±M mod p. Changing variables in the DFT gives c_{M'}(k)=c_M(ak mod Q). Thus the entire signed multiset of coefficients, zero mode, absolute moments of all orders, and counts of positive/negative/zero coefficients agree. These statistics depend only on which sieving primes divide M, not the exact placement of the forbidden residue pairs.

For a fixed weight w supported on a finite interval, W(M)=sum_d w(d)F_M(d), the unit permutation does not in general preserve the window or its Fourier transform. The exact phase/frequency alignment is additional information, even though coefficients are real.

## 2. Exact obstruction (R.2.5.5.2, REFUTED hypothesis)

Test the claim that equal signed full-period spectral multisets and equal window lengths determine whether the window has a survivor. Choose T={2,3,5}, Q=30, M=14 and M'=22. Both gcds with Q equal 2. The unit a=23 satisfies 23*14=22 mod30. Hence their full spectra are permutations of one another, with common zero coefficient (1/2)*(1/3)*(3/5)=1/10. Both centers satisfy the physical safe-window requirement on [0,3], and all three sieving primes are at most sqrt(2M) for both.

The masks for 2 and 3 leave only d=3 in [0,3] (d odd and divisible by 3). At M=14, the mask for 5 leaves d=3: M±3=11,17. At M'=22, the mask for 5 removes d=3: M'+3=25. Thus the first window contains a survivor and the second contains none. The same distinction holds with any strictly positive symmetric weight on [-3,3]. The example is an exact counterexample to spectral-summary-only determination in general centered windows, not to Goldbach and not to positivity in the full physical interval.

Direct exact residue enumeration is enough to reproduce:
```js
const T=[2,3,5],Q=30,a=23;
const F=(M,d)=>Number(T.every(p=>(M-d)%p!==0&&(M+d)%p!==0));
for(let d=0;d<Q;d++)if(F(14,d)!==F(22,a*d))throw Error("orbit mismatch");
console.log([14,22].map(M=>({M,residues:[...Array(Q).keys()].filter(d=>F(M,d)),window:[0,1,2,3].filter(d=>F(M,d))})));
```
This is a proof-based audit; no additional large numerical experiment is needed. The spectrum permutation follows exactly from the CRT, not from floating-point spectral comparisons.

## 3. Research return decision

Park permutation-invariant spectral summaries as an independent route. This does not rule out a bound that exploits the dependence of M, the cutoff and physical interval, or the full frequency labels. Keep R.2.5 OPEN and return to that node for a frequency-aligned approach, e.g. explicit weighted cancellation estimates conditioned on modulus denominators, rather than another global histogram or spectral moment calculation. If no noncircular estimate becomes available, return to R.2 and evaluate root-level alternatives. Do not repackage the prior finite-interval obstacle as a new positive theorem.

The overnight runs should use the latest research tree, update it after each completed round, preserve failed hypotheses and provide a morning GO/NO-GO report. No proof of Goldbach, no claim of continuous execution.
