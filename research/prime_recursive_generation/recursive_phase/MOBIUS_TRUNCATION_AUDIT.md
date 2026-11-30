# R.3.3 — Möbius divisor truncation and signed correction
Date: 2026-11-30. Parent R.3; root R strong Goldbach.
Decision: NO-GO for discarding or assuming a nonnegative tail of the direct divisor truncation; GO for investigating genuinely signed bilinear estimates. No Goldbach proof.

## Proposition and scope
For x>=4 set U=floor(sqrt(x)), L_U(n)=sum_{d|n,d<=U} mu(d) log(n/d), and T_U(n)=Lambda(n)-L_U(n). This is the exact convolution identity Lambda=mu*log, split at U. The proposed shortcut is to obtain a positive truncated reflected correlation and discard the correction as nonnegative or negligible. We disprove that shortcut, not Vaughan's identity or all bilinear approaches.

For primes q>U, L_U(q)=log q and T_U(q)=0. For distinct primes p<=U<q with pq<=x, the only small divisors of pq are 1,p, so L_U(pq)=log p and T_U(pq)=-log p. In particular the tail has a strictly negative contribution on such semiprimes. For distinct primes p,q<=U with pq>U, L_U(pq)=log(pq)-log p-log q=0, so the same correction is not universal across all semiprimes.

## Quantitative absolute-tail obstruction (proved)
For sufficiently large x choose primes p in [sqrt(x)/4,sqrt(x)/3] and q in [2sqrt(x), 5sqrt(x)/2]. All products pq lie in [x/2,5x/6], and p<=U<q. Unique factorization makes the products distinct. The prime number theorem gives each interval Theta(sqrt(x)/log x) primes. Each |T_U(pq)|=log p >= (1/3)log x for sufficiently large x. Thus
 sum_{x/2<=n<=5x/6} |T_U(n)| >> x/log x.
A stronger bound follows by allowing p in [x^(1/4),x^(1/3)] and q in [x/(2p),3x/(4p)]. Uniform PNT for q in these intervals (their lower endpoints tend uniformly to infinity) gives >> x/(p log x) choices. Since log p >= (1/4)log x, their total absolute correction is >> x sum_{x^(1/4)<=p<=x^(1/3)}1/p >> x by the prime harmonic asymptotic (or partial summation of PNT). Products remain distinct since p<sqrt(x)<q. All these corrections are negative. Therefore the negative part of the divisor tail has mass Omega(x), the same order as sum Lambda(n). An absolute L1 estimate o(x) for this truncation is impossible. This is an unconditional statement about genuine primes, not a synthetic countermodel.

## Reflected correlation implication
For even N define G(N)=sum_{1<=n<N} Lambda(n)Lambda(N-n). At fixed x, write G(N)=sum Lambda(n)L_U(N-n)+sum Lambda(n)T_U(N-n) for N<=x. The negative part of the latter summands has total mass Omega(x^2) over even N<=x: restrict m=N-n to the semiprimes above in [x/2,3x/4], and n to odd primes <=x/4. Then m is odd, N even, and sum log n ~ x/4 by PNT. This proves the sum of absolute values of negative summands is Omega(x^2), not that the signed correction itself is negative or large. Cancellation between signs or additional decomposition is indispensable; the estimate does not exclude a signed bound. No inference of pointwise positivity is made. Prime-power contributions to G would also have to be removed in any eventual Goldbach proof.

## Reproduction
The proof uses only unique factorization, the elementary divisor identity and classical PNT/partial summation. Finite check: x=100, U=10, p=5, q=13, m=65, L_U(65)=log 5, T_U(65)=-log 5. With n=3, N=68, the corresponding correction summand is -log 3 log 5. This is an exact counterexample to termwise nonnegativity, not to nonnegativity of the whole reflected sum.

## Next step
Park the direct absolute-tail shortcut. Return to R.3 and investigate whether a signed bilinear estimate exploiting cancellation between divisor blocks can be established without assuming the desired prime-pair correlation. A mere rearrangement of the identity does not meet the success criterion. No novelty claim.
