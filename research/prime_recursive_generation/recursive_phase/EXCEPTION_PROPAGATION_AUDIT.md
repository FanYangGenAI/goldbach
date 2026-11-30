# R.2.5.4.6 — Exception propagation: feasibility audit

Date: 2026-11-29. Root R: strong Goldbach. Parent R.2.5.4.
Decision: NO-GO for propagation based solely on fixed-cutoff periodicity, prime-count asymptotics and density-one additive behavior. General arithmetic propagation remains open.

## 1. Goal and necessary distinction

If a hypothetical Goldbach exception forces sufficiently many other exceptions, an established power-saving exceptional-set bound could give a contradiction. Montgomery–Vaughan prove E(X)=O(X^(1-delta)) for some delta>0. This bound alone does not exclude one exception, or an infinite sufficiently sparse set. A proof must derive a quantitative lower bound for *actual* exceptions at a scale where it contradicts the upper bound, not for a fixed-window or fixed-cutoff surrogate. We do not need the sharpest modern exponent.

Reference: The exceptional set of Goldbach numbers (II), Acta Arithmetica 92(1), https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/92/1/111831/the-exceptional-set-of-goldbach-numbers-ii ; recent review https://link.springer.com/article/10.1007/s10476-026-00191-z (abstract and theorem summary consulted).

## 2. Fixed-cutoff periodicity is not propagation (.6.1, proved)

For fixed prime cutoff z>=2, let Q=prod_{p<=z}p. In midpoint coordinates, the pure mask F(M,d)=prod_{p<=z}1_{d != ±M mod p} is Q-periodic in M and d separately. If a fixed finite window has zero survivors at M, that same window is empty at M+kQ. But physical Goldbach windows increase with M, and the cutoff increases as well. Every fixed-cutoff full d-period contains A(M)=prod_{p<=z}(p-nu_p)>0 survivors because N=2M is even. For large positive k, the physical candidate window at M+kQ contains a complete period, hence has positive survivors at the original cutoff, regardless of whether the old fixed window was empty. This is not a proof about the new full cutoff; it shows why a replicated fixed-window zero cannot establish a new actual exception.

Also, if the original N grows with cutoff z=floor(sqrt(N)), log Q~sqrt(N) by PNT. One shift by the original period already creates a new scale exponentially larger than N. Counting translations while holding the cutoff fixed therefore does not yield the needed lower bound for actual exceptional numbers.

## 3. Sparse-deletion obstruction to marginal/statistical approaches (.6.2, proved)

Construct a subset A of the actual primes P (not an alternative definition of primality) with all of the following:
- #A∩[1,x]~x/log x.
- For each fixed q and reduced residue b, # {a<=x:a in A, a=b mod q}~Li(x)/phi(q).
- A+A omits infinitely many even integers.
- The mean absolute difference of the ordered binary representation counts of A and P over n<=x is O(x/log^3 x). Thus their leading averaged representation behavior agrees; see section 4 for a density-one conclusion.

Construction: choose N_j=2^(2^j), j>=3. For each unordered prime pair p<=q with p+q=N_j, delete its larger endpoint q (including p=q if applicable). Let D_j be the set of deleted endpoints for target N_j, D=union D_j, A=P\D. Each D_j lies in [N_j/2,N_j]. Every prime representation of N_j loses at least one endpoint, so N_j not in A+A, unconditionally (also true if no representation existed originally).

The classical dimension-two upper sieve gives R_P(N)<<S(N)N/log^2 N for the number of ordered Goldbach representations. This follows as well from the earlier PREFIX/BUDGET upper-sieve setup: sieve p,N-p by primes <=N^(1/20), add at most O(N^(1/20)) ordered pairs whose endpoints are small primes. For powers of 2, S(N)=2 C_2 is constant. Hence |D_j|<<N_j/log^2 N_j. As N_{j+1}=N_j^2, for large x choose the largest j with N_j/2<=x. No later deletion can affect x, and sum_{i<=j}N_i/log^2 N_i<<N_j/log^2 N_j<<x/log^2 x (the function is increasing for x>e^2 and N_j<=2x). Therefore D(x)=O(x/log^2 x).

The prime number theorem and its fixed-progressions version now give both marginal asymptotics, since the loss in any class is <=D(x)=o(x/log x), for each fixed q. Furthermore any pair lost from P+P has an endpoint in D. For ordered R_P(n),R_A(n),

 0<=sum_{n<=x}(R_P(n)-R_A(n))<=2D(x)pi(x)=O(x^2/log^3 x).

Hence average difference is O(x/log^3 x), smaller than the natural binary representation scale x/log^2 x.

## 4. Density-one behavior also survives (.6.3, proved)

Use the classical unconditional almost-all Goldbach asymptotic in weighted form: for all but o(x) even n<=x, the log-weighted prime representation sum is >=c n with c>0 (the singular series is bounded below for even n). This is the Chudakov–van der Corput–Estermann almost-all result; see the review https://link.springer.com/article/10.1007/s10476-026-00191-z, Theorem 4.3 discussion and major/minor arc estimate as indexed in the public search result, also https://arxiv.org/abs/2607.27282. Prime powers, if included in the weighted theorem, contribute O(sqrt(x)log^3 x) uniformly and do not change the conclusion on n comparable to x.

For any fixed epsilon>0, on epsilon*x<=n<=x, all but o(x) even n therefore have R_P(n)>=c*epsilon*x/log^2 x. If one of these has R_A(n)=0, it consumes at least that much of the nonnegative loss in section 3. The number of such holes is O_epsilon(x/log x)=o(x). Below epsilon*x there are at most epsilon*x integers. Taking limsup and then epsilon->0 yields # {even n<=x:n not in A+A}=o(x). Thus A is a density-one additive basis for even integers, with infinitely many specified holes.

This is a countermodel to an inference from marginal asymptotics and density-one additive coverage to universal coverage. It does NOT preserve every quantitative theorem about actual primes: in particular no power-saving bound for all exceptions of A is claimed, no uniform Bombieri–Vinogradov claim is made, and the precise multiplicative characterization of the primes is not preserved. It is not a counterexample to actual Goldbach, or a proof that arithmetic exception propagation is impossible. The set of imposed holes alone has size O(log log x), compatible with any positive-power upper bound, but additional holes of A have not been bounded at that strength.

## 5. Return decision

The tested propagation route has no independent link from a full-cutoff zero to a sufficiently large collection of actual zeros. Fixed-cutoff periodicity is inadequate, and the sparse-deletion countermodel establishes a concrete limitation of marginal/density-one data. Park R.2.5.4.6; return through R.2.5.4 to R.2.5 for a global, non-iterative Fourier feasibility review. Avoid simply repeating the earlier zero-mode/absolute error bound. A new route must use genuine prime-sensitive structure or a quantitatively stronger estimate at a single target. If there is no distinct mechanism, return to R.2 and reassess independent root-level strategies. No new numerical experiment: this round is a proof-based negative feasibility audit.

No proof of Goldbach and no novelty claim. User reports should remain concise, with full details stored here.
