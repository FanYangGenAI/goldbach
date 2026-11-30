# R.2.5.4.4.4.2 — Tail budget asymptotic audit

Date: 2026-11-29. Parent R.2.5.4.4.4. Root R (strong Goldbach).
Status: unconditional order-of-magnitude estimates and an exact structural identity; positive uniform margin remains OPEN.

## 1. Common domain

Let N=2M be sufficiently large and even, z=floor(sqrt(N)), h=N^(1/3), T=N-z-1, and I={0,...,M-z-1}. Use the unordered pair convention of TAIL and PREFIX. Define C(N) as the count of pairs surviving all primes <=h. For r prime with h<r<=z,

B_r(y)=#{s prime: r<=s<=T/r, and ell does not divide N-rs for each prime ell<=y with ell<r}.

Set B(N,y)=sum_{h<r<=z}B_r(y). The established bound C_final>=C(N)-B(N,y) holds for all y. No final prime-pair count is used in the following estimates. Let C_2=prod_{p>2}(1-1/(p-1)^2) and S(N)=2 C_2 prod_{p>2,p|N}(p-1)/(p-2).

## 2. Fixed auxiliary cutoff fails asymptotically (R.2.5.4.4.4.2.1)

For any fixed y>=2 and all sufficiently large N, each r>h exceeds y. Put q=prod_{ell<=y}ell. Both primes r,s are units modulo q. For fixed r, the condition ell not dividing N-rs removes exactly one reduced class modulo ell when ell does not divide N, and no reduced class otherwise. Consequently the allowed fraction among reduced classes is

\[
\delta_y(N)=\prod_{\ell\le y,\ \ell\nmid N}\frac{\ell-2}{\ell-1}.
\]

All ell here are prime. Since N is even, ell=2 cannot occur in the product. Uniformly in even N, delta_y(N) lies between a positive y-dependent constant and 1. The prime number theorem in fixed arithmetic progressions gives, uniformly for h<r<=z,

\[
 B_r(y)=\delta_y(N)\frac{T/r}{\log(T/r)}+o_y\left(\frac{T/r}{\log(T/r)}\right)+O(\pi(r)).
\]

The lower endpoint error summed over r is O(pi(z)^2)=O(N/log^2 N). The PNT and partial summation give

\[
\sum_{h<r\le z}\frac{1}{r\log(N/r)}
\sim \frac{1}{\log N}\int_{1/3}^{1/2}\frac{dt}{t(1-t)}
=\frac{\log2}{\log N}.
\]

Replacing T by N affects only a relative o(1) term. Therefore, uniformly over even N tending to infinity with fixed y,

\[
 B(N,y)=(\delta_y(N)\log 2+o_y(1))N/\log N.
\]

In contrast C(N) <= C(N,N^(1/20)) << S(N)N/log^2 N by the fundamental lemma upper bound (section 3). Also S(N)<<log log N: for factors p<=log N use the convergent correction to the Mertens product; for larger divisors p of N, their number is <=log N/log log N and sum 1/p<=1/log log N. Thus C(N)=o(N/log N) uniformly. For every fixed y, eventually B(N,y)>C(N). This proves failure of the particular sufficient certificate, not failure of actual survival.

## 3. Growing auxiliary cutoff: order-correct upper bound (R.2.5.4.4.4.2.2)

Fix y=N^(1/20), and for r>h put H=T/r, so H is comparable to N/r and at least a constant times sqrt(N). Relax B_r to all integers 1<=s<=floor(H) that avoid roots of s(N-rs) modulo every prime ell<=y. This is an upper bound because the original s is a prime >=r>y. As r>y, r is invertible modulo every sieving prime. Local root counts are exactly nu_ell=1 if ell|N, 2 otherwise. CRT gives A_m=floor(H)nu(m)/m+R_m, |R_m|<=tau(m), for squarefree m composed of those primes.

Use the fundamental lemma with distribution level D=N^(1/4), sifting exponent log D/log y=5, dimension 2 and remainder sum O(D log(2D)). Its upper bound is O(H V_N(y))+O(D log(2D)), with absolute constants: the dimension condition is uniform since nu_ell<=2 and ell=2 is a single root. Endpoints of the prime sieve can be handled by replacing y by the next real number before the next prime; no asymptotic change. By Mertens and the absolutely convergent product defining C_2,

\[
V_N(y)\ll S(N)/(\log y)^2\ll S(N)/(\log N)^2.
\]

Summing over h<r<=z and using sum 1/r=O(1) in this fixed-power interval, the first term is O(S(N)N/log^2 N). The total error is O(N^(3/4)log N), absorbed since S(N) is bounded below by 2C_2. Hence

\[
B(N,N^{1/20})\ll S(N)N/\log^2 N.
\]

The same upper-sieve argument with interval length X=M-z, and roots of (M-d)(M+d), bounds C(N,N^(1/20)) by O(S(N)N/log^2 N), as needed in section 2.

This is an application of a classical theorem, not an improved sieve constant. The implicit constant in the upper bound has not been made small enough for the parent comparison. The lower bound at h remains open. There is no legitimate inference of a positive difference from matching orders.

## 4. Structural connection to the parked parity route (R.2.5.4.4.4.2.3)

At the maximal prefix-only auxiliary cutoff y=h, every surviving endpoint in a pair is prime or a semiprime with both factors >h; three factors would exceed N. Every such semiprime n=rs with r<=s has exactly one representation by its least prime r with h<r<=z and s<=T/r. The partner N-n is in the same allowed interval and survives the prefix iff the auxiliary condition at y=h holds. Conversely every counted cofactor in B(N,h) defines a prefix-surviving unordered pair and one distinct semiprime endpoint.

Let P be the number of prime-prime pairs, J the number of mixed pairs (prime-semiprime in either orientation), S the number of semiprime-semiprime pairs, and e=1 if the midpoint M itself is a prefix-surviving semiprime and 0 otherwise. Then

\[
C=P+J+S,\qquad B(N,h)=J+2S-e,\qquad C-B(N,h)=P-S+e.
\]

The correction e accounts for the diagonal pair (M,M), counted once in the distinct endpoint budget. For any y<=h, B(N,y)>=B(N,h). Therefore even the tightest budget in this prefix-only auxiliary family gives exactly the earlier PP-versus-SS sufficient test, with the diagonal correction. This is not an independent way past the parity issue recorded at R.2.4. It does not prove no stronger estimate is possible.

For y>h the budget changes: partners may be screened by primes below r but above h. At y>=z, each newly deleted unordered pair is counted once, except when its two distinct endpoints both have least prime r, in which case it is counted twice. Thus the extreme choice y>=z is effectively a recount of the full sieve, not a free analytic upper bound. Avoid claiming the identity in this paragraph for y<h or extrapolating a proof of survival from it.

## 5. Decision and references

- Proved fixed-y asymptotic failure, and a growing-y upper bound of the correct general order.
- Identified exact return to the parity-sensitive PP/SS criterion for y=h, including diagonal convention. This is the substantive structural result for the parent route.
- Neither a positive uniform C lower bound at h nor a strict f>g has been proved. No new numerical experiment in this round; the earlier finite audits are retained as finite evidence only.
- Park direct .4.4.4 route and its unresolved comparison, return to R.2.5.4.4 (new deletion constraints). Reopen if a genuinely independent estimate with a positive constant margin, a stronger structural constraint, or a compatible different cutoff is developed. Consider returning further to R.2.5.4 to explore a distinct non-collapse mechanism instead of relabeling PP/SS.

References (external theorem inputs):
- Kiran Kedlaya, Notes on analytic number theory, chapter 5, section 5.4, prime number theorem in arithmetic progressions: https://kskedlaya.org/ant/chapter-5.html
- Terence Tao, 254A Notes 4: Some sieve theory, Corollary 19 (fundamental lemma), exercise 25 (Goldbach singular series): https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/
- Internal: TAIL_OSCILLATOR_BUDGET.md, PREFIX_SURVIVAL_LOWER_BOUND.md, RESEARCH_TREE.md.

The asymptotic deduction and exact endpoint identity are derived here from those inputs; no claim of literature novelty or solution of Goldbach.
