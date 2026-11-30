# R.2.6 — Exact bounded-order joint marginal obstruction

2026-11-30. Parent R.2; root strong Goldbach. Decision: NO-GO for nonemptiness certificates using only bounded-order CRT marginal distributions. Return to root after parking R.2; no claim of impossibility for actual arithmetic interval methods.

## 1. Setup

For fixed M and cutoff z, take the product probability space of residues x_p uniform on Z/pZ for primes p<=z. Let B_p={M,-M} mod p, v_p=1-|B_p|/p, and call a residue vector surviving if every coordinate avoids B_p. The product law is the exact full-period CRT distribution, with survival probability V=prod v_p>0. Question: does knowing all joint residue distributions of at most k distinct primes force positive survival? This is a stronger information set than knowing the first k moments of the number of hits.

## 2. Exact countermodel theorem

Suppose the primes can be partitioned into m=k+1 nonempty blocks J_i such that a_i=prod_{p in J_i} v_p <=1/2 for every i. Under the product law, define Y_i=0 if block i has no hit, 1 otherwise. The Y_i are independent with P(Y_i=0)=a_i. Let w(y)=prod_i a_i^(1-y_i)(1-a_i)^y_i and A=prod_i a_i. Define a new law on block patterns by

 w'(y)=w(y)-A*(-1)^(sum_i y_i).

This is nonnegative: w(y)>=A since 1-a_i>=a_i, and the subtracted amount is at most A. Its total is 1 by the alternating sum identity. It assigns zero probability to y=(0,...,0). Every proper subset of block coordinates has exactly its original joint distribution, because summing the alternating perturbation over any missing bit gives zero.

Lift w' to residue vectors by sampling independently within each block from the original block law conditioned on its chosen Y_i. These conditional laws exist because 0<a_i<1. Every proper subset of entire blocks has exactly its original product distribution, by the preceding marginal identity and conditional sampling. Any set of <=k primes touches at most k blocks and therefore has exactly the uniform independent joint residue distribution. Nevertheless no residue vector with all masks surviving has positive probability.

This proves a countermodel for every k for which the block partition exists, including arbitrary fixed k at sufficiently large cutoff. The model is a probability law on CRT residue vectors, not the uniform law on an actual physical interval. CRT can realize each vector as a residue class; rational probabilities can also be realized by a multiset, but neither gives consecutive integers in the required window. No Goldbach counterexample follows.

## 3. Growing-order version, uniform in M

Put t_p=-log v_p. For p>=3, 1/p<=t_p<=log 3 (since 1<=|B_p|<=2), and t_2=log 2. Greedily group primes until the block sum reaches log 2, then close the block. Each completed block has sum < log 2+log 3=log 6 (or <=log 6, sufficient); leftover has sum <log 2. If b blocks are completed, sum t_p <= b log 6+log 2. Since sum t_p>=sum_{p<=z}1/p=log log z+O(1) by the classical Mertens theorem for primes, b>= (log log z-O(1))/log 6 uniformly in M. Merge leftover and excess completed blocks into any retained block to obtain any m<=b blocks, preserving a_i<=1/2. Thus for every fixed c<1/log 6, for sufficiently large z uniformly in M, all joint residue distributions up to k=floor(c log log z) can be matched exactly by a law with zero survival. This is a lower bound on the information order required by this specific abstract marginal approach, not a sharp threshold or a lower bound on all proof techniques.

## 4. Consequences and limitations

All expectations of functions depending on <=k prime coordinates coincide between the product law and the countermodel. In particular all mixed hit moments of order <=k, and all polynomials in the total hit count of degree <=k, coincide (expand powers and use idempotence of hit indicators). Therefore no universal certificate based solely on these exact marginals can infer positive survival in an arbitrary residue-vector distribution. Approximate marginal agreement cannot suffice by itself either. This does not rule out interval geometry, higher-order information, additional arithmetic constraints, or a certificate that uses actual coordinate positions.

The construction is a direct alternating perturbation of a product distribution, not a claimed new theorem in sieve theory. It provides a concrete obstruction distinct from the unordered spectral countermodel and the fixed-cutoff propagation audit. No numerical experiment needed; all inequalities are exact.

## 5. Return decision

R.2.6 is parked: the marginal-only route is refuted in the stated abstract class, not the physical interval. After the previous R.2.4 and R.2.5 audits, no independent mechanism within the explored oscillator framework currently has a credible route to the full cutoff. Park R.2, return to R, and next audit historical two-point correlation work before assigning a new root child R.3. Reopen R.2 if an independently provable interval-specific high-order constraint or genuine prime-sensitive mechanism becomes available. Root remains OPEN.
