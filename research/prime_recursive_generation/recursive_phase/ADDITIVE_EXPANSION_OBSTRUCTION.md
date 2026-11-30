# R.4.1 — Maximal additive expansion with one missing target
Date: 2026-11-30. Parent R.4 (additive combinatorial structure), root strong Goldbach.
Decision: NO-GO for certificates based solely on density and near-maximal sumset/difference-set expansion; R.4 remains open for prime-specific structural constraints.

## Proposition
For every sufficiently large odd prime q there exists A in Z/qZ with |A|~q/log q, A+A=(Z/qZ)\\{0}, and A-A=Z/qZ. In fact the construction works for all sufficiently large odd q. Thus even maximal difference expansion and all but one sum covered do not force a specified sum at prime-like sparsity. This is a cyclic-group countermodel, not a claim about actual primes or integer Goldbach.

## Proof
Partition nonzero residues into (q-1)/2 disjoint blocks {x,-x}. Independently in each block choose x with probability rho=1/log q, -x with probability rho, or neither with probability 1-2rho. Never choose zero. Consequently 0 is absent from A+A deterministically. The size is binomial with mean (q-1)rho and variance <=(q-1)rho; Chebyshev with relative tolerance (q rho)^(-1/4) proves |A|=(1+o(1))q/log q with probability tending to one.

Fix t !=0. The involution x -> t-x has one fixed point (2 invertible), hence (q-1)/2 unordered distinct-endpoint edges. Discard the edge incident to zero, leaving (q-3)/2 edges. None joins opposite residues because t!=0. Contract the blocks {x,-x}; each block has degree at most two, counting parallel edges, since each residue belongs to at most one edge. Greedily select edges with disjoint blocks; each selected edge removes at most three edges including itself. Thus there are at least (q-3)/6 independent trials, each with probability rho² of selecting both specified endpoints. Probability t absent from A+A is at most exp(-rho²(q-3)/6).

For differences t!=0, use the directed pairs (x,x+t), x in Z/qZ. Discard the two incident to zero and the unique pair with x+t=-x. At least q-3 pairs remain, with distinct nonzero endpoints in different blocks. Each block is incident to at most four pairs (two residues, each can be start or end once). Greedy selection of block-disjoint pairs removes at most seven pairs per step, giving at least (q-3)/7 independent trials of success probability rho². Thus probability t absent from A-A is at most exp(-rho²(q-3)/7). Zero belongs to A-A whenever A is nonempty.

Union bound over all nonzero t shows failure probability <=2(q-1)exp(-rho²(q-3)/7)=o(1). Together with size concentration, all assertions hold simultaneously for some A. No Goldbach existence assumption is used.

## Consequence and limitations
The doubling ratios |A+A|/|A| and |A-A|/|A| are asymptotic to log q, near their maximal values at this density. Even exact full difference coverage and exactly one missing sum coexist. Translating A moves the missing sum to any prescribed residue since 2 is invertible. The construction does not preserve prime divisibility, prime correlations, or integer interval boundary constraints. It does not refute a theorem using such information. This is distinct from R.3.1 (identical difference spectra) and PROP (deleting actual primes while retaining marginal asymptotics): here the sumset defect is exactly one and difference coverage is complete, without relying on any prime distribution theorem. No novelty claim.

## Next step
Park R.4.1. Keep R.4 active only to assess a prime-sensitive structural mechanism, e.g. whether a quantitative inverse theorem applied to the absence of one sum forces a detectable arithmetic obstruction rather than merely disjointness of A and its reflection. Success requires a noncircular single-target certificate; if none is found, return to root. Proof-based audit; no numerical experiment required.
