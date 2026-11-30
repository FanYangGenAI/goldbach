# R.4.2 — Inverse Fourier certificate at sparse density
Date: 2026-11-30. Parent R.4; root strong Goldbach.

## Question
Does a missing sum force a Fourier coefficient of size comparable to the density, enabling a conventional large-spectrum inverse argument? Test on the R.4.1 model before attempting transfer to primes.

## Exact necessary condition
On an odd cyclic group of order q, use normalized Fourier transform F(k)=q^{-1} sum_x f(x)e(-kx/q), f=1_A, density alpha. If (f*f)(t)=0 (normalized convolution), then sum_{k!=0} F(k)^2 e(kt/q)=-alpha². Parseval gives sum_{k!=0}|F(k)|²=alpha-alpha². This alone constrains phases, not the largest coefficient.

## Countermodel (proved)
Use the independent opposite-pair choices from R.4.1, rho=1/log q, for odd q sufficiently large. The expected indicator equals rho except at zero. Thus for every nonzero k, E F(k)=-rho/q. For each pair the unnormalized Fourier contribution has real and imaginary parts in [-1,1]. Hoeffding's inequality on (q-1)/2 independent blocks gives, for each part, probability of deviation >= u at most 2 exp(-u²/(q-1)). With u=sqrt(4q log q), a union bound over both parts and all q-1 nonzero frequencies gives failure probability <=4q exp(-4q log q/(q-1))=o(1). Hence simultaneously max_{k!=0}|F(k)| <= rho/q+sqrt(8 log q/q).

By R.4.1 the same probability space has, with probability 1-o(1), size (1+o(1))q/log q, complete difference set and sumset missing exactly zero. Intersection of these events has positive probability for sufficiently large q. Consequently the maximal nontrivial Fourier coefficient is o(alpha^B) for every fixed B>0, even though the specified sum is absent. In particular no universal inverse statement forcing a coefficient >=c alpha^B from a missing sum can hold for arbitrary sets at this sparsity.

For g=f-alpha, normalized U²(g)^4=sum_{k!=0}|F(k)|^4 <= max_{k!=0}|F(k)|² alpha. Therefore U²(g)=O(q^(-1/4)) in this model, also o(alpha^B) for every fixed B. This does not address higher Gowers norms or relative pseudorandomness with a prime-specific majorant. The absence of one sum is a pointwise phase-coherent cancellation and need not create a large individual Fourier mode.

## Decision
NO-GO for generic large-spectrum/U² inverse certificates. This strengthens R.4.1 rather than repeating its sumset cardinality statement. It does not preserve the arithmetic major arcs of actual primes, and does not refute prime-specific inverse theorems. No novelty claim. No experiment needed; proof is probabilistic existence, not numerical evidence.

Park R.4.2 and R.4 for now; return to root. A concrete next candidate is a prime-specific relative transference certificate with a pointwise rather than averaged error bound; first audit whether the requisite norm estimate is independent of binary Goldbach. Do not label this candidate GO for a full proof.
