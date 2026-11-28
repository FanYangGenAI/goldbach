# Modular transfer and periodic oscillators — research memo

## Motivation and agreed scope

The user proposes reducing large even N to small representatives in fixed modular spaces, proving existence first, and only then constructing the canonical closest pair. Keep the existing canonical convention: maximize p<=N/2 subject to p and N-p prime; equal pairs are terminal. The recursive descent N -> p+1 is motivational but is not an existence proof. This memo records the three experiments already performed; it does not initiate a new research direction.

## Exact mathematical structure

For squarefree primorial M, let U(M)=(Z/MZ)^×. Even N belong to residue classes in the additive group of even residues, while the candidate pair components belong to U(M) if their primes exceed the largest factor of M. The two structures are distinct. Define
A_M(N)={a mod M : gcd(a,M)=gcd(N-a,M)=1}.
CRT gives |A_M(N)|=product over primes r dividing M of (r-1 if r divides N, otherwise r-2). This counts ordered residue choices, not integer prime pairs. It is positive for every even N. It does not imply the existence of a prime pair in the target interval.

For a small seed N0=p0+q0 congruent to N modulo M, let k=(N-N0)/M. Then for every integer 0<=j<=k,
N=(p0+jM)+(q0+(k-j)M).
Both residues are preserved. Primality is not preserved. The original notation i was an integer index, not the imaginary unit. A fixed seed's two residues and nonnegative shifts define a restricted search; failure does not imply that all admissible residue classes fail, nor that Goldbach fails.

The additive characters chi_(M,h)(n)=exp(2*pi*i*h*n/M) are periodic and obey chi(n+m)=chi(n)chi(m). CRT and finite Fourier analysis can organize the local constraints; circle-method exponential sums are related but not identical to the FFT diagnostic of the closest-gap function. No inference of global existence follows from these identities alone.

## Experiments and observed results

All 450450 consecutive even integers from 1021020 to 1921918 (30 complete periods of M=30030). Independent sieve and ascending symmetric-distance search found the canonical pair for every target. For each M, choose exactly one seed N0=M+(N mod M), with its canonical pair; exhaust all nonnegative shifts until first success or exhaustion.

| M | classes | allowed residue counts min-max | transfer failures | transfer rate | correlation of class mean gaps between interval halves |
|---:|---:|---:|---:|---:|---:|
| 30 | 15 | 3-8 | 0 | 1 | 0.998219 |
| 210 | 105 | 15-48 | 0 | 1 | 0.992392 |
| 2310 | 1155 | 135-480 | 0 | 1 | 0.926846 |
| 30030 | 15015 | 1485-5760 | 554 | 0.998770 | 0.467903 |

For M=30 the groups with 3,4,6,8 admissible ordered residues have observed mean gaps 206.593,177.563,119.104,87.927 respectively. This is a group-level association, not an individual guarantee. The loss of half-to-half correlation for larger M is confounded by the number of observations per class.

For M=30030 the first failed restricted lift is N=1022624, N0=31634, seed pair (15817,15817); the actual canonical pair is (511297,511327). Larger M preserves more local information but reduces the number of available shifts for a fixed N. This experiment does not establish an asymptotic trend or a theorem.

FFT on D(N)=q-p, indexed by consecutive m=N/2, after removing the mean. The measured fraction of total variance in pure prime-period harmonics is: periods in N 6: 4.575624%; 10: 0.378853%; 14: 0.049801%; 22: 0.001817%; 26: 0.002526%. These are disjoint exact Fourier bins for the chosen interval; mixed periods and residuals are not analyzed. Periodicity is expected from local divisibility; no novelty claim.

## Background and limitations

Classical context: CRT, sieve methods and the parity barrier, Hardy–Littlewood singular series and circle method, Fourier analysis on finite additive groups. These concepts motivate this route, but do not constitute a proof of a local-to-global principle for Goldbach. No new literature claim or proof is made here.

Reproduce: python experiment.py (or --plot). results.json transcribes the execution output from the discussion; the standalone source is a cleaned version of the same algorithm, not a separate independent replication. The interval is exhaustive, not a sample from it, but only one finite interval was tested. No confidence intervals or matched null controls yet.

Next discussion: how to link modular classes and oscillator representations without confusing local admissibility with global prime-pair existence. Await user direction before proceeding.
