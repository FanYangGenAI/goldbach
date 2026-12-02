# Round 03 — conditional overlap null and local admissibility
Executed the NumPy experiment locally for W=210 and 2310 separately. Old N sampled every 202 from [20000,100000) and [200000,300000), 397 and 496 values respectively. Step 202 avoids locking N mod 3,5,7,11; N mod 4 is alternated. This is systematic sampling, not exhaustive or independent random sampling. Prime flags through 300420. Choices of bands, stride and ten spatial bins were made in this round, not preregistered.

For each N=2M and h=2t, use nonnegative offsets 0<=d<=M-2 of parity 1-M. Let A and B be old and new legal offsets restricted to this common domain. Partition candidates by (d mod W, floor(10d/M)). For each stratum with c candidates and a,b legal offsets, independent uniform placement conditional on counts predicts ab/c overlaps (hypergeometric mean). Sum across strata and N. This preserves observed marginal counts and coarse geometry; it is not an unconditional prime model and cannot prove existence. Signed counts from Round 02 are not used here.

|h|band|observed|expected W210|ratio|expected W2310|ratio|
|---:|---|---:|---:|---:|---:|---:|
|12|early|16667|18196.16|.9160|16704.00|.9978|
|12|later|51243|55775.65|.9187|53394.56|.9597|
|60|early|30666|31587.19|.9708|31583.50|.9710|
|60|later|93520|98610.34|.9484|100075.33|.9345|
|420|early|42760|50818.70|.8414|42775.67|.9996|
|420|later|132452|146117.35|.9065|136291.54|.9718|

No zero overlaps in these samples. No positive excess over this conditional null in any of the 12 comparisons. This does not establish statistical significance or absence of structure. W2310 early strata are often singletons, making the null nearly tautological; do not interpret the improved fit as independent confirmation. The later band still shows deficits. Dependencies across N and small stratum sizes preclude naive p-values.

## Exact local admissibility theorem
For old sum N and shift t, fixed centered overlap requires j,j+t,N-j,N-j+t prime. For a prime r, excluding exceptions where a constituent equals r, forbidden j residues are {0,-t,N,N+t} mod r. Thus allowed count is r minus the cardinality of this set. For r>=5 at least one residue survives. For r=2, even N requires even t. For r=3 and t not divisible by 3, the two allowed conditions force j and N-j both to equal the unique residue outside {0,-t}; equivalently N=-t mod 3 (since the remaining residue is t mod 3, and 2t=-t). Therefore for even t, local admissibility for EVERY even N is equivalent to 6 dividing t. Necessity follows from r=3 and r=2, sufficiency from r>=5 and the counts for r=2,3. For a finite set of primes CRT combines the surviving classes; this does not guarantee an integer in the required interval, nor primality. Exceptional small primes are excluded in this theorem. Consequently h divisible by 12 is the exact universal local-admissibility threshold for fixed-offset overlap, not 60 or 420. Larger primorial shifts change densities, not universal admissibility.

## Next
The observed large raw retention has no demonstrated positive residual against the chosen conditional null. Seek a genuinely independent constraint rather than assume persistence. Next test exact local density ratios using larger bands and coarser strata, or study extreme center gaps with a calibrated null. No proof of Goldbach or uniform overlap. No novelty claim.
