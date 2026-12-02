# Round 01 — geometry and adjacent evolution

Pilot scope: every even N=4..20000, 9,999 cases and 9,998 adjacent transitions. Exact prime flags; independent trial-division agreement through N=200. The full supports can be exported by python pilot.py --full. Measured counts below were obtained by executing the equivalent enumeration and assertions locally.

## Distance and count measurements
1,437,831 unordered representations across the pilot, no empty supports. Median count 129, mean 143.7975, maximum 571 at N=18480. Median nearest offset 17; largest nearest offset 333 at N=17008 (144 representations; nearest 8171+8837). Largest gap between consecutive offsets 582 at N=18782. Counts rose in 5,218 transitions, fell in 4,671, and stayed equal in 109; raw adjacent count correlation 0.3511, not conditioned on size or residues.

| N interval | Cases | Median nearest distance | Maximum nearest distance | Mean count |
|---|---:|---:|---:|---:|
| 4..100 | 49 | 2 | 15 | 3.84 |
| 102..1000 | 450 | 7 | 75 | 17.85 |
| 1002..10000 | 4500 | 15 | 228 | 92.78 |
| 10002..20000 | 5000 | 21 | 333 | 202.42 |

## Exact results
Write D_M for the nonnegative legal offsets, L_M={M-d:d in D_M}, R_M={M+d:d in D_M}, P_N=L_M union R_M.
1. For M>=3 every constituent prime is odd (an even sum greater than 4 cannot contain 2). Thus d has parity 1-M mod 2, and D_M intersect D_(M+1) is empty. Only transition 4->6 has fixed-offset overlap. A recurrence based on preserving exact offsets cannot work.
2. L_M intersect L_(M+1) corresponds bijectively to d in D_M with d+1 in D_(M+1); R_M intersection corresponds to d-1 in D_(M+1). Both correspond to holding one prime fixed while the other moves by 2; hence involve twin primes. These are identities, not existence proofs.
3. For even N=6k+2>=8, P_N intersect P_(N+2) is a subset of {3,N-3}. Indeed any representation of N avoiding 3 uses two primes congruent to 1 modulo 3, and any representation of N+2 avoiding 3 uses two congruent to 2. A common prime other than 3 must therefore be the partner of 3 in one representation: N-3 or N-1. The latter cannot occur in P_N since its partner would be 1. N-3 occurs in both exactly when it is prime, since its partners are 3 and 5. Prime 3 occurs in both exactly when N-3 and N-1 are prime. Consequently the intersection size equals 1_{prime(N-3)} + 1_{prime(N-3) and prime(N-1)}, at most 2. Example: N=38 has pairs (19,19),(7,31); N=40 has (17,23),(11,29),(3,37), no shared endpoint.

## Adjacent overlap, classified by the OLD N mod 6
Exclude transition 4->6 (special prime 2). Here a shared endpoint means membership in P_N intersect P_(N+2), regardless of side.
| N mod 6 | Transitions | Zero shared endpoints | Mean shared endpoints |
|---|---:|---:|---:|
| 0 | 3333 | 0 | 68.7342 |
| 2 | 3332 | 2197 | 0.4430 |
| 4 | 3332 | 0 | 70.3232 |

The zero-overlap count for all 9,998 transitions is 2,198. Positive overlap on the 0 and 4 classes in this finite range is empirical only. It is itself a strengthened Goldbach-type assertion, not a justified induction premise. The mod-6 identity was checked throughout the pilot.

## Next falsification targets
Compare N to N+6 to remove the first parity/mod-3 phase changes; condition on further small moduli and size. Explore full offset gap distributions, normalized offsets, and shifts using disjoint holdout ranges, not raw count correlations. Determine whether any cross-N relation has content beyond elementary modular restrictions and prime-tuple correlations. Do not design a new function until a candidate global constraint emerges. Nothing here proves nonempty support for arbitrary N.
