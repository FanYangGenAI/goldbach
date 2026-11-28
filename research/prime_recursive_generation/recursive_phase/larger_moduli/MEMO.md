# First-layer phase structure at larger moduli (2026-11-28)

Follow-up to ../MEMO.md at 6557bbf. Only M0=N -> M1=p*(N)+1 is considered. The canonical p* is the largest prime strictly below N/2 with N-p* prime. As before, omit the first step entirely if N/2 is prime (equal-pair terminal convention). All empirical statements are conditional on this convention.

## Exact two-branch identity (not a regression)

Let P be any positive even modulus (not necessarily a primorial), N=aP+x, x=N mod P, y=M1 mod P, and d=N/2-p* >=1 for a nonterminal step. Since M1=N/2+1-d,

    y = (x/2 + 1 - d + (a mod 2) P/2) mod P.

This is exact: x is even, so x/2 is integer, and the quotient parity determines which of two branches applies. The branches have slope 1/2 at fixed d, with vertical displacement P/2 modulo P. Wrapping can introduce fragments near the opposite edge. The approximately bright bands near y=x/2 and y=x/2+P/2 follow if d-1 is relatively small compared with P. The identity alone proves neither concentration of d nor the brightness profile. It is not an empirical fitted slope or intercept. On normalizing both axes by P, the band displacement is 1/2 and the residual is (1-d)/P; visually narrower bands for larger P on identical data are a scale effect, not smaller absolute gaps.

| P | factorization | first branch (mod P) | second branch (mod P) | displacement |
|---:|---|---|---|---:|
|30|2*3*5|x/2+1-d|x/2+1-d+15|15|
|210|2*3*5*7|x/2+1-d|x/2+1-d+105|105|
|2310|2*3*5*7*11|x/2+1-d|x/2+1-d+1155|1155|
|30030|2*3*5*7*11*13|x/2+1-d|x/2+1-d+15015|15015|
|510510|2*3*5*7*11*13*17|x/2+1-d|x/2+1-d+255255|255255|

All five phase scatter plots used the same complete set of roots 4..1,000,000, with 499999 starting even integers, 41538 terminals and 458461 nonterminal transitions; no fitted lines or random subsampling. A new archival reference calculation checked the identity for every nonterminal root and each P; max d=1281. Distinct occupied cells at the five moduli respectively: 67, 2309, 53615, 254086, 458461. The larger-modulus plots are scatter plots, not conditional-frequency heatmaps. At P=510510 the input range covers less than two full periods; this should not be interpreted as asymptotic coverage of phase space.

## Microstructure: exact forbidden stripes

Let S(P) be the set of odd prime factors of P. For p,q greater than all prime factors of P, since p=M1-1 and q=N-M1+1, define

    F_P(x,y) = product over r in S(P) of
       1_{y != 1 mod r} * 1_{y != x+1 mod r}.

Parity is already handled by restricting x,y to even residues. The first factor removes horizontal stripes, the second diagonal stripes of slope 1, with period r in residue coordinates (2r between consecutive even values on a fixed axis). These intersect the macroscopic slope-1/2 bands. Small primes equal to a factor of P are exceptions, not counterexamples. Equivalently, for integer t, let D_r(t)=r^{-1} sum_{j=0}^{r-1} cos(2*pi*j*t/r); then each factor is (1-D_r(y-1))(1-D_r(x-y+1)). For squarefree even P, the exact local support size is phi(P)^2, by the bijection (p mod P,q mod P) -> (x,y) and CRT. This only gives necessary local constraints; permitted cells may be absent or dim. Finite plotting resolution can also cause apparent dark features. We have not decomposed every observed stripe or established an intensity theorem.

## Mod-2310 exhaustive first-layer experiment

Separate from the 1e6 scatter comparison: full 4..10^10 even roots (4999999999); terminal 234954223; forward 4765045776. Original bitset search has a cap d<=100000 for large midpoints and aborts if unresolved. The retained original log records success. Heatmap C[i,j] counts x=2i,y=2j; rows conditional on nonterminal x; matrix shape 1155x1155 uint64 little-endian. Both full and zoom plots were made; zoom is residues 0..208 on each axis, retaining original conditional normalization.

| Statistic | P=210 | P=2310 |
|---|---:|---:|
| grid cells |11025|1334025|
| theoretical allowed |2304|230400|
| observed occupied |2309|230323|
| allowed but absent |0|84|
| outside mask |5|7|

Allowed share at 2310 is 230400/1334025 (~17.27%); observed maximum row-conditional probability is 0.030041289778819827. In this archival pass, re-read full and test matrices; folding each mod-2310 matrix to mod-210 (sum over both lift indices) agrees exactly with the corresponding retained mod-210 matrix. Independent NumPy enumeration for 4..1e6 matches mod-2310 test matrix exactly. No new 10^10 run in the archival pass.

All seven outside-mask cells have count one: (8,4),(12,6),(16,6),(18,8),(20,8),(24,12),(28,12). They are from p or q in {3,5,7,11}.

### The 84 absent allowed cells

Example (x,y)=(0,14): allowed by the local mask but count zero in the full matrix. It corresponds to N=0 mod2310 and p*=13 mod2310. Indeed 2310=13+2297 is a prime pair, but the canonical pair for N=2310 is 1129+1181, giving y=1130. Thus local admissibility is not the same as being selected by the closest-pair rule. The example was rechecked against the retained matrix and by direct primality checks. A zero empirical frequency does not establish permanent impossibility.

Complete missing list grouped by x (entries are y):
- 0: 2,14,24,30,42,60,68,102,108,110,158,170,182,192,1158,1160,1164,1172,1182,1194,1202,1208,1218,1242,1280,1284
- 210: 128,152,1262,1340
- 330: 174
- 420: 228,240,1412,1460
- 630: 324,332,398,1472,1484,1518,1532,1550
- 660: 1518
- 840: 440,558,1598,1638,1658
- 1050: 548,564,1682,1692,1740
- 1260: 660,668,674,1854,1872
- 1320: 714,1820
- 1470: 758,762,1932
- 1680: 852,860,864,950,2040
- 1890: 950,962,992,1010,2118,2120,2142,2180
- 1980: 2148
- 2100: 14,1052,1062,1080,1088,1092

## Open problem: maximality versus local admissibility

The next research question is why allowed locations have different intensities. With m=N/2 and prime-pair indicator B_m(h)=1_P(m-h)1_P(m+h), the exact first-hit indicator for d>=1 on nonterminal roots is B_m(d) times product_{h=1}^{d-1}(1-B_m(h)); equivalently require B_m(0)=0 as well if counting all roots. This identity isolates the maximality condition, but estimating its distribution or proving existence remains open. It is a proposed mathematical starting point, not a completed new experiment or proof.

## Reproduction

Linux GCC/OpenMP, Python NumPy/Matplotlib. Use 4 as explicit lower bound. The phase2310.cpp is the retained algorithm; per-thread matrices use about 10.7 MB per OpenMP thread in addition to the sieve. For the full run, the cap and successful termination are recorded, not asserted for arbitrary N. The Python audit regenerates images (titles may differ) and exports the absent cells. To reproduce, from this directory:

    g++ -O3 -fopenmp -march=native phase2310.cpp -o phase2310
    ./phase2310 1000000 4 test.bin
    ./phase2310 10000000000 4 full.bin
    python analyze.py scatter --upper 1000000
    python analyze.py audit full.bin /path/to/mod210/first_full.bin --test test.bin --old-test /path/to/mod210/first_test.bin

The mod-210 inputs can be generated with ../phase.cpp in first-only mode (see ../MEMO.md). The retained original logs:
- test: sieve_seconds 0.000431124; depth=0 active=499999 terminal=41538 forward=458461 elapsed=0.040767
- full: sieve_seconds 0.628697; depth=0 active=4999999999 terminal=234954223 forward=4765045776 elapsed=73.9114

SHA256 of original files:
- full.bin: 98f4a0c51c12c35412dcb3239647e593704e6f83b627a9ce68f57f7a09b0b2d4
- test.bin: c5626b0f44ae48fc09fc515bad8e7865940edad4aeb7f58101ea20d37571cbed
- phase2310.cpp: c94560963ea2060ad64b6f98afdee2bbc92baf15313beac32a85953503878ff4
- full.log: 2791ab142ef07771fd7c95862e283c100842418b6ebcc9f9b2b7e4ab62800a70
- test.log: 9f52a6fe2d947d15fabea72565198ea621184b4d4c9cc1f2f2436d97a110fdbd

The original matrices, PNGs, CSV and logs were separately packed into goldbach_larger_moduli_originals.zip for the user; the repo stores source, results, checksums and regeneration instructions, not the large binary originals. No proof of Goldbach is claimed.
