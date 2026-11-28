# Recursive descent and oscillator phase — research record (2026-11-28)

## Scope and conventions

Follow-up to modular_transfer/MEMO.md (acd0fa0). The user's main goal is existence of the closest distinct Goldbach pair, not predicting a count of candidates. Let M_0=N. If M_k/2 is prime, stop (equal pair); otherwise p*=max{p prime : p<M_k/2 and M_k-p prime}, q*=M_k-p*, M_{k+1}=p*+1. This is the experimental terminal convention, not the claim that distinct pairs do not exist for terminal roots. For every successful nonterminal step M_{k+1} is even and <=M_k/2. For N=100 the chain is 100->48->20->8->4, with pairs (47,53),(19,29),(7,13),(3,5),(2,2). Conditional on success, depth is logarithmically bounded; existence at every nonterminal input is equivalent to strong Goldbach (equal pairs already handle terminals). It is not a monotonic binary search.

With d_k=M_k/2-p*, M_{k+1}=M_k/2-d_k+1 and Delta_k=N/2^k-M_k obeys Delta_0=0, Delta_{k+1}=Delta_k/2+d_k-1. Thus the near-dyadic bands are a consequence of the chosen closest-pair operator and relatively small gaps, not independent evidence of existence. The unresolved question is a uniform guarantee of a legal next even number, not the logarithmic descent conditional on finding it.

## Fixed-endpoint sieve and modular fingerprints (earlier discussion)

For fixed cutoff r let P_r be the product of primes <=r and A(N,r) count p in [3,N/2] with gcd(p,P_r)=gcd(N-p,P_r)=1. CRT yields F_r(N)=product over primes s<=r of (s-1 if s divides N, else s-2). On even N, the factor for 2 is one. A(N+2P_r,r)=A(N,r)+F_r(N) exactly, because the interval extends by a complete period P_r while N mod P_r stays fixed. In particular A(100+420k,7)=5+20k. For r=7 the possible F values are 15,18,20,24,30,36,40,48. Earlier factor-of-two plot error was due to an inconsistent handling of the parity factor; use these corrected expressions. A moving lower endpoint sqrt(N) introduces a separate boundary loss. Fixed-left pure sieve removes small primes themselves, so the final exact count requires exceptions p=s or N-p=s. A positive A at r=sqrt(N) suffices for existence but is not necessary; N=6 is an example.

Exploratory N=1,000,000 sieve with initial sqrt(N)<p<=N/2, p odd, initial 249500 candidates. After cutoffs 3,5,7,11,13,17,29,47,97,199,499,997 the surviving counts were 83167,66534,47524,38883,32901,29032,22064,16977,12808,9224,6379,5382. The full Goldbach count (including small-prime exceptions) is 5402. Exploratory fit at r>=17: approximately 251997/(ln r)^2, relative RMS 2.97%, free exponent 2.044. No asymptotic or uniform guarantee follows from this fit.

Modular fingerprint experiment: N=6..1e6, 499998 even roots, 41537 midpoint-prime terminals. Train on 100000..549998, test 550000..1000000, restricted to nonterminal p>11; 206095/207501 observations. The centered phase is N/2 mod P, not merely N mod P. Accuracy (%), transcribed from retained plot data:

| P | Uniform admissible | Nearest local | Learned class mode | Actual same-phase repeat |
|---:|---:|---:|---:|---:|
| 6 |81.9278|82.2724|82.2724|82.9689|
|30|25.8032|29.1594|29.1387|34.9299|
|210|5.0244|12.3325|12.2250|8.7371|
|2310|0.5526|13.6337|12.2231|7.4119|

Class mode does not outperform the nearest local baseline. Same class N=100+420k does not fix p* mod210: first examples 100->47, 520->257, 940->461, 1360->677, 1780->839, 2200->1097. This is exploratory, not a proof. These older experiments are summarized from conversation and retained figure data, not rerun in this archival pass.

## Scatter experiment

Plot original N against every M_k, retaining M_0. Small plots use individual points. Large plots use exact occupied pixel cells (not a density measurement): roots within a given x bin may merge at a common descendant without changing occupied pixels. No random subsampling. Use terminal rule above.

| Root range | Axes | Roots | Max descent depth | Missing reported |
|---|---|---:|---:|---:|
|4..100|linear|49|4|0|
|4..1000000|linear|499999|14|0|
|4..10000000000|linear|4999999999|28|0|
|4..10000000000|log2 x, linear y|4999999999|28|0|
|2000000000..10000000000|log10 x and y|4000000001|28|0|
|9000000000..10000000000|linear|500000001|28|0|

The 1e6 individual plot contained 3557903 points. The 1e10 linear run was divided into three x-column partitions; root counts 1666666798, 1666666800, 1666666401, missing zero in each, max depths 26,27,28. Search cap d<=100000 for large midpoints; unresolved candidates are counted/rejected rather than assumed to be prime. Small midpoints <=100000 use exact direct search. The cap is an experimental choice and not a mathematical bound.

## Mod-210 phase transition matrices

Let x=M_k mod210 and y=M_{k+1} mod210. Both are even residues 0,2,...,208. Count H_k[i,j] for x=2i,y=2j (nonterminal transitions only), retaining original-root multiplicity at each depth. Pooled matrix sum_k H_k counts all transitions, not unique state pairs. Conditional frequency given x is H[i,j]/sum_j H[i,j]. The terminal diagonal step is excluded.

- Pooled all-depth experiment, roots 9e9..1e10 inclusive: 500000001 roots, 5523467230 nonterminal transitions, max depth 28, 2304 occupied cells. There are 29 matrices including the all-zero terminal depth 28.
- First-step experiment, roots 4..1e10 inclusive: 4999999999 roots, 234954223 terminals, 4765045776 nonterminal transitions, 2309 occupied cells out of 11025 (20.9433%), maximum conditional probability 0.0790968451000446.
- First-step counts for each residue x include only nonterminal roots; conditioning must not be confused with an unconditional probability over all roots.

## Exact theoretical support

For nonterminal p=M_{k+1}-1, q=M_k-M_{k+1}+1. For p,q>7, for r in {3,5,7}, y != 1 (mod r) and y != x+1 (mod r). Parity automatically handles r=2. Define

f_r(x,y)=1_{r does not divide (y-1)(x-y+1)}, F(x,y)=product_{r=3,5,7} f_r(x,y).

This produces horizontal forbidden bands (first condition) and diagonal forbidden bands (second). CRT counts the allowed pairs exactly: (3-1)^2*(5-1)^2*(7-1)^2=2304. Indeed each ordered pair of nonzero residues (p,q) corresponds bijectively to (x=p+q,y=p+1) in the even residue grid. Define D_r(t)=(1/r) sum_{j=0}^{r-1} cos(2*pi*j*t/r), integer t. D_r is the divisibility indicator. Equivalently F=product_r (1-D_r(y-1))(1-D_r(x-y+1)). This expresses the support as a product of periodic oscillators.

Archival recheck of retained first_full.bin: all 2304 predicted allowed cells occur, none absent. Five extra cells (x,y,count)=(8,4,1),(12,6,1),(16,6,1),(18,8,1),(20,8,1), corresponding to actual roots N=8,12,16,18,20 with pairs (3,5),(5,7),(5,11),(7,11),(7,13). These are small-prime exceptions. The exact frequency distribution among allowed cells is NOT given by F. F is a necessary local mask, not a proof of global existence or of a new recursive phase law. Whether brightness beyond the local mask predicts the canonical pair remains open.

## Reproduction and provenance

The checked-in C++ sources consolidate the original executables (same bitset search, with command-line switches); analyze.py provides a direct NumPy reference and plot reconstruction. The archival run re-read original matrices and logs, not a new 1e10 run. Original source variants, binary matrices, PNGs and logs are retained separately in the conversation archive. Repository contains source, commands, results and hashes, rather than large binary artifacts. Use Linux GCC, OpenMP, BMI2 for scatter, Python numpy/matplotlib. Example commands (from this directory):

```sh
g++ -O3 -fopenmp -march=native phase.cpp -o phase
g++ -O3 -fopenmp -mbmi2 -march=native scatter.cpp -o scatter
./phase 1000000 4 first_test.bin first
python analyze.py check first_test.bin 4 1000000 --first
./phase 1000000 4 phase_test.bin
python analyze.py check phase_test.bin 4 1000000
./phase 10000000000 4 first_full.bin first
./phase 10000000000 9000000000 phase9B.bin
python analyze.py phase first_full.bin first.png --depth 0
python analyze.py phase phase9B.bin pooled.png
python analyze.py small 100 small100.png
python analyze.py small 1000000 small1e6.png
./scatter 10000000000 1800 part0.bin 0 600 4 linear
./scatter 10000000000 1800 part1.bin 600 1200 4 linear
./scatter 10000000000 1800 part2.bin 1200 1800 4 linear
python analyze.py scatter linear.png 4 10000000000 1800 linear part0.bin part1.bin part2.bin
./scatter 10000000000 1800 log_pixels.bin 0 1800 4 log2x
./scatter 10000000000 1400 loglog_pixels.bin 0 1400 2000000000 log10xy
./scatter 10000000000 1600 slice9B.bin 0 1600 9000000000 slice
python analyze.py scatter log2x.png 4 10000000000 1800 log2x log_pixels.bin
python analyze.py scatter loglog.png 2000000000 10000000000 1400 log10xy loglog_pixels.bin
python analyze.py scatter slice.png 9000000000 10000000000 1600 slice slice9B.bin
```

Hashes of retained originals (SHA256):
```
958a7b8d9636367bfc1f84ed4e566c55c1f99467c3a9b71b523849a291069752 first_full.bin
290a3d70b52e373a14f091d13fe3399f0a8b764d298f15c65624ac0eef817963 first_test.bin
2c7aa4f01ef468e532bbb8d399ad586b05353f27262e0a279923888ca7f7ceb3 phase9B.bin
89acc9f47dd9f049e7e4b8c7e579d5b501b1ba3a4ef8f9f9d3daf36ab49e1e80 phase_test.bin
615f524c2334ab5d5c48ff650cce0e1a0c4edaba11b20426db68b7b504b8f97b part0.bin
0b9ae9c770f88e21e1d4e73602c4ad24c1b58d4e067e7d5fb1946e680cea1ff3 part1.bin
7231806e094fa32d103f30764e07600c37e8a55bd4656e0005e6c5c75a905c12 part2.bin
c65ef905ab636664a809ffe80750f37ea43af68e4bbaf41abeaf6bf9b662d2af log_pixels.bin
f52eae3c4570a27c78605ac5cce8f6428965ce586ce2caaeeaddfd045a82be94 loglog_pixels.bin
4d753372ec3747be3f77e0453c03711c051da2baa0c343b86f4c62330d27fd80 slice9B.bin
```
No novel proof of Goldbach is claimed. Future work should isolate conditional intensity, compare against local sieve baselines, and avoid inferring existence from a finite occupied support.
