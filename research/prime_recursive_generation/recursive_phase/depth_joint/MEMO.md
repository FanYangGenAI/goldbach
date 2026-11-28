# Depth-resolved mod-2310 transitions and tail joint distribution

Follow-up to larger_moduli/MEMO.md at a9a0ad7. Scope: all 499999 even roots 4..1,000,000; no sampling for enumeration. For current even M, stop if M/2 prime, otherwise choose largest prime p<M/2 with M-p prime, then T(M)=p+1. Terminal has no outgoing transition. Keep multiplicity of original roots, not just unique states. The random split below is only for fitting the empirical joint distribution.

## Depth-resolved phase diagrams

For each k count C_k[i,j] over surviving roots with M_k mod2310=2i and M_(k+1) mod2310=2j. Heatmap displays conditional row frequencies among roots with an outgoing transition. Earlier second-layer plots also used modulus 210 (exact conditional frequencies) and 30030 (900x900 binned counts, not conditional frequencies). For paired comparisons, use a common color cap (98th percentile of pooled positive probabilities); higher values saturate, counts unchanged. For all-depth comparisons use the same cap across all 14 panels. No fitted lines.

| k -> k+1 | transitions | occupied cells | occupied x | largest current | largest next |
|---|---:|---:|---:|---:|---:|
|0->1|458461|53615|1155|1000000|499980|
|1->2|431724|12637|482|499980|249974|
|2->3|391253|7890|482|249972|124982|
|3->4|343510|4684|482|124982|62402|
|4->5|295884|2631|480|62402|31184|
|5->6|252787|1416|447|31184|15584|
|6->7|212244|741|366|15584|7754|
|7->8|177786|396|270|7742|3854|
|8->9|148543|207|180|3854|1902|
|9->10|116168|104|104|1902|920|
|10->11|87881|51|51|920|458|
|11->12|65361|24|24|410|200|
|12->13|48522|10|10|200|98|
|13->14|27780|3|3|98|38|

Independent archival re-enumeration exactly matches retained layer counts and all longest-chain arrays. First to second transition counts decline 5.83%, occupied coordinates decline 76.43%. For k>=1, M_k-1 is itself prime from the previous step, giving a necessary inherited residue constraint with small-prime exceptions. For fixed d_k=M_k/2-p*, P even, a=floor(M_k/P), x=M_k mod P, y=M_(k+1) mod P, the exact identity is y=(x/2+1-d_k+(a mod2)P/2) mod P. It explains the branch geometry at every depth, not the intensity. The contraction is confounded by dyadic decrease in size, terminal selection and root multiplicities; no independent dynamical contraction theorem is asserted. For late layers with M_k<P, phases equal actual integers.

## Longest chains and empirical joint fit

Maximum depth 14 (number of nonterminal transitions); 27780 roots attain it, min root 530878, max root 921326. Every such chain ends at M14=14 or 38, both midpoint-prime terminals. Conditional on reaching depth 14, the exact empirical joint distribution H(x,y,z)=Pr(M12=x,M13=y,M14=z) has four atoms:

| path | count | random training probability | random test probability |
|---|---:|---:|---:|
|104,44,14|10493|0.37531497|0.38732901|
|110,44,14|4677|0.17143629|0.15604752|
|182,80,38|12532|0.45068395|0.45284377|
|200,98,38|78|0.00256479|0.00377970|

Split: NumPy default_rng(20261128).permutation over roots in ascending order, first 22224 (80%) train, remaining 5556 test. Empirical categorical maximum likelihood estimator, no smoothing; total variation = 0.015388768898488094. This is a good finite-distribution fit under an IID-like random root split, not a theorem about new sizes. Full-data reverse probabilities: Pr(M13=44 | M14=14)=1; Pr(M12=104 | M14=14)=10493/15170, Pr(M12=110 | M14=14)=4677/15170. All are conditioned on reaching 14 steps in the given root range.

## Generalization controls

Random split: table of seen M13 or (M12,M13) predicts the next state exactly on the test set, because all those actual states repeat. Ordered split: N<=750000 training has 15170 roots and only the first two paths; N>750000 test has 12610 roots and only the last two paths. Both lookup models have zero coverage on this test set; they abstain rather than provide incorrect numeric predictions. The unsmoothed joint distributions of these disjoint path sets have TV=1. A universal conditional law has not been established. In this tail, knowing actual M13 already fixes the next state by definition; adding M12 cannot improve deterministic prediction for a known state. To test memory in modular coordinates, compare Pr(R_(k+2)|R_k,R_(k+1)) to Pr(R_(k+2)|R_(k+1)) under suitable held-out root ranges, where R_k=M_k mod P and multiple actual integers can share a residue. Conditioning on survival and root size must be explicit.

For comparison, least squares on three unique states (44,14),(80,38),(98,38) gives y=0.47619048*x-5.23809524. Leave-one-state-out predictions at x=44,80,98 are 38,30,50 respectively, versus actual 14,38,38. Linear fitting fails as a general rule. The proposed next step is to expand the joint distribution toward M11 and shallower layers, checking support coverage and reverse prediction, not to assume exact extrapolation from the empirical fit.

## Reproduction and limitations

Run `python experiment.py --out results` (NumPy and Matplotlib); regenerates layer counts, heatmaps, matrix arrays, longest chains, and joint statistics. This source consolidates earlier plotting and analysis; the archival independent enumeration and seeded split were verified, and the script is provided for reproduction. No 10^10 all-depth extension was performed here. No proof of Goldbach is claimed. The earlier local sieve formula and maximality requirement remain separate. Original figure binaries are not committed; regenerate via the script.
