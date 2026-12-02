# R.2.5.8.5.3.7 — Coherent phase rigidity and restricted translation survival

Date: 2026-12-02. Branch gb/smooth-exponential-oscillators. Baseline be6e213 (v1.36).
Status: phase rigidity, short-cutoff-shell agreement bound, early-prefix injectivity, and conditional forward-translation survival PROVED; finite exact audits EXPERIMENT; independent physical-window survival OPEN. No Goldbach proof or novelty claim.

## 1. Coherent phase rigidity (.7.1, PROVED)

Use SATDES/SATPHASE: N=2M>=8, z=floor(sqrt(2M)), L(M)=M-z-1, and the actual forbidden set at prime r is {M,-M} mod r. Let Q_P=prod_{r in P} r for any finite set of distinct primes P. The phase here means the unordered forbidden orbit (not the signed residue).

For positive integer centers M,M', the forbidden orbits at r coincide iff M²=M'² mod r, by factorization in the prime field (also true at 2). Hence
\[
\text{all phases in }P\text{ coincide}
\iff Q_P\mid M'^2-M^2.
\]
If M,M' belong to an integer interval [a,b] of positive centers, b>a, equality of phases in P forces M=M' whenever Q_P>b²-a². In particular Q_P>X² suffices on 1<=M,M'<=X. More generally the product over ALL common phase coordinates divides the same nonzero difference for distinct centers. If one proposes to change only a subset of phases while keeping the rest fixed, the product of the unchanged primes must be at most b²-a². This is a coherence restriction on actual centers, not a restriction on arbitrary independent masks. It does not imply that the orbit of M² has a point d with all coordinates different.

## 2. Same-square-root shell and early-prefix injectivity (.7.2, PROVED)

For fixed integer z>=2, the physical centers are exactly
\[
\mathcal M_z=[a_z,b_z]\cap\mathbb Z,\quad
a_z=\lceil z^2/2\rceil,\quad b_z=\lfloor((z+1)^2-1)/2\rfloor.
\]
Thus b_z-a_z<=z, M+M'<(z+1)² and b_z²-a_z²<z(z+1)². A prefix product Q(y)=prod_{p<=y}p exceeding b_z²-a_z² suffices to identify M uniquely on this shell, without consulting any surviving positions.

In fact a very early prefix suffices asymptotically. For even n, the largest binomial coefficient binom(n,n/2) is >=2^n/(n+1). Its p-adic exponent is <=floor(log_p n): in the factorial formula the difference floor(n/p^j)-2floor((n/2)/p^j) is 0 or 1. Therefore
\[
\log Q(n)\ge\frac{\log 2}{\log n}(n\log2-\log(n+1)).
\]
For large n the right side is >=c n/log n, c=(log2)²/2. Choose n the smallest even integer >=32 log z log log z for sufficiently large z, with natural logs. Then n/log n=(32+o(1))log z and n<z. Hence Q(n)>z(z+1)² for all sufficiently large z. So the true unordered phase vector for primes only through O(log z log log z) uniquely determines M among centers in the same shell. The same conclusion holds after omitting any fixed number h of these coordinates: the remaining product >=Q(n)/n^h still exceeds the shell bound. The constants are conservative and no effective crossover is asserted. This is an elementary injectivity theorem, not a lower sieve estimate. It shows that independent phase mutations at fixed physical scale cannot usually be interpreted as variations of a true center.

## 3. Large-prime phase separation (.7.3, PROVED)

For z>=10 take the prime band T_z={r:z/2<=r<=z}. Distinct M,M' in the same shell obey 0<|M-M'|<=z and M+M'<(z+1)². Every common phase at a prime in T_z divides one of these two integers. Two distinct band primes would have product >=(z/2)²>z, so at most one divides the difference. Three distinct band primes would have product >=(z/2)³>(z+1)² for all z>=10, so at most two divide the sum. Thus at most three band phase coordinates can coincide. Equivalently the Hamming distance of the two coherent phase vectors on this band is >=|T_z|-3. The bound is uniform and exact, and can be attained (section 5).
For comparison with a candidate d in the physical interval of one center M, the two integers M-d,M+d are positive and less than (z+1)². Each contains at most two distinct band primes by the same product bound. Hence at most four band coordinates of d² coincide with M². This latter observation is just a large-factor multiplicity bound, not proof of zero coincidences. Pairwise large phase distance does not guarantee that one candidate avoids all forbidden coordinates.

## 4. Coherent forward-translation survival (.7.4, PROVED, restricted)

This theorem concerns a FIXED prefix of primes P containing 2, a next prime r>=3 not in P, and actual varying windows L(M) with z(M)>=max(P union {r}). It does not claim survival of all additional primes introduced as the center grows.
Suppose M>=5 and at least one prefix survivor d0 lies in [0,L(M)]. Let Q=Q_P. At centers M_j=M+jQ, j>=0, all prefix masks are unchanged. L is nondecreasing on integer M: the change of floor sqrt(2M) in a unit step is at most one. Thus d0 remains a prefix survivor in every forward window. If any forward layer at r collapses, its phase must satisfy
\[
M+jQ\equiv\pm d_0\pmod r.
\]
This gives at most two residue classes of j mod r (one when d0=0 mod r). It uses a single prefix witness, not a final prime pair.

More strongly, every j>=3 has a prefix witness surviving r, regardless of the phase. Indeed for M>=5,
\[
\sqrt{2(M+3Q)}-\sqrt{2M}
=\frac{6Q}{\sqrt{2(M+3Q)}+\sqrt{2M}}<Q.
\]
It follows that L(M+3Q)-L(M)>=2Q. For every j>=3, the window therefore contains d0,d0+Q,d0+2Q, all valid for the fixed prefix by periodicity. Since r>=3 and r is coprime to Q, these three have distinct residues modulo r; a forbidden orbit has at most two residues. At least one survives. Among j=0,1,2 the congruence above permits at most two failures, since these three indices are distinct modulo r. Consequently among the entire sequence of coherent forward lifts only at most two can collapse at that same fixed next-prime layer. This does not even require the original layer at r to survive. If the prefix is already robust, of course some or all of the two candidate failures may disappear.

This is a restricted positive non-collapse theorem. Its scale is Q, which for the full growing prime prefix can be far larger than the original physical interval, and shifting M changes the full sieve cutoff. It neither proves that j=0 survives nor transfers survival at the fixed layer to all later primes. It is not an induction on Goldbach inputs. Compare the older complete-period/GEOM/TAIL results: the periodic witnesses are elementary CRT; the forward-lift restriction makes explicit why coherent phase variation does not provide a uniform rescue at the original center.

## 5. Finite exact shell audit (.7.5, EXPERIMENT)

For each z in {10,31,100,316,1000}, enumerate all unordered distinct center pairs in M_z. Count common phase coordinates in T_z by the exact modular test (M'-M)%r==0 or (M'+M)%r==0. Also measure the longest equal initial prime prefix of any pair and the first cutoff at which all centers' prefix vectors are distinct. The analytical sufficient cutoff is the first prime y with Q(y)>b_z²-a_z², or absent if it exceeds z. Integer products for Q use BigInt. No prime-sum witnesses used.

| z | centers | band primes | pairs | max common band phases | longest common prefix (#primes) | actual injective cutoff | sufficient product cutoff |
|---:|---:|---:|---:|---:|---:|---:|---:|
|10|11|2|55|2|3|7|not reached|
|31|31|5|465|2|5|13|13|
|100|101|10|5050|2|6|17|19|
|316|317|28|50086|3|7|19|23|
|1000|1001|73|500500|3|7|19|29|

For z=1000, phase-coincidence histogram (0,1,2,3)=(436718,58293,5413,76); example M=500000,M'=500929 attains three. Longest equal prefix example M=500041,M'=500959 (seven primes). No general empirical threshold such as 19 is asserted. The audit concerns the phase vectors of centers, not the existence of any full-cutoff surviving candidate. No probabilistic independence or float eigensolver used.

Reproduction (JavaScript, executed):
```js
const P=[];for(let p=2;p<=1000;p++)
 if(P.every(q=>q*q>p||p%q!==0))P.push(p);
function audit(z){
 const lo=Math.ceil(z*z/2),hi=Math.floor(((z+1)**2-1)/2),
 K=hi-lo+1,ps=P.filter(p=>p<=z),band=ps.filter(p=>2*p>=z);
 let max=0,example=null,hist=Array(band.length+1).fill(0),
 longest=-1,prefixExample=null;
 for(let a=lo;a<=hi;a++)for(let b=a+1;b<=hi;b++){
  const same=p=>(b-a)%p===0||(b+a)%p===0;
  let count=0;for(let p of band)if(same(p))count++;
  hist[count]++;if(count>max){max=count;example=[a,b]}
  let k=0;while(k<ps.length&&same(ps[k]))k++;
  if(k>longest){longest=k;prefixExample=[a,b]}
 }
 let Q=1n,threshold=BigInt(hi-lo)*BigInt(hi+lo),cert=null;
 for(let i=0;i<ps.length;i++){
  Q*=BigInt(ps[i]);if(Q>threshold){cert=ps[i];break}
 }
 return {z,K,band:band.length,pairs:K*(K-1)/2,max,example,
 hist:hist.slice(0,max+1),longest,prefixExample,
 injectiveCutoff:longest<ps.length?ps[longest]:null,cert};
}
console.log([10,31,100,316,1000].map(audit));
```

## 6. Decision and next objective (.7.6, OPEN)

The fixed-well design retains a useful exact area accounting. Coherent phase rigidity is a real arithmetic constraint, but the injectivity and Hamming distance conclusions concern the relation between centers, not existence of a disjoint candidate for each center. The forward-translation theorem guarantees survival only for a fixed prefix/next-prime layer at enlarged windows, conditional on a prefix witness. It gives no independent physical-window bound for the original center. Do not treat phase separation as a proof of full survival or assume random phases.

Next investigate whether a prospective first collapse at r can impose a contradiction through the actual integer product M²-d²: for each surviving d, the least prime factor of the two endpoints is >=r and the collapse forces at least one to have least prime factor exactly r. Seek a noncircular restriction on the simultaneous factorizations for all d, or an independently bounded change in prefix survivors when M varies with its actual window. Explicitly distinguish from prior GEOM, local REPAIR, and TAIL/BUDGET (already reduce to sieve/parity issues). If the only new arguments require Q-sized shifts or assumed large surviving counts, park the coherent-translation direction and reassess R.2.5.8 or R.2.5.4. No independent universal nonemptiness estimate has been proved.
