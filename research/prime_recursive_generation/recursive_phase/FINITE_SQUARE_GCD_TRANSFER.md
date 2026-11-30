# R.2.5.4.4.5.4 — Finite squared-distance gcd transfer

Date: 2026-11-29. Root R; parent R.2.5.4.4.5. Status: restricted unconditional theorem, finite experiment, full cutoff OPEN.

## 1. Domain and objective

N=2M even, X=M-floor(sqrt(N)), I=[0,X-1] integers. S(N,z) is the subset passing all primes <=z under pure masks. For nonempty S define H(S)=gcd of squared differences, with singleton gcd 0. Write h(M)=(8 if M even else 4)*(3 if 3|M else 9). GEOM proves h(M)|H(S) for z>=3 and equality on the infinite periodic set. Goal: finite equality or the weaker exclusion of the next prime up to sqrt(N).

## 2. Capacity lemma (proved, .5.4.1)

For any nonempty S in X consecutive integers, if prime ell divides H(S), all d in S obey a common squared residue modulo ell. A quadratic has at most two roots in the prime field. Thus |S|<=2 ceil(X/ell). In particular if |S|>2, every prime divisor ell of H(S) satisfies ell<=2X/(|S|-2). This includes H=0 in the logical implication, but |S|>2 rules out H=0. A count of order X/log^2 N therefore constrains all possible extra prime factors to O(log^2 N). This does not supply the needed count at the full cutoff.

## 3. Restricted exact finite gcd theorem (proved, .5.4.2)

Fix 0<alpha<1/4.2665. For all sufficiently large even N and every 3<=z<=N^alpha, H(S(N,z))=h(M). This is a consequence of standard dimension-two DHR lower sieve, not a new sieve bound.

Proof: it suffices to treat Z=N^alpha, since S(N,Z) is contained in each earlier S(N,z) and h(M) divides all squared differences at z>=3. Choose u>4.2665 with alpha*u<1 and D=Z^u. The uniform lower sieve applied to the integer interval gives |S(N,Z)|>=c_alpha X/log^2 N for all sufficiently large N, as in PREFIX. By section 2 all possible prime divisors of H are <=K_alpha log^2 N.

We now apply the same lower sieve in a fixed progression d=b mod q with q<=K_alpha log^2 N (also allow the fixed moduli 16 and 27). Require b to be admissible at every prime dividing q that is <=Z. Write d=b+qt; the t interval has length Y=X/q+O(1). At each sieving prime p not dividing q the forbidden root count is nu_p as before; at p|q no exclusions are necessary. CRT remainders for squarefree m coprime to q satisfy |R_m|<=tau(m), so the sum up to D is O(D log(2D)) uniformly. The dimension-two product condition is uniform (omitting primes only improves the upper product bound), and the local density product is >=c/log^2 N. The lower sieve thus gives at least c'_alpha Y/log^2 N-O(D log(2D)) survivors in that progression. The error is o(Y/log^2 N) uniformly for these q since D=N^(alpha*u) and alpha*u<1. All admissible progressions under consideration are therefore nonempty for sufficiently large N.

For each prime ell>=5 up to K_alpha log^2 N, choose two classes modulo ell with distinct squared residues, both admissible if ell<=Z. This is possible since there are (ell+1)/2>=3 squares and at most one is excluded. The progression result realizes both classes in S(N,Z), hence ell cannot divide H. For exact 2-adic valuation use residues 1,3 mod16 if M even, 0,2 mod8 if M odd; for 3-adic valuation use 1,2 mod9 if 3|M, 0,3 mod27 otherwise. All are locally admissible and realize precisely the valuations of h(M). Thus H=h(M). Monotonicity under inclusion completes the proof for earlier z.

This theorem does not improve the 0.23438 sifting exponent. In particular it cannot certify the cube-root or square-root cutoff. Reference for the DHR dimension-2 threshold: Almost-prime polynomials at prime arguments, https://doi.org/10.1016/j.jnt.2017.08.011; see also PREFIX for uniform sieve setup.

## 4. Terminal witness monotonicity and stratified audit (proved implication + finite experiment, .5.4.3)

If a subset of final survivors has squared-difference gcd h(M), every earlier prefix after 2 and 3 has gcd h(M), since gcd over a larger set divides gcd over the subset, and h(M) divides all of them. This provides a computational certificate for all stages without calculating each stage separately. It depends on final survivors, so cannot be used as an independent existence argument.

Test 100 pseudorandom even N in each of [10^6,10^7), [10^7,10^8), [10^8,10^9), [10^9,10^10), using LCG seed 20261129; add N=floor(target/Q)*Q+k for Q in {210,2310,30030,510510,9699690,223092870}, target in {10^8,10^9,10^10}, k in {-2,0,2}, retain N in [10^6,10^10], deduplicate. Fixed window d in [0,10000] is inside I for these inputs. Segmented Eratosthenes on [M-10000,M+10000] gives exact primality for both endpoints. No probabilistic primality or large squared integer is used (d^2<=10^8).

442 distinct inputs; 100,109,115,118 in the four decades; all 442 have a terminal witness subset with H=h(M); minimum number of unordered prime pairs in the window is 15. Maximum witness endpoint d=5022 for N=892371482 (h=36). These are sampled inputs, not exhaustive verification up to 10^10.

Reproduction (JavaScript; executed):
```js
const P=new Uint8Array(100001);P.fill(1,2);
for(let p=2;p*p<P.length;p++)if(P[p])for(let j=p*p;j<P.length;j+=p)P[j]=0;
const ps=Array.from({length:99999},(_,i)=>i+2).filter(p=>P[p]);
let seed=20261129;
function rand(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed/4294967296}
const cases=[];
for(const [lo,hi] of [[1e6,1e7],[1e7,1e8],[1e8,1e9],[1e9,1e10]])
  for(let i=0;i<100;i++)cases.push(2*Math.floor((lo+(hi-lo)*rand())/2));
for(const Q of [210,2310,30030,510510,9699690,223092870])
  for(const target of [1e8,1e9,1e10])for(const k of [-2,0,2]){
    let n=Math.floor(target/Q)*Q+k;if(n>=1e6&&n<=1e10)cases.push(n)}
function gcd(a,b){a=Math.abs(a);while(b){let t=a%b;a=b;b=t}return Math.abs(a)}
let fail=[],maxWitness=0,maxCase=null,minCount=Infinity,counts={},basePass=0;
for(const N of [...new Set(cases)]){
  const M=N/2,L=10000,lo=M-L,hi=M+L,ok=new Uint8Array(2*L+1);ok.fill(1);
  for(const p of ps){if(p*p>hi)break;
    for(let n=Math.max(p*p,Math.ceil(lo/p)*p);n<=hi;n+=p)ok[n-lo]=0;}
  let ds=[];for(let d=0;d<=L;d++)if(ok[L-d]&&ok[L+d])ds.push(d);
  const base=(M%2===0?8:4)*(M%3===0?3:9);let g=0,witness=null;
  if(ds.length)for(let j=1;j<ds.length;j++){
    g=gcd(g,ds[j]**2-ds[0]**2);if(g===base){witness=ds[j];break}}
  if(witness===null)fail.push({N,count:ds.length,g,base});
  else{basePass++;if(witness>maxWitness){maxWitness=witness;maxCase={N,ds:ds.filter(d=>d<=witness),base}}}
  minCount=Math.min(minCount,ds.length);
  const b=Math.floor(Math.log10(N));counts[b]=(counts[b]||0)+1;
}
console.log({unique:new Set(cases).size,counts,basePass,fail,maxWitness,maxCase,minCount});
```

## 5. Boundary and return decision

The direct finite gcd transfer still depends on the dimension-two lower bound at the desired cutoff. It cannot be extrapolated to r~sqrt(N), and the terminal sample certificates are not independent existence arguments. The paired covering formulation is closely related to the paired Jacobsthal function of Ziller and Morack (arXiv:1706.00317, 2017), whose conjectured bound would imply Goldbach and prime pairs; the known computations are not a uniform proof. References: https://arxiv.org/abs/1706.00317 and https://arxiv.org/abs/1706.03668 (abstracts inspected). No claim of novelty or universal impossibility. Park direct transfer using only standard lower sieve/CRT, return to parent R.2.5.4.4.5 and evaluate a different witness construction that does not assume a large survivor count. If no such mechanism is found, return further to R.2.5.4.4 and R.2.5.4. The root remains open.
