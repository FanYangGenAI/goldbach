# R.2.5.8.5.3 — Fixed-well area, local-functional obstruction and phase robustness

Date: 2026-12-02. Branch gb/smooth-exponential-oscillators. Baseline d6a8146 (v1.35).
Status: exact area identities, local-functional limitation, matched-density countermodel, phase-orbit and nonlocal correlation identities PROVED; finite phase robustness audit EXPERIMENT; coherent phase/physical-window invariant OPEN. No Goldbach proof or novelty claim.

## 1. Exact area accounting (.5.3.1, PROVED)

Use SATDES: N=2M>=8, z=floor(sqrt N), L=M-z-1>=1, I={0,...,L}, S_k the surviving integers after first k primes. Let phi be the normalized C-infinity bump in SATDES supported on [-1/2,1/2], with phi(0)=1, positive inside, zero outside, and all derivatives zero at its support endpoints. Define R_k(x)=sum_{d in S_k}phi(x-d), Etilde_k=1-R_k, and use D=[-1/2,L+1/2] for full-cell area accounting. This is the fixed-well realization, not the separate smooth saturation recursion using Fejer gates. Set c_phi=integral phi>0.

\[
A_k=\int_D R_k(x)\,dx=c_\phi |S_k|,\qquad
\int_D(\widetilde E_k-\widetilde E_{k-1})\,dx
=c_\phi|S_{k-1}\setminus S_k|.
\]
Thus A_k=A_{k-1}-Delta A_k exactly, and all surviving well widths, areas and shapes are fixed. A final positive area would certify a legal integer; the identities themselves supply no independent positive bound. The half-unit extension is solely bookkeeping, not an enlarged integer candidate interval.

## 2. Local-functional limitation (.5.3.2, PROVED)

For any fixed nonnegative integer m and pointwise integrand Phi(v_0,...,v_m) for which the following integrals exist, let C=|S_k|. Every empty unit cell contributes Phi(0,...,0) to the integral over D, and every surviving cell contributes the same constant by translation. Consequently
\[
\int_D\Phi(R_k(x),R_k'(x),\ldots,R_k^{(m)}(x))\,dx
=(L+1-C)\Phi(0,\ldots,0)
+C\int_{-1/2}^{1/2}\Phi(\phi(t),\phi'(t),\ldots,\phi^{(m)}(t))\,dt.
\]
The same holds for Etilde_k with Phi(1,0,...,0) and the surviving shape 1-phi. This applies to translation-invariant pointwise local integrands, not x-dependent weights, nonlocal kernels or arithmetic phase-dependent test functions. In particular the area, L^p moments, derivative norms and local curvature functionals of the fixed identical wells encode only C. They cannot distinguish different spatial arrangements with the same C. This is a limitation of this interpolation, not a general impossibility result for all smooth constructions.

## 3. Countermodel preserving phase multiplicities (.5.3.3, REFUTED shape-only survival)

N=28, M=14, z=5, L=8. With the actual phases, after r=2,3 the surviving sets are {1,3,5,7} and {3}. At r=5 the true forbidden classes are +/-1, so d=3 survives. Replace only the final phase by +/-2: d=3 is deleted and the entire physical window is empty.

Both systems have identical previous functions, identical local forbidden counts (1,2,2), identical individual full-period densities, and identical full CRT period survivor count 30*(1/2)*(1/3)*(3/5)=3. All fixed-well shape and local saturation properties hold in both systems. The countermodel is not a true Goldbach system for N=28: the phase vector is decoupled from the M that fixes the physical window. Indeed the altered phase classes are realized by M'=22, with N'=44 and the same prime cutoff set {2,3,5}, but L'=15 rather than 8. The actual prefix then has d=3,9,15; the last prime kills 3 but not 9,15. This illustrates why a proof must retain the relation between the phases and the physical window. The N=28 singleton was known in the earlier GEOM/TRANSFER audit; the matched-density countermodel specifically addresses the new fixed-well design. It refutes a universal claim based only on shape, bounded nonnegative saturation, prefix counts and local densities, not the actual conjecture.

## 4. Exact phase-orbit robustness (.5.3.4, PROVED)

For any nonempty prefix survivor set S and next odd prime r, define n_j=#{d in S:d=j mod r}, j=0,...,r-1. Define orbit counts B_0=n_0 and B_a=n_a+n_{r-a}, 1<=a<=(r-1)/2. Their sum is C. At actual phase a=min(M mod r,r-(M mod r)), new deleted area is exactly c_phi B_a.

If only the local forbidden count is fixed, the admissible phase set is T={0} when r|M and T={1,...,(r-1)/2} otherwise. The exact worst-phase area margin is
\[
\gamma_r(S)=1-\max_{a\in T}B_a/C.
\]
When gamma>0, EVERY phase having that forbidden count retains some wells. When gamma=0, precisely one admissible orbit contains all C survivors, so at most one admissible phase can collapse the set. In the nonzero phase case with n_0>0 there is no collapse phase. For uniformly random nonzero phase the exact mean fractional deletion is
\[
\frac{C-n_0}{C}\frac{2}{r-1}.
\]
The conditional probability of collapse is either 0 or 2/(r-1), the latter only if all C lie in one nonzero orbit. For a random independent sequence of nonzero phases r>=5 after a nonempty fixed prefix, the survival probability is at least the product of 1-2/(r-1) over those primes, by conditioning sequentially. This is an auxiliary random-phase model, not a probabilistic lower bound for the actual deterministic M at its own window. The exact orbit-collapse criterion is equivalent to the earlier square-difference gcd criterion in GEOM; it is not a new independent arithmetic nonemptiness mechanism.

## 5. Nonlocal correlation identity (.5.3.5, PROVED)

Put c_2=integral phi²>0. For each integer shift ell, disjoint bump supports and evenness imply
\[
D_S(\ell)=c_2^{-1}\int_{\mathbb R}R(x)R(x+\ell)\,dx
=\#\{(d,e)\in S^2:e-d=\ell\},
\]
and
\[
T_S(\ell)=c_2^{-1}\int_{\mathbb R}R(x)R(\ell-x)\,dx
=\#\{(d,e)\in S^2:d+e=\ell\}.
\]
Unlike section 2, these retain information about arrangement. Summing over ell=0 mod r gives D_r=sum_j n_j² and T_r=sum_j n_j n_{-j}, respectively. Therefore
\[
\sum_{a=0}^{(r-1)/2}B_a^2=D_r+T_r-n_0^2.
\]
For a nonzero actual phase the sum over nonzero orbits is D_r+T_r-2n_0²; hence max nonzero B_a<=sqrt(D_r+T_r-2n_0²). This leads to a strict all-nonzero-phase survival certificate whenever D_r+T_r-2n_0²<C². For C>0 that inequality is equivalent to max nonzero B_a<C; it is an alternative nonlocal representation of the orbit condition, not an independent bound. Equivalently, a pair d,e in S with d² not congruent to e² mod r rules out collapse at every phase. This recovers the earlier GEOM route and identifies exactly what information is lost by local functionals. No general finite-window correlation estimate is claimed.

## 6. Exact phase-margin audit (.5.3.6, EXPERIMENT)

For all even N=8..2000 (997 cases), inspect every stage r>=5 along the ACTUAL prefix; compute all orbit counts, the actual deleted fraction, and the worst possible fraction among phases with the same forbidden count. No random phases are sampled, and prefixes are not adversarially regenerated after each hypothetical phase. This is a one-step robustness audit conditional on the actual prefix.

7884 stages; 7883 have strictly positive worst-phase margin. The single exception is N=28,r=5 described in section 3: C=1, actual a=1 deletes 0, alternative a=2 deletes 1. Among all other stages minimum margin is 1/2. Across all 7884 stages the unweighted mean of (worst deletion fraction minus actual deletion fraction) is 0.0489796531. For r|M the phase set has just one member and the gap is necessarily zero.

| N | stages r>=5 | final actual C | min worst-phase margin | max actual deletion fraction | r attaining min margin |
|---:|---:|---:|---:|---:|---:|
|100|2|5|2/3|1/6|7|
|1000|9|24|.7096774194|.2903225806|7|
|10000|23|125|.7140672783|.2859327217|7|
|100000|63|800|.7142641509|.2857358491|7|
|1000000|166|5382|.7142814200|.2857185800|7|

These selected decimal margins are exact integer ratios displayed approximately. All five selected cases are robust at every tested r>=5 conditioned on their actual prefix. This does not show that every sequence of arbitrary phases, every N, or a uniformly positive margin succeeds. No support is assumed in a proof; the finite audit explicitly enumerates prefix survivors. The rare vulnerability and small observed gaps do not justify replacing the real phase with an independent random model.

Reproduction (JavaScript; executed audit):
```js
const P=[];for(let p=2;p<=1000;p++)
 if(P.every(q=>q*q>p||p%q!==0))P.push(p);
function audit(N){
 let M=N/2,z=Math.floor(Math.sqrt(N)),L=M-z-1,
 S=Array.from({length:L+1},(_,i)=>i);
 let stages=0,vulnerable=[],minMargin=1,maxLoss=0,worst=null,
 meanDefect=0,worstExcess=0;
 for(let r of P.filter(r=>r<=z)){
  if(r<5){S=S.filter(d=>(M-d)%r!==0&&(M+d)%r!==0);continue;}
  let C=S.length;if(!C)break;
  let bins=new Int32Array((r+1)/2);
  for(let d of S){let j=d%r;bins[Math.min(j,r-j)]++}
  let a=M%r;a=Math.min(a,r-a);
  let max=a===0?bins[0]:0;
  for(let j=1;a!==0&&j<bins.length;j++)max=Math.max(max,bins[j]);
  let B=bins[a],margin=(C-max)/C,loss=B/C;
  stages++;meanDefect+=max/C-loss;
  worstExcess=Math.max(worstExcess,max/C-loss);
  if(margin<minMargin){minMargin=margin;worst={N,r,C,a,B,max,bins:[...bins]}}
  maxLoss=Math.max(maxLoss,loss);
  if(max===C)vulnerable.push({N,r,C,a,B,bins:[...bins],S:[...S]});
  S=S.filter(d=>(M-d)%r!==0&&(M+d)%r!==0);
 }
 return {N,stages,vulnerable,minMargin,maxLoss,worst,meanDefect,
 actual:S.length,worstExcess};
}
let rows=[];for(let N=8;N<=2000;N+=2)rows.push(audit(N));
let sum=k=>rows.reduce((s,r)=>s+r[k],0);
console.log({stages:sum("stages"),vulnerable:rows.flatMap(r=>r.vulnerable),
 meanPhaseLossGap:sum("meanDefect")/sum("stages"),
 minPositiveMargin:Math.min(...rows.filter(r=>r.minMargin>0&&r.stages)
 .map(r=>r.minMargin))});
console.log([100,1000,10000,100000,1000000].map(audit));
```

## 7. Next objective (.5.3.7, OPEN)

The saturation redesign is useful for exact accounting but not by itself a proof mechanism. Local integrals are affine in C and the matched-density countermodel eliminates shape/density-only survival. The nonlocal orbit criterion recovers a previously parked square-difference condition; no advance in the sieve cutoff has been proved. Do not repeat unrestricted spectral enlargement or assume uniform phase robustness: N=28 already refutes that assumption. The remaining target is to exploit coherence of the actual phase M mod r with interval L=M-floor(sqrt(2M))-1. In particular seek a dichotomy: either at least two distinct squared residues appear among the prefix survivors modulo the next prime, or the sole squared residue is rigorously different from M². The first branch is the earlier GEOM problem; the second requires genuine arithmetic control, not geometry. Examine actual-collapse constraints in endpoint factors, comparisons across coherent shifts of M with corresponding changes of the window, or another independent structural estimate; if no advance beyond GEOM/TAIL occurs, return to R.2.5.8 or R.2.5.4. No universal area lower bound or Goldbach proof.
