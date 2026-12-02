# R.2.5.7.3.5.5 — Pole-sum decomposition and uniform nonlocal tail bound

Date: 2026-12-02. Parent R.2.5.7.3.5. Root R.
Decision: GO for restricted nonlocal curvature control, NO-GO for a direct fixed-shift mean-value proof; uniform minimum remains OPEN.

## 1. Exact pole-sum decomposition (.5.5.1, PROVED)

Let N=2M, z=floor(sqrt(N)), L=M-z-1, and d an integer in [0,L]. Assume N>=8. For a set A of sieving primes define omega_A(n)=#{r in A:r divides n} for every integer n, including omega_A(0)=|A|. Put m_A(k)=omega_A(M-k)+omega_A(M+k), with endpoint multiplicity. Use the displaced curvature T_delta,A from CURV, with 0<delta<=1/4. DLMF 4.22.4 gives

\[
\frac{\pi^2}{r^2}\csc^2(\pi x/r)=\sum_{j\in\mathbb Z}(x-jr)^{-2}.
\]

All terms are positive; rearranging the convergent series yields

\[
T_{\delta,A}(d)=\sum_{j\in\mathbb Z}\frac{\delta^2 m_A(d+j)}{(\delta-j)^2}
=m_A(d)+R_{\delta,A}(d),\quad
R_{\delta,A}(d)=\sum_{j\ne0}\frac{\delta^2 m_A(d+j)}{(\delta-j)^2}.
\]

The kernel mass away from zero equals
\[
S_\delta=\sum_{j\ne0}\frac{\delta^2}{(\delta-j)^2}
=\frac{\pi^2\delta^2}{\sin^2(\pi\delta)}-1.
\]
The central term is exactly the old integer divisibility count. Consequently upper-bounding the residual alone cannot prove that the central term vanishes. Large r does not imply a pointwise O(r^-2) contribution: a nearby multiple cancels this factor.

## 2. Uniform bound for the nonlocal large-prime contribution (.5.5.2, PROVED)

Let A={prime r:N^(1/3)<r<=z}. For |j|<=z, both integers M±(d+j) are in [1,N-1]. Each has at most two distinct prime factors >N^(1/3), so m_A(d+j)<=4. For z<|j|<=N, both endpoint magnitudes are <=2N, and each nonzero integer has at most three such factors (four would have product >N^(4/3)>=2N for N>=8). At k=±M an endpoint is zero; these two exceptional terms are treated separately, since |k-d|>=z+1. For |j|>N always m_A(d+j)<=2 pi(z).

For 0<delta<=1/4 and integer j!=0, |j-delta|>=3|j|/4. Hence sum_{|j|>b}1/(j-delta)^2<=32/(9b) for positive integer b. Combining the near, middle, far and zero-endpoint estimates gives the explicit uniform bound
\[
0\le R_{\delta,A}(d)\le 4S_\delta+\delta^2\left[\frac{64}{3z}
+\frac{2\pi(z)}{(z+1-\delta)^2}
+\frac{64\pi(z)}{9N}\right].
\]
Here pi(z) is the prime-counting function, not the circle constant. The bracket is O(N^-1/2), even with the trivial pi(z)<=z. Thus for fixed delta=1/4, R<=0.934802200545+O(N^-1/2); at delta=1/8, R<=0.212117150182+O(N^-1/2).

More generally A={r:N^alpha<r<=z} for fixed 0<alpha<1/2 yields R<=2(ceil(1/alpha)-1)S_delta+O_alpha,delta(N^-1/2), since the near endpoints are positive and <N and the count of factors >N^alpha is strictly <1/alpha. The same splitting argument controls the middle region with O_alpha(1) factors.

This bound holds even at illegal positions, and does not require a count or existence of actual prime pairs. It concerns nonlocal contributions only. The central term m_A(d) is still an integer count that must vanish at the final witness. No proof of a positive survivor margin is obtained.

## 3. Mean-value obstruction at fixed shift (.5.5.3, PROVED)

The exact local period sum, by rearranging the pole series, is
\[
\sum_{d=0}^{r-1}T_{\delta,\{r\}}(d)
=2\pi^2\delta^2\csc^2(\pi\delta).
\]
Thus for odd r, on a parity-allowed arithmetic progression of X positions (step 2), the mean equals 2*pi^2*delta^2*csc^2(pi*delta)/r with absolute error <=that period sum/X. Summing over r<=z, the error is O_delta(pi(z)/X). The r=2 contribution is fixed on parity-allowed d. In the physical domain X~N/4, this error tends to zero. Mertens' reciprocal-prime theorem gives a diverging mean of order log log N for every fixed shift. The same conclusion applies after any fixed finite set of prefix masks, using a fixed CRT progression modulus and its finitely many admissible residues; the remaining prime periods have the same exact mean and vanishing aggregate remainder.

Even the full-period mean *conditioned on all masks passing* diverges at fixed shift. For each r>=5, consider the two residues one away from the forbidden residue M mod r. At least one is allowed (there is at most one other forbidden residue). In that class the corresponding endpoint contributes at least delta²/(1+delta)² by the pole-sum formula. Thus its average over allowed residues is >=delta²/[(1+delta)²(r-nu_r)]. Conversely, summing over allowed residues, each endpoint contribution is bounded by S_delta since its central pole residue is excluded. Hence the local allowed mean is <=2S_delta/(r-nu_r). CRT factorization gives the sum of these local means on the complete-period surviving set, which is Theta_delta(log log z), uniformly in M. This does not imply the physical surviving mean diverges uniformly or that the minimum diverges. It rules out a simple argument bounding the full-period allowed mean by 1 at a fixed shift; a low-tail or arithmetic-selection argument would be needed.

References: DLMF §4.22.4 https://dlmf.nist.gov/4.22 ; Mertens' second theorem discussed in https://link.springer.com/article/10.1007/s11139-024-00893-8 ; CURV internal document.

## 4. Exact-domain floating-point audit (.5.5.4, EXPERIMENT)

Inputs N=100,1000,10000,100000,1000000, fixed delta=1/4. All parity-allowed integers in the physical domain are scanned; the prefix uses r<=11 (or all available primes if z<11). Exact integer divisibility gives support and m; trig values and means are floating point, not interval-certified. Full-period conditioned mean uses independent residue averages, not numerical enumeration of the enormous period.

| N | mean all parity-allowed | mean prefix survivors | mean final survivors | full-period conditioned mean | min T | T<1 count |
|---:|---:|---:|---:|---:|---:|---:|
| 100 | 1.982223 | .795505 | .795505 | .767848 | .665729 | 5 |
| 1000 | 2.988128 | 1.463309 | .932278 | .919679 | .760530 | 15 |
| 10000 | 3.575261 | 2.110836 | 1.056054 | 1.071212 | .762109 | 40 |
| 100000 | 4.117668 | 2.662289 | 1.173725 | 1.169856 | .790746 | 122 |
| 1000000 | 4.551124 | 3.075702 | 1.212133 | 1.213942 | .756134 | 704 |

Final survivors at N=1000000: 5382; 249500 parity-allowed positions. The minimum remains below 1 in these samples even when the mean exceeds 1. This is not an asymptotic statement about minima.

Nonlocal large-prime contribution: scan every integer d in [0,L], not just parity-allowed or legal d. Compute sum_r(T_r-m_r) using exact m_r and periodic local tables.

| N | # large primes | max R, delta=1/4 | max R, delta=1/8 |
|---:|---:|---:|---:|
| 1000 | 7 | .562120 | .111397 |
| 10000 | 17 | .556975 | .116049 |
| 100000 | 51 | .695573 | .154051 |
| 1000000 | 143 | .709442 | .156353 |

Reproduction (JavaScript; equivalent consolidated version of executed scans):
```js
const ns=[100,1000,10000,100000,1000000], P=[];
for(let r=2;r<=1000;r++)if(P.every(p=>p*p>r||r%p!==0))P.push(r);
function audit(N,delta){
 const M=N/2,z=Math.floor(Math.sqrt(N)),L=M-z-1,ps=P.filter(r=>r<=z);
 const m=(r,d)=>+((M-d)%r===0)+ +((M+d)%r===0);
 const vals=ps.map(r=>Float64Array.from({length:r},(_,d)=>{
  const a=Math.PI*((M-d)%r-delta)/r,b=Math.PI*((M+d)%r+delta)/r;
  return (Math.PI*delta/r)**2*(1/Math.sin(a)**2+1/Math.sin(b)**2);
 }));
 let allSum=0,allN=0,earlySum=0,earlyN=0,legalSum=0,legalN=0,
 min=Infinity,passed=0,maxR=0,allowedMean=0;
 for(let d=0;d<=L;d++){
  let t=0,count=0,early=0,R=0;
  for(let i=0;i<ps.length;i++){
   const r=ps[i],v=vals[i][d%r],k=m(r,d);
   t+=v;count+=k;if(r<=11)early+=k;if(r**3>N)R+=v-k;
  }
  maxR=Math.max(maxR,R);
  if((M-d)%2===0)continue;
  allSum+=t;allN++;
  if(!early){earlySum+=t;earlyN++}
  if(!count){legalSum+=t;legalN++}
  if(t<1)passed++;
  min=Math.min(min,t);
 }
 for(let i=0;i<ps.length;i++){
  const r=ps[i];let s=0,k=0;
  for(let d=0;d<r;d++)if(!m(r,d)){s+=vals[i][d];k++}
  allowedMean+=s/k;
 }
 return {N,delta,allN,allMean:allSum/allN,earlyMean:earlySum/earlyN,
  legalN,legalMean:legalSum/legalN,allowedMean,min,passed,maxR};
}
console.log(ns.map(n=>audit(n,.25)),ns.slice(1).map(n=>audit(n,.125)));
```

## 5. Return decision and next objective (.5.5.5, OPEN)

The nonlocal tail is controlled uniformly without using prime pairs. But its central integer multiplicity is the original divisibility obstruction. The fixed-shift mean route fails even in the full-period conditional setting. A new sufficient condition would need simultaneously to select a prefix survivor, exclude the central tail multiplicity, and control the remaining curvature. This cannot be claimed from the new tail estimate alone. Next investigate whether the pole-sum geometry yields a genuinely independent low-tail selection mechanism, or whether a stronger curvature certificate merely encodes the previous PP/SS comparison. If no independent mechanism emerges, return to .5.5 or .7.3; preserve the local derivative-energy branch. No Goldbach proof, no claim that a fixed-shift minimum bound is false, no novelty claim.
