# R.2.5.8.4.5 — Sinc interpolation and sublevel geometry

Date: 2026-12-02. Parent R.2.5.8.4. Root R. Branch gb/smooth-exponential-oscillators.
Baseline 06a19f4. Exact sublevel geometry and area bounds PROVED; finite-window independent existence OPEN. No universal Goldbach proof.

## 1. Exact interpolation (.5.1, PROVED)

Use EXPOSC and ROUND: N=2M>=8, z=floor(sqrt(N)), L=M-z-1>=1, prime set T={r<=z} including 2. For integer k on the entire line, let m(k)=sum_{r in T}(D_r(M-k)+D_r(M+k)), counting divisibility of zero by all r if an endpoint is zero. Let E(x)=sum_r[K_r(M-x)+K_r(M+x)]. K_r is the normalized Fejér kernel and E(k)=m(k).

By the partial fraction identity pi² csc²(pi x)=sum_{j in Z}(x-j)^(-2) (also used in POLES),
\[
K_r(x)=\sum_{j\in\mathbb Z}\operatorname{sinc}^2(x-jr),\quad
\operatorname{sinc}(t)=\sin(\pi t)/(\pi t),\quad\operatorname{sinc}(0)=1.
\]
This follows for nonintegers by the identity and for integers by exact cardinal values. With integer M and evenness of sinc², summing over the two endpoint divisibility classes gives
\[
E(x)=\sum_{k\in\mathbb Z}m(k)\operatorname{sinc}^2(x-k),\qquad
\sum_{k\in\mathbb Z}\operatorname{sinc}^2(x-k)=1.
\]
All series converge absolutely since m is bounded for a fixed prime set. Thus E is a convex combination of the integer multiplicities, with periodic weights grouped by congruences if desired. This is the exact chosen interpolation, not a claim that arbitrary band-limited functions are determined by values alone.

For integer d, define S(d)=sum_{j!=0}m(d+j)/j². Taylor expansion at t=0 of the pole series, justified by locally uniform convergence and differentiation away from the noncentral poles, gives
\[
E(d+t)=m(d)+(S(d)-\pi^2 m(d)/3)t^2+O_{N,d}(t^3).
\]
In particular E'(d)=0 and E''(d)=2[S(d)-pi²m(d)/3]. At a legal d, S(d)=E''(d)/2>0; equivalently
\[
S(d)=\sum_r(\pi/r)^2[\csc^2(\pi(M-d)/r)+\csc^2(\pi(M+d)/r)].
\]
The latter expression only applies to legal d. The parity contribution gives S(d)>=pi²/2 at every parity-allowed d: m(d+j)>=2 for odd j, and sum_{j odd, j in Z} 1/j²=pi²/4. Thus any parity-allowed integer with m(d)=1 is also a strict local minimum, with E''(d)>=pi²/3. The earlier ROUND proof in fact gives E(d+t)>1 for 0<|t|<=1/2 in such a cell. Consequently local minima by themselves do not identify legal integers.

## 2. Exact connected components and monotonic sublevel shape (.5.2, PROVED)

ROUND proves E(x)<1 implies the nearest integer d is legal, with |x-d|<1/2. The entire real-line sublevel set can therefore only occur within legal integer cells.

Fix legal d and use a right half-cell t in (0,1/2). Write E(d+t)=1-cos(pi t)+P(d+t) with P the sum over odd primes. Since d is legal for all odd primes,
\[
P(d+t)=\frac{\sin^2(\pi t)}{\pi^2}\sum_{j\ne0}\frac{m_{\rm odd}(d+j)}{(j-t)^2}.
\]
If odd primes exist, R(t)=P(d+t)/cos(pi t) is strictly increasing from 0 to infinity. Indeed each nonzero summand has logarithmic derivative
\[
2\pi\cot(\pi t)+\pi\tan(\pi t)+2/(j-t).
\]
For j>0 the last term is positive; for j<0 it is >=-2/(1+t). The first two terms together are >=2sqrt(2)pi by AM-GM. Thus every nonzero summand is strictly increasing; the positive sum is strictly increasing. Continuity follows by uniform convergence on compact subintervals. At t=1/2, P>0 since a noninteger is not a zero of any K_r. The left half-cell follows by replacing j with -j. Hence on each side there is a unique crossing E=1 at distance w in (0,1/2). On the right sublevel segment,
\[
\frac{d}{dt}E(d+t)=\pi\sin(\pi t)(1-R(t))+\cos(\pi t) R'(t)>0
\]
for 0<t<=w, and analogously in outward distance on the left. Differentiation of the positive series is justified locally uniformly. If only r=2 exists, E=1-cos(pi t) and crossings occur at t=1/2. Thus each legal integer has exactly one open sublevel interval, all distinct; no other components exist. In [0,L] intersect these intervals with the physical window, trimming one side at endpoint d=0 or L. Every nonempty component contains its legal integer. The number of components exactly equals the number C of legal integers in the physical interval.

## 3. Quantitative half-cell width and area bounds (.5.3, PROVED)

For legal d and |t|<=1/2, the pole series implies
\[
\frac{16}{9\pi^2} S(d)t^2\le E(d+t)\le 4 S(d)t^2.
\]
Indeed |sin(pi t)|<=pi|t| and >=2|t|; for every j!=0, |j|/2<=|j-t|<=3|j|/2. Put a=16/(9pi²). Since S>=pi²/2, 1/(2sqrt(S))<1/2. Hence for each half-cell present in the physical window,
\[
1/(2\sqrt S)\le w\le \min(1/2,1/\sqrt{aS}).
\]
Define A_side=integral_0^(1/2) (1-E(d±t))_+ dt. Integrating the bounding quadratics gives
\[
\frac1{3\sqrt{S(d)}}\le A_{\rm side}\le\frac{\pi}{2\sqrt{S(d)}}.
\]
Lower bound integrates 1-4St² until 1/(2sqrt S). Upper bound extends integral of (1-aSt²)_+ to its first zero if that exceeds the half-cell. Thus the sublevel area A=integral_[0,L](1-E)_+ is comparable to sum over legal half-cells of S(d)^(-1/2). For all legal d, S(d)<=8 b with b=log_2(2N). To see this, for |j|<=N and nonzero endpoints M±(d+j), each endpoint magnitude <=2N has at most b distinct prime factors; bound m<=2b. Zero endpoints k=±M contribute at most 2z/(z+1)^2 extra to S because d is in [0,L]. For |j|>N use m<=2z and sum 1/j²<=2/N. Hence S<= (2pi²/3)b+2z/(z+1)^2+4z/N<8b for N>=8. With L>=1 each legal d has at least one physical half-cell. Consequently
\[
\frac{C}{3\sqrt{8\log_2(2N)}}\le A\le C.
\]
The upper bound is also immediate from disjoint unit cells and integrand <=1. The bounds are independent of knowing where survivors are, but depend on their count C; they do not supply a positive C-independent lower bound.

Optional asymptotic local shape: for S large and t=O(1/sqrt S), the denominator ratios (j/(j-t))²=1+O(|t|) uniformly for j!=0 and sinc²(t)=1+O(t²). Thus E(d+t)=St²(1+O(|t|)), uniformly in d,N for legal d. With the width bounds, this gives w=S^(-1/2)+O(S^(-1)) and A_side=(2/3)S^(-1/2)+O(S^(-1)) as S grows. It is a conditional local asymptotic; no uniform growth of S over legal d is asserted.

## 4. Numerical audit (.5.4, EXPERIMENT)

All even N=8..2000 (997 inputs; 24029 legal integers), plus N=100,1000,10000,100000,1000000. Locate legal integers using exact modular checks, then bisect each physical half-cell crossing for 28 iterations; composite trapezoid quadrature with 24 panels for sweep and 32 for selected N. Check integrand monotonicity at quadrature samples and area bounds. No violations. This uses known legal support to evaluate the geometric theorem; it is not an independent existence test. Floating point, no rigorous roundoff/integration enclosure.

| N | C | A | A/C | sublevel total width / C |
|---:|---:|---:|---:|---:|
| 100 | 5 | 1.910498 | .382100 | .588623 |
| 1000 | 24 | 9.200588 | .383358 | .588275 |
| 10000 | 125 | 44.692636 | .357541 | .547121 |
| 100000 | 800 | 272.430879 | .340539 | .520132 |
| 1000000 | 5382 | 1798.326953 | .334137 | .510499 |

Across the 997-case sweep, A/sum_{legal sides} S^(-1/2) ranges .678675 to .709644; at N=1000000 it is .683703. This is compatible with the local asymptotic coefficient 2/3, but does not establish that coefficient for bounded S. Largest S among legal sides at N=1000000: 23.356027; smallest 10.890808. Total A over the sweep approximately 9108.733963. Selected N=1000000 half-cell width range .207747.. .331116.

Reproduction (JavaScript, executed):
```js
const P=[];
for(let p=2;p<=1000;p++)
  if(P.every(q=>q*q>p||p%q!==0))P.push(p);
function audit(N,samples=24){
 const M=N/2,z=Math.floor(Math.sqrt(N)),L=M-z-1,ps=P.filter(r=>r<=z);
 let C=0,A=0,W=0,sumInv=0,viol=0,minWidth=Infinity,maxWidth=0,
     minS=Infinity,maxS=0;
 for(let d=0;d<=L;d++){
  if(!ps.every(r=>(M-d)%r!==0&&(M+d)%r!==0))continue;
  C++;
  let S=0;
  for(const r of ps){
   let a=Math.PI*((M-d)%r)/r,b=Math.PI*((M+d)%r)/r;
   S+=Math.PI**2/r**2*(1/Math.sin(a)**2+1/Math.sin(b)**2);
  }
  for(const sgn of [-1,1]){
   if(d===0&&sgn<0||d===L&&sgn>0)continue;
   function e(t){
    if(!t)return 0;
    let v=0;
    for(const r of ps){
     let a=Math.PI*((M-d)%r-sgn*t)/r,b=Math.PI*((M+d)%r+sgn*t)/r;
     v+=(1/Math.sin(a)**2+1/Math.sin(b)**2)/(r*r);
    }
    return Math.sin(Math.PI*t)**2*v;
   }
   let lo=0,hi=.5;
   for(let i=0;i<28;i++){
    let mid=(lo+hi)/2;if(e(mid)<1)lo=mid;else hi=mid;
   }
   let w=(lo+hi)/2,a=0,prev=0;
   for(let i=0;i<=samples;i++){
    let t=w*i/samples,v=1-e(t);
    a+=(i===0||i===samples?.5:1)*v;
    if(i&&v>prev+1e-10)viol++;prev=v;
   }
   a*=w/samples;
   if(a<1/(3*Math.sqrt(S))-1e-6||a>Math.PI/(2*Math.sqrt(S))+1e-6)viol++;
   A+=a;W+=w;sumInv+=1/Math.sqrt(S);
   minWidth=Math.min(minWidth,w);maxWidth=Math.max(maxWidth,w);
   minS=Math.min(minS,S);maxS=Math.max(maxS,S);
  }
 }
 return {N,C,A,W,areaPer:A/C,widthPer:W/C,areaOverInv:A/sumInv,
  minWidth,maxWidth,minS,maxS,viol};
}
const rows=[];for(let N=8;N<=2000;N+=2)rows.push(audit(N));
console.log({count:rows.length,totalC:rows.reduce((s,r)=>s+r.C,0),
 totalA:rows.reduce((s,r)=>s+r.A,0),viol:rows.reduce((s,r)=>s+r.viol,0),
 ratioRange:[Math.min(...rows.map(r=>r.areaOverInv)),Math.max(...rows.map(r=>r.areaOverInv))],
 selected:[100,1000,10000,100000,1000000].map(n=>audit(n,32))});
```

## 5. Decision and next objective (.5.5, OPEN)

The low-energy area is quantitatively equivalent to the number of legal samples up to explicit factors. The geometry eliminates false sublevel pockets and shows how area shrinks with local curvature, but all lower area bounds so far are proportional to C, so no independent nonemptiness proof follows. In particular counting local minima without distinguishing m=1 cannot suffice. Do not turn the conditional area bound into a proof by assuming C>0.

Next assess an independent lower bound on A using the additive Fourier spectrum and integer/parity constraints, e.g. construct a tractable lower minorant of (1-E)_+ and test whether its finite-window integral is positive without selecting known legal positions. Audit moment/order requirements against previous JOINT low-order marginal obstructions. If only equivalent sieve counts or insufficient low-order summaries result, return to .8.4 or .8 rather than endlessly optimizing area constants. Preserve parallel .7.3.4. No novelty claim.
