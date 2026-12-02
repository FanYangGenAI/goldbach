# R.2.5.7.3.5.5.5.5 — Adaptive shift and excess-budget audit

Date: 2026-12-02. Root R. Parent R.2.5.7.3.5.5.5.
Decision: REFUTED universal 0.083 excess budget; PROVED uniform adaptive-shift residual bound and exact multiplicity recovery; NO-GO for continuing direct curvature-budget estimates without an independent zero-count argument. Full physical interval nonemptiness OPEN.

## 1. Fixed quarter-shift budget (.5.5.5.5.1)

Let N=2M>=8, z=floor(sqrt(N)), L=M-z-1, T_delta and m as in POLES, and t_r the individual integer residue minimum at delta=1/4 as in MINCRT. Put E(d)=T(d)-sum_r t_r. The sufficient condition min E<0.083 is not universally true.

Exact counterexample N=30, M=15, z=5, L=9. The local minimizers modulo 2,3,5 are respectively 0,1,2. Indeed for these three primes the poles coincide at M mod r and minimizing csc² is equivalent to choosing the shifted sample nearest the opposite point. At forbidden d, T(d)>1, so E(d)>0.083 by MINCRT's uniform full-period bound <0.917. The only allowed integers in [0,9] are 2,4,8, by exact modular checks. For d=2,8 the r=3 excess is
\[
\frac{\pi^2}{72}(4\sqrt3-6)>0.127>0.083.
\]
For d=4 the r=5 contribution is at least 2/9, by sin(t)<=t at the distance 3/4 from its nearest pole, whereas its minimum is pi²/(200 cos²(pi/20))<0.06 (use cos t>=1-t²/2 and pi²<10). Thus its excess exceeds 2/9-0.06>0.083. All remaining excess terms are nonnegative. This proves failure independently of numerical rounding. The three allowed positions are real prime-pair witnesses; no contradiction with Goldbach.

Scan all even N=8..2000, 997 inputs, using local floating-point tables and exact integer interval endpoints. 800 satisfy min E<.083, 197 fail. All 997 satisfy min T<1 numerically. First failure N=30, full-period min .5588480583923937, physical min .6860841512622898, excess .12723609286989612. Largest excess N=618, .18349338632268164. Selected N=10000,100000,1000000 have excess .05539260717715955,.09231938521063543,.06038756970866077. This disproves only the all-N conservative budget, not an eventual budget, the input-dependent budget 1-sum t_r, or existence of low-curvature positions.

## 2. Uniform adaptive-shift bound (.5.5.5.5.2, PROVED)

Use all primes <=z. Write b=log_2(2N)>=4 and delta_N=1/(8 sqrt(b)). This shift is fixed by N before choosing d, and satisfies 0<delta_N<=1/4. Recall the exact pole identity
\[
T_\delta(d)=m_M(d)+R_\delta(d),\qquad
R_\delta(d)=\delta^2\sum_{j\in\mathbb Z,\ j\ne0}\frac{m_M(d+j)}{(j-\delta)^2}.
\]
For |j|<=N, both endpoint magnitudes are <=2N. A nonzero integer of magnitude <=2N has at most b distinct prime factors, since their product is at least 2 raised to their number. Thus m<=2b except for k=±M, where a zero endpoint can contribute pi(z)<=z extra. These two exceptional j have |j|>=z+1 because 0<=d<=L. For |j|>N use m<=2z without exception.

For j!=0, |j-delta|>=3|j|/4. Hence S_delta=sum_{j!=0}delta²/(j-delta)² <= (32/9) zeta(2) delta² <(64/9)delta², and sum_{|j|>N}(j-delta)^(-2)<=32/(9N). Consequently
\[
0\le R_\delta(d)\le 2bS_\delta+
\delta^2\left[\frac{2z}{(z+1-\delta)^2}+\frac{64z}{9N}\right]
<\delta^2\left[\frac{128}{9}b+4\right]
\le\frac{137}{9}b\delta^2.
\]
The bracket of the two exception/tail terms is <4 since z>=2, z<=sqrt(N), N>=8 and delta<=1/4. Substitution of delta_N proves R<137/576<1/4. In fact the strict bound is valid for every integer d in the physical interval, independently of whether it survives.

Therefore floor(T_delta_N(d))=m_M(d), and even the ordering between different multiplicity classes is preserved: if m(d1)<m(d2) then T(d1)<T(d2). In particular
\[
\lfloor\min_{0\le d\le L}T_{\delta_N}(d)\rfloor=\min_{0\le d\le L}m_M(d),
\quad
\min T_{\delta_N}<1\ \Longleftrightarrow\ \min m_M=0.
\]
All minima here are over integers. This is an exact equivalence, not an independent proof of the right-hand side. Adaptive shift regularizes the original integer objective without eliminating its central arithmetic difficulty. Fixed delta=1/4 could still admit a useful independent estimate; this theorem does not refute it.

## 3. Finite audits (.5.5.5.5.3, EXPERIMENT)

Adaptive shift: scan every d in [0,L] for every even N=8..2000 (471151 positions); no floor(T)-m mismatches in double precision. Worst residual .02865739844744799 at N=10. Selected N=10000,100000,1000000: maximum residual .020917437525749705,.019974324249758434,.018623447604485754 respectively; zero mismatches. Numerical results are not interval-certified, but the theorem in §2 does not depend on them.

Reproduction (JavaScript; consolidated equivalent of executed audits):
```js
const P=[];
for(let p=2;p<=1000;p++)
  if(P.every(q=>q*q>p||p%q!==0))P.push(p);
function audit(N,adaptive){
  const M=N/2,L=M-Math.floor(Math.sqrt(N))-1,
    ps=P.filter(r=>r*r<=N),delta=adaptive?1/(8*Math.sqrt(Math.log2(2*N))):.25;
  const tab=ps.map(r=>Float64Array.from({length:r},(_,d)=>{
    const a=Math.PI*((M-d)%r-delta)/r,b=Math.PI*((M+d)%r+delta)/r;
    return (Math.PI*delta/r)**2*(1/Math.sin(a)**2+1/Math.sin(b)**2);
  }));
  const crt=tab.reduce((s,v)=>s+Math.min(...v),0);
  let min=Infinity,at=-1,n083=0,n1=0,maxR=0,mismatch=0;
  for(let d=0;d<=L;d++){
    let t=0,m=0;
    for(let i=0;i<ps.length;i++){
      const r=ps[i];t+=tab[i][d%r];
      m+=+((M-d)%r===0)+ +((M+d)%r===0);
    }
    if(t<min){min=t;at=d}
    if(t-crt<.083)n083++;
    if(t<1)n1++;
    maxR=Math.max(maxR,t-m);
    if(Math.floor(t)!==m)mismatch++;
  }
  return {N,L,delta,crt,min,excess:min-crt,at,n083,n1,maxR,mismatch,count:L+1};
}
for(const adaptive of [false,true]){
  let rows=[];for(let N=8;N<=2000;N+=2)rows.push(audit(N,adaptive));
  console.log({adaptive,pass083:rows.filter(o=>o.n083).length,
    pass1:rows.filter(o=>o.n1).length,count:rows.reduce((s,o)=>s+o.count,0),
    mismatch:rows.reduce((s,o)=>s+o.mismatch,0),
    worstR:rows.reduce((a,b)=>a.maxR>b.maxR?a:b),
    worstE:rows.reduce((a,b)=>a.excess>b.excess?a:b),
    selected:[10000,100000,1000000].map(n=>audit(n,adaptive))});
}
```

## 4. Return decision

The conservative finite excess-budget hypothesis is false for all N. Replacing it with the exact input-dependent budget is simply the original curvature objective. The adaptive shift theorem controls all nonlocal contributions, but recovers precisely the original integer multiplicity minimization. No independent mechanism forcing the central multiplicity to vanish has been found. Park the direct excess-budget/curvature selection chain (not the proved pointwise, CRT, and residual results). Return through R.2.5.7.3.5 to R.2.5.7.3; resume existing parallel R.2.5.7.3.4 for localized derivative energy. The next feasibility test is a noncircular bound exploiting the shape of H on unit intervals rather than the pointwise pole count; e.g. compare the effect of endpoint zero multiplicities on Dirichlet energy and test whether any bound is independent of known prime-pair existence. Do not presume a low-energy interval exists; if the method reduces to an equivalent support test, record that and reconsider the parent. No universal Goldbach proof or novelty claim.
