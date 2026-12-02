# R.2.5.8.4 — Additive spectrum and continuous sublevel rounding

Date: 2026-12-02. Parent R.2.5.8. Root R (strong Goldbach).
Branch gb/smooth-exponential-oscillators. Baseline 9c5a50e.
Decision: exact spectrum and a continuous threshold-one rounding theorem PROVED; independent finite-window sublevel existence OPEN. Quarter-shift audit is exploratory.

## 1. Model
Use EXPOSC: N=2M>=8, z=floor(sqrt(N)), L=M-z-1, primes r<=z including 2. Define K_r(x)=[sin(pi x)/(r sin(pi x/r))]^2, continuously extended to 1 at multiples of r. Let H_r(x)=K_r(M-x)+K_r(M+x), E(x)=sum H_r(x), and F_lambda=exp(-lambda E), lambda>0. For integer d, E(d)=m(d), the number of divisible endpoints across sieving primes with multiplicity. A legal integer means E(d)=0; within [0,L] both endpoints are >z and hence prime at full cutoff. Small endpoint representations are outside this sufficient interior formulation.

## 2. Exact additive spectrum (.8.4.1, PROVED)
Expanding the squared absolute geometric sum gives
\[
K_r(x)=1/r+(2/r)\sum_{j=1}^{r-1}(1-j/r)\cos(2\pi jx/r).
\]
Using cosine addition,
\[
E(x)=2\sum_r1/r+4\sum_r\frac1r\sum_{j=1}^{r-1}(1-j/r)\cos(2\pi jM/r)\cos(2\pi jx/r).
\]
All positive frequencies j/r are distinct across primes (reduced fractions). The continuous spectrum of E is in (-1,1); its number of nonconstant modes is at most 2 sum(r-1). No mixed frequencies from oscillator multiplication in E; this claim does not apply to exp(-lambda E). Coefficients may be signed. Full period Q=prod r; mean 2 sum 1/r. At integer n, derivatives of all K_r vanish (each sample is a global minimum or maximum), so E'(n)=0 even at illegal points. Thus a first-derivative test at integers from the earlier model cannot simply be transferred.

## 3. Continuous threshold-one rounding (.8.4.2, PROVED)
For any finite set of distinct sieving primes containing 2 (and any integer M), H_2(x)=1+(-1)^M cos(pi x). If E(x)<1 then H_2(x)<1. There is a unique nearest integer n with M-n odd, and x=n+t, |t|<1/2. It is also the nearest ordinary integer. Then H_2(x)=2 sin²(pi t/2).

Suppose n is illegal for some odd r, so r divides M-n or M+n. The corresponding K_r term at x=n+t equals sin²(pi t)/(r² sin²(pi t/r)) >= [sin(pi t)/(pi t)]² by |sin u|<=|u|; at t=0 use continuous extension. The remaining terms are nonnegative. Hence
\[
E(n+t)\ge 2\sin^2(\pi t/2)+(\sin(\pi t)/(\pi t))^2.
\]
For |t|<=1/2, concavity of sin on [0,pi/4] gives sin(pi |t|/2)>=sqrt(2)|t|, so the first term >=4t². The inequality sin u/u>=1-u²/6 for |u|<=pi/2 follows by integrating cos v>=1-v²/2; squaring the positive lower bound gives sinc²(t)>=1-pi²t²/3. Consequently E(n+t)>=1+(4-pi²/3)t²>=1, a contradiction. If n itself is parity-forbidden, its nearest-integer cell already has H_2>=1. Therefore E(x)<1 implies that the nearest integer n is legal. If x lies in the closed interval [0,L] with integer endpoints, so does n.

Thus on the physical interval,
\[
\min_{x\in[0,L]} E(x)<1
\iff \min_{d\in[0,L]\cap\mathbb Z} E(d)=0.
\]
Equivalently max_{x in [0,L]} F_lambda(x)>exp(-lambda). Compactness and continuity justify the minima and maxima. More generally every sublevel point E<1 is in the open half-unit neighborhood of a legal integer. The reverse implication for an arbitrary point in such a neighborhood is not claimed. This supplies an exact relaxation with a fixed gap, not a proof that the sublevel set is nonempty.

## 4. Relation to earlier displaced curvature (.8.4.3, PROVED)
For noninteger d+delta, using integer M,d and the POLES/CURV statistic
\[
T_\delta(d)=\sum_r(\pi\delta/r)^2[
\csc^2(\pi(M-d-\delta)/r)+\csc^2(\pi(M+d+\delta)/r)],
\]
the new model satisfies
\[
E(d+\delta)=(\sin(\pi\delta)/(\pi\delta))^2 T_\delta(d).
\]
At delta=1/4 the factor is 8/pi². When the displaced real point is within the physical window, the new threshold E<1 certifies a legal nearest integer, and is equivalent to T<pi²/8 (~1.2337), which is weaker than the old sufficient condition T<1. This does not contradict CURV, which gave only a sufficient threshold. The new objective shares the previous arithmetic pole structure, so this link must be considered before asserting an independent proof route.

## 5. Numerical audit (.8.4.4, EXPERIMENT)
All even N=8..2000 (997 inputs), plus 10000,100000,1000000. Scan all parity-allowed integer d in [0,L], using x=d+1/4 unless x>L, in which case use x=d-1/4. The latter is evaluated using evenness as E(-d+1/4); same for T. This boundary rule is fixed independently of prime support. Exact modular checks for legal samples; floating-point comparisons for displaced quantities. All 997 inputs have a new certificate. No numerical false positives. Old T<1 compared on the same inward-offset samples (one count differs from previous always-right audit).

| N | exact legal integers | old T<1 | new E<1 | min displaced E |
|---:|---:|---:|---:|---:|
| 8..2000 aggregate | 24029 | 16375 | 23801 | worst per-N minimum .725271208 (N=1382) |
| 100 | 5 | 5 | 5 | .539619506 |
| 1000 | 24 | 15 | 24 | .616462018 |
| 10000 | 125 | 40 | 109 | .617742150 |
| 100000 | 800 | 122 | 505 | .640954589 |
| 1000000 | 5382 | 704 | 2998 | .612899265 |

The minimum is over the prescribed quarter-offset sample set, not a certified continuous minimizer. The full integer sample count from prior audits is unchanged. Floating-point results are not interval-certified. The rounding theorem is independent of the experiment.

Reproduction (JavaScript, executed audit):
```js
const P=[];
for(let p=2;p<=1000;p++)
  if(P.every(q=>q*q>p||p%q!==0))P.push(p);
function audit(N){
  const M=N/2,L=M-Math.floor(Math.sqrt(N))-1,
    ps=P.filter(r=>r*r<=N),delta=.25;
  const tables=ps.map(r=>Float64Array.from({length:r},(_,d)=>{
    const a=Math.PI*((M-d)%r-delta)/r,b=Math.PI*((M+d)%r+delta)/r;
    return (Math.PI*delta/r)**2*(1/Math.sin(a)**2+1/Math.sin(b)**2);
  }));
  const c=(Math.sin(Math.PI*delta)/(Math.PI*delta))**2;
  let min=Infinity,old=0,now=0,legal=0,falsepos=0;
  for(let d=1-M%2;d<=L;d+=2){
    const dd=d+delta<=L?d:-d;let t=0,m=0;
    for(let i=0;i<ps.length;i++){
      const r=ps[i];
      t+=tables[i][((dd%r)+r)%r];
      m+=+((M-d)%r===0)+ +((M+d)%r===0);
    }
    const e=c*t;
    if(!m)legal++;
    if(t<1)old++;
    if(e<1){now++;if(m)falsepos++}
    min=Math.min(min,e);
  }
  return {N,L,min,old,now,legal,falsepos};
}
const rows=[];
for(let N=8;N<=2000;N+=2)rows.push(audit(N));
console.log(Object.fromEntries(["old","now","legal","falsepos"].map(
  k=>[k,rows.reduce((s,r)=>s+r[k],0)])));
console.log(rows.filter(r=>!r.now),rows.reduce((a,b)=>a.min>b.min?a:b));
console.log([100,1000,10000,100000,1000000].map(audit));
```

## 6. Independent existence attempt and next goal (.8.4.5, OPEN)
The straightforward continuous-average route cannot certify min E<1: for integer L>=1 the parity term alone has integral exactly L over [0,L], since sin(pi L)=0. Other penalties are nonnegative; with odd primes present their integrals are positive. Thus average E>=1. Full-period mean also >=1; no proof of finite minimum follows. Neither the new fixed-gap rounding nor the numerical certificates overcome the need to control the actual short window rather than an enormous CRT period.

Next: study lower-tail/sublevel geometry, using the explicit parity band and the sparse additive spectrum. Attempt an independent lower bound for the measure of {x in [0,L]: E(x)<1} (equivalently the integral of (1-E)_+); do not assume a legal sample or use the full-period measure as a finite-window bound. Compare with earlier low-order joint-marginal countermodels and curvature obstruction before further effort. If the bound simply restates the support problem, record this and return to R.2.5.8. No universal nonemptiness proof or novelty claim.
