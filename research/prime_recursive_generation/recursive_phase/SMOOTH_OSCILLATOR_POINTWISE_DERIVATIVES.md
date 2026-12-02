# R.2.5.7.3.5 — Pointwise derivatives, strict log-concavity and displaced curvature

Date: 2026-12-02. Parent R.2.5.7.3. Root R (strong Goldbach).
Decision: exact derivative classification is proved, but is not an independent nonemptiness argument. GO for feasibility analysis of the displaced log-curvature certificate.

## 1. Model and scope

Let N=2M be even, z=floor(sqrt(N)), L=M-z-1>=0, and T be the nonempty set of primes <=z. Define h_r(x)=cos(2πx/r)-cos(2πM/r) and F(x)=prod_{r in T} h_r(x)^2/4. The integer zero set is identical to the original pure masks. In [0,L], both endpoints exceed z. Every real zero is an integer. A positive integer sample in [0,L] gives a prime pair. The stronger interior formulation and small-input caveats are unchanged.

## 2. Exact pointwise derivatives (.5.1, PROVED)

At every nonzero point, write b_r=h'_r/h_r. Then

\[
F'/F=2\sum_r b_r,\quad
F''/F=4(\sum_r b_r)^2+2\sum_r(h_r''/h_r-b_r^2).
\]

Here h'_r=-(2π/r)sin(2πx/r), h''_r=-(2π/r)^2 cos(2πx/r). Do not divide by h_r at zeros. Since F>=0 globally, F'=0 and F''>=0 at every zero.

At an allowed integer d, let Q=prod r and ζ_r=exp(2πi/r). Define

\[
t_r=\frac{\zeta_r^d-\zeta_r^{-d}}{r(\zeta_r^d+\zeta_r^{-d}-\zeta_r^M-\zeta_r^{-M})}.
\]

All denominators are nonzero at an allowed integer. The log derivative F'/F=4πi sum t_r; hence its vanishing is equivalent to sum t_r=0. All t_r lie in Q(ζ_Q). For an odd r, use CRT to choose a unit a modulo Q with a=-1 mod r and a=1 mod every other prime in T. The cyclotomic field automorphism ζ_Q -> ζ_Q^a conjugates t_r, which changes its sign, and fixes every other t_s. Subtract the transformed zero-sum identity from the original to obtain 2t_r=0. Thus every t_r=0 separately. At r=2, the numerator is always zero on integer d. At odd r, t_r=0 iff r|d, since r does not divide 2.

Therefore, conditional on F(d)>0,

\[
F'(d)=0\iff d\equiv0\pmod{\prod_{r\in T,\ r>2}r}.
\]

An empty product is 1. Combining this with zero-point derivative behavior, the set B={d:F'(d)!=0} equals the allowed set A minus its intersection with the multiples of this odd primorial. This is an exact cancellation classification, not an independent construction of an allowed d.

## 3. Strict log-concavity (.5.2, PROVED)

Use the original smooth sine-product expression. Away from zeros,

\[
(\log F)''(x)=-2\pi^2\sum_{r\in T}\frac{\csc^2(\pi(M-x)/r)+\csc^2(\pi(M+x)/r)}{r^2}<0.
\]

Between any consecutive real zeros, log F is strictly concave and tends to -infinity at both ends, giving a unique maximum. At any nonzero stationary point, F''/F=(log F)''<0. Consequently for integer samples in [0,L], with C={d:F''(d)<0},

 A=B union C.

This identity uses strict log-concavity, not a numerical observation. It shows the combined pointwise derivative test is exactly equivalent to the original positivity test. The single-derivative tests are sufficient but need not cover all allowed points. Log-concavity between zeros alone cannot prove a gap of length >1 (sin²(πx) is a counterexample).

At an integer zero, F has order 2m, where m is the total number of divisible endpoints M±d counted across all r in T (each endpoint contributes one sine zero). Thus F''>0 iff m=1, else F''=0. The zero multiplicity is exact.

## 4. Displaced log-curvature certificate (.5.3, PROVED)

For integer d and fixed 0<δ<1, define

\[
T_\delta(d)=-\frac{\delta^2}{2}(\log F)''(d+\delta)
=\sum_{r\in T}\frac{\pi^2\delta^2}{r^2}
[\csc^2(\pi(M-d-\delta)/r)+\csc^2(\pi(M+d+\delta)/r)].
\]

This is well-defined: no real noninteger is a zero. All contributions are positive. If F(d)=0, at least one divisible endpoint gives a term (πδ/r)^2/sin²(πδ/r)>=1, by |sin t|<=|t|. In fact it is strictly >1. Thus T_delta(d)<1 certifies F(d)>0; the special δ=1/4 yields T=-(log F)''(d+1/4)/32. This is an additive positive statistic, not a tiny product, and requires no prior prime-pair selection to evaluate. However existence of a point below the threshold still needs proof. It is not an independent uniform estimate yet.

As δ->0 at fixed d and N, T_delta(d) tends to the count m of divisible endpoints: bad terms tend to 1, good terms to 0. Shrinking δ until the test succeeds on a known legal point is not a nonemptiness proof. The quarter-shift experiment is a fixed-parameter feasibility check only.

## 5. Numerical audit (.5.4, EXPERIMENT)

All even N=8,10,...,2000 (997 inputs), including prime midpoints, and selected N=10000,100000. Integer support and stationary classification use exact modular arithmetic; numerical slope and curvature values use double precision and no interval certification. For the displaced test, only parity-allowed integers are scanned, a deterministic prefilter by r=2.

| Statistic across 997 inputs | Count |
|---|---:|
| Candidate positions | 471151 |
| A (positive support, exact modular calculation) | 24029 |
| B (nonzero derivative, exact theorem classification) | 23858 |
| C (negative second derivative, numerical) | 19611 |
| B union C | 24029 |
| Legal stationary positions | 171 |
| Illegal positions with positive second derivative, exact multiplicity | 59623 |
| Illegal positions with zero second derivative, exact multiplicity | 387499 |
| δ=1/4 certificates | 16376 |
| δ=1/8 certificates | 24029 |

The six N without a B witness: 8,10,14,16,20,22. Every N has a numerical C witness. Every N has a numerical displaced-curvature witness for both δ values. For δ=1/4, the worst per-N minimum in the sweep is .8947674882 at N=1382, d=510. At N=10000 and 100000 the minima are .7621088308 and .7907460288. For δ=1/8 the worst minimum is .2021077058 at N=1052. No false positives in floating-point experiments. These are not universal bounds or certified numerical proofs.

Reproduction (JavaScript; executed audit consolidated here):
```js
const ps=[];
for(let r=2;r<=316;r++)
  if(ps.every(p=>p*p>r||r%p!==0))ps.push(r);
function audit(N,delta=.25){
  const M=N/2,L=M-Math.floor(Math.sqrt(N))-1,
    P=ps.filter(r=>r*r<=N);
  let A=0,B=0,C=0,union=0,stat=0,zeroCurvPositive=0,zeroCurvZero=0;
  let min=Infinity,at=-1,pass=0,falsepass=0;
  for(let d=0;d<=L;d++){
    const bad=P.filter(r=>(M-d)%r===0||(M+d)%r===0);
    const ok=bad.length===0;
    if(!ok){
      if(bad.length===1&&(2*M)%bad[0]!==0)zeroCurvPositive++;
      else zeroCurvZero++;
    }else{
      A++;
      const stationary=P.every(r=>r===2||d%r===0);
      let s=0,curv=0;
      for(let r of P){
        const a=Math.PI*((M-d)%r)/r,b=Math.PI*((M+d)%r)/r;
        s+=2*(Math.cos(b)/Math.sin(b)-Math.cos(a)/Math.sin(a))/r;
        curv+=2*(1/Math.sin(a)**2+1/Math.sin(b)**2)/(r*r);
      }
      if(stationary)stat++;else B++;
      if(s*s-curv<0)C++;
      if(!stationary||s*s-curv<0)union++;
    }
    if((M-d)%2===0)continue;
    let t=0;
    for(let r of P){
      const a=Math.PI*((M-d)%r-delta)/r,b=Math.PI*((M+d)%r+delta)/r;
      t+=(delta*Math.PI/r)**2*(1/Math.sin(a)**2+1/Math.sin(b)**2);
    }
    if(t<1){pass++;if(!ok)falsepass++}
    if(t<min){min=t;at=d}
  }
  return {N,Cand:L+1,A,B,C,union,stat,zeroCurvPositive,
    zeroCurvZero,delta,min,at,pass,falsepass};
}
for(const delta of [.25,.125]){
  const rows=[];
  for(let N=8;N<=2000;N+=2)rows.push(audit(N,delta));
  const keys=['Cand','A','B','C','union','stat','zeroCurvPositive',
    'zeroCurvZero','pass','falsepass'];
  console.log({delta,totals:Object.fromEntries(keys.map(k=>[k,rows.reduce((s,r)=>s+r[k],0)])),
    worst:rows.reduce((a,b)=>a.min>b.min?a:b),
    fail:rows.filter(r=>r.min>=1),noneB:rows.filter(r=>!r.B).map(r=>r.N),
    noneC:rows.filter(r=>!r.C).map(r=>r.N),
    selected:[10000,100000].map(n=>audit(n,delta))});
}
```

## 6. Decision and next objective (.5.5, OPEN)

The pointwise derivative identity and strict log-concavity are proved; neither guarantees a surviving integer independently. The displaced-curvature statistic is a useful new additive positive quantity. Next, attempt a uniform upper bound on its minimum over the actual parity-allowed physical integer interval for a fixed shift, or a noncircular choice of shift. A full-period minimum or expectation is insufficient, and selecting d using already-known legal support is circular. Compare against earlier energy and sieve obstacles; if no independent bound is found, return to .7.3, preserving .7.3.4 as an open parallel option. No universal Goldbach proof, no literature novelty claim.

References: SMOOTH_TRIGONOMETRIC_OSCILLATORS.md; SMOOTH_OSCILLATOR_DERIVATIVE_ENERGY.md; standard cyclotomic automorphism and CRT identities proved/applied above.
