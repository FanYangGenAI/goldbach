# R.2.5.7.3.5.5.5 — CRT minimum identity and finite-prefix optimization audit

Date: 2026-12-02. Root R. Parent R.2.5.7.3.5.5.
Decision: full-period minimum theorem PROVED; forcing each prefix oscillator to attain its own minimum is NO-GO as a universal finite-window certificate. Actual finite-window minimum remains OPEN.

## 1. Definitions and exact full-period minimum (.5.5.5.1, PROVED)

Use POLES and CURV with fixed delta=1/4. Let N=2M, z=floor(sqrt(N)), L=M-z-1, and Q=prod_{r<=z}r over primes. Define T_r(d)=(pi/(4r))²[csc²(pi(M-d-1/4)/r)+csc²(pi(M+d+1/4)/r)], T(d)=sum_r T_r(d), and t_r(M)=min_{d=0,...,r-1}T_r(d).

All minima here are over INTEGER samples, not the real line. Every integer d has T(d)>=sum_r t_r. Choose an arbitrary minimizing residue for each r. CRT gives one simultaneous solution modulo Q. Therefore

\[
\min_{d\in[0,Q-1]\cap\mathbb Z} T(d)=\sum_{r\le z}t_r(M).
\]

More generally the identity holds for every finite set of distinct primes. This is a separability identity on the product of residue spaces, not a statement about the physical interval [0,L].

## 2. Uniform bound below one at delta=1/4 (.5.5.5.2, PROVED)

For r=2, the parity-allowed residue has T_2=(pi²/32)(4-2sqrt(2)). Thus t_2<=this value. For r=3 when M=0 mod3 choose d=1, yielding (pi²/72)(8-4sqrt(3)); otherwise choose d=0, yielding (pi²/144)(10-4sqrt(3)). Both are <=the latter value.

For an odd prime r>=5, the two poles ±M on the real circle of circumference r divide it into arcs, one with length at least r/2. If the poles coincide, regard the complementary arc as the whole circle. A midpoint of a longest arc is either 0 or r/2 modulo r. Its circular distance to both poles is at least r/4. Choose the shifted sample x=d+1/4 within distance 1/4 of that midpoint: d=0 or d=(r-1)/2 respectively. Each pole is at circular distance at least r/4-1/4>=r/5 from x. Circular distances are at most r/2, so both sine squares in the denominator are at least sin²(pi/5). This gives
\[
t_r(M)\le\frac{\pi^2}{8r^2\sin^2(\pi/5)}.
\]
The sum over primes r>=5 is bounded by the sum over integers n>1 coprime to 6, namely pi²/9-1 by the absolutely convergent zeta(2) Euler product. Therefore
\[
\min_{0\le d<Q,\ d\in\mathbb Z}T(d)
\le
\frac{\pi^2}{32}(4-2\sqrt2)
+\frac{\pi^2}{144}(10-4\sqrt3)
+\frac{\pi^2}{5-\sqrt5}\left(\frac{\pi^2}{9}-1\right)
<0.917.
\]
Here sin²(pi/5)=(5-sqrt(5))/8. The exact radical expression is approximately .9169059851; the strict decimal bound follows, for example, using pi<3.141593 and sqrt(2)>1.4142135, sqrt(3)>1.7320508, sqrt(5)<2.236068. The same bound applies to any finite subset of primes by omitting missing nonnegative terms. For r=3 the stated upper bound is larger than the coincident-pole choice.

Thus the minimum over a full CRT period remains bounded below one, even though the mean diverges at fixed shift (POLES). This follows independently of prime-pair existence. It is another proof of full-period nonemptiness, already known by CRT; the physical interval can be much shorter than Q. No claim of a finite-window theorem or of literature novelty.

## 3. Forcing simultaneous prefix minima: counterexample (.5.5.5.3, REFUTED for the stated policy)

Define the policy: choose the maximal initial segment of sieving primes whose product Q0<=L+1, choose each oscillator's minimizing residue, and retain only their simultaneous CRT progression. Search all its members in [0,L] for T<1. This is an intentionally restrictive test of whether locally optimal residues can be transferred to the physical window. It is not the only possible low-curvature selection policy.

Exact counterexample N=100, M=50, z=10, L=39, Q0=30 (r=2,3,5). The minimizing residues are uniquely d=1 mod2, d=0 mod3, d=2 mod5. At r=2 and r=3 the other residues are forbidden and contribute a term >1, whereas the indicated residues have local value <1. At r=5 the poles coincide at 0 mod5 and the unique shifted integer sample closest to 5/2 is d+1/4=9/4, d=2. The CRT solution is d=27 mod30, so 27 is the only retained physical candidate. It fails r=7 because M+d=77. On the other hand d=3 gives 47+53 and T approximately .665729<1. The policy thus fails even on an input where actual curvature witnesses exist. This is an exact arithmetic failure of the policy, not a counterexample to Goldbach or to the full-period theorem.

## 4. Exploratory finite audit (.5.5.5.4, EXPERIMENT)

Scan all even N=8,...,20000 (9997 cases), delta fixed at 1/4. Select the maximal prefix with Q0<=L+1. For each local period use the first minimizing residue as returned by double-precision evaluation, then construct the CRT residue by exact integer arithmetic. Scan every member of the resulting progression inside [0,L]. If no witness is found, also scan the complete physical interval to compare minima. No tuning using the final prime pairs. Floating-point comparisons are not interval-certified; the N=100 obstruction above is independent of numerical comparisons.

| Largest prefix prime | Inputs | Policy passes |
|---:|---:|---:|
| 2 | 6 | 6 |
| 3 | 28 | 28 |
| 5 | 193 | 187 |
| 7 | 2147 | 1943 |
| 11 | 7623 | 3662 |
| Total | 9997 | 5826 |

4171 inputs fail the policy. Selected examples:

| N | Q0 | prefix optimum sum | min T restricted to progression | min T in physical window if scanned |
|---:|---:|---:|---:|---:|
| 100 | 30 | .622466 | 1.651851 | .665729 |
| 1000 | 210 | .649345 | .920306 | not scanned |
| 10000 | 2310 | .675666 | 3.002224 | .762109 |
| 100000 | 30030 | .673992 | 1.780026 | .790746 |
| 1000000 | 30030 | .667244 | 1.193770 | .756134 |

Reproduction (JavaScript; executed audit, shortened logging):
```js
const P=[];
for(let r=2;r<=1000;r++)
  if(P.every(p=>p*p>r||r%p!==0))P.push(r);
function audit(N){
  let M=N/2,L=M-Math.floor(Math.sqrt(N))-1,
    ps=P.filter(r=>r*r<=N),Q=1,b=0,last=0,pre=0;
  const vals=ps.map(r=>Float64Array.from({length:r},(_,d)=>{
    const a=Math.PI*((M-d)%r-.25)/r,c=Math.PI*((M+d)%r+.25)/r;
    return (Math.PI/(4*r))**2*(1/Math.sin(a)**2+1/Math.sin(c)**2);
  }));
  for(let i=0;i<ps.length;i++){
    const r=ps[i];if(Q*r>L+1)break;
    const v=vals[i],j=v.indexOf(Math.min(...v));
    let k=0;while((b+k*Q)%r!==j)k++;
    b+=k*Q;Q*=r;last=r;pre+=v[j];
  }
  const score=d=>ps.reduce((s,r,i)=>s+vals[i][d%r],0);
  let min=Infinity,at=-1,visits=0;
  for(let d=b;d<=L;d+=Q){
    const s=score(d);if(s<min){min=s;at=d}visits++;
  }
  let actual=null;
  if(min>=1){
    actual=Infinity;
    for(let d=0;d<=L;d++)actual=Math.min(actual,score(d));
  }
  return {N,L,Q,b,last,pre,min,at,visits,actual};
}
let stats={};
for(let N=8;N<=20000;N+=2){
  const o=audit(N),t=stats[o.last]??={n:0,pass:0};
  t.n++;if(o.min<1)t.pass++;
}
console.log(stats,[100,1000,10000,100000,1000000].map(audit));
```

## 5. Next objective and return rule (.5.5.5.5, OPEN)

Do not require every local contribution to attain its own minimum. The exact CRT minimum identity gives a useful background reference, but the relevant object is the finite-window excess over that reference:
\[
E_M(d)=\sum_{r\le z}(T_r(d)-t_r(M))\ge0.
\]
A sufficient finite-window target is min E_M(d)<1-sum t_r(M); the proven bound supplies a uniform sufficient budget 0.083. This is an algebraic reformulation, not a new estimate. The constant 0.083 is conservative, not a necessary margin.

Assess whether allowing a budget of small deviations across prefix residues yields an independently provable selection mechanism without assuming that the central tail multiplicity vanishes. If it reduces only to the original CRT finite-window coverage or the previous PP/SS obstruction, park the direct curvature selection branch and return to R.2.5.7.3 to reassess the parallel local-energy/other smooth methods. Preserve prior counterexamples. No proof of a universal minimum bound on [0,L].
