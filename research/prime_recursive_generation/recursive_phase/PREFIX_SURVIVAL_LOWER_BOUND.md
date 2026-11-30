# R.2.5.4.4.4.1 — Prefix survival lower bound: CRT and classical sieve audit

Date: 2026-11-29. Status: partial results; target cube-root cutoff OPEN. Parent R.2.5.4.4.4. Root R: strong Goldbach.

## Objective and scope

For even N=2M let X=M-floor(sqrt(N))>0 and I={0,...,X-1}. Write C(N,z) for the number of d in I surviving all prime masks r<=z, with nu_r=1 if r divides N and 2 otherwise. The parent requires a uniform lower bound for C(N,N^(1/3)) sufficient to exceed the independent tail budget, not merely survival at a smaller cutoff. We use the same unordered candidate domain as TAIL.

## 1. Complete-period bound (proved; R.2.5.4.4.4.1.1)

Put Q(z)=prod_{r<=z}r and A(z)=prod_{r<=z}(r-nu_r). By CRT each Q consecutive integers contains exactly A allowed positions. For every interval of X consecutive integers,

\[
\lfloor X/Q\rfloor A\le C(N,z)\le \lfloor X/Q\rfloor A+\min(A,X\bmod Q).
\]

This is independent of the position of the interval. It does not guarantee survival once Q>X. By the prime number theorem log Q(z)~z; at z=N^(1/3), Q grows exponentially in N^(1/3), so Q>X for all sufficiently large N. Even the weaker full-period discrepancy bound |C-XV|<=A (V=A/Q) does not provide a positive lower bound there.

## 2. Exact CRT remainder decomposition

For squarefree m composed of primes <=z, define nu(m)=prod_{r|m}nu_r and A_m=#{d in I : m divides (M-d)(M+d)}. CRT yields

\[
A_m=X\nu(m)/m+R_m,\qquad |R_m|\le \nu(m)\le 2^{\omega(m)}=\tau(m).
\]

Each residue class contributes its floor/ceiling error, independently of N. Inclusion-exclusion is exact:

\[
C(N,z)=X V_N(z)+\sum_{m|Q(z)}\mu(m)R_m,\quad V_N(z)=\prod_{r\le z}(1-\nu_r/r).
\]

The absolute remainder estimate over all divisors gives |C-XV|<=prod(1+nu_r)-1, too large at cube-root scale. For truncated moduli m<=D, the sum of absolute remainders is O(D log(2D)), by sum_{m<=D}tau(m)<=D sum_{a<=D}1/a. This bound is uniform in N. It is precisely the standard two-dimensional sieve setup; truncation requires a legitimate lower sieve weight, not simply dropping terms of the exact sum.

## 3. Classical lower sieve (R.2.5.4.4.4.1.2)

Reference: Kevin Ford, Sieve Methods lecture notes, Spring 2023, section 3.1, p.37, Definition 2 and Table 1, https://ford126.web.illinois.edu/sieve2023.pdf (page 37 inspected). The known sufficient dimension-2 sifting exponent is about 4.2665, an upper bound on the optimal threshold, not a theorem ruling out all smaller thresholds. See also DHR parameters in https://doi.org/10.1016/j.jnt.2017.08.011.

For g(r)=nu_r/r the dimension-2 sieve product condition holds uniformly in N: for r>=3, (1-g(r))^-1 <= (1-2/r)^-1=(1-1/r)^-2(1-1/(r-1)^2)^-1; r=2 contributes a fixed factor. Mertens' theorem and convergence of the product of the correction factors yield the required bound. Also V_N(z)>=c/(log z)^2 uniformly, by the same product comparison.

Apply the dimension-2 lower sieve with any fixed exponent u>4.2665 (for example u=4.5), giving C(N,z)>=c_u X V_N(z)-sum_{m<=z^u}|R_m| with c_u>0 uniform under the uniform dimension condition. With z=N^(1/5), z^u=N^0.9 for u=4.5. Hence

\[
C(N,N^{1/5})\gg N/(\log N)^2
\]

for all sufficiently large even N, unconditionally, with unspecified positive absolute constant. More generally the argument applies at fixed exponent alpha<1/4.2665 approximately 0.23438 by taking u>4.2665 with alpha*u<1. The result is an application of existing sieve theory, not a novel sieve theorem.

At z=N^(1/3), this standard approach needs remainder control up to D=z^u, about N^1.4222 or larger. Our elementary remainder control only guarantees a negligible error at D=N/(log N)^A for fixed A>3, which gives log D/log z ->3, outside the cited positive lower-bound regime. This is a limitation of this proof, not a proof that the cube-root lower bound is false or impossible by all other methods. Earlier cutoff N^(1/5) does not preserve the semiprime-only tail argument in TAIL: newly deleted numbers can have three or more factors.

## 4. Exact numerical audit

The following C values use exact integer least-prime-factor comparisons, independently of the background. V and ratios are floating point. z=floor(cube root N), same as the first-tail-prime convention.

| N | X | z | C | X V | C/(X V) | log10 Q | last r with Q(r)<=X |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 10000 | 4900 | 21 | 256 | 255.0607287449 | 1.00368254 | 6.98676 | 11 |
| 100000 | 49684 | 46 | 1771 | 1764.4935292206 | 1.00368744 | 16.11670 | 13 |
| 1000000 | 499000 | 100 | 12808 | 12740.1490076382 | 1.00532576 | 36.36278 | 13 |
| 10000000 | 4996838 | 215 | 95116 | 94121.9573978624 | 1.01056122 | 84.21637 | 17 |

Exhaustive N=8,10,...,20000 excluding prime midpoints: 8770 cases. Minimum ratio 2/3 at N=28 (C=1, XV=1.5); maximum 1.2 at N=18 (C=3, XV=2.5). Four powers of ten are illustrative, not evidence of a universal lower ratio or of a new asymptotic. In particular neither closeness nor C>=XV is universal (N=28 disproves the latter).

Reproduction (JavaScript; actual executed audit):
```js
const maxN=10000000, spf=new Int32Array(maxN+1), ps=[];
for(let i=2;i<=maxN;i++){
  if(!spf[i]){spf[i]=i;ps.push(i)}
  for(let j=0;j<ps.length;j++){
    const p=ps[j],v=i*p;if(v>maxN||p>spf[i])break;spf[v]=p;
  }
}
function audit(N){
  const M=N/2,X=M-Math.floor(Math.sqrt(N)),
    z=Math.floor(Math.cbrt(N)+1e-9);
  let V=1,logQ=0,earlyV=1,Q=1,early=0;
  for(const p of ps){
    if(p>z)break;const nu=N%p===0?1:2;
    V*=1-nu/p;logQ+=Math.log10(p);
    if(Q*p<=X){Q*=p;early=p;earlyV*=1-nu/p}
  }
  let C=0;
  for(let d=0;d<X;d++)if(Math.min(spf[M-d],spf[M+d])>z)C++;
  return {N,X,z,C,background:X*V,ratio:C/(X*V),logQ,early,Q,
    earlyBound:Math.round(Q*earlyV)*Math.floor(X/Q)};
}
const cases=[10000,100000,1000000,10000000].map(audit);
let min=null,max=null,count=0;
for(let N=8;N<=20000;N+=2){
  if(spf[N/2]===N/2)continue;const a=audit(N);count++;
  if(!min||a.ratio<min.ratio)min=a;if(!max||a.ratio>max.ratio)max=a;
}
console.log({cases,count,min,max});
```

## 5. Return decision

The required cube-root lower bound has NOT been proved. The full-period argument and standard dimension-2 lower sieve with elementary remainder bounds are exhausted for this target. Register the two precise partial results and the finite audit as child nodes; return focus to R.2.5.4.4.4 to evaluate the next sibling (.2: tail upper bound) or a compatible change of cutoff. Do not substitute the N^(1/5) result into the existing semiprime tail lemma. Reopen .1 when an independent stronger finite-interval remainder estimate or a lower sieve exploiting additional arithmetic structure is available. No claim of a new parity-breaking result.
