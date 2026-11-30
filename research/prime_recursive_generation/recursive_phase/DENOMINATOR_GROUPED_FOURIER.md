# R.2.5.6 — Denominator-grouped Fourier cancellation

Date: 2026-11-29. Parent R.2.5. Root R. Decision: NO-GO for low-denominator control alone; return to R.2. Full signed tail remains open.

## Objective and success criterion
Retain frequency labels rather than the unordered spectrum in ORBIT. Group exact Fourier modes by reduced denominator, and test whether the remaining signed tail admits an independent lower bound sufficient for physical-window positivity. No assumption of Goldbach.

## 1. Exact grouping (proved)
Let N=2M, z=floor(sqrt(N)), X=M-z>0, Q=product of primes <=z. Write B_p={±M mod p}, nu_p=|B_p|, v_p=1-nu_p/p, V=product v_p. Define h_p(d)=G_p(d)/v_p-1=(nu_p-p*1_{d mod p in B_p})/(p-nu_p). This is mean zero on Z/pZ and has exactly the nonzero local Fourier modes (some coefficients may vanish). For squarefree q|Q let H_q(d)=product_{p|q}h_p(d), H_1=1. CRT identifies the Fourier support of H_q with frequencies of exact reduced denominator q, because each local index is nonzero and primes are distinct. Hence C/V=sum_{q|Q} T_q, T_q=sum_{0<=d<X} H_q(d), C=sum F_M(d). T_1=X. This is an exact finite identity, not a new existence theorem.

## 2. Uniform small-denominator bound (proved)
For q>1 expand H_q over e|q by selecting the indicator term for primes dividing e and the constant term for the others. The count of d satisfying all selected indicators equals X*nu(e)/e+R_e, where nu(e)=product_{p|e}nu_p and |R_e|<=nu(e) by CRT and interval counting. For e=1 the error is zero. The main terms cancel since each h_p has mean zero. The triangle inequality gives
|T_q| <= product_{p|q} [nu_p*(p+1)/(p-nu_p)] <= 8^omega(q).
The last bound follows directly for p=2,3 and for p>=5. For squarefree q, 8^omega(q)=tau_8(q), the number of ordered 8-factor decompositions. Summing over q<=D gives O(D(1+log D)^7), since the last factor has at most D/(product of the first seven) choices and each harmonic sum is <=1+log D. Constants independent of M,z. Thus for D=floor(sqrt(N)), the entire low-denominator contribution L_D=X+O(sqrt(N)(1+log N)^7)=X+o(X). More generally D=N^(1-epsilon) for fixed epsilon>0 works. This controls a signed group of frequencies, not a cutoff on their numerical magnitude: large denominators can be very close to zero.

The unresolved target is the remaining tail U_D=sum_{q|Q,q>D}T_q. A bound U_D>=-(1-eta)X for fixed eta>0 would suffice for sufficiently large N. The above theorem supplies no such bound. A hypothetical empty physical window necessarily has U_D=-X+o(X). This is a necessary condition, not a contradiction. The identity is a centered inclusion-exclusion expansion; the bound uses only CRT remainders and does not evade sieve parity.

## 3. Exact sign counterexamples and exploratory audit
At D=z, N=68, X=26, primes 2,3,5,7, V=1/14, C=1, L_D=379/15, U_D=-169/15. At N=58, X=22, same primes and V, C=3, L_D=361/15, U_D=269/15. These rational values can be checked by summing h_p products for q=1,2,3,5,6,7. Thus neither universal nonnegative nor universal nonpositive signed tail holds even on the actual physical interval. These examples do not refute an asymptotic lower bound with a fixed positive margin.

Exploratory floating-point audit of every even N=28..2000 (987 inputs), D=z: 138 negative tails, 848 positive, 1 numerically zero (tolerance 1e-7). Minimum U_D/X=-0.43333333333333335 at N=68, maximum 0.815151515151515 at N=58. These extrema are finite observations only. Reproduction (JavaScript, executed):
```js
let examples=[],stats={n:0,negative:0,positive:0,min:Infinity,max:-Infinity};
for(let N=28;N<=2000;N+=2){
 let M=N/2,z=Math.floor(Math.sqrt(N)),X=M-z,ps=[];
 for(let p=2;p<=z;p++)if(!ps.some(q=>p%q===0))ps.push(p);
 let V=ps.reduce((v,p)=>v*(1-(N%p===0?1:2)/p),1),ds=[[]];
 for(let p of ps)for(let a of ds.slice()){let b=[...a,p];if(b.reduce((x,y)=>x*y,1)<=z)ds.push(b)}
 let low=0,C=0;
 for(let d=0;d<X;d++){
  let h=ps.map(p=>{let nu=N%p===0?1:2;return (nu-p*Number((M-d)%p===0||(M+d)%p===0))/(p-nu)});
  if(h.every(v=>v!==-1))C++;
  for(let a of ds)low+=a.reduce((v,p)=>v*h[ps.indexOf(p)],1);
 }
 let t=C/V-low,ratio=t/X;stats.n++;
 if(t<-1e-7)stats.negative++;if(t>1e-7)stats.positive++;
 if(ratio<stats.min){stats.min=ratio;examples[0]={N,X,C,V,low,t,ratio}}
 if(ratio>stats.max){stats.max=ratio;examples[1]={N,X,C,V,low,t,ratio}}
}
console.log({stats,examples});
```

## 4. Return decision
The low-denominator block is rigorously asymptotic to the zero mode after normalization, but the uncontrolled large-denominator block contains the entire remaining difficulty. No independent signed-tail estimate obtained. Park this particular method and R.2.5 after its previous audits; return to R.2. Evaluate whether any genuinely different prime-sensitive mechanism exists at that level; otherwise return to root and audit independent historical directions (e.g. two-point correlations or additive structure). Do not claim all Fourier methods impossible, or that Goldbach has been proved. No novelty claim.
