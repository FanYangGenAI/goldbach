# Collision criterion: exact stage audit and symmetry refinement

Date: 2026-11-29. Follow-up to PARSEVAL_SURVIVAL_CRITERION.md.

## 1. Symmetry refinement (proved)

Let x_b=X_b/W and rho=nu*sum_b x_b^2. For an odd prime r with r not dividing M, nu=2 and B={M,-M} contains no zero. Since H is even, x_b=x_{-b}. Put z=x_0 and t_b=2x_b for b=1,...,(r-1)/2. Then

rho=2 z^2+sum_b t_b^2, with z+sum_b t_b=1.

If z>0 the oscillator cannot annihilate the support, because residue zero is allowed. If z=0, rho=sum t_b^2<=1, with equality iff exactly one paired residue class has positive mass. Consequently, for z=0, strict rho<1 is equivalent to having at least two occupied paired residue classes. At equality, annihilation occurs iff the unique occupied pair is the forbidden pair. This shows precisely what the energy criterion does and does not add: it measures concentration, not the identity of the concentrated class.

For nu=1 the general collision criterion is strict iff the support occupies at least two residue classes; for odd r dividing M, any nonzero occupied residue is paired with its negative, and guarantees survival. For r=2 the symmetry does not pair distinct residues.

Annihilation always forces the exact forbidden-class distribution, not merely a large energy. The next challenge is to prove that concentration on precisely the forbidden class(es) cannot arise from the previous sieve on a sufficiently long finite interval. Symmetry alone does not prove this.

## 2. Experiment definition

For each even N in [8,20000] with composite M=N/2, use L=M-floor(sqrt(N))-1. Keep nonnegative distances d in [0,L], representing the full symmetric interval. Start with all distances and add every prime r<=sqrt(N) in ascending order. The integer-scaled triangular weight is L+1-|d|. For d>0 add both d and -d to residue buckets; for d=0 add it once. Before applying each next mask, compute exact integer comparison nu*sum X_b^2 < W^2. Then apply the mask and record survival. All bucket weights and W fit exactly into JS safe integers for this exhaustive range; squares and comparisons use BigInt.

Results: 8,770 nonterminal inputs; 214,314 stage tests; 214,313 pass strict criterion; one equality, no strict exceedance; zero empty final supports. Largest rho among strict passes: 0.6875 at N=16, r=3.

The exception is N=28, M=14, L=8, r=5. Before r=5 the sole nonnegative distance is d=3. The symmetric integer-scaled bucket vector is (0,0,6,6,0), W=12. Thus nu*sum X_b^2=W^2=144 exactly. The forbidden pair is {1,4}, whereas the occupied pair is {2,3}; the surviving distance gives 11+17=28. This is a counterexample to universal strictness, not Goldbach or the conditional survival lemma.

Separate floating-point normalized bucket calculations for representative N (all prime stages, exact integer candidate filtering):

| N | stages | maximum rho | final-stage rho |
|---:|---:|---:|---:|
| 100 | 4 | 0.6666687500 | 0.3239883402 |
| 300 | 7 | 0.5000000016 | 0.1645651105 |
| 1000 | 11 | 0.6666666667 | 0.0963392193 |
| 10000 | 25 | 0.6666666667 | 0.0275461090 |
| 100000 | 65 | 0.6666666667 | 0.0077051497 |
| 1000000 | 168 | 0.6666666667 | 0.0021804069 |

No assertion of exhaustive testing above 20000 or of uniform asymptotic bounds.

## 3. Reproduction: exact small-range audit (JavaScript)

```js
const P=new Uint8Array(20001);
P.fill(1,2);
for(let r=2;r*r<P.length;r++) if(P[r])
  for(let j=r*r;j<P.length;j+=r) P[j]=0;
let tested=0,total=0,passed=0,empty=0,fail=[],maxOther=null;
for(let N=8;N<=20000;N+=2){
  const M=N/2;
  if(P[M]) continue;
  const L=M-Math.floor(Math.sqrt(N))-1;
  if(L<0) continue;
  tested++;
  let ds=Array.from({length:L+1},(_,i)=>i);
  for(let r=2;r*r<=N;r++) if(P[r]){
    const b=M%r,c=(r-b)%r,nu=b===c?1:2;
    const X=new Float64Array(r),next=[];
    let W=0;
    for(const d of ds){
      const w=L+1-d,i=d%r;
      X[i]+=w; W+=w;
      if(d){X[(r-i)%r]+=w;W+=w;}
      if(i!==b&&i!==c) next.push(d);
    }
    let lhs=0n;
    for(const x of X) lhs+=BigInt(x)**2n;
    lhs*=BigInt(nu);
    const rhs=BigInt(W)**2n;
    total++;
    const rho=W?Number(lhs)/Number(rhs):null;
    if(lhs>=rhs) fail.push({N,L,r,nu,b,c,W,X:Array.from(X),ds,next,
      lhs:String(lhs),rhs:String(rhs)});
    else {
      passed++;
      if(!maxOther||rho>maxOther.rho) maxOther={N,r,rho};
    }
    ds=next;
  }
  if(!ds.length) empty++;
}
console.log({tested,total,passed,empty,fail,maxOther});
```

## 4. Decision

Do not conjecture the strict energy condition holds universally without exceptions: N=28 disproves it on the specified full pure-mask interval. The sample suggests a large margin beyond very small inputs, but does not establish that margin for arbitrary N. A viable proof must supply independent control of the residue distribution before each layer, or exploit the exact forbidden-class fingerprint, rather than simply assuming the observed energy gap persists.
