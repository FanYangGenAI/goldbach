# R.2.5.8.5.3.7.6 — Terminal factor structure and narrow-band redundancy

Date: 2026-12-02. Branch gb/smooth-exponential-oscillators. Baseline b2262c4 (v1.37).
Status: exact terminal deletion law, prime-square shell redundancy, narrow-band deterministic budget and density-one redundancy PROVED (restricted); finite integer audits EXPERIMENT; full-cutoff nonemptiness OPEN. No novelty or Goldbach proof claim.

## 1. Exact terminal deletion law (.6.1, PROVED)

Use N=2M>=8, z=floor(sqrt N), L=M-z-1 and T=N-z-1. Work with unordered endpoint pairs (M-d,M+d), 0<=d<=L. Let S_{<r} be the actual prefix survivors, Delta_r the number newly deleted at prime r<=z. Assume r>sqrt(M), r>=3. Every surviving endpoint is >z and has no prime factor <r. If an endpoint is divisible by r, it is composite, hence at least r²>M. It is therefore uniquely the larger endpoint. Since r³>=3r²>2M=N, it must be r*s with s prime >=r, including s=r. The other endpoint is <=M<r², has no smaller prime factor, and is thus prime >z. Conversely every such rs and prime N-rs>z with rs<=T is a prefix survivor deleted at r: the least factor of rs is r, and the prime partner exceeds every sieve prime. Unique factorization gives distinct pairs for distinct s. Consequently
\[
\Delta_r(N)=\#\{s\text{ prime}:s\ge r,\ rs\le T,\ N-rs>z\text{ prime}\}.
\]
The condition rs<=T already implies N-rs>z; both are retained for clarity. All deletions in this terminal regime are prime-semiprime pairs, with unique larger semiprime endpoint. In particular r|N implies Delta_r=0 (the prime partner would be a multiple of r, but is >z>=r).

For an integer cutoff a with a²>M, a>=3, the total suffix deletion from primes a<=r<=z is exactly the number of distinct products rs with a<=r<=z, s>=r prime, rs<=T and prime N-rs>z. Distinct products have unique ordered prime factorizations r<=s and distinct d=rs-M. This gives exact suffix deletion without generating prefix survivors, unlike an auxiliary upper sieve. It extends the prior TAIL lemma r³>N by imposing the narrower terminal range to ensure the other endpoint is prime and eliminate double counting. If the entire nonempty prefix is destroyed by this suffix, its count equals this deletion budget. The equality is not an independent lower bound on the prefix.

## 2. Prime-square shell law (.6.2, PROVED)

Suppose z is an odd prime >=5. The even inputs in its square-root shell are z²+1,z²+3,...,z²+2z-1; there are z of them. Since M<(z+1)²/2<z², §1 applies at r=z. Also T<=z²+z-2<z(z+2). Thus only s=z is possible and
\[
\Delta_z(N)=\mathbf 1_{\{N-z^2>z,\ N-z^2\ \mathrm{prime}\}}.
\]
It is always zero or one, and when one the exact deleted distance is z²-M. The number of inputs with nonzero deletion is pi(2z)-pi(z); the number with no deletion is z-[pi(2z)-pi(z)]. Therefore the redundant fraction tends to one as prime z grows, since pi(x)=O(x/log x). Elementary proof of the needed upper bound: the primes in (m,2m] divide binom(2m,m)<=4^m, so their number is <=2m log 2/log m. Sum dyadic intervals above sqrt(x) using the geometric sum, and bound the remaining count by sqrt(x), giving the stated order. No prime number theorem needed. The ratio result concerns prime-cutoff shells, not all even N uniformly. If a nonempty prefix has >=2 survivors then the last prime cannot collapse it; the only possible collapse here is a singleton prefix whose sole pair is z²+(N-z²). This case is not eliminated by the theorem.

## 3. Deterministic narrow-band budget (.6.3, PROVED, restricted)

For integer z sufficiently large and integer 0<=w<=sqrt(z)/2 let a=z-w. Assume a²>floor(((z+1)²-1)/2), which holds automatically for all sufficiently large z under the stated width. Let the shell centers be M in [ceil(z²/2),floor(((z+1)²-1)/2)]. Its size K is z for odd z and z+1 for even z. The largest possible T in this shell is <=z²+z-1. A terminal deletion with r in [a,z] has cofactor
\[
a\le s\le\frac{z^2+z-1}{z-w}
=z+w+1+\frac{w^2+w-1}{z-w}<z+w+2
\]
for sufficiently large z (for w=0 the final fraction is negative, still valid). Thus r is one of w+1 integers and s one of at most 2w+2 integers. There are at most 2(w+1)² potential products over the entire shell, regardless of N and primality. Their actual number Kprod can be obtained by enumerating prime products r*s<=T_max with r in [a,z], s>=r. By §1 no N in the shell can lose more than Kprod wells in this suffix. Therefore a prefix count >Kprod guarantees survival through the full cutoff. The bound is independent of prefix locations but the required prefix count remains unproved at this scale. For r dividing N use the zero-deletion result from §1.

A modular refinement of Kprod: for fixed N, discard any product rs for which N-rs is divisible by a prime <=z, or only by a smaller auxiliary cutoff to obtain an upper bound. For example if N=1 mod 3 the product must be 2 mod 3, so r,s have opposite nonzero residues and squares are excluded; if N=2 mod 3 the product must be 1 mod 3, so the residues agree. These are exact constraints, not independence assumptions; the earlier TAIL special redundancy for r² is contained here. No new uniform prefix lower bound follows.

## 4. Density-one narrow-suffix redundancy (.6.4, PROVED, restricted)

Across the same shell, fix one potential product n=rs. A deletion requires p=N-n to be prime >z, with p<=z²+2z-(z-w)²<=2z(w+1). Different N give distinct p. Thus the number of shell inputs for which this product causes a deletion is bounded by pi(2z(w+1)). Summing over at most 2(w+1)² products gives
\[
\frac{\#\{N:\text{any new deletion in suffix }[z-w,z]\}}{K}
\le \min\left(1,\frac{2(w+1)^2\pi(2z(w+1))}{K}\right)
=O\left(\frac{(w+1)^3}{\log z}\right).
\]
Use the elementary prime count bound from §2 and K>=z. This proves for any integer width w=o((log z)^(1/3)) that the entire top band is redundant on a fraction 1-o(1) of every shell, with all constants absolute. The theorem is unconditional and does not require a prefix survivor. The upper bound is conservative and can be vacuous if the band contains no primes; the prime-shell special case is nonvacuous. This is a very narrow suffix, not the entire range from the cube-root or earlier sieve cutoff. It is only an almost-all-shell statement, and does not bound the exceptional input count below one. A reduction in the cutoff by this width does not bypass the existing sieve/parity barrier.

## 5. Exact integer audits (.6.5, EXPERIMENT)

Sieve primality with Eratosthenes, then enumerate terminal products and their prime complements. For 301 prime z in [5,2000], all 277045 even shell inputs are evaluated via this product enumeration; 36677 inputs have a deletion, every shell agrees with pi(2z)-pi(z), maximum one deletion per input. This is an audit of the formula against a separate prime count, not a full prefix sieve of all 277045 inputs. Independently enumerate actual prefix and last-layer deletions for all 1156 inputs in 24 prime shells 5<=z<=101; exact deleted distance sets agree in every case. Also independently compare full narrow-band deleted distance sets for z in {31,97,101}, widths w in {0,2,5} (687 tests, some repeated inputs across widths), zero discrepancies, maximum four deleted points.

| z | w | shell inputs | candidate products | inputs with deletion | total deletions | max per input |
|---:|---:|---:|---:|---:|---:|---:|
|31|0|31|1|7|7|1|
|31|2|31|3|21|31|3|
|97|0|97|1|19|19|1|
|101|0|101|1|20|20|1|
|101|5|101|4|74|114|4|
|313|2|313|3|185|223|3|
|317|5|317|3|167|213|3|
|997|0|997|1|133|133|1|
|1009|0|1009|1|137|137|1|
|1999|0|1999|1|247|247|1|
|1999|5|1999|3|967|1136|3|

The small-width examples are within §1's a²>M regime; §3's asymptotic bound on cofactor is stated only for sufficiently large z with its width restriction, not asserted for every small exploratory case. No claim of monotone redundancy fractions for finite z. No known final witnesses are inputs to the terminal product count.

Reproduction (JavaScript; exact integer arithmetic, executed algorithm):
```js
const lim=2000,P=new Uint8Array(lim*lim+2*lim+2);
P.fill(1,2);
for(let p=2;p*p<P.length;p++)if(P[p])
 for(let j=p*p;j<P.length;j+=p)P[j]=0;
let ps=[];for(let p=2;p<=lim+50;p++)if(P[p])ps.push(p);
function shell(z,w,verify=false){
 let lo=Math.ceil(z*z/2),hi=Math.floor(((z+1)**2-1)/2),a=z-w,prod=[];
 for(let r of ps){if(r<a||r>z)continue;
  for(let s of ps){if(s<r)continue;if(r*s>2*hi-z-1)break;
   prod.push(r*s);}}
 let active=0,total=0,max=0,errors=0;
 for(let M=lo;M<=hi;M++){
  let N=2*M,L=M-z-1;if(a*a<=M)throw Error("band out of range");
  let pred=prod.filter(n=>n<=N-z-1&&N-n>z&&P[N-n])
               .map(n=>n-M).sort((a,b)=>a-b);
  if(pred.length)active++;total+=pred.length;max=Math.max(max,pred.length);
  if(verify){
   let S=Array.from({length:L+1},(_,d)=>d);
   for(let r of ps){if(r>=a)break;
    S=S.filter(d=>(M-d)%r!==0&&(M+d)%r!==0);}
   let band=ps.filter(r=>r>=a&&r<=z);
   let lost=S.filter(d=>band.some(r=>(M-d)%r===0||(M+d)%r===0));
   if(JSON.stringify(lost)!==JSON.stringify(pred))errors++;
  }
 }
 return {z,w,K:hi-lo+1,products:prod.length,active,total,max,errors};
}
let cases=0,active=0,mismatch=0,maximum=0,verified=0,errors=0;
for(let z of ps.filter(z=>z>=5&&z<=lim)){
 let r=shell(z,0,z<=101),count=0;
 for(let p=z+1;p<2*z;p++)count+=P[p];
 cases+=r.K;active+=r.active;maximum=Math.max(maximum,r.max);
 if(r.active!==count||r.max>1)mismatch++;
 if(z<=101){verified+=r.K;errors+=r.errors;}
}
console.log({cases,active,mismatch,maximum,verified,errors});
for(let z of [31,97,101,313,317,997,1009,1999])
 for(let w of [0,2,5])console.log(shell(z,w,z<=101));
```

## 6. Decision and next target (.6.6, OPEN)

This is a real restricted advance: a suffix has exact independent deletion accounting, a deterministic narrow-band capacity, and almost-all redundancy within each sufficiently large shell. It does not establish C_prefix>capacity at a near-sqrt(N) prefix; the singleton prime-shell collapse remains open. The earlier TAIL/BUDGET route covers broader ranges but lacks a positive uniform prefix-minus-budget inequality; these results must not be extrapolated to that range.

Next examine the remaining singleton case N=z²+p and seek an alternative prefix pair with least prime factor strictly greater than z, or derive a stronger *independent* lower bound at the near-terminal prefix. For prime shell z, proving a distinct pair in the singleton case would resolve the last-layer collapse there, not prove the earlier prefix nonempty. Also consider whether a downward shift of the actual cutoff can be justified by exact terminal-factor constraints over a substantially wider band. If arguments merely require the missing sieve bound or invoke the desired prime pair, park this branch and return to R.2.5.8 or R.2.5.4. No universal nonemptiness proof.
