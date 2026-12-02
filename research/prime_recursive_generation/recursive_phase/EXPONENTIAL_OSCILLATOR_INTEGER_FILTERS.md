# R.2.5.8.4.5.5.4 — Exact integer filters and conditional growing-degree bounds

Date: 2026-12-02. Branch gb/smooth-exponential-oscillators. Root R; baseline fa7a51b.
This records the preceding discussion and calculations, not a universal proof.
Use N=2M>=8, z=floor(sqrt N), L=M-z-1>=1 and the E of EXPOSC/ROUND/SUBLEVEL/POLYFILTER. Set d=a+2t with a=1-(M mod 2), 0<=t<J=floor((L-a)/2)+1. These are exactly the parity-allowed integers in the physical interval. Both endpoints exceed z.

## 1. Exact discrete filter (.5.5.4.1, PROVED)

Define b(d)=sum_{3<=r<=z, r prime} 1_{r|(M-d)(M+d)}. At parity-allowed d, b(d)=0 iff E(d)=0. Unlike E(d), b counts each prime once even when both endpoints are divisible.
For odd h>=1 put
\[
P_h(b)=\sum_{j=0}^h(-1)^j\binom bj
=\begin{cases}1&b=0,\\-\binom{b-1}{h}&b\ge1.\end{cases}
\]
Use binomial coefficients equal to zero beyond nonnegative upper index; the identity follows by Pascal telescoping. Thus
\[
C=\#\{d:E(d)=0,\ 0\le d\le L\}\ge B_h=\sum_{t=0}^{J-1}P_h(b(a+2t)).
\]
The signed remainder is exactly C-B_h=sum_{b>=1} binom(b-1,h). This is the classical odd Bonferroni truncation; it is not a new way around the sieve parity obstacle.

Let A_j=sum_t binom(b(a+2t),j). For each j-element subset of odd primes, form the CRT modulus q=prod r, and all distinct residue classes v mod q satisfying d=±M mod r for each r, or t=(±M-a)/2 mod r. Take canonical 0<=v<q. The number in the actual t-window is max(0,1+floor((J-1-v)/q)). Summing yields A_j exactly, including coincident residues for r|M. Then B_h=sum_{j<=h}(-1)^j A_j. No primality witness required for this evaluation. However the number of combinations and signed remainder are not yet uniformly controlled.

## 2. Exact finite audit (.5.5.4.2, EXPERIMENT)

Sweep all 997 even N=8..2000. Tabulate b by incrementing forbidden residue classes in the parity progression; use exact BigInt binomial sums. First positive B_h occurs at h=1 for 21 inputs, h=3 for 446, h=5 for 530. Every input passes by h=5. The following larger examples use the same integer counting algorithm.

| N | J | C | max observed b | first odd h | B_h |
|---:|---:|---:|---:|---:|---:|
| 100 | 20 | 5 | 2 | 3 | 5 |
| 1000 | 234 | 24 | 5 | 5 | 24 |
| 10000 | 2450 | 125 | 6 | 5 | 96 |
| 100000 | 24842 | 800 | 8 | 7 | 799 |
| 1000000 | 249500 | 5382 | 9 | 7 | 4606 |

Independent CRT intersection enumeration for N=100,1000,10000 respectively gives A_0..A_h = (20,22,7,0), (234,451,362,148,30,3), (2450,5892,6280,3840,1386,288). These agree exactly with the integer histogram method. All arithmetic in the audit is exact within safe integer range (the binomial arithmetic is BigInt); this is finite validation only.

Reproduction (JavaScript; no external packages):
```js
const P=[]; for(let p=2;p<=1000;p++)
 if(P.every(q=>q*q>p||p%q!==0))P.push(p);
function choose(n,k){if(k>n)return 0n;let v=1n;
 for(let i=1;i<=k;i++)v=v*BigInt(n-i+1)/BigInt(i);return v}
function audit(N){
 let M=N/2,L=M-Math.floor(Math.sqrt(N))-1,a=1-M%2,
 J=Math.floor((L-a)/2)+1,ps=P.filter(r=>r>2&&r*r<=N),
 b=new Uint8Array(J);
 for(let r of ps){
  let inv=(r+1)/2,res=[((M-a)*inv%r+r)%r,((-M-a)*inv%r+r)%r];
  for(let v of new Set(res))for(let t=v;t<J;t+=r)b[t]++;
 }
 let hist=Array(ps.length+1).fill(0);
 for(let v of b)hist[v]++;
 while(hist.length>1&&!hist.at(-1))hist.pop();
 let B=hist.length-1,s=0n,first=null,vals=[];
 for(let j=0;j<=B+1;j++){
  let A=hist.reduce((s,c,v)=>s+BigInt(c)*choose(v,j),0n);
  s+=(j%2?-A:A);
  if(j%2){vals.push([j,String(s)]);if(s>0n&&first===null)first=j;}
 }
 return {N,J,C:hist[0],max:B,first,vals};
}
function crtAudit(N,h){
 let M=N/2,L=M-Math.floor(Math.sqrt(N))-1,a=1-M%2,
 J=Math.floor((L-a)/2)+1,ps=P.filter(r=>r>2&&r*r<=N);
 let rs=ps.map(r=>{let inv=(r+1)/2;return [...new Set(
  [((M-a)*inv%r+r)%r,((-M-a)*inv%r+r)%r])];});
 let A=Array(h+1).fill(0n);A[0]=BigInt(J);
 function walk(start,q,v,j){
  if(j===h)return;
  for(let i=start;i<ps.length;i++)for(let b of rs[i]){
   let r=ps[i],k=0;while((v+q*k)%r!==b)k++;
   let w=v+q*k,Q=q*r;if(w>=J)continue;
   A[j+1]+=BigInt(1+Math.floor((J-1-w)/Q));
   walk(i+1,Q,w,j+1);
  }
 }
 walk(0,1,0,0);
 return A.map(String);
}
let counts={};
for(let N=8;N<=2000;N+=2){let r=audit(N);counts[r.first]=(counts[r.first]||0)+1}
console.log(counts,[100,1000,10000,100000,1000000].map(audit));
console.log(crtAudit(100,3),crtAudit(1000,5),crtAudit(10000,5));
```

## 3. Conditional continuous growing-degree upper bound (.5.5.4.3, PROVED)

The following bound is conditional on C>0, and cannot be used to establish C>0. It clarifies the required degrees when a witness exists. Use SUBLEVEL's legal-point bound E(d+t)<=4S(d)t² for |t|<=1/2 and S(d)<=8 log_2(2N). A legal d supplies an inward interval of length delta=1/(4 sqrt(8 log_2(2N))) on which E<=1/4.

Let f be the largest integer with (f+1)!<=N-1. For integer k in [-M+1,M-1], endpoints M±k are between 1 and N-1. Each has at most f distinct prime factors since the product of f distinct primes is at least (f+1)!. Consequently m(k)<=2f on that range. For x in [0,L], take nearest integer d and |x-d|<=1/2. For |j|<=z, d+j lies in [-M+1,M-1]; hence m(d+j)<=2f. For |j|>z, m<=2z and sinc²(x-d-j)<=4/(pi²j²). This gives E(x)<=2f+16/pi²< B=2f+2, via the exact sinc interpolation.
Set alpha=acosh(1+1.5/(B-1)) and
\[
p_k(u)=T_k\left(\frac{B+1-2u}{B-1}\right).
\]
On [1,B], |p_k|<=1. On [0,1/4], p_k>=cosh(k alpha)>=exp(k alpha)/2. Therefore
\[
\int_0^L(1-E)p_k(E)^2\,dx
\ge 3\delta \exp(2k\alpha)/16-L(B-1).
\]
So for k>log(16L(B-1)/(3delta))/(2alpha), the Rayleigh certificate passes. In particular k*=O(sqrt(B) log N)=O((log N)^(3/2)/sqrt(log log N)), conditional on C>0. The factorial bound follows e.g. from (f+1)!>=(floor(f/2))^(floor(f/2)) for large f. This is a bound on approximation effort, not a noncircular degree guarantee. It is deliberately conservative; the observed low degrees are much smaller.

## 4. Decision

The integer-energy truncation is exact and useful for finite verification, but its independent uniform estimate is the original inclusion-exclusion challenge. The continuous growing-degree bound assumes a surviving integer, so cannot prove one exists. Park this scalar-filter direction rather than optimizing certificates after the fact. User requests next exploration of spatial Fourier weights psi(x), with matrix Rayleigh quotient integral E|psi|² / integral |psi|². Register that as a sibling under the finite-window certificate node, preserving earlier results. No novelty claim.
