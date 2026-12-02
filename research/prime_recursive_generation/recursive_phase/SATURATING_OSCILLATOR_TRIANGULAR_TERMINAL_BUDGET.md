# R.2.5.8.5.3.7.6.6 — Triangular terminal budget and singleton boundary

Date: 2026-12-02. Branch gb/smooth-exponential-oscillators. Baseline 48669f6 (v1.38).
Status: exact triangular product domain, improved deterministic and shell-average budgets PROVED (restricted); 40 product-domain audits and 20 shell deletion-count audits EXPERIMENT; near-terminal prefix lower bound OPEN/PARKED. No Goldbach proof or novelty claim.

## 1. Singleton boundary (.6.6.1, EXACT)

Use TERMFACTOR: N=2M, z=floor(sqrt N), L=M-z-1, T=N-z-1. Candidates are unordered pairs (M-d,M+d), 0<=d<=L, both endpoints >z. Let C_<a be the prefix count before primes >=a, C_final the count after every prime <=z.
For prime z>=5 and N=z²+p with prime z<p<2z, the last oscillator deletes exactly the one pair (p,z²). Hence C_<z=1+C_final. Every other prefix survivor is already a prime-prime pair in the physical window. Proving an independent second prefix survivor on this family is precisely proving C_final>0 on this family. It is not an easier auxiliary theorem supplied by the existence of the semiprime pair. Also C_final>0 is the restricted balanced-endpoint version of Goldbach; ordinary Goldbach representations with an endpoint <=z are not counted. No new lower bound is claimed.

## 2. Triangular terminal product domain (.6.6.2, PROVED)

Let z be a sufficiently large integer (not necessarily prime), let w be an integer with 0<=w<=sqrt(z)/2, and a=z-w. Throughout its square-root shell, a²>M and a>=3 for sufficiently large z. Every newly deleted pair in primes r in [a,z] has a unique semiprime larger endpoint rs, with r<=s prime and rs<=T, and the smaller endpoint is prime >z (TERMFACTOR §1). Across the shell T_max=z²+z-2 for odd z and z²+z-1 for even z.

The exact shell-wide possible semiprime product domain, before testing complementary primality, is
\[
\mathcal P_{z,w}=\{rs:\ r,s\text{ prime},\ z-w\le r\le z,\quad r\le s\le 2z-r\}.
\]
Proof: if r+s>2z, both r,s are odd, so r+s>=2z+2. Write r=z-u, 0<=u<=w. Then rs>=(z-u)(z+u+2)=z²+2z-u(u+2)>z²+z-1, since w(w+2)<z+1 for sufficiently large z. This contradicts rs<=T_max. Conversely r+s<=2z implies rs<=z²<=T_max, and r²>=a²>M throughout the shell. Thus it is precisely the factor domain satisfying the shell-wide maximum endpoint capacity. It is not asserted that every such product has a prime complement for some N. Products are distinct by unique factorization with r<=s. For each actual N,
\[
D_{z,w}(N)=\sum_{n\in\mathcal P_{z,w}}\mathbf1_{\{N-n>z,\ N-n\ {\rm prime}\}},\qquad
C_{\rm final}=C_{<a}-D_{z,w}(N).
\]
This is an exact suffix count; it does not generate or inspect any final prime pair. Denote K_prod=|P_{z,w}|. It gives the deterministic deletion bound D<=K_prod, sufficient for final survival if the independently known prefix count exceeds K_prod. In the special singleton family N=z²+p above, N-n>=p>z for every n in this domain.

For an elementary parity-only capacity, when z is odd put m=floor(w/2). Allowed u=z-r are even, u=2j (0<=j<=m), and there are at most u+1 odd integers s in [r,2z-r]. Summing gives K_prod<=(m+1)². When z is even put m=ceil(w/2); u=2j+1 (0<=j<m) gives K_prod<=m(m+1). Both improve the previous rectangle bound 2(w+1)². Exact diagonal coordinates are k=(2z-r-s)/2, 0<=k<=u, and
\[
rs=z²-2kz-u(u-2k),\quad N-rs=N-z²+2kz+u(u-2k).
\]
For k=0 the factor sum is 2z and product z²-u². This couples deletion structure to a smaller additive prime problem, but a smaller Goldbach lower bound would count possible deletions, not independently provide survivors. No induction based on this observation is justified.

## 3. Improved shell-average redundancy (.6.6.3, PROVED, restricted)

Use the classical uniform short-interval Brun–Titchmarsh bound, in the weak form pi(x+h)-pi(x)=O(h/log h) for x>=0,h>=2, absolute constant. Reference: Montgomery and Vaughan, The large sieve, Mathematika 20 (1973), 119–132, doi:10.1112/S0025579300004708; explicit weak bound and proof in OpenMaths, Dirichlet L-functions and primes in progressions, chapter 12 §7, Theorem 7.1, https://openmaths.org/courses/NT-DIRL/NT-DIRL-12.html (HTML inspected). No improved Brun–Titchmarsh constant is claimed here.

Let K_shell be the number of even N in the shell; z<=K_shell<=z+1. Fix n in P_z,w. As N runs through the shell, the admissible complements N-n>z are distinct integers in an interval of length at most 2z+1, whatever n may be. The short-interval bound shows that the number of its prime complements is O(z/log z), uniformly in n, w. Sum over n:
\[
\frac1{K_{\rm shell}}\sum_{N\ {\rm in\ shell}}D_{z,w}(N)
\ll\frac{K_{\rm prod}}{\log z}.
\]
By the elementary inequality 1_{D>0}<=D, the fraction with any deletion has the same upper bound, truncated at one. Also all possible r,s lie in [z-w,z+w]. Put m_z,w=pi(z+w)-pi(z-w-1). Then K_prod<=m_z,w(m_z,w+1)/2. Another application of the short-interval bound for length 2w+1, handling w=0 separately, gives m_z,w=O((w+1)/log(w+2)), and therefore
\[
K_{\rm prod}\ll\frac{(w+1)^2}{\log^2(w+2)},\qquad
\frac{\#\{N:D_{z,w}(N)>0\}}{K_{\rm shell}}
\ll\min\left(1,\frac{(w+1)^2}{\log^2(w+2)\log z}\right).
\]
All constants are absolute, for the stated width and sufficiently large z. In particular for any integer-valued w=o(sqrt(log z)*log log z), the fraction of inputs with any deletion tends to zero uniformly over each shell. Proof of the last limit: for w<=(log z)^(1/4) the numerator after dividing by log z is o(1) even ignoring log²(w+2); otherwise log(w+2)>=(1/4)log log z and the asserted little-o gives the result. This strictly extends the previous sufficient width w=o((log z)^(1/3)) via the use of an established prime-counting theorem and the tighter factor domain. It is still a density-one redundancy theorem, not a pointwise survival theorem, and the width is negligible compared to z. The prefix count at a=z-w remains uncontrolled. The theorem gives no conclusion about the existence of a pair when the prefix is empty. It does not improve the sieve parity threshold.

## 4. Exact numerical audits (.6.6.4, EXPERIMENT)

Choose z={101,997,10007,99991} and w in {0,2,5,10,20,50,100} satisfying w<=sqrt(z)/2 (20 configurations, not 21; the initial conversational count was off by one). Sieve primality up to 2*99991*101+100, enough for all factors and prime complements. No sieve up to N is needed. For each configuration compare complete product enumeration r<=s<=floor(T_max/r) against the triangular domain; equality in all 20. For each N of each of these shells count its deletions by the established exact complementary-prime test. A separate 20 configurations at z={100,1000,10000,100000}, same width rule, verify product-domain equality and even-z parity-only bounds; all pass. Total 40 product-domain configurations, 20 shell deletion-count configurations. This validates the domain formula against the old domain enumeration, not a new independent full-prefix audit; TERMFACTOR contains previous direct sieve comparisons. All numbers and products are exactly representable as JS safe integers in the tested ranges.

| z | w | K_prod | inputs with deletion | total deletions | max per input |
|---:|---:|---:|---:|---:|---:|
|101|5|4|74|114|4|
|997|10|3|436|574|3|
|10007|20|1|1033|1033|1|
|10007|50|12|8475|18909|8|
|99991|5|3|34774|39502|3|
|99991|10|3|34774|39502|3|
|99991|20|7|63135|94577|6|
|99991|50|13|81953|176729|10|
|99991|100|60|99838|784320|31|

At z=99991,w=100 the old rectangle bound 20402 drops to exact candidate product count 60, while observed shell maximum deletion count is 31. However 99.846986% of inputs have at least one deletion at this width: finite large-width redundancy is not implied by the asymptotic small-width result. At even z=100000,w=100 the domain has 66 products, parity-only bound 2550. No final prime pairs were enumerated, no lower bound on prefix counts, no extrapolation to all N.

Reproduction (JS, executed equivalent loops):
```js
const zs=[101,997,10007,99991,100,1000,10000,100000],
 ws=[0,2,5,10,20,50,100],lim=2*100000*101+100;
const P=new Uint8Array(lim+1);P.fill(1,2);
for(let p=2;p*p<=lim;p++)if(P[p])
 for(let j=p*p;j<=lim;j+=p)P[j]=0;
let cases=0,oddCases=0;
for(let z of zs)for(let w of ws){
 if(w>Math.sqrt(z)/2)continue;
 let a=z-w,lo=Math.ceil(z*z/2),hi=Math.floor(((z+1)**2-1)/2),
 T=2*hi-z-1,K=hi-lo+1,old=[],tri=[];
 for(let r=a;r<=z;r++)if(P[r]){
  for(let s=r;s<=Math.floor(T/r);s++)if(P[s])old.push(r*s);
  for(let s=r;s<=2*z-r;s++)if(P[s])tri.push(r*s);
 }
 if(JSON.stringify(old)!==JSON.stringify(tri))throw Error("domain mismatch");
 let m=z%2?Math.floor(w/2):Math.ceil(w/2);
 let cap=z%2?(m+1)**2:m*(m+1);
 if(tri.length>cap)throw Error("parity capacity");
 cases++;
 if(z%2){
  oddCases++;
  const counts=new Uint16Array(K);
  for(let n of tri)
   for(let M=Math.max(lo,Math.ceil((n+z+1)/2));M<=hi;M++)
    if(P[2*M-n])counts[M-lo]++;
  let active=0,total=0,max=0;
  for(let c of counts){active+=c>0;total+=c;max=Math.max(max,c);}
  console.log({z,w,K,products:tri.length,active,total,max});
 }
}
console.log({cases,oddCases});
```

## 5. Decision and return to R.2.5.8.5

The singleton case is equivalent to restricted Goldbach on its family; no independent lower bound was obtained. The triangular refinement and short-interval upper bound materially improve terminal accounting but do not address the missing near-sqrt(N) prefix count. Further shrinking the last handful of deletion budgets is not a promising route to universal nonemptiness without an independent prefix lower estimate. Park the direct terminal-budget/prefix comparison, preserving the proven results. Return to R.2.5.8.5 and open R.2.5.8.5.4 for a new independent structural mechanism in the saturated oscillator system. Initial target: examine whether one can compare the deletion histories under coherent changes of the input without requiring primorial-scale shifts, and isolate an invariant that supplies a lower bound rather than a restatement of final counts. Audit previous PROP, GEOM, TAIL and parity results before attempting this; do not assert a propagation or repair theorem without proof. If the method reuses unavailable lower-sieve estimates, return to R.2.5.8 or R.2.5.4. No universal nonemptiness proof.
