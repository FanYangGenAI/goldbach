# Late oscillator deletion budgets and non-collapse certificates

Date: 2026-11-29. Status: proved conditional bounds, independently reproduced finite examples. Not a proof of Goldbach.
Follow-up to PARSEVAL_SURVIVAL_CRITERION.md and PARSEVAL_COLLISION_EXPERIMENT.md.

## 1. Scope and notation

Let N=2M, z=floor(sqrt(N)), L=M-z-1>=0. Use one representative d in [0,L] of each unordered candidate pair (M-d,M+d), so both numbers lie in [z+1,N-z-1]. Pure periodic masks suffice in this interval. Let C_r count candidates surviving all prime masks strictly below r and let Delta_r count new deletions by r. All counts here are unweighted and use unordered pairs, unlike the symmetric weighted Fourier sums; positivity of either count or weighted sum on the same support is equivalent.

## 2. Exact single-frequency fingerprint (prior discussion, proof)

For even H(d)>=0 of finite support with rational weights and W=sum H>0, let x_b=sum_{d=b mod r} H(d)/W. For prime r and a=M mod r, put B={a,-a} mod r and zeta=exp(2 pi i/r). The next pure mask deletes all mass iff

\[
\sum_b x_b\zeta^b=(\zeta^a+\zeta^{-a})/2.
\]

Necessity follows from symmetry; if the residues coincide both terms equal the same root of unity. For sufficiency use the rational polynomial P(t)=2 sum_b x_b t^b-t^a-t^((-a) mod r). Its degree is at most r-1 and P(zeta)=0. Hence P is a rational multiple of the prime cyclotomic polynomial Phi_r=1+t+...+t^(r-1). P(1)=0 and Phi_r(1)=r imply P=0. Thus the x distribution is precisely supported on B. The fingerprint is exact, not by itself an exclusion theorem. A short interval can collapse (N=40,L=1, r=3 after r=2).

## 3. Late-stage deletion bound (proved)

For a prime r<=sqrt(N) with r^3>N, a newly deleted unordered pair has a member n divisible by r and free of every prime smaller than r. Since n>z>=r and n<N<r^3, it must be n=r*s with s prime, s>=r, including s=r.

For an auxiliary filter cutoff y, define

\[
B_r(y)=\#\{s\text{ prime}:r\le s\le \lfloor(N-z-1)/r\rfloor,\ 
\ell\nmid N-rs\text{ for every prime }\ell\le y,\ell<r\}.
\]

Here r*s>=r^2>z for r^3>N and N>=4. Each newly deleted pair is represented by at least one such s. A pair could be represented twice if both members have least prime factor r; this is allowed in an upper bound. Therefore Delta_r<=B_r(y). No assumption of prime independence is made.

For any prime r0 with r0^3>N, define the remaining budget B_tail=sum_{r0<=r<=z, r prime} B_r(y). Then

\[
C_{\rm final}=C_{r_0}-\sum_{r\ge r_0}\Delta_r\ge C_{r_0}-B_{\rm tail}.
\]

In particular C_{r0}>B_tail certifies survival at every subsequent stage and at the full cutoff, thus excludes the annihilation fingerprint at all those stages. The bound B_r=0 also proves that oscillator r is redundant. This is an elementary least-prime-factor decomposition of a sieve, related to the classical Buchstab identity, not a claim of a new general sieve theorem.

A prior special case: if r>3, s_next is the next prime, N<min(r*s_next,r^3), and N=1 mod 3, the only possible newly deleted member is r^2, whose partner N-r^2 is divisible by 3. Hence Delta_r=0. For N=1000000, r=997, s_next=1009, the pair 994009+5991 is already excluded by 3.

## 4. Numerical experiments

Exact prefix count via filtering distances only with r<r0, independent of all later masks. Exact upper budget by enumerating the cofactor primes and testing only the indicated small divisors of the partner. Here r0 is the first prime strictly exceeding cube root N. All counts are integer counts. The independently rerun prefix+budget calculation does not require knowledge of the final prime pair count.

| N | r0 | Prefix stages | Tail stages | y | Prefix survivors | Tail upper budget | Certified lower bound |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 10000 | 23 | 8 | 17 | 11 | 256 | 178 | 78 |
| 100000 | 47 | 14 | 51 | 11 | 1771 | 1717 | 54 |
| 1000000 | 101 | 25 | 143 | 31 | 12808 | 11482 | 1326 |
| 10000000 | 223 | 47 | 399 | 47 | 95116 | 91794 | 3322 |

Separate least-prime-factor full audit yields final actual counts 125, 800, 5382, 38763 respectively. These counts are not inputs to the independent certificate.

Negative results, same first-tail prime:
- N=1000000,y=11: budget=15834>12808; y=19: 12872>12808.
- N=10000000,y=11: budget=140397>95116; y=31: 101401>95116.

Thus a fixed weak auxiliary sieve is not sufficient even in the tested examples. The successful y values were chosen after inspecting these exploratory results, not preregistered. No claim of uniform certificate coverage.

## 5. Reproduction (standalone JavaScript)

```js
function run(N,y){
  const M=N/2,z=Math.floor(Math.sqrt(N)),L=M-z-1;
  const small=new Uint8Array(z+1);
  small.fill(1,2);
  for(let p=2;p*p<=z;p++)if(small[p])
    for(let j=p*p;j<=z;j+=p)small[j]=0;
  const rs=Array.from({length:z-1},(_,i)=>i+2).filter(r=>small[r]);
  const r0=rs.find(r=>r*r*r>N);
  const prefix=rs.filter(r=>r<r0),tail=rs.filter(r=>r>=r0);
  let ds=Array.from({length:L+1},(_,i)=>i);
  for(const r of prefix){
    const a=M%r,b=(r-a)%r;
    ds=ds.filter(d=>d%r!==a&&d%r!==b);
  }
  const C=ds.length,limit=Math.floor((N-z-1)/r0);
  const isprime=new Uint8Array(limit+1);
  isprime.fill(1,2);
  for(let p=2;p*p<=limit;p++)if(isprime[p])
    for(let j=p*p;j<=limit;j+=p)isprime[j]=0;
  const ps=Array.from({length:limit-1},(_,i)=>i+2).filter(s=>isprime[s]);
  let budget=0,raw=0;
  const ys=rs.filter(p=>p<=y);
  for(const r of tail){
    for(const s of ps){
      if(s<r)continue;
      if(r*s>N-z-1)break;
      raw++;
      if(ys.every(p=>p>=r||(N-r*s)%p!==0))budget++;
    }
  }
  return {N,z,L,y,r0,prefix:prefix.length,tail:tail.length,C,budget,raw,margin:C-budget};
}
console.log([run(10000,11),run(100000,11),run(1000000,31),run(10000000,47)]);
```

The reproduction is intended for the four listed inputs, where all integer operations are exactly representable. It is not a large-scale implementation or proof over all integers.

## 6. Literature and next steps

The least-prime-factor decomposition is a standard feature of sieve theory (Buchstab identity); a textbook reference is Dimitris Koukoulopoulos, The Distribution of Prime Numbers, chapter 19, https://dms.umontreal.ca/~koukoulo/documents/publications/primes.pdf. The finite-interval noncovering problem is also closely related to Ziller and Morack, Divisibility in paired progressions, Goldbach's conjecture, and the infinitude of prime pairs, https://arxiv.org/abs/1706.00317. References identify prior frameworks, not proofs of the new certificate's uniform success.

Next: derive independent analytic lower bounds for the prefix survivor count at r0 and upper bounds for the remaining budget; alternatively move r0 downward and quantify earlier stage certificates separately. Explore the smallest fixed/slowly growing y for which the finite inequality succeeds, with adversarial N, not only powers of ten. Without a uniform margin the finite certificate is not a proof of Goldbach, and classical sieve/parity limitations remain relevant.
