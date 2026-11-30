# R.2.5.4.4.5.5 — Direct local witness repair and its obstruction

Date: 2026-11-29. Root R: strong Goldbach. Parent R.2.5.4.4.5.
Status: rigorous obstruction to bounded local repair; precise implication for twin primes; numerical examples; full finite witness construction OPEN.

## 1. Objective and scope

The preceding finite gcd transfer relies on a large survivor count from a lower sieve. Here we test a different mechanism: given a nonempty pure-mask prefix and a position d0 removed by the next prime r, repair d0 using a small displacement, without requiring a global lower bound. Use the same physical interval [0,L], L=M-floor(sqrt(2M))-1, N=2M. All masks discussed are pure masks; primes <=sqrt(N) are valid in this interval. The root target only requires a survivor somewhere in the entire interval, not a nearby replacement.

## 2. CRT obstruction to bounded local repair (proved)

For any prime r>=5 put Q=prod_{p<r}p, product over primes. Choose k in {0,...,r-1} such that 1+kQ=0 mod r; possible because gcd(Q,r)=1. All centers M=1+(k+tr)Q for integers t satisfy

 M=1 mod Q, M=0 mod r.

Choose t large enough for M>=2r^2. This ensures r<=sqrt(2M) and L>=r^2-2. The midpoint d0=0 passes every prime p<r since M=1 mod p. It is then deleted by r, since r|M.

For every integer 1<=d<=r-2, the integer d+1 lies in [2,r-1] and has a prime factor p<r, so p|(M+d). For d=r-1, d-1=r-2 has a prime factor p<r, so p|(M-d) because M-d=1-d mod p. For d=r, M is odd, d is odd, and the earlier mask 2 deletes the position. Hence the prefix contains no positive distances d<=r. By even symmetry the only prefix survivor in [-r,r] is zero; the next mask deletes it. Every possible local repair therefore has displacement at least r+1. This is an infinite family of obstructions to fixed-radius repair, not a counterexample to Goldbach or to existence of a repair farther away.

## 3. Twin-prime implication (proved)

For the same centers, a positive distance d survives the prefix iff gcd((d-1)(d+1),Q)=1, since M=1 mod every p<r. It survives the next mask as well iff r does not divide d, since M=0 mod r.

For r+1<=d<=r^2-2, both d-1 and d+1 are in [r,r^2-1]. An integer in this range coprime to Q is prime: if composite, its least prime factor is <r. Thus, in this window, the next-stage survivors are exactly the centers of twin-prime pairs (d-1,d+1) with d>=r+1 and r not dividing d. These primes are not the actual Goldbach endpoints M+-d; they describe the prefix residue geometry.

Consequently the following uniform local-repair assertion would imply infinitely many twin primes: for every sufficiently large prime r and each physically admissible prefix with a surviving d0 removed by r, there exists a next-stage survivor within distance r^2-2 of d0. Apply the assertion to the constructed centers, where d0=0, and obtain a twin pair with smaller prime >=r for arbitrarily large r. Even the assertion restricted to just these CRT centers would suffice. This is an implication, not a proof of equivalence to the twin-prime conjecture and not a demonstration that every direct witness method must imply twins. In particular a global repair anywhere in [0,L] need not lie in this special short window.

The connection is consistent with the known paired-Jacobsthal literature: Ziller and Morack, Divisibility in paired progressions, Goldbach's conjecture, and the infinitude of prime pairs (2017), https://arxiv.org/abs/1706.00317, whose abstract identifies a conjectural upper bound sufficient for Goldbach and fixed even prime gaps. We use the elementary CRT construction above, not that conjectural upper bound. No literature novelty claim.

## 4. Exact example audit

For primes r in {5,7,11,13,17,19,23,31,47,71,97}, calculate Q and k by BigInt, set M=1+(r+k)Q, and add rQ once if M<2r^2 (all listed examples satisfy M>=2r^2 after the rule). Compute the first positive prefix survivor and the first next-stage survivor by exact checks of (1+-d) mod p for p<r, and d mod r. For every listed input independently verify the CRT conditions and that no positive d<=r survives the prefix using actual M modulo p. These are intentionally constructed inputs, not random samples or verification of final Goldbach endpoints.

| r | N | first positive prefix distance | first positive next-stage distance | associated twin pair |
|---:|---:|---:|---:|---|
| 5 | 110 | 6 | 6 | 5,7 |
| 7 | 602 | 12 | 12 | 11,13 |
| 11 | 8822 | 12 | 12 | 11,13 |
| 13 | 106262 | 18 | 18 | 17,19 |
| 17 | 1141142 | 18 | 18 | 17,19 |
| 19 | 20420402 | 30 | 30 | 29,31 |
| 23 | 504383882 | 30 | 30 | 29,31 |
| 31 | 569333004242 | 42 | 42 | 41,43 |
| 47 | 1334441655830343062 | 60 | 60 | 59,61 |
| 71 | 2184613391200314241534387022 | 72 | 72 | 71,73 |
| 97 | 6750322698562136418864752678785760042 | 102 | 102 | 101,103 |

Reproduction (JavaScript; executed):
```js
const primes=[];
for(let n=2;n<=101;n++)if(!primes.some(p=>p*p<=n&&n%p===0))primes.push(n);
const rows=[];
for(const r of [5,7,11,13,17,19,23,31,47,71,97]){
  const ps=primes.filter(p=>p<r);
  const Q=ps.reduce((a,p)=>a*BigInt(p),1n);
  let k=0n;while((1n+k*Q)%BigInt(r)!==0n)k++;
  let M=1n+(BigInt(r)+k)*Q;
  if(M<2n*BigInt(r)**2n)M+=BigInt(r)*Q;
  let first=null,first2=null;
  for(let d=1;d<=r*r-2;d++){
    if(ps.some(p=>(1+d)%p===0||(1-d)%p===0))continue;
    if(first===null)first=d;
    if(d%r!==0){first2=d;break}
  }
  if(first===null||first2===null)throw Error("no witness "+r);
  for(let d=1;d<=r;d++)
    if(!ps.some(p=>(M+BigInt(d))%BigInt(p)===0n||
      (M-BigInt(d))%BigInt(p)===0n))throw Error("unexpected survivor");
  rows.push({r,N:(2n*M).toString(),firstBefore:first,firstAfter:first2,
    pair:[first2-1,first2+1],
    valid:ps.every(p=>M%BigInt(p)===1n)&&M%BigInt(r)===0n});
}
console.log(rows);
```

## 5. Return decision

Local repair of fixed radius is refuted, and uniform radius r^2-2 repair contains a twin-prime existence problem. This gives a reason not to spend further rounds assuming a local repair invariant. General global witness construction remains unproved, not refuted. The prior infinite gcd theorem, restricted transfer and finite audits remain valid. Park this direct repair branch and the currently explored square-difference route; return through R.2.5.4.4 to R.2.5.4, where the next sibling R.2.5.4.5 can address a different non-collapse mechanism. Reopen geometry if an independent global finite witness construction becomes available; do not conflate the short-window obstruction with global nonemptiness. No Goldbach or twin-prime proof claimed.
