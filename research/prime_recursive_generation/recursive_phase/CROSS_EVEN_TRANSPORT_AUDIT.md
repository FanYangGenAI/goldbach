# R.2.5.4.5 — Cross-even common-endpoint transport audit

Date: 2026-11-29. Root R: strong Goldbach. Parent R.2.5.4.
Decision: NO-GO for universal common-endpoint transport between consecutive evens; general cross-N methods remain open.

## 1. Objective

After parking the single-N local-repair route, investigate whether a representation of one even number can provide a representation of a neighboring even number by retaining one prime endpoint. Use pure periodic masks with a fixed common cutoff; for actual prime-pair examples require all endpoints to exceed the larger square-root cutoff. The aim is an independent implication, not a retrospective matching of known prime pairs.

## 2. Exact local obstruction (proved, .5.1)

Let N_1,...,N_k be even integers, t>=2 a cutoff, and Q=prod_{p<=t}p. A shared endpoint a must satisfy, for each prime p<=t,

 a not in {0,N_1,...,N_k} mod p.

Define nu_p^* as the number of distinct residues in this set. CRT gives exactly prod_{p<=t}(p-nu_p^*) legal residue classes modulo Q. If any nu_p^*=p, the common endpoint is impossible even on the infinite periodic domain. Otherwise the infinite-period density is positive but says nothing about the physical interval.

For N_1=N and N_2=N+2, p=3 gives nu_3^*=3 iff N=2 mod 3. Therefore for every such even N, no common prime endpoint can be used when all three endpoints exceed 3. This is an obstruction to universal transport even if both individual Goldbach representations exist. The exceptional small prime 3 must not be ignored when discussing unrestricted Goldbach, but it is outside the project's physical pure-mask domain for these inputs.

For a block of three consecutive even integers, their residues cover all classes mod3, so a single common endpoint with all three complements >3 is impossible for every block. For shifts divisible by 3 this particular obstruction disappears; it is not a proof of existence.

## 3. Fixed-gap prime-pair implication (proved, .5.2)

Suppose a fixed positive integer h has common-endpoint representations

 N=a+b, N+2h=a+c,

with a,b,c primes in the physical common interior (all >floor(sqrt(N+2h))) for an unbounded sequence of N. Then c-b=2h and b grows without bound. Thus there are infinitely many prime pairs of gap 2h. For h=1 this is the twin-prime conjecture. For other specific gaps it is a fixed-gap prime-pair problem. A positive density of common-endpoint residue classes does not bypass this requirement. This implication does not refute all cross-N transports; it identifies the cost of keeping an endpoint fixed.

## 4. Exact finite audit (.5.3)

For N=100,102,...,20000 use a common safe interval z+1<=a<=N-z-1 with z=floor(sqrt(N+2)). Count the ordered shared endpoint a for which a, N-a, N+2-a are all prime by exact Eratosthenes sieve. All endpoints exceed z. The interval fits both physical pure-mask domains.

| N mod3 | tested | positive shared endpoints | zero | minimum positive count |
|---:|---:|---:|---:|---:|
| 0 | 3317 | 3317 | 0 | 3 |
| 1 | 3317 | 3317 | 0 | 2 |
| 2 | 3317 | 0 | 3317 | n/a |

Total 9951 inputs. First zero at N=104. The zero class is a theorem; the positive classes are only finite observations. No final-state experiment can prove a universal transport construction. Reproduction (executed JavaScript):

```js
const max=20002,P=new Uint8Array(max+1);P.fill(1,2);
for(let p=2;p*p<=max;p++)if(P[p])
  for(let n=p*p;n<=max;n+=p)P[n]=0;
let out=[0,1,2].map(residue=>({residue,cases:0,positive:0,zero:0,minPositive:null,exampleZero:null}));
for(let N=100;N<=20000;N+=2){
  const z=Math.floor(Math.sqrt(N+2));let c=0;
  for(let a=z+1;a<=N-z-1;a++)if(P[a]&&P[N-a]&&P[N+2-a])c++;
  let o=out[N%3];o.cases++;
  if(c){o.positive++;if(o.minPositive===null||c<o.minPositive)o.minPositive=c}
  else{o.zero++;if(o.exampleZero===null)o.exampleZero=N}
}
console.log(out);
```

## 5. Return decision and next research choice

Park direct common-endpoint transport and return to R.2.5.4. Cross-N averaging by itself is not sufficient: the classical almost-all Goldbach theorem leaves possible isolated exceptions (see J. Pintz, Landau's problems on primes, https://www.numdam.org/item/10.5802/jtnb.676.pdf; also 2026 review https://arxiv.org/abs/2607.27282). No claim about the best currently known quantitative exponent is needed.

A distinct next feasibility question is whether a hypothetical first failure at one even N forces a large set of other failures through an arithmetic structure, sufficient to contradict an established exceptional-set bound. Such propagation is not established here and must be proved without assuming Goldbach; merely sharing periodic local masks only yields periodicity at a fixed cutoff, not propagation of actual Goldbach failures. If no independent mechanism is found, return to R.2.5 or R.2 and reassess the main direction, rather than invent more local variants. No Goldbach proof or claim that all joint research is impossible.

User collaboration decision: proceed autonomously on technical branches, report concise GO/NO-GO assessments with key evidence, status and adjustment; preserve complete mathematical details and reproducible evidence in repo. User does not need to review each technical derivation. This does not mean continuous background execution.
