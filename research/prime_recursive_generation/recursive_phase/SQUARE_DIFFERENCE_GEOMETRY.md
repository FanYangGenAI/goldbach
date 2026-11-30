# R.2.5.4.4.5 — Squared-distance geometry and the gcd certificate

Date: 2026-11-29. Parent R.2.5.4.4 (new deletion constraints). Root R (strong Goldbach).
Status: exact local certificate, exact infinite-period invariant, finite audit; uniform finite-interval result OPEN.

## 1. Motivation and domain

Return from the parked tail-budget comparison to residue geometry. Let N=2M, z=floor(sqrt(N)), L=M-z-1, and S_r={d in [0,L] integers: all prime oscillators strictly below r have been passed}. Use pure masks and the same unordered pair domain as TAIL. Assume L>=0 and S_r nonempty. For a prime r the next mask removes d iff r divides M^2-d^2.

## 2. One-step gcd certificate (proved, .5.1)

Choose d0 in S_r and define

\[
H_r=\gcd_{d\in S_r}(d^2-d_0^2),\qquad
J_r=\gcd(H_r,M^2-d_0^2).
\]

Use gcd of all zeros =0, so singleton sets are included. H_r is independent of the reference point, since pairwise differences are differences of reference differences. Then

\[
S_{next}=\varnothing\iff r\mid J_r.
\]

In particular r not dividing H_r suffices for survival, independently of which forbidden square is M^2 mod r. Any subset of S_r can be used for this sufficient certificate. For two distinct nonnegative distances d1<d2, if d1+d2<r then both positive factors d2-d1 and d2+d1 are smaller than r; primality of r implies r does not divide their product. The same result holds whenever the two squared residues are different, regardless of their size.

The exact J test is another representation of the previous single-frequency annihilation fingerprint, not independent evidence for Goldbach. H is a stronger, forbidden-class-independent sufficient certificate, and can fail when the mask actually survives.

## 3. Full-period squared-difference gcd (proved, .5.2)

Let T be ANY finite set of sieving primes containing 2 and 3, and define the infinite periodic allowed set

\[
A_T(M)=\{d\in\mathbb Z:d\not\equiv \pm M\bmod p\text{ for all }p\in T\}.
\]

For the gcd H_infinity of all squared differences on this set, the following exact identity holds:

\[
H_\infty=h_2(M)h_3(M),\quad
h_2(M)=\begin{cases}8&2\mid M\\4&2\nmid M\end{cases},
\quad
h_3(M)=\begin{cases}3&3\mid M\\9&3\nmid M.\end{cases}
\]

Proof: the mask for 2 forces d odd if M even, so all squares equal 1 mod 8; otherwise d even and all squares equal 0 mod 4. The mask for 3 forces d nonzero mod 3 when 3 divides M, hence all squares equal 1 mod 3; otherwise d=0 mod 3 and all squares equal 0 mod 9. Thus h_2*h_3 divides every squared difference.

To show the powers of 2 are exact, use two allowed distances with residues 1 and 3 mod 16 when d must be odd, or 0 and 2 mod 8 when d must be even. Their squared differences have valuations exactly 3 or 2, respectively. CRT extends each of these assignments to simultaneous admissible residues at all other sieving primes. To show exact powers of 3, use 1 and 2 mod 9 in the nonzero case, or 0 and 3 mod 27 in the zero case; valuations are exactly 1 and 2, respectively. Again CRT provides extensions.

For any prime ell>=5, the set of squared residues modulo ell has (ell+1)/2>=3 values. If ell in T, the mask excludes only one squared value M^2, leaving at least two different squared values. If ell not in T, no such value is excluded. In either case CRT realizes two global allowed distances with distinct squared residues modulo ell. Hence no ell>=5 divides H_infinity. This proves the identity.

The result includes all integer translates of the complete periodic system. It is NOT a statement about a single finite period's representative list or the physical finite candidate interval. On any nonempty finite subset S of A_T(M), H_infinity divides H(S), but H(S) can acquire additional factors or become zero. A useful sufficient condition is that S_r contains enough witnesses for H_r to have no prime factors >=5. The required uniform finite-interval existence of those witnesses is not proved.

## 4. Exact finite audit (.5.3)

For N=8,10,...,20000 with composite midpoint and L>=0, independently filter every d in [0,L] by ascending prime oscillators up to sqrt(N). Compute gcds with integer Euclidean algorithm (squared distances and all intermediates in the tested range are exactly representable). Check r>=5, where the prefix includes 2 and 3.

8770 inputs; 196775 tested stages with r>=5. Nearest two-distance certificate passes 195613; nearest three (or all if fewer) passes 196774; all-distance H passes 196774. The exact J test passes all 196775. The unique H failure is N=28,r=5 with singleton d=3 and H=0; r does not divide M^2-3^2=187.

H equals the predicted infinite-system gcd in 196770/196775 stages. All five mismatches:

| N | r | finite H | infinite h2*h3 | number of distances | distances |
|---:|---:|---:|---:|---:|---|
| 28 | 5 | 0 | 72 | 1 | 3 |
| 50 | 7 | 108 | 36 | 2 | 6,12 |
| 52 | 7 | 216 | 72 | 2 | 3,15 |
| 56 | 7 | 144 | 72 | 2 | 9,15 |
| 68 | 7 | 216 | 72 | 2 | 3,15 |

The four nonzero exceptional gcds still have no prime divisor >=5. Example of two-distance certificate failure repaired by a third: N=54,r=7, first distances 4,10,14; H_two=84, H_three=gcd(84,180)=12. A finite observed absence of new prime factors is not a theorem.

Reproduction (JavaScript; no final-prime-pair counts used as certificate inputs):
```js
const P=new Uint8Array(20001);P.fill(1,2);
for(let r=2;r*r<P.length;r++)if(P[r])
  for(let j=r*r;j<P.length;j+=r)P[j]=0;
function gcd(a,b){a=Math.abs(a);b=Math.abs(b);
  while(b){const t=a%b;a=b;b=t}return a;}
let inputs=0,stages=0,match=0,two=0,three=0,full=0,exact=0,exceptions=[];
for(let N=8;N<=20000;N+=2){
  const M=N/2;if(P[M])continue;
  const L=M-Math.floor(Math.sqrt(N))-1;if(L<0)continue;
  inputs++;let ds=Array.from({length:L+1},(_,i)=>i);
  for(let r=2;r*r<=N;r++)if(P[r]){
    if(!ds.length)throw Error("empty prefix");
    if(r>=5){
      stages++;const a=ds[0]**2,
        h2=ds.length>1?ds[1]**2-a:0,
        h3=ds.length>2?gcd(h2,ds[2]**2-a):h2;
      let h=0;
      for(let i=1;i<ds.length;i++)h=gcd(h,ds[i]**2-a);
      const base=(M%2===0?8:4)*(M%3===0?3:9);
      if(h===base)match++;else exceptions.push({N,r,h,base,ds});
      if(h2%r!==0)two++;if(h3%r!==0)three++;
      if(h%r!==0)full++;if(gcd(h,M*M-a)%r!==0)exact++;
    }
    ds=ds.filter(d=>(M-d)%r!==0&&(M+d)%r!==0);
  }
}
console.log({inputs,stages,match,two,three,full,exact,exceptions});
```

## 5. Finite-interval transfer obstruction and return plan (.5.4)

Even with the same real midpoint geometry, the finite invariant need not hold on arbitrary short windows. For N=44, M=22, L=3 (shorter than the standard L=15), masks 2 and 3 leave only nonnegative d=3. The mask 5 kills that distance because 22+3=25. Both endpoints exceed sqrt(44). So full-period CRT invariance alone cannot establish the finite theorem.

For any finite set T, the choices of M mod p at distinct primes p are independent by CRT; sharing a midpoint does not by itself impose a relation between these local choices, unless the magnitude of M relative to the moduli is exploited. More concretely, if Q=prod_{p in T}p, every global translation that preserves the entire allowed residue set must be a multiple of Q: invariance under a nonzero translation modulo a prime would force its nonempty proper allowed set to be the whole group. CRT provides the projection onto each local set. A translation by Q does preserve the masks, and three points d,d+Q,d+2Q, if available inside the finite interval and r>=3 not in T, have distinct residues modulo r so cannot all be removed by the at-most-two forbidden classes. But Q quickly exceeds the actual interval. This does not establish an affordable uniform witness construction.

Next: seek a finite witness lemma for the physical interval [0,L] that guarantees r not dividing H_r, or directly excludes the exceptional forbidden square. Target is not to prove H_r=h2*h3 exactly (stronger than necessary and already false in four two-point examples); only exclude the next prime factor or handle exceptional support. A proof that initial H has no large prime factors only certifies each new mask separately on that initial support; it does not certify the intersection after multiple masks, because H can grow as support shrinks. Establish uniform witness production at every stage or a stronger invariant that persists under deletion. If no effective transfer is found, return to R.2.5.4.4 and then R.2.5.4 to avoid repeating the finite-interval bottleneck.

No claim of novelty in elementary CRT/gcd algebra; no proof of the uniform finite-interval theorem or Goldbach.
