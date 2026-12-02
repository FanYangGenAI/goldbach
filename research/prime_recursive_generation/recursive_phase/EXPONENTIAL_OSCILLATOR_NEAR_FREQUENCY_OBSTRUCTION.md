# R.2.5.8.4.6.5.5 — Near-frequency and full first-harmonic obstruction

Date: 2026-12-02. Root R; parent R.2.5.8.4.6.5. Branch gb/smooth-exponential-oscillators. Baseline 7c93b61 (v1.31).
Status: uniform reciprocal-prime Gram bounds, upper-half band asymptotic flatness, and full-cutoff first-harmonic obstruction PROVED. Numerical audits EXPERIMENT. General all-harmonic/joint certificate OPEN. No Goldbach proof or novelty claim.

## 1. Model and exact two-frequency calculation (.5.5.1, PROVED)

Use EXPOSC, ROUND, SPATIAL, JOINTFREQ: N=2M>=8, z=floor(sqrt N), L=M-z-1, E=sum_{r<=z} H_r, mu_y=2sum_{r<=y}1/r, P_y=number of primes <=y. All prime sums restricted to primes. Write the exact continuous Fourier coefficients of E as a_nu and W_L(f)=exp(pi i L f)sinc(Lf).

For two distinct real frequencies f1,f2, set t=f2-f1, b=W_L(t), h=sum_nu a_nu W_L(nu+t), and m=L^-1 integral_0^L E. Then B=[[1,b],[conj(b),1]] and H=[[m,h],[conj(h),m]]. With c=h-mb and D=1-|b|²>0, the lower generalized eigenvalue is

\[
\lambda_- =m+\frac{-\Re(c\bar b)-\sqrt{\Re(c\bar b)^2+D|c|^2}}{D}.
\]

This follows from det(H-lambda B)=(m-lambda)^2-|h-lambda b|². The weight |psi|² for this pair depends only on the frequency difference. In particular adjacent large-prime reciprocals have gap at least 2/z² (odd primes); their normalized gap L*|t| is not arbitrarily small as N grows. If |t|=O(1/N), the primitive estimate in section 3 already gives a vanishing energy gain for pairs, independently of the numerical audit.

## 2. Uniform Gram conditioning for signed reciprocals (.5.5.2, PROVED)

Let T be ANY subset of primes 5<=r<=z, and S={+1/r,-1/r:r in T}. We prove that for all sufficiently large even N, the normalized Gram matrix B on [0,L] satisfies

\[
b_0 I\preceq B\preceq b_1 I,\qquad b_0=1/20,\quad b_1=3.
\]

Use normalized triangular weight w_l(x)=2(1-2|x-L/2|/l)_+ on an interval of length l centered at L/2. Its integral is l and its normalized Fourier transform is exp(pi i L f)sinc²(l f/2), by convolution of two equal box functions. For l=L its weight is at most 2 on the physical interval. Its weighted normalized Gram matrix G_l has diagonal 1.

For frequencies with the same sign, |1/r-1/s|>=|r-s|/z². All primes in T lie in residues 1 or 5 modulo 6. For fixed r, the sum over all other possible integers s in those classes is bounded by

\[
\sum_{s\ne r,\ (s,6)=1}\frac1{(r-s)^2}
=2\sum_{j\ge1}(6j)^{-2}+\sum_{j\in Z}(6j+2)^{-2}
=\frac{5\pi^2}{108}.
\]

The sum is over the entire integer line (the shift 2 may be replaced by -2). The last equality uses the same csc² partial-fraction identity as SUBLEVEL. Thus the same-sign off-diagonal absolute row sum for G_L is at most rho=5 z^4/(27 L²), tending to 20/27. Opposite-sign gaps are >=2/z; their row contribution is at most z^3/(pi² L²)=o(1). By the Hermitian row sum bound, G_L>= (1-rho-o(1))I; since w_L<=2, B>=G_L/2. For l=2L the extended weight is at least 1 on [0,L]; integrating over the extended interval gives B<=2G_{2L}. The row bounds above divide by 4, so B<=(2+rho/2+o(1))I. These yield the stated b_0,b_1 for all sufficiently large N, uniformly in T and M. The proof applies to the full signed reciprocal family, not just adjacent pairs.

## 3. Upper-half band asymptotic flatness (.5.5.3, PROVED)

Take T={r prime:z/2<=r<=z, r>=5}, S as above, and any nonzero psi=sum_{f in S} c_f exp(2pi i f x). Let D=|S|<=2P_z. With w=|psi|², the Gram bounds give

\[
\frac{w(L)}{\int_0^L w}\le\frac{D}{b_0 L},\qquad
\frac{\int_0^L |w'|}{\int_0^L w}
\le 2\frac{\|\psi'\|_2}{\|\psi\|_2}
\le \frac{8\pi}{z}\sqrt{b_1/b_0}.
\]

The derivative bound follows by applying the upper Gram bound to the coefficients 2pi i f c_f and the lower bound to c, using |f|<=2/z. From SPATIAL, each primitive integral_0^x(H_r-2/r) has absolute value <=2. Integration by parts, with absolute values, implies uniformly over the entire trial space

\[
\left|\frac{\int_0^L E w}{\int_0^L w}-\mu_z\right|
\le 2P_z\left(\frac{2P_z}{b_0 L}+\frac{8\pi}{z}\sqrt{b_1/b_0}\right)=o(1).
\]

Here P_z/z->0 follows even without the prime number theorem: for fixed cutoff Y, all primes >Y avoid the forbidden zero residues modulo each prime <=Y, so limsup P_z/z<=prod_{r<=Y}(1-1/r), tending to zero by divergence of the reciprocal prime sum. Since L~z²/2, both terms vanish. Hence every normalized weight in the upper-half reciprocal family gives energy mu_z+o(1), uniformly, including the best possible interference combination. In particular its minimum diverges and the improvement over the unweighted mean is o(1), because the unweighted mean differs from mu_z by <=2P_z/L. This is stronger than the pair experiment, but it does NOT apply to large-prime high harmonics j/r or their general combinations.

## 4. Full-cutoff first-harmonic obstruction (.5.5.4, PROVED)

Let S_z={0} union {±1/r:r<=z}. We prove its finite-window Rayleigh minimum tends to infinity. This covers the full cutoff, unlike SPATIAL's small-prime single-body result, but is limited to first harmonics.

Fix an arbitrary cutoff y>=5. Choose a much larger fixed R>=y (independent of N), to be specified. Split S_z into A={0,±1/r:r<=R} and C={±1/r:R<r<=z}. Use U_y=sum_{r<=y}H_r, so E>=U_y.

For A, as N->infinity, finite-window Gram and U_y energy matrices tend in norm to their full-period counterparts on Q_R=prod_{r<=R} r, uniformly in M: every nonzero frequency is a fixed rational and its normalized integral tends to zero, and the Fourier coefficients are uniformly bounded. The full-period Gram is I. By the same arrowhead argument as SPATIAL §3, its U_y energy matrix is bounded below by (mu_y-1-sqrt(2mu_y))I. Indeed diagonal nonconstant blocks for primes <=y contain a PSD local compression plus (mu_y-2/r)I; those for primes >y are simply mu_y I. Different prime blocks do not couple. Constant-to-prime couplings have squared norm <=2mu_y by Parseval and H_r²<=2H_r. Thus for any fixed y with mu_y sufficiently large, the finite A block satisfies H_A>= (mu_y-2-sqrt(2mu_y)) B_A for all sufficiently large N.

For C use uniform Gram bounds from §2. The preceding derivative and endpoint estimate, now with |f|<=1/R and D<=2P_z, gives

\[
\frac{\int U_y|\psi_C|^2}{\int|\psi_C|^2}
\ge \mu_y-2P_y\left(\frac{2P_z}{b_0 L}+
\frac{4\pi}{R}\sqrt{b_1/b_0}\right).
\]

Choose R large enough (for this fixed y) that the second contribution is <=1/2. The first tends to zero with N. Thus H_C>=(mu_y-1)B_C for sufficiently large N.

For cross-block entries in either B or H(U_y), any frequency in the integral is f_C-f_A+nu, where nu=0 or j/t, t prime <=y. Its reduced denominator is divisible by the prime s>R from f_C=±1/s: the other summands have denominators prime to s. It is nonzero and its denominator is at most R y z (use 1 for a zero term). Therefore its normalized integral has absolute value <=R y z/(pi L). The total absolute Fourier coefficients of U_y are <=2P_y, so the energy cross-block maximum entry is O_{R,y}(z/L). The Gram cross entries satisfy the same bound. Since A has fixed dimension and C dimension <=2z, the operator norms of both cross blocks are O_{R,y}(z^(3/2)/L)=o(1) by the Frobenius norm bound.

The block diagonal Gram has a uniform positive lower bound (A tends to I, C has b_0). Thus the full Gram remains uniformly positive definite, and the cross errors change the lower Rayleigh estimate by o(1) for fixed y,R. Consequently

\[
\liminf_{N\to\infty}\lambda_{\min}(H(E),B)
\ge\mu_y-2-\sqrt{2\mu_y}.
\]

Choose y arbitrarily large, using divergence of sum 1/r, to conclude lambda_min->+infinity. This is uniform in even N; it assumes no legal point or prime pair. The order of choices is y fixed, R fixed depending on y, then N->infinity, then y arbitrarily large. This does NOT establish a rate, an effective crossover, or an obstruction for all higher harmonics or mixed-denominator bases.

## 5. Exploratory numerical audits (.5.5.5, EXPERIMENT)

For each N use all adjacent pairs in the prime set [z/2,z] with r>2, and choose the largest computed energy decrease among these pairs. This selection uses no prime-pair witnesses but is an exploratory best-of-pairs comparison. Use analytic Fourier integrals and the closed two-frequency eigenvalue formula in §1. Floating point only (no interval certification).

| N | pairs | best adjacent r,s | unweighted mean m | m-lambda_- |
|---:|---:|---|---:|---:|
|100|1|5,7|2.3358013245|.0253281536|
|1000|4|23,29|3.1315200709|.0007934104|
|10000|9|59,61|3.6055417677|.0001268972|
|100000|27|239,241|4.0449536093|.0001137194|
|1000000|72|853,857|4.3961487876|.0000129881|

Number of pairs with L*|gap|<=2: 0,1,1,5,5. No pair passed the threshold 1. At N=1e6 the best of those near pairs is 809,811, gain .0000128373. The maximum gains need not be monotone for arbitrary inputs.

Second check: for all signed reciprocal frequencies with 5<=r<=z, evaluate triangular Gram max off-diagonal row sum g on [0,L] and the extended triangular max row sum h on length 2L. These give lower/upper Gram bounds (1-g)/2 and 2(1+h); they are not measured eigenvalues.

| N | dimension | g | lower | upper |
|---:|---:|---:|---:|---:|
|100|4|.0147564|.4926218|2.0193738|
|1000|18|.3901407|.3049296|2.0171927|
|10000|46|.0836300|.4581850|2.0202688|
|100000|126|.4364426|.2817787|2.1059769|
|1000000|332|.2470833|.3764583|2.1125700|

Reproduction (JavaScript, executed):
```js
const P=[];for(let n=2;n<=1000;n++)
 if(P.every(p=>p*p>n||n%p!==0))P.push(n);
function audit(N){
 let M=N/2,z=Math.floor(Math.sqrt(N)),L=M-z-1,
 ps=P.filter(r=>r<=z),big=ps.filter(r=>r>=z/2&&r>2),modes=[];
 for(let r of ps){
  modes.push([0,2/r]);
  for(let j=1;j<r;j++){
   let a=2/r*(1-j/r)*Math.cos(2*Math.PI*j*(M%r)/r);
   modes.push([j/r,a],[-j/r,a]);
  }
 }
 function W(f){let t=L*f;
  if(Math.abs(t)<1e-12)return [1,0];
  let v=Math.sin(Math.PI*t)/(Math.PI*t);
  return [v*Math.cos(Math.PI*t),v*Math.sin(Math.PI*t)];
 }
 function H(f){let re=0,im=0;
  for(let [v,a] of modes){let w=W(v+f);re+=a*w[0];im+=a*w[1]}
  return [re,im];
 }
 let mu=H(0)[0],rows=[];
 for(let i=1;i<big.length;i++){
  let r=big[i-1],s=big[i],f=1/r-1/s,b=W(f),h=H(f),
  c=h.map((x,i)=>x-mu*b[i]),dot=c[0]*b[0]+c[1]*b[1],
  D=1-b[0]**2-b[1]**2,
  lam=mu+(-dot-Math.sqrt(dot*dot+D*(c[0]**2+c[1]**2)))/D;
  rows.push({r,s,Lf:L*f,gram:1-Math.hypot(...b),lambda:lam,gain:mu-lam});
 }
 return {N,L,mu,pairs:rows.length,best:rows.reduce((a,b)=>a.gain>b.gain?a:b),
 near:rows.filter(r=>r.Lf<=2).length};
}
const sinc=t=>Math.abs(t)<1e-12?1:Math.sin(Math.PI*t)/(Math.PI*t);
for(let N of [100,1000,10000,100000,1000000]){
 console.log(audit(N));
 let z=Math.floor(Math.sqrt(N)),L=N/2-z-1,ps=P.filter(r=>r>=5&&r<=z),
 fs=[...ps.map(r=>1/r),...ps.map(r=>-1/r)],g=0,h=0;
 for(let a of fs){let s=0,t=0;for(let b of fs)if(a!==b){
  s+=sinc(L*(a-b)/2)**2;t+=sinc(L*(a-b))**2;
 }g=Math.max(g,s);h=Math.max(h,t);}
 console.log({N,D:fs.length,g,lower:(1-g)/2,upper:2*(1+h)});
}
```

## 6. Decision and next question (.5.5.6, OPEN)

Park the full-cutoff first-harmonic family: proved obstruction, not merely insufficient numerical performance. Retain the general spatial certificate. Remaining high harmonics have physical frequencies of order one even for large primes. Unlike 1/r, these can couple to small-prime oscillations; clusters around j/r≈a/q can have nontrivial arithmetic phase relationships. Explore high-harmonic resonant clusters with a low-frequency envelope only if an independent estimate controls their coupling to the full energy. Distinguish one-carrier envelopes from genuine multiple-carrier interference; no assumed phase alignment or localization at known witnesses. If no mechanism yields an independent upper bound below 1, return to R.2.5.8.4.6 and reassess the spatial approach rather than continue expanding arbitrary trial spaces. No universal nonemptiness proof.
