# R.2.5.8.4.5.5 — Polynomial filters and the fixed-degree obstruction

Date: 2026-12-02. Branch gb/smooth-exponential-oscillators. Root R; parent R.2.5.8.4.5. Baseline d3d3a0a.
Status: exact filter criterion and finite-window fixed-degree obstruction PROVED; numerical feasibility at small degree EXPERIMENT; growing-degree independent certificate OPEN. No proof of Goldbach or novelty claim.

## 1. Polynomial certificate (.5.5.1, PROVED)

Use E from EXPOSC, ROUND and SUBLEVEL, N=2M>=8, z=floor(sqrt(N)), L=M-z-1>=1. All primes r<=z. For any real nonzero polynomial p let
\[
\Lambda_k(N)=\min_{\deg p\le k,\ p\ne0}\frac{\int_0^L E(x)p(E(x))^2\,dx}{\int_0^L p(E(x))^2\,dx}.
\]
E is nonconstant since at least the r=2 frequency is present and distinct from other prime frequencies, so the denominator is positive for nonzero p. The minimum is the smallest generalized eigenvalue of the moment matrices G_ij=mu_(i+j), H_ij=mu_(i+j+1), i,j=0..k, where mu_j=L^-1 integral E^j. Equivalently it is the smallest eigenvalue of the Jacobi matrix of multiplication by E compressed to degree<=k in an orthonormal polynomial basis. If Lambda_k<1 then the integral of (1-E)p(E)^2 is positive, so E<1 somewhere; ROUND gives a legal integer. Scaling p by a sufficiently small nonzero constant so that |p(u)|<=1 on [0,1] turns (1-u)p(u)^2 into a global minorant of (1-u)_+ on u>=0, without affecting the sign of its integral. The certificate is sufficient, not an a priori bound.

The moments can in principle be integrated exactly by expanding the additive Fourier spectrum: a term at frequency f integrates to L for f=0 and (exp(2pi i f L)-1)/(2pi i f) otherwise. Powers of E reintroduce mixed frequencies, despite the sparse spectrum of E itself. No efficient independent uniform evaluation of high powers is claimed.

## 2. Finite-window fixed-degree obstruction (.5.5.2, PROVED)

For each fixed k>=0 we prove Lambda_k(N)->infinity as even N->infinity. The statement holds on the actual physical interval, not merely the full CRT period.

Fix an even integer D>=2k+4 and alpha=1/(4D), y=N^alpha. For sufficiently large N, 2<=y<=z. Split E=U+V, where U is the sum of H_r over r<=y and V over y<r<=z.

### 2a. Uniform large-prime bound
For x in [0,L], choose a nearest integer n in [0,L] and write x=n+t, |t|<=1/2. The exact SUBLEVEL interpolation gives
\[
V(x)=\sum_{j\in Z} m_{>y}(n+j)\operatorname{sinc}^2(t-j),
\]
where m counts both endpoint divisibilities. For |j|<=z the endpoints M±(n+j) are positive integers <=N-1. Each has fewer than 1/alpha distinct prime factors >N^alpha, since their product cannot exceed N. Therefore m<=2/alpha on this near range. The cardinal weights sum to 1. For |j|>z, m<=2z always, including zero endpoints, and sinc²(t-j)<=4/(pi² j²). Since sum_{|j|>z}j^-2<=2/z,
\[
0\le V(x)\le 2/\alpha+16/\pi^2
\]
uniformly in x and N. This estimate requires no legal point.

### 2b. Conditional finite-window moments of the prefix
Decompose x=d+s, d uniform on {0,...,L-1}, s in [0,1), so integration over s recovers normalized physical interval integration. For fixed s compare U(d+s) to independent variables X_r=H_r(B_r+s) where each B_r is uniform modulo r. The local mean is 2/r: summing K_r over a complete set of integer residues at any real shift gives 1 by its finite Fourier expansion. Thus the independent sum has mean mu=2 sum_{r<=y}1/r, diverging by Euler's reciprocal-prime theorem. Write sigma_s²=sum Var(X_r). Since 0<=X_r<=2, sigma_s²<=2mu. For every r, choose one residue B_r with circular distance of M-B_r-s to a multiple of r at most 1/2. Then the corresponding K_r is at least 4/pi² by sin(pi t)>=2t on [0,1/2] and |sin u|<=|u|. Thus E X_r²>=16/(pi^4 r), and Var X_r>=16/(pi^4 r)-4/r². For r>=53 this is >=8/(pi^4 r). Hence sigma_s² is bounded above and below by positive constants times mu for sufficiently large N, uniformly in s,M.

Expand U^j for j<=D into ordered prime tuples. Each term is bounded by 2^j and has integer-d period q equal to the product of its distinct primes, q<=y^j. Its complete-period mean agrees with the independent model by CRT (repeated primes use the same B_r). The difference between the average over d=0,...,L-1 and that mean is at most 2^j q/L by splitting into complete periods and a remainder. There are at most y^j tuples. Consequently each raw moment differs from the independent model by O_D(y^(2D)/L)=O_D(N^-1/2), uniformly in s. Centering at mu costs at most O_D((1+mu)^D), which is polylogarithmic using the harmonic sum bound. The error still tends to zero.

### 2c. Uniform normalized moment limit
For the independent model, centered summands Y_r=X_r-E X_r satisfy |Y_r|<=2, and E|Y_r|^j<=2^(j-2) Var X_r for j>=2. Expand centered moments of the sum by partitions of index positions. Terms with singleton blocks vanish. Pair blocks give Gaussian moments after dividing by sigma_s^j: the sum over distinct prime indices differs from the unrestricted product of variance sums by O_D(sigma_s^(j-2)) because the individual variances are bounded. Terms with a block of size>=3 contain at most (j-1)/2 blocks, and their total absolute contribution is O_D(sigma_s^(j-1)) or smaller. Odd moments tend to zero. Thus the standardized moments through D converge uniformly to standard Gaussian moments. By 2b the same holds for (U-mu)/sigma_s on the finite interval conditional on s.

Adding V changes the normalized variable by at most (2/alpha+16/pi²)/sigma_s, tending uniformly to zero. By binomial expansion and the uniformly bounded even D-th moment of the prefix, the conditional moments of W=(E-mu)/sigma_s through order D-1 also converge uniformly to the Gaussian moments. No assumption about C or the full-period distribution of all primes is used.

### 2d. Rayleigh lower bound
For fixed k, in the basis 1,W,...,W^k the conditional Gram matrix G_s converges uniformly to the positive definite standard Gaussian moment matrix. Positive definiteness follows because a nonzero polynomial cannot vanish almost everywhere for the Gaussian density. The corresponding signed matrix B_s with entries E_d[W^(i+j+1)] remains uniformly bounded. Thus for every polynomial q of degree<=k, even if its coefficients depend on N,M,s,
\[
\frac{E_d[W q(W)^2]}{E_d[q(W)^2]}\ge -C_k
\]
whenever the denominator is nonzero, for sufficiently large N, uniformly in s. Apply to q(w)=p(mu+sigma_s w). Hence the conditional expectation of (E-mu+C_k sqrt(2mu))p(E)^2 is nonnegative, using sigma_s<=sqrt(2mu). Integrate over s. This proves
\[
\Lambda_k(N)\ge \mu-C_k\sqrt{2\mu}\longrightarrow+\infty.
\]
This is a genuine asymptotic obstruction for fixed degree, including coefficients chosen separately for each N. It supplies no explicit effective crossover N_k or quantitative degree growth rate; constants depend on k.

### 2e. Corollary for all fixed-degree polynomial minorants
Fix any degree bound D0 and choose k with 2k+1>=D0. For large enough N the (k+1)-node Gaussian quadrature of the probability measure induced by E(x) on the physical interval has all nodes >1: the nodes are the eigenvalues of the above compressed multiplication matrix, whose smallest is Lambda_k. For completeness, the monic orthogonal polynomial of degree k+1 has these roots, by the three-term recurrence; the recurrence has positive off-diagonal coefficients, so the roots are simple. Divide any polynomial of degree<=2k+1 by this orthogonal polynomial; its quotient has degree<=k, hence the integral equals that of the remainder. Interpolating the remainder at the roots gives exact quadrature. The weights are positive because each Lagrange basis polynomial l_i satisfies integral l_i=integral l_i² (their difference vanishes at the roots, and its quotient has degree<=k). Weights sum to 1. Nodes are in the range of E by the Rayleigh principle. Thus any polynomial P of degree<=D0 with P(u)<=(1-u)_+ on the range of E (or on all u>=0) has nonpositive integral, since P is nonpositive at each node. This excludes every fixed-degree scalar polynomial minorant, not just the square-filter family. It does not exclude growing-degree, nonpolynomial, d-dependent or other analytic methods.

## 3. Numerical audit (.5.5.3, EXPERIMENT)
Sample x=(j+1/2)/s, j=0,...,Ls-1 (midpoint rule). For each r tabulate H_r on its r*s sample period and add. Use Lanczos three-term recurrence for diagonal multiplication by sampled E with initial uniform vector to obtain the Jacobi matrix. Smallest eigenvalue by Sturm-count bisection. No integer prime-pair support used. Sweep all 997 even N=8..2000 at 12 panels/unit, with threshold Lambda<1-1e-8 to exclude the parity-only mean equality rounding artifact at N=8. All pass by degree 3: first pass degree 1 for 12 inputs, degree 2 for 299, degree 3 for 686. Worst degree-3 value .8133544764 at N=1412. Selected inputs use 8 and 16 panels/unit, with similar first-pass values.

| N | mean | first-pass degree k | Lambda_k (16 panels/unit) |
|---:|---:|---:|---:|
| 100 | 2.335801336 | 2 | .736775832 |
| 1000 | 3.131520072 | 3 | .602270999 |
| 10000 | 3.605541768 | 3 | .900421493 |
| 100000 | 4.044953609 | 4 | .687658571 |
| 1000000 | 4.396148788 | 4 | .837841540 |

Floating-point quadrature and recurrence/eigenvalue computations are not rigorously error-enclosed; no verified integral signs or universal conclusion from these numerical values. The mathematical obstruction is independent of them.

Reproduction (JavaScript, executed algorithm):
```js
const P=[];
for(let p=2;p<=1000;p++)if(P.every(q=>q*q>p||p%q!==0))P.push(p);
function samples(N,s){
 let M=N/2,L=M-Math.floor(Math.sqrt(N))-1,x=new Float64Array(L*s);
 for(let r of P.filter(r=>r*r<=N)){
  let tab=Float64Array.from({length:r*s},(_,j)=>{
   let d=(j+.5)/s,a=M%r-d,b=M%r+d;
   let f=t=>(Math.sin(Math.PI*t)/(r*Math.sin(Math.PI*t/r)))**2;
   return f(a)+f(b);
  });
  for(let i=0;i<x.length;i++)x[i]+=tab[i%tab.length];
 }return x;
}
function calc(x,kmax){
 let n=x.length,v=new Float64Array(n).fill(1/Math.sqrt(n)),
  u=new Float64Array(n),w=new Float64Array(n),A=[],B=[],minima=[];
 function root(){
  let lo=-1,hi=Math.min(...A);
  for(let j=0;j<48;j++){
   let m=(lo+hi)/2,a=A[0]-m,c=+(a<0);
   for(let i=1;i<A.length;i++){
    if(Math.abs(a)<1e-14)a=-1e-14;
    a=A[i]-m-B[i-1]**2/a;c+=+(a<0);
   }
   if(c>0)hi=m;else lo=m;
  }return (lo+hi)/2;
 }
 for(let k=0;k<=kmax;k++){
  let a=0;for(let i=0;i<n;i++)a+=x[i]*v[i]*v[i];
  A.push(a);minima.push(root());let b=0;
  for(let i=0;i<n;i++){
   w[i]=(x[i]-a)*v[i]-(k?B[k-1]*u[i]:0);b+=w[i]*w[i];
  }
  b=Math.sqrt(b);B.push(b);if(b<1e-12)break;
  for(let i=0;i<n;i++)w[i]/=b;[u,v,w]=[v,w,u];
 }return minima;
}
let counts={},worst=null;
for(let N=8;N<=2000;N+=2){
 let a=calc(samples(N,12),4),k=a.findIndex(v=>v<1-1e-8);
 counts[k]=(counts[k]||0)+1;
 if(!worst||a[3]>worst.v)worst={N,v:a[3]};
}
console.log({counts,worst});
for(let N of [100,1000,10000,100000,1000000])
 console.log(N,calc(samples(N,8),8),calc(samples(N,16),8));
```

## 4. Next objective / exit (.5.5.4, OPEN)
Fixed-degree scalar polynomial area minorants are rigorously ruled out asymptotically. A growing degree may work but needs an independent finite-window moment estimate at increasing order, including control of mixed Fourier frequencies and rare low-energy values. The proof above establishes only fixed-order Gaussian moment convergence, not quantitative convergence for increasing order or a zero-mass estimate. Numerical low-degree success up to 1e6 is not evidence of a universal fixed bound. Next assess a growing-order filter or a different, spatially dependent certificate, compare with prior JOINT and sieve parity obstacles, and return to .8.4/.8 if the required moment orders reproduce the original unresolved arithmetic. Preserve the parallel earlier trigonometric branch.
