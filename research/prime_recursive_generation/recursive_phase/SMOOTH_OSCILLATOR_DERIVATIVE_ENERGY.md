# R.2.5.7.3 — Derivative-energy certificate for smooth oscillators

Date: 2026-12-02. Root R. Parent R.2.5.7.
Decision: GO for a localized energy certificate; direct whole-physical-window energy bound fails numerical feasibility. Full cutoff uniform positivity OPEN.

## 1. Model and exact sufficient condition (.7.3.1, PROVED)

Use the SMOOTH support-preserving model. Set N=2M, z=floor(sqrt(N)), L=M-z-1, and assume L>=1. For each prime r<=z set a_r=cos(2πM/r), h_r(x)=(cos(2πx/r)-a_r)/2, and H=prod h_r, F=H². Every integer d in [0,L] with H(d)!=0 gives a prime pair M±d, since both endpoints exceed z. Small endpoints and small N outside the domain need separate treatment.

For an interval I=[u,v] with integer endpoints 0<=u<v<=L, define

\[
\rho(I)=\frac{\int_I H'(x)^2 dx}{\pi^2\int_I H(x)^2 dx}.
\]

The denominator is strictly positive since H is a nonzero analytic function (its real zeros are all integer positions). If all integer samples in I vanish, on every unit interval [k,k+1] H belongs to the Dirichlet Sobolev space. The classical one-dimensional Dirichlet Poincare/Wirtinger inequality yields integral H'^2 >= pi² integral H² on that interval. Summing gives rho(I)>=1. Hence rho(I)<1 suffices to prove an integer survivor, as does min_{0<=k<L}rho([k,k+1])<1. The converse is not established. Continuous integral positivity alone is automatic, and does not prove integer survival. Reference for the inequality: https://academic.oup.com/imrn/article/2024/9/7914/7597823 (one-dimensional Wirtinger inequality); alternatively the elementary sine-series expansion on a unit interval gives the inequality directly.

A simple maximum-frequency argument does not give a universal derivative bound: H has possible frequencies sum j_r/r, j_r in {-1,0,1}; its largest absolute continuous frequency is sum 1/r, already >=1/2 with r=2 and greater if there are other primes. The Poincare threshold concerns the energy-weighted second moment, not the maximum frequency.

## 2. Exact full-period energy identity and uniform bound (.7.3.2, PROVED)

Let Q=prod_{r<=z}r. The local complex Fourier coefficients of h_r are -a_r/2 at 0 and 1/4 at each of ±1/r. The continuous sum frequencies are distinct: if sum(j_r-j'_r)/r=0, multiplication by Q and reduction mod each r imply j_r=j'_r for all r>=3 (difference magnitude<=2). Then equality over the reals also forces equality for r=2. This is for continuous Fourier series, not discrete frequencies modulo 1.

By Parseval on [0,Q], squared Fourier amplitudes factor. For a local probability distribution proportional to the squared coefficients, the mean of j_r/r is zero, and its variance equals 1/[r²(1+2a_r²)]. Therefore

\[
\rho([0,Q])=4\sum_{r\le z}\frac{1}{r^2(1+2a_r^2)}.
\]

The formula also applies to any finite set of distinct primes (empty sum for empty product). For r=2, a_r=±1 so the term before the factor 4 equals 1/12. For r=3, a_r is 1 or -1/2, so that term is <=2/27. For r>=5 use denominator >=r² and bound all remaining primes other than 5,7 by positive integers >1 coprime to 210:

\[
\sum_{r\ge5,\ r\text{ prime}} r^{-2}
\le 1/25+1/49+(\pi^2/9)(24/25)(48/49)-1.
\]

The equality for the coprime-integer sum follows from Euler's product for zeta(2) with factors for 2,3,5,7 removed. Consequently

\[
\rho([0,Q])\le4[1/12+2/27+1/25+1/49+(\pi^2/9)(24/25)(48/49)-1]
<0.996355<1.
\]

The decimal bound can be certified by pi<3.141593. This proves an energy obstruction to zero at every integer in a full period, independently of N and the number of primes. Full-period nonemptiness was already known by CRT. The theorem does not transfer automatically to physical [0,L], which is much shorter than Q. No novelty claim.

## 3. Exploratory numerical audit (.7.3.3, EXPERIMENT)

Computed continuous integrals by composite trapezoidal quadrature (16 panels per unit, with selected repetitions at 32). Normalize each h_r by its continuous RMS: multiplying all factors by constants does not change rho. Evaluate H and H' together via product rule recurrence, avoiding division at zeros. Inputs all even N=8..2000 inclusive (997 cases), full cutoff z, all midpoints included.

Whole physical interval passes rho<1 in 693/997, fails in 304/997. First observed failure N=128, rho approximately 1.09980445. Largest failing ratio in this sweep N=1562, 1.61789006. Minimum 1/3. For selected inputs:

| N | L | full-period exact-formula rho | physical rho (32 panels/unit) |
|---:|---:|---:|---:|
| 20 | 5 | .629630 | .585791 |
| 28 | 8 | .763972 | .663366 |
| 40 | 13 | .682963 | .664990 |
| 100 | 39 | .728889 | .677555 |
| 300 | 132 | .601834 | .549589 |
| 1000 | 468 | .762308 | 1.182796 |
| 3000 | 1445 | .673982 | .892711 |
| 10000 | 4899 | .813034 | 1.416086 |
| 30000 | 14826 | .648738 | .721909 |
| 100000 | 49683 | .790368 | 1.491782 |

N=128 was additionally checked with unnormalized h_r and 4096 panels/unit. S=integral H² approx .0142420477444, E=integral H'^2 approx .154592227765; E-pi²S approx .014028850666. For B=2π sum 1/r, absolute Fourier coefficient sum of H<=1, so ||H^(j)||_infty<=B^j. Thus ||(H²)''||<=4B² and ||(H'^2)''||<=4B^4. The composite trapezoidal discretization error bound for the margin is L(4B^4+4pi² B²)/(12*4096²)<.004798. This strongly supports failure of the whole-window criterion, with a discretization margin, but floating-point roundoff was not formally enclosed; it is an exploratory numerical finding, not a certified counterexample.

Localized test: for the same 997 inputs, evaluate rho for each unit interval and take its minimum. All 997 have a minimum<1. The maximum among the minima occurs at N=38, .58395923 (k=0). Selected N=1000,10000,100000 minima approximately .488892,.487925,.495579 respectively. All use 16 panels/unit. This is an adaptive scan of the physical window, not an independent analytic selection rule, and must not be promoted to a uniform theorem.

Reproduction (JavaScript; executed in this round):
```js
const ps=n=>{const a=[];for(let p=2;p<=n;p++)
  if(a.every(q=>q*q>p||p%q!==0))a.push(p);return a};
function check(N,s=16){
  const M=N/2,L=M-Math.floor(Math.sqrt(N))-1,
    P=ps(Math.floor(Math.sqrt(N))),
    A=P.map(r=>Math.cos(2*Math.PI*(M%r)/r));
  let E=0,S=0,ec=0,sc=0,min=Infinity,cell=-1,prevE=0,prevS=0;
  for(let j=0;j<=L*s;j++){
    const x=j/s;let h=1,dh=0;
    for(let i=0;i<P.length;i++){
      const r=P[i],a=A[i],ang=2*Math.PI*(x%r)/r,
        v=(Math.cos(ang)-a)/Math.sqrt(.5+a*a),
        dv=-(2*Math.PI/r)*Math.sin(ang)/Math.sqrt(.5+a*a);
      dh=dh*v+h*dv;h*=v;
    }
    const hh=h*h,dd=dh*dh;
    if(j){
      const ee=(prevE+dd)/2,ss=(prevS+hh)/2;
      E+=ee;S+=ss;ec+=ee;sc+=ss;
      if(j%s===0){
        const v=ec/sc/Math.PI**2;
        if(v<min){min=v;cell=j/s-1}ec=0;sc=0;
      }
    }
    prevE=dd;prevS=hh;
  }
  return {N,L,local:E/S/Math.PI**2,minCell:min,cell,
    period:4*P.reduce((s,r,i)=>s+1/(r*r*(1+2*A[i]*A[i])),0)};
}
let fails=0,cellFails=0,max=null;
for(let N=8;N<=2000;N+=2){
  const t=check(N);
  if(t.local>=1)fails++;
  if(t.minCell>=1)cellFails++;
  if(!max||t.minCell>max.minCell)max=t;
}
console.log({fails,cellFails,max,
  selected:[20,28,40,100,300,1000,3000,10000,30000,100000].map(n=>check(n,32))});
```

## 4. Next objective (.7.3.4, OPEN + ACTIVE)

Define the signed local defect e_k=integral_{k}^{k+1}(H'^2-pi² H²). A negative e_k certifies survival at one endpoint. The full-period negative average is exact, but the actual physical-window average may be positive. Seek an independent proof that there is some negative e_k inside [0,L], or develop a localized smooth test function and a uniform bound. Must not select the interval by first finding a known prime pair; a scan is only finite evidence. Consider the multiplicative and phase structure of H on short intervals, including the exact positions of zeros. If the argument only replaces the original finite-interval Fourier error with a similarly uncontrolled localized derivative error, return to .7.3 or .7.

Decision: NO-GO for a universal whole-physical-window ratio<1 as an immediate hypothesis (numerical counterevidence, not certified roundoff); GO for assessing localization. Root remains open. No proof of full Goldbach or literature novelty claimed.
