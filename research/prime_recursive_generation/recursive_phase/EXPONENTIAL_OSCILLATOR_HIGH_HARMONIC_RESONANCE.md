# R.2.5.8.4.6.5.5.6 — High-harmonic resonance and finite-cluster obstruction

Date: 2026-12-02. Root R; parent R.2.5.8.4.6.5.5. Branch gb/smooth-exponential-oscillators. Baseline d06f83b (v1.32).
Status: explicit resonant-pair construction and asymptotic gain, finite-carrier-cluster obstruction PROVED; finite exploratory spectral comparisons EXPERIMENT; full distributed high-harmonic space OPEN. No Goldbach proof or novelty claim.

## 1. Exact resonance construction (.6.1, PROVED)

Use EXPOSC, ROUND, SPATIAL, NEARFREQ: N=2M>=8, z=floor(sqrt N), L=M-z-1, E=sum_{p<=z} H_p, mu_z=2 sum_{p<=z}1/p. All sums over sieving primes. W_L(f)=exp(pi i L f)sinc(Lf).
Take fixed prime q, and distinct primes r,s in [z/2,z], r,s !=q. For sufficiently large z set n=nearest integer to rs/q (ties round up), so n=rs/q+O(1). Then q n-rs is a nonzero integer of magnitude <=q/2. In particular n is coprime to r,s for r,s>q. Select unique j in {1,...,r-1} with js=n mod r, and set k=(js-n)/r. Since 0<n<rs, |k|<s and k!=0. Thus both signed harmonics are available and
\[
f=j/r-k/s=n/(rs)=1/q+\delta,\quad |\delta|\le1/(2rs).
\]
For q=2, n=(rs+1)/2, so delta=1/(2rs) exactly. This is arithmetic construction of a resonant *frequency difference*, not construction of a prime-sum witness.

## 2. Explicit two-frequency asymptotic gain (.6.2, PROVED)

Write E(x)=sum_nu a_nu exp(2pi i nu x) with a_0=mu_z and a_(±j/p)=2/p*(1-j/p)*cos(2pi j M/p), for 1<=j<p. Let m=normalized integral E, b=W_L(f), h=sum_nu a_nu W_L(nu+f), c=h-mb. By NEARFREQ, D=1-|b|² and gain m-lambda_- equals
\[
(\Re(c\bar b)+\sqrt{\Re(c\bar b)^2+D|c|^2})/D.
\]
For fixed q and f=1/q+delta as in §1, b=O_q(1/L). The mean satisfies |m-mu_z|<=2*pi_count(z)/L by the primitive bound in SPATIAL. The resonant term at nu=-1/q is exactly a_(-1/q) W_L(delta).
For all other nonzero modes nu=±j/p, the nonzero distance |nu+1/q| is at least 1/(pq) (also for p=q after excluding the resonant mode). Since |delta|=O(z^-2), for large z |nu+f|>=|nu+1/q|/2 uniformly in p<=z. For a fixed p the modes lie in an arithmetic grid of spacing 1/p. On either side of -1/q, the closest nonresonant mode is at distance >=1/(pq) and subsequent distances grow by at least 1/p. Thus the sum of reciprocal nonzero distances is O(p(q+log p)); since |a_nu|<=2/p, their contribution through |W_L(u)|<=1/(pi L |u|) is O_q((1+log p)/L). Summing over p<=z bounds the entire nonresonant error by O_q(z log z/L)=O_q(log z/z)=o(1). The zero mode cancels with mu_z b; subtracting m b instead adds o(1).
It follows uniformly in the admissible r,s and M that
\[
c=a_{-1/q}W_L(\delta)+O_q(\log z/z),
\qquad
m-\lambda_-=
\frac2q(1-1/q)|\cos(2\pi M/q)|\,|\operatorname{sinc}(L\delta)|
+O_q(\log z/z).
\]
The last step uses b=O_q(1/L), bounded c and the explicit two-frequency formula; the error bound is valid also when the resonant coefficient or sinc is small. For q=2 and r/z,s/z ->1, L delta ->1/4, hence the gain tends to sqrt(2)/pi=0.450158158... . Such sequences exist: infinitely many consecutive prime pairs have ratios tending to 1 along a subsequence, since a uniform eventual ratio >1+epsilon would make the prime reciprocal sum converge. Take s the larger prime, N=s²+1 (even for odd s), z=s. This does not assert an effective all-N prime-pair choice or an all-N limit for the best pair. Stable gain along this subsequence is rigorous. But mu_z diverges, so two-frequency resonance at any fixed q cannot give an all-scale threshold-one certificate.

## 3. Finite-window obstruction for a bounded number of narrowing frequency clusters (.6.3, PROVED)

This generalizes the fixed reciprocal band obstruction without imposing arithmetic restrictions on trial frequencies. Let S_N be D_N distinct real frequencies, and B_N their normalized Gram on [0,L]. Assume S_N can be covered by at most J intervals of radius delta_N->0, where J is fixed, centers may depend arbitrarily on N, and
\[
D_N/(L\,\lambda_{\min}(B_N))\to0.
\]
For example, a fixed-dimensional trial space with uniformly positive Gram lower bound satisfies the hypothesis, even if its frequencies vary with N.

Fix an arbitrary prime cutoff y>=2, independent of N. The finite set A_y={±j/p: p<=y,1<=j<p} consists of distinct nonzero real frequencies, each with a unique prime denominator. Choose eta_y>0 smaller than a quarter of both the minimum absolute frequency and the minimum separation between distinct frequencies in A_y (omit the latter restriction if not needed). For each ordered pair of cluster centers c_a,c_b, exclude a prime if there is a mode nu in A_y with |nu+c_b-c_a|<eta_y. At most one such mode per ordered pair exists. There are at most J² excluded primes, regardless of N, and no exclusions for identical centers. Denote the remaining primes <=y by T_good. For N large enough that 2delta_N<eta_y/2, every good nonzero mode and trial frequency pair satisfies |nu+f_j-f_i|>=eta_y/2.
Let U_good=sum_{p in T_good}H_p and mu_good=2sum_{p in T_good}1/p. The exact finite-window matrix of U_good has constant part mu_good B_N. Each entry of its nonconstant remainder is bounded by C_y/L, where C_y may be chosen as 4*pi_count(y)/(pi eta_y) because the absolute Fourier coefficient sum of each H_p is <=2. Consequently
\[
H(E)\succeq H(U_{\rm good}),\qquad
\lambda_{\min}(H(E),B_N)\ge
\mu_y-J^2-\frac{C_y D_N}{L\lambda_{\min}(B_N)}.
\]
The term J² bounds the omitted mean (each 2/p<=1). This lower bound uses the actual interval and no known surviving integer. Take N->infinity for fixed y then y arbitrarily large: the minimum tends to infinity. The theorem covers a fixed number of moving narrow high-harmonic clusters and all uniformly well-conditioned fixed-dimensional designs (one singleton cluster per frequency). It is NOT a proof against arbitrary many clusters, a full distributed harmonic family, or an ill-conditioned sequence violating the ratio condition. Gram ill-conditioning is a restriction of this proof, not evidence of existence.

## 4. Exploratory audits (.6.4, EXPERIMENT)

For q=2,3,5, enumerate adjacent prime pairs in [z/2,z], both >=5 and distinct from q, construct harmonics by §1, and evaluate the exact two-frequency integral formula in floating point. Choose the largest gain for each q (exploratory best-of-pairs comparison). The q=2 results:

| N | best r,s | first-harmonic best gain (NEARFREQ) | high-harmonic gain | prediction |
|---:|---:|---:|---:|---:|
|100|5,7|.025328154|.297093594|.281072001|
|1000|29,31|.000793410|.447392684|.446111083|
|10000|89,97|.000126897|.436521859|.436367344|
|100000|311,313|.000113719|.448217893|.448132312|
|1000000|991,997|.000012988|.449198744|.449178944|

At 1e6 the q=3 best gain .212000874 (prediction .212006262), q=5 best gain .314309316 (prediction .314346114). Maximum absolute prediction errors over all tested pairs at 1e6 for q=2,3,5 respectively .000029043,.000010859,.000037563. No pair provides energy <1.

For a fixed six-dimensional combined design take the two largest primes r,s<=z and form the union of harmonic pairs from §1 for q=2,3,5; no adaptive search for a better r,s and no known prime-sum witnesses. Evaluate generalized Hermitian eigenvalues using exact analytic integrals in floating point:

| N | mean | q=2-only min | union min | min Gram eigenvalue |
|---:|---:|---:|---:|---:|
|1000|3.131520071|2.684127387|2.661062788|.991726986|
|10000|3.605541768|3.169019909|3.167905366|.998975588|
|100000|4.044953609|3.596735716|3.596590719|.999918427|
|1000000|4.396148788|3.946950044|3.946946139|.999970586|

For these inputs the union barely improves upon the strongest pair. This is not a general non-additivity theorem: deliberately constructed product weights can have other interactions. It is a negative result for this small union design only. Both audits are finite and floating point, not interval-certified. No legal integer positions were used in constructing the bases.

Reproduction (Python/NumPy/SciPy, analytic integral formulas; union computation executed, equivalent pair sweep executed in JS):
```python
import math
from fractions import Fraction
import numpy as np
import scipy.linalg as la

def primes(z):
    return [r for r in range(2,z+1)
            if all(r%p for p in range(2,math.isqrt(r)+1))]
def pair(r,s,q):
    n=(2*r*s+q)//(2*q)
    j=n*pow(s,-1,r)%r
    k=(j*s-n)//r
    return Fraction(j,r),Fraction(k,s)
def mat(N,fs):
    M=N//2; L=M-math.isqrt(N)-1
    fs=np.array(fs,dtype=float)
    t=L*(fs[None,:]-fs[:,None])
    def W(t): return np.exp(1j*np.pi*t)*np.sinc(t)
    B=W(t); H=np.zeros_like(B)
    for r in primes(math.isqrt(N)):
        H+=2/r*B
        j=np.arange(1,r)
        a=2/r*(1-j/r)*np.cos(2*np.pi*j*(M%r)/r)
        u=L*j/r
        H+=np.einsum('k,kij->ij',a,
          W(t[None,:,:]+u[:,None,None])+W(t[None,:,:]-u[:,None,None]))
    return (H+H.conj().T)/2,(B+B.conj().T)/2
def audit(N,fs):
    H,B=mat(N,fs)
    return H[0,0].real,la.eigh(H,B,eigvals_only=True)[0],la.eigvalsh(B)[0]
for N in [100,1000,10000,100000,1000000]:
    z=math.isqrt(N); p=primes(z)
    big=[r for r in p if r>=max(5,z/2)]
    for q in [2,3,5]:
        rows=[]
        for r,s in zip(big,big[1:]):
            if q in (r,s): continue
            fs=pair(r,s,q)
            m,v,_=audit(N,fs)
            delta=float(fs[0]-fs[1]-Fraction(1,q))
            pred=2/q*(1-1/q)*abs(math.cos(2*math.pi*(N//2%q)/q)
                                    *np.sinc((N//2-z-1)*delta))
            rows.append((m-v,r,s,pred))
        if rows: print(N,q,max(rows),max(abs(a-d) for a,b,c,d in rows))
    if N>=1000:
        r,s=p[-2:];fs=sorted(set(f for q in [2,3,5] for f in pair(r,s,q)))
        print(N,r,s,len(fs),audit(N,fs))
```

## 5. Decision and next objective (.6.5, OPEN)

A stable O(1) phase-sensitive energy reduction is established, but bounded-cluster low-complexity resonance is now rigorously excluded. Avoid further iterations that only expand a fixed number of resonant carriers or fixed-dimensional spaces. The open case is a distributed full-cutoff high-harmonic space (many distinct resonant carriers) or genuinely structured joint frequencies. Next examine the integer-sampled version of the spatial spectrum using all distinct prime-denominator characters, with parity restriction or an explicit parity factor. Seek exact Gram/energy structure and bounds on dimension, conditioning and resonance graph, and compare to CRT, previous JOINT countermodels and sieve parity. If this merely amounts to localization at known witnesses or uncontrolled full Fourier inversion, return to R.2.5.8.4.6 and reassess rather than endlessly increase dimension. No independent finite-window upper bound below one has been proved. Preserve prior trigonometric and additive branches.
