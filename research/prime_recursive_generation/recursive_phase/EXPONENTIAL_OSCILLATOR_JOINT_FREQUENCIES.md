# R.2.5.8.4.6.5 — Joint-frequency spaces: interaction-order lower bounds

Date: 2026-12-02. Root R; parent R.2.5.8.4.6. Branch gb/smooth-exponential-oscillators. Baseline ce4a583 (v1.30).
Status: CRT block structure and finite-window low-order prefix obstruction PROVED; finite spectral comparison EXPERIMENT; full-cutoff joint-frequency certificate OPEN. No Goldbach proof or novelty claim.

## 1. Conditional CRT trial space (.6.5.1, PROVED)

Use E=sum H_r, N=2M>=8, z=floor(sqrt N), L=M-z-1>=1, and the kernels of EXPOSC/ROUND. For 2<=y<=z write U_y=sum_{r<=y} H_r, Q=prod_{r<=y} r, mu_y=2sum_{r<=y}1/r. All prime ranges are over primes. Decompose x=d+s, d integer, 0<=s<1. For fixed s the integer d modulo Q is identified by CRT with independent coordinates b_r modulo r. Let chi_a(d)=exp(2pi i a d), where a is a residue in Q^{-1}Z/Z. Define its support to be the set of primes dividing its reduced denominator. The conditional degree-k space V_{y,k} contains all characters with support size <=k. It has dimension

\[
D_{y,k}=\sum_{|S|\le k}\prod_{r\in S}(r-1)
\le (1+y^2)^k\le 2^k y^{2k},
\]

for integer k>=0, with the empty product 1. This follows by summing elementary symmetric polynomials and using sum(r-1)<=y². This definition also covers continuous joint frequency sums with at most k distinct primes <=y, including arbitrary integer frequency shifts: after conditioning on s, aliases modulo 1 combine into coefficients in V_{y,k}. We do not require the coefficients for different s to agree. This larger space makes the lower-bound obstruction stronger.

In the complete residue distribution at fixed s, H_r(d+s) depends on b_r only. Its mean m_r=2/r follows from summing K_r over its r integer translates at fixed shift s (each nonconstant Fourier mode sums to zero). Also 0<=H_r<=2. Multiplication by H_r changes only the r coordinate of a CRT character. Therefore its matrix couples support sizes that differ by at most one, and the sum U_y is block tridiagonal by interaction order. This statement is exact for the complete residue average (and conditional s); finite-window coupling is addressed in section 3.

## 2. Complete-residue lower bound (.6.5.2, PROVED)

Let psi in V_{y,k} be normalized in the uniform CRT residue measure at fixed s. Let P_r average over b_r, equivalently orthogonally project onto characters with support not containing r. Let v_r=(I-P_r)psi and t_r=||v_r||². Orthogonality of characters and the support constraint give

\[
0\le t_r\le1,\qquad \sum_r t_r\le k.
\]

The weighted loss satisfies sum m_r t_r<=2sum_{j=1}^k 1/p_j <=2log(k+1), where p_j is the j-th prime, extending beyond y if necessary. The first inequality is the maximum of a linear functional under 0<=t_r<=1 and sum t_r<=k; the second uses p_j>=j+1 and an integral harmonic bound. It also holds for k=0.

In the direct sum over r of the residue Hilbert spaces, define A=(sqrt(H_r) P_r psi)_r, C=(sqrt(H_r) v_r)_r. Independence of P_r psi from b_r gives
\[
\|A\|^2=\sum_r m_r(1-t_r)\ge(\mu_y-2\log(k+1))_+,
\qquad
\|C\|^2\le 2\sum_r t_r\le2k.
\]
By the reverse triangle inequality and nonnegativity,
\[
\langle \psi,U_y\psi\rangle=\|A+C\|^2\ge
\beta(y,k):=
\left(\sqrt{(\mu_y-2\log(k+1))_+}-\sqrt{2k}\right)_+^2.
\]
The result is uniform in M,s. It uses no assumption on actual survivors. A simpler version replaces 2log(k+1) by k. The stronger bound shows that on the complete residue space a threshold-one certificate requires 2k+2sqrt(2k)+1+2log(k+1)>mu_y. It is not an upper bound on the degree required to obtain a certificate.

## 3. Finite-window transfer and growing-order obstruction (.6.5.3, PROVED)

For fixed s, the actual x in [0,L] are represented for integration by d=0,...,L-1, followed by integration over s in [0,1). In the basis of distinct residue characters in V_{y,k}, let B_L and H_L(U_y) be the conditional normalized Gram and energy matrices; B_Q=I and H_Q(U_y) denote full residue averages. If a rational frequency a/q is nonzero modulo 1, then
\[
\left|L^{-1}\sum_{d=0}^{L-1} e^{2\pi i ad/q}\right|
\le \frac{1}{L|\sin(\pi a/q)|}\le\frac{q}{2L}.
\]
This follows from the finite geometric sum and the sine lower bound in terms of distance to the nearest integer. Differences of two trial characters have reduced denominators <=y^(2k); adding one oscillator mode gives denominator <=y^(2k+1). The absolute sum of the discrete Fourier coefficients of each H_r(d+s) is <=2: aliasing cannot increase the continuous coefficient l1 norm, which is <=2 by the nonnegative triangular coefficients of K_r and the two unit-modulus shifts. Hence, uniformly in s, with D=D_{y,k},
\[
\|B_L-I\|\le \eta_B:=D y^{2k}/(2L),\qquad
\|H_L(U_y)-H_Q(U_y)\|\le\eta_H:=D y^{2k+2}/L.
\]
Here the second bound uses #primes<=y; both follow from maximum-entry bounds times D. Zero-frequency contributions agree exactly. If beta>eta_H then conditional energy is >=(beta-eta_H)||c||², and conditional norm <=(1+eta_B)||c||². Since E>=U_y, integrating over s proves for any nonzero continuous trial function whose conditional character support lies in V_{y,k},
\[
\frac{\int_0^L E(x)|\psi(x)|^2 dx}{\int_0^L|\psi(x)|^2 dx}
\ge\frac{\beta(y,k)-\eta_H}{1+\eta_B}.
\]
The same statement holds for measurable square-integrable trial functions satisfying the conditional support constraint almost everywhere. When beta<=eta_H only the trivial lower bound 0 is used.

For any fixed k and y=N^alpha with 0<alpha<1/(4k+2), both eta terms tend to zero since L~N/2; mu_y diverges, so the Rayleigh infimum tends to infinity. This extends the single-prime obstruction of SPATIAL to arbitrary fixed interaction order (under the stated cutoff).

A growing-order version follows without prime-number asymptotics. Fix 0<epsilon<1, let k=k(N) be any integer 0<=k<=(1-epsilon)log log N (natural logs), and choose y=N^(1/(8k+4)), which lies in [2,z] for all sufficiently large N. Then
\[
\eta_H\le 2^k N^{1/2}/L=o(1),\qquad \eta_B=o(1).
\]
The Euler product over primes <=y is >=sum_{n<=y}1/n >= log y, and its logarithm is at most sum_{r<=y}1/r +1 (bound the j>=2 terms by sum_{n>=2}1/[n(n-1)]=1). Thus mu_y>=2log log y-2=2log log N-2log(8k+4)-2. Consequently
\[
\mu_y-2\log(k+1)\ge 2\log\log N-O(\log\log\log N),\qquad
\beta(y,k)\ge\bigl(2(1-\sqrt{1-\epsilon})^2-o(1)\bigr)\log\log N.
\]
The true finite-window Rayleigh infimum therefore diverges also in this growing-order prefix family. The cutoff depends on k. This is NOT an obstruction for all trial spaces using primes through sqrt(N): frequencies from the full cutoff can be so close on the physical interval that the transfer bounds are inadequate. Nor is it a general lower bound on the necessary interaction order of every possible certificate. It rigorously excludes the controlled small-prime family above, even with integer-frequency aliases or s-dependent coefficients.

## 4. Numerical audit (.6.5.4, EXPERIMENT)

Use one centered representative of each residue frequency a/q in (-1/2,1/2], support<=k, primes<=y (no extra integer shifts). Compute the full-cutoff E matrix using SPATIAL's analytic integrals and floating-point generalized Hermitian eigensolver. Bases predetermined by y,k; no prime pairs used in their construction. Reject cases with smallest Gram eigenvalue <1e-9 as numerically unresolved (not mathematically singular). For y=7:

| k | dimension | N=1000 min | N=10000 min |
|---:|---:|---:|---:|
| 0 | 1 | 3.131520071 | 3.605541768 |
| 1 | 14 | 2.325114691 | 2.815652401 |
| 2 | 70 | 1.899088140 | 2.478010156 |
| 3 | 162 | 1.483077692 | 2.251902249 |
| 4 | 210 | 1.154749029 | 2.098745781 |

For N=100, k=0,1 give 2.335801325,1.427214473; k>=2 has Gram smallest eigenvalue near/below machine precision and is rejected. For y=11, k=1,2 (dimensions 24,210), N=1000 gives 2.278065675,1.605943589; N=10000 gives 2.772867093,2.396265280. At y=11,k=2 Gram minima .204102860 and .945961365 respectively. All accepted tested cases remain >1. The canonical residue trial spaces differ from SPATIAL's ± harmonics, so the k=1 values should not be directly identified with the previous single-prime results. Re-ran the prior grid D=1,9,33,65 and first-harmonic comparisons for N=100,1000,10000, reproducing all reported minima to displayed precision. No numerical interval certification.

Reproduction (executed Python/NumPy/SciPy):
```python
import numpy as np
import scipy.linalg as la
import itertools, math
from fractions import Fraction

def ps(z):
    return [r for r in range(2,z+1)
            if all(r%q for q in range(2,math.isqrt(r)+1))]
def basis(y,k):
    p=ps(y); a={Fraction(0)}
    for j in range(1,min(k,len(p))+1):
        for ss in itertools.combinations(p,j):
            q=math.prod(ss)
            for b in range(1,q):
                if math.gcd(b,q)==1:
                    a.add(Fraction(b if 2*b<=q else b-q,q))
    return np.array(sorted(map(float,a)))
def matrices(N,fs):
    M=N//2; L=M-math.isqrt(N)-1
    t=L*(fs[None,:]-fs[:,None])
    def W(t): return np.exp(1j*np.pi*t)*np.sinc(t)
    B=W(t); H=np.zeros_like(B)
    for r in ps(math.isqrt(N)):
        H+=2/r*B
        for j in range(1,r):
            a=2/r*(1-j/r)*np.cos(2*np.pi*j*(M%r)/r)
            H+=a*(W(t+L*j/r)+W(t-L*j/r))
    return (H+H.conj().T)/2,(B+B.conj().T)/2
def audit(N,y,k):
    fs=basis(y,k)
    H,B=matrices(N,fs)
    b=la.eigvalsh(B,subset_by_index=[0,0])[0]
    if b<1e-9: return len(fs),b,None
    v=la.eigh(H,B,subset_by_index=[0,0],eigvals_only=True)[0]
    return len(fs),b,v
for N in [100,1000,10000]:
    for k in [0,1,2,3,4]:
        print(N,7,k,audit(N,7,k))
for N in [1000,10000]:
    for k in [1,2]:
        print(N,11,k,audit(N,11,k))
```

## 5. Decision and next target (.6.5.5, OPEN)

The controlled-prefix interaction-order approach has a strict asymptotic limitation. Do not merely add fixed orders or slowly increase k within the proven obstruction regime. The finite-window lower-bound transfer is one-way and is not a failure theorem for arbitrary full-cutoff joint bases. Next investigate full-cutoff sparse, phase-sensitive trial spaces with bounded Gram conditioning, or a different spatial weight with independent arithmetic control; explicitly compare with the old JOINT countermodels and the sieve level-of-distribution barrier. Prioritize identifying an independent estimate for the large-prime couplings rather than optimizing small-prefix dimension. If no such mechanism appears, return to R.2.5.8.4.6 or .8.4 and park this family. No universal upper bound below 1 has been established.
