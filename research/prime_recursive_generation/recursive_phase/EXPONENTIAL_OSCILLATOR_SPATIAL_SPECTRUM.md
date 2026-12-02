# R.2.5.8.4.6 — Spatial Fourier matrices and finite-window obstructions

Date: 2026-12-02. Branch gb/smooth-exponential-oscillators. Parent R.2.5.8.4. Baseline 065c74b (v1.29).
Status: exact matrix formulation and two asymptotic restrictions PROVED; numerical audit EXPERIMENT; joint-frequency finite-window certificate OPEN. No Goldbach proof or novelty claim.

## 1. Exact matrix (.6.1, PROVED)

Use E=sum H_r from EXPOSC/ROUND, N=2M>=8, z=floor(sqrt N), L=M-z-1>=1. Let S be a finite set of distinct real frequencies f_j and psi(x)=sum_j c_j exp(2pi i f_j x). Set W_L(u)=exp(pi i L u)sinc(Lu), sinc(t)=sin(pi t)/(pi t), W_L(0)=1. Write E(x)=sum_nu a_nu exp(2pi i nu x). Then the normalized Gram and energy matrices are

\[
B_{ij}=W_L(f_j-f_i),\qquad H_{ij}=\sum_\nu a_\nu W_L(\nu+f_j-f_i).
\]

B is positive definite: a finite sum of distinct exponentials cannot vanish identically on an interval unless all coefficients vanish, by differentiation and the Vandermonde matrix. H is a sum of positive semidefinite matrices, one per nonnegative oscillator H_r. Thus

\[
\lambda_{\min}(H,B)=\min_{c\ne0}\frac{c^*Hc}{c^*Bc}\ge0,\qquad
\lambda_{\min}(H+H_r,B)\ge\lambda_{\min}(H,B).
\]

The latter requires a fixed interval and fixed trial space. Enlarging the trial space cannot increase the minimum. If the full-cutoff lambda_min<1, E<1 somewhere and ROUND supplies a legal integer. For fixed N, the full grid Fourier family is dense in L²([0,L]); its Rayleigh infimum equals min E, by localization near a minimizer. Arbitrary dimension is therefore only an equivalent reformulation, not a noncircular uniform existence argument.

## 2. Grid bandwidth restriction (.6.2, PROVED)

For S_D={j/L: j=0,...,D-1}, B=I. Put U_y=sum_{r<=y} H_r, mu_y=2sum_{r<=y}1/r, and P_y=number of primes <=y, for 2<=y<=z. Each H_r has integral 2 over period r. The primitive F_r(x)=integral_0^x(H_r(u)-2/r)du satisfies |F_r|<=2: complete periods cancel and both the remaining integral and its mean are in [0,2]. Write w=|psi|². Integration by parts implies

\[
\int_0^L(U_y-\mu_y)w\ge-2P_y\left(w(L)+\int_0^L|w'|\right).
\]

Cauchy-Schwarz gives w(L)<=D/L integral w. Multiplying psi by exp(-pi i(D-1)x/L) centers its frequencies and preserves w. Orthogonality and Cauchy-Schwarz give integral |w'|<=2pi(D-1)/L integral w. Since E>=U_y,

\[
\lambda_{\min}(H,B)\ge\mu_y-\frac{2P_y}{L}[D+2\pi(D-1)].
\]

Taking y=3 for even N>=10, mu_y=5/3 and P_y=2, so a certificate lambda_min<1 requires D+2pi(D-1)>L/6, hence D>L/[6(1+2pi)]. For any fixed epsilon in (0,1), if D=O(N^(1-epsilon)), choose y=N^(epsilon/2) (eventually <=z); the error is O(N^(-epsilon/2)), whereas mu_y diverges. Thus lambda_min tends to infinity. This is a finite physical-window result for contiguous grid bases, not a restriction on arbitrary sparse high-frequency or localized bases.

## 3. Single-prime harmonic restriction (.6.3, PROVED)

Use S_y={0} union {±j/r: r<=y prime, 1<=j<r}. Its D_y=1+2sum(r-1)<=1+2y² frequencies are distinct. First compress multiplication by U_y on the full period Q_y=prod_{r<=y}r. Normalized B=I. Split into the constant and one block per prime. Between two distinct nonconstant prime blocks, a frequency difference has reduced denominator the product of the two primes, so is not a Fourier mode of U_y. The block vanishes. Each within-prime block is a PSD compression of H_r plus (mu_y-2/r)I. The constant diagonal is mu_y. The block-diagonal part is thus >=(mu_y-1)I. Remaining couplings have arrowhead form, with operator norm ||v||, where v consists of the nonconstant Fourier coefficients of U_y. By Parseval and H_r²<=2H_r,

\[
\|v\|^2=\sum_r(\langle H_r^2\rangle-(2/r)^2)\le2\mu_y.
\]

The full-period minimum is at least mu_y-1-sqrt(2mu_y). Transfer this LOWER bound to [0,L]. Every nonzero frequency in B has reduced denominator <=y² and every nonzero frequency in H(U_y) <=y³. With |W_L(f)|<=1/(pi L|f|), and the sum of absolute Fourier coefficients of each H_r <=2 (triangular Fejer coefficients and two shifts),

\[
\|B-I\|\le D_y y^2/(\pi L),\qquad
\|H(U_y)-H_Q(U_y)\|\le 2D_yP_y y^3/(\pi L).
\]

For y=N^alpha, fixed 0<alpha<1/6, these are O(y⁴/L) and O(y⁶/L), both tending to zero. Since H(E)>=H(U_y), for sufficiently large N the numerator below is positive and

\[
\lambda_{\min}(H(E),B)\ge
\frac{\mu_y-1-\sqrt{2\mu_y}-2D_yP_y y^3/(\pi L)}
{1+D_y y^2/(\pi L)}\longrightarrow+\infty.
\]

Thus even a growing family containing all single-prime harmonics through N^alpha fails asymptotically; the same holds for its subspaces. This does NOT exclude all harmonics through sqrt(N), where the transfer bound is insufficient, or joint multi-prime frequencies.

## 4. Numerical audit (.6.4, EXPERIMENT)

Compute the exact integral expressions in floating point, using a generalized Hermitian eigensolver. No known legal integer is used to design the basis.

| N | L | grid D=1 | grid D=9 | grid D=33 | grid D=65 | first harmonics (D; min) | all harmonics r<=7 (D=27) |
|---:|---:|---:|---:|---:|---:|---|---:|
| 100 | 39 | 2.335801 | 1.972033 | 1.063780 | .472684 | 9; 1.344012 | 1.184829 |
| 1000 | 468 | 3.131520 | 3.127078 | 2.984244 | 2.692496 | 23; 2.121264 | 2.132965 |
| 10000 | 4899 | 3.605542 | 3.604796 | 3.602229 | 3.576686 | 51; 2.647705 | 2.621790 |

First harmonics means {0,±1/r: r<=z}; all harmonics r<=7 means {0,±j/r: 1<=j<r, r<=7}. Their minimum Gram eigenvalues for the three N are respectively (.896936,.902803,.894188) and (.706573,.975415,.997539). With N=100 and fixed grid D=65, prefix minima after primes 2,3,5,7 are .190353587,.406030917,.445217259,.472684461. Consistent with PSD monotonicity. Only N=100 D=65 passes among these full-cutoff families. The grid D=65 at N=100 includes frequencies beyond 1, so comparison is not equal-bandwidth. No interval certification of numeric signs. Small exploratory comparison only.

Reproduction (NumPy/SciPy; analytic matrix entries):
```python
import numpy as np
import scipy.linalg as la

def primes(z):
    return [r for r in range(2,z+1)
            if all(r%q for q in range(2,int(r**.5)+1))]

def mat(N,fs,cut=None):
    M=N//2; L=M-int(N**.5)-1
    ps=primes(min(int(N**.5),cut) if cut else int(N**.5))
    t=L*(fs[None,:]-fs[:,None])
    def W(t): return np.exp(1j*np.pi*t)*np.sinc(t)
    B=W(t); H=np.zeros_like(B)
    for r in ps:
        H+=2/r*B
        for j in range(1,r):
            a=2/r*(1-j/r)*np.cos(2*np.pi*j*(M%r)/r)
            H+=a*(W(t+L*j/r)+W(t-L*j/r))
    return (H+H.conj().T)/2,(B+B.conj().T)/2

def run(N,fs,cut=None):
    H,B=mat(N,fs,cut)
    return la.eigh(H,B,subset_by_index=[0,0],eigvals_only=True)[0]

for N in [100,1000,10000]:
    L=N//2-int(N**.5)-1
    ps=primes(int(N**.5))
    print(N,[run(N,np.arange(D)/L) for D in [1,9,33,65]])
    fs=np.r_[0,1/np.array(ps),-1/np.array(ps)]
    print("first harmonics",len(fs),run(N,fs),la.eigvalsh(mat(N,fs)[1])[0])
    v=np.concatenate([np.arange(1,r)/r for r in ps if r<=7])
    fs=np.r_[0,v,-v]
    print("small all harmonics",len(fs),run(N,fs),la.eigvalsh(mat(N,fs)[1])[0])
    if N==100:
        print("prefix",[run(N,np.arange(65)/L,r) for r in ps])
```

## 5. Next goal (.6.5, OPEN)

Study joint-frequency trial spaces indexed by multiple distinct primes (tensor-product/interaction order). Derive the block couplings and search for an independent finite-window upper bound <1. Distinguish full-period separability from actual interval feasibility; do not choose bases using known prime-pair witnesses. Audit previous JOINT and sieve obstructions. Full-cutoff single-prime bases remain open. No claim yet about fixed joint-interaction order. Preserve parallel trigonometric model.
