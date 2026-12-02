# R.2.5.8.4.6.5.5.6.5 — Full-cutoff integer harmonic space: exact certificates and counterexample

Date: 2026-12-02. Branch gb/smooth-exponential-oscillators. Baseline 3f90a91 (v1.33).
Status: exact integer formulation PROVED; six finite positive certificates VERIFIED by integer arithmetic; N=50000 uniform single-body certificate REFUTED by a rational positive-definiteness bound. Larger exploratory iterations not converged. No Goldbach proof or novelty claim.

## 1. Exact matrix (.5.1, PROVED)

Use INTFILTER: N=2M>=8, z=floor(sqrt N), L=M-z-1, a=1-M mod 2, d=a+2t, 0<=t<J=floor((L-a)/2)+1. Let b(t) count distinct odd sieving primes r<=z dividing (M-d)(M+d). Then b is nonnegative integer and b=0 iff the midpoint candidate is legal.

The full single-prime residue-character space on these integers is exactly the space of functions psi(t)=c0+sum_r u_r(t mod r), with one arbitrary local function per odd prime. This follows by finite Fourier inversion in each cyclic group; the parity factor is already removed. In the real indicator basis use constant 1 and, for each odd prime, columns 1_{t mod r=j}, j=1,...,r-1. Write the evaluation matrix A in this basis and D=1+sum(r-1). Set
\[
B=A^\top A,\quad H=A^\top\operatorname{diag}(b)A,\quad K=H-B.
\]
All entries are exact integers, obtainable by CRT residue counts (at most three distinct primes in an energy entry) or sparse incidence multiplication. The Rayleigh quotient is sum b|psi|² / sum |psi|², over vectors with A c!=0; complex vectors give no improvement over real ones. A negative quadratic form c^T K c certifies a legal integer; positive semidefinite K precludes this certificate within the chosen space only. When J>=D the evaluation matrix has full column rank: the distinct characters modulo 1 have distinct exponential nodes, and the first D consecutive integers form a square Vandermonde matrix; indicator basis is related by an invertible change of basis. Also D/J->0 since D<=z*pi(z) and pi(z)/z->0 (elementary sieve density argument in NEARFREQ). Thus this space is not automatically the full sample space for large N. This is a different, discrete objective from the earlier continuous harmonic space; failure here does not refute every continuous high-harmonic design.

## 2. Six exact positive certificates (.5.2, EXPERIMENT with exact sign verification)

Construct A and b for fixed inputs (no known legal location used to choose the basis). Use QR and smallest symmetric eigenpair of Q^T diag(b) Q, transform eigenvector back to indicator coefficients, and round coefficients after scaling by 1e6/max(abs(c)). Evaluate the resulting integer vector w=A c_int using exact Python integer sums. The computed eigenvalues are approximate; the inequalities in the last two columns are exact.

| N | J | D | approx min | sum b w² | sum w² |
|---:|---:|---:|---:|---:|---:|
|100|20|13|.0863600374|1267184601331|14673275266793|
|1000|234|149|.1788358072|16208061285015|90630962219725|
|3000|723|365|.2591609790|22755595516221|87804867846974|
|10000|2450|1035|.7785209804|748305587933447|961188724179909|
|20000|4929|2093|.8395137547|726231917288421|865062559352435|
|30000|7413|3047|.6364691319|563184382555457|884857339185531|

All six signs verified. For larger inputs an exploratory LOBPCG iteration with local Helmert contrasts (150 iterations, seed 42) returned Rayleigh values 1.0355019, 1.1113456, 1.2292193 for N=50000,100000,200000, respectively, with residual norms .001604,.001294,.004110; none met the requested 1e-7 tolerance. These are upper bounds from trial vectors, not lower bounds on the minimum, and do not establish failure. N=50000 was then separately certified below. No failure certification for 100000 or 200000.

## 3. Exact finite counterexample N=50000 (.5.3, REFUTED universal success)

Here J=12388, D=4613. Compute K=A^T diag(b-1) A with sparse signed integer multiplication. All entries in [-2,21261]. The matrix is symmetric. Obtain a floating Cholesky factor C only as a generator of a rational certificate, not as the proof.

Let s=2^19, t=2^24, u=2^18, v=2^19. Define integer matrices
C0=round(s C), X=round(u C), Y=round(v(u C-X)), F=(v X+Y)/(uv), and R0=round(t C^{-1}) (computed by triangular solves in column blocks). The rounding choices are not necessary assumptions: all verification below depends only on integer matrices and exact norm bounds.

Measured integer checks (row and column sums of absolute values):
- max row squared norm C0 =5844179127567361; max column squared norm R0=186685492153606. Their product is <2^106, and both are <2^53. Thus all dot products C0 R0 and their partial sums of absolute products are <2^53 by Cauchy-Schwarz.
- ||R0||_1=359774276, ||R0||_infty=2528649243, hence ||R0/t||_2<57.
- ||C0 R0-st I||_1=10196948302, ||C0 R0-st I||_infty=8043732704, hence ||(C0/s)(R0/t)-I||_2<.002.
- max entry |v X+Y-2^18 C0|=131072. Therefore ||F-C0/s||_2<=D*131072/2^37<.0045.
Consequently ||F(R0/t)-I||_2<.002+.0045*57<.26, so F is invertible and ||F^{-1}||_2<57/.74. Thus lambda_min(FF^T)>(.74/57)^2.

For the other residual write integer blocks h=XX^T-u²K, m=XY^T+YX^T, l=YY^T. Max row squared norms X,Y are 1461044820115456 and 107825965049827; both <2^53, and 4 times their product <2^106. Thus all these dot products and cross-term sums are representable exactly as binary64 integers. The entries u²K are also <2^53 in absolute value. To avoid large rational numerators, use exact integer floor divisions:
\[
2^{40}(FF^\top-K)_{ij}=16h_{ij}+m_{ij}/2^{15}+l_{ij}/2^{34}.
\]
If a_ij=16h_ij+floor(m_ij/2^15)+floor(l_ij/2^34), absolute scaled residual <=|a_ij|+2. The maximum row sum of this bound is 1358992, so by symmetry
\[
\|FF^\top-K\|_2\le1358992/2^{40}.
\]
Weyl's inequality proves
\[
\lambda_{\min}(K)>(.74/57)^2-1358992/2^{40}
=23346765717271/139543487447040000>0.000167.
\]
This is an exact rational lower bound on the UNNORMALIZED indicator-basis K, not on lambda_min(H,B)-1. In particular K is positive definite. All full-cutoff additive residue trial weights fail at N=50000. This is a finite counterexample to universal success of this trial family, not to the Goldbach conjecture and not a failure theorem for arbitrary joint-frequency spaces.

## 4. Reproduction (Python/NumPy/SciPy)

The sign and positive-definiteness checks below reproduce the executed computations. Cholesky, eigensolvers and triangular solves only generate trial rational certificates. Integer-valued binary64 products in the residual verifier are exact provided the asserted absolute dot-product bounds hold (ordinary IEEE binary64 GEMM, no lower precision). All integer sums are bounded below overflow; use int64 row sums and Python integer arithmetic for scalar norm comparisons. Approximate factors and resulting exact checks can vary with numerical library; require all assertions rather than assume printed constants. The factors are generated from the exact matrix, not committed as large binary arrays.

```python
import math
from fractions import Fraction as Fr
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp

def primes(z):
    return [p for p in range(2,z+1)
            if all(p%q for q in range(2,math.isqrt(p)+1))]
def incidence(N):
    M=N//2; z=math.isqrt(N); L=M-z-1; a=1-M%2
    t=np.arange((L-a)//2+1); d=a+2*t; J=len(t)
    b=np.zeros(J,dtype=np.int64)
    rows=[t]; cols=[np.zeros(J,dtype=np.int64)]; D=1
    for p in primes(z):
        if p==2: continue
        b+=((M-d)%p==0)|((M+d)%p==0)
        r=t%p; mask=r!=0
        rows.append(t[mask]); cols.append(D+r[mask]-1); D+=p-1
    A=sp.csr_matrix((np.ones(sum(map(len,rows)),dtype=np.int64),
                    (np.concatenate(rows),np.concatenate(cols))),shape=(J,D))
    return A,b
def positive_case(N):
    A,b=incidence(N)
    Q,R=la.qr(A.toarray().astype(float),mode="economic")
    val,V=la.eigh(Q.T@(b[:,None]*Q),subset_by_index=[0,0])
    c=la.solve_triangular(R,V[:,0])
    ci=np.rint(c/np.max(abs(c))*10**6).astype(np.int64)
    w=A@ci
    den=sum(int(v)**2 for v in w)
    num=sum(int(v)**2*int(m) for v,m in zip(w,b))
    assert num<den
    print(N,A.shape,val[0],num,den)

def sqnorm_rows(a):
    # integer entries, each square and total < int64 for this instance;
    # check crude product bound first (Python integers).
    n=a.shape[1]; m=int(np.max(abs(a)))
    assert n*m*m<2**63
    ai=a.astype(np.int64)
    return int(np.max(np.sum(ai*ai,axis=1,dtype=np.int64)))

def certify():
    A,b=incidence(50000)
    K=(A.T@A.multiply((b-1)[:,None])).toarray()
    assert K.shape==(4613,4613) and np.array_equal(K,K.T)
    D=len(K); C=la.cholesky(K.astype(float),lower=True)
    s,t,u,v=2**19,2**24,2**18,2**19
    C0=np.rint(C*s); X=np.rint(C*u); Y=np.rint((C*u-X)*v)
    c2=sqnorm_rows(C0); x2=sqnorm_rows(X); y2=sqnorm_rows(Y)
    assert max(c2,x2,y2)<2**53 and 4*x2*y2<2**106
    assert int(np.max(abs(K)))*u*u<2**53
    ir=np.zeros(D,dtype=np.int64); er=ir.copy()
    ic=ec=0
    for i in range(0,D,256):
        j=min(i+256,D)
        I=np.zeros((D,j-i)); I[np.arange(i,j),np.arange(j-i)]=1
        R0=np.rint(la.solve_triangular(C,I,lower=True)*t)
        r2=sqnorm_rows(R0.T)
        assert r2<2**53 and c2*r2<2**106
        # integers and all partial dot products exactly representable
        ri=R0.astype(np.int64)
        ic=max(ic,int(np.max(np.sum(abs(ri),axis=0))))
        ir+=np.sum(abs(ri),axis=1)
        Rerr=(C0@R0-I*(s*t)).astype(np.int64)
        ec=max(ec,int(np.max(np.sum(abs(Rerr),axis=0))))
        er+=np.sum(abs(Rerr),axis=1)
    assert ic*int(max(ir))<57**2*t*t
    assert ec*int(max(er))*500**2<(s*t)**2
    assert Fr(D*int(np.max(abs(X*v+Y-C0*2**18))),2**37)<Fr(45,10000)
    maxrow=0
    for i in range(0,D,256):
        j=min(i+256,D)
        h=(X[i:j]@X.T-K[i:j].astype(float)*u*u).astype(np.int64)
        m=(X[i:j]@Y.T+Y[i:j]@X.T).astype(np.int64)
        l=(Y[i:j]@Y.T).astype(np.int64)
        q=16*h+np.floor_divide(m,2**15)+np.floor_divide(l,2**34)
        maxrow=max(maxrow,int(np.max(np.sum(abs(q)+2,axis=1))))
    lower=Fr(74,100)**2/57**2-Fr(maxrow,2**40)
    assert lower>Fr(167,10**6)
    print("certified positive lower bound",lower,float(lower))
if __name__=="__main__":
    for N in (100,1000,3000,10000,20000,30000): positive_case(N)
    certify()
```

## 5. Decision and return to design layer

Park the scalar and spatial certificate families examined so far. The full-cutoff integer single-prime space now has a certified finite failure, even though it succeeds on six smaller examples. Mixed-prime spaces, other continuous bases and nonlinear spatial weights are not all ruled out. Nevertheless unrestricted growth in dimension or general localization is not an independent mechanism. Return to R.2.5.8 to examine a genuinely different exponent/oscillator design or a structural invariant for successive elimination, rather than extending the deep spectral branch automatically. Candidate next node R.2.5.8.5: alternative additive nonnegative penalty design and an independent survival invariant. Success requires a noncircular finite-window estimate, not merely preserving integer support or obtaining more certificates on finite samples. Prior results remain intact.
