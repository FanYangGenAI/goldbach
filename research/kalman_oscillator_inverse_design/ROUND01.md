# Round 01: exact sieve, graph Kalman positivity, and rank obstruction

Date: 2026-12-02. Status: partial theoretical results and finite numerical checks; Goldbach remains unproved. Candidate IDs refer to DESIGN.md.

## 1. Exact scalar families C1–C6

For a periodic residue mask with forbidden set A={0,N mod r}, let V_r=sum of D_r(x-a) over allowed residues a. The identity sum_{a=0}^{r-1}D_r(x-a)=1 follows by expanding the squared geometric sum and using root-of-unity orthogonality. This identity is only used to establish the cardinal kernel properties, not as a Fourier proof of Goldbach. Equivalently the sum of squared inner products with an orthonormal discrete exponential basis is one.

Thus C1/C4 are smooth, periodic, reflection symmetric, in [0,1], with exact binary integer values. C2 and C3 are smooth monotone compositions fixing 0 and 1 for lambda>0, so preserve these properties. C5 is a locally finite periodic sum of disjoint even C-infinity bumps centered at allowed residues; it obeys the same properties. Prime self-exceptions break strict periodicity and are handled in the finite discrete mask. C1 and C4 coincide for this particular choice and C2/C3 are not independent arithmetic mechanisms.

For C6, H_k is a smooth real extension of the number of violated masks. W_k(H)=1/(k+1) sum_{l=0}^k exp(2 pi i l H/(k+1)). Its squared modulus is smooth, nonnegative, bounded by 1, and has the exact required binary samples. Reflection-symmetric H implies symmetric output; periodicity requires periodic H (exceptions separately). With finite bump reconstruction the derivative energy is C_phi times the survivor count. These are exact representation results, not independent survivor bounds.

## 2. General covariance rank theorem (C7 and C8)

Let P0 be symmetric positive definite on the finite integer state space I_N, Q=P0^{-1}, and c0=ones. Impose zero-noise coordinate observations c_B=0, with B the union of rejected coordinates and U its complement. No process noise. Sequential conditioning on newly rejected disjoint coordinates equals conditioning jointly on B (Gaussian conditioning, or successive Schur complements).

The updated covariance vanishes on B rows and columns. On U its block equals

    P_UU = P0_UU - P0_UB (P0_BB)^(-1) P0_BU
         = (Q_UU)^(-1).

The block is positive definite if U is nonempty (principal submatrix of Q); empty if U is empty. Therefore rank(P)=|U| exactly. For singular P0, rank(P)<=|U| because rejected rows and columns vanish. A choice of full-rank Gaussian or graph covariance cannot change this identity. Adding latent modes without tying their survival to valid integer coordinates would not certify Goldbach.

The conditional mean solves the strictly convex constrained minimization of (c-1)^T Q (c-1)/2 with c_B=0. In general it need not be binary or nonnegative. The equation on U is

    Q_UU c_U = (Q 1)_U.

## 3. Positive graph Kalman mean theorem (C8)

Choose any finite undirected graph with symmetric nonnegative weights w_ij, weighted Laplacian L, alpha>0 and precision Q=alpha I+L. This is SPD; choose graph weights invariant under j -> N-j to preserve reflection. The prior mean is ones. Exact zero observations on rejected coordinates yield

    (alpha I_U+L_UU)c_U=alpha 1_U,   c_B=0.

At a minimum over U, if it were <=0, the equation
    alpha = (alpha+d_B(i))c_i + sum_{j in U} w_ij(c_i-c_j)
would give alpha<=0, contradiction. At a maximum greater than 1 the same equation gives alpha>alpha, contradiction. More quantitatively, at the minimum m,

    alpha <= (alpha+d_B(i))m,
    alpha/(alpha+max_{i in U} d_B(i)) <= m <= c_i <= 1.

Here d_B(i)=sum_{j in B} w_ij. Hence every surviving coordinate stays strictly positive, independently of the number of other coordinates deleted; no rejected coordinate is revived. For the unit-weight path and alpha=1, surviving means are in [1/3,1].

This is a useful alternative to diagonal coordinate deletion: correlated, nonnegative state updates are possible. But the mean is not in general exactly 0 or 1. If exact binary output is required, use a smooth post-map T on [0,1] which is zero at zero and one for t>=alpha/(alpha+d_max), or retain a separate exact mask. For finite bump reconstruction, the derivative energy of the unnormalized mean satisfies

    C_phi [alpha/(alpha+d_max)]^2 |U| <= E <= C_phi |U|.

The lower bound remains proportional to the unknown survivor count. It does not prove U is nonempty. The positivity theorem is conditional on U nonempty, not a proof of persistence.

## 4. Exact interval bound, independent of covariance

Let z>=2 be an integer cutoff, I_N of length T=N-3, and consider the stricter periodic mask (no self-prime exceptions). For each prime r<=z write nu_r=1 if r divides N, else 2. Let rho=product(1-nu_r/r). Expanding the sieve indicators by inclusion-exclusion and using CRT, for every squarefree divisor d of the primorial there are product_{r|d} nu_r forbidden-intersection residue classes modulo d. Each class count in I_N differs from T/d by less than one. Consequently the periodic survivor count obeys

    |S_periodic - T rho| <= product_{r<=z}(1+nu_r)-1.

The exception-corrected survivor count is at least S_periodic. For even N, rho >= 1/[z(z-1)] by bounding the odd-prime product below by the product over all integers 3..z of (1-2/m), times 1/2. Also product(1+nu_r)<=3^pi(z)<=3^z. Thus

    |S_z| >= T/[z(z-1)] - 3^z + 1.

This provides a uniform strictly positive bound at early stages, e.g. for z=floor(log(T)/(2 log 3)) when T is sufficiently large. It does not reach the necessary cutoff sqrt(N-2). This elementary argument locates a provable partial persistence regime and clarifies the remaining interval-discrepancy barrier. It is not claimed novel in sieve theory.

## 5. Executed numerical checks

A local Python/NumPy run (script validate_round01.py) produced:

- 499 even N=4,6,...,1000: exception-corrected sieve through floor(sqrt(N-2)) agreed exactly with an independently computed prime oracle; minimum ordered count 1 (includes center solutions).
- C1-C5: 775 candidate/stage checks for even N<=100, testing [0,1], periodicity, reflection and binary periodic residue values. C1/C4 duplicate by construction. Tolerances 1e-12 to 1e-10; finite samples do not prove continuous properties, which are proved separately above.
- C6: 3816 phase-stage checks across even N<=1000, matched the binary exception-corrected mask to 1e-12.
- C7/C8: 26 matrix stages for N=10,20,30,50,100, using Gaussian ell=1 and unit path precision alpha=1; PSD/rank matched survivor count to numerical tolerance 1e-9. Graph conditional mean formula max discrepancy 2.78e-16; minimum surviving mean 1/3. Gaussian max absolute deviation from binary surviving value 1 was 1.023474074; for N=100 after r=3 the mean at j=97 was about -0.023474074 despite the sample being valid at that stage. Thus generic Gaussian mean violates nonnegativity, concretely.

No statistical independence assumptions and no proof claims from finite cases.

## 6. Decision and next unresolved work

C1–C6 pass the representation-level requirements (with explicit exceptions); ordinary Gaussian C7 fails raw mean nonnegativity; C8 passes a weaker positivity invariant with explicit normalization for binary output. C7/C8 rank is exactly the conventional survivor count, so covariance rank alone is a dead end as an independent proof.

Prioritize the arithmetic input to C8 (or a genuinely new lifted constraint), not further tuning of scalar wave shapes. Next investigate whether residue-class discrepancy, graph geometry tied to modular constraints, or a structured certificate can improve the interval bound beyond the early regime. Any such certificate must be independently justified and exclude spurious latent states. No proof of persistence at the full sqrt(N-2) cutoff has been found.
