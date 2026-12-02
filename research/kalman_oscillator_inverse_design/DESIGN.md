# Draft: Kalman-inspired oscillator inverse design for Goldbach

Date: 2026-12-02
Status: brainstorming / exploratory research proposal; no proof claimed.
Branch: gb/kalman-oscillator-inverse-design
Base: gb/hub. Independent of the earlier multiplicative trigonometric and exponential oscillator routes; those remain open for further study.

## 1. Motivation and exact target

For even N >= 4 set M=N/2 and write p=M-d, q=M+d. Work on I_N={2,...,N-2} (or the equivalent symmetric integer distance domain). For a prime r define the rejection mask

    b_r(j) = 1 if (r divides j and j != r) OR (r divides N-j and N-j != r), else 0.

The exceptions preserve a prime equal to the sieve prime itself. Define a_r(j)=1-b_r(j), S_0=I_N, S_k={j in S_{k-1}: a_{r_k}(j)=1}. Sieve all primes r <= sqrt(N-2). Then j in S_final iff both j and N-j are prime. Goldbach for N is exactly S_final nonempty. Reflection j -> N-j preserves S_k. A center solution d=0 is allowed; otherwise solutions occur as symmetric pairs.

The physical intuition is wave interference: adding a prime oscillator cancels newly invalid positions, leaves previously canceled positions at zero, and preserves surviving positions. Multiplication is not required. Direct addition of independent scalar waves generally cannot implement an exact Boolean AND without an additional nonlinear or multi-channel mechanism.

## 2. Design principles

- Integer samples must be exactly 0 (rejected) or 1 (accepted).
- Continuous extension should be nonnegative, smooth (prefer C-infinity), and symmetric about M.
- Independent prime oscillators should be periodic where possible. The self-prime exceptions are nonperiodic on the full integer line and must be handled separately; do not claim a periodic mask with exceptions.
- Do not assume that a continuous function with zero integer samples is identically zero.
- Prefer update laws with tractable energy, rank, spectrum, or other structural invariants.
- Distinguish a change of representation from a genuinely new arithmetic estimate.

## 3. Periodic cardinal interpolation and candidate oscillators

For integer m >= 2 define

    D_m(t) = [sin(pi t)/(m sin(pi t/m))]^2

with removable singularities filled by 1. D_m is smooth, nonnegative, m-periodic, even, and D_m(j)=1 iff j=0 mod m, otherwise 0 at integer j. Its m translates sum to 1. For a prime r define A={0,N mod r} as a set (deduplicate equal residues) and

    V_r(x) = 1 - sum_{a in A} D_r(x-a).

Then 0<=V_r<=1, V_r(N-x)=V_r(x), and the periodic sieve rule is exact at integers. Handle exceptions in the discrete observation mask before reconstruction. For all candidates below the canonical exact cardinal reconstruction of their discrete samples can be used if needed, but this may erase the very distinctions being investigated.

Eight candidate families (local IDs C1-C8, corresponding to conversational R1-R8; avoid collision with existing repo research IDs):

1. C1 trigonometric: V_r above; compare with sin²(pi x/r) sin²(pi(N-x)/r), whose accepted samples are positive but not necessarily 1.
2. C2 exponential: (1-exp(-lambda V_r))/(1-exp(-lambda)), lambda>0. Smooth, nonnegative, exact binary samples. Contrast with exp(-H), which cannot equal zero for finite H.
3. C3 rational: (1+lambda)V_r/(lambda+V_r), lambda>0. Exact binary samples; study derivative bounds.
4. C4 cardinal kernel: D_r and sums over allowed residues, or global periodic reconstruction with m=|I_N|. Exact binary interpolation, partition of unity; baseline for spectral and derivative analysis. C1 and C4 can coincide in their simplest form.
5. C5 compact smooth bumps: phi(t)=exp(1-1/(1-4t²)) for |t|<1/2, zero otherwise. Periodic sum over allowed integer residues; disjoint supports, exact samples. Use finite reconstruction when handling exceptions.
6. C6 phase interference: H_k(j)=sum_{i<=k} b_{r_i}(j). The normalized root-of-unity sum W_k(h)=(1/(k+1)) sum_{l=0}^k exp(2 pi i l h/(k+1)) equals 1 at h=0 and 0 for integer h=1,...,k. Extend b smoothly via a periodic cardinal basis (and finite exception corrections). Use |W_k(H_k(x))|² to ensure real nonnegative smooth output, since at noninteger h the complex sum need not be real or nonnegative. This is joint phase encoding, not a literal sum of the original independent prime waves.
7. C7 high-dimensional Gaussian kernel / Kalman projection: state indexed by I_N, initial covariance P_0 positive definite, e.g. P_0(i,j)=exp(-(i-j)^2/(2 ell²)), ell>0. New prime gives zero-noise coordinate observations at newly rejected locations. Analyze covariance/rank and correlations; use diagonal or a separate exact binary state for smooth output.
8. C8 graph Laplacian: construct reflection-invariant graph on I_N with nonnegative symmetric weights (e.g. nearest-neighbor, or modular edges independent of the unknown survivor set); use L=D-W and covariance (alpha I+L)^(-1), alpha>0. Study Dirichlet restrictions, Schur complements, spectral estimates and energy propagation. The graph must not encode the answer in its construction.

C7 and C8 are priority candidates for studying state structure, not just scalar oscillator shape. They are not yet established as useful proof techniques.

## 4. Kalman-inspired exact recursive update

Let c_k be the binary sample vector. Start c_0=ones. Let H_k select the newly rejected coordinates B_k=S_{k-1}\S_k (or all rejected coordinates with pseudoinverse to handle repeated constraints). For observations z_k=0, zero observation noise and no process noise,

    K_k=P_{k-1} H_k^T (H_k P_{k-1} H_k^T)^dagger
    c_k=c_{k-1}+K_k(0-H_k c_{k-1})
    P_k=P_{k-1}-P_{k-1} H_k^T (H_k P_{k-1} H_k^T)^dagger H_k P_{k-1}.

With P_0=I this is exact coordinate deletion, P_k=diag(c_k); accepted coordinates remain 1 and rejected coordinates are zero. For general non-diagonal P_0, the Kalman mean may change unobserved coordinates and need not remain binary or nonnegative. Keep a separate binary mask or prove an admissible update before interpreting the mean as the oscillator. The covariance itself remains PSD.

Important no-go baseline: for positive definite P_0 and exact coordinate observations, the remaining covariance block is the Schur complement on unobserved coordinates and is positive definite. Thus rank(P_k)=|S_k|, independent of Gaussian or graph correlations. Choosing a special full-rank covariance alone cannot force nonzero rank or solve Goldbach. A singular P_0 has rank at most |S_k| after constraints; extra structure may yield a useful lower bound only if justified independently of survivor existence. An augmented state must not contain spurious modes surviving without a valid integer sample.

## 5. Integer sampling, reconstruction and differential energy

Avoid hard thresholding a continuous wave into isolated unit spikes; this destroys differentiability. Instead discard noninteger data via sampling and reconstruct from the integer vector. Use

    F_k(x)=sum_{j in I_N} c_k(j) phi(x-j),

where phi is the compact bump in C5. Then F_k is C-infinity, nonnegative, reflection symmetric, and F_k(j)=c_k(j). The full function is zero iff every sample is zero. With disjoint supports and C_phi=integral_R |phi'(x)|² dx >0,

    E_k=integral_R |F_k'(x)|² dx
       =C_phi sum_j c_k(j)^2
       =C_phi |S_k|.

This is an exact identity, not an estimate. The same works with second and higher derivative energies. The recursion is F_k=F_{k-1}-sum_{j in B_k} phi(x-j), E_k=E_{k-1}-C_phi |B_k|. Periodic cardinal reconstruction is a separate alternative; integrate its energy over one period, not the whole real line. Its derivative energy is zero also for constant nonzero vectors, so that exception needs attention.

Goldbach is equivalent to E_final>0 in the compact reconstruction. Proving |B_k|<|S_{k-1}| at every step until sqrt(N-2), or obtaining an independent positive final energy lower bound, remains open. The derivative identity alone adds no arithmetic information. The energy of arbitrary continuous oscillator products can be nonzero even with all integer samples zero; such energy is not a valid certificate.

## 6. Worked examples (exact enumeration, not evidence of a proof)

N=20: M=10; initial 17 positions j=2,...,18. After r=2: 8 positions; after r=3: 4 (3,7,13,17); after r=5: 4. Required cutoff sqrt(18)<5, so r=5 is an optional demonstration. Pairs: 3+17, 7+13.

N=30: M=15; initial 27 positions j=2,...,28. After r=2: 13 positions; after r=3: 8 (5,7,11,13,17,19,23,25); after r=5: 6 (7,11,13,17,19,23). Required cutoff sqrt(28)>5. Pairs: 7+23, 11+19, 13+17.

At each stage plot the independent smooth oscillator, previous wave as a reference, the updated wave, newly canceled integer points, and survivors. Raw periodic oscillator and exception-corrected mask must be distinguished. Noninteger values are not primality evidence.

## 7. Research plan and falsification criteria

Phase A (first implementation): exact discrete sieve oracle plus C1-C6 smooth functions. Verify periodicity where applicable, reflection symmetry, nonnegativity, exact samples (analytic and numerical checks with tolerances), derivatives, and exception handling. Include N=4,6,8,10,20,30 and a sweep of larger even N. Visualize per-step changes rather than only final waves.

Phase B: implement C7/C8 with exact observations and compare against diagonal baseline. Check PSD, rank, trace, eigenvalues, unobserved mean drift, and false positives from floating point. Prove or test rank identity and record no-go cases. Use fixed kernels independent of true prime pairs. Do not treat tiny numerical eigenvalues as a proof.

Phase C: inverse-design an independently verifiable lower bound or invariant for the effective sample space, not the augmented space. Explore structured residue blocks, cross-prime correlations, interval geometry, Schur complement bounds, and graph constraints. Require a theorem uniform in N; CRT guarantees survivors over a full primorial period but not automatically inside I_N. Test arbitrary and adversarial masks to expose arguments that would incorrectly prove survival for any sieve.

Phase D: compare against conventional sieve estimates and the parity obstruction; isolate precisely which new input the proposed bound uses. A failed bound is a research result, not evidence for Goldbach.

Success criteria: an independently justified nonzero lower bound on final valid sample count/energy/rank for all sufficiently large even N, plus rigorous handling of the finite remainder. Until then, report only exact reformulations, computations, conjectural estimates, and identified obstacles.

## 8. Scope and decisions

This draft records the voice brainstorming of 2026-12-02, with explicit corrections and formalizations by the assistant. Candidate numbering, normalized scalar forms, covariance examples, compact bump, and test plan are proposed design decisions. No full numerical candidate benchmark or proof is claimed. No Fourier decomposition is required as the primary research route; previous Fourier-based branches remain intact. The immediate next step is Phase A followed by the covariance no-go baseline and exploration of genuinely new arithmetic constraints.
