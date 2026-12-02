# R.2.5.8.5 — Saturating penalties and fixed-well design

Date: 2026-12-02. Branch gb/smooth-exponential-oscillators. Baseline 4338726 (v1.34).
User approved the redesign from the discussion. This document records the design and exact elementary properties before the independent-invariant investigation; no Goldbach proof.

## 1. Motivation

In the previous Fejer model integer E counts all endpoint divisibilities, including repeated exclusions of an already forbidden location. Its complete-period mean is 2 sum_{r<=z} 1/r, which diverges. More generally independent nonnegative r-periodic penalties with a common positive lower bound at forbidden integers have divergent full-period mean, since at least one residue per r is forbidden. Replacing the kernel alone does not remove duplicate counting.

Use N=2M>=8, z=floor(sqrt N), L=M-z-1>=1, physical integer interval I={0,...,L}, ordered primes r_1,...,r_k<=z, and forbidden residues d=±M mod r. Let S_k be the integers in I avoiding all first k forbidden residue sets; S_0=I.

## 2. Smooth saturating recursion (.5.1)

Let h_r(x) be any smooth [0,1]-valued function taking the exact forbidden indicator at integer x. One explicit periodic choice is h_r=1-(1-K_r(M-x))(1-K_r(M+x)), using the previous normalized Fejer kernels. Define E_0=0 and
\[
H_k(x)=(1-E_{k-1}(x))h_{r_k}(x),\quad
E_k=E_{k-1}+H_k=1-\prod_{i=1}^k(1-h_{r_i}(x)),\quad F_k=e^{-\lambda E_k}.
\]
Here lambda>0. Each H_k>=0, and 0<=E_{k-1}<=E_k<=1. At integers, E_k=0 exactly on S_k, otherwise E_k=1, so a newly added term only penalizes positions that were not yet excluded. H_k depends on earlier layers. The uniform integer gap and bounded energy are obtained at the cost of independence and the sparse additive Fourier spectrum. The recursion is the smooth analogue of union of forbidden sets, not an independent proof of nonemptiness.

## 3. Fixed-well smooth interpolation (.5.2)

Use the C-infinity bump
\[
\phi(t)=
\begin{cases}
\exp(1-1/(1-4t^2)),& |t|<1/2,\\
0,& |t|\ge1/2.
\end{cases}
\]
It satisfies 0<=phi<=1, phi(0)=1, and phi(t)<1 for t!=0; smoothness at the support boundary follows from flatness of exp(-1/u) at u=0+. Choose the closed union of full cells D=[-1/2,L+1/2], extending the physical interval half a unit at each end for exact area accounting. Define
\[
R_k(x)=\sum_{d\in S_k}\phi(x-d),\qquad \widetilde E_k(x)=1-R_k(x).
\]
The supports have disjoint interiors. At all real x, 0<=R_k<=1 and 0<=Etilde_k<=1. On integers in I, Etilde_k is exactly the forbidden indicator. Every retained well has unchanged shape, and the removal of d adds precisely phi(x-d) to Etilde. Full-cell area per well is the positive constant c_phi=integral_{-1/2}^{1/2} phi(t)dt; on [0,L] endpoints contribute half this amount. The baseline Etilde_0=1-sum_{d in I} phi(x-d) is not identically zero between integers; this is a separate smooth realization, not the same as the first recursion with E_0=0. It can be implemented without selecting survivors in advance by starting with R_0 and multiplying each well by a smooth gate that is constant on that well's support, or by a cellwise diagonal deletion operator. In the chosen half-unit support, adjacent open supports touch at their zero boundaries; a smooth gate with distinct constant values on both full open supports cannot exist across a shared boundary. For a smooth gate implementation, choose a smaller bump radius rho<1/2 and smooth periodic gates with transitions in the gaps. Alternatively directly use Etilde_k-Etilde_{k-1} as nonnegative incremental penalty without requiring a smooth gate.

## 4. Research objective

Seek a genuinely independent bound on newly removed well area, or an invariant guaranteeing S_k remains nonempty at the full cutoff. Exact area proportionality alone is just exact counting; any lower bound proportional to an assumed |S_k|>0 is circular. Test necessary limitations of shape-only arguments and investigate residue-distribution or arithmetic repair mechanisms. The prior scalar and spatial branches remain parked, not universally disproved.
