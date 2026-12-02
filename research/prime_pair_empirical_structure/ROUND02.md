# Round 02: lag evolution and parity obstruction
Executed locally: python lag_study.py, L=100000, 49,999 even N, bitset exact prime indicators. Cross-check direct enumeration for N<=200; every assertion passed. Separate later band with new endpoint N in 20002..100000 (40,000 cases); this is a disjoint outcome band, not a fully independent sample. Lags selected by the assistant. No Goldbach proof.

## Geometry replication
N<=20000: 9,999 cases, mean unordered count 143.79748, median nearest d=17, maximum=333.
20002..100000: 40,000 cases, mean count 598.2288, median nearest d=30, maximum=621 at N=80144. No empty sets in either band.

## Distinguish two notions of persistence
Let P_N={p prime: N-p prime}, signed distance support E_N=P_N-N/2, and a(j) the prime indicator extended by zero for j<2. For h=2t>0:
C_h(N)=|P_N intersect P_(N+h)|=sum_j a(j)a(N-j)a(N+h-j).
B_h(N)=|E_N intersect E_(N+h)|=sum_j a(j)a(j+t)a(N-j)a(N-j+t).
Thus C_h is the additive convolution of a and b_h, where b_h(j)=a(j)a(j+h); B_h is the additive self-convolution of b_t. These identities are exact. Shared endpoints concern three prime constraints, fixed centered offsets four (some coincide at the center). A nonzero B_h gives a representation for both even numbers; assuming that it is always positive is stronger than the desired result, not a valid induction premise.

For N>=6, all endpoints are odd; therefore E_N lies in parity class 1-N/2. If t is odd, E_N and E_(N+h) are disjoint identically. In particular h=2,6,30,210 can never yield fixed-offset persistence. To preserve parity and small-prime phase on both endpoints, compare h=4,12,60,420. If t is divisible by r, the shift j->j+t preserves the local residue modulo r, but this is not global primality persistence. For h=4, apart from prime 3 exceptions, both starting endpoints must be 2 mod 3, hence N=1 mod 3. For N>=8 with N=0 mod 3, B_4=0 exactly, since no representation can use 3. For N=2 mod 3, B_4 can only come from 3+(N-3) shifting to 5+(N-1), requiring both N-3 and N-1 prime. The signed count in that case is 2 if they are prime, else 0.

## Later-band results
Mean retention is the average across N of overlap divided by OLD |P_N| (not ratio of aggregate counts). Pearson correlation uses signed endpoint counts, not adjusted for singular-series/local moduli. All lags have 40,000 observations here; exclude h=2 subgroup detail from table. Zero counts are finite observations only.

| h | mean endpoint retention | mean fixed-offset retention | zero endpoint cases | zero fixed-offset cases | count correlation |
|---:|---:|---:|---:|---:|---:|
| 4 | .1342 | .0238 | 9673 | 25785 | .0992 |
| 6 | .2706 | 0 | 0 | 40000 | .8724 |
| 12 | .2682 | .0732 | 0 | 0 | .8694 |
| 30 | .3638 | 0 | 0 | 40000 | .9619 |
| 60 | .3609 | .1318 | 0 | 0 | .9618 |
| 210 | .4317 | 0 | 0 | 40000 | .9874 |
| 420 | .4279 | .1855 | 0 | 0 | .9874 |

For h=2, mod-6 endpoint identity from Round 01 verified through 100000. Later band N(old) mod 6=2 has 9663 zero endpoint overlaps out of 13334; classes 0 and 4 have no zero overlaps in 13333 each.

## Interpretation and next steps
Increasing lag through primorial-related shifts increases raw retention and correlation in these samples. It does NOT demonstrate an invariant: local congruence compatibility alone may explain much of it. Correlation of counts is not overlap; h=210 illustrates this. Next independently test h=12,60,420 fixed-offset persistence against matched residue-class null models and wider disjoint ranges; derive local admissibility of b_t and examine whether normalized overlap retains unexplained structure. Since B_h is a Goldbach-type representation count on the subset of prime pairs separated by t, demanding uniform B_h>0 may be strictly harder than the original problem. Do not claim induction or design F_M until an independently justified structural inequality emerges. No external novelty claim.
