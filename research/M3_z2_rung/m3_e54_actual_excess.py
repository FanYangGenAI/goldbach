"""M3-E54（预注册：DESIGN.md 第 38 节）：实际脊柱上逐步的尾数整除超出量。
D_t = Ω(gcd(M_t(M_t+1), P_t)) − Ω(a_{t−1})，H_t = Σ_{q|P_t} Σ_{k=v_q(a_{t−1})+1}^{v_q(P_t)} 2/q^k。"""
import sys, json, math, random
import gmpy2
from gmpy2 import mpz
from m3_e47_large_N import thue_cf

def factor_small(n):
    f = {}; d = 2
    while d * d <= n:
        while n % d == 0: f[d] = f.get(d, 0) + 1; n //= d
        d += 1
    if n > 1: f[n] = f.get(n, 0) + 1
    return f

def vq(n, q, cap):
    v = 0
    while v < cap and n % q == 0: n //= q; v += 1
    return v

def main():
  rr = random.Random(20261128)
  N = gmpy2.next_prime(mpz(rr.getrandbits(1024)) | (mpz(1) << 1023))
  res = {}
  for p in map(int, sys.argv[1].split(",")):
      rng = random.Random(p); lo = (N + p - 1) // p; S = int(sys.argv[2])
      h0 = 0; rows = []  # (pos_frac, D-H, coprime_step)
      for _ in range(S):
          n = mpz(rng.randrange(lo, N)); a, x = p, n; seq = [p]
          while a > 1 and a * x >= N:
              v = thue_cf(a, x, N); a, x = v, (a * x) % N
              if a >= 2: seq.append(a)
          L = len(seq)
          fP = {}
          facs = [factor_small(s) for s in seq]
          for t in range(L):
              for q, e in facs[t].items(): fP[q] = fP.get(q, 0) + e
              if t < 1: continue
              P = math.prod(seq[:t + 1])
              M = (P * n) // N
              W = M * (M + 1)
              if W % seq[t - 1]: h0 += 1
              X = sum(vq(W, q, e) for q, e in fP.items())
              Om = sum(facs[t - 1].values())
              fa = facs[t - 1]
              H = sum(2 / q ** k for q, e in fP.items() for k in range(fa.get(q, 0) + 1, e + 1))
              rows.append(((t - 1) / max(1, L - 2), X - Om - H, math.gcd(seq[t - 1], seq[t]) == 1))
      d = [r[1] for r in rows]
      first = [r[1] for r in rows if r[0] < 0.5]; second = [r[1] for r in rows if r[0] >= 0.5]
      cop = [r[1] for r in rows if r[2]]; ncop = [r[1] for r in rows if not r[2]]
      m = lambda v: round(sum(v) / len(v), 4) if v else None
      res[p] = dict(S=S, steps=len(d), H0_viol=h0, mean_D_minus_H=m(d), first_half=m(first), second_half=m(second),
                    trend=round(m(second) - m(first), 4), coprime_steps=m(cop), noncoprime_steps=m(ncop),
                    frac_noncoprime=round(len(ncop) / len(d), 4), max=round(max(d), 3))
      print(json.dumps({p: res[p]}), flush=True)

if __name__ == '__main__':
    main()
