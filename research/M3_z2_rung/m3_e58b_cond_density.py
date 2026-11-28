"""探索性（非预注册）：实际脊柱上，给定 a_j = n 时 θ_j 的条件分布（对全部过去取边际）。
按 n 个单元（c_j = ⌊nθ_j⌋）统计频数，报告 max/mean、min/mean，以及按 4 个等宽段统计的偏斜，
用来检验"条件密度有上界 C_n（量级为 n/φ(n) 乘以一个常数）"。"""
import sys, json, math, random
import gmpy2
from gmpy2 import mpz
from m3_e47_large_N import thue_cf

def main():
    rr = random.Random(20261128)
    N = gmpy2.next_prime(mpz(rr.getrandbits(1024)) | (mpz(1) << 1023))
    p = int(sys.argv[1]); S = int(sys.argv[2]); rng = random.Random(p + 23); lo = (N + p - 1) // p
    rec = {}
    for _ in range(S):
        n0 = mpz(rng.randrange(lo, N)); a, x = p, n0
        while a > 1 and a * x >= N:
            if a != p:
                rec.setdefault(a, []).append(int(x * a // N))  # c_j = ⌊a θ_j⌋，θ_j = x/N
            v = thue_cf(a, x, N); a, x = v, (a * x) % N
    out = []
    for n, cs in sorted(rec.items()):
        if len(cs) < 30 * n or n < 4: continue
        h = [0] * n
        for c in cs: h[c] += 1
        mean = len(cs) / n; q4 = [sum(h[i] for i in range(n) if 4 * i // n == k) / (len(cs) / 4) for k in range(4)]
        zero = [i for i in range(n) if h[i] == 0]
        out.append(dict(n=n, samples=len(cs), max_over_mean=round(max(h) / mean, 2), min_over_mean=round(min(h) / mean, 2),
                        n_over_phi=round(n / sum(1 for i in range(1, n + 1) if math.gcd(i, n) == 1), 2), zero_cells=zero[:6], quarters=[round(v, 2) for v in q4]))
    print(json.dumps(dict(p=p, spines=S, rows=out)))

if __name__ == '__main__':
    main()
