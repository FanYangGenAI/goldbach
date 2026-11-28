"""探索性（非预注册）：（E54c′：增加大素数的 Σ2/q 对照）把 E54 的超出量按第 71 节的两段拆开，在实际脊柱上比较。
对每步 t、每个 j ≤ t − 2、每个 q | a_j 且 q ∤ a_{j+1}⋯a_t（只看 k = 1）：
 大素数 q > √a_{j+1}：统计实际命中数 1[q | M_t(M_t+1)]，与 71.2 的量级 (ℓ+1)/√a_{j+1} 比较；
 小素数 q ≤ √a_{j+1}：统计 1[q | M_t(M_t+1)] − 2/q 的平均。"""
import sys, json, math, random
import gmpy2
from gmpy2 import mpz
from m3_e47_large_N import thue_cf
from m3_e54_actual_excess import factor_small
rr = random.Random(20261128)
N = gmpy2.next_prime(mpz(rr.getrandbits(1024)) | (mpz(1) << 1023))
for p in map(int, sys.argv[1].split(",")):
    rng = random.Random(p + 11); lo = (N + p - 1) // p; S = int(sys.argv[2])
    big_hits = big_pred = big_n = big_exp = 0.0; small_dev = 0.0; small_n = 0; steps = 0
    for _ in range(S):
        n = mpz(rng.randrange(lo, N)); a, x = p, n; seq = [p]
        while a > 1 and a * x >= N:
            v = thue_cf(a, x, N); a, x = v, (a * x) % N
            if a >= 2: seq.append(a)
        facs = [factor_small(s) for s in seq]
        for t in range(2, len(seq)):
            P = math.prod(seq[:t + 1]); M = int((P * n) // N); W = M * (M + 1); steps += 1
            for j in range(0, t - 1):
                ell = t - 2 - j; Y = math.sqrt(seq[j + 1]); later = seq[j + 1:t + 1]
                for q in facs[j]:
                    if any(s % q == 0 for s in later): continue
                    hit = (W % q == 0)
                    if q > Y:
                        big_hits += hit; big_n += 1; big_exp += 2 / q
                    else:
                        small_dev += hit - 2 / q; small_n += 1
                big_pred += (ell + 1) / math.sqrt(seq[j + 1])
    print(json.dumps({p: dict(steps=steps, big_hits_per_step=round(big_hits / steps, 4), big_count_per_step=round(big_n / steps, 3), big_2overq_per_step=round(big_exp / steps, 4),
                              lemmaH_scale_per_step=round(big_pred / steps, 4), small_dev_per_step=round(small_dev / steps, 4),
                              small_count_per_step=round(small_n / steps, 3))}), flush=True)
