"""M3-E59（预注册：DESIGN.md 第 43 节）：阈值 a_{j+1}^{1/4} 下两段在实际脊柱上的表现。"""
import sys, json, math, random
import gmpy2
from gmpy2 import mpz
from m3_e47_large_N import thue_cf
from m3_e54_actual_excess import factor_small

def main():
    rr = random.Random(20261128)
    N = gmpy2.next_prime(mpz(rr.getrandbits(1024)) | (mpz(1) << 1023))
    res = {}
    for p in (1021, 4093):
        rng = random.Random(p + 31); lo = (N + p - 1) // p
        bh = be = 0.0; sd = 0.0; steps = 0
        for _ in range(1500):
            n = mpz(rng.randrange(lo, N)); a, x = p, n; seq = [p]
            while a > 1 and a * x >= N:
                v = thue_cf(a, x, N); a, x = v, (a * x) % N
                if a >= 2: seq.append(a)
            facs = [factor_small(s) for s in seq]
            for t in range(2, len(seq)):
                P = math.prod(seq[:t + 1]); M = int((P * n) // N); W = M * (M + 1); steps += 1
                for j in range(0, t - 1):
                    Y = seq[j + 1] ** 0.25; later = seq[j + 1:t + 1]
                    for q in facs[j]:
                        if any(s % q == 0 for s in later): continue
                        hit = (W % q == 0)
                        if q > Y: bh += hit; be += 2 / q
                        else: sd += hit - 2 / q
        res[p] = dict(steps=steps, big_hits_over_2q=round(bh / be, 3), small_dev_per_step=round(sd / steps, 4))
    print(json.dumps(dict(res=res, H1=all(r['big_hits_over_2q'] <= 1.5 for r in res.values()),
                          H2=all(abs(r['small_dev_per_step']) <= 0.05 for r in res.values()))))

if __name__ == '__main__':
    main()
