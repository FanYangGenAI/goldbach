"""探索性（非预注册）：实际脊柱上大素数（q > √a_{j+1}，最后出现位置，k = 1）的命中数与 Σ2/q，按尾数长度 ℓ 拆开。"""
import sys, json, math, random
import gmpy2
from gmpy2 import mpz
from m3_e47_large_N import thue_cf
from m3_e54_actual_excess import factor_small
rr = random.Random(20261128)
N = gmpy2.next_prime(mpz(rr.getrandbits(1024)) | (mpz(1) << 1023))
for p in map(int, sys.argv[1].split(",")):
    rng = random.Random(p + 11); lo = (N + p - 1) // p; S = int(sys.argv[2])
    acc = {}
    for _ in range(S):
        n = mpz(rng.randrange(lo, N)); a, x = p, n; seq = [p]
        while a > 1 and a * x >= N:
            v = thue_cf(a, x, N); a, x = v, (a * x) % N
            if a >= 2: seq.append(a)
        facs = [factor_small(s) for s in seq]
        for t in range(2, len(seq)):
            P = math.prod(seq[:t + 1]); M = int((P * n) // N); W = M * (M + 1)
            for j in range(0, t - 1):
                ell = min(t - 2 - j, 3); Y = math.sqrt(seq[j + 1]); later = seq[j + 1:t + 1]
                for q in facs[j]:
                    if q <= Y or any(s % q == 0 for s in later): continue
                    d = acc.setdefault(ell, [0, 0.0, 0, 0.0])
                    d[0] += (W % q == 0); d[1] += 2 / q; d[2] += 1
                    d[3] += 2 / seq[t]   # 末乘数边界项 2/a_t 的对照
    print(json.dumps({p: {f"ell={k}{'+' if k == 3 else ''}": dict(n=v[2], hits=v[0], sum_2q=round(v[1], 1), ratio=round(v[0] / v[1], 3),
                                                           sum_2_over_at=round(v[3], 1)) for k, v in sorted(acc.items())}}), flush=True)
